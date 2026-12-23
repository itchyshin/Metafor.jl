# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of matreg() from the R package 'metafor' 5.3-4 (matreg.r, methods.matreg.r; pinned commit 0031b3e).
# Original R code Copyright (C) Wolfgang Viechtbauer. the original is GPL (>= 2); this file is distributed with the package under GPL-2.0-only.
# Translated: the model fit (n branch: t-tests, F-test, fit statistics; V branch: z-tests, QM), cov, means, ztor, nearpd, level,
# coef/vcov/sigma/logLik/AIC/BIC (as matreg_coef, matreg_vcov, matreg_sigma, logLik, matreg_AIC, matreg_BIC).
# Not translated: print/summary text, confint, predict.
import Distributions as _MD

"""
    matreg(y, x=nothing; R, n=nothing, V=nothing, cov=false, means=nothing, ztor=false, nearpd=false, level=95,
           digits=nothing) -> Matreg

`R` is a square matrix or a NamedTuple `(mat=Matrix, names=Vector{String})`. `y` is a 1-based index, a variable name
(R's `pmatch()`: exact, else unique partial match) or a formula string `"y ~ x1 + x2"`; `x` a vector of indices or names
(default: all other variables). Exactly one of `V` (var-cov matrix of the lower-triangular elements of `R`, column-major
as in R) and `n` is required. Result fields (as in R, with `.` -> `_`): `tab` (NamedTuple of vectors), `rownames`, `vb`, `R2`,
`R2adj`, `F`, `Fdf`, `Fp`, `QM`, `QMdf`, `QMp`, `p`, `df_residual`, `sigma2_ml`, `sigma2_reml`, `nobs`, `parms`, `deviance`, `fit_stats`, `test`.
"""
struct Matreg
    d::Dict{Symbol,Any}
end
Base.getproperty(m::Matreg, s::Symbol) = s === :d ? getfield(m, :d) : getindex(getfield(m, :d), s)
Base.haskey(m::Matreg, s::Symbol) = haskey(getfield(m, :d), s)

_mr_sqrt(v) = v < 0 ? NaN : sqrt(v)   # R: sqrt(<0) is NaN (with a warning)
_mr_lower(p, diag=false) = [(i, j) for j in 1:p for i in (diag ? j : j + 1):p]

function _mr_pmatch(name, names)
    c = count(==(name), names)
    c == 1 && return findfirst(==(name), names)
    c > 1 && return nothing
    cand = [i for (i, n) in enumerate(names) if startswith(n, name)]
    return length(cand) == 1 ? cand[1] : nothing
end

function _mr_chol2inv(M)
    # R: chol() of a matrix with a missing value in its upper triangle fails (LAPACK dpotrf of R reports the NaN pivot;
    # OpenBLAS returns a NaN factor and reports success)
    any(isnan(M[i, j]) for j in axes(M, 2) for i in 1:j) && throw(PosDefException(1))
    F = cholesky(Symmetric(Matrix{Float64}(M)); check=false)
    issuccess(F) || throw(PosDefException(1))
    return Matrix(inv(F))
end

"""
    matreg(y, x=nothing; R, n=nothing, V=nothing, cov=false, means=nothing, ztor=false, nearpd=false, level=95,
           digits=nothing) -> Matreg

Fit a regression model from a correlation or covariance matrix instead of raw data. The coefficients are
standardized regression coefficients (or ordinary ones when `cov=true`). The matrix can come from one sample, or from a
meta-analysis of correlations, in which case the variance-covariance matrix of the pooled correlations is also needed.

# Arguments
- `y`: the outcome variable. A 1-based index, a variable name (exact match, else a unique partial match), or a formula string such as `"y ~ x1 + x2"`.
- `x`: the predictors, as a vector of indices or names. Default `nothing` uses all other variables. Ignored when `y` is a formula.
- `R`: a square matrix (correlations, or covariances if `cov=true`), or a NamedTuple `(mat=Matrix, names=Vector{String})` to supply variable names. Only the lower triangle is used.
- `n`: the sample size behind `R`. Gives t-tests and an F-test. Give either `n` or `V`, not both.
- `V`: the variance-covariance matrix of the lower-triangular elements of `R` (column-major order, as in R). Gives z-tests and a chi-square test.
- `cov`: `true` if `R` is a covariance matrix. Default `false`.
- `means`: optional vector of variable means (only used when `cov=true`; it adds an intercept).
- `ztor`: `true` if `R` holds Fisher r-to-z transformed correlations that should be converted back to correlations first. Default `false`.
- `nearpd`: `true` to replace the predictor block of `R` by the nearest positive-definite matrix if it cannot be inverted. Use with caution. Default `false`.
- `level`: confidence level, 0 to 100. Default 95.

Returns a `Matreg` object. Main fields: `tab` (coefficients, standard errors, test statistics, p-values, confidence limits), `vb` (variance-covariance matrix of the coefficients), `R2`, and fit statistics. Use `matreg_coef`, `matreg_vcov`, `matreg_sigma`, `matreg_AIC` and `matreg_BIC` to extract results.

# Example
```julia
using Metafor
R = [1.0 0.4 0.3; 0.4 1.0 0.2; 0.3 0.2 1.0]   # made-up correlations
res = matreg(1, [2, 3]; R = R, n = 100)
matreg_coef(res)     # standardized regression coefficients
matreg_vcov(res)     # their variance-covariance matrix
```
"""
function matreg(y, x=nothing; R, n=nothing, V=nothing, cov::Bool=false, means=nothing, ztor::Bool=false,
                nearpd::Bool=false, level::Real=95, digits=nothing)
    names = nothing
    if R isa NamedTuple
        names = string.(R.names); R = R.mat
    elseif R isa Reshape.RArray      # vec2mat(...; dimnames) gives a matrix with names (R: rownames(R), else colnames(R))
        nm = R.dimnames[1] === nothing ? R.dimnames[2] : R.dimnames[1]
        nm === nothing || (names = string.(nm))
    end
    R = Matrix{Float64}(R)
    (size(R, 1) == size(R, 2)) || throw(ArgumentError("Argument 'R' must be a square matrix."))
    p = size(R, 1)
    p <= 1 && throw(ArgumentError("The 'R' matrix must be at least of size 2x2."))
    level = level > 1 ? (100 - level) / 100 : 1 - level      # tail probability, as R's .level()
    is_formula = y isa AbstractString && occursin("~", y)
    if is_formula
        lhs, rhs = strip.(split(y, "~"; limit=2))
        y = String(lhs)
        x = unique(String.(strip.(split(rhs, "+"))))
    elseif y isa AbstractVector
        length(y) != 1 && throw(ArgumentError("Argument 'y' should specify a single variable."))
        y = y[1]
    end
    if y isa AbstractString
        names === nothing && throw(ArgumentError("'R' must have dimension names when specifying a variable name for 'y'."))
        length(unique(names)) != length(names) && throw(ArgumentError("Dimension names of 'R' must be unique."))
        yp = _mr_pmatch(y, names)
        yp === nothing && throw(ArgumentError("Could not find variable '$y' in the 'R' matrix."))
        y = yp
    end
    y = Int(round(y))
    (y < 1 || y > p) && throw(ArgumentError("Index 'y' must be >= 1 or <= $p."))
    (x === nothing && !is_formula) && (x = [i for i in 1:p if i != y])
    (x isa Number || x isa AbstractString) && (x = [x])          # R: x = 1 is a vector of length 1
    x = collect(x)
    if !isempty(x) && x[1] isa AbstractString
        names === nothing && throw(ArgumentError("'R' must have dimension names when specifying variable names for 'x'."))
        length(unique(names)) != length(names) && throw(ArgumentError("Dimension names of 'R' must be unique."))
        pos = [_mr_pmatch(v, names) for v in x]
        if any(isnothing, pos)
            miss = [v for (v, q) in zip(x, pos) if q === nothing]
            throw(ArgumentError("Could not find variable$(length(miss) > 1 ? "s" : "") '$(join(miss, ", "))' in the 'R' matrix."))
        end
        x = Int.(pos)
    end
    x = Int.(round.(x))
    length(unique(x)) != length(x) && throw(ArgumentError("Argument 'x' should not contain duplicated elements."))
    any(v -> v < 1 || v > p, x) && throw(ArgumentError("Indices in 'x' must be >= 1 or <= $p."))
    y in x && throw(ArgumentError("Variable 'y' should not be an element of 'x'."))
    (V === nothing && n === nothing) && throw(ArgumentError("Either 'V' or 'n' must be specified."))
    (V !== nothing && n !== nothing) && throw(ArgumentError("Either 'V' or 'n' must be specified, not both."))
    (cov && ztor) && throw(ArgumentError("Cannot use a covariance matrix as input when 'ztor=TRUE'."))
    m = length(x)
    for j in 1:p, i in 1:(j - 1)           # R[upper.tri(R)] <- t(R)[upper.tri(R)]
        R[i, j] = R[j, i]
    end
    if V !== nothing
        V = Matrix{Float64}(V)
        size(V, 1) == size(V, 2) || throw(ArgumentError("Argument 'V' must be a square matrix."))
        for j in 1:size(V, 1), i in 1:(j - 1)
            V[i, j] = V[j, i]
        end
        s = cov ? p * (p + 1) ÷ 2 : p * (p - 1) ÷ 2
        size(V, 1) != s && throw(ArgumentError("Dimensions of 'V' ($(size(V, 1))x$(size(V, 2))) do not match the number of elements in 'R' ($s)."))
    end
    if ztor
        if V !== nothing
            zij = [R[i, j] for (i, j) in _mr_lower(p)]
            D = Diagonal(2 ./ (cosh.(2 .* zij) .+ 1))
            V = D * V * D
        end
        R = tanh.(R)
        for i in 1:p
            R[i, i] = 1.0
        end
    end
    S = nothing
    if cov
        S = copy(R)
        sd = sqrt.(diag(S))
        R = S ./ (sd * sd')
        sdy = sd[y]; sdx = sd[x]
    else
        any(a -> !isnan(a) && abs(a) > 1, R) && throw(ArgumentError("Argument 'R' must be a correlation matrix, but contains values outside [-1,1]."))
        for i in 1:p
            R[i, i] = 1.0
        end
        sdy = 1.0
    end
    Rxy = R[x, [y]]
    Rxx = R[x, x]
    invRxx = try
        _mr_chol2inv(Rxx)
    catch
        if nearpd
            @info "Cannot invert R[x,x] matrix. Using nearPD(). Treat results with caution."
            Rxx = _vc_nearpd_corr(Rxx)
            try
                _mr_chol2inv(Rxx)
            catch
                throw(ErrorException("Still cannot invert R[x,x] matrix."))
            end
        else
            throw(ErrorException("Cannot invert R[x,x] matrix."))
        end
    end
    b = invRxx * Rxy
    xnames = names !== nothing ? names[x] : ["x$v" for v in x]
    has_means = false
    if cov
        if means === nothing
            means = zeros(p)
        else
            means = Float64.(collect(means))
            length(means) != p && throw(ArgumentError("Length of 'means' ($(length(means))) does not match the dimensions of 'R' ($(p)x$(p))."))
            has_means = true
        end
    end
    if V === nothing
        (n isa Real) || length(n) != 1 && throw(ArgumentError("Argument 'n' should be a single number."))
        n = float(first(n))
        df = n - m - (cov ? 1 : 0)
        df <= 0 && throw(ArgumentError("Cannot fit model when 'n' is equal to or less than the number of regression coefficients."))
        sse = 1 - (b' * Rxy)[1]
        mse = sse / df
        vb = mse .* invRxx
        R2 = 1 - sse
        R2adj = 1 - (1 - R2) * ((n - (cov ? 1 : 0)) / df)
        F = (R2 / m) / mse
        Fp = _MD.ccdf(_MD.FDist(m, df), F)
        mse = sdy^2 * (n - 1) * (1 - R2) / df
        XtX = nothing
        if cov
            b = b .* (sdy ./ sdx)
            b = vcat([means[y] - (means[x]' * b)[1]], vec(b))
            b = reshape(b, :, 1)
            xnames = vcat("intrcpt", xnames)
            XtX = zeros(m + 1, m + 1)
            XtX[2:end, 2:end] = (n - 1) .* S[x, x]
            c1 = vcat(1.0, means[x])
            XtX = XtX .+ n .* (c1 * c1')
            vb = try
                mse .* _mr_chol2inv(XtX)
            catch
                @warn "Cannot obtain var-cov matrix of the regression coefficients."
                fill(NaN, m + 1, m + 1)
            end
            if !has_means
                b[1, :] .= NaN; vb[1, :] .= NaN; vb[:, 1] .= NaN
            end
        else
            XtX = Rxx .* (n - 1)
        end
        se = _mr_sqrt.(diag(vb))
        bb = vec(b)
        tval = bb ./ se
        tdist = _MD.TDist(df)
        pval = 2 .* _MD.ccdf.(tdist, abs.(tval))
        crit = _MD.quantile(tdist, 1 - level / 2)
        ci_lb = bb .- crit .* se; ci_ub = bb .+ crit .* se
        pe = count(!isnan, bb)
        parms = pe + 1
        deviance = mse * df
        sigma2_ml = mse * df / n
        sigma2_reml = mse
        # R's log() of a negative number gives NaN (with a warning); keep that
        _lg(v) = v < 0 ? NaN : log(v)
        ll_ML = -n / 2 * _lg(2 * pi * sigma2_ml) - 0.5 * deviance / sigma2_ml
        ll_REML = -df / 2 * _lg(2 * pi * sigma2_reml) - 0.5 * deviance / sigma2_reml - 0.5 * logdet(Symmetric(XtX))
        aicc(ll, nn) = -2 * ll + 2 * parms * max(nn, parms + 2) / (max(nn, parms + 2) - parms - 1)
        fs = Dict("ML" => (ll=ll_ML, dev=deviance, AIC=-2 * ll_ML + 2 * parms, BIC=-2 * ll_ML + parms * log(n), AICc=aicc(ll_ML, n)),
                  "REML" => (ll=ll_REML, dev=-2 * (ll_REML - 0), AIC=-2 * ll_REML + 2 * parms, BIC=-2 * ll_REML + parms * _lg(n - pe), AICc=aicc(ll_REML, n - pe)))
        return Matreg(Dict{Symbol,Any}(:tab => (beta=bb, se=se, tval=tval, df=fill(df, length(bb)), pval=pval, ci_lb=ci_lb, ci_ub=ci_ub),
            :rownames => xnames, :vb => vb, :R2 => R2, :R2adj => R2adj, :F => F, :Fdf => [m, df], :Fp => Fp, :p => pe, :df_residual => df,
            :sigma2_ml => sigma2_ml, :sigma2_reml => sigma2_reml, :nobs => n, :parms => parms, :deviance => deviance, :fit_stats => fs,
            :test => "t", :level => level, :intercept => cov, :digits => digits))
    end
    # V specified
    R2 = (b' * Rxy)[1]
    Udiag = false
    if cov
        b = b .* (sdy ./ sdx)
        Rxy = S[x, [y]]
        invRxx = Diagonal(1 ./ sdx) * invRxx * Diagonal(1 ./ sdx)
        Udiag = true
    end
    s = size(V, 1)
    U = fill(0, p, p)
    for (k_, (i, j)) in enumerate(_mr_lower(p, Udiag))
        U[i, j] = k_; U[j, i] = k_
    end
    Uxx = U[x, x]; Uxy = U[x, [y]]
    uxx = Set(v for v in Uxx if v > 0)
    uxy = vec(Uxy)
    A = zeros(m, s)
    for a in 1:s
        if a in uxx
            pos = findfirst(==(a), Uxx)
            J = zeros(m, m)
            J[pos[1], pos[2]] = 1.0; J[pos[2], pos[1]] = 1.0
            A[:, a] = -(invRxx * J * invRxx * Rxy)
        end
        if a in uxy
            pos = findfirst(==(a), uxy)
            A[:, a] = invRxx[:, pos]
        end
    end
    vb = A * V * A'
    if cov
        b = reshape(vcat([means[y] - (means[x]' * b)[1]], vec(b)), :, 1)
        xnames = vcat("intrcpt", xnames)
        X = vcat(means[x]', Matrix(1.0I, m, m))
        vb = X * vb * X'
        if !has_means
            b[1, :] .= NaN; vb[1, :] .= NaN; vb[:, 1] .= NaN
        end
    end
    se = _mr_sqrt.(diag(vb))
    bb = vec(b)
    zval = bb ./ se
    pval = 2 .* _MD.ccdf.(_MD.Normal(), abs.(zval))
    crit = _MD.quantile(_MD.Normal(), 1 - level / 2)
    ci_lb = bb .- crit .* se; ci_ub = bb .+ crit .* se
    QM = try
        bs, vs = cov ? (b[2:end, :], vb[2:end, 2:end]) : (b, vb)
        (bs' * _mr_chol2inv(vs) * bs)[1]
    catch
        NaN
    end
    QMp = isnan(QM) ? NaN : _MD.ccdf(_MD.Chisq(m), QM)
    return Matreg(Dict{Symbol,Any}(:tab => (beta=bb, se=se, zval=zval, pval=pval, ci_lb=ci_lb, ci_ub=ci_ub), :rownames => xnames, :vb => vb,
        :R2 => R2, :QM => QM, :QMdf => [m, NaN], :QMp => QMp, :p => m, :parms => m, :test => "z", :level => level, :intercept => cov,
        :digits => digits))
end

"""
    matreg_coef(x::Matreg) -> Vector{Float64}

Extract the estimated regression coefficients (standardized unless the model was fitted with `cov=true`) from a `Matreg` object.

# Arguments
- `x`: a `Matreg` object returned by `matreg`.

# Example
```julia
R = [1.0 0.4 0.3; 0.4 1.0 0.2; 0.3 0.2 1.0]   # made-up correlations
res = matreg(1, [2, 3]; R = R, n = 100)
matreg_coef(res)
```
"""
matreg_coef(x::Matreg) = copy(x.tab.beta)
"""
    matreg_vcov(x::Matreg) -> Matrix{Float64}

Extract the variance-covariance matrix of the estimated coefficients from a `Matreg` object. Its diagonal holds the squared standard errors.

# Arguments
- `x`: a `Matreg` object returned by `matreg`.

# Example
```julia
R = [1.0 0.4 0.3; 0.4 1.0 0.2; 0.3 0.2 1.0]   # made-up correlations
res = matreg(1, [2, 3]; R = R, n = 100)
matreg_vcov(res)
```
"""
matreg_vcov(x::Matreg) = x.vb
"""
    matreg_sigma(x::Matreg; REML=true) -> Float64 or nothing

Extract the square root of the estimated error variance. Only available when the model was fitted with `n` (a single sample); for a model fitted with `V` it gives a warning and returns `nothing`, as R's `sigma()` does (R returns `NULL`).

# Arguments
- `x`: a `Matreg` object returned by `matreg`.
- `REML`: `true` (default) gives the unbiased estimate of the error variance; `false` gives the maximum-likelihood estimate.

# Example
```julia
R = [1.0 0.4 0.3; 0.4 1.0 0.2; 0.3 0.2 1.0]   # made-up correlations
res = matreg(1, [2, 3]; R = R, n = 100)
matreg_sigma(res)
matreg_sigma(res; REML = false)
```
"""
function matreg_sigma(x::Matreg; REML::Bool=true)
    # R (sigma.matreg): a fit made with V has no error variance; R warns and returns NULL (invisibly), it does not stop
    x.test == "t" || (@warn "Model does not contain a 'sigma' estimate."; return nothing)
    s2 = REML ? x.sigma2_reml : x.sigma2_ml
    s2 < 0 && @warn "NaNs produced"          # R: the warning of sqrt() for a negative error variance (a matrix repaired by nearpd)
    return _mr_sqrt(s2)
end
# R (logLik.matreg, AIC.matreg, BIC.matreg): for a fit made with V the method warns and returns NULL (invisibly); `what` is "ll", "AIC", "AICc" or "BIC"
function _mr_fs(x::Matreg, what, REML, label=what)
    x.test == "t" || (@warn "Cannot compute $label for this type of model object."; return nothing)
    return getproperty(x.fit_stats[REML ? "REML" : "ML"], Symbol(what))
end
# one fit: the number; several fits: R's data frame with the columns df and the criterion (an ICTable, as for rma fits). As in R, only the
# first fit decides whether the criterion can be computed.
function _mr_ic(x::Matreg, others, what, label, REML, names)
    isempty(others) && return _mr_fs(x, what, REML, label)
    x.test == "t" || (@warn "Cannot compute $label for this type of model object."; return nothing)
    ms = (x, others...)
    all(o -> o.test == "t", ms) || throw(ArgumentError("Cannot compute $label for a model fitted with 'V' (only models fitted with 'n' have fit statistics)."))
    return ICTable(Int[o.parms for o in ms], Float64[getproperty(o.fit_stats[REML ? "REML" : "ML"], Symbol(what)) for o in ms], what, _model_names(names, length(ms)))
end
logLik(x::Matreg; REML::Bool=false) = _mr_fs(x, "ll", REML, "log-likelihood")
"""
    matreg_AIC(x::Matreg, others::Matreg...; k=2, correct=false, REML=false, names=nothing)

Extract Akaike's information criterion (AIC; lower is better when comparing models fitted to the same data). Only available when the model was fitted with `n`; for a model fitted with `V` it gives a warning and returns `nothing`, as R's `AIC()` does (R returns `NULL`). With one fit the result is a number; with several fits it is an [`ICTable`](@ref) with the number of parameters (`df`) and the criterion of each fit, as R's data frame.

# Arguments
- `x`: a `Matreg` object returned by `matreg`.
- `others`: further `Matreg` objects to compare.
- `k`: accepted as in R and not used; the penalty per parameter is always 2.
- `correct`: `true` gives the small-sample corrected criterion (AICc).
- `REML`: `false` (default) uses the maximum-likelihood fit; `true` uses the REML fit.
- `names`: row names of the table for several fits (default `"1"`, `"2"`, ...; R takes them from the call).

# Example
```julia
R = [1.0 0.4 0.3; 0.4 1.0 0.2; 0.3 0.2 1.0]   # made-up correlations
res = matreg(1, [2, 3]; R = R, n = 100)
matreg_AIC(res)
```
"""
matreg_AIC(x::Matreg, others::Matreg...; k=2, correct::Bool=false, REML::Bool=false, names=nothing) =
    _mr_ic(x, others, correct ? "AICc" : "AIC", "AIC", REML, names)
"""
    matreg_BIC(x::Matreg, others::Matreg...; REML=false, names=nothing)

Extract the Bayesian information criterion (BIC; lower is better when comparing models fitted to the same data). Only available when the model was fitted with `n`; for a model fitted with `V` it gives a warning and returns `nothing`, as R's `BIC()` does (R returns `NULL`). With one fit the result is a number; with several fits it is an [`ICTable`](@ref) with the columns `df` and `BIC`.

# Arguments
- `x`: a `Matreg` object returned by `matreg`.
- `others`: further `Matreg` objects to compare.
- `REML`: `false` (default) uses the maximum-likelihood fit; `true` uses the REML fit.
- `names`: row names of the table for several fits (default `"1"`, `"2"`, ...).

# Example
```julia
R = [1.0 0.4 0.3; 0.4 1.0 0.2; 0.3 0.2 1.0]   # made-up correlations
res = matreg(1, [2, 3]; R = R, n = 100)
matreg_BIC(res)
```
"""
matreg_BIC(x::Matreg, others::Matreg...; REML::Bool=false, names=nothing) = _mr_ic(x, others, "BIC", "BIC", REML, names)
