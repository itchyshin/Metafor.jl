# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of the matreg methods from the R package 'metafor' 5.3-4 (print.matreg.r, methods.matreg.r):
# print.matreg, summary.matreg, print.summary.matreg, confint.matreg, print.confint.matreg, predict.matreg
# (printed through print.list.rma). Original R code Copyright (C) Wolfgang Viechtbauer.
# the original is GPL (>= 2); this file is distributed with the package under GPL-2.0-only.
#
# Needs matreg.jl (Matreg) and print_s5.jl (_rfmtx, _rfmtp, _rfmtt, _rsignif, _rformat_num, _print_matrix, _rdigits).
# Text output reproduces R's console output (no colour styling, getmfopt(space=TRUE), width rwidth()).
# A fitted `level` is R's tail probability (alpha); a user `level` follows R's .level() (95, 0.95 and 0.05 all mean 0.05).
import Distributions as _MMD

"R: class c('summary.matreg', 'matreg'): the fit plus the full digits vector."
struct MatregSummary
    fit::Matreg
    digits::NamedTuple
end

"R: class 'confint.matreg': `tab` (k x 3: estimate, ci.lb, ci.ub), `rownames`, `digits`."
struct MatregConfint
    tab::Matrix{Float64}
    rownames::Vector{String}
    digits::NamedTuple
end

"R: class c('predict.matreg', 'list.rma'). `X`/`X_colnames` only with `addx=true`; `ddf` is `nothing` for z-tests."
struct MatregPredict
    pred::Vector{Float64}
    se::Vector{Float64}
    ci_lb::Vector{Float64}
    ci_ub::Vector{Float64}
    X::Union{Nothing,Matrix{Float64}}
    X_colnames::Vector{String}
    slab::Vector{String}
    digits::NamedTuple
    transf::Bool
    ddf::Union{Nothing,Float64}
end

function _mr_level(level)
    (level > 100 || level < 0) && throw(ArgumentError("Argument 'level' must be between 0 and 100."))
    level == 0 ? 1.0 : level >= 1 ? (100 - level) / 100 : level > 0.5 ? 1 - level : float(level)
end
_mr_xdigits(x::Matreg) = haskey(x, :digits) ? x.digits : nothing
_mr_digits(xd, d) = d === nothing ? _rdigits(xd) : d isa NamedTuple && xd !== nothing ? _rdigits(merge(_rdigits(xd), d)) : _rdigits(d)

# ---------------------------------------------------------------- summary / print

"""
    matreg_summary(x::Matreg; digits=nothing) -> MatregSummary

R's `summary()` for a `matreg` fit. Showing the result prints the coefficient table followed by the residual standard
error, R-squared and the F-test (models fitted with `n`) or R-squared and the QM test (models fitted with `V`).
"""
matreg_summary(x::Matreg; digits=nothing) = MatregSummary(x, _mr_digits(_mr_xdigits(x), digits))

"""
    matreg_print(io, x; digits=nothing, signif_stars=true, signif_legend=signif_stars)

Write R's `print()` output for a `Matreg` or `MatregSummary` object (also what `show(io, MIME"text/plain"(), x)` writes).
"""
function matreg_print(io::IO, x::Matreg; digits=nothing, signif_stars::Bool=true, signif_legend::Bool=signif_stars)
    d = _mr_digits(_mr_xdigits(x), digits)
    t = x.tab
    beta = Float64.(t.beta)
    if x.test == "t"
        df = round.(Float64.(t.df); digits=2)
        df[isnan.(beta)] .= NaN
        cn = ["estimate", "se", "tval", "df", "pval", "ci.lb", "ci.ub"]
        cols = [_rfmtx.(beta, d.est), _rfmtx.(t.se, d.se), _rfmtx.(t.tval, d.test), _rformat_num(df),
                _rfmtp.(t.pval, d.pval), _rfmtx.(t.ci_lb, d.ci), _rfmtx.(t.ci_ub, d.ci)]
    else
        cn = ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"]
        cols = [_rfmtx.(beta, d.est), _rfmtx.(t.se, d.se), _rfmtx.(t.zval, d.test),
                _rfmtp.(t.pval, d.pval), _rfmtx.(t.ci_lb, d.ci), _rfmtx.(t.ci_ub, d.ci)]
    end
    if signif_stars
        push!(cn, ""); push!(cols, _rsignif.(t.pval))
    end
    print(io, "\n")
    _print_matrix(io, String.(x.rownames), cn, [String.(c) for c in cols]; gap=2)
    signif_legend && print(io, "\n---\nSignif. codes:  ", _SIGNIF_LEGEND, "\n")
    print(io, "\n")
    nothing
end

function matreg_print(io::IO, s::MatregSummary; digits=nothing, signif_stars::Bool=true, signif_legend::Bool=signif_stars)
    d = _mr_digits(s.digits, digits)
    x = s.fit
    matreg_print(io, x; digits=d, signif_stars=signif_stars, signif_legend=signif_legend)
    if x.test == "t"
        print(io, "Residual standard error: ", _rfmtx(_mr_sqrt(x.sigma2_reml), d.se), " on ", _rnum(x.Fdf[2]), " degrees of freedom\n")
        print(io, "Multiple R-squared: ", _rfmtx(x.R2, d.het), ",  Adjusted R-squared: ", _rfmtx(x.R2adj, d.het), "\n")
        print(io, "F-statistic: ", _rfmtx(x.F, d.test), " on ", _rnum(x.Fdf[1]), " and ", _rnum(x.Fdf[2]), " DF,  p-value: ",
              _rfmtp(x.Fp, d.pval))
    else
        print(io, "R^2: ", _rfmtx(x.R2, d.het), ", ", _rfmtt(x.QM, "QM"; pval=x.QMp, digits=d, df=x.QMdf[1]))
    end
    print(io, "\n\n")
    nothing
end

# R: print(x, digits = ...): the port's form is show(IOContext(io, :digits => d), MIME"text/plain"(), x)
_mr_iodigits(io::IO) = _dig_nt(get(io, :digits, nothing))
Base.show(io::IO, ::MIME"text/plain", x::Union{Matreg,MatregSummary}) = matreg_print(io, x; digits=_mr_iodigits(io))

# ---------------------------------------------------------------- confint

"""
    matreg_confint(x::Matreg; level=nothing, digits=nothing) -> MatregConfint

R's `confint()` for a `matreg` fit: Wald-type confidence intervals for the coefficients (t-based for models fitted
with `n`, normal-based for models fitted with `V`). `level` defaults to the level used when fitting.
"""
function matreg_confint(x::Matreg; level=nothing, digits=nothing, parm=nothing)
    lv = _mr_level(level === nothing ? x.level : level)
    d = _mr_digits(_mr_xdigits(x), digits)
    crit = x.test == "t" ? _MMD.quantile(_MMD.TDist(x.df_residual), 1 - lv / 2) : _MMD.quantile(_MMD.Normal(), 1 - lv / 2)
    beta = Float64.(x.tab.beta); se = Float64.(x.tab.se)
    tab = hcat(beta, beta .- crit .* se, beta .+ crit .* se); rn = String.(x.rownames)
    # R: confint.matreg(object, parm, level, digits): `parm` is accepted and not used
    MatregConfint(tab, rn, d)
end

function matreg_print(io::IO, x::MatregConfint; digits=nothing)
    d = _mr_digits(x.digits, digits)
    print(io, "\n")
    _print_matrix(io, x.rownames, ["estimate", "ci.lb", "ci.ub"],
                  [_rfmtx.(x.tab[:, 1], d.est), _rfmtx.(x.tab[:, 2], d.ci), _rfmtx.(x.tab[:, 3], d.ci)]; gap=1)
    print(io, "\n")
    nothing
end
Base.show(io::IO, ::MIME"text/plain", x::MatregConfint) = matreg_print(io, x; digits=_mr_iodigits(io))

# ---------------------------------------------------------------- predict

# R: adist(a, b, costs = c(ins = 1, sub = Inf, del = Inf)): insertions only
function _mr_adist_ins(a::AbstractString, b::AbstractString)
    ca = collect(a); i = 1
    for ch in b
        i <= length(ca) && ch == ca[i] && (i += 1)
    end
    i > length(ca) ? length(b) - length(a) : Inf
end

"""
    matreg_predict(x::Matreg, newmods; intercept=nothing, addx=false, level=nothing, adjust=false, digits=nothing,
                   transf=nothing, targs=nothing, vcov=false, names=nothing, colnames=nothing, rownames=nothing,
                   na_action="na.omit")

R's `predict()` for a `matreg` fit. `newmods` is a number or vector (R: a vector; element names via `names`) or a
matrix (dimnames via `colnames`/`rownames`; named columns are matched to the model's predictors as in R). Returns a
`MatregPredict`, or, when `vcov=true` and no `transf`, a [`MatregPredictVcov`](@ref): R's `list(pred, vcov)` (`pred` the `MatregPredict`,
`vcov` the matrix, `vcov_names` its dimnames).
"""
function matreg_predict(x::Matreg, newmods=nothing; intercept=nothing, addx::Bool=false, level=nothing, adjust::Bool=false,
                        digits=nothing, transf=nothing, targs=nothing, vcov::Bool=false, names=nothing, colnames=nothing,
                        rownames=nothing, na_action::AbstractString="na.omit")
    na_action in ("na.omit", "na.exclude", "na.fail", "na.pass") || throw(ArgumentError("Unknown 'na.action' specified under options()."))
    newmods === nothing && throw(ArgumentError("Argument 'newmods' must be specified."))
    int_spec = intercept !== nothing
    int_spec || (intercept = x.intercept)
    lv = _mr_level(level === nothing ? x.level : level)
    d = _mr_digits(_mr_xdigits(x), digits)
    rnames = nothing
    rown = String.(x.rownames)
    p = length(rown)
    newmods isa Union{Real,AbstractVector,AbstractMatrix} || throw(ArgumentError("Argument 'newmods' should be a vector or matrix."))
    eltype(newmods) <: Real || throw(ArgumentError("Argument 'newmods' should only contain numeric variables."))
    isvec = !(newmods isa AbstractMatrix)
    nm = isvec ? Float64.(vec([newmods;])) : Float64.(newmods)
    ncol = isvec ? 1 : size(nm, 2)
    singlemod = ncol == 1 && ((!x.intercept && p == 1) || (x.intercept && p == 2))
    if singlemod
        Xn = reshape(isvec ? nm : vec(nm), :, 1)
        rnames = isvec ? names : rownames
    else
        if isvec || size(nm, 1) == 1
            Xn = reshape(isvec ? nm : vec(nm), 1, :)
            xcn = isvec ? names : colnames
            isvec || (rnames = rownames)
        else
            Xn = nm
            xcn = colnames; rnames = rownames
        end
        if xcn !== nothing && all(!=(""), xcn)
            mod = x.intercept ? rown[2:end] : rown
            pos = Int[]
            for cn in xcn
                dd = [_mr_adist_ins(String(cn), m) for m in mod]
                all(isinf, dd) && throw(ArgumentError("Could not find variable '$cn' in the model."))
                hits = findall(==(minimum(dd)), dd)
                length(hits) > 1 && throw(ArgumentError("Could not match up variable '$cn' uniquely to a variable in the model."))
                push!(pos, hits[1])
            end
            if !allunique(pos)
                dups = unique([String(xcn[i]) for i in eachindex(pos) if pos[i] in pos[1:i-1]])
                throw(ArgumentError("Found multiple matches for the same variable name (" * join(dups, ", ") * ")."))
            end
            if length(pos) != length(mod)
                nomatch = [mod[i] for i in eachindex(mod) if !(i in pos)]
                length(nomatch) > 3 && throw(ArgumentError("Argument 'newmods' does not specify values for these variables: " * join(nomatch[1:3], ", ") * ", ..."))
                length(nomatch) > 1 && throw(ArgumentError("Argument 'newmods' does not specify values for these variables: " * join(nomatch, ", ")))
                throw(ArgumentError("Argument 'newmods' does not specify values for this variable: " * nomatch[1]))
            end
            Xn = Xn[:, sortperm(pos)]
        end
    end
    if !singlemod && size(Xn, 2) == p
        int_spec && @warn "Arguments 'intercept' ignored when 'newmods' includes 'p' columns."
    elseif x.intercept
        Xn = hcat(fill(intercept ? 1.0 : 0.0, size(Xn, 1)), Xn)
    end
    size(Xn, 2) == p || throw(ArgumentError("Dimensions of 'newmods' ($(size(Xn, 2))) do not the match dimensions of the model ($p)."))
    k = size(Xn, 1)
    b0 = Float64.(x.tab.beta); vb0 = Matrix{Float64}(x.vb)
    pred = fill(NaN, k); vpred = fill(NaN, k)
    for i in 1:k
        xi = Xn[i, :]; z = xi .== 0
        beta = copy(b0); beta[z] .= 0
        pred[i] = sum(xi .* beta)
        vb = copy(vb0); vb[z, :] .= 0; vb[:, z] .= 0
        vpred[i] = (xi' * vb * xi)[1]
    end
    tail = lv / (adjust ? 2k : 2)
    crit = x.test == "t" ? _MMD.quantile(_MMD.TDist(x.df_residual), 1 - tail) : _MMD.quantile(_MMD.Normal(), 1 - tail)
    vpred[vpred .< 0] .= NaN
    se = sqrt.(vpred)
    ci_lb = pred .- crit .* se; ci_ub = pred .+ crit .* se
    if vcov
        M = Xn * vb0 * Xn'
        vcp = (M .+ M') ./ 2
        for i in 1:k; vcp[i, i] = se[i]^2; end
    end
    do_transf = transf !== nothing
    if do_transf
        f = targs === nothing ? transf : (v -> _apptransf(transf, (v,), targs)[1])
        pred = Float64.(f.(pred)); se = fill(NaN, k)
        ci_lb = Float64.(f.(ci_lb)); ci_ub = Float64.(f.(ci_ub))
    end
    for i in 1:k   # R: .psort()
        if !isnan(ci_lb[i]) && !isnan(ci_ub[i]) && ci_lb[i] > ci_ub[i]
            ci_lb[i], ci_ub[i] = ci_ub[i], ci_lb[i]
        end
    end
    slab = rnames === nothing ? string.(1:k) : string.(collect(rnames))
    vnames = copy(slab)
    (k == 1 && rnames === nothing) && (slab = [""])
    keep = na_action == "na.omit" ? .!isnan.(pred) : trues(k)
    # R: na.fail tests any(!x$not.na); matreg fits have no 'not.na', so it never fails.
    out = MatregPredict(pred[keep], se[keep], ci_lb[keep], ci_ub[keep], addx ? reshape(Xn[keep, :], :, p) : nothing,
                        addx ? rown : String[], slab[keep], d, do_transf, x.test != "z" ? Float64(x.df_residual) : nothing)
    (vcov && !do_transf) && return MatregPredictVcov(RmaList((pred=out, vcov=vcp[keep, keep]), "list"), vnames[keep])
    out
end

"""
    MatregPredictVcov

R: the `list(pred = <predict.matreg>, vcov = <vcovmat>)` that `predict(<matreg>, vcov = TRUE)` returns (no `transf`).
`x.pred` and `x.vcov` are R's two elements; `x.vcov_names` holds the dimnames of `vcov`. It prints as R prints the list.
"""
struct MatregPredictVcov
    rl::RmaList
    vcov_names::Vector{String}
end
function Base.getproperty(x::MatregPredictVcov, s::Symbol)
    s === :rl && return getfield(x, :rl)
    s === :vcov_names && return getfield(x, :vcov_names)
    return getproperty(getfield(x, :rl), s)
end
Base.propertynames(x::MatregPredictVcov, private::Bool=false) = (keys(getfield(x, :rl))..., :vcov_names)
Base.keys(x::MatregPredictVcov) = keys(getfield(x, :rl))
Base.haskey(x::MatregPredictVcov, s::Symbol) = haskey(getfield(x, :rl), s)
Base.getindex(x::MatregPredictVcov, s) = getfield(x, :rl)[s]
Base.length(x::MatregPredictVcov) = length(getfield(x, :rl))
Base.iterate(x::MatregPredictVcov, st...) = iterate(getfield(x, :rl), st...)
Base.show(io::IO, m::MIME"text/plain", x::MatregPredictVcov) = show(io, m, getfield(x, :rl))
Base.show(io::IO, x::MatregPredictVcov) = show(io, getfield(x, :rl))

function matreg_print(io::IO, x::MatregPredict; digits=nothing)
    d = _mr_digits(x.digits, digits)
    cn = ["pred", "se", "ci.lb", "ci.ub"]
    cols = Vector{Float64}[x.pred, x.se, x.ci_lb, x.ci_ub]
    nbefore = 4
    if x.X !== nothing
        append!(cn, "X." .* x.X_colnames)
        append!(cols, [x.X[:, j] for j in 1:size(x.X, 2)])
        nbefore = 5
    end
    isempty(_slabs(x)) && throw(ArgumentError("All values are NA."))
    if x.transf
        deleteat!(cn, 2); deleteat!(cols, 2)
    end
    nfmt = nbefore - x.transf    # R: seq_len(min.pos - 1), min.pos = slab.pos - transf.true
    key = Dict("pred" => :est, "se" => :se, "ci.lb" => :ci, "ci.ub" => :ci)
    strs = [j <= nfmt ? _rfmtx.(cols[j], getproperty(d, get(key, cn[j], :est))) : _rformat_num(cols[j]) for j in eachindex(cn)]
    print(io, "\n")
    _print_matrix(io, _slabs(x), cn, [String.(s) for s in strs]; gap=1)
    print(io, "\n")
    nothing
end
Base.show(io::IO, ::MIME"text/plain", x::MatregPredict) = matreg_print(io, x)

# ---------------------------------------------------------------- R generics for matreg fits (methods.matreg.r)
# R users call coef(), vcov(), confint(), predict(), logLik(), AIC(), BIC(), sigma() and summary() on a matreg fit;
# these route to the matreg_* functions above and in matreg.jl.

"R's `sigma()` generic (the residual standard deviation of a fit)."
function sigma end

"""
    coef(x::Matreg)
    vcov(x::Matreg)
    confint(x::Matreg; level, digits)
    predict(x::Matreg, newmods; intercept, addx, level, adjust, digits, ...)
    AIC(x::Matreg, others...; correct=false, REML=false, names), BIC(x::Matreg, others...; REML=false, names), sigma(x::Matreg; REML=true)
    summary(x::Matreg; digits)

R's methods for `matreg` objects (see [`matreg_coef`](@ref), [`matreg_vcov`](@ref), [`matreg_confint`](@ref),
[`matreg_predict`](@ref), [`matreg_AIC`](@ref), [`matreg_BIC`](@ref), [`matreg_sigma`](@ref),
[`matreg_summary`](@ref)).
"""
coef(x::Matreg) = matreg_coef(x)
vcov(x::Matreg) = matreg_vcov(x)
confint(x::Matreg; kwargs...) = matreg_confint(x; kwargs...)
function predict(x::Matreg, newmods=nothing; kwargs...)
    kw = Dict{Symbol,Any}(kwargs)
    nm = pop!(kw, :newmods, newmods)
    return matreg_predict(x, nm; kw...)
end
AIC(x::Matreg, others::Matreg...; kwargs...) = matreg_AIC(x, others...; kwargs...)
BIC(x::Matreg, others::Matreg...; kwargs...) = matreg_BIC(x, others...; kwargs...)
sigma(x::Matreg; REML::Bool=true) = matreg_sigma(x; REML=REML)
Base.summary(x::Matreg; digits=nothing) = matreg_summary(x; digits=digits)
