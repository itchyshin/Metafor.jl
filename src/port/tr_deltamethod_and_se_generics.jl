# SPDX-License-Identifier: GPL-2.0-only
#
# Translation group "deltamethod and se generics", translated from metafor 5.3-4 (pinned commit 0031b3e):
# deltamethod.r (deltamethod, coef.deltamethod, vcov.deltamethod), print.deltamethod.r, and se.r
# (se, se.default, se.rma). Original R code Copyright (C) Wolfgang Viechtbauer; GPL-2.0-or-later.
#
# HOW THIS FILE IS INCLUDED: inside `module Metafor`, after print_s5.jl, uni_methods.jl, rma_mh_peto.jl,
# rma_mv.jl, selmodel.jl and glmm_methods.jl (it extends `coef`, `vcov` and `se`). Not yet included.
#
# Conventions: `fun` with one argument receives the coefficient vector; `fun` with p arguments receives the p
# coefficients positionally (R: do.call(fun, as.list(coef)) with names(coef) <- formalArgs(fun)). `fun` may return
# a number, a real vector, a NamedTuple or a NamedVec (names become the row names). R's calculus::derivative /
# calculus::hessian are translated (`_dm_gradient`, `_dm_hessian`, `_dm_dnum`; JLFIX12 replaced an earlier generic
# finite-difference stand-in). The digits stored with the fit (R: `x$digits`) are used
# unless `digits` is given.

using LinearAlgebra: diag, tr, kron
using Distributions: ccdf

"""
    DeltaMethod

Result of [`deltamethod`](@ref) (R class `deltamethod`): `tab` (NamedTuple with `rownames`, `coef`, `se`, `zval`,
`pval`, `ci_lb`, `ci_ub`), `vcov`, `vcov_names` (`nothing` when `fun` returned no names), `level`, `digits`, `test`.
"""
struct DeltaMethod
    tab::NamedTuple
    vcov::Matrix{Float64}
    vcov_names::Union{Nothing,Vector{String}}
    level::Float64
    digits::NamedTuple
    test::String
end

# ---------------------------------------------------------------- R helpers

_dm_ischar(x) = x isa AbstractString || (x isa AbstractVector && eltype(x) <: AbstractString)
_dm_isvector(x) = x isa Real || (x isa AbstractVector && eltype(x) <: Real) || _dm_ischar(x)   # R: .is.vector()

# R: isSymmetric.matrix() (tol = 100 * eps, pre-test of rows 1, 2, n-1, n with tol1 = 8 * tol); all.equal() counts only
# the elements that differ (_mv_issymmetric, rma_mv.jl)
_dm_issymmetric(m::AbstractMatrix) = _mv_issymmetric(Matrix{Float64}(m))

# ---------------------------------------------------------------- calculus::derivative / calculus::hessian (JLFIX12)
# Translated from the R package calculus 1.1.0 (D.num, hessian; Emanuele Guidotti, GPL-3), as metafor's deltamethod()
# calls them: derivative(fun, var=coef, drop=FALSE) for the gradient, hessian(fun, var=coef, accuracy=4) for the
# Hessian and derivative(fun, var=coef, order=<orders>, accuracy=4) for the third derivatives. The step is
# h = (eps^(1/3))^(1/sum(order)) * |x0| (h itself when |x0| < eps^(2/3)), the weights solve calculus' Vandermonde
# system, and the stencil is the tensor product over the differentiated coordinates (first one varying fastest).

_dm_pow(x::Float64, y::Float64) = ccall(:pow, Float64, (Float64, Float64), x, y)   # C pow(), as R's ^

function _dm_steps(x0::Vector{Float64}, sumd::Int)
    h = _dm_pow(_dm_pow(eps(Float64), 1 / 3), 1 / sumd)
    tiny = _dm_pow(eps(Float64), 2 / 3)
    return [abs(h * x) + h * (abs(x) < tiny ? 1.0 : 0.0) for x in x0]
end

# calculus C.i(i, d): solve(m, k), m[a, b] = i[b]^(a - 1), k = unit vector at d + 1
function _dm_weights(d::Int, acc::Int=4)
    imax = Int(fld(d + acc - 1, 2))
    offs = collect(-imax:imax); n = length(offs)
    m = [_dm_pow(Float64(offs[b]), Float64(a - 1)) for a in 1:n, b in 1:n]
    k = zeros(n); k[d + 1] = 1.0
    # R: solve(m, k) (LAPACK dgesv). The weight of the central point of an odd derivative is a rounding residue (about
    # 1e-16, not 0), and its sign decides whether a function that is infinite at the coefficients gives Inf or NaN. Where
    # R's own libraries are in use (MvROrder: macOS arm64) the system is solved by them.
    return offs, (MvROrder.ON[] ? vec(MvROrder.solve(m, reshape(k, :, 1))) : m \ k)
end

# R's x %*% y: R's own loop (matprod) when x or y holds an Inf or NaN, DGEMM/DGEMV otherwise. That loop is compiled with
# fused multiply-add on macOS arm64 (checked against live R: every element of a product with one Inf row, the finite rows
# included, is the fma sum), so the finite rows of a block with an Inf row are not those of the plain loop of MvROrder.
function _dm_matprod(x::AbstractMatrix{Float64}, y::AbstractMatrix{Float64})
    (isempty(x) || isempty(y) || (all(isfinite, x) && all(isfinite, y))) && return MvROrder.mm(x, y)
    n, k = size(x); m = size(y, 2)
    z = Matrix{Float64}(undef, n, m)
    for i in 1:n, j in 1:m
        s = 0.0
        for kk in 1:k
            s = fma(x[i, kk], y[kk, j], s)
        end
        z[i, j] = s
    end
    return z
end

# calculus::einstein(F.i, C.1, C.2, ...) in R's order of operations (MvROrder: macOS arm64): the function values are an
# array with the function's elements first, one dimension per stencil, then (`rest`) the coordinates or pairs; each
# stencil in turn is moved last and summed with R's `x %*% y`, all rows in one call, so that the rounding is R's.
function _dm_einstein(F::Array{Float64}, weights)
    for c in weights
        nd = ndims(F)
        dims = size(F)
        G = permutedims(F, (1, 3:nd..., 2))
        z = _dm_matprod(reshape(G, :, dims[2]), reshape(c, :, 1))
        F = reshape(z, (dims[1], dims[3:nd]...))
    end
    return F
end

_dm_scale(d::Int, h::Float64) = factorial(d) / MvROrder.rpow(h, Float64(d))

# derivative of order `d` in each coordinate separately (D.num with one order), q by p
function _dm_each_r(f, x0::Vector{Float64}, q::Int, d::Int, h::Vector{Float64}, acc::Int=4)
    p = length(x0)
    offs, c = _dm_weights(d, acc)
    F = zeros(q, length(offs), p)
    for j in 1:p, (b, o) in enumerate(offs)
        x = copy(x0); x[j] = x[j] + o * h[j]
        F[:, b, j] = f(x)
    end
    G = _dm_einstein(F, (c,))
    for j in 1:p
        G[:, j] = _dm_scale(d, h[j]) .* G[:, j]
    end
    return G
end

# mixed second derivatives of all pairs of coordinates (D.num with cross = TRUE), q by number of pairs
function _dm_cross_r(f, x0::Vector{Float64}, q::Int, h::Vector{Float64}, acc::Int=4)
    p = length(x0)
    offs, c = _dm_weights(1, acc)
    n = length(offs)
    pairs = [(wi, wj) for wj in 1:(p - 1) for wi in (wj + 1):p]
    F = zeros(q, n, n, length(pairs))
    for (k, (wi, wj)) in enumerate(pairs), b in 1:n, a in 1:n
        x = copy(x0)
        x[wi] = x[wi] + offs[a] * h[wi]; x[wj] = x[wj] + offs[b] * h[wj]
        F[:, a, b, k] = f(x) ./ (h[wi] * h[wj])
    end
    return pairs, _dm_einstein(F, (c, c))
end

# one derivative of orders `d`, one per coordinate (D.num with a vector of orders)
function _dm_mixed_r(f, x0::Vector{Float64}, d::Vector{Int}, acc::Int=4)
    h = _dm_steps(x0, sum(d))
    w = findall(>(0), d)
    stencils = [_dm_weights(d[j], acc) for j in w]
    dims = Tuple(length(st[1]) for st in stencils)
    F = nothing
    for I in CartesianIndices(dims)
        x = copy(x0)
        for (t, j) in enumerate(w)
            x[j] = x[j] + stencils[t][1][I[t]] * h[j]
        end
        v = f(x)
        F === nothing && (F = zeros(length(v), dims...))
        F[:, I] = v
    end
    return foldl(*, [_dm_scale(d[j], h[j]) for j in eachindex(d)]) .* _dm_einstein(F, [st[2] for st in stencils])
end

# D.num(): derivative of orders `d` (one per coordinate) at x0; `cross`: the mixed (1, 1) derivative of coordinates
# (wi, wj) with the function values divided by h_wi * h_wj before the sum, as calculus does for its Hessian
function _dm_dnum(f, x0::Vector{Float64}, d::Vector{Int}; acc::Int=4, pair=nothing)
    (MvROrder.ON[] && pair === nothing) && return _dm_mixed_r(f, x0, d, acc)
    h = _dm_steps(x0, sum(d))
    w = findall(>(0), d)
    isempty(w) && (w = [1])
    stencils = [_dm_weights(d[j], acc) for j in w]
    dims = [length(st[1]) for st in stencils]
    total = nothing
    for I in CartesianIndices(Tuple(dims))
        x = copy(x0)
        wt = 1.0
        for (t, j) in enumerate(w)
            o, c = stencils[t]
            x[j] = x[j] + o[I[t]] * h[j]
            wt *= c[I[t]]
        end
        v = f(x)
        pair === nothing || (v = v ./ (h[w[1]] * h[w[2]]))
        term = v .* wt
        total = total === nothing ? term : total .+ term
    end
    pair === nothing || return total                                   # calculus: s = prod(factorial(d)) = 1
    s = 1.0
    for j in eachindex(d)
        s *= factorial(d[j]) / _dm_pow(h[j], Float64(d[j]))
    end
    return s .* total
end

function _dm_gradient(f, x0::Vector{Float64}, q::Int)
    MvROrder.ON[] && return _dm_each_r(f, x0, q, 1, _dm_steps(x0, 1))
    p = length(x0)
    g = zeros(q, p)
    for j in 1:p
        h = _dm_steps(x0, 1)
        offs, c = _dm_weights(1)
        total = nothing
        for (o, cc) in zip(offs, c)
            x = copy(x0); x[j] = x[j] + o * h[j]
            term = f(x) .* cc
            total = total === nothing ? term : total .+ term
        end
        g[:, j] = (1 / _dm_pow(h[j], 1.0)) .* total
    end
    return g
end

function _dm_hessian(f, x0::Vector{Float64}, q::Int; acc::Int=4, stepsize=nothing)
    p = length(x0)
    H = zeros(q, p, p)
    # calculus: a given `stepsize` is used for every coordinate; otherwise eps^(1/3) scaled as in _dm_steps
    hd = stepsize === nothing ? _dm_steps(x0, 2) : fill(Float64(stepsize), p)
    if MvROrder.ON[]
        ii = _dm_each_r(f, x0, q, 2, hd, acc)
        for j in 1:p
            H[:, j, j] = ii[:, j]
        end
        if p > 1
            pairs, ij = _dm_cross_r(f, x0, q, hd, acc)
            for (k, (wi, wj)) in enumerate(pairs)
                H[:, wi, wj] = ij[:, k]; H[:, wj, wi] = ij[:, k]
            end
        end
        return H
    end
    offs, c = _dm_weights(2, acc)
    for j in 1:p
        total = nothing
        for (o, cc) in zip(offs, c)
            x = copy(x0); x[j] = x[j] + o * hd[j]
            term = f(x) .* cc
            total = total === nothing ? term : total .+ term
        end
        H[:, j, j] = (2 / _dm_pow(hd[j], 2.0)) .* total
    end
    offs1, c1 = _dm_weights(1, acc)
    for wj in 1:(p - 1), wi in (wj + 1):p
        total = nothing
        for (b, cb) in zip(offs1, c1), (a, ca) in zip(offs1, c1)     # first grid coordinate (w.i) varies fastest
            x = copy(x0)
            x[wi] = x[wi] + a * hd[wi]; x[wj] = x[wj] + b * hd[wj]
            term = (f(x) ./ (_dm_pow(hd[wi], 1.0) * _dm_pow(hd[wj], 1.0))) .* (ca * cb)
            total = total === nothing ? term : total .+ term
        end
        H[:, wi, wj] = total; H[:, wj, wi] = total
    end
    return H
end

# R: x %*% y and sum(diag(x)), in R's order where R's libraries are in use
_dm_mm(x, y) = MvROrder.ON[] ? _dm_matprod(x, y) : x * y
_dm_mm(x, y, z...) = _dm_mm(_dm_mm(x, y), z...)
# R: crossprod(x, y) (DGEMV 'T' with x as the matrix; not t(x) %*% y, which has y as the matrix)
_dm_crossprod(x, y) = MvROrder.ON[] ? MvROrder.crossprod(x, y) : permutedims(x) * y
_dm_tr(x) = foldl(+, diag(x))

# ---------------------------------------------------------------- coefficients of a model

_dm_isrma(x) = x isa Rma

function _dm_names(x)
    for s in (:coefnames, :xnames, :beta_names)
        s in propertynames(x) && return String.(getproperty(x, s))
    end
    return [string(i) for i in eachindex(_betav(x))]
end

function _dm_model(x)
    if _dm_isrma(x)
        return _betav(x), Matrix{Float64}(x.vb)        # R: coef(x)$beta / vcov(x)$beta for rma.ls
    end
    cf = try coef(x) catch; throw(ArgumentError("Cannot extract coefficients via coef() from 'x'.")) end
    vc = try vcov(x) catch; throw(ArgumentError("Cannot extract var-cov matrix via vcov() from 'x'.")) end
    (cf isa NamedTuple && first(keys(cf)) === :beta) && (cf = cf.beta)
    (vc isa NamedTuple && first(keys(vc)) === :beta) && (vc = vc.beta)
    cf isa NamedVec && (cf = cf.values)
    return Float64.(collect(cf)), vc
end

_dm_islogical(v) = v isa Bool || (v isa AbstractVector && !isempty(v) && all(e -> e isa Bool, v)) ||
                   (v isa NamedVec && !isempty(v.values) && all(e -> e isa Bool, v.values)) ||
                   (v isa NamedTuple && !isempty(v) && all(e -> e isa Bool, values(v)))

function _dm_atomic(v)
    v isa Bool && return [Float64(v)], nothing
    v isa Real && return [Float64(v)], nothing
    v isa NamedVec && eltype(v.values) <: Real && return Float64.(v.values), String.(v.names)
    if v isa NamedTuple
        all(e -> e isa Real, values(v)) || return nothing
        return Float64[e for e in values(v)], [String(k) for k in keys(v)]
    end
    (v isa AbstractVector && all(e -> e isa Real, v)) && return Float64.(v), nothing
    return nothing
end

_dm_nargs(fun) = (m = first(methods(fun)); String.(Base.method_argnames(m)[2:end]))

# ---------------------------------------------------------------- deltamethod

"""
    deltamethod(x, vcov=nothing; fun, order=1, level=nothing, H0=0, digits=nothing) -> DeltaMethod

Translation of R's `deltamethod()`: (co)variances of `fun(coef)` by the (multivariate) delta method with `order` = 1, 2
or 3 terms. `x` is a coefficient vector (then `vcov` is required: a matrix, or a vector of variances) or a fitted
model (its `coef`/`vcov` are used; for location-scale models the beta part).
"""
function deltamethod(x, vcov=nothing; fun=nothing, order=1, level=nothing, H0=0, digits=nothing)
    fun === nothing && throw(ArgumentError("argument \"fun\" is missing, with no default"))   # R's own text
    fun isa Function || throw(ArgumentError("Argument 'fun' must be a function."))
    order in (1, 2, 3) || throw(ArgumentError("Argument 'order' must be equal to 1, 2, or 3."))
    if _dm_isvector(x)
        coef0 = _dm_ischar(x) ? (x isa AbstractString ? [String(x)] : String.(collect(x))) : x isa Real ? [Float64(x)] : Float64.(collect(x))
        vcov === nothing && throw(ArgumentError("Must specify the 'vcov' argument when 'x' is a vector."))
    else
        vcov !== nothing && @warn "Argument 'vcov' ignored when 'x' is a model object."
        coef0, vcov = _dm_model(x)
    end
    if _dm_isrma(x)
        d = _rdigits(_fit_digits(x))      # R: x$digits
        digits = digits === nothing ? d : _rdigits(digits isa Integer ? digits : merge(d, NamedTuple(digits)))
        level === nothing && (level = x.level)
    else
        if digits === nothing
            digits = (est=4, se=4, test=4, pval=4, ci=4)
        elseif digits isa Real || (digits isa AbstractVector && length(digits) == 1)
            dd = digits isa Real ? digits : digits[1]
            digits = (est=dd, se=dd, test=dd, pval=dd, ci=dd)
        elseif length(digits) == 1
            dd = first(values(digits))
            digits = (est=dd, se=dd, test=dd, pval=dd, ci=dd)
        else
            digits = NamedTuple(digits)
        end
        level === nothing && (level = 95)
    end

    (vcov isa NamedTuple || vcov isa Tuple || vcov isa AbstractDict || (vcov isa AbstractArray && ndims(vcov) > 2) ||
     (vcov isa AbstractVector && !(eltype(vcov) <: Real))) && throw(ArgumentError("Argument 'vcov' is not a matrix."))
    V = vcov isa Real ? fill(Float64(vcov), 1) : Float64.(vcov)
    if V isa AbstractVector || size(V, 1) == 1 || size(V, 2) == 1
        v = vec(V); V = zeros(length(v), length(v))
        for i in eachindex(v); V[i, i] = v[i]; end
    end
    size(V, 1) == size(V, 2) || throw(ArgumentError("Argument 'vcov' must be a square matrix."))
    V = Matrix{Float64}(V)
    _dm_issymmetric(V) || throw(ArgumentError("Argument 'vcov' must be a symmetric matrix."))

    p = length(coef0); pv = size(V, 1)
    p == pv || throw(ArgumentError("Length of the 'coef' vector ($p) does not match the dimensions of 'vcov' ($(pv)x$(pv))."))

    args = _dm_nargs(fun)
    if length(args) == 1
        call = v -> fun(copy(v))
    else
        length(args) == p || throw(ArgumentError("Number of function arguments ($(length(args))) does not match the number of coefficients ($p)."))
        call = v -> fun(v...)
    end
    r0 = try call(coef0) catch; throw(ArgumentError("Error when applying the function to the coefficient(s).")) end
    at = _dm_atomic(r0)
    (at === nothing && !_dm_ischar(r0)) && throw(ArgumentError("Specified function does not return an atomic vector."))
    # R: a character 'x' is an atomic vector, so it gets this far; calculus::derivative() then stops on it
    (_dm_ischar(x) || at === nothing) && throw(ArgumentError("Error when computing the gradient."))
    # R: a function that returns logical values passes the atomic check, then calculus::derivative() stops on it
    _dm_islogical(r0) && throw(ArgumentError("Error when computing the gradient."))
    coef_transf, tnames = at
    q = length(coef_transf)
    # R: sqrt(-1) and the like give NaN (with a warning); Julia throws a DomainError. For a function with one value the
    # whole of R's result is that NaN, so it is used; with several values R's other elements stay finite, which is not
    # known here, so the error stands.
    f = v -> try
        _dm_atomic(call(v))[1]
    catch e
        (e isa DomainError && q == 1) ? [NaN] : rethrow()
    end

    grad = try
        _dm_gradient(f, coef0, q)
    catch
        throw(ArgumentError("Error when computing the gradient."))
    end
    Hessian = zeros(q, p, p)
    if order >= 2
        Hessian = try
            _dm_hessian(f, coef0, q)
        catch
            throw(ArgumentError("Error when computing the Hessian."))
        end
    end
    Third = fill(NaN, q, p, p, p)
    if order == 3
        for i in 1:p, j in i:p, k in j:p
            o = zeros(Int, p); o[i] += 1; o[j] += 1; o[k] += 1
            val = try _dm_dnum(f, coef0, o) catch; throw(ArgumentError("Error when computing the third-derivative tensor.")) end
            length(val) == q || throw(ArgumentError("Incorrect length of the computed third derivatives."))
            for (a, b, c) in unique([(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)])
                Third[:, a, b, c] = val
            end
        end
    end

    H0v = H0 isa Real ? [Float64(H0)] : Float64.(collect(H0))
    length(H0v) == 1 && (H0v = fill(H0v[1], q))
    length(H0v) == q || throw(ArgumentError("Length of the 'H0' argument ($(length(H0v))) does not match the number of transformed coefficients ($q)."))

    lvl = _level(level)

    local Vt
    if order == 1 || order == 2
        Vt = _dm_mm(grad, V, permutedims(grad))
    end
    if order == 2
        for a in 1:q, b in a:q
            Ha = Hessian[a, :, :]; Hb = Hessian[b, :, :]
            val = Vt[a, b] + 1 / 2 * _dm_tr(_dm_mm(Ha, V, Hb, V))
            Vt[a, b] = val; Vt[b, a] = val
        end
    end
    if order == 3
        Vt = fill(NaN, q, q)
        u = fill(NaN, q, p)
        for a in 1:q, k in 1:p
            u[a, k] = foldl(+, Third[a, :, :, k] .* V)
        end
        K3 = kron(V, kron(V, V))
        for a in 1:q, b in a:q
            ga = grad[a:a, :]; gb = grad[b:b, :]
            Ha = Hessian[a, :, :]; Hb = Hessian[b, :, :]
            Ta = reshape(Third[a, :, :, :], :, 1); Tb = reshape(Third[b, :, :, :], :, 1)
            ua = u[a:a, :]; ub = u[b:b, :]
            term11 = _dm_mm(ga, V, permutedims(gb))[1]
            term22 = 1 / 2 * _dm_tr(_dm_mm(Ha, V, Hb, V))
            term13 = 1 / 2 * (_dm_mm(ga, V, permutedims(ub))[1] + _dm_mm(gb, V, permutedims(ua))[1])
            term33 = _dm_crossprod(Ta, _dm_mm(K3, Tb))[1] / 6 + _dm_mm(ua, V, permutedims(ub))[1] / 4
            Vt[a, b] = term11 + term22 + term13 + term33
            Vt[b, a] = Vt[a, b]
        end
    end

    crit = quantile(Normal(), 1 - lvl / 2)      # R: qnorm(level/2, lower.tail = FALSE)
    dVt = diag(Vt)
    any(<(0), dVt) && @warn "NaNs produced"          # R: se.transf <- sqrt(diag(vcov.transf))
    se_t = [v < 0 ? NaN : sqrt(v) for v in dVt]
    zval = (coef_transf .- H0v) ./ se_t
    pval = 2 .* ccdf.(Normal(), abs.(zval))
    rn = tnames === nothing ? [string(i) for i in 1:q] : tnames
    tab = (rownames=rn, coef=coef_transf, se=se_t, zval=zval, pval=pval,
           ci_lb=coef_transf .- crit .* se_t, ci_ub=coef_transf .+ crit .* se_t)
    DeltaMethod(tab, Vt, tnames, lvl, digits, "z")
end

"`coef(x::DeltaMethod)`: the transformed coefficients as a NamedVec (R: coef.deltamethod)."
coef(x::DeltaMethod) = NamedVec(copy(x.tab.rownames), copy(x.tab.coef))

"""
`vcov(x::DeltaMethod)`: var-cov matrix of the transformed coefficients (R: vcov.deltamethod). As in R, the matrix
carries the names of the transformed coefficients as row and column names (an `RArray`) when the function returns
names, and is a plain matrix otherwise.
"""
function vcov(x::DeltaMethod)
    x.vcov_names === nothing && return copy(x.vcov)
    return RArray(copy(x.vcov); dimnames=(x.vcov_names, x.vcov_names))
end

"`coef_deltamethod(x)` / `vcov_deltamethod(x)`: R's coef.deltamethod() / vcov.deltamethod() with their class check."
coef_deltamethod(x::DeltaMethod) = coef(x)
coef_deltamethod(x) = throw(ArgumentError("Argument 'object' must be an object of class \"deltamethod\"."))
vcov_deltamethod(x::DeltaMethod) = vcov(x)
vcov_deltamethod(x) = throw(ArgumentError("Argument 'object' must be an object of class \"deltamethod\"."))

# ---------------------------------------------------------------- print.deltamethod

function _dm_digits(x::DeltaMethod, digits)
    d = x.digits
    if digits === nothing
        (haskey(d, :pval) && d.pval <= 1) && (d = merge(d, (pval=2,)))
        return d
    end
    digits isa Integer && return _rdigits(digits)
    return _rdigits(merge(merge(_RDIGITS, d), NamedTuple(digits)))
end

"""
    print_deltamethod(io, x; digits=nothing, signif_stars=true, signif_legend=signif_stars)

What R's `print.deltamethod()` writes (including the blank lines of `.space()`).
"""
function print_deltamethod(io::IO, x::DeltaMethod; digits=nothing, signif_stars::Bool=true, signif_legend::Bool=signif_stars)
    d = _dm_digits(x, digits)
    t = x.tab
    cn = ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"]
    cols = [[_rfmtx(v, d.est) for v in t.coef], [_rfmtx(v, d.se) for v in t.se], [_rfmtx(v, d.test) for v in t.zval],
            [_rfmtp(v, d.pval) for v in t.pval], [_rfmtx(v, d.ci) for v in t.ci_lb], [_rfmtx(v, d.ci) for v in t.ci_ub]]
    if signif_stars
        push!(cn, ""); push!(cols, [_rsignif(v) for v in t.pval])
    end
    println(io)
    if length(t.coef) == 1
        _print_vector(io, cn, [c[1] for c in cols])
    else
        _print_matrix(io, Vector{String}(t.rownames), cn, cols; gap=2)
    end
    if signif_legend
        println(io)
        println(io, "---")
        println(io, "Signif. codes: ", " ", _SIGNIF_LEGEND)
    end
    println(io)
    nothing
end
print_deltamethod(io::IO, x; kw...) = throw(ArgumentError("Argument 'x' must be an object of class \"deltamethod\"."))
Base.show(io::IO, ::MIME"text/plain", x::DeltaMethod) = print_deltamethod(io, x)

# ---------------------------------------------------------------- se generic

"""
    se(object; type=nothing)

Standard errors of the model coefficients (R: `se`). For `Rma` objects (R: `se.rma`): a NamedVec, or for
location-scale models `(beta=, alpha=)` and for selection models `(beta=, delta=)`; `type` = "beta", "alpha" or
"delta" returns that part only. Other objects (R: `se.default`): `sqrt.(diag(vcov(object)))`.
"""
function se(x::Rma; type=nothing)
    sev = Float64.(collect(x.se isa Number ? [x.se] : x.se))
    ses = (x isa RmaMh || x isa RmaPeto) ? sev : NamedVec(_dm_names(x), sev)   # rma.mh/peto beta has no row names
    (type !== nothing && String(type) == "beta") && return ses
    if x isa RmaLs
        sa = NamedVec(String.(x.alphanames), Float64.(collect(x.se_alpha)))
        (type !== nothing && String(type) == "alpha") && return sa
        return (beta=ses, alpha=sa)
    end
    if x isa RmaUniSelmodel
        nd = length(x.delta)
        sd = NamedVec(nd == 1 ? ["delta"] : ["delta.$i" for i in 1:nd], Float64.(collect(x.se_delta)))
        (type !== nothing && String(type) == "delta") && return sd
        return (beta=ses, delta=sd)
    end
    return ses
end

function se(x; kwargs...)
    msg = "Default method for extracting the standard errors does not work for such model objects."
    vb = try vcov(x; kwargs...) catch; throw(ArgumentError(msg)) end
    (vb isa AbstractMatrix && size(vb, 1) == size(vb, 2)) || throw(ArgumentError(msg))
    out = sqrt.(diag(Float64.(vb)))
    nm = x isa DeltaMethod ? x.vcov_names : nothing
    return nm === nothing ? out : NamedVec(nm, out)
end

"`se_rma(x)`: R's se.rma() with its class check."
se_rma(x::Rma; kwargs...) = se(x; kwargs...)
se_rma(x; kwargs...) = throw(ArgumentError("Argument 'object' must be an object of class \"rma\"."))
