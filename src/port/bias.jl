# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of trimfill.rma.uni(), regtest(), ranktest(), fsn(), tes(), hc.rma.uni(), hettest() and vif.rma()
# from the R package metafor 5.3-4 (pinned commit 0031b3e). Original R code Copyright (C) Wolfgang Viechtbauer,
# GPL (>= 2); this file is distributed with the package under GPL-2.0-only. See PROVENANCE-bias.md.
#
# This file is not included by Metafor.jl (the lead merges that); load it with
# `Base.include(Metafor, ".../bias.jl")`. Every function returns a `Dict{String,Any}` whose keys are R's
# element names (dots kept, e.g. "est.fsn"). R errors become `ErrorException`/`ArgumentError` with R's message,
# R warnings are sent to `@warn` with R's text.

using Distributions: Normal, Chisq, TDist, Binomial, Gamma, cdf, ccdf, quantile, pdf, logpdf
using Distributions.SpecialFunctions: gamma_inc, gamma
using Logging: with_logger, NullLogger, global_logger, ConsoleLogger

const _DIAG_EPS = eps(Float64)
const _DIAG_XMAX = floatmax(Float64)
const _N01 = Normal()

_diag_quiet(f) = with_logger(f, NullLogger())

# ---------------------------------------------------------------------------------------------- generic helpers
_diag_isrma(x) = x isa RmaUni || x isa RmaLs || x isa RmaMh || x isa RmaPeto || x isa RmaMv
function _diag_cls(x)
    x isa RmaLs && return "rma.ls"
    x isa RmaPeto && return "rma.peto"
    x isa RmaMh && return "rma.mh"
    x isa RmaMv && return "rma.mv"
    x isa RmaUni && return "rma.uni"
    return nothing
end
_diag_u(x::RmaLs) = x.uni
_diag_u(x::RmaUni) = x
_diag_tau2(x) = (t = x.tau2; t isa Number ? Float64(t) : Float64(first(t)))

function _diag_chkclass(x; must=nothing, notav=String[], notap=String[])
    cls = _diag_cls(x)
    cl = Dict("rma.ls" => ["rma.ls", "rma.uni", "rma"], "rma.mh" => ["rma.mh", "rma"], "rma.peto" => ["rma.peto", "rma"],
              "rma.mv" => (_is_robust_mv(x) ? ["robust.rma", "rma", "rma.mv"] : ["rma.mv", "rma"]), "rma.uni" => (cls == "rma.uni" ? _uni_rclass(x) : String[]))[cls]
    must !== nothing && !(must in cl) && error("Argument 'x' must be an object of class \"$must\".")
    for b in notap
        b in cl && error("Method not applicable to objects of class \"$(cl[1])\".")
    end
    for b in notav
        b in cl && error("Method not available for objects of class \"$(cl[1])\".")
    end
end

function _diag_nomethod(x, fn)
    cls = _diag_cls(x)
    if cls === nothing   # R: UseMethod() on something that is not a model object
        rcls = x isa AbstractString ? "character" :
               x isa Bool || (x isa AbstractVector && eltype(x) <: Bool) ? "logical" :
               x isa Integer || (x isa AbstractVector && eltype(x) <: Integer) ? "c('integer', 'numeric')" :
               x isa Real || (x isa AbstractVector && eltype(x) <: Union{Real,Missing,Nothing}) ? "c('double', 'numeric')" :
               x isa AbstractVector ? "list" : nothing
        rcls === nothing || error("no applicable method for '$fn' applied to an object of class \"$rcls\"")
        return
    end
    _is_robust_mv(x) && error("no applicable method for '$fn' applied to an object of class \"c('robust.rma', 'rma', 'rma.mv')\"")
    cls in ("rma.mh", "rma.peto", "rma.mv") && error("no applicable method for '$fn' applied to an object of class \"c('$cls', 'rma')\"")
end

_diag_vec(v) = Float64[ismissing(t) || t === nothing ? NaN : Float64(t) for t in (v isa Number ? [v] : v)]

# R: the 'x' argument of fsn(), regtest(), ranktest(), tes() and hettest() must be a vector of numbers (or a model)
function _diag_xvec(x)
    (x isa Number || x isa AbstractVector || x isa AbstractString) ||
        error("Argument 'x' must be a vector with estimates or an 'rma' model object.")
    xs = x isa Number ? [x] : x
    (x isa AbstractString || !all(t -> ismissing(t) || t === nothing || (t isa Real && !(t isa Bool)), xs)) &&
        error("The object/variable specified for the 'x' argument is not numeric.")
    return _diag_vec(xs)
end

# R: .getx() for the arguments of fsn(), regtest(), ranktest(), tes() and hettest(): a Symbol (or the name of a column)
# is read from 'data'
function _diag_getx(data, args...)
    cols = _fit_data(data)
    return map(((v, n),) -> v === nothing ? nothing : _fit_getx(v, cols, n), args)
end

# R: subset <- .chksubset(subset, k) and .getsubset(v, subset) for each v (nothing stays nothing)
function _diag_subset(subset, k, vs...)
    subset === nothing && return vs
    ix = _subset_idx(_fit_chk_subset(subset), k)
    return map(v -> v === nothing ? nothing : v[ix], vs)
end

function _diag_naomit(yi, vi; ni=nothing, extra=nothing, suffix="from the test.")
    has = isnan.(yi) .| isnan.(vi)
    ni === nothing || (has .|= isnan.(ni))
    extra === nothing || (has .|= isnan.(extra))
    if any(has)
        n = sum(has)
        keep = .!has
        yi = yi[keep]; vi = vi[keep]
        ni === nothing || (ni = ni[keep])
        extra === nothing || (extra = extra[keep])
        @warn "$n $(n > 1 ? "studies" : "study") with NAs omitted$(isempty(suffix) ? "." : " " * suffix)"
    end
    return yi, vi, ni, extra
end

_diag_wmean(x, w) = sum(x .* w) / sum(w)
_diag_rmax(a, b) = (isnan(a) || isnan(b)) ? NaN : max(a, b)
_diag_fit(yi, vi; kw...) = _diag_quiet(() -> rma_uni(yi, vi; kw...))
# the same where R calls rma.uni() without suppressWarnings(): the warnings of the refit reach the caller (regtest, fsn)
_diag_fit_loud(yi, vi; kw...) = rma_uni(yi, vi; kw...)
# R: sqrt() of a numeric vector: NaN for a negative element and one warning "NaNs produced" per call
function _diag_rsqrt(v::AbstractVector)
    any(x -> x < 0, v) && @warn "NaNs produced"
    return Float64[x < 0 ? NaN : sqrt(x) for x in v]
end

function _diag_match(v, choices)
    m = filter(c -> c == v, choices)
    isempty(m) && (m = filter(c -> startswith(c, v), choices))
    length(m) != 1 && error("'arg' should be one of " * join(["“$(c)”" for c in choices], ", "))
    return m[1]
end

_diag_trunc(v) = max(min(v, _DIAG_XMAX), -_DIAG_XMAX)

"""R's uniroot() including extendInt = "yes"/"downX"/"upX"; returns the root."""
function _diag_uniroot(f, lower, upper; extend="no", tol=_DIAG_EPS^0.25, maxiter=1000)
    lower < upper || error("lower < upper  is not fulfilled")
    flo = Float64(f(lower)); fup = Float64(f(upper))
    isnan(flo) && error("f.lower = f(lower) is NA")
    isnan(fup) && error("f.upper = f(upper) is NA")
    Sig = extend == "yes" ? nothing : extend == "downX" ? -1.0 : extend == "upX" ? 1.0 : 0.0
    fl, fu = _diag_trunc(flo), _diag_trunc(fup)
    doX = (Sig === nothing && fl * fu > 0) || (Sig !== nothing && (Sig * fl > 0 || Sig * fu < 0))
    it = 0
    if doX
        Delta(u) = 0.01 * max(1e-04, abs(u))
        if Sig === nothing
            d = [Delta(lower), Delta(upper)]
            while flo * fup > 0 && (isfinite(lower) || isfinite(upper))
                it += 1
                it > maxiter && error("no sign change found in $it iterations")
                if isfinite(lower)
                    ol, of = lower, flo
                    lower = lower - d[1]; flo = Float64(f(lower))
                    isnan(flo) && (lower = ol; flo = of; d[1] /= 4)
                end
                if isfinite(upper)
                    ou, of = upper, fup
                    upper = upper + d[2]; fup = Float64(f(upper))
                    isnan(fup) && (upper = ou; fup = of; d[2] /= 4)
                end
                d = 2 .* d
            end
        else
            delta = Delta(lower)
            while Sig * flo > 0
                it += 1
                it > maxiter && error("no sign change found in $it iterations")
                lower = lower - delta; flo = Float64(f(lower)); delta *= 2
            end
            delta = Delta(upper)
            while Sig * fup < 0
                it += 1
                it > maxiter && error("no sign change found in $it iterations")
                upper = upper + delta; fup = Float64(f(upper)); delta *= 2
            end
        end
    end
    sign(flo) * sign(fup) <= 0 || error(doX ? "did not succeed extending the interval endpoints for f(lower) * f(upper) <= 0" : "f() values at end points not of opposite sign")
    fcn(v) = (r = Float64(f(v)); isfinite(r) ? r : (r == -Inf ? -_DIAG_XMAX : _DIAG_XMAX))
    root, iter = _zeroin2(fcn, lower, upper, _diag_trunc(flo), _diag_trunc(fup), tol, maxiter)
    iter < 0 && @warn "_NOT_ converged in $maxiter iterations"
    return root
end

# ---------------------------------------------------------------------------------------------- R's RNG
mutable struct RRng
    mt::Vector{UInt32}
    mti::Int
end
function RRng(seed::Integer)
    s = UInt32(seed % UInt64(2)^32)
    for _ in 1:50
        s = UInt32(69069) * s + UInt32(1)
    end
    mt = Vector{UInt32}(undef, 625)
    for j in 1:625
        s = UInt32(69069) * s + UInt32(1)
        mt[j] = s
    end
    RRng(mt[2:625], 624)
end
function _genrand!(r::RRng)
    N, M = 624, 397
    mt = r.mt
    mag(y) = (y & 0x1) != 0 ? 0x9908b0df : 0x00000000
    if r.mti >= N
        for kk in 1:(N - M)
            y = (mt[kk] & 0x80000000) | (mt[kk + 1] & 0x7fffffff)
            mt[kk] = mt[kk + M] ⊻ (y >> 1) ⊻ mag(y)
        end
        for kk in (N - M + 1):(N - 1)
            y = (mt[kk] & 0x80000000) | (mt[kk + 1] & 0x7fffffff)
            mt[kk] = mt[kk + M - N] ⊻ (y >> 1) ⊻ mag(y)
        end
        y = (mt[N] & 0x80000000) | (mt[1] & 0x7fffffff)
        mt[N] = mt[M] ⊻ (y >> 1) ⊻ mag(y)
        r.mti = 0
    end
    y = mt[r.mti + 1]
    r.mti += 1
    y ⊻= (y >> 11)
    y ⊻= (y << 7) & 0x9d2c5680
    y ⊻= (y << 15) & 0xefc60000
    y ⊻= (y >> 18)
    return Float64(y) * 2.3283064365386963e-10
end
function unif_rand!(r::RRng)
    i2_32m1 = 2.328306437080797e-10
    v = _genrand!(r)
    v <= 0.0 && return 0.5 * i2_32m1
    1.0 - v <= 0.0 && return 1.0 - 0.5 * i2_32m1
    return v
end
function norm_rand!(r::RRng)
    BIG = 134217728
    u = unif_rand!(r)
    u = Float64(trunc(Int, BIG * u)) + unif_rand!(r)
    return quantile(_N01, u / BIG)
end
rnorm!(r::RRng, n, mean, sd) = [mean[i] + sd[i] * norm_rand!(r) for i in 1:n]

# ---------------------------------------------------------------------------------------------- trimfill
"""
    trimfill(x::RmaUni; side=nothing, estimator="L0", maxiter=100, ilim=nothing, dots...) -> Dict

R: trimfill.rma.uni(). The returned Dict holds R's added elements ("k0", "se.k0", "side", "k0.est", "k.all", "p.k0",
"fill", "ids", "slab") plus "fit" (the RmaUni refitted with the imputed data, or `x` when k0 = 0).
"""
function trimfill(x; kw...)
    old = _INVCALC_RORDER[]
    _INVCALC_RORDER[] = true
    try
        return _trimfill_body(x; kw...)
    finally
        _INVCALC_RORDER[] = old
    end
end
function _trimfill_body(x; side=nothing, estimator="L0", maxiter=100, ilim=nothing, verbose=false, dots...)
    _diag_nomethod(x, "trimfill")
    _diag_chkclass(x; must="rma.uni", notav=["robust.rma", "rma.ls", "rma.gen", "rma.uni.selmodel"])
    x.int_only || error("Trim-and-fill method only applicable to models without moderators.")
    estimator = _diag_match(estimator, ["L0", "R0", "Q0"])
    x.k == 1 && error("Stopped because k = 1.")
    yi = copy(x.yi); vi = copy(x.vi)
    wi = x.weights === nothing ? nothing : copy(x.weights)
    ctl = x.user_control
    refit(y, v, w; extra...) = _diag_fit(y, v; weights=w, method=x.method, weighted=x.weighted, control=ctl, extra..., dots...)
    if side === nothing
        res = refit(yi, vi, wi; mods=_diag_rsqrt(vi))
        # R: if (res$beta[2] < 0) with a dropped (redundant) or NaN slope
        (length(res.beta) < 2 || isnan(res.beta[2])) && error("missing value where TRUE/FALSE needed")
        side = res.beta[2] < 0 ? "right" : "left"
    else
        side = _diag_match(side, ["left", "right"])
    end
    side == "right" && (yi = -1 .* yi)
    ix = sortperm(yi)  # stable
    yi = yi[ix]; vi = vi[ix]
    wi === nothing || (wi = wi[ix])
    k = length(yi)
    k0_sav = -1.0; k0 = 0.0; it = 0; se_k0 = 0.0; beta = 0.0
    yi_c = zeros(k)
    # R: verbose = TRUE prints one line per iteration (k0 and the estimate on the original side)
    vdig = something(get(something(_dig_nt(_fit_digits(x)), (;)), :est, nothing), 4)
    verbose && println()
    while abs(k0 - k0_sav) > 0
        k0_sav = k0
        it += 1
        it > maxiter && error("Trim and fill algorithm did not converge.")
        # R: seq_len(k - k0) with k0 = Inf (no study on the side that is trimmed)
        (isfinite(k0) && k - k0 >= 0) || error("argument must be coercible to non-negative integer")
        n_t = Int(k - k0)
        res = refit(yi[1:n_t], vi[1:n_t], wi === nothing ? nothing : wi[1:n_t])
        beta = Float64(res.beta[1])
        yi_c = yi .- beta
        order = sortperm(abs.(yi_c))
        rk = zeros(k); rk[order] = 1:k
        yrs = sign.(yi_c) .* rk
        if estimator == "R0"
            neg = yrs[yrs .< 0]
            isempty(neg) && @warn "no non-missing arguments to max; returning -Inf"
            k0 = (k - (isempty(neg) ? -Inf : maximum(-1 .* neg))) - 1
            se_k0 = sqrt(2 * max(0, k0) + 2)
        end
        if estimator == "L0"
            Sr = sum(yrs[yrs .> 0])
            k0 = (4 * Sr - k * (k + 1)) / (2 * k - 1)
            varSr = 1 / 24 * (k * (k + 1) * (2 * k + 1) + 10 * k0^3 + 27 * k0^2 + 17 * k0 - 18 * k * k0^2 - 18 * k * k0 + 6 * k^2 * k0)
            varSr < 0 && @warn "NaNs produced"
            se_k0 = varSr < 0 ? NaN : 4 * sqrt(varSr) / (2 * k - 1)
        end
        if estimator == "Q0"
            Sr = sum(yrs[yrs .> 0])
            d1 = 2 * k^2 - 4 * Sr + 1 / 4
            d1 < 0 && @warn "NaNs produced"
            k0 = d1 < 0 ? NaN : k - 1 / 2 - sqrt(d1)
            varSr = 1 / 24 * (k * (k + 1) * (2 * k + 1) + 10 * k0^3 + 27 * k0^2 + 17 * k0 - 18 * k * k0^2 - 18 * k * k0 + 6 * k^2 * k0)
            d2 = (k - 1 / 2)^2 - k0 * (2 * k - k0 - 1)
            varSr < 0 && @warn "NaNs produced"
            d2 < 0 && @warn "NaNs produced"
            se_k0 = (varSr < 0 || d2 < 0) ? NaN : 2 * sqrt(varSr) / sqrt(d2)
        end
        k0 = _diag_rmax(0.0, Float64(round(k0)))
        se_k0 = _diag_rmax(0.0, se_k0)
        isnan(k0) && error("missing value where TRUE/FALSE needed")
        if verbose
            println("Iteration: ", rpad(string(it), length(string(maxiter))), "  missing = ", rpad(string(Int(k0)), length(string(k))),
                    "  beta = ", _rfmtx(side == "right" ? -beta : beta, vdig))
        end
    end
    k0i = Int(k0)
    out = Dict{String,Any}()
    local ni_out, ni_f_out
    if k0i > 0
        side == "right" ? (yi_c = -1 .* (yi_c .- beta)) : (yi_c = yi_c .- beta)
        yi_fill = vcat(x.yi_f, -1 .* yi_c[(k - k0i + 1):k])
        if ilim !== nothing
            il = sort(collect(ilim))
            length(il) != 2 && error("Argument 'ilim' must be of length 2.")
            yi_fill = [v < il[1] ? il[1] : v for v in yi_fill]
            yi_fill = [v > il[2] ? il[2] : v for v in yi_fill]
        end
        vi_fill = vcat(x.vi_f, vi[(k - k0i + 1):k])
        wi_fill = x.weights === nothing ? nothing : vcat(x.weights_f, wi[(k - k0i + 1):k])
        # R: attr(yi.fill, "measure") <- x$measure; ni.fill <- c(x$ni.f, ni[(k-k0+1):k])
        ni_f = fit_ni(x)
        ni_fill = ni_f === nothing ? nothing : vcat(ni_f, ni_f[x.not_na][ix][(k - k0i + 1):k])
        fit = _diag_fit(yi_fill, vi_fill; weights=wi_fill, ni=ni_fill, method=x.method, weighted=x.weighted, measure=x.measure, digits=_fit_digits(x), dots...)
        _set_fit_digits!(fit, _fit_digits(x))      # R: the refit gets digits = x$digits
        out["fill"] = vcat(fill(false, x.k_f), fill(true, k0i))
        ids = x.ids
        out["ids"] = vcat(ids, (maximum(ids) + 1):(maximum(ids) + k0i))
        out["slab"] = vcat(x.slab_null ? ["Study $i" for i in ids] : string.(_slabs(x)), ["Filled $j" for j in 1:k0i])
        out["slab.null"] = false          # R: slab.null <- FALSE once the slab labels are built
        ni_f_out = ni_fill
        nnm = x.not_na isa AbstractVector{Bool} ? collect(x.not_na) : [i in x.not_na for i in 1:x.k_f]
        ni_out = ni_fill === nothing ? nothing : ni_fill[vcat(nnm, fill(true, k0i))]
    else
        fit = _uni_replace(x)          # its own copy of the arrays (uni_classes.jl)
        out["fill"] = fill(false, k)
        out["ids"] = copy(x.ids)
        # R: with k0 = 0 the object keeps x$slab as it is (whole numbers 1:k when no labels were given) and x$slab.null
        out["slab"] = x.slab_null ? collect(x.ids) : string.(_slabs(x))
        out["slab.null"] = x.slab_null
        nif0 = fit_ni(x)
        ni_f_out = nif0
        ni_out = nif0 === nothing ? nothing : nif0[x.not_na]
    end
    # R: the elements the refit (or x itself when k0 = 0) carries beyond the ones above. R-internal ones are not added:
    # chksumyi / chksumvi / chksumX (digests of R objects), call, time, version, data (an environment).
    rc = rcall(x)
    rcarg(k, dflt) = (rc === nothing || !_rcall_has(rc, k)) ? dflt : rc[k]
    out["b"] = reshape(collect(Float64, fit.beta), :, 1)
    out["ni"] = ni_out
    out["ni.f"] = ni_f_out
    # R: the refit (k0 > 0) gets no subset, add, to, drop00 or verbose (their defaults); with k0 = 0 the object is x itself, which
    # holds the evaluated logical subset vector (length k.all of the fit)
    subset_out = nothing
    if k0i == 0 && rc !== nothing && rcarg(:subset, nothing) !== nothing
        sub = rc[:subset]
        cols = _fit_data(rc[:data])
        ix = _subset_idx(_fit_getx(sub, cols, "subset"), x.k_all)
        subset_out = [i in ix for i in 1:x.k_all]
    end
    out["subset"] = subset_out
    out["digits"] = merge(NamedTuple{_DIG_NAMES}(ntuple(_ -> 4, 9)), something(_dig_nt(getmfopt("digits")), (;)),
                          something(_dig_nt(_fit_digits(x)), (;)))
    out["verbose"] = k0i == 0 ? rcarg(:verbose, false) : false
    out["add"] = k0i == 0 ? rcarg(:add, 0.5) : 0.5
    out["to"] = k0i == 0 ? rcarg(:to, "only0") : "only0"
    out["drop00"] = k0i == 0 ? rcarg(:drop00, false) : false
    out["formula.yi"] = nothing
    out["formula.mods"] = nothing
    out["fit"] = fit
    out["k0"] = k0i; out["se.k0"] = se_k0; out["side"] = side; out["k0.est"] = estimator; out["k.all"] = x.k_all + k0i
    out["p.k0"] = estimator == "R0" ? 1 - sum(binomial(m + 1, m + 1) * 0.5^(m + 2) for m in -1:(k0i - 1)) : NaN
    return TrimfillRma(out)           # R class "rma.uni.trimfill": prints as R does (show_r.jl)
end

# ---------------------------------------------------------------------------------------------- regtest
"""
    regtest(x; vi=nothing, sei=nothing, ni=nothing, subset=nothing, data=nothing, model="rma", predictor="sei",
            level=nothing, method=nothing, test=nothing, digits=nothing, ret_fit=false)

Egger-type regression test for funnel plot asymmetry. A regression of the effect size estimates on a
chosen predictor (by default the standard error) is fitted; a clear relationship between the two suggests an
asymmetric funnel plot, which can be a sign of publication bias. The intercept can be read as a "limit
estimate" of the pooled effect under infinite precision. Counterpart of R's `regtest()`.

# Arguments
- `x`: a vector of effect size estimates, or a fitted model (`rma`) object. With a model object, its
  estimation method, weighting and test are reused, and any moderators already in the model are kept.
- `vi`: sampling variances (ignored if `x` is a model; give `vi` or `sei`, not both needed).
- `sei`: standard errors, as an alternative to `vi`.
- `ni`: optional sample sizes, needed only when the predictor is based on sample size.
- `subset`: the studies to use (a logical or numeric vector, as in R; ignored with a warning if `x` is a model).
- `data`: a table whose columns `x`, `vi`, `sei`, `ni` and `subset` may name (`regtest(:yi; vi=:vi, data=dat)`).
  The same two arguments are accepted by `fsn`, `ranktest`, `tes` and `hettest`.
- `model`: `"rma"` (meta-regression, default) or `"lm"` (weighted regression with a multiplicative dispersion term).
- `predictor`: `"sei"` (default), `"vi"`, `"ni"`, `"ninv"`, `"sqrtni"` or `"sqrtninv"`.
- `level`, `method`, `test`: optional overrides for the confidence level, the tau^2 estimator and the test type
  used by the regression model.
- `digits`: digits of the printed result (one number or a named set such as `(est=2, pval=3)`); by default the digits
  of the fit, or 4.
- `ret_fit`: if `true`, printing the result (`rtext_regtest`) also shows the fitted model, as R's `ret.fit = TRUE`.
  The fit is always kept in the result (`"fit"`).

Returns a `RegtestResult` keyed by R's element names (`model`, `predictor`, `zval`, `pval`, `dfs`, `ddf`, `method`, `digits`,
`ret.fit`, `fit`, `est`, `ci.lb`, `ci.ub`). `fit` is the auxiliary model: an `RmaUni` fit for `model = "rma"`, and for
`model = "lm"` the parts of R's `lm` object (`coefficients`, `residuals`, `fitted_values`, `effects`, `weights`, `rank`,
`assign`, `qr`, `df_residual`, `model`).

# Example
```julia
yi = [0.10, 0.35, -0.20, 0.50, 0.28, 0.05, 0.40, 0.15]   # made-up effect sizes
vi = [0.04, 0.06, 0.03, 0.09, 0.05, 0.02, 0.08, 0.07]    # made-up sampling variances
res = regtest(yi; vi = vi)
res = regtest(yi; vi = vi, model = "lm", predictor = "vi")
```
"""
function regtest(x; vi=nothing, sei=nothing, ni=nothing, subset=nothing, data=nothing, model="rma", predictor="sei", level=nothing,
                 method=nothing, test=nothing, digits=nothing, ret_fit::Bool=false)
    x, vi, sei, ni, subset = _diag_getx(data, (x, "x"), (vi, "vi"), (sei, "sei"), (ni, "ni"), (subset, "subset"))
    model = _diag_match(model, ["lm", "rma"])
    predictor = _diag_match(predictor, ["sei", "vi", "ni", "ninv", "sqrtni", "sqrtninv"])
    local yi, vi_, ni_, X, p, lev, meth, tst, weights, weighted, tau2fix, ctl, xcn
    if _diag_isrma(x)
        _diag_chkclass(x; must="rma", notav=["robust.rma", "rma.glmm", "rma.mv", "rma.ls", "rma.gen", "rma.uni.selmodel"])
        (vi !== nothing || sei !== nothing || subset !== nothing) && @warn "Arguments 'vi', 'sei', and 'subset' ignored when 'x' is a model object."
        yi = copy(x.yi); vi_ = copy(x.vi)
        if ni === nothing
            # R: ni <- x$ni (the sample sizes stored with the fit, after subset and removal of studies with NAs)
            nif = fit_ni(x)
            ni_ = nif === nothing || length(nif) != length(x isa RmaMh || x isa RmaPeto ? x.not_na_yivi : x.not_na) ? nothing :
                  Float64.(nif[x isa RmaMh || x isa RmaPeto ? x.not_na_yivi : x.not_na])
        else
            ni_ = _diag_vec(ni)
            length(ni_) != x.k_all && error("Length of the variable specified via 'ni' ($(length(ni_))) does not correspond to the size of the original dataset ($(x.k_all)).")
            ni_ = _rsub(ni_, x)    # R: .getsubset(ni, x$subset)
            ni_ = ni_[x isa RmaMh || x isa RmaPeto ? x.not_na_yivi : x.not_na]
        end
        p = x.p
        X = (x isa RmaMh || x isa RmaPeto) ? ones(length(yi), 1) : copy(x.X)
        xcn = (x isa RmaMh || x isa RmaPeto) ? [""] : String.(_diag_xnames(x))   # R: colnames(X), used by the lm fit
        lev = level === nothing ? x.level : _diag_level(level)
        meth = method === nothing ? x.method : method
        tst = test === nothing ? x.test : test
        weights = (x isa RmaMh || x isa RmaPeto) ? nothing : x.weights
        weighted = x.weighted
        tau2fix = (x isa RmaUni && x.tau2_fix) ? _diag_tau2(x) : nothing
        ctl = x isa RmaUni ? x.user_control : Dict{Symbol,Any}()
    else
        yi = _diag_xvec(x)
        vi_ = vi === nothing ? (sei === nothing ? nothing : _diag_vec(sei) .^ 2) : _diag_vec(vi)
        lev = level === nothing ? 0.05 : _diag_level(level)
        vi_ === nothing && error("Must specify the 'vi' or 'sei' argument.")
        length(vi_) != length(yi) && error("Length of 'yi' and 'vi' (or 'sei') are not the same.")
        ni_ = ni === nothing ? nothing : _diag_vec(ni)
        ni_ !== nothing && length(ni_) != length(yi) && error("Length of 'yi' and 'ni' are not the same.")
        yi, vi_, ni_ = _diag_subset(subset, length(yi), yi, vi_, ni_)
        yi, vi_, ni_, _ = _diag_naomit(yi, vi_; ni=ni_)
        p = 1
        X = ones(length(yi), 1)
        xcn = [""]                    # R: cbind(rep(1, k)) has no column name
        meth = method === nothing ? "REML" : method
        tst = test === nothing ? "z" : test
        weights = nothing; weighted = true; tau2fix = nothing; ctl = Dict{Symbol,Any}()
    end
    predictor == "sei" && (X = hcat(X, _diag_rsqrt(vi_)); push!(xcn, "sei"))
    predictor == "vi" && (X = hcat(X, vi_); push!(xcn, "vi"))
    if predictor in ("ni", "ninv", "sqrtni", "sqrtninv")
        ni_ === nothing && error("No sample size information available to use this predictor.")
        f = Dict("ni" => identity, "ninv" => v -> 1 ./ v, "sqrtni" => v -> _diag_rsqrt(v), "sqrtninv" => v -> 1 ./ _diag_rsqrt(v))[predictor]
        X = hcat(X, f(ni_))
        push!(xcn, predictor == "ninv" ? "ninv" : "ni")   # R: cbind(X, ninv = ), cbind(X, ni = ) for the other three
    end
    # R: tmp <- lm(yi ~ 0 + X) leaves out the rows with a missing value (a NaN from the square root of a negative number)
    xok = .!vec(any(isnan, X; dims=2))
    redundant = _redundant(all(xok) ? X : X[xok, :])
    any(redundant) && error("Model matrix no longer of full rank after addition of predictor. Cannot fit model.")
    local zval, pval, ddf, fit_beta, fit_se, fit_tau2, est, ci_lb, ci_ub, fitobj
    if model == "rma"
        (x isa RmaMh || x isa RmaPeto) && error("Argument 'tau2' must be a scalar.")
        # R: mods = X keeps the column names of X (the unnamed intercept column becomes "intrcpt")
        xsym = [Symbol(isempty(nm) ? "intrcpt" : nm) for nm in xcn]
        Xnamed = allunique(xsym) ? NamedTuple{Tuple(xsym)}(Tuple(X[:, j] for j in 1:size(X, 2))) : X
        # R: x$yi keeps its "slab" attribute (so fit$slab are the study labels, slab.null FALSE) unless studies were removed
        # for NAs (then the attribute is lost and the labels are 1..k, slab.null TRUE)
        fslab = (x isa RmaUni && length(_slabs(x)) == length(x.yi)) ? copy(getfield(x, :slab)) : nothing   # R: the slab attribute of x$yi, integer ids included
        fit = _diag_fit_loud(yi, vi_; weights=weights, mods=Xnamed, intercept=false, method=meth, weighted=weighted, test=tst, level=lev,
                      tau2=tau2fix, control=ctl, slab=fslab)
        zval = fit.zval[p + 1]; pval = fit.pval[p + 1]; ddf = fit.dfs
        fit_beta = fit.beta; fit_se = fit.se; fit_tau2 = _diag_tau2(fit)
        fitobj = fit
    else
        w = 1 ./ vi_
        Xl = X; yl = yi
        if !all(xok)        # R: lm() leaves out the rows with a missing value in X before it looks at the weights
            Xl = X[xok, :]; yl = yi[xok]; w = w[xok]
        end
        any(v -> v < 0, w) && error("missing or negative weights not allowed")
        (all(isfinite, w) && all(isfinite, Xl) && all(isfinite, yl)) || error("NA/NaN/Inf in 'x'")   # R: lm(yi ~ 0 + X, weights = 1/vi)
        # R: fit <- lm(yi ~ 0 + X, weights = 1/vi); tmp <- summary(fit): the "lm" object of lm.wfit() (_diag_lm_wfit)
        fitobj = _diag_lm_wfit(Xl, yl, w, xcn)
        b, se = _diag_summary_lm_coef(fitobj)            # coef(tmp)[, 1:2], in the order of qr$pivot
        df = fitobj.df_residual
        t = b ./ se
        # R: summary.lm() gives NaN standard errors, t and p values when there are no residual degrees of freedom
        pv = df > 0 ? 2 .* ccdf.(TDist(df), abs.(t)) : fill(NaN, length(t))
        zval = t[p + 1]; pval = pv[p + 1]; ddf = df
        fit_beta = b; fit_se = se; fit_tau2 = nothing
    end
    est = ci_lb = ci_ub = nothing
    if predictor in ("sei", "vi", "ninv", "sqrtninv") && p == 1 && all(abs.(X[:, 1] .- 1) .< 1e-08)
        if model == "lm"
            est = fit_beta[1]
            ddf > 0 || @warn "NaNs produced"   # R: qt(level/2, df=0)
            q = ddf > 0 ? quantile(TDist(ddf), 1 - lev / 2) : NaN
            ci_lb = est - q * fit_se[1]; ci_ub = est + q * fit_se[1]
        else
            est = fit_beta[1]; ci_lb = fit.ci_lb[1]; ci_ub = fit.ci_ub[1]
        end
    end
    out = Dict{String,Any}("model" => model, "predictor" => predictor, "zval" => zval, "pval" => pval, "dfs" => ddf, "ddf" => ddf,
                            "method" => model == "rma" ? fit.method : nothing, "est" => est, "ci.lb" => ci_lb, "ci.ub" => ci_ub,
                            "ret.fit" => ret_fit, "fit" => fitobj)
    xdig = _diag_resdigits(x, digits)
    xdig === nothing || (out["digits"] = xdig)
    # R: class(res) <- "regtest". The class does not inherit from the model (unlike rma.uni.trimfill or robust.rma), so the
    # fields of the auxiliary model are not elements of the result: they are reached through res.fit only. The empty second
    # argument is the "model the result extends" of RResult: none, so RResult does not forward properties to out["fit"].
    return RegtestResult(out, (;))
end

# R: lm.wfit(x, y, w) as called by lm(yi ~ 0 + X, weights = 1/vi): z <- .Call(C_Cdqrls, x * wts, y * wts, tol = 1e-7, FALSE)
# with wts <- sqrt(w) (LINPACK dqrdc2, then dqrsl with job 1110: Q'y, b and the residuals), then
#   coef[r2] <- NA (columns pivoted out); coef[pivot] <- coef; residuals <- z$residuals / wts; fitted.values <- y - residuals;
# and lm() adds assign (one term X: 1 for every column), df.residual = n - rank and the model frame (yi, X, (weights)).
# The elements keep R's names with '.' written as '_'; `names` holds the column names of X (R's names of the coefficients are
# "X" followed by these). The arithmetic of dqrdc2 / dqrsl and of the reference BLAS (dnrm2, ddot, daxpy with fused
# multiply-add) is that of _gl_dqrls (glmm_engine.jl).
function _diag_lm_wfit(X::AbstractMatrix, y::AbstractVector, w::AbstractVector, xcn; tol::Float64=1e-7)
    n, p = size(X)
    wts = sqrt.(w)
    x = Matrix{Float64}(X .* wts); yw = Vector{Float64}(y .* wts)
    ro = _lsr_on()    # macOS arm64: R's BLAS is vecLib, whose dnrm2 / ddot depend on the alignment of the data (see ls_rorder.jl)
    dnrm2 = ro ? _lsr_dnrm2 : _ref_dnrm2; ddot = ro ? _lsr_ddot : _ref_ddot
    ro && (x = _lsr_amat(x))
    # dqrdc2: Householder QR with R's limited column pivoting
    qraux = zeros(p); work1 = zeros(p); work2 = zeros(p); jpvt = collect(1:p)
    for j in 1:p
        qraux[j] = dnrm2(view(x, :, j)); work1[j] = qraux[j]; work2[j] = qraux[j] == 0 ? 1.0 : qraux[j]
    end
    k = p + 1
    for l in 1:min(n, p)
        while !(l >= k || qraux[l] >= work2[l] * tol)
            for i in 1:n
                t = x[i, l]
                for j in (l + 1):p
                    x[i, j - 1] = x[i, j]
                end
                x[i, p] = t
            end
            i = jpvt[l]; t = qraux[l]; tt = work1[l]; ttt = work2[l]
            for j in (l + 1):p
                jpvt[j - 1] = jpvt[j]; qraux[j - 1] = qraux[j]; work1[j - 1] = work1[j]; work2[j - 1] = work2[j]
            end
            jpvt[p] = i; qraux[p] = t; work1[p] = tt; work2[p] = ttt
            k -= 1
        end
        l == n && break
        nrmxl = dnrm2(view(x, l:n, l))
        nrmxl == 0 && continue
        x[l, l] != 0 && (nrmxl = copysign(nrmxl, x[l, l]))
        sc = 1.0 / nrmxl
        for i in l:n
            x[i, l] *= sc
        end
        x[l, l] = 1.0 + x[l, l]
        for j in (l + 1):p
            t = -ddot(view(x, l:n, l), view(x, l:n, j)) / x[l, l]
            for i in l:n
                x[i, j] = fma(t, x[i, l], x[i, j])
            end
            if qraux[j] != 0
                r_ = abs(x[l, j]) / qraux[j]; tt = max(fma(-r_, r_, 1.0), 0.0)
                if abs(tt) < 1e-6
                    qraux[j] = dnrm2(view(x, (l + 1):n, j)); work1[j] = qraux[j]
                else
                    qraux[j] *= sqrt(tt)
                end
            end
        end
        qraux[l] = x[l, l]; x[l, l] = -nrmxl
    end
    k = min(k - 1, n)
    # dqrls: dqrsl(job = 1110) for the one response: qty (R's effects), b, rsd; b of the columns pivoted out is 0
    qty = ro ? vec(_lsr_amat(reshape(yw, :, 1))) : copy(yw); rsd = ro ? vec(_lsr_amat(reshape(yw, :, 1))) : copy(yw); b = zeros(p)
    if k > 0
        ju = min(k, n - 1)
        if ju == 0                                          # dqrsl: n = 1
            b[1] = x[1, 1] != 0 ? yw[1] / x[1, 1] : b[1]
            rsd[1] = 0.0
        else
            for j in 1:ju
                qraux[j] == 0 && continue
                temp = x[j, j]; x[j, j] = qraux[j]
                t = -ddot(view(x, j:n, j), view(qty, j:n)) / x[j, j]
                for i in j:n
                    qty[i] = fma(t, x[i, j], qty[i])
                end
                x[j, j] = temp
            end
            b[1:k] = qty[1:k]
            rsd[(k + 1):n] = qty[(k + 1):n]; rsd[1:k] .= 0.0
            for j in k:-1:1
                x[j, j] == 0 && break
                b[j] /= x[j, j]
                t = -b[j]
                for i in 1:(j - 1)
                    b[i] = fma(t, x[i, j], b[i])
                end
            end
            for j in ju:-1:1
                qraux[j] == 0 && continue
                temp = x[j, j]; x[j, j] = qraux[j]
                t = -ddot(view(x, j:n, j), view(rsd, j:n)) / x[j, j]
                for i in j:n
                    rsd[i] = fma(t, x[i, j], rsd[i])
                end
                x[j, j] = temp
            end
        end
    end
    coef = copy(b); coef[(k + 1):p] .= NaN                  # R: coef[r2] <- NA
    jpvt != 1:p && (coef[jpvt] = copy(coef))                # R: if (z$pivoted) coef[pivot] <- coef
    res = rsd ./ wts
    return (coefficients=coef, residuals=res, fitted_values=y .- res, effects=qty, weights=collect(Float64, w), rank=k,
            assign=fill(1, p), qr=(qr=x, qraux=qraux, pivot=jpvt, tol=tol, rank=k), df_residual=n - k,
            model=Dict{String,Any}("yi" => collect(Float64, y), "X" => Matrix{Float64}(X), "(weights)" => collect(Float64, w)),
            names=String.(xcn))
end

# R: summary.lm(fit)$coefficients[, 1:2]: est <- coefficients[pivot[1:rank]], se <- sqrt(diag(chol2inv(qr[1:rank, 1:rank])) * resvar)
# with resvar <- sum(weights * residuals^2) / df.residual (NaN when df.residual is 0)
function _diag_summary_lm_coef(f)
    k = f.rank; p1 = 1:k
    rdf = f.df_residual
    resvar = rdf > 0 ? sum(f.weights .* f.residuals .^ 2) / rdf : NaN
    Rinv = inv(UpperTriangular(f.qr.qr[p1, p1]))
    est = f.coefficients[f.qr.pivot[p1]]
    se = sqrt.(vec(sum(abs2, Rinv; dims=2)) .* resvar)     # diag(R^-1 R^-T)
    return est, se
end

# R: digits of the result. Not given: .get.digits(xdigits=x$digits) for a model, .set.digits() (4) for vectors. Given:
# .get.digits(digits, xdigits=x$digits) for a model (a named set is applied on top of the digits of the fit) and
# .set.digits(digits) for vectors.
function _diag_resdigits(x, digits)
    isobj = _diag_isrma(x) || x isa RmaGlmm || x isa RmaUniSelmodel
    # R: .set.digits() for vector input does not look at setmfopt(digits = ...)
    srcs = isobj ? (_dig_nt(_fit_digits(x)), _dig_nt(getmfopt("digits")), _dig_nt(digits)) : (_dig_nt(digits),)
    d = _RDIGITS
    for src in srcs     # later sources win, as in R
        src === nothing || (d = merge(d, src))
    end
    d.pval <= 1 && (d = merge(d, (pval=2,)))
    return Float64[v for v in values(d)]     # R: the named vector of nine values, in the order of _DIG_NAMES
end

function _diag_level(level)
    level > 100 || level < 0 ? error("Argument 'level' must be between 0 and 100.") : nothing
    level == 0 && return 1.0
    level >= 1 && return (100 - level) / 100
    level > 0.5 && return 1 - level
    return Float64(level)
end

# ---------------------------------------------------------------------------------------------- ranktest
function _ckendall_cdf(q, n)
    top = n * (n - 1) ÷ 2
    cnt = zeros(top + 1); cnt[1] = 1.0
    for m in 2:n
        new = zeros(top + 1)
        cs = cumsum(cnt)
        for j in 0:top
            lo = j - (m - 1)
            new[j + 1] = cs[j + 1] - (lo > 0 ? cs[lo] : 0.0)
        end
        cnt = new
    end
    gam = n < 171 ? gamma(n + 1.0) : Inf
    q = floor(q + 1e-7)
    q < 0 && return 0.0
    q > top && return 1.0
    return sum(cnt[1:(Int(q) + 1)]) / gam
end

function _diag_tiecounts(v)
    d = Dict{Float64,Int}()
    for t in v
        d[t] = get(d, t, 0) + 1
    end
    return Float64[c for c in values(d) if c > 1]
end

function _kendall_test(x, y; exact=true)
    ok = .!(isnan.(x) .| isnan.(y))
    x = x[ok]; y = y[ok]
    n = length(x)
    n < 2 && error("not enough finite observations")
    TIES = length(unique(x)) != n || length(unique(y)) != n
    dx = sign.(x .- x'); dy = sign.(y .- y')
    num = sum(dx .* dy)
    den = sqrt(sum(dx .* dx) * sum(dy .* dy))
    r = den > 0 ? num / den : NaN
    isfinite(r) || return NaN, NaN
    if exact && !TIES
        q = round((r + 1) * n * (n - 1) / 4)
        p = q > n * (n - 1) / 4 ? 1 - _ckendall_cdf(q - 1, n) : _ckendall_cdf(q, n)
        pval = min(2 * p, 1.0)
    else
        xt = _diag_tiecounts(x); yt = _diag_tiecounts(y)
        T0 = n * (n - 1) / 2
        T1 = sum(xt .* (xt .- 1)) / 2; T2 = sum(yt .* (yt .- 1)) / 2
        S = r * sqrt((T0 - T1) * (T0 - T2))
        v0 = n * (n - 1) * (2n + 5)
        vt = sum(xt .* (xt .- 1) .* (2 .* xt .+ 5)); vu = sum(yt .* (yt .- 1) .* (2 .* yt .+ 5))
        v1 = sum(xt .* (xt .- 1)) * sum(yt .* (yt .- 1))
        v2 = sum(xt .* (xt .- 1) .* (xt .- 2)) * sum(yt .* (yt .- 1) .* (yt .- 2))
        varS = (v0 - vt - vu) / 18 + v1 / (2n * (n - 1)) + v2 / (9n * (n - 1) * (n - 2))
        z = S / sqrt(varS)
        pval = 2 * min(cdf(_N01, z), ccdf(_N01, z))
    end
    return r, pval
end

"""
    ranktest(x; vi=nothing, sei=nothing, subset=nothing, data=nothing, exact=true, digits=nothing)

Begg and Mazumdar rank correlation test for funnel plot asymmetry. It checks whether the (standardised)
effect size estimates and their sampling variances are rank-correlated; a high correlation suggests an
asymmetric funnel plot, possibly from publication bias. Counterpart of R's `ranktest()`.

# Arguments
- `x`: a vector of effect size estimates, or a fitted model (`rma`) object without moderators
  (equal- or random-effects).
- `vi`: sampling variances (ignored if `x` is a model).
- `sei`: standard errors, as an alternative to `vi`.
- `exact`: if `true` (default), use the exact p-value when there are no ties; otherwise a normal approximation.
- `digits`: digits of the printed result (one number or a named set); by default the digits of the fit, or 4.

Returns a `Dict{String,Any}` keyed by R's element names (Kendall's tau and its p-value).

# Example
```julia
yi = [0.10, 0.35, -0.20, 0.50, 0.28, 0.05, 0.40, 0.15]   # made-up effect sizes
vi = [0.04, 0.06, 0.03, 0.09, 0.05, 0.02, 0.08, 0.07]    # made-up sampling variances
res = ranktest(yi; vi = vi)
```
"""
function ranktest(x; vi=nothing, sei=nothing, subset=nothing, data=nothing, exact=true, digits=nothing)
    x, vi, sei, subset = _diag_getx(data, (x, "x"), (vi, "vi"), (sei, "sei"), (subset, "subset"))
    if _diag_isrma(x) || x isa RmaGlmm || x isa RmaUniSelmodel     # R: any "rma" object
        (vi !== nothing || sei !== nothing || subset !== nothing) && @warn "Arguments 'vi', 'sei', and 'subset' ignored when 'x' is a model object."
        x.int_only || error("Test only applicable to models without moderators.")
        yi = copy(x.yi); vi_ = copy(x.vi)
    else
        yi = _diag_xvec(x)
        vi_ = vi === nothing ? (sei === nothing ? nothing : _diag_vec(sei) .^ 2) : _diag_vec(vi)
        vi_ === nothing && error("Must specify the 'vi' or 'sei' argument.")
        length(yi) != length(vi_) && error("Length of 'yi' and 'vi' (or 'sei') are not the same.")
        yi, vi_ = _diag_subset(subset, length(yi), yi, vi_)
        yi, vi_, _, _ = _diag_naomit(yi, vi_)
    end
    wi = 1 ./ vi_
    theta = _diag_wmean(yi, wi)
    vb = 1 / sum(wi)
    yis = (yi .- theta) ./ _diag_rsqrt(vi_ .- vb)
    vik = vi_
    if any(isnan, yis)        # R: cor.test() uses the complete pairs
        okk = .!isnan.(yis)
        yis = yis[okk]; vik = vi_[okk]
    end
    tau, pval = _kendall_test(yis, vik; exact=exact)
    isnan(pval) && ((tau, pval) = _kendall_test(yis, vik; exact=false))
    out = Dict{String,Any}("tau" => tau, "pval" => pval)
    xdig = _diag_resdigits(x, digits)
    xdig === nothing || (out["digits"] = xdig)
    return RanktestResult(out)
end

# ---------------------------------------------------------------------------------------------- binomial / prop tests
function _binom_two(x, n, p)
    relErr = 1 + 1e-07
    d = pdf(Binomial(n, p), x)
    m = n * p
    x == m && return 1.0
    B = Binomial(n, p)
    if x < m
        i = ceil(Int, m):n
        y = count(j -> pdf(B, j) <= d * relErr, i)
        return min(1.0, cdf(B, floor(Int, x)) + ccdf(B, n - y))
    end
    i = 0:floor(Int, m)
    y = count(j -> pdf(B, j) <= d * relErr, i)
    return min(1.0, cdf(B, y - 1) + ccdf(B, floor(Int, x) - 1))
end
function _binom_test(x, n, p, alt)
    B = Binomial(Int(n), p)
    alt == "less" && return cdf(B, Int(x))
    alt == "greater" && return ccdf(B, Int(x) - 1)
    return _binom_two(Int(x), Int(n), p)
end
function _prop_test(x, n, p, alt, correct)
    (0 < p < 1) || error("elements of 'p' must be in (0,1)")
    est = x / n
    yates = correct ? 0.5 : 0.0
    yates = min(yates, abs(est - p) / (1 / n))
    E = [n * p, n * (1 - p)]; obs = [x, n - x]
    stat = sum((abs.(obs .- E) .- yates) .^ 2 ./ E)
    if alt == "two.sided"
        pv = ccdf(Chisq(1), stat)
    else
        z = sign(est - p) * sqrt(stat)
        pv = alt == "less" ? cdf(_N01, z) : ccdf(_N01, z)
    end
    return stat, pv
end

# ---------------------------------------------------------------------------------------------- fsn
function _rnd_fsn(v)
    (isfinite(v) && abs(v - round(v)) >= _DIAG_EPS^0.5) ? ceil(v) : (isfinite(v) ? round(v) : v)
end
function _fsn_fisher(fsnum, pi, alpha)
    k = length(pi)
    n = trunc(Int, fsnum)
    X2 = -2 * sum(log.(vcat(pi, fill(0.5, n))))
    return ccdf(Chisq(2 * (k + fsnum)), X2) - alpha
end
function _fsn_scale(v, k)
    k == 0 && return v
    k == 1 && return [0.0]
    m = sum(v) / length(v)
    s = sqrt(sum((v .- m) .^ 2) / (length(v) - 1))
    return (v .- m) ./ s
end

function _fsn_gen(fsnum, yi, vi, vt, est, tau2, tau2fix, test, weighted, target, alpha, exact, method, mumiss, maxint; newest=false)
    fsnum = floor(fsnum)
    fsnum > maxint && (fsnum = maxint)
    fsnum = Int(fsnum)
    filler = fsnum >= 2 ? _fsn_scale(collect(range(-1.0, 1.0; length=fsnum)), fsnum) : _fsn_scale(zeros(fsnum), fsnum)
    yinew = vcat(yi, filler .* sqrt(vt + tau2) .+ mumiss)
    vinew = vcat(vi, fill(vt, fsnum))
    k = length(yi)
    local est_fsn, tau2_fsn, pval_fsn
    if exact && fsnum <= 5000
        tmp = _diag_fit(yinew, vinew; method=method, tau2=tau2fix, test=test, weighted=weighted)
        est_fsn = tmp.beta[1]; tau2_fsn = _diag_tau2(tmp); pval_fsn = tmp.pval[1]
        target === nothing && mumiss != 0 && sign(est_fsn) == sign(mumiss) && (pval_fsn = 1.0)
    else
        est_fsn = NaN
        if method in ("FE", "EE", "CE")
            tau2_fsn = 0.0
        else
            est_fsn = (k * est + fsnum * mumiss) / (k + fsnum)
            if tau2fix === nothing
                tau2_fsn = ((k - 1) * tau2 + max(0, fsnum - 1) * tau2 + k * (est - est_fsn)^2 + fsnum * (mumiss - est_fsn)^2) / (k + fsnum - 1)
                target === nothing && (tau2_fsn = max(0.0, tau2_fsn))
            else
                tau2_fsn = tau2
            end
        end
        if weighted
            est_fsn = sum(yinew ./ (vinew .+ tau2_fsn)) / sum(1 ./ (vinew .+ tau2_fsn))
            zval = est_fsn / sqrt(1 / (sum(1 ./ (vi .+ tau2_fsn)) + fsnum / (vt + tau2_fsn)))
        else
            est_fsn = sum(yinew) / length(yinew)
            zval = (k + fsnum) * est_fsn / sqrt(sum(vi .+ tau2_fsn) + fsnum * (vt + tau2_fsn))
        end
        pval_fsn = 2 * ccdf(_N01, abs(zval))
        target === nothing && mumiss != 0 && sign(est_fsn * mumiss) == 1 && (pval_fsn = 1.0)
    end
    newest && return (est_fsn=est_fsn, tau2_fsn=tau2_fsn, pval_fsn=pval_fsn)
    target === nothing && return fsnum == maxint ? 0.0 : pval_fsn - alpha
    return fsnum == maxint ? 0.0 : est_fsn - target
end

"""
    fsn(x; vi=nothing, sei=nothing, subset=nothing, data=nothing, type=nothing, alpha=0.05, target=nothing, method=nothing,
        exact=false, pool="stouffer", mumiss=0, maxint=10^7, tol=..., maxiter=1000, interval=nothing,
        tau2=nothing, test=nothing, weighted=nothing)

Fail-safe N (file drawer analysis): the smallest number of extra studies averaging null results that
would overturn the conclusion of a meta-analysis. A small number relative to the observed number of
studies suggests the result is not robust to this form of publication bias. It is not an estimate of
the number of missing studies.

# Arguments
- `x`: a vector of effect size estimates, or a fitted model without moderators (an equal- or
  random-effects model), in which case `type` is set to `"General"`.
- `vi`, `sei`: sampling variances or standard errors (give one). Ignored, with a warning, when `x` is a model.
- `type`: `"Rosenthal"` (default for a vector), `"Orwin"`, `"Rosenberg"`, `"General"` (default for a
  model) or `"Binomial"`; abbreviations are matched.
- `alpha`: target significance level for the Rosenthal, Rosenberg and General types (default 0.05).
- `target`: target pooled estimate for the Orwin and General types. For Orwin without `target`, half the
  average estimate is used, and its sign is flipped to match the observed average if needed.
- `method`: model fitting method for `type="General"` (default `"REML"`, or the method of the fitted model).
- `exact`: use exact (slower) rather than approximate calculations for the General type (default `false`).
- `pool`: `"stouffer"` (default) or `"fisher"`, how p-values are combined for the Rosenthal type.
- `mumiss`: average effect of the missing studies (default 0, i.e. null results).
- `maxint`: upper bound on the reported number (default 10^7).
- `tol`, `maxiter`, `interval`: settings for the root search used by the iterative types.
- `tau2`, `test`, `weighted`: fix the heterogeneity, choose the test (e.g. `"z"`, `"t"`), or switch
  inverse-variance weighting on or off in the General type and the Orwin type.

# Value
A `Dict{String,Any}` with keys including `"type"`, `"fsnum"` (the fail-safe N), `"est"`, `"tau2"`,
`"pval"`, `"alpha"`, `"target"`, `"est.fsn"`, `"tau2.fsn"` and `"pval.fsn"` (the last three describe the
pooled result after adding the file-drawer studies). `"fsnum"` is 0 if the result is already not
significant (or already below `target`).

# Example
```julia
using Metafor
# made-up data
yi = [-0.51, -0.30, -0.80, -0.22, -0.45, -0.63, 0.05, -0.38]
vi = [0.04, 0.03, 0.09, 0.05, 0.06, 0.04, 0.08, 0.05]
fsn(yi; vi=vi)                                        # Rosenthal
fsn(yi; vi=vi, type="Orwin", target=log(0.95))        # Orwin, inverse-variance weights
fsn(yi; vi=vi, type="General")                        # random-effects based
fsn(rma_uni(yi, vi))                                  # from a fitted model
```

Adapted from the R help page for `fsn` (metafor 5.3-4, pinned commit 0031b3e).
"""
function fsn(x; vi=nothing, sei=nothing, subset=nothing, data=nothing, type=nothing, alpha=0.05, target=nothing, method=nothing, exact=false,
             pool="stouffer", mumiss=0, maxint=10^7, tol=_DIAG_EPS^0.25, maxiter=1000, interval=nothing, tau2=nothing,
             test=nothing, weighted=nothing, digits=nothing, verbose=false)
    x, vi, sei, subset = _diag_getx(data, (x, "x"), (vi, "vi"), (sei, "sei"), (subset, "subset"))
    xdig = _diag_resdigits(x, digits)    # R: .get.digits() / .set.digits(); the result carries the digits
    pool = _diag_match(lowercase(pool), ["stouffer", "fisher"])
    est = tau2_ = pval = NaN
    est_fsn = tau2_fsn = pval_fsn = NaN
    ub_sign = ""
    tau2fix = nothing
    is_model = _diag_isrma(x)
    local yi, vi_
    if is_model
        _diag_chkclass(x; must="rma", notav=["robust.rma", "rma.glmm", "rma.mv", "rma.ls", "rma.gen", "rma.uni.selmodel"])
        x.int_only || error("Method only applicable to models without moderators.")
        type !== nothing && type != "General" && @warn "Setting type='General' when using fsn() on a model object."
        type = "General"
        (x isa RmaUni && x.weights !== nothing) && error("Cannot use function on models with custom weights.")
        (vi !== nothing || sei !== nothing || subset !== nothing) && @warn "Arguments 'vi', 'sei', and 'subset' ignored when 'x' is a model object."
        yi = copy(x.yi); vi_ = copy(x.vi)
    else
        type === nothing && (type = "Rosenthal")
        opts = ["rosenthal", "binomial", "orwin", "rosenberg", "general"]
        hits = filter(o -> occursin(Regex(lowercase(type)), o), opts)
        isempty(hits) && error("Unknown 'type' specified.")
        type = uppercasefirst(hits[1])
        yi = _diag_xvec(x)
        vi_ = vi === nothing ? (sei === nothing ? nothing : _diag_vec(sei) .^ 2) : _diag_vec(vi)
        type in ("Rosenthal", "Rosenberg", "General") && vi_ === nothing && error("Must specify the 'vi' or 'sei' argument.")
        if type == "Orwin"
            weighted === true && vi_ === nothing && error("Must specify the 'vi' or 'sei' argument.")
            weighted === false && (vi_ = [1.0])
            weighted === nothing && vi_ === nothing && (vi_ = [1.0])
        end
        length(vi_) == 1 && length(yi) > 1 && (vi_ = fill(vi_[1], length(yi)))
        length(yi) != length(vi_) && error("Length of 'yi' and 'vi' (or 'sei') are not the same.")
        yi, vi_ = _diag_subset(subset, length(yi), yi, vi_)
        yi, vi_, _, _ = _diag_naomit(yi, vi_; suffix="")
    end
    any(vi_ .<= 0) && error("Cannot use function when there are non-positive sampling variances in the data.")
    vi = vi_
    k = length(yi)
    k == 1 && error("Stopped because k = 1.")
    interval === nothing && (interval = (0.0, k * 50.0))
    local fsnum
    if type == "Rosenthal" && pool == "stouffer"
        zi = yi ./ sqrt.(vi)
        zavg = abs(sum(zi) / sqrt(k))
        pval = ccdf(_N01, zavg)
        fsnum = max(0.0, k * (zavg / -quantile(_N01, alpha))^2 - k)
        fsnum = _rnd_fsn(fsnum)
        target = NaN
    end
    if type == "Rosenthal" && pool == "fisher"
        zi = yi ./ sqrt.(vi)
        pi_ = ccdf.(_N01, abs.(zi))
        pval = _fsn_fisher(0, pi_, 0)
        if pval >= alpha
            fsnum = 0.0
        else
            fsnum = try
                _diag_uniroot(v -> _fsn_fisher(v, pi_, alpha), interval[1], interval[2]; extend="upX", tol=tol, maxiter=maxiter)
            catch
                error("Could not find fail-safe N using Fisher's method for pooling p-values.")
            end
        end
        fsnum = _rnd_fsn(fsnum)
        target = NaN
    end
    if type == "Binomial"
        kpos = count(>(0), yi)
        pval = _binom_two(kpos, k, 0.5)
        if pval >= alpha
            fsnum = 0.0
        else
            pvalnew = pval; fsnum = 0.0
            while pvalnew < alpha
                fsnum += 2
                pvalnew = _binom_two(kpos + Int(fsnum / 2), k + Int(fsnum), 0.5)
            end
        end
        fsnum = _rnd_fsn(fsnum)
        target = NaN
    end
    if type == "Orwin"
        wi = 1 ./ vi
        est = _diag_wmean(yi, wi)
        target === nothing && (target = est / 2)
        if target == 0
            fsnum = Inf
        else
            sign(target) != sign(est) && (target = -1 * target)
            fsnum = max(0.0, k * (est - target) / target)
        end
        fsnum = _rnd_fsn(fsnum)
    end
    if type == "Rosenberg"
        wi = 1 ./ vi
        est = _diag_wmean(yi, wi)
        zval = est / sqrt(1 / sum(wi))
        pval = 2 * ccdf(_N01, abs(zval))
        vt = 1 / (sum(1 ./ vi) / k)
        fsnum = max(0.0, ((sum(wi .* yi) / -quantile(_N01, alpha / 2))^2 - sum(wi)) * vt)
        fsnum = _rnd_fsn(fsnum)
        target = NaN
    end
    if type == "General"
        method === nothing && (method = is_model ? x.method : "REML")
        if is_model && (x isa RmaMh || x isa RmaPeto)
            error("invalid 'y' type in 'x && y'")
        end
        (is_model && x.tau2_fix) && (tau2fix = _diag_tau2(x))
        tau2 !== nothing && (tau2fix = tau2)
        tst = is_model ? x.test : "z"
        test !== nothing && (tst = test)
        tst != "z" && (exact = true)
        wgt = is_model ? x.weighted : true
        weighted !== nothing && (wgt = weighted === true)
        tmp = try
            _diag_fit_loud(yi, vi; method=method, tau2=tau2fix, test=tst, weighted=wgt)
        catch
            error("Could not fit random-effects model (use verbose=TRUE for more info).")
        end
        vt = 1 / (sum(1 ./ vi) / k)
        est = tmp.beta[1]; tau2_ = _diag_tau2(tmp); pval = tmp.pval[1]
        gen = (yi=yi, vi=vi, vt=vt, est=est, tau2=tau2_, tau2fix=tau2fix, test=tst, weighted=wgt, alpha=alpha, exact=exact,
               method=method, mumiss=mumiss, maxint=maxint)
        genf(v, tg; newest=false) = _fsn_gen(v, gen.yi, gen.vi, gen.vt, gen.est, gen.tau2, gen.tau2fix, gen.test, gen.weighted, tg,
                                             gen.alpha, gen.exact, gen.method, gen.mumiss, gen.maxint; newest=newest)
        tmp2 = nothing
        if target === nothing
            if pval >= alpha
                fsnum = 0.0
            else
                fsnum = try
                    _diag_uniroot(v -> genf(v, nothing), interval[1], interval[2]; extend="upX", tol=tol, maxiter=maxiter)
                catch
                    error("Could not find fail-safe N based on a random-effects model (use verbose=TRUE for more info).")
                end
                fsnum > maxint && (fsnum = Float64(maxint))
                fsnum = _rnd_fsn(fsnum)
                tmp2 = genf(fsnum, nothing; newest=true)
            end
            target = NaN
        else
            sign(target) != sign(est) && (target = -1 * target)
            if target == 0
                fsnum = Inf
            elseif abs(target) >= abs(est)
                fsnum = 0.0
            else
                fsnum = try
                    _diag_uniroot(v -> genf(v, target), interval[1], interval[2]; extend=est > 0 ? "downX" : "upX", tol=tol, maxiter=maxiter)
                catch
                    error("Could not find fail-safe N based on a random-effects model (use verbose=TRUE for more info).")
                end
                fsnum > maxint && (fsnum = Float64(maxint))
                fsnum = _rnd_fsn(fsnum)
                tmp2 = genf(fsnum, target; newest=true)
            end
        end
        if fsnum == 0
            est_fsn, tau2_fsn, pval_fsn = est, tau2_, pval
        else
            est_fsn, tau2_fsn, pval_fsn = tmp2.est_fsn, tmp2.tau2_fsn, tmp2.pval_fsn
        end
        fsnum >= maxint && (ub_sign = ">")
    end
    out = Dict{String,Any}("type" => type, "fsnum" => fsnum, "est" => est, "tau2" => tau2_, "meanes" => est, "pval" => pval,
                            "alpha" => alpha, "target" => target, "method" => type == "General" ? method : missing,       # R: NA
                            "est.fsn" => est_fsn, "tau2.fsn" => tau2_fsn, "pval.fsn" => pval_fsn, "ub.sign" => ub_sign)
    xdig === nothing || (out["digits"] = xdig)
    return FsnResult(out)
end

# ---------------------------------------------------------------------------------------------- tes
function _tes_pow(theta, H0, sei, crit, alt)
    mu = (theta - H0) / sei        # R: pnorm(crit, mean = mu, sd = 1, lower.tail = ) is pnorm5((crit - mu) / 1, ...)
    (isfinite(mu) && isfinite(crit)) || return (alt == "two.sided" ? ccdf(Normal(mu, 1), crit) + cdf(Normal(mu, 1), -crit) :
                                                alt == "greater" ? ccdf(Normal(mu, 1), crit) : cdf(Normal(mu, 1), crit))
    alt == "two.sided" && return RNmath._pnorm(Float64(crit - mu), false, false) + RNmath._pnorm(Float64(-crit - mu), true, false)
    alt == "greater" && return RNmath._pnorm(Float64(crit - mu), false, false)
    return RNmath._pnorm(Float64(crit - mu), true, false)
end
function _poisbin(pw)
    pr = [1.0]
    for pj in pw
        new = zeros(length(pr) + 1)
        new[1:end-1] .+= pr .* (1 - pj)
        new[2:end] .+= pr .* pj
        pr = new
    end
    return pr
end

"""
    tes(x; vi=nothing, sei=nothing, subset=nothing, data=nothing, H0=0, alternative="two.sided", alpha=0.05, theta=nothing,
        tau2=nothing, test=nothing, tes_alternative="greater", tes_alpha=0.10, progbar=false,
        correct=false, rel_tol, subdivisions=100, tau2_lb=0, find_lim=true)

Test of excess significance (Ioannidis and Trikalinos). It compares the observed number of statistically
significant studies with the number expected from the studies' power; too many significant results may
indicate that the set of studies is not representative of all studies done. Counterpart of R's `tes()`.

# Arguments
- `x`: a vector of effect size estimates, or a fitted model (`rma`) object.
- `vi`, `sei`: sampling variances or standard errors (ignored if `x` is a model).
- `H0`: null value for the per-study Wald tests (default 0).
- `alternative`: `"two.sided"` (default), `"greater"` or `"less"`; sidedness of the per-study tests.
- `alpha`: level for the per-study tests (default 0.05).
- `theta`: assumed true average effect; estimated from the data (or taken from the model) if omitted.
- `tau2`: assumed heterogeneity; treated as 0 (or taken from the model) if omitted.
- `test`: `"chi2"`, `"binom"` or `"exact"`; chosen from the data if omitted.
- `tes_alternative`: sidedness of the excess-significance test, default `"greater"`.
- `tes_alpha`: level used when searching for the "limit estimate" (default 0.10).
- `progbar`: show a progress bar (exact test only; default `false`).
- `correct`: continuity-correction switch (default `false`).
- `rel_tol`, `subdivisions`: numerical-integration settings used when `tau2 > 0`.
- `tau2_lb`: lower bound for tau^2 (default 0).
- `find_lim`: whether to search for the limit estimate (default `true`).

Returns a `Dict{String,Any}` keyed by R's element names.

# Example
```julia
yi = [0.10, 0.35, -0.20, 0.50, 0.28, 0.05, 0.40, 0.15]   # made-up effect sizes
vi = [0.04, 0.06, 0.03, 0.09, 0.05, 0.02, 0.08, 0.07]    # made-up sampling variances
res = tes(yi; vi = vi)
res = tes(yi; vi = vi, theta = 0.2, tau2 = 0.01, test = "chi2")
```
"""
function tes(x; vi=nothing, sei=nothing, subset=nothing, data=nothing, H0=0, alternative="two.sided", alpha=0.05, theta=nothing, tau2=nothing, test=nothing,
             tes_alternative="greater", tes_alpha=0.10, progbar=false, correct=false, rel_tol=_DIAG_EPS^0.25, subdivisions=100, tau2_lb=0, find_lim=true,
             digits=nothing)
    xdig = _diag_resdigits(x, digits)   # R: .get.digits() / .set.digits(); the result carries the digits
    alternative = _diag_match(alternative, ["two.sided", "greater", "less"])
    tes_alternative = _diag_match(tes_alternative, ["two.sided", "greater", "less"])
    x, vi, sei, subset = _diag_getx(data, (x, "x"), (vi, "vi"), (sei, "sei"), (subset, "subset"))
    if _diag_isrma(x)
        _diag_chkclass(x; must="rma", notav=["rma.glmm", "rma.mv", "robust.rma", "rma.ls", "rma.gen", "rma.uni.selmodel"])
        th = x.int_only ? Float64(x.beta[1]) : (x.X_f * x.beta)[x.not_na]
        t2 = x isa RmaUni ? _diag_tau2(x) : Float64(x.tau2)
        res = tes(copy(x.yi); vi=copy(x.vi), H0=H0, alternative=alternative, alpha=alpha, theta=th, tau2=t2, test=test,
                  tes_alternative=tes_alternative, tes_alpha=tes_alpha, correct=correct, rel_tol=rel_tol, subdivisions=subdivisions,
                  tau2_lb=tau2_lb, find_lim=find_lim)
        xdig === nothing || (res["digits"] = xdig)
        return res
    end
    yi = _diag_xvec(x)
    vi_ = vi === nothing ? (sei === nothing ? nothing : _diag_vec(sei) .^ 2) : _diag_vec(vi)
    vi_ === nothing && error("Must specify the 'vi' or 'sei' argument.")
    length(yi) != length(vi_) && error("Length of 'yi' and 'vi' (or 'sei') are not the same.")
    (alpha <= 0 || alpha >= 1) && error("Value of 'alpha' needs to be > 0 and < 1.")
    (tes_alpha <= 0 || tes_alpha >= 1) && error("Value of 'tes.alpha' needs to be > 0 and < 1.")
    # R: qnorm(alpha/2, lower.tail=FALSE), qnorm(alpha, lower.tail=FALSE), qnorm(alpha, lower.tail=TRUE) (R's own algorithm:
    # the search for theta.lim compares a power of exactly alpha with tes.alpha)
    crit = alternative == "two.sided" ? RNmath._qnorm(Float64(alpha / 2), false, false) : alternative == "greater" ? RNmath._qnorm(Float64(alpha), false, false) :
           RNmath._qnorm(Float64(alpha), true, false)
    length(H0) != 1 && error("Argument 'H0' must specify a single value.")
    H0 = Float64(H0 isa Number ? H0 : H0[1])
    k_f = length(yi)
    local single_theta, est_theta, theta_1, theta_v
    if theta === nothing
        single_theta = true; est_theta = true; theta_v = zeros(k_f); theta_1 = NaN
    else
        th = theta isa Number ? [Float64(theta)] : Float64.(theta)
        if length(th) == 1
            single_theta = true; est_theta = false; theta_1 = th[1]; theta_v = fill(th[1], k_f)
        else
            single_theta = false; est_theta = false; theta_v = th; theta_1 = NaN
        end
        length(theta_v) != k_f && error("Length of 'theta' and 'yi' are not the same.")
    end
    yi, vi_, theta_v = _diag_subset(subset, k_f, yi, vi_, theta_v)
    has = isnan.(yi) .| isnan.(vi_) .| isnan.(theta_v)
    if any(has)
        n = sum(has)
        yi = yi[.!has]; vi_ = vi_[.!has]; theta_v = theta_v[.!has]
        @warn "$n $(n > 1 ? "studies" : "study") with NAs omitted from the test."
    end
    k = length(yi)
    k == 0 && error("Stopped because k = 0.")
    sei_ = _diag_rsqrt(vi_)
    zi = (yi .- H0) ./ sei_
    notau = tau2 === nothing || tau2 <= tau2_lb
    wi = notau ? 1 ./ vi_ : 1 ./ (vi_ .+ tau2)
    if est_theta
        theta_1 = _diag_wmean(yi, wi)
        theta_v = fill(theta_1, k)
    end
    pw = zeros(k)
    if notau
        pw = [_tes_pow(theta_v[i], H0, sei_[i], crit, alternative) for i in 1:k]
    else
        tau = sqrt(tau2)
        for i in 1:k
            f(xx) = _tes_pow(xx, H0, sei_[i], crit, alternative) * pdf(Normal(theta_v[i], tau), xx)
            val = try   # R: try(integrate(...)) and stop("Could not integrate over density in study i.")
                _qags(f, theta_v[i] - 5tau, theta_v[i] + 5tau; epsabs=rel_tol, epsrel=rel_tol, limit=subdivisions)[1]
            catch
                error("Could not integrate over density in study $i.")
            end
            pw[i] = val
        end
    end
    sig = alternative == "two.sided" ? abs.(zi) .>= crit : alternative == "greater" ? zi .>= crit : zi .<= crit
    E = sum(pw); O = sum(sig)
    # R: O <- sum(sig) is NA when a test statistic is missing (a negative sampling variance), and O:k or 0:O then stops
    (any(isnan, zi) && tes_alternative != "two.sided") && error("NA/NaN argument")
    js = tes_alternative == "two.sided" ? (0:k) : tes_alternative == "greater" ? (O:k) : (0:O)
    if test === nothing
        tot = sum(binomial(BigInt(k), BigInt(j)) for j in js)
        test = tot <= 10^6 ? "exact" : "chi2"
    else
        test = _diag_match(test, ["chi2", "binom", "exact"])
    end
    X2 = NaN; pval = NaN
    if test == "chi2"
        X2, pval = _prop_test(O, k, E / k, tes_alternative, correct)
    elseif test == "binom"
        pval = _binom_test(O, k, E / k, tes_alternative)
    else
        # R: combn(k, j) fails once choose(k, j) exceeds the largest integer
        any(j -> j != 0 && j != k && binomial(BigInt(k), BigInt(j)) > 2147483647, js) &&
            error("Number of combinations too large to do an exact test (use test=\"chi2\" or test=\"binomial\" instead).")
        pall = _poisbin(pw)
        prj = [pall[j + 1] for j in js]
        if tes_alternative == "two.sided"
            pval = sum(prj[prj .<= prj[O + 1] + _DIAG_EPS^0.5])
        else
            pval = sum(prj)
        end
        pval = min(pval, 1.0)
    end
    theta_lim = nothing
    if find_lim && single_theta
        lim(th; ta=tes_alternative, tal=tes_alpha, fl=false) =
            tes(yi; vi=vi_, H0=H0, alternative=alternative, alpha=alpha, theta=th, tau2=tau2, test=test, tes_alternative=ta,
                tes_alpha=tal, correct=correct, rel_tol=rel_tol, subdivisions=subdivisions, tau2_lb=tau2_lb, find_lim=fl)["pval"] - tal
        solve(lo, hi, ext) = try
            _diag_uniroot(lim, lo, hi; extend=ext)
        catch
            NaN
        end
        if tes_alternative == "greater"
            d0 = lim(H0)
            isnan(d0) && error("missing value where TRUE/FALSE needed")   # R: if (diff.H0 >= 0)
            theta_lim = d0 >= 0 ? NaN : (theta_1 >= H0 ? solve(H0, theta_1, "upX") : solve(theta_1, H0, "downX"))
        end
        if tes_alternative == "less"
            d0 = lim(H0)
            isnan(d0) && error("missing value where TRUE/FALSE needed")   # R: if (diff.H0 <= 0)
            theta_lim = d0 <= 0 ? NaN : (theta_1 >= H0 ? solve(H0, theta_1, "downX") : solve(theta_1, H0, "upX"))
        end
        if tes_alternative == "two.sided"
            f2(ta) = tes(yi; vi=vi_, H0=H0, alternative=alternative, alpha=alpha, theta=theta_1, tau2=tau2, test=test, tes_alternative=ta,
                         tes_alpha=tes_alpha / 2, correct=correct, rel_tol=rel_tol, subdivisions=subdivisions, tau2_lb=tau2_lb,
                         find_lim=true)["theta.lim"]
            theta_lim = [f2("greater"), f2("less")]
        end
    end
    out = Dict{String,Any}("k" => k, "O" => O, "E" => E, "OEratio" => O / E, "test" => test, "X2" => X2, "pval" => pval,
                           "power" => pw, "sig" => sig, "theta" => single_theta ? theta_1 : theta_v, "theta.lim" => theta_lim,
                           "tes.alternative" => tes_alternative, "tes.alpha" => tes_alpha)
    xdig === nothing || (out["digits"] = xdig)
    return TesResult(out)
end

# ---------------------------------------------------------------------------------------------- hc
"""
    hc(object; transf=nothing, targs=nothing, control=nothing)

Henmi and Copas pooled estimate and confidence interval under a random-effects model. It uses
equal-effects (inverse-variance) weights, which do not change with the amount of heterogeneity, so the estimate is
less affected by some forms of publication bias; heterogeneity (DerSimonian-Laird) still enters the standard error. It
is meant as a sensitivity analysis after fitting a model. Counterpart of R's `hc()` for `rma.uni` objects.

# Arguments
- `object`: a fitted `rma` model without moderators (equal- or random-effects). Location-scale, general and
  selection models are not supported.
- `transf`: optional function applied to the estimate and interval bounds (for example `exp`).
- `targs`: optional extra arguments for `transf`.
- `control`: optional settings for the iterative algorithm; defaults are used if omitted.

Returns a `Dict{String,Any}` keyed by R's element names (pooled estimate, standard error, CI bounds, tau^2, ...).

# Example
```julia
yi = [0.10, 0.35, -0.20, 0.50, 0.28, 0.05, 0.40, 0.15]   # made-up effect sizes
vi = [0.04, 0.06, 0.03, 0.09, 0.05, 0.02, 0.08, 0.07]    # made-up sampling variances
fit = rma(yi, vi)
res = hc(fit)
res = hc(fit; transf = exp)
```
"""
function hc(object; transf=nothing, targs=nothing, control=nothing, digits=nothing)
    x = object
    _diag_nomethod(x, "hc")
    _diag_chkclass(x; must="rma.uni", notav=["rma.ls", "rma.gen", "rma.uni.selmodel"])
    x.int_only || error("Method only applicable to models without moderators.")
    yi = copy(x.yi); vi = copy(x.vi)
    k = length(yi)
    k == 1 && error("Stopped because k = 1.")
    x.allvipos || error("Cannot use method when one or more sampling variances are non-positive.")
    level = _diag_level(x.level)     # R (hc.rma.uni): .level(x$level), on the stored value
    con = Dict{String,Any}("tol" => _DIAG_EPS^0.25, "maxiter" => 1000)
    if control !== nothing
        for (kk, vv) in pairs(control)
            ks = String(kk)
            hits = filter(n -> startswith(n, ks), collect(keys(con)))
            length(hits) == 1 && (con[hits[1]] = vv)
        end
    end
    if targs === nothing && transf !== nothing && transf in (transf_exp_int, transf_ilogit_int, transf_iprobit_int, transf_ztor_int,
                                                             transf_iarcsin_int, transf_iahw_int, transf_iabt_int, transf_dtocles_int,
                                                             transf_exp_mode, transf_ilogit_mode, transf_iprobit_mode, transf_ztor_mode,
                                                             transf_iarcsin_mode, transf_iahw_mode, transf_iabt_mode)
        targs = (tau2=_diag_tau2(x),)
    end
    wi = 1 ./ vi
    W1 = sum(wi); W2 = sum(wi .^ 2) / W1; W3 = sum(wi .^ 3) / W1; W4 = sum(wi .^ 4) / W1
    beta = sum(wi .* yi) / W1
    Q = sum(wi .* (yi .- beta) .^ 2)
    tau2 = max(0.0, (Q - (k - 1)) / (W1 - W2))
    vb = (tau2 * W2 + 1) / W1
    se = sqrt(vb)
    VR = 1 + tau2 * W2
    SDR = sqrt(VR)
    EQ(r) = (k - 1) + tau2 * (W1 - W2) + (tau2^2) * ((1 / VR^2) * (r^2) - 1 / VR) * (W3 - W2^2)
    function VQ(r)
        rsq = r^2; rec = 1 / VR^2
        2 * (k - 1) + 4 * tau2 * (W1 - W2) + 2 * tau2^2 * (W1 * W2 - 2 * W3 + W2^2) +
        4 * tau2^2 * (rec * rsq - 1 / VR) * (W3 - W2^2) +
        4 * tau2^3 * (rec * rsq - 1 / VR) * (W4 - 2 * W2 * W3 + W2^3) +
        2 * tau2^4 * (rec - 2 * (1 / VR^3) * rsq) * (W3 - W2^2)^2
    end
    finv(f) = (W1 / W2 - 1) * ((f^2) - 1) + (k - 1)
    function eqn(xx)
        integrand(r) = begin
            sc = VQ(SDR * r) / EQ(SDR * r)
            sh = EQ(SDR * r)^2 / VQ(SDR * r)
            arg = xx == 0 ? Inf : finv(r / xx)
            val = isinf(arg) ? 1.0 : gamma_inc(sh, arg / sc)[1]
            val * pdf(_N01, r)
        end
        val, _, ier = _qagi_gen(integrand, Float64(xx), 1)
        ier != 0 && error("integrate() failed with error code $ier")
        return val - level / 2
    end
    t0 = try
        _diag_uniroot(eqn, 0.0, 2.0; tol=con["tol"], maxiter=Int(con["maxiter"]))
    catch
        error("Error in uniroot().")
    end
    u0 = SDR * t0
    ci_lb = beta - u0 * se; ci_ub = beta + u0 * se
    beta_rma = Float64(x.beta[1]); se_rma = Float64(x.se[1]); ci_lb_rma = Float64(x.ci_lb[1]); ci_ub_rma = Float64(x.ci_ub[1])
    if transf !== nothing && transf !== false
        f = targs === nothing ? (v -> transf(v)) :
            (targs isa AbstractVector || targs isa Tuple) && !applicable(transf, 0.0; targs=targs) ?
                (v -> _hc_positional(transf, v, targs)) : (v -> transf(v; targs=targs))
        first1(z) = z isa AbstractArray ? z[1] : z
        beta = first1(f(beta)); beta_rma = first1(f(beta_rma)); se = NaN; se_rma = NaN
        ci_lb = first1(f(ci_lb)); ci_ub = first1(f(ci_ub)); ci_lb_rma = first1(f(ci_lb_rma)); ci_ub_rma = first1(f(ci_ub_rma))
    end
    ci_lb, ci_ub = min(ci_lb, ci_ub), max(ci_lb, ci_ub)
    ci_lb_rma, ci_ub_rma = min(ci_lb_rma, ci_ub_rma), max(ci_lb_rma, ci_ub_rma)
    out = Dict{String,Any}("beta" => beta, "se" => se, "ci.lb" => ci_lb, "ci.ub" => ci_ub, "beta.rma" => beta_rma, "se.rma" => se_rma,
                            "ci.lb.rma" => ci_lb_rma, "ci.ub.rma" => ci_ub_rma, "method" => "DL", "method.rma" => x.method,
                            "tau2" => tau2, "tau2.rma" => _diag_tau2(x))
    xdig = _diag_resdigits(x, digits)    # R: .get.digits(); the result carries the digits
    xdig === nothing || (out["digits"] = xdig)
    return HcResult(out)
end

# R: do.call(transf, c(list(x), targs)) for a plain function: the extra arguments are passed positionally
function _hc_positional(transf, v, targs)
    n = length(targs) + 1
    if !applicable(transf, v, targs...)
        nm = String(nameof(transf))
        req = maximum((m.nargs - 1 for m in methods(transf)); init=1)
        error("$n arguments passed to '$nm' which requires $req")
    end
    return transf(v, targs...)
end

# ---------------------------------------------------------------------------------------------- hettest
function _re_fit_quick(yi, vi, method; threshold=1e-5, maxiter=100)
    k = length(yi)
    wi = 1 ./ vi
    sumwi = sum(wi)
    theta = sum(wi .* yi) / sumwi
    Q = sum(wi .* (yi .- theta) .^ 2)
    tau2 = 0.0
    method == "EE" && (tau2 = 0.0)
    method == "HS" && (tau2 = max(0.0, (Q - k) / sumwi))
    method == "HSk" && (tau2 = max(0.0, (k / (k - 1) * Q - k) / sumwi))
    if method == "HE"
        m = sum(yi) / k
        tau2 = max(0.0, sum((yi .- m) .^ 2) / (k - 1) - sum(vi) / k)
    end
    method in ("DL", "ML", "REML", "EB") && (tau2 = max(0.0, (Q - (k - 1)) / (sumwi - sum(wi .^ 2) / sumwi)))
    if method in ("ML", "REML", "EB")
        tau2 = max(0.01, tau2)
        diff = 1.0; conv = 1; it = 1
        while diff > threshold
            if it > maxiter
                conv = 0
                break
            end
            old = tau2
            wi = 1 ./ (tau2 .+ vi)
            sumwi = sum(wi)
            mu = sum(wi .* yi) / sumwi
            method == "ML" && (tau2 = sum(wi .^ 2 .* ((yi .- mu) .^ 2 .- vi)) / sum(wi .^ 2))
            method == "REML" && (tau2 = sum(wi .^ 2 .* ((yi .- mu) .^ 2 .- vi)) / sum(wi .^ 2) + 1 / sumwi)
            method == "EB" && (tau2 = sum(wi .* (k / (k - 1) .* ((yi .- mu) .^ 2) .- vi)) / sumwi)
            tau2 = max(0.0, tau2)
            diff = abs(tau2 - old)
            it += 1
        end
        conv == 0 && error("")
    end
    wi = 1 ./ (tau2 .+ vi)
    sumwi = sum(wi)
    mu = sum(wi .* yi) / sumwi
    ldn = sum(logpdf.(Normal.(mu, sqrt.(vi .+ tau2)), yi))
    ll = method == "REML" ? ldn + 1 / 2 * log(2 * k * pi) - 1 / 2 * log(sumwi) : ldn
    return (beta=mu, b=mu, vb=1 / sumwi, tau2=tau2, ll=ll, ei=yi .- mu, hi=wi ./ sumwi)
end

function _het_esttau2i(yi, vi, method, res0, mom, init, threshold, maxiter)
    if mom
        vari = res0.ei .^ 2 ./ (1 .- res0.hi)
        return max.(0.0, vari .- vi)
    end
    k = length(yi)
    tau2i = copy(init); diffs = fill(10.0, k); conv = 1; it = 1
    while any(diffs .> threshold)
        if it > maxiter
            conv = 0
            break
        end
        old = copy(tau2i)
        wi = 1 ./ (tau2i .+ vi)
        sumwi = sum(wi)
        mu = sum(wi .* yi) / sumwi
        tau2i = method == "ML" ? (yi .- mu) .^ 2 .- vi : (yi .- mu) .^ 2 .- vi .+ 1 / sumwi
        tau2i[tau2i .< 0] .= 0
        diffs = abs.(tau2i .- old)
        it += 1
    end
    conv == 0 && error("")
    return tau2i
end

# R's solve(A): LAPACK dgesv on the identity (R's own LAPACK 3.12 dgetrf2: partial pivoting, the column below the pivot scaled by
# the reciprocal of the pivot), and an error when rcond(A) < .Machine$double.eps ("computationally singular").
# inv() (getrf + getri) rounds differently; the REML information matrix of hettest() is exactly singular for k = 2, and
# the statistic then depends on the rounding of every operation.
function _r_solve(A::AbstractMatrix{Float64})
    n = size(A, 1)
    anorm = LinearAlgebra.opnorm(A, 1)
    F = Matrix{Float64}(A)
    piv = collect(1:n)
    for j in 1:n
        p = j - 1 + argmax(abs.(@view F[j:n, j]))
        F[p, j] == 0 && error("Lapack routine dgesv: system is exactly singular: U[$j,$j] = 0")
        if p != j
            F[[j, p], :] = F[[p, j], :]
            piv[[j, p]] = piv[[p, j]]
        end
        r = 1 / F[j, j]
        for i in j+1:n; F[i, j] *= r; end
        for c in j+1:n, i in j+1:n; F[i, c] -= F[i, j] * F[j, c]; end
    end
    rc = LinearAlgebra.LAPACK.gecon!('1', copy(F), anorm)
    rc < eps(Float64) && error("system is computationally singular: reciprocal condition number = $rc")
    B = zeros(n, n)
    for i in 1:n; B[i, piv[i]] = 1.0; end
    for c in 1:n, k in 1:n, i in k+1:n; B[i, c] -= B[k, c] * F[i, k]; end        # L y = P b
    for c in 1:n, k in n:-1:1
        B[k, c] /= F[k, k]
        for i in 1:k-1; B[i, c] -= B[k, c] * F[i, k]; end                          # U x = y
    end
    return B
end
# u' B u with plain (unfused) multiply-adds in R's order: (t(u) %*% B) %*% u
function _qf(u, B)
    n = length(u)
    y = zeros(n)
    for j in 1:n
        acc = 0.0
        for i in 1:n; acc += u[i] * B[i, j]; end
        y[j] = acc
    end
    acc = 0.0
    for j in 1:n; acc += y[j] * u[j]; end
    return acc
end

function _het_info_REML(vari)
    wi = 1 ./ vari
    S = sum(wi)
    v = 1 ./ (sqrt(2) * S .* vari .^ 2)
    Imat = v * v'
    for i in eachindex(wi)
        Imat[i, i] = 1 / 2 * (wi[i] - 1 / (S * vari[i]^2))^2
    end
    return Imat
end
function _het_lrt(yi, vi, method, res0, tau2i)
    k = length(yi)
    vari = tau2i .+ vi
    wi = 1 ./ vari
    mu = sum(wi .* yi) / sum(wi)
    ll = sum(logpdf.(Normal.(mu, sqrt.(vari)), yi))
    method == "REML" && (ll += 1 / 2 * log(2 * k * pi) - 1 / 2 * log(sum(wi)))
    x2 = -2 * (res0.ll - ll)
    return (statistic=x2, df=k - 1, pval=ccdf(Chisq(k - 1), x2))
end
function _het_wald(yi, vi, method, tau2i)
    k = length(yi)
    vari = tau2i .+ vi
    V = nothing
    if method == "ML"
        V = Matrix(Diagonal(2 .* vari .^ 2))
    else
        Imat = _het_info_REML(vari)
        V = try
            _r_solve(Imat)
        catch
            return (statistic=NaN, df=k - 1, pval=NaN, se_tau2i=fill(NaN, k))
        end
    end
    se = sqrt.(diag(V))
    X = hcat(ones(k - 1), -Matrix(1.0*LinearAlgebra.I, k - 1, k - 1))
    d = X * tau2i
    Vd = X * V * X'
    W = try
        _r_solve(Vd)
    catch
        return (statistic=NaN, df=k - 1, pval=NaN, se_tau2i=se)
    end
    x2 = _qf(d, W)
    return (statistic=x2, df=k - 1, pval=ccdf(Chisq(k - 1), x2), se_tau2i=se)
end
function _het_score(yi, vi, method, res0)
    k = length(yi)
    mu = res0.b
    vari = res0.tau2 .+ vi
    wi = 1 ./ vari
    if method == "ML"
        x2 = 1 / 2 * sum((wi .* (yi .- mu) .^ 2 .- 1) .^ 2)
    else
        S = sum(wi)
        Ui = 1 / 2 .* wi .^ 2 .* (yi .- mu) .^ 2 .- 1 / 2 .* wi .+ 1 / 2 .* wi .^ 2 ./ S
        Imat = _het_info_REML(vari)
        invI = try
            _r_solve(Imat)
        catch
            return (statistic=NaN, df=k - 1, pval=NaN)
        end
        x2 = _qf(Ui, invI)
    end
    return (statistic=x2, df=k - 1, pval=ccdf(Chisq(k - 1), x2))
end
function _het_ks(v, cdf_)
    k = length(v)
    v = sort(v)
    Fx = cdf_.(v)
    Dp = maximum((1:k) ./ k .- Fx); Dm = maximum(Fx .- (0:(k - 1)) ./ k)
    return (statistic=max(Dp, Dm), df=nothing, pval=NaN)
end
function _het_ad(v, cdf_)
    k = length(v)
    v = sort(v)
    Fx = clamp.(cdf_.(v), _DIAG_EPS, 1 - _DIAG_EPS)
    A2 = -k - sum((2 .* (1:k) .- 1) .* (log.(Fx) .+ log.(1 .- reverse(Fx)))) / k
    return (statistic=A2, df=nothing, pval=NaN)
end
function _het_one(t, yi, vi, method, res0, t2i, ri)
    t == "lrt" && return _het_lrt(yi, vi, method, res0, t2i)
    t == "wald" && return _het_wald(yi, vi, method, t2i)
    t == "score" && return _het_score(yi, vi, method, res0)
    t == "ksn" && return _het_ks(ri, z -> cdf(_N01, z))
    t == "ksx2" && return _het_ks(ri .^ 2, z -> cdf(Chisq(1), z))
    t == "adn" && return _het_ad(ri, z -> cdf(_N01, z))
    return _het_ad(ri .^ 2, z -> cdf(Chisq(1), z))
end

"""
    hettest(x; vi=nothing, sei=nothing, subset=nothing, data=nothing, method="REML", test="score", boot=true, control=nothing,
            model=nothing, seed=nothing, mom=false, method_given=false, progbar=false)

Test whether the heterogeneity in the true effects is heteroscedastic, that is, whether tau^2 differs between
studies. It checks the usual random-effects assumption that tau^2 is the same for all studies. Counterpart of R's `hettest()`.

# Arguments
- `x`: a vector of effect size estimates, or a fitted random-effects `rma` model (ML or REML).
- `vi`, `sei`: sampling variances or standard errors (ignored if `x` is a model).
- `method`: `"REML"` (default) or `"ML"`; ignored if `x` is a model, whose method is used.
- `test`: `"score"` (default), `"lrt"`, `"wald"`, or residual-based `"ksn"`, `"ksx2"`, `"adn"`, `"adx2"`
  (Kolmogorov-Smirnov / Anderson-Darling on Pearson residuals). Case insensitive.
- `boot`: `true` (default) uses parametric bootstrap p-values with 1000 samples; a number sets the number of
  samples; `false` uses the chi-square approximation, which is not exact.
- `control`: optional list of control values.
- `model`: a pre-fitted null model; set internally when `x` is a model, normally left alone.
- `seed`: random seed for the bootstrap.
- `mom`: passed to the study-specific tau^2 estimation (default `false`).
- `method_given`: set to `true` to be warned that `method` is ignored when `x` is a model.
- `progbar`: show a progress bar during bootstrapping (default `false`).

Returns a `Dict{String,Any}` keyed by R's element names (statistic and p-value per requested test).

# Example
```julia
yi = [0.10, 0.35, -0.20, 0.50, 0.28, 0.05, 0.40, 0.15]   # made-up effect sizes
vi = [0.04, 0.06, 0.03, 0.09, 0.05, 0.02, 0.08, 0.07]    # made-up sampling variances
res = hettest(yi; vi = vi, boot = false)                  # chi-square p-value only
res = hettest(yi; vi = vi, test = "lrt", boot = 500, seed = 1)
```
"""
function hettest(x; vi=nothing, sei=nothing, subset=nothing, data=nothing, method="REML", test="score", boot=true, control=nothing, model=nothing,
                 seed=nothing, mom=false, method_given=false, progbar=false, digits=nothing)
    tests = test isa AbstractString ? [lowercase(test)] : [lowercase(t) for t in test]
    for t in tests
        t in ("lrt", "wald", "score", "ksn", "ksx2", "adn", "adx2") || error("Unknown option specified for the 'test' argument.")
    end
    method in ("ML", "REML") || error("Test must be based on ML/REML estimation.")
    x, vi, sei, subset = _diag_getx(data, (x, "x"), (vi, "vi"), (sei, "sei"), (subset, "subset"))
    ntest = length(tests)
    if _diag_isrma(x)
        _diag_chkclass(x; must="rma", notav=["rma.glmm", "rma.mv", "robust.rma", "rma.ls", "rma.gen", "rma.uni.selmodel"])
        x.int_only || error("Test only applicable to models without moderators.")
        (vi !== nothing || sei !== nothing || subset !== nothing) && @warn "Arguments 'vi', 'sei', and 'subset' ignored when 'x' is a model object."
        method_given && @warn "Argument 'method' ignored when 'x' is a model object."
        yi = copy(x.yi); vi_ = copy(x.vi)
        xdig = _diag_resdigits(x, digits)    # R: .get.digits(digits, xdigits = x$digits); the result carries the digits
        if x.method in ("ML", "REML")
            res = hettest(yi; vi=vi_, method=x.method, test=test, boot=boot, control=control, model=x, seed=seed, mom=mom)
        else
            @warn "Model was not fitted with ML or REML estimation, but the test will be based on $method estimation."
            res = hettest(yi; vi=vi_, method=method, test=test, boot=boot, control=control, seed=seed, mom=mom)
        end
        xdig === nothing || (res["digits"] = xdig)
        return res
    end
    yi = _diag_xvec(x)
    vi_ = vi === nothing ? (sei === nothing ? nothing : _diag_vec(sei) .^ 2) : _diag_vec(vi)
    vi_ === nothing && error("Must specify the 'vi' or 'sei' argument.")
    length(yi) != length(vi_) && error("Length of 'yi' and 'vi' (or 'sei') are not the same.")
    yi, vi_ = _diag_subset(subset, length(yi), yi, vi_)
    yi, vi_, _, _ = _diag_naomit(yi, vi_)
    k = length(yi)
    k <= 1 && error("Stopped because k <= 1.")
    if boot isa Number && !(boot isa Bool)
        iter = max(1, Int(round(boot))); bootv = fill(true, ntest)
    else
        iter = 1000; bootv = fill(boot === true, ntest)
        for (j, t) in enumerate(tests)
            t in ("ksn", "ksx2", "adn", "adx2") && (bootv[j] = true)
        end
    end
    con = Dict{String,Any}("tau2i_init" => nothing, "threshold" => 1e-8, "maxiter" => 1000)
    if control !== nothing
        for (kk, vv) in pairs(control)
            ks = replace(String(kk), "." => "_")
            hits = filter(n -> startswith(n, ks), collect(keys(con)))
            length(hits) == 1 && (con[hits[1]] = vv)
        end
    end
    local res0
    if model === nothing
        res0 = try
            _re_fit_quick(yi, vi_, method; threshold=con["threshold"], maxiter=con["maxiter"])
        catch
            error("Could not fit the null model.")
        end
    else
        t2 = _diag_tau2(model)
        wi0 = 1 ./ (vi_ .+ t2)
        fs = method == "ML" ? model.fit_stats.ML : model.fit_stats.REML
        res0 = (beta=model.beta[1], b=model.beta[1], tau2=t2, ei=yi .- model.beta[1], hi=wi0 ./ sum(wi0), ll=fs[1])
    end
    if con["tau2i_init"] === nothing
        init = fill(res0.tau2, k); init[init .<= 0.01] .= 0.01
        con["tau2i_init"] = init
    end
    init = con["tau2i_init"] isa Number ? fill(Float64(con["tau2i_init"]), k) : Float64.(con["tau2i_init"])
    length(init) == 1 && (init = fill(init[1], k))
    any(isnan.(init)) && error("No missing values allowed in 'tau2i.init'.")
    any(init .< 0) && error("Value(s) of 'tau2i.init' must be >= 0.")
    length(init) != k && error("Length of the 'tau2i.init' argument ($(length(init))) does not match the actual number of variance components ($k).")
    mu_hat = res0.beta
    vari = vi_ .+ res0.tau2
    ri = (yi .- mu_hat) ./ sqrt.(vari)
    sim = nothing; sboot = nothing
    if any(bootv)
        rng = RRng(seed === nothing ? rand(1:2^31 - 1) : seed)
        sboot = fill(NaN, iter, ntest)
        sim = zeros(k, iter)
        for b in 1:iter
            sim[:, b] = rnorm!(rng, k, fill(mu_hat, k), sqrt.(vari))
        end
        sim[:, 1] = yi
    end
    tau2i = fill(NaN, k)
    t2err = false
    try
        tau2i = _het_esttau2i(yi, vi_, method, res0, mom, init, con["threshold"], con["maxiter"])
    catch
        t2err = true
    end
    t2err && any(t -> t in ("lrt", "wald"), tests) && error("Could not estimate the tau^2_i values.")
    statistic = zeros(ntest); df = Any[nothing for _ in 1:ntest]; pval = zeros(ntest)
    se_tau2i = nothing
    for (j, t) in enumerate(tests)
        out = _het_one(t, yi, vi_, method, res0, tau2i, ri)
        statistic[j] = out.statistic; df[j] = out.df; pval[j] = out.pval
        t == "wald" && (se_tau2i = out.se_tau2i)
    end
    if !isnan(statistic[end]) && any(bootv)
        for b in 1:iter
            r0b = try
                _re_fit_quick(sim[:, b], vi_, method; threshold=con["threshold"], maxiter=con["maxiter"])
            catch
                continue
            end
            rib = (sim[:, b] .- r0b.beta) ./ sqrt.(vi_ .+ r0b.tau2)
            t2b = fill(NaN, k)
            if any(t -> t in ("lrt", "wald"), tests)
                try
                    t2b = _het_esttau2i(sim[:, b], vi_, method, r0b, mom, init, con["threshold"], con["maxiter"])
                catch
                    continue
                end
            end
            for (j, t) in enumerate(tests)
                bootv[j] && (sboot[b, j] = _het_one(t, sim[:, b], vi_, method, r0b, t2b, rib).statistic)
            end
        end
        for j in 1:ntest
            if bootv[j]
                col = filter(!isnan, sboot[:, j])
                pval[j] = isempty(col) ? NaN : sum(col .> statistic[j]) / length(col)
            end
        end
    end
    res = Dict{String,Any}("statistic" => statistic, "df" => df, "pval" => pval, "method" => method, "test" => tests, "boot" => bootv,
                           "iter" => iter, "tau2i" => tau2i)
    "wald" in tests && (res["se.tau2i"] = se_tau2i)
    any(bootv) && (res["statistic.boot"] = [sboot[:, j] for j in 1:size(sboot, 2)])
    xdig = _diag_resdigits(x, digits)    # R: .set.digits() for a vector
    xdig === nothing || (res["digits"] = xdig)
    return HettestResult(res)
end

# ---------------------------------------------------------------------------------------------- vif
function _format_btt(btt)
    btt = collect(Int.(btt))
    length(btt) <= 1 && return string(btt[1])
    btt = sort(btt)
    sav = String[]
    while !isempty(btt)
        d = diff(btt)
        runs = Int[]
        vals = Int[]
        for v in d
            if !isempty(vals) && vals[end] == v
                runs[end] += 1
            else
                push!(vals, v); push!(runs, 1)
            end
        end
        if !isempty(vals) && vals[1] == 1
            append!(sav, [string(btt[1]), ":", string(btt[runs[1] + 1])])
            btt = btt[(runs[1] + 2):end]
            push!(sav, ",")
        else
            append!(sav, [string(btt[1]), ","])
            btt = btt[2:end]
        end
    end
    return join(sav[1:end-1])
end

_diag_det(A) = isempty(A) ? 1.0 : det(A)
# R 4.6 stats::cov2cor(V): Is = sqrt(1/D) where D = diag(V) > 0 and NaN elsewhere; r <- Is * V * rep(Is, each = p); the diagonal is
# then set to 1 (so a variance of 0 gives 1 on the diagonal and NaN off it, not NaN everywhere)
function _diag_cov2cor(V)
    D = diag(V)
    Is = [(!isnan(d) && d > 0) ? sqrt(1 / d) : NaN for d in D]
    r = (Is .* V) .* transpose(Is)
    for i in 1:size(r, 1)
        r[i, i] = 1.0
    end
    return r
end

# R: .set.btt (1-based); same rules as the Python/R version
function _diag_setbtt(btt, p, int_incl, xnames; fixed=false)
    if btt isa AbstractString
        hits = fixed ? [i for (i, n) in enumerate(xnames) if occursin(btt, n)] : (rx = _rregex(btt); [i for (i, n) in enumerate(xnames) if occursin(rx, n)])
        isempty(hits) && error("Cannot identify coefficient(s) corresponding to the specified 'btt' string.")
        return hits
    end
    b = sort(unique(Int.(round.(collect(btt)))))
    any(<(0), b) && any(>(0), b) && error("Cannot mix positive and negative 'btt' values.")
    out = any(<(0), b) ? [v for v in 1:p if !(-v in b)] : [v for v in b if 1 <= v <= p]
    isempty(out) && error("Non-existent coefficient(s) specified via 'btt'.")
    return out
end
function _diag_setbtt_names(names, xnames, fixed)
    out = Int[]
    for nm in names
        append!(out, _diag_setbtt(nm, length(xnames), true, xnames; fixed=fixed))
    end
    return sort(unique(out))
end

function _diag_refit_vcov(x, Xbtt, Zbtt, coef)
    if x isa RmaLs
        u = x.uni
        tmp = _diag_fit(u.yi, u.vi; weights=u.weights, mods=Xbtt, intercept=false, scale=Zbtt, link=x.link, method=u.method,
                      weighted=u.weighted, test=u.test, level=100 * (1 - u.level), control=u.user_control)
        return coef == "beta" ? tmp.uni.vb : tmp.va
    elseif x isa RmaUni
        tmp = _diag_fit(x.yi, x.vi; weights=x.weights, mods=Xbtt, intercept=false, method=x.method, weighted=x.weighted, test=x.test,
                      level=100 * (1 - x.level), tau2=(x.tau2_fix ? _diag_tau2(x) : nothing), control=x.user_control, skipr2=true)
        return tmp.vb
    end
    x isa RmaMv && return _rd_mv_refit(x, Xbtt).vb        # R: .compvif() refits with rma.mv()
    throw(NotImplementedInPort("vif(reestimate=TRUE) is not available for this model class."))
end

function _diag_compvif(j, btt, vcov, xintercept, intercept, colnames, obj, coef, X, Z, V)
    bj = collect(btt[j])
    local gvif
    if obj === nothing
        if xintercept && !intercept
            vcov = vcov[2:end, 2:end]
            bj = bj .- 1
            bj = filter(>(0), bj)
        end
        rb = _diag_cov2cor(vcov)
        rest = [i for i in 1:size(rb, 1) if !(i in bj)]
        gvif = _diag_det(rb[bj, bj]) * _diag_det(rb[rest, rest]) / _diag_det(rb)
    else
        xintercept && !intercept && (bj = filter(>(1), bj))
        local Xbtt, Zbtt
        if coef == "beta"
            Xbtt = X[:, bj]; Zbtt = Z
            xintercept && !intercept && !(bj == [1]) && (Xbtt = hcat(ones(size(Xbtt, 1)), Xbtt))
        else
            Xbtt = X; Zbtt = Z[:, bj]
            xintercept && !intercept && !(bj == [1]) && (Zbtt = hcat(ones(size(Zbtt, 1)), Zbtt))
        end
        Vt = try
            _diag_refit_vcov(obj, Xbtt, Zbtt, coef)
        catch e
            e isa NotImplementedInPort && rethrow()
            nothing
        end
        if Vt === nothing
            gvif = NaN
        elseif xintercept && !intercept
            gvif = _diag_det(V[bj, bj]) / _diag_det(Vt[2:end, 2:end])
        else
            gvif = _diag_det(V[bj, bj]) / _diag_det(Vt)
        end
    end
    m = length(bj)
    gsif = gvif^(1 / (2m))
    (obj === nothing && xintercept && !intercept) && (bj = bj .+ 1)
    coefname = length(bj) == 1 ? colnames[bj[1]] : ""
    return Dict{String,Any}("coefs" => _format_btt(bj), "coefname" => coefname, "m" => m, "vif" => gvif, "sif" => gsif)
end

function _diag_vifblock(x, spec_in, missing_, p, int_incl, names, xint, V, coef, fixed, intercept, reestimate, X, Z)
    local spec_list
    if missing_
        spec_list = [[v] for v in ((xint && !intercept) ? (2:p) : (1:p))]
    else
        s = spec_in
        if s isa AbstractString
            spec_list = [[s]]
        elseif s isa AbstractVector && !isempty(s) && all(v -> v isa AbstractString, s)
            spec_list = [[v] for v in s]
        elseif s isa AbstractVector && any(v -> v isa AbstractVector, s)
            spec_list = [v isa AbstractVector ? collect(v) : [v] for v in s]
        elseif s isa Number
            spec_list = [[s]]
        else
            spec_list = [collect(s)]
        end
    end
    bl = Vector{Vector{Int}}(); spec_str = String[]
    for sp in spec_list
        if !isempty(sp) && sp[1] isa AbstractString
            push!(bl, length(sp) > 1 ? _diag_setbtt_names(sp, names, fixed) : _diag_setbtt(sp[1], p, int_incl, names; fixed=fixed))
            push!(spec_str, length(sp) == 1 ? sp[1] : join(sp, ","))
        else
            ints = Int.(sp)
            push!(bl, _diag_setbtt(ints, p, int_incl, names; fixed=fixed))
            push!(spec_str, _format_btt(ints))
        end
    end
    xint && !intercept && any(b -> length(b) == 1 && b[1] == 1, bl) && error("Cannot compute VIF(s) for the specified '$(coef == "beta" ? "btt" : "att")' argument.")
    obj = reestimate ? x : nothing
    items = Dict{String,Any}[]
    for j in eachindex(bl)
        it = _diag_compvif(j, bl, V, xint, intercept, names, obj, coef, X, Z, V)
        it["spec"] = spec_str[j]
        push!(items, it)
    end
    return items, bl
end

# R: coef(summary(x), type=): the coefficient table that print.vif.rma() shows next to the VIFs when table=TRUE
function _diag_coeftable(x, part::String)
    if part == "alpha"
        d = Dict{String,Any}("estimate" => vec(collect(x.alpha)), "se" => x.se_alpha, "zval" => x.zval_alpha, "pval" => x.pval_alpha,
                             "ci.lb" => x.ci_lb_alpha, "ci.ub" => x.ci_ub_alpha, "rownames" => String.(x.alphanames))
        ddf = x.ddf_alpha
    else
        d = Dict{String,Any}("estimate" => vec(collect(x.beta)), "se" => x.se, "zval" => x.zval, "pval" => x.pval,
                             "ci.lb" => x.ci_lb, "ci.ub" => x.ci_ub, "rownames" => String.(_diag_xnames(x)))
        ddf = hasproperty(x, :ddf) ? x.ddf : missing
    end
    if x.test in ("knha", "adhoc", "t")
        n = length(d["estimate"])
        d["tval"] = d["zval"]
        d["df"] = ddf isa AbstractVector ? Float64.(ddf) : fill(ddf isa Missing ? NaN : Float64(ddf), n)
        length(d["df"]) == 1 && n > 1 && (d["df"] = fill(d["df"][1], n))       # R: data.frame() recycles the one NA of coef_test = "saddlepoint"
    end
    return d
end

"""
    vif(x; btt, att, table=false, reestimate=false, sim=false, seed, progbar=false, fixed=false, intercept=false, digits,
        parallel="no", ncpus=1, cl)

Variance inflation factors of the location coefficients (`btt`) or scale coefficients (`att`) of an `rma_uni`,
`rma_ls` or `rma_mv` fit (R: `vif`). `reestimate=true` refits the model without the other coefficients' columns
(rma.mv: with all variance components held fixed) instead of using the coefficient covariance matrix. `sim` (an integer
`>= 2`, or `true` for 1000) adds a simulated reference distribution for the VIFs (for a location-scale model, of
the location and of the scale coefficients); `seed` sets the random number seed. `parallel`, `ncpus` and `cl` are accepted for
compatibility with R; the simulations run one after the other and give the same values (each uses `seed` plus its number). `table=true` returns the per-coefficient table.
"""
function vif(x; btt=nothing, att=nothing, table=false, reestimate=false, sim=false, seed=nothing, progbar=false, fixed=false,
             intercept=false, digits=nothing, parallel="no", ncpus=1, cl=nothing)
    _diag_isrma(x) || x isa RmaUniSelmodel || error("Argument 'x' must be an object of class \"rma\".")
    isls = x isa RmaLs
    u = isls ? x.uni : x
    vif_loc = !u.int_only
    vif_scale = isls && !(x.q == 1 && x.Z_int_incl)
    (!vif_loc && !vif_scale) && error("VIFs not applicable to intercept-only models.")
    simn = sim isa Bool ? (sim ? 1000 : 0) : Int(round(sim))
    (!(sim isa Bool) && simn <= 1) && error("Argument 'sim' must be >= 2.")
    x isa RmaUniSelmodel && (simn >= 2 || reestimate) &&
        throw(NotImplementedInPort("vif() of a selection model with 'sim' or 'reestimate=true' is not available."))
    simn >= 2 && !(x isa RmaUni || x isa RmaMv || x isa RmaLs) &&
        error("Cannot use 'sim' with models of this class.")
    if _is_robust_uni(x) || _is_robust_mv(x)
        simn >= 2 && error("Cannot use 'sim' with models of class 'robust.rma'.")
        reestimate && error("Cannot use 'restimate=TRUE' with models of class 'robust.rma'.")
    end
    seed === nothing || RRngCore.set_seed(seed)
    bttmiss = btt === nothing; attmiss = att === nothing
    !attmiss && !isls && error("Argument 'att' only relevant for location-scale models.")
    res_loc = nothing; res = nothing
    xdig = _diag_resdigits(x, digits)    # R: .get.digits(digits, xdigits = x$digits); kept in the result
    if vif_loc
        names = _diag_xnames(x)
        Xm = x isa RmaMv ? x.X : u.X
        items, bl_loc = _diag_vifblock(x, btt, bttmiss, u.p, u.int_incl, names, u.intercept, u.vb, "beta", fixed, intercept, reestimate, Xm, isls ? x.Z : nothing)
        res_loc = Dict{String,Any}("class" => ["vif.rma"], "vif" => items, "vifs" => [i["vif"] for i in items],
                                   "names" => bttmiss ? [i["coefname"] for i in items] : [i["coefs"] for i in items], "bttspec" => !bttmiss)
        xdig === nothing || (res_loc["digits"] = xdig)
        table && bttmiss && (res_loc["table"] = _diag_coeftable(x, "beta"); res_loc["test"] = u.test)
        res = res_loc
        simn >= 2 && _diag_vifsim!(res_loc, x, bl_loc, names, intercept, simn, seed, reestimate)
    end
    if vif_scale
        zn = x.alphanames
        zint = x.Z_int_incl
        items, bl_scale = _diag_vifblock(x, att, attmiss, x.q, zint, zn, zint, x.va, "alpha", fixed, intercept, reestimate, u.X, x.Z)
        res_s = Dict{String,Any}("class" => ["vif.rma"], "vif" => items, "vifs" => [i["vif"] for i in items],
                                 "names" => attmiss ? [i["coefname"] for i in items] : [i["coefs"] for i in items], "attspec" => !attmiss)
        xdig === nothing || (res_s["digits"] = xdig)
        table && attmiss && (res_s["table"] = _diag_coeftable(x, "alpha"); res_s["test"] = u.test)
        simn >= 2 && _diag_vifsim!(res_s, x, bl_scale, zn, intercept, simn, seed, reestimate; coef="alpha")
        res = vif_loc ? Dict{String,Any}("beta" => res_loc, "alpha" => res_s) : res_s
    end
    return RResult{:vif}(res)
end

# R's get_all_vars(formula, data): the variables a formula uses, in order of appearance (function names are skipped)
function _diag_formula_vars(f::AbstractString)
    s = replace(String(f), r"^[^~]*~" => "")
    s = replace(s, r"\"[^\"]*\"|'[^']*'" => "")          # string constants, as in factor(x, levels = c("b", "a"))
    vars = String[]
    for m in eachmatch(r"[A-Za-z_.][A-Za-z0-9_.]*", s)
        tail = SubString(s, m.offset + ncodeunits(m.match))
        # not a variable: a function name, the name of an argument (levels = ...), a constant
        (occursin(r"^\s*(\(|=(?!=))", tail) || m.match in ("TRUE", "FALSE", "T", "F", "raw", "NA", "NULL")) && continue
        m.match in vars || push!(vars, m.match)
    end
    return vars
end

# R: .compvifsim() for a rma.uni fit. Each simulation sets the seed to seed + l (when a seed is given), permutes the
# predictors (the variables of the model formula in `data` one at a time when the fit was made from a formula and data,
# otherwise every column of the model matrix), refits the model without the intercept and computes the (G)VIFs from
# the new var-cov matrix of the coefficients. Adds "sim", "prop" and "simtype" to `res`.
# For a location-scale model, `coef = "beta"` permutes the location predictors (the scale part is kept) and
# `coef = "alpha"` permutes the scale predictors (the location part is kept).
function _diag_vifsim!(res, x::Union{RmaUni,RmaMv,RmaLs}, bl, names, intercept, nsim, seed, reestimate::Bool=false; coef::String="beta")
    vifs = Float64[it["vif"] for it in res["vif"]]
    all(v -> isnan(v) || v == 1, vifs) && return res
    isls = x isa RmaLs
    onbeta = coef == "beta"
    Xbase = onbeta ? x.X : x.Z
    xint = onbeta ? x.intercept : x.Z_int_incl
    if onbeta && any(x.coef_na)
        @warn "Cannot use 'sim' when some redundant predictors were dropped from the model."
        return res
    end
    c = rcall(x)
    data = c === nothing ? nothing : c[:data]
    fm = c === nothing ? nothing : (onbeta ? c[:mods] : c[:scale])
    use_data = data !== nothing && fm isa AbstractString && occursin('~', fm)
    cols = nothing; rows = nothing; vars = String[]
    if use_data
        cols = _fit_data(data)
        vars = _diag_formula_vars(fm)
        sub = c[:subset]
        nd = length(first(values(cols)))              # rows of the data (rma.uni: k_all; rma.mv: k_all is after subset)
        idx = sub === nothing ? collect(1:nd) : _subset_idx(_fit_getx(sub, cols, "subset"), nd)
        rows = idx[x.not_na]
    end
    S = fill(NaN, nsim, length(bl))
    for l in 1:nsim
        seed === nothing || RRngCore.set_seed(seed + l)
        Xperm = if use_data
            pd = Dict{Symbol,Any}()
            for v in vars
                col = _fcollect(cols[Symbol(v)])[rows]
                pd[Symbol(v)] = col[RRngCore.sample_perm(length(col)) .+ 1]
            end
            _formula_matrix(fm, NamedTuple{Tuple(keys(pd))}(Tuple(values(pd))))[1]
        else
            P = similar(Xbase, Float64)
            for j in 1:size(Xbase, 2)
                P[:, j] = Xbase[RRngCore.sample_perm(size(Xbase, 1)) .+ 1, j]
            end
            P
        end
        tmp = try
            with_logger(NullLogger()) do
                if x isa RmaMv
                    _rd_mv_refit(x, Xperm)
                elseif isls
                    u = x.uni
                    _diag_fit(u.yi, u.vi; weights=u.weights, mods=(onbeta ? Xperm : u.X), intercept=false, scale=(onbeta ? x.Z : Xperm),
                            link=x.link, method=u.method, weighted=u.weighted, test=u.test, level=100 * (1 - u.level),
                            control=u.user_control)
                else
                    _diag_fit(x.yi, x.vi; weights=x.weights, mods=Xperm, intercept=false, method=x.method, weighted=x.weighted,
                            test=x.test, level=100 * (1 - x.level), tau2=(x.tau2_fix ? _diag_tau2(x) : nothing),
                            control=x.user_control, skipr2=true)
                end
            end
        catch
            nothing
        end
        if tmp === nothing
            continue
        elseif onbeta && any(tmp.coef_na)
            for (j, b) in enumerate(bl)
                S[l, j] = any(i -> tmp.coef_na[i], b) ? Inf : NaN
            end
            continue
        end
        Vt = onbeta ? (isls ? tmp.uni.vb : tmp.vb) : tmp.va
        size(Vt, 1) == size(Xbase, 2) || continue      # a redundant permuted scale predictor was dropped in the refit
        for j in eachindex(bl)
            # R: obj <- if (reestimate) tmp else NULL; the (G)VIFs are then computed by refitting from tmp
            S[l, j] = _diag_compvif(j, bl, Vt, xint, intercept, names, reestimate ? tmp : nothing, coef,
                                    reestimate ? tmp.X : nothing, (reestimate && isls) ? tmp.Z : nothing, Vt)["vif"]
        end
    end
    res["sim"] = S
    res["simtype"] = use_data ? "data" : "X"
    res["prop"] = [begin
                       ok = [v for v in S[:, j] if !isnan(v)]
                       isempty(ok) ? NaN : count(v -> vifs[j] >= v, ok) / length(ok)
                   end for j in eachindex(bl)]
    return res
end

function _diag_xnames(x)
    x isa RmaMv && return hasproperty(x, :coefnames) ? x.coefnames : ["X$i" for i in 1:x.p]
    u = x isa RmaLs ? x.uni : x
    return u.coefnames
end

# QUADPACK dqagie for a half-infinite range (inf = 1: integrate over (boun, Inf)); generalisation of the pilot's _qagi
function _qagi_gen(f, boun, inf; epsabs=eps(Float64)^0.25, epsrel=eps(Float64)^0.25, limit::Int=100)
    epmach = eps(Float64); uflow = floatmin(Float64); oflow = floatmax(Float64)
    alist = zeros(limit + 1); blist = zeros(limit + 1); rlist = zeros(limit + 1); elist = zeros(limit + 1)
    iord = zeros(Int, limit + 1)
    rlist2 = zeros(52); res3la = zeros(3)
    alist[1] = 0.0; blist[1] = 1.0
    ier = 0
    result, abserr, defabs, resabs = _dqk15i(f, boun, inf, 0.0, 1.0)
    last = 1
    rlist[1] = result; elist[1] = abserr; iord[1] = 1
    dres = abs(result)
    errbnd = max(epsabs, epsrel * dres)
    abserr <= 100 * epmach * defabs && abserr > errbnd && (ier = 2)
    limit == 1 && (ier = 1)
    if ier != 0 || (abserr <= errbnd && abserr != resabs) || abserr == 0
        return result, abserr, ier
    end
    rlist2[1] = result
    errmax = abserr; maxerr = 1; area = result; errsum = abserr; abserr = oflow
    nrmax = 1; nres = 0; ktmin = 0; numrl2 = 2
    extrap = false; noext = false
    ierro = 0; iroff1 = iroff2 = iroff3 = 0
    ksgn = (dres >= (1 - 50 * epmach) * defabs) ? 1 : -1
    small = 0.0; erlarg = 0.0; ertest = 0.0; correc = 0.0
    goto_115 = false
    last = 1
    for l in 2:limit
        last = l
        a1 = alist[maxerr]; b1 = (alist[maxerr] + blist[maxerr]) / 2
        a2 = b1; b2 = blist[maxerr]
        erlast = errmax
        area1, error1, resabs1, defab1 = _dqk15i(f, boun, inf, a1, b1)
        area2, error2, resabs2, defab2 = _dqk15i(f, boun, inf, a2, b2)
        area12 = area1 + area2; erro12 = error1 + error2
        errsum = errsum + erro12 - errmax
        area = area + area12 - rlist[maxerr]
        if !(defab1 == error1 || defab2 == error2)
            if abs(rlist[maxerr] - area12) <= 1e-5 * abs(area12) && erro12 >= errmax * 0.99
                extrap ? (iroff2 += 1) : (iroff1 += 1)
            end
            last > 10 && erro12 > errmax && (iroff3 += 1)
        end
        rlist[maxerr] = area1; rlist[last] = area2
        errbnd = max(epsabs, epsrel * abs(area))
        (iroff1 + iroff2 >= 10 || iroff3 >= 20) && (ier = 2)
        iroff2 >= 5 && (ierro = 3)
        last == limit && (ier = 1)
        max(abs(a1), abs(b2)) <= (1 + 100 * epmach) * (abs(a2) + 1000 * uflow) && (ier = 4)
        if error2 > error1
            alist[maxerr] = a2; alist[last] = a1; blist[last] = b1
            rlist[maxerr] = area2; rlist[last] = area1
            elist[maxerr] = error2; elist[last] = error1
        else
            alist[last] = a2; blist[maxerr] = b1; blist[last] = b2
            elist[maxerr] = error1; elist[last] = error2
        end
        maxerr, errmax, nrmax = _dqpsrt!(limit, last, maxerr, elist, iord, nrmax)
        if errsum <= errbnd
            goto_115 = true
            break
        end
        ier != 0 && break
        if last == 2
            small = 0.375; erlarg = errsum; ertest = errbnd; rlist2[2] = area
            continue
        end
        noext && continue
        erlarg -= erlast
        abs(b1 - a1) > small && (erlarg += erro12)
        if !extrap
            abs(blist[maxerr] - alist[maxerr]) > small && continue
            extrap = true
            nrmax = 2
        end
        skip = false
        if ierro != 3 && erlarg > ertest
            id = nrmax
            jupbnd = last > 2 + limit ÷ 2 ? limit + 3 - last : last
            for _ in id:jupbnd
                maxerr = iord[nrmax]; errmax = elist[maxerr]
                if abs(blist[maxerr] - alist[maxerr]) > small
                    skip = true
                    break
                end
                nrmax += 1
            end
        end
        skip && continue
        numrl2 += 1
        rlist2[numrl2] = area
        numrl2, reseps, abseps, nres = _dqelg!(numrl2, rlist2, res3la, nres)
        ktmin += 1
        ktmin > 5 && abserr < errsum * 1e-3 && (ier = 5)
        if abseps < abserr
            ktmin = 0; abserr = abseps; result = reseps; correc = erlarg
            ertest = max(epsabs, epsrel * abs(reseps))
            abserr <= ertest && break
        end
        numrl2 == 1 && (noext = true)
        ier == 5 && break
        maxerr = iord[1]; errmax = elist[maxerr]; nrmax = 1; extrap = false
        small *= 0.5; erlarg = errsum
    end
    if !goto_115
        # L100: set final result and error estimate
        if abserr == oflow
            goto_115 = true
        else
            if ier + ierro != 0
                ierro == 3 && (abserr += correc)
                ier == 0 && (ier = 3)
                if result == 0 || area == 0
                    if abserr > errsum
                        goto_115 = true
                    elseif area == 0
                        return result, abserr, ier > 2 ? ier - 1 : ier
                    end
                elseif abserr / abs(result) > errsum / abs(area)
                    goto_115 = true
                end
            end
            if !goto_115
                # L110: test on divergence
                if !(ksgn == -1 && max(abs(result), abs(area)) <= defabs * 0.01)
                    if 0.01 > result / area || result / area > 100 || errsum > abs(area)
                        ier = 6
                    end
                end
                return result, abserr, ier > 2 ? ier - 1 : ier
            end
        end
    end
    # L115
    result = 0.0
    for i in 1:last
        result += rlist[i]
    end
    abserr = errsum
    return result, abserr, ier > 2 ? ier - 1 : ier
end

# R: regtest(x, vi), ranktest(x, vi), fsn(x, vi), tes(x, vi), hettest(x, vi): the sampling variances may be given as the
# second positional argument, as in R
for f in (:regtest, :ranktest, :fsn, :tes, :hettest)
    @eval $f(x::AbstractVector{<:Union{Missing,Real}}, vi::AbstractVector{<:Union{Missing,Real}}; kw...) = $f(x; vi=vi, kw...)
end
