# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, group A: llplot() (plot of the likelihoods of the observed outcomes). Translated from metafor R/llplot.r
# (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer. For measure="OR" R evaluates the density of
# Fisher's noncentral hypergeometric distribution with BiasedUrn::dFNCHypergeo(precision = 1e-10); that routine is
# re-implemented below from the algorithm of its C++ source (Agner Fog, stocc library: CFishersNCHypergeometric,
# GPL): the probabilities are the point probabilities summed outwards from the mode until a term falls below
# `precision` times the running sum, which is why the result differs from the exact density by up to ~precision.
#
# Licence: this routine follows BiasedUrn / stocc C++ code (BiasedUrn 2.0.12 by Agner Fog, DESCRIPTION says GPL-3). It
# is a re-implementation from that algorithm; whether it is a derived work is UNRESOLVED, and a GPL-3 derivation inside
# a package labelled GPL-2.0-only is an OPEN owner/adviser question (see NOTICE).
#
# Oracle provenance (the note below was written when BiasedUrn was thought absent; BiasedUrn 2.0.12 IS installed in
# /Users/z3437171/metafor-work/Rlib-5.3-4, so a fresh R run is possible and was not done by this edit): the OR
# oracle was not regenerated. test/port/oracle_funnel_llplot_labbe/oracle-llplot-or.json holds the values that R's
# llplot() returned in an earlier run (planning/w3/oracle-w3-a.json, 26 Nov, dat.bcg; identical value for value). That
# the fused multiply-add form of the Stirling series explains the remaining 1e-10 gap is an inference from the match
# (6.6e-13 maximum relative gap after the change), not shown by a second R build; it is specific to an arm64 build of
# BiasedUrn. Re-run llplot in R with that BiasedUrn to confirm before relying on more than 1e-10.

# log(n!) as in stocc LnFac(): table (accumulated logs) below 1024, Stirling series above
const _PLOT_LNFAC = let t = zeros(1024), s = 0.0
    for i in 2:1023
        s += log(Float64(i)); t[i+1] = s
    end
    t
end
function _plot_lnfac(n::Integer)
    n < 0 && error("lnfac: negative argument")
    n < 1024 && return _PLOT_LNFAC[n+1]
    # The R values (arm64 build of BiasedUrn) are reproduced when the three multiply-add steps of the Stirling series
    # are evaluated fused, as a compiler that contracts a*b+c does. With separate rounding the density of the
    # large studies differs from R by about 1e-10 (relative), because log(n!) is of order 1e5 there.
    r = 1.0 / n
    nn = Float64(n)
    t = fma(nn + 0.5, log(nn), -nn) + 0.918938533204672722
    fma(r, fma(r * r, -1.0 / 360.0, 1.0 / 12.0), t)
end

# R: BiasedUrn::dFNCHypergeo(x, m1, m2, n, odds, precision): P(X = x) for Fisher's noncentral hypergeometric.
# Follows stocc fnchyppr.cpp (CFishersNCHypergeometric::probability / lng / mean), including the incremental
# update of the log-factorial sum, because at these sample sizes (log(n!) ~ 1e6) the result depends on rounding at ~1e-10.
function _plot_dfnch(x::Integer, m::Integer, m2_::Integer, n::Integer, odds::Real, accuracy::Real)
    N = m + m2_; m2 = N - m
    xmin = max(0, m + n - N); xmax = min(n, m)
    accur = accuracy * 0.1
    (x < xmin || x > xmax) && return 0.0
    n == 0 && return 1.0
    odds == 1.0 && return exp(_plot_lnfac(m) - _plot_lnfac(x) - _plot_lnfac(m - x) + _plot_lnfac(N - m) - _plot_lnfac(n - x) -
                              _plot_lnfac((N - m) - (n - x)) - (_plot_lnfac(N) - _plot_lnfac(n) - _plot_lnfac(N - n)))
    logodds = log(odds)
    scale = 0.0; xlast = -99; xfac = 0.0
    mfac = _plot_lnfac(m) + _plot_lnfac(m2)
    function lng(xx::Int)
        xb = n - xx
        d = xx - xlast
        if !(m < 1024 && m2 < 1024) && d == 1
            xfac += log(Float64(xx) * (m2 - xb) / (Float64(xb + 1) * (m - xx + 1)))
        elseif !(m < 1024 && m2 < 1024) && d == -1
            xfac += log(Float64(xb) * (m - xx) / (Float64(xx + 1) * (m2 - xb + 1)))
        elseif d == 0 && !(m < 1024 && m2 < 1024)
        else
            xfac = _plot_lnfac(xx) + _plot_lnfac(xb) + _plot_lnfac(m - xx) + _plot_lnfac(m2 - xb)
        end
        xlast = xx
        mfac - xfac + xx * logodds - scale
    end
    # Cornfield mean
    a = (m + n) * odds + (N - m - n)
    b = a * a - 4.0 * odds * (odds - 1.0) * m * n
    b = b > 0 ? sqrt(b) : 0.0
    mean_ = (a - b) / (2.0 * (odds - 1.0))
    x1 = trunc(Int, mean_)
    x1 < xmin && (x1 = xmin)
    x2 = x1 + 1
    scale = 0.0; scale = lng(x1)
    rsum = 1.0
    x1 -= 1
    while x1 >= xmin
        y = exp(lng(x1)); rsum += y
        y < accur && break
        x1 -= 1
    end
    while x2 <= xmax
        y = exp(lng(x2)); rsum += y
        y < accur && break
        x2 += 1
    end
    rsum = 1.0 / rsum
    exp(lng(x)) * rsum
end

# R: .dnchgi(logOR, ai, bi, ci, di, random = FALSE, dnchgcalc = "dFNCHypergeo", dnchgprec = 1e-10) for a scalar logOR
function _plot_dnchgi(logOR, ai, bi, ci, di; prec=1e-10)
    pow = 12
    l = clamp(logOR, log(10.0^-pow), log(10.0^pow))
    _plot_dfnch(round(Int, ai), round(Int, ai + bi), round(Int, ci + di), round(Int, ai + ci), exp(l), prec)
end

"""
    llplot(measure; yi, vi, sei, ai, bi, ci, di, n1i, n2i, data, subset, drop00=true, xvals=1000, xlim, ylim, xlab, ylab,
           scale=true, lty, lwd, col, level=99.99, refline=0, onlyo1=false, addyi=true, addvi=true, draw=true,
           file=nothing) -> NamedTuple

Translation of R's `llplot()`; only `measure="GEN"` and `measure="OR"` are available, as in R (other measures raise the same
error). Returns the likelihood matrix `lls` (k x xvals, NaN outside each study's confidence interval) as R's value,
plus `trace` and `fig`. With `data` (a `DataFrame`, a `NamedTuple` of columns, an [`escalc`](@ref) result or another
table), `yi`, `vi`, `sei`, the counts, `subset`, `lty`, `lwd` and `col` may be column names (a `Symbol`, or a `String`
that names a column), as in R. The noncentral hypergeometric density (`"OR"`) is re-implemented from the BiasedUrn C++
algorithm, see the file header.
"""
function llplot(measure::AbstractString; yi=nothing, vi=nothing, sei=nothing, ai=nothing, bi=nothing, ci=nothing, di=nothing,
                n1i=nothing, n2i=nothing, data=nothing, subset=nothing, drop00::Bool=true, xvals::Int=1000, xlim=nothing, ylim=nothing,
                xlab=nothing, ylab=nothing, scale::Bool=true, lty=nothing, lwd=nothing, col=nothing, level=99.99,
                refline=0, onlyo1::Bool=false, addyi::Bool=true, addvi::Bool=true, draw::Bool=true, file=nothing)
    measure in ("GEN", "OR") || throw(ArgumentError("Currently only measure=\"GEN\" or measure=\"OR\" can be specified."))
    if data !== nothing              # R: .getx(): arguments that name a column of 'data' are taken from it
        cols = _fit_data(data)
        gx(v, nm) = v === nothing ? nothing : _fit_getx(v, cols, nm)
        yi = gx(yi, "yi"); vi = gx(vi, "vi"); sei = gx(sei, "sei")
        ai = gx(ai, "ai"); bi = gx(bi, "bi"); ci = gx(ci, "ci"); di = gx(di, "di"); n1i = gx(n1i, "n1i"); n2i = gx(n2i, "n2i")
        subset = gx(subset, "subset"); lty = gx(lty, "lty"); lwd = gx(lwd, "lwd"); col = gx(col, "col")
    end
    xlab === nothing && (xlab = measure == "GEN" ? "Observed Outcome" : "Log Odds Ratio")
    ylab === nothing && (ylab = scale ? "Scaled Likelihood" : "Likelihood")
    lvl = _level(level)
    nanv(v) = v === nothing ? nothing : Float64[ismissing(e) ? NaN : float(e) for e in v]
    r = Recorder()
    id0 = id00 = BitVector()
    if measure == "GEN"
        yi = nanv(yi); vi = nanv(vi); sei = nanv(sei)
        if vi === nothing
            sei === nothing && throw(ArgumentError("Must specify the 'vi' or 'sei' argument."))
            vi = sei .^ 2
        end
        yi === nothing && throw(ArgumentError("Cannot construct plot. Check that all of the required information is specified\n  via the appropriate arguments (i.e., yi, vi)."))
        length(yi) == length(vi) || throw(ArgumentError("Supplied data vectors are not all of the same length."))
        k = length(yi)
        ids = collect(1:k)
        if subset !== nothing
            ix = _subset_idx(subset, k)
            yi = yi[ix]; vi = vi[ix]; ids = ids[ix]
        end
        has_na = isnan.(yi) .| isnan.(vi)
    else
        ai = nanv(ai); bi = nanv(bi); ci = nanv(ci); di = nanv(di); n1i = nanv(n1i); n2i = nanv(n2i)
        # R: .equal.length(ai, bi, ci, di, n1i, n2i) over the arguments given; then n1i != ai + bi (empty when one of
        # them is missing); bi <- replmiss(bi, n1i - ai), di <- replmiss(di, n2i - ci); .all.specified(ai, bi, ci, di)
        lens = [length(v) for v in (ai, bi, ci, di, n1i, n2i) if v !== nothing && !isempty(v)]
        length(unique(lens)) <= 1 || throw(ArgumentError("Supplied data vectors are not all of the same length."))
        given(vs...) = all(v -> v !== nothing && !isempty(v), vs)
        (given(n1i, ai, bi) && any(filter(!isnan, n1i .- (ai .+ bi)) .!= 0)) &&
            throw(ArgumentError("One or more 'n1i' values are not equal to 'ai + bi'."))
        (given(n2i, ci, di) && any(filter(!isnan, n2i .- (ci .+ di)) .!= 0)) &&
            throw(ArgumentError("One or more 'n2i' values are not equal to 'ci + di'."))
        function replmiss(x, y)
            (y === nothing || isempty(y)) && return x
            x = (x === nothing || isempty(x)) ? fill(NaN, length(y)) : copy(x)
            m = isnan.(x); x[m] = y[m]
            return x
        end
        bi = replmiss(bi, given(n1i, ai) ? n1i .- ai : nothing)
        di = replmiss(di, given(n2i, ci) ? n2i .- ci : nothing)
        given(ai, bi, ci, di) ||
            throw(ArgumentError("Cannot construct plot. Check that all of the required information is specified\n  via the appropriate arguments (i.e., ai, bi, ci, di or ai, n1i, ci, n2i)."))
        n1 = ai .+ bi; n2 = ci .+ di
        any(filter(!isnan, [ai .> n1; ci .> n2] .* 1.0) .> 0) && throw(ArgumentError("One or more event counts are larger than the corresponding group sizes."))
        any(filter(!isnan, [ai; bi; ci; di]) .< 0) && throw(ArgumentError("One or more counts are negative."))
        k = length(ai)
        id0 = BitVector((ai .== 0) .| (bi .== 0) .| (ci .== 0) .| (di .== 0)); id0[isnan.(ai .+ bi .+ ci .+ di)] .= false
        id00 = BitVector(((ai .== 0) .& (ci .== 0)) .| ((bi .== 0) .& (di .== 0))); id00[isnan.(ai .+ bi .+ ci .+ di)] .= false
        if drop00
            ai = copy(ai); bi = copy(bi); ci = copy(ci); di = copy(di)
            ai[id00] .= NaN; bi[id00] .= NaN; ci[id00] .= NaN; di[id00] .= NaN
        end
        ids = collect(1:k)
        if subset !== nothing
            ix = _subset_idx(subset, k)
            ai = ai[ix]; bi = bi[ix]; ci = ci[ix]; di = di[ix]; ids = ids[ix]; id0 = id0[ix]; id00 = id00[ix]
        end
        ok = .!(isnan.(ai) .| isnan.(bi) .| isnan.(ci) .| isnan.(di))
        yi = fill(NaN, length(ai)); vi = fill(NaN, length(ai))
        if any(ok)
            dat = with_logger(NullLogger()) do
                escalc("OR"; ai=ai[ok], bi=bi[ok], ci=ci[ok], di=di[ok], drop00=drop00, onlyo1=onlyo1, addyi=addyi, addvi=addvi, cutoff=NaN)
            end
            yi[ok] = nanv(dat.yi); vi[ok] = nanv(dat.vi)
        end
        has_na = .!ok
    end

    # R's wording for a vector of the wrong length (the length of the data before subsetting)
    _llplot_expand(v, k, nm) = (v isa AbstractVector && !(v isa AbstractString) && length(v) != 1 && length(v) != k) ?
        throw(ErrorException("Length of the '$nm' argument ($(length(v))) does not match the length of the data ($k).")) : _plot_expand(v, k, nm)
    if lty !== nothing
        lty = _llplot_expand(lty, k, "lty"); subset === nothing || (lty = lty[ids])
    end
    if lwd !== nothing
        lwd = _llplot_expand(lwd, k, "lwd"); subset === nothing || (lwd = lwd[ids])
    end
    if col !== nothing
        col = _llplot_expand(col, k, "col"); subset === nothing || (col = col[ids])
    end
    # R 5.3-4: for measure="GEN" the subsetting step also subsets 'id0' and 'id00', which only exist for measure="OR",
    # so llplot("GEN", subset=) stops there (after the checks above)
    measure == "GEN" && subset !== nothing && throw(ErrorException("object 'id0' not found"))
    k = length(yi)
    not_na = .!has_na
    if any(has_na)
        yi = yi[not_na]; vi = vi[not_na]
        if measure == "OR"
            ai = ai[not_na]; bi = bi[not_na]; ci = ci[not_na]; di = di[not_na]; id0 = id0[not_na]; id00 = id00[not_na]
        end
        k = length(yi); ids = ids[not_na]
        lty === nothing || (lty = lty[not_na]); lwd === nothing || (lwd = lwd[not_na]); col === nothing || (col = col[not_na])
        @warn "$(sum(has_na)) $(sum(has_na) > 1 ? "studies" : "study") with NAs omitted from plotting."
    end
    k < 1 && throw(ArgumentError("Processing terminated since k = 0."))

    if lty === nothing
        lty = measure == "GEN" ? fill("solid", k) : [(id0[i] || id00[i]) ? (id00[i] ? "dotted" : "dashed") : "solid" for i in 1:k]
    end
    rk = _plot_rank(vi)
    if lwd === nothing
        lw = _plot_seq(4.0, 0.4, k)
        lwd = [lw[trunc(Int, q)] for q in rk]
    end
    if col === nothing
        cs = [_grey(-x) for x in _plot_seq(0.8, 0.2, k)]
        col = [cs[trunc(Int, q)] for q in rk]
    end

    zc = _qnorm_upper(lvl / 2)
    sdv = [v < 0 ? NaN : sqrt(v) for v in vi]      # R: sqrt() of a negative variance is NaN (with a warning)
    ci_lb = yi .- zc .* sdv; ci_ub = yi .+ zc .* sdv
    xlim = xlim === nothing ? [minimum(filter(!isnan, ci_lb); init=Inf), maximum(filter(!isnan, ci_ub); init=-Inf)] : sort(collect(Float64, xlim))     # R: min(, na.rm = TRUE)
    all(isfinite, xlim) || throw(ErrorException("'from' must be a finite number"))      # R: seq(from, to, length.out)
    xs = _plot_seq(xlim[1], xlim[2], xvals)

    lls = fill(NaN, k, xvals)
    out = trues(k, xvals)
    for i in 1:k, j in 1:xvals
        if measure == "GEN"
            lls[i, j] = isnan(sdv[i]) ? NaN : pdf(Normal(xs[j], sdv[i]), yi[i])
        else
            lls[i, j] = _plot_dnchgi(xs[j], ai[i], bi[i], ci[i], di[i])
        end
        # R: if (xs[j] >= ci.lb[i] & xs[j] <= ci.ub[i]) stops when the condition is NA (an undefined interval, e.g. Inf - Inf)
        c1 = isnan(ci_lb[i]) ? missing : xs[j] >= ci_lb[i]; c2 = isnan(ci_ub[i]) ? missing : xs[j] <= ci_ub[i]
        cond = c1 === false || c2 === false ? false : (c1 === missing || c2 === missing) ? missing : true
        cond === missing && throw(ErrorException("missing value where TRUE/FALSE needed"))
        cond && (out[i, j] = false)
    end
    if scale
        for i in 1:k
            row = lls[i, :]; okj = .!isnan.(row)
            s = sum(diff(xs[okj]) .* (row[okj][2:end] .+ row[okj][1:end-1])) / 2     # R: .trapezoid()
            lls[i, :] = row ./ s
        end
    end
    lls[out] .= NaN
    ylim = ylim === nothing ? [0.0, maximum(filter(!isnan, vec(lls)))] : sort(collect(Float64, ylim))

    plot!(r, NaN, NaN; xlim=xlim, ylim=ylim, xlab=xlab, ylab=ylab)
    for i in (1:k)[sortperm(1 ./ vi)]
        lines!(r, xs, lls[i, :]; lty=lty[i], lwd=lwd[i], col=col[i])
    end
    refline isa Number && abline!(r; v=float(refline), lty="solid", lwd=2.0)

    fig = draw ? render_trace(r.calls; file=file) : nothing
    return (lls=lls, trace=r.calls, fig=fig)
end
