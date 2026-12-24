# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, group A: qqnorm() for rma.uni, rma.mh and rma.peto fits. Translated from metafor R/qqnorm.rma.uni.r,
# R/qqnorm.rma.mh.r and R/qqnorm.rma.peto.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer.
# The simulation-based pseudo confidence envelope (`envelope=true`, the R default, and `label="out"`) draws `reps` random
# normal samples with this package's copy of R's random number generator (RRngCore in r_rng.jl), so `seed = s` gives the
# envelope R draws after `set.seed(s)`; the two envelope lines are smoothed with the translation of R's supsmu()
# (r_supsmu() in plot_rma_gosh_qq_rbase.jl).

# R: the hat matrix used for the envelope (hatvalues(x, type = "matrix"))
function _plot_hatmat(x::RmaUni)
    X = Matrix{Float64}(x.X)
    w = !x.weighted ? ones(x.k) : x.weights === nothing ? 1 ./ (collect(Float64, x.vi) .+ float(x.tau2)) : collect(Float64, x.weights)
    X * inv(Symmetric(X' * (w .* X))) * X' * Diagonal(w)
end
_plot_hatmat(x::RmaLs) = _hatmatrix(x)

# the two envelope lines: (lb_x, lb_y, ub_x, ub_y)
#   R: if (!is.null(ddd$seed)) set.seed(ddd$seed)
#      dat <- matrix(rnorm(x$k*reps), nrow=x$k, ncol=reps); ei <- apply((diag(x$k) - H) %*% dat, 2, sort)
#      lb <- apply(ei, 1, quantile, level/2); temp.lb <- qqnorm(lb, plot.it=FALSE)
#      if (smooth) temp.lb <- supsmu(temp.lb$x, temp.lb$y, bass=bass)
function _plot_envelope(x::Union{RmaUni,RmaLs}, k, level, bonferroni, reps, seed, smooth::Bool, bass)
    seed === nothing || RRngCore.set_seed(seed)
    dat = reshape(RRngCore.rnorm(k * reps), k, reps)
    ImH = Matrix(1.0I, k, k) - _plot_hatmat(x)
    ei = sort(ImH * dat; dims=1)
    a = _level(level)
    p = bonferroni ? (a / 2) / k : a / 2
    lb = [_plot_quantile7(ei[i, :], p) for i in 1:k]
    ub = [_plot_quantile7(ei[i, :], 1 - p) for i in 1:k]
    if smooth
        slb = r_supsmu(_plot_qqx(lb), lb; bass=bass); sub = r_supsmu(_plot_qqx(ub), ub; bass=bass)
        return (slb.x, slb.y, sub.x, sub.y)
    end
    (_plot_qqx(lb), lb, _plot_qqx(ub), ub)
end

# R: rstandard() / rstudent() for rma.mh and rma.peto objects (rstudent() refits the model without each study in turn)
function _plot_resid_mhpeto(x::Union{RmaMh,RmaPeto}, type::Symbol, slab)
    ids, slabv = _plot_ids_slab(x, slab)
    if type == :rstudent
        res = invoke(rstudent, Tuple{Rma}, x)
        z = collect(Float64, res.z)
        return (resid=collect(Float64, res.resid), se=collect(Float64, res.se), z=z,
                slab=length(slabv) == length(z) ? slabv : collect(String, _slabs(res)))
    end
    resid = x.yi .- x.beta
    resid = [abs(e) < 100 * eps(Float64) ? 0.0 : e for e in resid]
    se = sqrt.(x.vi)
    (resid=resid, se=se, z=resid ./ se, slab=slabv)
end

# R: the arguments of `...` that name graphics parameters of the plot (limits, labels, title)
_plot_qqnorm_ex(xlim, ylim, xlab, ylab, main) =
    (; (k => v for (k, v) in pairs((xlim=xlim, ylim=ylim, xlab=xlab, ylab=ylab, main=main)) if v !== nothing)...)

# the common body (R repeats it in the three methods)
# `ex`: the graphics arguments R passes on in `...` (xlim, ylim, xlab, ylab, main), recorded with every call that gets them
function _plot_qqnorm_body(r::Recorder, z, slabs, k, pch, col, bg, grid, gridcol, lty, label, offset, pos; env=nothing,
                         envcol=_grey(-0.15), ex::NamedTuple=(;))
    sav = qqnorm!(r, z; pch=pch, col=col, bg=bg, bty="l", ex...)
    ord = sortperm(z)
    slabs = slabs[ord]
    if env !== nothing
        polygon!(r; x=vcat(env[1], reverse(env[3])), y=vcat(env[2], reverse(env[4])), col=envcol, border=missing, ex...)
        lines!(r, env[1], env[2]; lty=lty[2], ex...)
        lines!(r, env[3], env[4]; lty=lty[2], ex...)
    end
    if grid === true
        grid!(r; col=gridcol)
        box!(r; bty="l", ex...)
    end
    abline!(r; a=0.0, b=1.0, lty=lty[1], ex...)
    points!(r, sav.x, sav.y; pch=pch, col=col, bg=bg, ex...)
    ((label isa AbstractString && label == "none") || label === false) && return sav
    ((label isa AbstractString && label == "all") || label === true) && (label = k)
    if label isa AbstractString && env !== nothing        # R: label points outside the envelope ("out", or any other text)
        pos_x = sav.x[ord]; pos_y = sav.y[ord]
        for i in 1:k
            (pos_y[i] < env[2][i] || pos_y[i] > env[4][i]) || continue
            pos <= 4 ? text!(r, pos_x[i], pos_y[i], slabs[i]; pos=float(pos), offset=offset, ex...) :
            pos == 13 ? text!(r, pos_x[i], pos_y[i], slabs[i]; pos=(pos_x[i] - pos_y[i] >= 0 ? 1.0 : 3.0), offset=offset, ex...) :
            pos == 24 ? text!(r, pos_x[i], pos_y[i], slabs[i]; pos=(pos_x[i] - pos_y[i] <= 0 ? 2.0 : 4.0), offset=offset, ex...) : nothing
        end
    end
    if label isa Number
        label = round(Int, label)
        (label < 1 || label > k) && throw(ArgumentError("Out of range value for 'label' argument."))
        pos_x = sav.x[ord]; pos_y = sav.y[ord]
        dev = abs.(pos_x .- pos_y)
        # R loops over all k studies and stops with this message at the first study beyond the residuals that exist
        length(dev) < k && throw(ErrorException("missing value where TRUE/FALSE needed (as in R: 'label' needs a residual for each of the k = $k studies, but only $(length(dev)) are not missing)."))
        for i in 1:k
            if sum(dev .> dev[i]) < label
                if pos <= 4
                    text!(r, pos_x[i], pos_y[i], slabs[i]; pos=float(pos), offset=offset, ex...)
                elseif pos == 13
                    text!(r, pos_x[i], pos_y[i], slabs[i]; pos=(pos_x[i] - pos_y[i] >= 0 ? 1.0 : 3.0), offset=offset, ex...)
                elseif pos == 24
                    text!(r, pos_x[i], pos_y[i], slabs[i]; pos=(pos_x[i] - pos_y[i] <= 0 ? 2.0 : 4.0), offset=offset, ex...)
                end
            end
        end
    end
    sav
end

"""
    qqnorm(x::RmaUni; type=:rstandard, pch=21, col, bg, grid=false, envelope=true, level, bonferroni=false, reps=1000,
           smooth=true, bass=0, label=false, offset=0.3, pos=13, lty, seed=nothing, draw=true, file=nothing) -> NamedTuple
    qqnorm(x::RmaLs; ...)
    qqnorm(x::RmaMh; slab, type=:rstandard, pch=21, col, bg, grid=false, label=false, offset=0.3, pos=13, ...)
    qqnorm(x::RmaPeto; ...)

Translation of R's `qqnorm.rma.uni()`, `qqnorm.rma.mh()` and `qqnorm.rma.peto()`: the normal QQ plot of the standardized
(`type = :rstandard`) or studentized deleted (`type = :rstudent`) residuals. Returns R's value as `x`, `y` (theoretical
and sample quantiles) plus `trace` and `fig`. For `RmaMh`/`RmaPeto` fits `slab` gives the study labels.

`envelope=true` (R's default, also implied by `label="out"`) adds the pseudo confidence envelope from `reps` simulated
normal samples. The samples come from this package's copy of R's random number generator, so `seed = s` gives the
envelope that R draws with `seed = s` (or after `set.seed(s)`); without `seed` the generator continues from its current
state, as R's does. `xlim`, `ylim`, `xlab`, `ylab` and `main` are the graphics arguments that R passes on through `...`. `smooth=true` smooths the two envelope lines with Friedman's super smoother ([`r_supsmu`](@ref),
R's `supsmu()`), with `bass` controlling the smoothness. `rec` adds the calls to an existing recorder (used by
[`plot_rma`](@ref) with `qqplot = true`).
"""
function qqnorm(y::Union{RmaUni,RmaLs}; type::Union{Symbol,AbstractString}=:rstandard, pch=21, col=nothing, bg=nothing, grid=false, envelope=true,
                level=nothing, bonferroni::Bool=false, reps::Int=1000, smooth::Bool=true, bass=0, label=false,
                offset=0.3, pos::Int=13, lty=nothing, seed=nothing, xlim=nothing, ylim=nothing, xlab=nothing, ylab=nothing, main=nothing,
                rec=nothing, draw::Bool=true, file=nothing)
    type = Symbol(type)
    type in (:rstandard, :rstudent) || throw(ArgumentError("'arg' should be one of “rstandard”, “rstudent”"))   # R: match.arg()
    y.k == 1 && throw(ErrorException("Stopped because k = 1."))
    (label isa AbstractVector && length(label) != 1) && throw(ArgumentError("Argument 'label' should be of length 1."))
    label isa AbstractString && label == "out" && envelope isa Bool && (envelope = true)
    r = rec === nothing ? Recorder() : rec
    col === nothing && (col = "black")
    bg === nothing && (bg = _grey(-0.35))
    gridcol = _grey(-0.2)
    grid isa AbstractString && (gridcol = grid; grid = true)
    lty === nothing ? (lty = ["solid", "dotted"]) : (lty isa AbstractVector ? (length(lty) == 1 && (lty = [lty[1], lty[1]])) : (lty = [lty, lty]))
    # R: qqnorm.rma.uni() takes a location-scale model, rstudent.rma.uni() does not
    y isa RmaLs && type == :rstudent && throw(ArgumentError("Method not available for objects of class \"rma.ls\"."))
    res = type == :rstandard ? invoke(rstandard, Tuple{Rma}, y) : invoke(rstudent, Tuple{Rma}, y)
    keep = .!isnan.(res.z)
    zi = res.z[keep]; slabs = _slabs(res)[keep]
    isempty(zi) && throw(ErrorException("y is empty or has only NAs"))     # R: stats::qqnorm.default()
    draw_env = envelope === true || envelope isa AbstractString
    env = draw_env ? _plot_envelope(y, y.k, level === nothing ? y.level : level, bonferroni, reps, seed, smooth, bass) : nothing
    sav = _plot_qqnorm_body(r, zi, slabs, y.k, pch, col, bg, grid, gridcol, lty, label, offset, pos;
                          env=env, envcol=envelope isa AbstractString ? envelope : _grey(-0.15),
                          ex=_plot_qqnorm_ex(xlim, ylim, xlab, ylab, main))
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (x=sav.x, y=sav.y, trace=r.calls, fig=fig)
end

"""
    qqnorm(x::Union{RmaMh,RmaPeto}; slab=nothing, type=:rstandard, pch=21, col, bg, grid=false, label=false, offset=0.3,
           pos=13, rec=nothing, draw=true, file=nothing) -> NamedTuple

Translation of R's `qqnorm.rma.mh()` and `qqnorm.rma.peto()`: the normal QQ plot of the standardized
(`type = :rstandard`) or studentized deleted (`type = :rstudent`) residuals of a Mantel-Haenszel or Peto fit, with the
line through the origin with slope 1. There is no pseudo confidence envelope for these fits (R has none either).
`slab` gives the study labels used by `label` (`true`, `"all"`, or the number of most extreme points to label).
Returns R's value as `x`, `y` (theoretical and sample quantiles) plus `trace` and `fig`.
"""
function qqnorm(y::Union{RmaMh,RmaPeto}; slab=nothing, type::Union{Symbol,AbstractString}=:rstandard, pch=21, col=nothing, bg=nothing, grid=false,
                label=false, offset=0.3, pos::Int=13, xlim=nothing, ylim=nothing, xlab=nothing, ylab=nothing, main=nothing,
                rec=nothing, draw::Bool=true, file=nothing)
    type = Symbol(type)
    type in (:rstandard, :rstudent) || throw(ArgumentError("'arg' should be one of “rstandard”, “rstudent”"))   # R: match.arg()
    y.k == 1 && throw(ErrorException("Stopped because k = 1."))
    (label isa AbstractVector && length(label) != 1) && throw(ArgumentError("Argument 'label' should be of length 1."))
    r = rec === nothing ? Recorder() : rec
    col === nothing && (col = "black")
    bg === nothing && (bg = _grey(-0.35))
    gridcol = _grey(-0.2)
    grid isa AbstractString && (gridcol = grid; grid = true)
    res = _plot_resid_mhpeto(y, type, slab)
    keep = .!isnan.(res.z)
    any(keep) || throw(ErrorException("y is empty or has only NAs"))       # R: stats::qqnorm.default()
    sav = _plot_qqnorm_body(r, res.z[keep], _slabs(res)[keep], y.k, pch, col, bg, grid, gridcol, ["solid", "solid"], label, offset, pos;
                          ex=_plot_qqnorm_ex(xlim, ylim, xlab, ylab, main))
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (x=sav.x, y=sav.y, trace=r.calls, fig=fig)
end

# R: qqnorm.rma.mv() refuses every rma.mv fit, with the first class of a robust() result in the message
qqnorm(y::RmaMv, args...; kwargs...) = throw(ArgumentError(_notavail_msg(_is_robust_mv(y) ? "robust.rma" : "rma.mv")))
