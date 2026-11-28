# SPDX-License-Identifier: GPL-2.0-or-later
#
# Slice S4: funnel() for rma.uni objects.
# Ported from metafor R/funnel.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang
# Viechtbauer. See PROVENANCE-S4S7.md. The returned data (x, y, slab) is the parity target; the figure
# is drawn with CairoMakie (loaded on demand) and is a re-drawing of the same layout, not a pixel copy.

const _FUNNEL_YAXES = ("sei", "vi", "seinv", "vinv", "ni", "ninv", "sqrtni", "sqrtninv", "lni", "wi")
const _FUNNEL_YLAB = Dict("sei" => "Standard Error", "vi" => "Variance", "seinv" => "Inverse Standard Error",
                          "vinv" => "Inverse Variance", "ni" => "Sample Size", "ninv" => "Inverse Sample Size",
                          "sqrtni" => "Square Root Sample Size", "sqrtninv" => "Inverse Square Root Sample Size",
                          "lni" => "Log Sample Size", "wi" => "Weight (in %)")

"""
    funnel(x::RmaUni; yaxis="sei", xlim, ylim, xlab, ylab, slab, steps=5, at, atransf, targs, digits,
           level, addtau2=false, type=:rstandard, refline, refline2, level2, lty=(3,3), label=false,
           offset=0.4, shade, ci_res=1000, draw=true, file=nothing) -> NamedTuple

Port of R's `funnel.rma()`. Returns a `NamedTuple` with R's returned data frame as columns `x`, `y`,
`slab` plus `xlim`, `ylim`, `refline` (the final axis limits and reference line used; R does not
return these) and `fig` (the Makie figure, or `nothing`). Intercept-only models plot the observed
outcomes; models with moderators plot residuals (`type=:rstandard` or `:rstudent`). With `draw=true`
CairoMakie is loaded on demand (if unavailable a warning is issued and only the data are returned);
`file` saves the figure (PNG). Not ported: trim-and-fill objects, rma.mv / rma.ls input, `legend`,
sample-size based `yaxis` values (`ni`, `ninv`, `sqrtni`, `sqrtninv`, `lni`; the model object keeps no
`ni`), `pch`/`col`/`bg` vectors.
"""
function funnel(x::RmaUni; yaxis::AbstractString="sei", xlim=nothing, ylim=nothing, xlab=nothing, ylab=nothing,
                slab=nothing, steps::Int=5, at=nothing, atransf=nothing, targs=nothing, digits=nothing, level=nothing,
                addtau2::Bool=false, type::Symbol=:rstandard, refline=nothing, refline2=nothing, level2=nothing,
                lty=(3, 3), label=false, offset=0.4, shade=nothing, ci_res::Int=1000, draw::Bool=true, file=nothing)
    yaxis in _FUNNEL_YAXES || throw(ArgumentError("'yaxis' should be one of " * join(_FUNNEL_YAXES, ", ")))
    type in (:rstandard, :rstudent) || throw(ArgumentError("'type' should be :rstandard or :rstudent"))
    yaxis in ("ni", "ninv", "sqrtni", "sqrtninv", "lni") &&
        throw(NotImplementedInPort("yaxis='$yaxis' needs sample sizes, which the RmaUni object does not store."))
    lvl_in = level === nothing ? x.level : level
    digits === nothing && (digits = yaxis == "wi" ? (2, 2) : (2, 3))
    digits isa Integer && (digits = (digits, digits))
    lty isa Integer && (lty = (lty, lty))

    slab_all = slab === nothing ? x.slab : string.(slab)[x.ids]
    if slab !== nothing && length(slab) != x.k_all
        throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the original dataset ($(x.k_all))."))
    end
    if x.int_only
        refline === nothing && (refline = x.beta[1])
        yi = x.yi; vi = x.vi
        sei = sqrt.(vi)
        slab_v = slab_all[x.not_na]
        xlab === nothing && (xlab = _setlab(x.measure, nothing, atransf, 1))
    else
        refline === nothing && (refline = 0.0)
        addtau2 && (@warn "Argument 'addtau2' ignored for models that contain moderators."; addtau2 = false)
        res = type == :rstandard ? invoke(rstandard, Tuple{Rma}, x; na_action=:pass) : invoke(rstudent, Tuple{Rma}, x; na_action=:pass)
        keep = .!isnan.(res.resid)
        yi = res.resid[keep]; sei = res.se[keep]; vi = sei .^ 2
        slab_v = slab_all[keep]
        xlab === nothing && (xlab = "Residual Value")
    end
    tau2 = addtau2 ? float(x.tau2) : 0.0
    wts = yaxis == "wi" ? weights(x) : nothing
    ylab === nothing && (ylab = _FUNNEL_YLAB[yaxis])

    # ----- y-axis limits
    if ylim === nothing
        ylim = if yaxis == "sei"; [maximum(sei), 0.0]
        elseif yaxis == "vi"; [maximum(vi), 0.0]
        elseif yaxis == "seinv"; [minimum(1 ./ sei), maximum(1 ./ sei)]
        elseif yaxis == "vinv"; [minimum(1 ./ vi), maximum(1 ./ vi)]
        else; [minimum(wts), maximum(wts)] end
        any(isinf, ylim) && throw(ArgumentError("Setting 'ylim' automatically not possible (must set y-axis limits manually)."))
    else
        ylim = collect(Float64, ylim)
        ylim = yaxis in ("sei", "vi") ? [maximum(ylim), minimum(ylim)] : [minimum(ylim), maximum(ylim)]
        yaxis in ("sei", "vi", "wi") && (any(<(0), ylim) && throw(ArgumentError("Both y-axis limits must be >= 0.")))
        yaxis in ("seinv", "vinv") && (any(<=(0), ylim) && throw(ArgumentError("Both y-axis limits must be > 0.")))
    end

    # ----- x-axis limits
    lvl = lvl_in isa Number ? [_level(lvl_in)] : _level.(collect(lvl_in))
    level_min = minimum(lvl); lvals = length(lvl)
    level2v = _level(level2 === nothing ? x.level : level2)
    if yaxis in ("sei", "vi", "seinv", "vinv")
        v_bot = yaxis == "sei" ? ylim[1]^2 : yaxis == "vi" ? ylim[1] : yaxis == "seinv" ? 1 / ylim[1]^2 : 1 / ylim[1]
        crit = _qnorm_upper(level_min / 2)
        x_lb_bot = refline - crit * sqrt(v_bot + tau2); x_ub_bot = refline + crit * sqrt(v_bot + tau2)
        if xlim === nothing
            xlim = [min(x_lb_bot, minimum(yi)), max(x_ub_bot, maximum(yi))]
            rx = xlim[2] - xlim[1]
            xlim = [xlim[1] - rx * 0.10, xlim[2] + rx * 0.10]
        else
            xlim = sort(collect(Float64, xlim))
        end
    else
        if xlim === nothing
            xlim = [minimum(yi), maximum(yi)]
            rx = xlim[2] - xlim[1]
            xlim = [xlim[1] - rx * 0.10, xlim[2] + rx * 0.10]
        else
            xlim = sort(collect(Float64, xlim))
        end
    end
    if at !== nothing
        xlim = [min(xlim[1], minimum(at)), max(xlim[2], maximum(at))]
    end

    yvals = yaxis == "sei" ? sei : yaxis == "vi" ? vi : yaxis == "seinv" ? 1 ./ sei : yaxis == "vinv" ? 1 ./ vi : wts
    # x-axis ticks as R's axTicks(1) (xaxs = "r": usr = xlim extended by 4 percent)
    rxl = xlim[2] - xlim[1]
    usr = (xlim[1] - 0.04 * rxl, xlim[2] + 0.04 * rxl)
    if at === nothing
        at_ = _axticks(usr[1], usr[2])
    else
        at_ = filter(a -> usr[1] < a < usr[2], collect(Float64, at))
    end
    atf(v) = atransf === nothing ? v : (targs === nothing ? atransf(v) : atransf(v, targs))
    at_lab = _fmtx(atf.(at_), digits[1]; drop0ifint=true)

    fig = nothing
    if draw
        M = _load_makie()
        if M === nothing
            @warn "CairoMakie is not available; funnel() returns the plot data only."
        else
            p = (; yaxis, xlim, ylim, usr, xlab, ylab, steps, refline, refline2, level2v, lvl, lvals, tau2, lty, ci_res,
                 yi, vi, sei, yvals, slab_v, label, offset, at_, at_lab, digits, shade)
            fig = Base.invokelatest(_draw_funnel, M, p)
            file === nothing || Base.invokelatest(M.save, String(file), fig)
        end
    end
    return (x=yi, y=yvals, slab=slab_v, xlim=xlim, ylim=ylim, refline=float(refline), fig=fig)
end

function _draw_funnel(M, p)
    back = _grey(-0.2); hl = _grey(0.0); colref = _grey(-0.6); colci = _grey(-0.6); bgpt = _grey(-0.1)
    # Shades by rank: rank 1 = narrowest pseudo-confidence region (innermost), drawn last. The default ramp
    # (white inwards, darker outwards) keeps every band distinguishable from the background. The levels may be given
    # in any order: bands are assigned by width, not by position in `level`.
    order = sortperm(p.lvl; rev=true)                      # alpha descending = narrowest region first
    rank = invperm(order)
    gv(t) = (g = round(Int, 255 - 135 * t^0.6); "#" * uppercase(string(g, base=16, pad=2))^3)
    shades_r = p.shade === nothing ? (p.lvals == 1 ? ["#FFFFFF"] : [gv((r - 1) / (p.lvals - 1)) for r in 1:p.lvals]) :
               (p.shade isa AbstractString ? fill(p.shade, p.lvals) : collect(p.shade))
    length(shades_r) < p.lvals && (shades_r = repeat(shades_r, p.lvals))
    shades = [shades_r[rank[m]] for m in 1:p.lvals]
    fig = M.Figure(size=(504, 504), backgroundcolor=:white)
    ylo, yhi = p.ylim
    ryl = yhi - ylo
    ax = M.Axis(fig[1, 1]; xlabel=p.xlab, ylabel=p.ylab, backgroundcolor=back, topspinevisible=false,
                rightspinevisible=false, leftspinecolor=colref, bottomspinecolor=colref,
                xgridvisible=false, ygridvisible=false, xticks=(p.at_, p.at_lab),
                yticks=(collect(range(ylo, yhi; length=p.steps)), _fmtx(collect(range(ylo, yhi; length=p.steps)), p.digits[2]; drop0ifint=true)))
    M.xlims!(ax, p.usr...)
    # R plots with yaxs = "r" (4 percent extension); reversed limits put low precision at the bottom
    M.ylims!(ax, ylo - 0.04 * ryl, yhi + 0.04 * ryl)
    for yv in range(ylo, yhi; length=p.steps)
        M.hlines!(ax, [yv]; color=hl, linewidth=1)
    end
    ls(v) = v in (1, :solid) ? :solid : v in (2, :dash) ? :dash : :dot
    if p.yaxis in ("sei", "vi", "seinv", "vinv")
        yl = [ylo, yhi]
        if p.yaxis in ("sei", "vi")
            r = yl[1] - yl[2]; yl[1] += r * 0.10; yl[2] = max(0.0, yl[2] - r * 0.10)
        else
            r = yl[2] - yl[1]; yl[2] += r * 0.10
            # R leaves the bottom as is (a background strip below the lowest study); extend the shading to the
            # bottom edge of the plot region so the funnel is shaded over its whole visible height
            yl[1] = max(yl[1] - 0.04 * (yhi - ylo), 1e-4 * yl[1])
        end
        yv = collect(range(yl[1], yl[2]; length=p.ci_res))
        vv = p.yaxis == "sei" ? yv .^ 2 : p.yaxis == "vi" ? yv : p.yaxis == "seinv" ? 1 ./ yv .^ 2 : 1 ./ yv
        for m in order[end:-1:1]                  # widest region first
            c = _qnorm_upper(p.lvl[m] / 2)
            left = p.refline .- c .* sqrt.(vv .+ p.tau2); right = p.refline .+ c .* sqrt.(vv .+ p.tau2)
            M.poly!(ax, M.Point2{Float64}.([left; reverse(right)], [yv; reverse(yv)]); color=shades[m], strokewidth=0)
            M.lines!(ax, left, yv; color=colci, linestyle=ls(p.lty[1]))
            M.lines!(ax, right, yv; color=colci, linestyle=ls(p.lty[1]))
        end
        if p.refline2 !== nothing
            c = _qnorm_upper(p.level2v / 2)
            for sg in (-1, 1)
                M.lines!(ax, p.refline2 .+ sg .* c .* sqrt.(vv .+ p.tau2), yv; color=colci, linestyle=:dot)
            end
            M.lines!(ax, [p.refline2, p.refline2], yl; color=colref, linestyle=:dot)
        end
        M.lines!(ax, [p.refline, p.refline], yl; color=colref, linestyle=ls(p.lty[2]))
    else
        M.vlines!(ax, [p.refline]; color=colref, linestyle=ls(p.lty[2]))
    end
    M.scatter!(ax, p.yi, p.yvals; color=:black, markersize=7)   # R: pch = 19 (solid)
    if p.label !== false && p.label !== nothing
        k = length(p.yi)
        refl = isnan(p.refline) ? sum(p.yi) / k : p.refline
        idx = if p.label === true || p.label == "all"; collect(1:k)
        elseif p.label == "out"
            p.yaxis in ("sei", "vi", "seinv", "vinv") ?
                findall(abs.(p.yi .- refl) ./ sqrt.(p.vi .+ p.tau2) .>= _qnorm_upper(minimum(p.lvl) / 2)) : collect(1:k)
        elseif p.label isa Integer
            sortperm(abs.(p.yi .- refl); rev=true)[1:clamp(p.label, 0, k)]
        else Int[] end
        for i in idx
            right = p.yi[i] - refl >= 0
            M.text!(ax, p.yi[i], p.yvals[i]; text=" " * p.slab_v[i] * " ", align=(right ? :left : :right, :center), fontsize=10)
        end
    end
    fig
end
