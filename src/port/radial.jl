# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, group A: radial() (Galbraith plot). Translated from metafor R/radial.rma.r (5.3-4, pinned commit
# 0031b3e), Copyright (C) Wolfgang Viechtbauer. Computes as R does and records R's graphics calls in R's order
# (plot_trace.jl); `draw=true` replays them with CairoMakie (plot_render.jl).

# slab / ids of the studies used by a fit (rma.mh and rma.peto objects do not keep them: `slab` is an argument)
function _plot_ids_slab(x::RmaUni, slab)
    slab === nothing && return x.ids[x.not_na], _slabs(x)[x.not_na]
    length(slab) == x.k_all || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the original dataset ($(x.k_all))."))
    s = _slabtext.(slab)[x.ids]
    x.ids[x.not_na], s[x.not_na]
end
# rma.glmm: R uses x$not.na.yivi
function _plot_ids_slab(x::RmaGlmm, slab)
    slab === nothing && return x.ids[x.not_na_yivi], _slabs(x)[x.not_na_yivi]
    length(slab) == x.k_all || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the original dataset ($(x.k_all))."))
    s = _slabtext.(slab)[x.ids]
    x.ids[x.not_na_yivi], s[x.not_na_yivi]
end
function _plot_ids_slab(x::Union{RmaMh,RmaPeto}, slab)
    ids = collect(1:x.k_yi)
    # R: x$ids[x$not.na.yivi], x$slab[x$not.na.yivi] (the study labels the fit was given, or its study numbers)
    (slab === nothing && length(x.not_na_yivi) == length(_slabs(x)) && count(x.not_na_yivi) == x.k_yi) &&
        return collect(x.ids[x.not_na_yivi]), string.(_slabs(x)[x.not_na_yivi])
    slab === nothing && return ids, string.(ids)
    length(slab) == x.k_yi || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not match the number of studies ($(x.k_yi))."))
    ids, _slabtext.(slab)
end

_plot_apply_transf(f, v, targs) = f === nothing ? v : (targs === nothing ? [f(e) for e in v] : _apptransf(f, v, targs))

"""
    radial(x; center=false, xlim, zlim, xlab, zlab, atz, aty, steps=7, level, digits=2, transf, targs, pch=21,
           col, bg, back, arc_res=100, cex, cex_lab, cex_axis, slab, draw=true, file=nothing) -> NamedTuple

Translation of R's `radial.rma()` for `RmaUni` and `RmaGlmm` (intercept-only), `RmaMh` and `RmaPeto` fits. Returns R's value as
columns `x`, `y`, `ids`, `slab`, plus `trace` (the recorded graphics calls) and `fig`. `slab` replaces the study labels
of an `RmaMh`/`RmaPeto` fit. `transf` is a function applied to the y-axis labels.
"""
function radial(x::Union{RmaUni,RmaGlmm,RmaMh,RmaPeto}; center::Bool=false, xlim=nothing, zlim=nothing, xlab=nothing, zlab=nothing,
                atz=nothing, aty=nothing, steps::Int=7, level=nothing, digits=2, transf=nothing, targs=nothing,
                pch=21, col=nothing, bg=nothing, back=nothing, arc_res=100, cex=nothing, cex_lab=nothing,
                cex_axis=nothing, slab=nothing, draw::Bool=true, file=nothing, rec=nothing, par_cex::Real=1.0)
    if (x isa RmaUni || x isa RmaGlmm) && !x.int_only
        throw(ArgumentError("Radial plots only available for models without moderators."))
    end
    r = rec === nothing ? Recorder() : rec
    back === nothing && (back = _grey(-0.1))
    col === nothing && (col = "black")
    bg === nothing && (bg = _grey(-0.35))

    yi = x.yi; yi_c = copy(yi); vi = x.vi
    beta = x isa Union{RmaUni,RmaGlmm} ? x.beta[1] : x.beta
    ci_lb = x isa Union{RmaUni,RmaGlmm} ? x.ci_lb[1] : x.ci_lb
    ci_ub = x isa Union{RmaUni,RmaGlmm} ? x.ci_ub[1] : x.ci_ub
    method = x.method
    tau2v = x.tau2
    tau2 = 1 / (sum(1 ./ tau2v) / length(tau2v))   # 1/mean(1/tau2)
    atyis = aty === nothing ? [minimum(yi), maximum(yi)] : [minimum(aty), maximum(aty)]
    aty_c = aty === nothing ? nothing : collect(Float64, aty)
    aty_w = aty === nothing ? nothing : collect(Float64, aty)
    if center
        yi = yi .- beta
        b0 = beta
        beta = 0.0
        ci_lb -= b0; ci_ub -= b0
        atyis = atyis .- b0
        aty_w === nothing || (aty_w = aty_w .- b0)
    end

    lvl = _level(level === nothing ? x.level : level)
    zcrit = _qnorm_upper(lvl / 2)
    zi = yi ./ sqrt.(vi .+ tau2)
    xi = 1 ./ sqrt.(vi .+ tau2)
    (any(isinf, xi) || any(isinf, zi)) &&
        throw(ArgumentError("Setting 'xlim' and 'zlim' automatically not possible (must set axis limits manually)."))

    xlims = xlim === nothing ? [0.0, 1.30 * maximum(xi)] : sort(collect(Float64, xlim))
    ci_xpos = xlims[2] + 0.12 * (xlims[2] - xlims[1])
    ya_xpos = xlims[2] + 0.14 * (xlims[2] - xlims[1])
    xaxismax = xlims[2]
    if zlim === nothing
        zlims = [min(-5, 1.10 * minimum(zi), 1.10 * ci_lb * ci_xpos, 1.10 * minimum(atyis) * ya_xpos, 1.10 * minimum(yi) * ya_xpos, -1.10 * zcrit + xaxismax * beta),
                 max(5, 1.10 * maximum(zi), 1.10 * ci_ub * ci_xpos, 1.10 * maximum(atyis) * ya_xpos, 1.10 * maximum(yi) * ya_xpos, 1.10 * zcrit + xaxismax * beta)]
    else
        zlims = sort(collect(Float64, zlim))
    end

    mar_adj = max.(r.mar .+ [0, 4, 0, 6], 1.0)    # par("mar") + c(0,4,0,6)
    fe = method in ("FE", "EE", "CE")
    if xlab === nothing
        xlab = fe ? "expression(x[i] == 1/sqrt(v[i]), ...)" : "expression(x[i] == 1/sqrt(v[i] + tau^2), ...)"
    end
    cexv = cex === nothing ? 1.0 : par_cex * float(cex)
    cex_lab_v = cex_lab === nothing ? 1.0 : par_cex * float(cex_lab)
    cex_axis_v = cex_axis === nothing ? 1.0 : par_cex * float(cex_axis)

    plot!(r, NaN, NaN; ylim=zlims, xlim=xlims, bty="n", xaxt="n", yaxt="n", xlab=xlab, ylab="", xaxs="i", yaxs="i",
          var"cex.lab"=cex_lab_v)

    polygon!(r, [0.0, xaxismax, xaxismax, 0.0], [zcrit, zcrit + xaxismax * beta, -zcrit + xaxismax * beta, -zcrit]; border=missing, col=back)
    segments!(r, 0.0, 0.0, xaxismax, xaxismax * beta; lty="solid")
    segments!(r, 0.0, -zcrit, xaxismax, -zcrit + xaxismax * beta; lty="dotted")
    segments!(r, 0.0, zcrit, xaxismax, zcrit + xaxismax * beta; lty="dotted")

    axis!(r; side=1.0, var"cex.axis"=cex_axis_v)
    if atz === nothing
        axis!(r; side=2.0, at=_plot_seq(-4, 4, 9), labels=missing, las=1.0, tcl=-0.5 / 2, var"cex.axis"=cex_axis_v)
        axis!(r; side=2.0, at=_plot_seq(-2, 2, 3), las=1.0, var"cex.axis"=cex_axis_v)
    else
        axis!(r; side=2.0, at=collect(Float64, atz), labels=collect(Float64, atz), las=1.0, var"cex.axis"=cex_axis_v)
    end

    if zlab === nothing
        if center
            if fe
                mtext!(r, "expression(z[i] == frac(y[i] - hat(theta), sqrt(v[i])))"; side=2.0, line=mar_adj[2] - 1, at=0.0, adj=0.0, las=1.0, cex=par_cex * cex_lab_v)
            else
                mtext!(r, "expression(z[i] == frac(y[i] - hat(mu), sqrt(v[i] + tau^2)))"; side=2.0, line=mar_adj[2] - 1, adj=0.0, at=0.0, las=1.0, cex=par_cex * cex_lab_v)
            end
        else
            if fe
                mtext!(r, "expression(z[i] == frac(y[i], sqrt(v[i])))"; side=2.0, line=mar_adj[2] - 2, at=0.0, adj=0.0, las=1.0, cex=par_cex * cex_lab_v)
            else
                mtext!(r, "expression(z[i] == frac(y[i], sqrt(v[i] + tau^2)))"; side=2.0, line=mar_adj[2] - 1, at=0.0, adj=0.0, las=1.0, cex=par_cex * cex_lab_v)
            end
        end
    else
        mtext!(r, zlab; side=2.0, line=mar_adj[2] - 4, at=0.0, cex=par_cex * cex_lab_v)
    end

    # ----- y-axis arc and CI arc on the right (R: par(xpd=TRUE); par("usr") is the plot region just set)
    usr = r.usr
    asp_rat = (usr[4] - usr[3]) / (usr[2] - usr[1])
    arc = arc_res isa Number ? (float(arc_res), float(arc_res) / 4) : (float(arc_res[1]), float(arc_res[2]))
    (isnan(arc[1]) || isnan(arc[2])) && throw(ArgumentError("'length.out' must be a non-negative number"))
    arc1 = ceil(Int, arc[1]); arc2 = ceil(Int, arc[2])      # R: seq(length.out = ) rounds up
    arcxz(atv, len) = begin
        xs = [sqrt(len^2 / (1 + (a / asp_rat)^2)) for a in atv]
        xs, xs .* atv
    end

    atyis = aty_w === nothing ? _plot_seq(minimum(yi), maximum(yi), arc1) : _plot_seq(minimum(aty_w), maximum(aty_w), arc1)
    xis, zis = arcxz(atyis, ya_xpos)
    valid = (zis .> zlims[1]) .& (zis .< zlims[2])
    lines!(r, xis[valid], zis[valid])

    atyis = aty_w === nothing ? _plot_seq(minimum(yi), maximum(yi), steps) : aty_w
    len_l = ya_xpos; len_u = ya_xpos + 0.015 * (xlims[2] - xlims[1])
    xl, zl = arcxz(atyis, len_l); xu, zu = arcxz(atyis, len_u)
    valid = (zl .> zlims[1]) .& (zu .> zlims[1]) .& (zl .< zlims[2]) .& (zu .< zlims[2])
    any(valid) && segments!(r, xl[valid], zl[valid], xu[valid], (xu.*atyis)[valid])

    if aty_w === nothing
        atyis = _plot_seq(minimum(yi), maximum(yi), steps)
        atyis_lab = _plot_seq(minimum(yi_c), maximum(yi_c), steps)
    else
        atyis = aty_w; atyis_lab = aty_c
    end
    len = ya_xpos + 0.02 * (xlims[2] - xlims[1])
    xis, zis = arcxz(atyis, len)
    if transf isa Function
        if targs !== nothing && !_takestargs(transf, targs)
            throw(ArgumentError("Function specified via 'transf' does not appear to have an argument for 'targs'."))
        end
        atyis_lab = _plot_apply_transf(transf, atyis_lab, targs)
    end
    valid = (zis .> zlims[1]) .& (zis .< zlims[2])
    dg = digits isa Number ? Int(digits) : Int(digits[1])
    any(valid) && text!(r, xis[valid], zis[valid], _fmtx(atyis_lab[valid], dg); pos=4.0, cex=cex_axis_v * 0.85, offset=0.25)

    atyis = _plot_seq(ci_lb, ci_ub, arc2)
    xis, zis = arcxz(atyis, ci_xpos)
    valid = (zis .> zlims[1]) .& (zis .< zlims[2])
    any(valid) && lines!(r, xis[valid], zis[valid])

    atyis = [ci_lb, beta, ci_ub]
    len_l = ci_xpos - 0.007 * (xlims[2] - xlims[1]); len_u = ci_xpos + 0.007 * (xlims[2] - xlims[1])
    xl, zl = arcxz(atyis, len_l); xu, zu = arcxz(atyis, len_u)
    valid = (zl .> zlims[1]) .& (zu .> zlims[1]) .& (zl .< zlims[2]) .& (zu .< zlims[2])
    any(valid) && segments!(r, xl[valid], zl[valid], xu[valid], (xu.*atyis)[valid])

    points!(r; x=xi, y=zi, pch=pch, cex=cexv, col=col, bg=bg)

    ids, slabv = _plot_ids_slab(x, slab)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    return (x=xi, y=zi, ids=ids, slab=slabv, trace=r.calls, fig=fig)
end

# R: radial() has no method for "rma.mv" (nor robust(rma.mv)): .chkclass()'s text
radial(x::RmaMv; kwargs...) =
    throw(ArgumentError("Method not available for objects of class \"$(_is_robust_mv(x) ? "robust.rma" : "rma.mv")\"."))
