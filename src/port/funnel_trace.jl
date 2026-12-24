# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, round 2: funnel() of rma objects, recording R's graphics calls (plot_trace.jl). Translated from metafor
# R/funnel.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# Needed because plot.rma.uni / plot.rma.mh / plot.rma.peto draw a funnel plot as their second panel.
#
# The `yaxis` values based on sample sizes (`ni`, `ninv`, `sqrtni`, `sqrtninv`, `lni`) are supported: the sizes are read with
# `fit_ni` when `ni` is not given. Vector-valued `pch` / `col` / `bg` are accepted (length k of the original data set) and
# recorded as R does. `legend` is R's `.funnel.legend()`. A trim-and-fill result is drawn by passing `fill` (which studies
# were filled in) and `pch_fill`; `funnel` of a `trimfill` result does that.

const _PLOT_FUNNEL_YLAB = Dict("sei" => "Standard Error", "vi" => "Variance", "seinv" => "Inverse Standard Error",
                             "vinv" => "Inverse Variance", "ni" => "Sample Size", "ninv" => "Inverse Sample Size",
                             "sqrtni" => "Square Root Sample Size", "sqrtninv" => "Inverse Square Root Sample Size",
                             "lni" => "Log Sample Size", "wi" => "Weight (in %)")

# R: x$subset, as the indices (within the original data set of `kall` studies) of the studies of the fit; `nothing`
# when the fit was made without `subset`
function _plot_fit_subset(x, kall::Integer)
    # rma.mh / rma.peto fits record no call; their `ids` are the positions of the fit's studies in the original data set
    (x isa RmaMh || x isa RmaPeto) && return length(x.ids) == kall ? nothing : collect(Int, x.ids)
    # (the 'subset' argument of selmodel() is another one)
    x isa RmaUniSelmodel && return length(x.ids) == kall ? nothing : collect(Int, x.ids)
    c = rcall(x)
    c === nothing && return nothing
    sub = c[:subset]
    sub === nothing && return nothing
    _subset_idx(_fit_getx(sub, _fit_data(c[:data]), "subset"), kall)
end

"""
    funnel_trace(x; rec=nothing, yaxis="sei", xlim, ylim, xlab, ylab, slab, steps=5, at, atransf, targs, digits, level,
                 addtau2=false, type=:rstandard, back, shade, hlines, refline, lty=3, pch=19, col, bg, label=false,
                 offset=0.4, refline2, level2, lty2=3, ci_res=1000, at_lab, legend=false, fill, pch_fill=21) -> NamedTuple

Translation of R's `funnel.rma()` for `RmaUni` (intercept-only: observed outcomes; with moderators: residuals), `RmaMh` and
`RmaPeto` fits, recording the graphics calls into `rec` (a new `Recorder` when `nothing`). `digits` elements of type
`Integer` mimic R's `2L` (axis labels drop trailing zeros), `Float64` mimic `2`. Returns R's data frame as `x`, `y`,
`slab` plus `xlim`, `ylim`, `refline` (the limits and the reference line of the plot), `trace`, `rec`.

`fill` (a logical vector, one value per study of the fit) marks the studies filled in by `trimfill`: as in R's
`funnel.rma()` for such fits, the observed and the filled-in studies are drawn in two steps, `pch_fill` is the symbol of
the filled-in ones, `col` and `bg` hold one colour for each of the two groups, the legend names both, and `fill` is returned.
"""
function funnel_trace(x; rec=nothing, yaxis::AbstractString="sei", xlim=nothing, ylim=nothing,
                      xlab=nothing, ylab=nothing, slab=nothing, steps::Int=5, at=nothing, atransf=nothing, targs=nothing,
                      digits=nothing, level=nothing, addtau2::Bool=false, type::Union{Symbol,AbstractString}=:rstandard, back=nothing,
                      shade=nothing, hlines=nothing, refline=nothing, lty=3.0, pch=19.0, col=nothing, bg=nothing,
                      label=false, offset=0.4, refline2=nothing, level2=nothing, lty2=3.0, ci_res::Int=1000,
                      colci=nothing, colref=nothing, colbox=nothing, at_lab=nothing, legend=false, ni=nothing, wts_in=nothing,
                      fill=nothing, pch_fill=21.0, k_all=nothing, draw::Bool=false, file=nothing)
    # R: funnel.rma() has no 'ni' argument (it is one of the '...' passed on to the graphics functions, which ignore it) and reads
    # the sample sizes from x$ni; only funnel.default() (funnel_default_trace, which hands over a NamedTuple) takes 'ni'
    x isa NamedTuple || (ni = nothing)
    r = rec === nothing ? Recorder() : rec
    yaxis in ("sei", "vi", "seinv", "vinv", "ni", "ninv", "sqrtni", "sqrtninv", "lni", "wi") ||
        throw(ArgumentError("'arg' should be one of “sei”, “vi”, “seinv”, “vinv”, “ni”, “ninv”, “sqrtni”, “sqrtninv”, “lni”, “wi”"))
    type = Symbol(type)
    type in (:rstandard, :rstudent) || throw(ArgumentError("'arg' should be one of “rstandard”, “rstudent”"))   # R: match.arg()
    isuni = x isa RmaUni
    int_only = (isuni || x isa RmaMv || x isa RmaLs || x isa RmaGlmm) ? x.int_only : true
    atransf_f = atransf isa Function ? atransf : nothing
    # R: a character `atransf` is not a function, so the tick labels stay untransformed, but deparse(atransf) is not "FALSE"
    # and .setlab() labels the axis "Transformed ..."
    atransf_lab = atransf isa Union{Function,AbstractString} ? atransf : nothing
    lvl_in = level === nothing ? x.level : level
    ylab_ = ylab === nothing ? _PLOT_FUNNEL_YLAB[yaxis] : ylab
    digv = digits === nothing ? Any[2, yaxis == "wi" ? 2 : yaxis == "ni" ? 0 : 3] : (digits isa AbstractVector ? collect(Any, digits) : Any[digits, digits])
    length(digv) == 1 && (digv = Any[digv[1], digv[1]])
    ltyv = lty isa AbstractVector ? collect(Any, lty) : Any[lty, lty]
    length(ltyv) == 1 && (ltyv = Any[ltyv[1], ltyv[1]])
    # `k_all` is R's x$k.all of a trim-and-fill result (the size of the original data set plus the filled-in studies)
    # (of an rma_mv fit, R's x$k.all counts the rows before 'subset': _rkall)
    kall = k_all !== nothing ? Int(k_all) : x isa Union{Rma,_PlotFitView} ? _rkall(x) : hasproperty(x, :k_all) ? x.k_all : length(x.yi_f)
    istf = fill !== nothing                # R: inherits(x, "rma.uni.trimfill")
    slabv = slab === nothing ? _slabs(x) : String[s === missing ? "NA" : _slabtext(s) for s in slab]     # R: an NA label is drawn as "NA"
    if slab !== nothing && !istf           # (a trim-and-fill result passes its own labels; the user's are checked in funnel())
        length(slab) == kall || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the original dataset ($kall)."))
    end
    pchv = _plot_cexp(pch, kall)
    length(pchv) == kall || throw(ArgumentError("Length of the 'pch' argument ($(length(pchv))) does not correspond to the size of the original dataset ($kall)."))
    if istf
        # R: for trimfill objects, 'col' and 'bg' give the colours of the observed and of the imputed data
        colv = col === nothing ? Any["black", "black"] : col isa AbstractVector ? collect(Any, col) : Any[col]
        length(colv) == 1 && push!(colv, "black")
        bgv = bg === nothing ? Any[_grey(-0.6), _grey(-0.1)] : bg isa AbstractVector ? collect(Any, bg) : Any[bg]
        length(bgv) == 1 && push!(bgv, _grey(-0.1))
        fillv = collect(Bool, fill)        # one value per study of the fit (R: x$fill, of length k.f + k0)
        length(fillv) == length(x.not_na) || throw(ArgumentError("Length of the 'fill' argument ($(length(fillv))) does not correspond to the number of studies of the fit ($(length(x.not_na)))."))
    else
        colv = _plot_cexp(col === nothing ? "black" : col, kall)
        bgv = _plot_cexp(bg === nothing ? _grey(-0.1) : bg, kall)
        length(colv) == kall || throw(ArgumentError("Length of the 'col' argument ($(length(colv))) does not correspond to the size of the original dataset ($kall)."))
        length(bgv) == kall || throw(ArgumentError("Length of the 'bg' argument ($(length(bgv))) does not correspond to the size of the original dataset ($kall)."))
    end
    # R: slab / pch / col / bg <- .getsubset(., x$subset): vectors given for the original data set are cut to the fit's studies
    sidx = kall != length(x.not_na) ? _plot_fit_subset(x, kall) : nothing
    if sidx !== nothing
        (slab !== nothing && !istf) && (slabv = slabv[sidx])
        pchv = pchv[sidx]
        istf || (colv = colv[sidx]; bgv = bgv[sidx])
    end
    backv = back === nothing ? _grey(-0.2) : back
    shadev = shade === nothing ? _grey(0.0) : shade
    shade_given = shade !== nothing
    hlinesv = hlines === nothing ? _grey(0.0) : hlines
    colrefv = colref === nothing ? _grey(-0.6) : colref
    colciv = colci === nothing ? _grey(-0.6) : colci
    colboxv = colbox === nothing ? _grey(-0.6) : colbox
    lvl_vec = lvl_in isa Number ? [_level(lvl_in)] : _level.(collect(lvl_in))
    shade_vec = _plot_funnel_shade(shadev, length(lvl_vec))
    refline_given = refline !== nothing

    local yi::Vector{Float64}, sei::Vector{Float64}, vi::Vector{Float64}, slab_s::Vector{String}
    local refl::Float64, nis::Union{Nothing,Vector{Float64}}
    nis = nothing
    if yaxis in ("ni", "ninv", "sqrtni", "sqrtninv", "lni") && ni === nothing
        ni = fit_ni(x)                       # R: x$ni
        ni === nothing && throw(ErrorException("No sample size information stored in model object."))
        (hasproperty(x, :not_na) && length(ni) == length(x.not_na) && any(isnan, ni[collect(Bool, x.not_na)])) &&
            @warn "Sample size information stored in model object\ncontains NAs. Not all studies will be plotted."
    end
    ni_all = ni === nothing ? nothing : Float64.(collect(ni))
    if int_only
        refl = refline_given ? float(refline) : float(x.beta isa Number ? x.beta : x.beta[1])
        yi = collect(Float64, x.yi); vi = collect(Float64, x.vi); sei = sqrt.(vi)
        # R: if (!is.null(x$not.na.yivi)) x$not.na <- x$not.na.yivi (rma.mh / rma.peto fits: studies without an estimate)
        nn = collect(Bool, hasproperty(x, :not_na_yivi) ? x.not_na_yivi : x.not_na)
        slab_s = slabv[nn]
        # R: pch <- pch[x$not.na]. For a trim-and-fill result with filled-in studies of a fit made with `subset`, `pch`
        # has x$k.all entries and `not.na` fewer; R recycles the shorter logical index
        pchv = length(nn) < length(pchv) ? pchv[Bool[nn[mod1(i, length(nn))] for i in eachindex(pchv)]] : pchv[nn]
        istf ? (fillv = fillv[nn]) : (colv = colv[nn]; bgv = bgv[nn])
        ni_all === nothing || (nis = ni_all[nn])
        xlab_ = xlab === nothing ? _setlab(x.measure, nothing, atransf_lab, 1) : xlab
    else
        refl = refline_given ? float(refline) : 0.0
        addtau2 && (@warn "Argument 'addtau2' ignored for models that contain moderators."; addtau2 = false)
        res = _funnel_resid(x, type)
        nn = .!isnan.(res.resid)
        yi = collect(Float64, res.resid[nn]); sei = collect(Float64, res.se[nn]); vi = sei .^ 2
        slab_s = slabv[nn]
        pchv = pchv[nn]
        istf ? (fillv = fillv[nn]) : (colv = colv[nn]; bgv = bgv[nn])
        ni_all === nothing || (nis = ni_all[nn])
        xlab_ = xlab === nothing ? "Residual Value" : xlab
    end
    (x isa RmaMh || x isa RmaPeto) && addtau2 && (@warn "Argument 'addtau2' ignored."; addtau2 = false)
    x isa RmaMv && addtau2 && (@warn "Argument 'addtau2' ignored for 'rma.mv' models."; addtau2 = false)
    tau2 = addtau2 ? float(x.tau2) : 0.0
    fn_ok(v) = filter(!isnan, v)
    wts = yaxis == "wi" ? (wts_in === nothing ? collect(Float64, weights(x)) : collect(Float64, wts_in)) : nothing
    # R (rma.mh / rma.peto fits with studies without an estimate): funnel.rma() has replaced x$not.na by x$not.na.yivi
    # before it calls weights(x), so weights() assigns its x$k weights to x$k.yi positions. R warns and keeps the first
    # x$k.yi weights, in order: from the first study without an estimate on, a point gets the weight of an earlier row.
    if wts !== nothing && wts_in === nothing && int_only && hasproperty(x, :not_na_yivi) && length(wts) > length(yi)
        @warn "number of items to replace is not a multiple of replacement length"
        wts = wts[1:length(yi)]
    end

    # y-axis limits
    local ylimv::Vector{Float64}
    if ylim === nothing
        ylimv = yaxis == "sei" ? [maximum(sei), 0.0] : yaxis == "vi" ? [maximum(vi), 0.0] :
                yaxis == "seinv" ? [minimum(1 ./ sei), maximum(1 ./ sei)] : yaxis == "vinv" ? [minimum(1 ./ vi), maximum(1 ./ vi)] :
                yaxis == "ni" ? [minimum(fn_ok(nis)), maximum(fn_ok(nis))] :
                yaxis == "ninv" ? [maximum(fn_ok(1 ./ nis)), minimum(fn_ok(1 ./ nis))] :
                yaxis == "sqrtni" ? [minimum(fn_ok(sqrt.(nis))), maximum(fn_ok(sqrt.(nis)))] :
                yaxis == "sqrtninv" ? [maximum(fn_ok(1 ./ sqrt.(nis))), minimum(fn_ok(1 ./ sqrt.(nis)))] :
                yaxis == "lni" ? [minimum(fn_ok(log.(nis))), maximum(fn_ok(log.(nis)))] :
                [minimum(wts), maximum(wts)]
        any(isinf, ylimv) && throw(ErrorException("Setting 'ylim' automatically not possible (must set y-axis limits manually)."))
    else
        yl = collect(Float64, ylim)
        ylimv = yaxis in ("sei", "vi", "ninv", "sqrtninv") ? [maximum(yl), minimum(yl)] : [minimum(yl), maximum(yl)]
        yaxis in ("sei", "vi", "ni", "ninv", "sqrtni", "sqrtninv", "lni", "wi") && any(<(0), ylimv) && throw(ErrorException("Both y-axis limits must be >= 0."))
        yaxis in ("seinv", "vinv") && any(<=(0), ylimv) && throw(ErrorException("Both y-axis limits must be > 0."))
    end
    level_min = minimum(lvl_vec); lvals = length(lvl_vec)
    level2v = _level(level2 === nothing ? x.level : level2)
    crit_min = _qnorm_upper(level_min / 2)
    local xlimv::Vector{Float64}
    if yaxis in ("sei", "vi", "seinv", "vinv")
        v_bot = yaxis == "sei" ? ylimv[1]^2 : yaxis == "vi" ? ylimv[1] : yaxis == "seinv" ? 1 / ylimv[1]^2 : 1 / ylimv[1]
        xb_lb = refl - crit_min * sqrt(v_bot + tau2); xb_ub = refl + crit_min * sqrt(v_bot + tau2)
    end
    if xlim === nothing
        if yaxis in ("sei", "vi", "seinv", "vinv")
            xlimv = [minimum(filter(!isnan, [xb_lb; yi])), maximum(filter(!isnan, [xb_ub; yi]))]    # R: na.rm = TRUE
        else
            xlimv = [minimum(yi), maximum(yi)]
        end
        rx = xlimv[2] - xlimv[1]
        xlimv = [xlimv[1] - rx * 0.10, xlimv[2] + rx * 0.10]
    else
        xlimv = sort(collect(Float64, xlim))
        length(xlimv) < 2 && push!(xlimv, NaN)   # R: xlim[2] is NA for a length-1 'xlim'
    end
    if at !== nothing
        # R: xlim[1] <- min(c(xlim[1], at), na.rm=TRUE); xlim[2] <- max(c(xlim[2], at), na.rm=TRUE)
        xlimv = [minimum(filter(!isnan, [xlimv[1]; Float64.(at)])), maximum(filter(!isnan, [xlimv[2]; Float64.(at)]))]
    end

    xlim_out = copy(xlimv); ylim_out = copy(ylimv)
    plot!(r, NaN, NaN; xlim=copy(xlimv), ylim=copy(ylimv), xlab=xlab_, ylab=ylab_, xaxt="n", yaxt="n", bty="n")
    usr = r.usr
    rect!(r, usr[1], usr[3], usr[2], usr[4]; col=backv, border=missing)
    ys5 = _plot_seq(ylimv[1], ylimv[2], steps)
    axis!(r; side=2.0, at=ys5, labels=r_fmtx(ys5, _plot_dig(digv[2]); drop0=_plot_isint(digv[2])))
    abline!(r; h=ys5, col=hlinesv)

    if yaxis in ("sei", "vi", "seinv", "vinv")
        if yaxis in ("sei", "vi")
            rylim = ylimv[1] - ylimv[2]
            ylimv[1] = ylimv[1] + rylim * 0.10
            ylimv[2] = max(0.0, ylimv[2] - rylim * 0.10)
        else
            rylim = ylimv[2] - ylimv[1]
            ylimv[2] = ylimv[2] + rylim * 0.10
        end
        yvals_ci = _plot_seq(ylimv[1], ylimv[2], ci_res)
        vi_vals = yaxis == "sei" ? yvals_ci .^ 2 : yaxis == "vi" ? yvals_ci : yaxis == "seinv" ? 1 ./ yvals_ci .^ 2 : 1 ./ yvals_ci
        for m in lvals:-1:1
            cm = _qnorm_upper(lvl_vec[m] / 2)
            cil = refl .- cm .* sqrt.(vi_vals .+ tau2)
            cir = refl .+ cm .* sqrt.(vi_vals .+ tau2)
            polygon!(r; x=vcat(cil, reverse(cir)), y=vcat(yvals_ci, reverse(yvals_ci)), border=missing, col=shade_vec[m])
            lines!(r; x=cil, y=yvals_ci, lty=ltyv[1], col=colciv)
            lines!(r; x=cir, y=yvals_ci, lty=ltyv[1], col=colciv)
        end
        if refline2 !== nothing
            c2 = _qnorm_upper(level2v / 2)
            cil = refline2 .- c2 .* sqrt.(vi_vals .+ tau2)
            cir = refline2 .+ c2 .* sqrt.(vi_vals .+ tau2)
            lines!(r; x=cil, y=yvals_ci, lty=lty2, col=colciv)
            lines!(r; x=cir, y=yvals_ci, lty=lty2, col=colciv)
        end
        segments!(r, refl, ylimv[1], refl, ylimv[2]; lty=ltyv[2], col=colrefv)
        refline2 !== nothing && segments!(r, refline2, ylimv[1], refline2, ylimv[2]; lty=lty2, col=colrefv)
    else
        abline!(r; v=refl, lty=ltyv[2], col=colrefv)
        refline2 !== nothing && abline!(r; v=refline2, lty=lty2, col=colrefv)
    end

    xaxis_vals = yi
    yaxis_vals = yaxis == "sei" ? sei : yaxis == "vi" ? vi : yaxis == "seinv" ? 1 ./ sei : yaxis == "vinv" ? 1 ./ vi :
                  yaxis == "ni" ? nis : yaxis == "ninv" ? 1 ./ nis : yaxis == "sqrtni" ? sqrt.(nis) :
                  yaxis == "sqrtninv" ? 1 ./ sqrt.(nis) : yaxis == "lni" ? log.(nis) : wts
    if istf
        points!(r; x=xaxis_vals[.!fillv], y=yaxis_vals[.!fillv], pch=pchv, col=colv[1], bg=bgv[1])
        points!(r; x=xaxis_vals[fillv], y=yaxis_vals[fillv], pch=pch_fill, col=colv[2], bg=bgv[2])
    else
        points!(r; x=xaxis_vals, y=yaxis_vals, pch=pchv, col=colv, bg=bgv)
    end

    local atv::Vector{Float64}
    usr = r.usr
    if at === nothing
        atv = _axticks(usr[1], usr[2])
    else
        atv = Float64[a for a in at if a > usr[1] && a < usr[2]]
    end
    local at_labv::Vector{String}
    if at_lab === nothing
        vals = atransf_f === nothing ? atv : _plot_sapply(atransf_f, atv, targs)
        at_labv = r_fmtx(vals, _plot_dig(digv[1]); drop0=_plot_isint(digv[1]))
    else
        at_labv = String.(at_lab)
    end
    axis!(r; side=1.0, at=atv, labels=at_labv)
    box!(r; bty="l", col=colboxv)

    k = length(yi)
    local lab_idx = Int[]
    if label !== false && label !== nothing
        refl_l = isnan(refl) ? sum(yi) / length(yi) : refl
        if label isa Number && !(label isa Bool)
            nlab = clamp(round(Int, label), 0, k)
            lab_idx = sortperm(abs.(yi .- refl_l); rev=true)[1:nlab]
        elseif label === true || label == "all"
            lab_idx = collect(1:k)
        elseif label == "out"
            lab_idx = yaxis in ("sei", "vi", "seinv", "vinv") ? findall(abs.(yi .- refl_l) ./ sqrt.(vi .+ tau2) .>= crit_min) : collect(1:k)
        end
        for i in lab_idx
            text!(r, yi[i], yaxis_vals[i], slab_s[i]; pos=(yi[i] - refl_l >= 0 ? 4.0 : 2.0), offset=offset)
        end
    end
    _plot_funnel_legend!(r, legend, lvl_vec, shade_vec, backv, yaxis, pchv, colv, bgv,
                       pch isa AbstractVector && length(pch) > 1, !istf && col isa AbstractVector && length(col) > 1,
                       !istf && bg isa AbstractVector && length(bg) > 1, colciv; trimfill=istf, pch_fill=pch_fill)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    istf && return (x=xaxis_vals, y=yaxis_vals, slab=slab_s, fill=fillv, xlim=xlim_out, ylim=ylim_out, refline=refl, trace=r.calls, rec=r, fig=fig)
    (x=xaxis_vals, y=yaxis_vals, slab=slab_s, xlim=xlim_out, ylim=ylim_out, refline=refl, trace=r.calls, rec=r, fig=fig)
end
