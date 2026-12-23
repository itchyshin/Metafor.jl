# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, group A: regplot() (scatter plot with the regression line of a meta-regression model). Translated from
# metafor R/regplot.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer. Computes as R does and
# records R's graphics calls in R's order (plot_trace.jl); `draw=true` replays them with CairoMakie (plot_render.jl).

# R: charmatch(mod, names): exact match wins, else a unique partial match; NA / 0 otherwise
function _plot_charmatch(s::AbstractString, names)
    ex = findall(==(s), names)
    length(ex) == 1 && return ex[1]
    length(ex) > 1 && return 0
    pm = findall(n -> startswith(n, s), names)
    length(pm) == 1 ? pm[1] : 0
end

# R: formatC(x, format = "f", digits = d, drop0trailing = TRUE) as used by fmtx(..., drop0ifint = TRUE) with an integer `digits`
function _plot_fmtx_drop0(v, d::Integer)
    [begin
         s = _fmtx([e], d)[1]
         occursin('.', s) ? replace(replace(s, r"0+$" => ""), r"\.$" => "") : s
     end for e in v]
end

_plot_nap(v, f, targs) = v === nothing ? nothing : _plot_apply_transf(f, v, targs)

"""
    regplot(x::RmaUni; mod, pred=true, ci=true, pi=false, shade=true, xlim, ylim, predlim, olim, xlab, ylab, at,
            digits=2, transf, atransf, targs, level, pch=21, psize, plim=(0.5, 3), col, bg, slab, grid=false, refline,
            label=false, offset=(1, 1), labsize=1, lcol, lwd, lty, legend=false, xvals, draw=true, file=nothing)

Translation of R's `regplot.rma()` for `RmaUni` fits with moderators. Returns R's `regplot` data frame as columns `slab`,
`ids`, `xi`, `yi`, `pch`, `psize`, `col`, `bg`, `label`, `order` (and `pred`), plus `offset`, `labsize`, `trace` and
`fig`. Not translated: an object from `predict()` passed to `pred` is accepted only as a `predict` result with `xvals`;
`rma.glmm` objects. For `rma_mv` and `selmodel` fits see the methods in forest_regplot_mv_selmodel.jl.
"""
function regplot(x::Union{RmaUni,RmaLs,_PlotFitView}; mod=nothing, pred=true, ci=true, pi=false, shade=true, xlim=nothing, ylim=nothing, predlim=nothing,
                 olim=nothing, xlab=nothing, ylab=nothing, at=nothing, digits=nothing, transf=nothing, atransf=nothing, targs=nothing,
                 level=nothing, pch=21, psize=nothing, plim=(0.5, 3), col=nothing, bg=nothing, slab=nothing, grid=false,
                 refline=nothing, label=nothing, offset=(1, 1), labsize=1, lcol=nothing, lwd=nothing, lty=nothing,
                 legend=false, xvals=nothing, at_lab=nothing, draw::Bool=true, file=nothing)
    x.int_only && throw(ArgumentError("Cannot draw plot for intercept-only models."))
    (transf isa Function && atransf isa Function) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    r = Recorder()
    col === nothing && (col = "black")
    bg === nothing && (bg = _grey(-0.35))
    gridcol = _grey(-0.2)
    grid isa AbstractString && (gridcol = grid; grid = true)
    shadecol = [_grey(-0.15), _grey(-0.05)]
    if shade isa AbstractString
        shadecol = [shade, shade]; shade = true
    elseif shade isa AbstractVector
        shadecol = length(shade) == 1 ? [shade[1], shade[1]] : collect(shade); shade = true
    end
    addpred = pred
    pred_obj = nothing
    if pred isa PredictRma
        addpred = true; pred_obj = pred
        xvals === nothing && throw(ArgumentError("Must specify the 'xvals' argument when passing an object from predict() to 'pred'."))
        length(xvals) == length(pred_obj.pred) ||
            throw(ArgumentError("Length of the 'xvals' argument ($(length(xvals))) does not correspond to the number of predicted values ($(length(pred_obj.pred)))."))
    end
    refline === nothing && (refline = NaN)

    # lcol, lty, lwd: 1 = reg line, 2 = ci bounds, 3 = pi bounds, 4 = refline
    ex4(v, nm) = (vv = _plot_expand(v, 4, nm); vv)
    l4 = _grey(-0.5)
    if lcol === nothing
        lcol = ["black", "black", "black", l4]
    else
        lcol = lcol isa AbstractVector && length(lcol) in (2, 3) ? collect(lcol) : ex4(lcol, "lcol")
        length(lcol) == 2 && (lcol = [lcol[1], lcol[2], lcol[2], l4])
        length(lcol) == 3 && (lcol = [lcol; l4])
    end
    if lty === nothing
        lty = ["solid", "dashed", "dotted", "solid"]
    else
        lty = lty isa AbstractVector && length(lty) in (2, 3) ? collect(lty) : ex4(lty, "lty")
        length(lty) == 2 && (lty = [lty[1], lty[2], lty[2], "solid"])
        length(lty) == 3 && (lty = [lty; "solid"])
    end
    if lwd === nothing
        lwd = [3.0, 1.0, 1.0, 2.0]
    else
        lwd = lwd isa AbstractVector && length(lwd) in (2, 3) ? collect(Float64, lwd) : float.(ex4(lwd, "lwd"))
        length(lwd) == 2 && (lwd = [lwd[1], lwd[2], lwd[2], 2.0])
        length(lwd) == 3 && (lwd = [lwd; 2.0])
    end
    lvl = _level(level === nothing ? x.level : level)

    # ----- the moderator
    if mod === nothing
        if x.p == 2 && x.int_incl
            mod = 2
        elseif x.p == 1
            mod = 1
        else
            throw(ArgumentError("Must specify the 'mod' argument for models with multiple predictors."))
        end
    end
    mod isa AbstractVector && length(mod) != 1 && throw(ArgumentError("Can only specify a single variable via argument 'mod'."))
    mod isa AbstractVector && (mod = mod[1])
    (mod isa AbstractString || mod isa Number) || throw(ArgumentError("Argument 'mod' must either be a character string or a scalar."))
    if mod isa AbstractString
        mod_pos = _plot_charmatch(mod, x.coefnames)
        mod_pos == 0 && throw(ArgumentError("Could not find or uniquely identify the moderator variable specified via the 'mod' argument."))
    else
        mod_pos = round(Int, mod)
        (mod_pos < 1 || mod_pos > x.p) && throw(ArgumentError("Specified position of 'mod' variable does not exist in the model."))
    end

    yi = copy(x.yi_f); vi = copy(x.vi_f); X = copy(x.X_f); ids = copy(x.ids)
    wts = weights(x; na_action=:pass)
    k_all = _rkall(x)   # R: x$k.all (rows of the original data); vectors over them are cut to the fit (R: .getsubset)
    pch = _rsub(_plot_expand(pch, k_all, "pch"), x)
    psize_char = false
    if psize !== nothing
        if psize isa AbstractString
            psize in ("seinv", "vinv") || throw(ArgumentError("'arg' should be one of “seinv”, “vinv”"))
            psize = psize == "seinv" ? 1 ./ sqrt.(vi) : 1 ./ vi
            psize_char = true
        else
            psize = _rsub(_plot_expand(psize, k_all, "psize"), x)
        end
    end
    col = _rsub(_plot_expand(col, k_all, "col"), x)
    bg = _rsub(_plot_expand(bg, k_all, "bg"), x)
    slabv = slab === nothing ? copy(_slabs(x)) : (length(slab) == k_all ? _rsub(String[s === missing ? "NA" : _slabtext(s) for s in slab], x) : throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the original dataset ($k_all).")))

    # label: nothing, "all"/"ciout"/"piout", or a logical vector over the original data
    if label !== nothing
        if label isa AbstractString
            label in ("all", "ciout", "piout") || throw(ArgumentError("'arg' should be one of “all”, “ciout”, “piout”"))
            label == "all" && (label = _rsub(fill(true, k_all), x))
        elseif label isa Bool || (label isa AbstractVector && eltype(label) <: Bool)
            label = _rsub(_plot_expand(label, k_all, "label"), x)
        elseif label isa Number || label isa AbstractVector{<:Number}
            label = _rsub([i in round.(Int, label) for i in 1:k_all], x)
        end
    end

    has_na = isnan.(yi) .| isnan.(vi) .| vec(any(isnan.(X); dims=2))
    not_na = .!has_na
    if any(has_na)
        yi = yi[not_na]; vi = vi[not_na]; X = X[not_na, :]; slabv = slabv[not_na]; ids = ids[not_na]; wts = wts[not_na]
        pch = pch[not_na]; psize === nothing || (psize = psize[not_na]); col = col[not_na]; bg = bg[not_na]
        label isa AbstractVector && (label = label[not_na])
    end
    k = length(yi)
    xi = X[:, mod_pos]

    yi_pred = yi_ci_lb = yi_ci_ub = yi_pi_lb = yi_pi_ub = nothing
    if pred_obj !== nothing
        xs = collect(Float64, xvals)
        ci_lb = pred_obj.ci_lb; ci_ub = pred_obj.ci_ub
        if all(isnan, _pi_lb(pred_obj)) || any(isnan, _pi_lb(pred_obj))
            pi_lb = ci_lb; pi_ub = ci_ub
            pi && @warn "Object passed to 'pred' argument does not contain prediction interval information."
            pi = false
        else
            pi_lb = _pi_lb(pred_obj); pi_ub = _pi_ub(pred_obj)
        end
        predv = pred_obj.pred
        if label isa AbstractString && label in ("ciout", "piout")
            @warn "Cannot label points based on the confidence/prediction interval when passing an object to 'pred'."
            label = nothing
        end
    else
        if xvals !== nothing
            xs = collect(Float64, xvals)
            len = length(xs)
            predlim = [minimum(xs), maximum(xs)]
        else
            len = 1000
            if predlim === nothing
                range_xi = maximum(xi) - minimum(xi)
                predlim = [minimum(xi) - 0.04 * range_xi, maximum(xi) + 0.04 * range_xi]
                xs = _plot_seq(predlim[1], predlim[2], len)
            else
                length(predlim) == 2 || throw(ArgumentError("Argument 'predlim' must be of length 2."))
                xs = _plot_seq(predlim[1], predlim[2], len)
            end
        end
        cm = vec(sum(X; dims=1)) ./ size(X, 1)
        Xnew = repeat(reshape(cm, 1, :), len, 1)
        Xnew[:, mod_pos] = xs
        x.int_incl && (Xnew = Xnew[:, 2:end])
        pr = predict(x; newmods=Xnew, level=lvl)
        predv = pr.pred; ci_lb = pr.ci_lb; ci_ub = pr.ci_ub
        if any(isnan, _pi_lb(pr))
            pi_lb = ci_lb; pi_ub = ci_ub
            pi && @warn "Cannot draw prediction interval for the given model."
            pi = false
        else
            pi_lb = _pi_lb(pr); pi_ub = _pi_ub(pr)
        end
        Xnew = repeat(reshape(cm, 1, :), k, 1)
        Xnew[:, mod_pos] = xi
        x.int_incl && (Xnew = Xnew[:, 2:end])
        pr = predict(x; newmods=Xnew, level=lvl)
        yi_pred = pr.pred; yi_ci_lb = pr.ci_lb; yi_ci_ub = pr.ci_ub
        if any(isnan, _pi_lb(pr))
            yi_pi_lb = yi_ci_lb; yi_pi_ub = yi_ci_ub
            if label isa AbstractString && label == "piout"
                @warn "Cannot label points based on the prediction interval for the given model."
                label = nothing
            end
        else
            yi_pi_lb = _pi_lb(pr); yi_pi_ub = _pi_ub(pr)
        end
    end

    if transf isa Function
        if targs !== nothing && !applicable(transf, 1.0, targs)
            throw(ArgumentError("Function specified via 'transf' does not appear to have an argument for 'targs'."))
        end
        yi = _plot_nap(yi, transf, targs); predv = _plot_nap(predv, transf, targs)
        ci_lb = _plot_nap(ci_lb, transf, targs); ci_ub = _plot_nap(ci_ub, transf, targs)
        pi_lb = _plot_nap(pi_lb, transf, targs); pi_ub = _plot_nap(pi_ub, transf, targs)
        yi_pred = _plot_nap(yi_pred, transf, targs); yi_ci_lb = _plot_nap(yi_ci_lb, transf, targs); yi_ci_ub = _plot_nap(yi_ci_ub, transf, targs)
        yi_pi_lb = _plot_nap(yi_pi_lb, transf, targs); yi_pi_ub = _plot_nap(yi_pi_ub, transf, targs)
    end
    ci_lb, ci_ub = _sortpairs(ci_lb, ci_ub)
    pi_lb, pi_ub = _sortpairs(pi_lb, pi_ub)
    yi_ci_lb === nothing || ((yi_ci_lb, yi_ci_ub) = _sortpairs(yi_ci_lb, yi_ci_ub))
    yi_pi_lb === nothing || ((yi_pi_lb, yi_pi_ub) = _sortpairs(yi_pi_lb, yi_pi_ub))

    if olim !== nothing
        length(olim) == 2 || throw(ArgumentError("Argument 'olim' must be of length 2."))
        olim = sort(collect(Float64, olim))
        yi = _plot_applyolim(yi, olim); ci_lb = _plot_applyolim(ci_lb, olim); ci_ub = _plot_applyolim(ci_ub, olim)
        predv = _plot_applyolim(predv, olim); pi_lb = _plot_applyolim(pi_lb, olim); pi_ub = _plot_applyolim(pi_ub, olim)
    end

    if psize === nothing || psize_char
        wi = psize_char ? float.(psize) : sqrt.(wts)
        psize = _plot_psize(wi, plim, k)
    end

    xlab === nothing && (xlab = x.coefnames[mod_pos])
    xlab == "" && (xlab = "Moderator")
    ylab === nothing && (ylab = _setlab(x.measure, transf, atransf, 1))
    if xlim === nothing
        xlim = [minimum(xi), maximum(xi)]
    else
        length(xlim) == 2 || throw(ArgumentError("Argument 'xlim' must be of length 2."))
        xlim = collect(Float64, xlim)
    end
    if ylim === nothing
        rg(v) = [minimum(v), maximum(v)]
        ylim = pi ? rg([yi; pi_lb; pi_ub]) : ci ? rg([yi; ci_lb; ci_ub]) : rg(yi)
    else
        length(ylim) == 2 || throw(ArgumentError("Argument 'ylim' must be of length 2."))
        ylim = collect(Float64, ylim)
    end
    if at !== nothing
        ylim[1] = min(ylim[1], minimum(at)); ylim[2] = max(ylim[2], maximum(at))
    end

    plot!(r, NaN; xlab=xlab, ylab=ylab, xlim=xlim, ylim=ylim, yaxt="n")
    usr = r.usr
    if at === nothing
        at = _axticks(usr[3], usr[4])
    else
        at = collect(Float64, at)
        at = at[at.>usr[3]]; at = at[at.<usr[4]]
    end
    # R's default is digits = 2L (an integer), for which fmtx(drop0ifint = TRUE) also drops trailing zeros;
    # an explicit `digits` is treated as R's double (no dropping): drop0ifint=false
    dg = digits === nothing ? 2 : digits isa Number ? Int(digits) : Int(digits[1])
    if at_lab === nothing
        atv = atransf isa Function ? _plot_nap(at, atransf, targs) : at
        at_lab = digits === nothing ? _plot_fmtx_drop0(atv, dg) : _fmtx(atv, dg; drop0ifint=false)
    end
    axis!(r; side=2.0, at=at, labels=at_lab)

    if shade
        pi && polygon!(r, [xs; reverse(xs)], [pi_lb; reverse(pi_ub)]; border=missing, col=shadecol[2])
        ci && polygon!(r, [xs; reverse(xs)], [ci_lb; reverse(ci_ub)]; border=missing, col=shadecol[1])
    end
    if ci
        lines!(r, xs, ci_lb; col=lcol[2], lty=lty[2], lwd=lwd[2])
        lines!(r, xs, ci_ub; col=lcol[2], lty=lty[2], lwd=lwd[2])
    end
    if pi
        lines!(r, xs, pi_lb; col=lcol[3], lty=lty[3], lwd=lwd[3])
        lines!(r, xs, pi_ub; col=lcol[3], lty=lty[3], lwd=lwd[3])
    end
    grid === true && grid!(r; col=gridcol)
    abline!(r; h=refline, col=lcol[4], lty=lty[4], lwd=lwd[4])
    addpred && lines!(r, xs, predv; col=lcol[1], lty=lty[1], lwd=lwd[1])
    box!(r)

    order_vec = _plot_order_dec(psize)
    xi_o = xi[order_vec]; yi_o = yi[order_vec]; pch_o = pch[order_vec]; psize_o = psize[order_vec]
    col_o = col[order_vec]; bg_o = bg[order_vec]
    points!(r; x=xi_o, y=yi_o, pch=pch_o, col=col_o, bg=bg_o, cex=psize_o)

    offset_used = offset
    if label !== nothing
        if label isa AbstractString
            if label == "ciout"
                label = (yi .< yi_ci_lb) .| (yi .> yi_ci_ub)
            else
                label = (yi .< yi_pi_lb) .| (yi .> yi_pi_ub)
            end
            label[(xi.<predlim[1]).|(xi.>predlim[2])] .= false
        end
        yrange = ylim[2] - ylim[1]
        off = offset isa Number ? [0.0, offset / 100 * yrange, 1.0] : length(offset) == 1 ? [0.0, offset[1] / 100 * yrange, 1.0] :
              [offset[1] / 100 * yrange, offset[2] / 100 * yrange, 1.0]
        offset_used = off
        for i in findall(label)
            if yi_pred !== nothing && yi[i] > yi_pred[i]
                text!(r, xi[i], yi[i] + off[1] + off[2] * psize[i]^off[3], slabv[i]; cex=float(labsize))
            else
                text!(r, xi[i], yi[i] - off[1] - off[2] * psize[i]^off[3], slabv[i]; cex=float(labsize))
            end
        end
    else
        label = fill(false, k)
    end

    lopts = Dict{Symbol,Any}(:x => "topright", :y => nothing, :inset => 0.01, :cex => 1.0)
    if legend isa Union{NamedTuple,AbstractDict}
        for (kk, vv) in pairs(legend)
            haskey(lopts, Symbol(kk)) && (lopts[Symbol(kk)] = vv)
        end
        legend = true
    elseif legend isa AbstractString
        lopts[:x] = legend; legend = true
    else
        legend isa Bool || throw(ArgumentError("Argument 'legend' must either be logical, a string, or a list."))
    end
    if legend
        lvltxt = _pct(lvl, dg)
        same = length(unique(pch)) == 1 && length(unique(col)) == 1 && length(unique(bg)) == 1
        cx = lopts[:cex]
        mulcx(v) = Any[e === missing ? missing : e * cx for e in v]
        # first legend: the shaded keys (invisible text)
        pch_l = Any[]; col_l = Any[]; bg_l = Any[]; lty_l = Any[]; lwd_l = Any[]; tcol_l = Any[]; ltxt = String[]
        if same
            push!(pch_l, missing); push!(col_l, missing); push!(bg_l, missing); push!(lty_l, "blank"); push!(lwd_l, missing)
            push!(tcol_l, "transparent"); push!(ltxt, "Studies")
        end
        if addpred
            push!(pch_l, missing); push!(col_l, missing); push!(bg_l, missing); push!(lty_l, missing); push!(lwd_l, missing)
            push!(tcol_l, "transparent"); push!(ltxt, "Regression Line")
        end
        if ci
            push!(pch_l, 22.0); push!(col_l, lcol[2]); push!(bg_l, shadecol[1]); push!(lty_l, missing); push!(lwd_l, 1.0)
            push!(tcol_l, "transparent"); push!(ltxt, lvltxt * "% Confidence Interval")
        end
        if pi
            push!(pch_l, 22.0); push!(col_l, lcol[3]); push!(bg_l, shadecol[2]); push!(lty_l, missing); push!(lwd_l, 1.0)
            push!(tcol_l, "transparent"); push!(ltxt, lvltxt * "% Prediction Interval")
        end
        if !isempty(ltxt)
            legend!(r; x=lopts[:x], y=lopts[:y], inset=lopts[:inset], bg=_grey(0.0), pch=pch_l, col=col_l, var"pt.bg"=bg_l, lty=lty_l,
                    lwd=mulcx(lwd_l), var"text.col"=tcol_l, var"pt.cex"=1.5 * cx, var"seg.len"=3 * cx, legend=ltxt,
                    var"box.lty"="solid", cex=cx)
        end
        pch_l = Any[]; col_l = Any[]; bg_l = Any[]; lty_l = Any[]; lwd_l = Any[]; tcol_l = Any[]; ltxt = String[]
        if same
            push!(pch_l, pch[1]); push!(col_l, col[1]); push!(bg_l, bg[1]); push!(lty_l, "blank"); push!(lwd_l, 1.0)
            push!(tcol_l, "black"); push!(ltxt, "Studies")
        end
        if addpred
            push!(pch_l, missing); push!(col_l, lcol[1]); push!(bg_l, missing); push!(lty_l, lty[1]); push!(lwd_l, lwd[1])
            push!(tcol_l, "black"); push!(ltxt, "Regression Line")
        end
        if ci
            push!(pch_l, missing); push!(col_l, lcol[2]); push!(bg_l, missing); push!(lty_l, lty[2]); push!(lwd_l, lwd[2])
            push!(tcol_l, "black"); push!(ltxt, lvltxt * "% Confidence Interval")
        end
        if pi
            push!(pch_l, missing); push!(col_l, lcol[3]); push!(bg_l, missing); push!(lty_l, lty[3]); push!(lwd_l, lwd[3])
            push!(tcol_l, "black"); push!(ltxt, lvltxt * "% Prediction Interval")
        end
        if !isempty(ltxt)
            legend!(r; x=lopts[:x], y=lopts[:y], inset=lopts[:inset], bg=missing, pch=pch_l, col=col_l, var"pt.bg"=bg_l, lty=lty_l,
                    lwd=mulcx(lwd_l), var"text.col"=tcol_l, var"pt.cex"=1.5 * cx, var"seg.len"=3 * cx, legend=ltxt,
                    var"box.lty"="solid", cex=cx)
        end
    end

    fig = draw ? render_trace(r.calls; file=file) : nothing
    base = (slab=slabv, ids=ids, xi=xi, yi=yi, pch=pch, psize=psize, col=col, bg=bg, label=label, order=order_vec)
    res = yi_pred === nothing || isempty(yi_pred) ? base : merge(base, (pred=yi_pred,))
    return merge(res, (offset=offset_used, labsize=labsize, trace=r.calls, fig=fig))
end
