# SPDX-License-Identifier: GPL-2.0-only
#
# Plot methods for rma.glmm fits (RmaGlmm), following metafor 5.3-4:
#   * forest.rma() and regplot.rma() accept any "rma" object. The drawing code is the one written for rma.uni
#     (forest_trace.jl, regplot.jl); `_PlotFitView` (forest_regplot_mv_selmodel.jl) hands it the fields of the fit and
#     the equal point weights that R falls back on, because weights() has no method for rma.glmm. 'showweights = TRUE'
#     stops, as in R.
#   * labbe.rma() for rma.glmm uses the 2x2 tables (OR) or the event counts and person-times (IRR) that the fit keeps
#     (R: x$outdat.f). It is a translation of labbe.rma() restricted to the two measures rma.glmm() can have.
#   * baujat.rma() is not available for rma.glmm ("Method not available"); funnel and radial are in
#     funnel_trace.jl and radial.jl.
# Original R code Copyright (C) Wolfgang Viechtbauer (GPL (>= 2)); this file is distributed with the package under GPL-2.0-only.
# Must be included after forest_regplot_mv_selmodel.jl, rma_glmm.jl, glmm_methods.jl, labbe.jl, baujat.jl,
# forest_trace.jl and regplot.jl.

# R: weights(x) fails for rma.glmm and forest.rma() / regplot.rma() then use rep(1, k)
weights(v::_PlotFitView{RmaGlmm}; kwargs...) = ones(getfield(v, :fit).k_f)

_plot_fit_view(x::RmaGlmm; kw...) = _PlotFitView(x, collect(Float64, x.vi_f), Bool(x.slab_null), nothing)

# R: forest.rma(x) when 'x' is an rma.glmm object
"""
    forest_trace(x::RmaGlmm; showweights=false, kwargs...)

Forest plot of an `rma_glmm` fit, as R's `forest.rma()`; the arguments and the returned value are those of the `RmaUni`
method. The summary polygon, prediction interval and fitted values come from `predict()` of the fit, and all points are
drawn with the same size, as R does because `weights()` is not available for these fits. `showweights = true` is an
error, as in R.
"""
function forest_trace(x::RmaGlmm; showweights=false, kwargs...)
    showweights === false || throw(ArgumentError("Option 'showweights=TRUE' not possible for 'rma.glmm' objects."))
    forest_trace(_plot_fit_view(x); kwargs...)
end

forest(x::RmaGlmm; draw::Bool=true, kwargs...) = forest_trace(x; draw=draw, kwargs...)

# R: regplot.rma(x) when 'x' is an rma.glmm object
"""
    regplot(x::RmaGlmm; kwargs...)

Scatter plot with the fitted line of a meta-regression fitted with `rma_glmm`, as R's `regplot.rma()`; the arguments and
the returned value are those of the `RmaUni` method. The fitted line, its confidence band and the prediction interval
come from `predict()` of the fit; all points have the same size unless `psize` is given.
"""
regplot(x::RmaGlmm; kwargs...) = regplot(_plot_fit_view(x); kwargs...)

# R: baujat.rma() has notav = c("rma.glmm", "rma.mv", "robust.rma", ...)
"""
    baujat(x::RmaGlmm; kwargs...)

Not available for `rma_glmm` fits, as in R: throws an `ArgumentError` with R's message.
"""
baujat(x::RmaGlmm; kwargs...) = _glmm_nomethod_err()

# R: .setlab(measure, transf.char, "FALSE", gentype = 1) for the arm-level outcomes labbe() plots for rma.glmm fits
function _glmm_labbe_lab(pm::AbstractString, transf)
    pm == "PLO" && return _plot_setlab_prop(pm, transf)
    plain = transf === nothing
    plain && return "Log Incidence Rate"
    lab = "Transformed Log Incidence Rate"
    transf === exp && (lab = "Incidence Rate")
    lab
end

"""
    labbe(x::RmaGlmm; xlim, ylim, lim, xlab, ylab, flip=false, ci=false, pi=false, grid=false, legend=false, add, to,
          transf, targs, pch=21, psize, plim=(0.5, 3.5), col, bg, lty, llim, addyi=true, addvi=true, draw=true,
          file=nothing) -> NamedTuple

L'Abbe plot of an intercept-only `rma_glmm` fit (measure OR or IRR), as R's `labbe.rma()`. The 2x2 tables (OR) or event
counts and person-times (IRR) are the ones the fit keeps for the rows it used; `add` and `to` default to the values the model was fitted with.
Studies with a missing outcome in the fit (for example double-zero studies dropped by the fit) are left out, as in R.
The returned value has R's data frame as columns `x`, `y`, `cex`, `pch`, `col`, `bg`, `ids`, `slab`, plus `trace` and
`fig`. `pi = true` draws the prediction interval of the fit.
"""
function labbe(x::RmaGlmm; xlim=nothing, ylim=nothing, lim=nothing, xlab=nothing, ylab=nothing, flip::Bool=false,
               ci=false, pi=false, grid=false, legend=false, add=nothing, to=nothing, transf=nothing, targs=nothing,
               pch=21, psize=nothing, plim=(0.5, 3.5), col=nothing, bg=nothing, lty=nothing, llim=nothing,
               addyi::Bool=true, addvi::Bool=true, lwd=nothing, main=nothing, draw::Bool=true, file=nothing)
    x.int_only || throw(ArgumentError("L'Abbe plots can only be drawn for models without moderators."))
    measure = x.measure
    measure in ("OR", "IRR") ||
        throw(ArgumentError("Argument 'measure' must have been set to one of the following: 'RR','OR','RD','AS','IRR','IRD','IRSD'."))
    tab = x.outdat
    tab === nothing && throw(ArgumentError("Information needed to construct the plot is not available in the model object."))
    add === nothing && (add = x.add === nothing ? 1 / 2 : x.add)
    to === nothing && (to = x.to === nothing ? "only0" : x.to)
    length(add) == 2 && (add = add[1])
    length(to) == 2 && (to = to[1])
    (to isa AbstractString && to in ("all", "only0", "if0all", "none")) || throw(ArgumentError("Unknown 'to' argument specified."))
    r = Recorder()
    lty === nothing ? (lty = ["solid", "dashed"]) : (lty isa AbstractVector ? (length(lty) == 1 && (lty = [lty[1], lty[1]])) : (lty = [lty, lty]))

    cicol = _grey(-0.15); picol = _grey(-0.05)
    ci isa AbstractString && (cicol = ci; ci = true)
    pi isa AbstractString && (picol = pi; pi = true)
    gridcol = _grey(-0.2)
    grid isa AbstractString && (gridcol = grid; grid = true)

    k_f = length(x.yi_f)
    # R: pch, psize, col and bg have one value per row of the original data (x$k.all) and are cut to the rows of the
    # fit (.getsubset(..., x$subset))
    k_all = _rkall(x)
    pch = _rsub(_plot_expand(pch, k_all, "pch"), x)
    psize === nothing || (psize = _rsub(_plot_expand(psize, k_all, "psize"), x))
    col === nothing && (col = "black")
    col = _rsub(_plot_expand(col, k_all, "col"), x)
    bg === nothing && (bg = _grey(-0.35))
    bg = _rsub(_plot_expand(bg, k_all, "bg"), x)

    yi_isna = isnan.(x.yi_f)
    # the fit keeps the cells of the rows used (R's x$outdat); R's x$outdat.f has all k.f rows, with NA where the
    # outcome is missing, which is the same table once the rows used are put back in place
    function cells(nm)
        v = float.(tab[nm])
        if length(v) != k_f
            length(v) == count(x.not_na) || throw(ArgumentError("Length of the tables does not match the fitted model."))
            full = fill(NaN, k_f); full[x.not_na] = v; v = full
        end
        v = copy(v); v[yi_isna] .= NaN; v
    end
    pm = measure == "OR" ? "PLO" : "IRLN"
    es(; kw...) = with_logger(NullLogger()) do
        escalc(pm; add=add, to=to, addyi=addyi, addvi=addvi, cutoff=NaN, kw...)
    end
    if measure == "OR"
        a, b, c, d = cells(:ai), cells(:bi), cells(:ci), cells(:di)
        dx, dy = flip ? (es(xi=a, mi=b), es(xi=c, mi=d)) : (es(xi=c, mi=d), es(xi=a, mi=b))
    else
        x1, x2, t1, t2 = cells(:x1i), cells(:x2i), cells(:t1i), cells(:t2i)
        dx, dy = flip ? (es(xi=x1, ti=t1), es(xi=x2, ti=t2)) : (es(xi=x2, ti=t2), es(xi=x1, ti=t1))
    end
    nanv(v) = Float64[ismissing(e) ? NaN : e for e in v]
    xyi = nanv(dx.yi); xvi = nanv(dx.vi); yyi = nanv(dy.yi); yvi = nanv(dy.vi)

    has_na = isnan.(xyi) .| isnan.(xvi) .| isnan.(yyi) .| isnan.(yvi)
    not_na = .!has_na
    if any(has_na)
        xyi = xyi[not_na]; xvi = xvi[not_na]; yyi = yyi[not_na]; yvi = yvi[not_na]
        pch = pch[not_na]; col = col[not_na]; bg = bg[not_na]
        # R: `if (is.null(psize)) psize <- psize[not.na]` (sic): a given psize keeps its length (POSSIBLE-R-ISSUES.md)
    end
    (isempty(xyi) || isempty(yyi)) && throw(ArgumentError("No information in object to compute the arm-level outcomes."))

    vi = xvi .+ yvi
    k = length(vi)
    psize === nothing && (psize = _plot_psize(sqrt.(1 ./ vi), plim, k))

    min_yi = min(minimum(xyi), minimum(yyi)); max_yi = max(maximum(xyi), maximum(yyi)); rng_yi = max_yi - min_yi
    len = 10000
    intrcpt = x.beta[1]
    if llim === nothing
        if measure == "OR"
            x_vals = _plot_seq(min_yi - rng_yi, max_yi + rng_yi, len)
        else # IRR
            x_vals = _plot_seq(min_yi - rng_yi, intrcpt > 0 ? -intrcpt : 0.0, len)
        end
    else
        length(llim) == 2 || throw(ArgumentError("Argument 'llim' must be of length 2."))
        x_vals = _plot_seq(llim[1], llim[2], len)
    end
    y_vals = intrcpt .+ 1 .* x_vals

    ci_lb_v = ci_ub_v = pi_lb_v = pi_ub_v = nothing
    if ci || pi
        pr = predict(x)
        # R: predict() of a FE fit has no pi.lb / pi.ub (NULL), so polygon() fails
        pi && _pred_nopi(pr) && throw(ArgumentError("'x' and 'y' lengths differ"))
        ci_lb_v = pr.ci_lb[1] .+ 1 .* x_vals; ci_ub_v = pr.ci_ub[1] .+ 1 .* x_vals
        pi_lb_v = _pi_lb(pr)[1] .+ 1 .* x_vals; pi_ub_v = _pi_ub(pr)[1] .+ 1 .* x_vals
    end

    if transf isa Function
        if targs !== nothing && !applicable(transf, 1.0, targs)
            throw(ArgumentError("Function specified via 'transf' does not appear to have an argument for 'targs'."))
        end
        tf(v) = v === nothing ? nothing : _plot_apply_transf(transf, v, targs)
        xyi = tf(xyi); yyi = tf(yyi); x_vals = tf(x_vals); y_vals = tf(y_vals)
        ci_lb_v = tf(ci_lb_v); ci_ub_v = tf(ci_ub_v); pi_lb_v = tf(pi_lb_v); pi_ub_v = tf(pi_ub_v)
    end

    min_yi = min(minimum(xyi), minimum(yyi)); max_yi = max(maximum(xyi), maximum(yyi))
    if lim === nothing
        xlim === nothing && (xlim = [min_yi, max_yi])
        ylim === nothing && (ylim = [min_yi, max_yi])
    else
        xlim = collect(Float64, lim); ylim = collect(Float64, lim)
    end

    # R: dat.x$yi.o <- dat.x$yi[order(psize, decreasing=TRUE)] stops when a given psize still has a value for a
    # study without an outcome
    length(psize) == k || throw(ArgumentError("replacement has $(length(psize)) rows, data has $k"))
    ord = _plot_order_dec(psize)
    xo = xyi[ord]; yo = yyi[ord]; pch_o = pch[ord]; col_o = col[ord]; bg_o = bg[ord]; psize_o = psize[ord]

    xlab === nothing && (xlab = _glmm_labbe_lab(pm, transf) * " (Group 1)")
    ylab === nothing && (ylab = _glmm_labbe_lab(pm, transf) * " (Group 2)")

    # R: lwd and main are among the '...' that labbe.rma() passes on to plot(), polygon(), box(), segments(), lines() and points()
    ex = (; (k => v for (k, v) in pairs((lwd=lwd, main=main)) if v !== nothing)...)
    plot!(r, NaN, NaN; xlim=xlim, ylim=ylim, xlab=xlab, ylab=ylab, ex...)
    pi && polygon!(r, [x_vals; reverse(x_vals)], [pi_lb_v; reverse(pi_ub_v)]; col=picol, border=missing, ex...)
    ci && polygon!(r, [x_vals; reverse(x_vals)], [ci_lb_v; reverse(ci_ub_v)]; col=cicol, border=missing, ex...)
    if grid === true
        grid!(r; col=gridcol)
        box!(r; ex...)
    end
    segments!(r, minimum(x_vals), minimum(x_vals), maximum(x_vals), maximum(x_vals); lty=lty[1], ex...)
    lines!(r, x_vals, y_vals; lty=lty[2], ex...)
    points!(r; x=xo, y=yo, cex=psize_o, pch=pch_o, col=col_o, bg=bg_o, ex...)

    lopts = Dict{Symbol,Any}(:x => intrcpt > 0 ? "bottomright" : "topleft", :y => nothing, :inset => 0.01, :cex => 1.0, :pt_cex => 2.5)
    if legend isa Union{NamedTuple,AbstractDict}
        for (kk, vv) in pairs(legend)
            kk = Symbol(replace(string(kk), "." => "_"))
            haskey(lopts, kk) && (lopts[kk] = vv)
        end
        haskey(legend, :cex) && !haskey(legend, :pt_cex) && (lopts[:pt_cex] = lopts[:pt_cex] * lopts[:cex])
        legend = true
    elseif legend isa AbstractString
        lopts[:x] = legend; legend = true
    else
        legend isa Bool || throw(ArgumentError("Argument 'legend' must either be logical, a string, or a list."))
    end
    if legend
        lvl = _pct(x.level, 2)
        ltxt = ["Reference Line of No Effect", "Line for the Estimated Effect", lvl * "% Confidence Interval", lvl * "% Prediction Interval"]
        lpch = Any[missing, missing, 22.0, 22.0]
        llty = all(l -> l isa Number, lty) ? Any[lty[1], lty[2], 0.0, 0.0] : Any[lty[1], lty[2], "blank", "blank"]
        lptbg = Any[missing, missing, cicol, picol]
        sel = [lty[1] != "blank" && lty[1] != 0, lty[2] != "blank" && lty[2] != 0, ci === true, pi === true]
        if any(sel)
            legend!(r; x=lopts[:x], y=lopts[:y], inset=lopts[:inset], bg=_grey(0.0), pch=lpch[sel], var"pt.cex"=lopts[:pt_cex],
                    var"pt.lwd"=0.0, var"pt.bg"=lptbg[sel], lty=llty[sel], legend=ltxt[sel], cex=lopts[:cex])
        end
    end

    ids = x.ids[not_na]; slabv = _slabs(x)[not_na]
    fig = draw ? render_trace(r.calls; file=file) : nothing
    return (x=xyi, y=yyi, cex=psize, pch=pch, col=col, bg=bg, ids=ids, slab=slabv, trace=r.calls, fig=fig)
end
