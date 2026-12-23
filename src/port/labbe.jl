# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, group A: labbe() (L'Abbe plot). Translated from metafor R/labbe.rma.r (5.3-4, pinned commit
# 0031b3e), Copyright (C) Wolfgang Viechtbauer. The Julia RmaUni fit does not keep R's `outdat.f` (the tables), so they are
# read again from the recorded call of the fit (ai, bi, ci, di or x1i, x2i, t1i, t2i, with data, subset, add and to);
# `tables=` is only needed for a fit made from other arguments. RmaMh and RmaPeto fits keep their tables.

# R: .setlab(measure, transf.char, atransf.char = "FALSE", gentype = 1) for the proportion measures used by labbe()
function _plot_setlab_prop(measure::AbstractString, transf)
    labs = Dict("PLN" => "Log Proportion", "PLO" => "Log Odds", "PR" => "Proportion", "PAS" => "Arcsine Transformed Proportion",
                "IRLN" => "Log Incidence Rate", "IR" => "Incidence Rate", "IRS" => "Square Root Transformed Incidence Rate")
    plain = transf === nothing
    plain && return labs[measure]
    lab = "Transformed " * labs[measure]
    transf === exp && measure == "IRLN" && (lab = "Incidence Rate")
    transf === transf_isqrt && measure == "IRS" && (lab = "Incidence Rate")
    transf === exp && measure == "PLN" && (lab = "Proportion")
    transf === exp && measure == "PLO" && (lab = "Odds")
    (transf === transf_ilogit && measure == "PLO") && (lab = "Proportion")
    (transf === transf_iarcsin && measure == "PAS") && (lab = "Proportion")
    lab
end

# R: .expand1(x, k) with a check of the length
function _plot_expand(v, k, name)
    (v isa AbstractString || !(v isa AbstractVector)) && return fill(v, k)
    length(v) == 1 && return fill(v[1], k)
    length(v) == k || throw(ArgumentError("Length of the '$name' argument ($(length(v))) does not correspond to the size of the original dataset ($k)."))
    collect(v)
end

# R: psize determination used by labbe() and regplot() (plim of length 2 or 3)
function _plot_psize(wi, plim, k)
    length(plim) < 2 && throw(ArgumentError("Argument 'plim' must be of length 2 or 3."))
    psize = fill(NaN, k)
    p1 = plim[1]; p2 = plim[2]
    na1 = p1 === nothing || p1 === missing || (p1 isa Number && isnan(p1)); na2 = p2 === nothing || p2 === missing || (p2 isa Number && isnan(p2))
    wmin = minimum(filter(!isnan, wi)); wmax = maximum(filter(!isnan, wi))
    if !na1 && !na2
        rng = wmax - wmin
        if rng <= eps(Float64)^0.5
            psize = fill(1.0, k)
        else
            psize = (wi .- wmin) ./ rng
            psize = (psize .* (p2 - p1)) .+ p1
        end
    end
    if na1 && !na2
        psize = wi ./ wmax .* p2
        length(plim) == 3 && (psize[psize.<=plim[3]] .= plim[3])
    end
    if !na1 && na2
        psize = wi ./ wmin .* p1
        length(plim) == 3 && (psize[psize.>=plim[3]] .= plim[3])
    end
    all(isnan, psize) && (psize = fill(1.0, k))
    psize
end

_plot_isnum_na(v) = v === nothing || v === missing || (v isa Number && isnan(v))

# R: x$outdat.f, x$add and x$to of an rma.uni fit. The Julia fit does not keep them, so they are read again from the
# recorded call of the fit: (ai, bi, ci, di) or (x1i, x2i, t1i, t2i), given as vectors or as column names of `data`,
# then subset as in the fit. Returns (nothing, nothing, nothing) when the fit was not made from such arguments.
function _labbe_tables_from_call(x, pt::Bool)
    c = rcall(x)
    c === nothing && return (nothing, nothing, nothing)
    cols = _fit_data(c[:data])
    getv(a) = (v = c[a]; v === nothing ? nothing : _fit_getx(v, cols, String(a)))
    num(v) = v === nothing ? nothing : Float64[ismissing(e) ? NaN : float(e) for e in v]
    local tab
    if pt
        v = (x1i=num(getv(:x1i)), x2i=num(getv(:x2i)), t1i=num(getv(:t1i)), t2i=num(getv(:t2i)))
        any(isnothing, values(v)) && return (nothing, nothing, nothing)
        tab = v
    else
        ai = num(getv(:ai)); bi = num(getv(:bi)); ci = num(getv(:ci)); di = num(getv(:di))
        n1i = num(getv(:n1i)); n2i = num(getv(:n2i))
        bi === nothing && n1i !== nothing && ai !== nothing && (bi = n1i .- ai)
        di === nothing && n2i !== nothing && ci !== nothing && (di = n2i .- ci)
        any(isnothing, (ai, bi, ci, di)) && return (nothing, nothing, nothing)
        tab = (ai=ai, bi=bi, ci=ci, di=di)
    end
    sub = c[:subset]
    if sub !== nothing
        ix = _subset_idx(_fit_getx(sub, cols, "subset"), length(first(values(tab))))
        tab = map(v -> v[ix], tab)
    end
    (tab, c[:add], c[:to])
end

"""
    labbe(x; tables, xlim, ylim, lim, xlab, ylab, flip=false, ci=false, pi=false, grid=false, legend=false,
          add, to, transf, targs, pch=21, psize, plim=(0.5, 3.5), col, bg, lty, llim,
          addyi=true, addvi=true, draw=true, file=nothing) -> NamedTuple

Translation of R's `labbe.rma()` for intercept-only `RmaUni` fits with `measure` in RR, OR, RD, AS, IRR, IRD, IRSD and for
`RmaMh` fits (OR, RR, RD, IRR, IRD). `RmaMh` and `RmaPeto` fits keep the tables (2x2 tables, or event counts and person-times
for IRR / IRD) and the `add` / `to` values they were fitted with, which are used as in R. `RmaUni` fits do not keep R's
`outdat.f`; the tables are read again from the recorded call of the fit (the `ai`, `bi`, `ci`, `di` or `x1i`, `x2i`, `t1i`,
`t2i` arguments, also as column names of `data`, with `subset`, `add` and `to`), or are passed as
`tables=(ai=, bi=, ci=, di=)` or `tables=(x1i=, x2i=, t1i=, t2i=)`; `add` / `to` default to 1/2 and "only0"
(`add` to 0 for the measures "AS" and "IRSD" of an `RmaUni` fit, as R's fit stores it).
Returns R's data frame as columns `x`, `y`, `cex`, `pch`, `col`, `bg`, `ids`, `slab` plus `trace` and `fig`.
As in R, `pi=true` raises the error `'x' and 'y' lengths differ` for an `RmaMh` fit and for an `RmaUni` fit with method
`"FE"`, `"EE"` or `"CE"` (R's `predict()` returns no prediction interval for these fits), and an `RmaPeto` fit raises the `measure` error because its measure is `"PETO"`.
"""
function labbe(x::Union{RmaUni,RmaMh,RmaPeto}; tables=nothing, xlim=nothing, ylim=nothing, lim=nothing, xlab=nothing,
               ylab=nothing, flip::Bool=false, ci=false, pi=false, grid=false, legend=false, add=nothing, to=nothing,
               transf=nothing, targs=nothing, pch=21, psize=nothing, plim=(0.5, 3.5), col=nothing, bg=nothing, lty=nothing,
               llim=nothing, addyi::Bool=true, addvi::Bool=true, slab=nothing, lwd=nothing, main=nothing, draw::Bool=true, file=nothing)
    x isa RmaUni && !x.int_only && throw(ArgumentError("L'Abbe plots can only be drawn for models without moderators."))
    measure = x.measure
    pt_measure = measure in ("IRR", "IRD", "IRSD")
    measure in ("RR", "OR", "RD", "AS", "IRR", "IRD", "IRSD") ||
        throw(ArgumentError("Argument 'measure' must have been set to one of the following: 'RR','OR','RD','AS','IRR','IRD','IRSD'."))
    # R: add = x$add, to = x$to and the tables from x$outdat.f; rma.mh / rma.peto fits keep both here
    if x isa Union{RmaMh,RmaPeto}
        tables === nothing && !isempty(x.outdat_f) && (tables = x.outdat_f)
        add === nothing && (add = x.add)
        to === nothing && (to = x.to)
    elseif tables === nothing
        tables, add_c, to_c = _labbe_tables_from_call(x, pt_measure)      # R: x$outdat.f, x$add, x$to
        add === nothing && (add = add_c)
        to === nothing && (to = to_c)
    end
    # R (rma.uni): without an 'add' in the call the fit stores add = 0 for these measures ("AS" and "IRSD" among those of labbe)
    add === nothing && (add = (x isa RmaUni && measure in ("AS", "IRSD")) ? 0 : 1 / 2)
    to === nothing && (to = "only0")
    tables === nothing && throw(ArgumentError("No information in object to compute the arm-level outcomes."))   # R's text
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

    # the tables: (ai, bi, ci, di) for the 2x2 measures, (x1i, x2i, t1i, t2i) for the person-time measures
    tn = pt_measure ? (:x1i, :x2i, :t1i, :t2i) : (:ai, :bi, :ci, :di)
    all(k -> hasproperty(tables, k), tn) ||
        throw(ArgumentError("Information needed to construct the plot is not available in the model object (pass the tables via 'tables')."))
    # R: pch, psize, col and bg have one value per row of the original data (x$k.all) and are cut to the fit
    k_all = _rkall(x)
    pch = _rsub(_plot_expand(pch, k_all, "pch"), x)
    psize === nothing || (psize = _rsub(_plot_expand(psize, k_all, "psize"), x))
    col === nothing && (col = "black")
    col = _rsub(_plot_expand(col, k_all, "col"), x)
    bg === nothing && (bg = _grey(-0.35))
    bg = _rsub(_plot_expand(bg, k_all, "bg"), x)

    dat = [copy(Float64[ismissing(e) ? NaN : float(e) for e in getproperty(tables, k)]) for k in tn]
    yi_f = x.yi_f
    length(yi_f) == length(dat[1]) || throw(ArgumentError("Length of the tables does not match the fitted model."))
    yi_isna = isnan.(yi_f)
    for d in dat
        d[yi_isna] .= NaN
    end

    pm = measure == "RR" ? "PLN" : measure == "OR" ? "PLO" : measure == "RD" ? "PR" : measure == "AS" ? "PAS" :
         measure == "IRR" ? "IRLN" : measure == "IRD" ? "IR" : "IRS"
    es(xi, mi) = with_logger(NullLogger()) do
        pt_measure ? escalc(pm; xi=xi, ti=mi, add=add, to=to, addyi=addyi, addvi=addvi, cutoff=NaN) :
                     escalc(pm; xi=xi, mi=mi, add=add, to=to, addyi=addyi, addvi=addvi, cutoff=NaN)
    end
    if pt_measure
        # R: x = (x2i, t2i) and y = (x1i, t1i), swapped by flip
        if flip
            dx = es(dat[1], dat[3]); dy = es(dat[2], dat[4])
        else
            dx = es(dat[2], dat[4]); dy = es(dat[1], dat[3])
        end
    elseif flip
        dx = es(dat[1], dat[2]); dy = es(dat[3], dat[4])
    else
        dx = es(dat[3], dat[4]); dy = es(dat[1], dat[2])
    end
    nanv(v) = Float64[ismissing(e) ? NaN : e for e in v]
    xyi = nanv(dx.yi); xvi = nanv(dx.vi); yyi = nanv(dy.yi); yvi = nanv(dy.vi)

    has_na = isnan.(xyi) .| isnan.(xvi) .| isnan.(yyi) .| isnan.(yvi)
    not_na = .!has_na
    # R: x$ids[not.na] and x$slab[not.na], with ids and slab over the rows of the fit (a study dropped by drop00 included)
    ids_all, slab_all = (x isa RmaUni || (slab === nothing && length(x.ids) == length(yi_f) == length(_slabs(x)))) ?
                        (x.ids, _slabs(x)) : _plot_ids_slab(x, slab)
    if any(has_na)
        xyi = xyi[not_na]; xvi = xvi[not_na]; yyi = yyi[not_na]; yvi = yvi[not_na]
        pch = pch[not_na]; col = col[not_na]; bg = bg[not_na]
    end
    (isempty(xyi) || isempty(yyi)) && throw(ArgumentError("No information in object to compute the arm-level outcomes."))

    vi = xvi .+ yvi
    k = length(vi)
    if psize === nothing
        psize = _plot_psize(sqrt.(1 ./ vi), plim, k)
    end

    min_yi = min(minimum(xyi), minimum(yyi)); max_yi = max(maximum(xyi), maximum(yyi)); rng_yi = max_yi - min_yi
    len = 10000
    intrcpt = x isa RmaUni ? x.beta[1] : x.beta
    if llim === nothing
        if measure == "RD" || measure == "IRD" || measure == "IRSD"
            x_vals = _plot_seq(intrcpt > 0 ? 0.0 : -intrcpt, intrcpt > 0 ? 1 - intrcpt : 1.0, len)
        elseif measure == "RR" || measure == "IRR"
            x_vals = _plot_seq(min_yi - rng_yi, intrcpt > 0 ? -intrcpt : 0.0, len)
        elseif measure == "OR"
            x_vals = _plot_seq(min_yi - rng_yi, max_yi + rng_yi, len)
        else # AS
            x_vals = _plot_seq(intrcpt > 0 ? 0.0 : -intrcpt, intrcpt > 0 ? asin(sqrt(1.0)) - intrcpt : asin(sqrt(1.0)), len)
        end
    else
        length(llim) == 2 || throw(ArgumentError("Argument 'llim' must be of length 2."))
        x_vals = _plot_seq(llim[1], llim[2], len)
    end
    y_vals = intrcpt .+ 1 .* x_vals

    ci_lb_v = ci_ub_v = pi_lb_v = pi_ub_v = nothing
    if ci || pi
        if x isa RmaUni
            # R: predict() of an rma.uni fit with method FE / EE / CE has no pi.lb / pi.ub (NULL), so polygon() fails
            pi && x.method in ("FE", "EE", "CE") && throw(ArgumentError("'x' and 'y' lengths differ"))
            pr = predict(x)
            c_lb, c_ub, p_lb, p_ub = pr.ci_lb[1], pr.ci_ub[1], _pi_lb(pr)[1], _pi_ub(pr)[1]
        else
            # R: predict() of an rma.mh / rma.peto fit has no pi.lb / pi.ub (NULL), so the polygon call fails
            pi && throw(ArgumentError("'x' and 'y' lengths differ"))
            c_lb, c_ub, p_lb, p_ub = x.ci_lb, x.ci_ub, x.ci_lb, x.ci_ub
        end
        ci_lb_v = c_lb .+ 1 .* x_vals; ci_ub_v = c_ub .+ 1 .* x_vals
        pi_lb_v = p_lb .+ 1 .* x_vals; pi_ub_v = p_ub .+ 1 .* x_vals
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
    # study without an outcome (R does not cut psize there, POSSIBLE-R-ISSUES.md)
    length(psize) == k || throw(ArgumentError("replacement has $(length(psize)) rows, data has $k"))
    ord = _plot_order_dec(psize)
    xo = xyi[ord]; yo = yyi[ord]; pch_o = pch[ord]; col_o = col[ord]; bg_o = bg[ord]; psize_o = psize[ord]

    xlab === nothing && (xlab = _plot_setlab_prop(pm, transf) * " (Group 1)")
    ylab === nothing && (ylab = _plot_setlab_prop(pm, transf) * " (Group 2)")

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

    ids = ids_all[not_na]; slabv = slab_all[not_na]
    fig = draw ? render_trace(r.calls; file=file) : nothing
    return (x=xyi, y=yyi, cex=psize, pch=pch, col=col, bg=bg, ids=ids, slab=slabv, trace=r.calls, fig=fig)
end

# R: labbe.rma() stops for objects of class "rma.mv" with .chkclass()'s text
labbe(x::RmaMv, args...; kwargs...) = throw(ArgumentError("Method not available for objects of class \"rma.mv\"."))
