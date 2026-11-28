# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W3 (plots), group A: labbe() (L'Abbe plot). Ported from metafor R/labbe.rma.r (5.3-4, pinned commit
# 0031b3e), Copyright (C) Wolfgang Viechtbauer. The Julia fit objects (RmaUni, RmaMh) do not keep R's `outdat.f`
# (the 2x2 tables), so the tables are passed again via `ai`, `bi`, `ci`, `di`.

# R: .setlab(measure, transf.char, atransf.char = "FALSE", gentype = 1) for the proportion measures used by labbe()
function _w3_setlab_prop(measure::AbstractString, transf)
    plain = transf === nothing
    plain && return Dict("PLN" => "Log Proportion", "PLO" => "Log Odds", "PR" => "Proportion",
                         "PAS" => "Arcsine Transformed Proportion")[measure]
    lab = "Observed Outcome"
    lab = "Transformed " * Dict("PLN" => "Log Proportion", "PLO" => "Log Odds", "PR" => "Proportion",
                                "PAS" => "Arcsine Transformed Proportion")[measure]
    transf === exp && measure == "PLN" && (lab = "Proportion")
    transf === exp && measure == "PLO" && (lab = "Odds")
    (transf === transf_ilogit && measure == "PLO") && (lab = "Proportion")
    (transf === transf_iarcsin && measure == "PAS") && (lab = "Proportion")
    lab
end

# R: .expand1(x, k) with a check of the length
function _w3_expand(v, k, name)
    (v isa AbstractString || !(v isa AbstractVector)) && return fill(v, k)
    length(v) == 1 && return fill(v[1], k)
    length(v) == k || throw(ArgumentError("Length of the '$name' argument ($(length(v))) does not correspond to the size of the original dataset ($k)."))
    collect(v)
end

# R: psize determination used by labbe() and regplot() (plim of length 2 or 3)
function _w3_psize(wi, plim, k)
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

# R: .getsubset() is not needed here (the Julia fits keep no `subset`); k_all is the length of the tables
_w3_isnum_na(v) = v === nothing || v === missing || (v isa Number && isnan(v))

"""
    labbe(x; tables, xlim, ylim, lim, xlab, ylab, flip=false, ci=false, pi=false, grid=false, legend=false,
          add=1/2, to="only0", transf, targs, pch=21, psize, plim=(0.5, 3.5), col, bg, lty, llim,
          addyi=true, addvi=true, draw=true, file=nothing) -> NamedTuple

Port of R's `labbe.rma()` for intercept-only `RmaUni` fits with `measure` in RR, OR, RD, AS and for `RmaMh`
fits. The Julia fit objects do not keep R's `outdat.f` (the 2x2 tables), so they are passed again as
`tables=(ai=, bi=, ci=, di=)`; `add` and `to` are the values used when the model was fitted (R reads them from
the object). Returns R's data frame as columns `x`, `y`, `cex`, `pch`, `col`, `bg`, `ids`, `slab` plus `trace`
and `fig`. Not ported: the person-time measures IRR, IRD, IRSD; `pi=true` for `RmaMh`.
"""
function labbe(x::Union{RmaUni,RmaMh,RmaPeto}; tables=nothing, xlim=nothing, ylim=nothing, lim=nothing, xlab=nothing,
               ylab=nothing, flip::Bool=false, ci=false, pi=false, grid=false, legend=false, add=1 / 2, to="only0",
               transf=nothing, targs=nothing, pch=21, psize=nothing, plim=(0.5, 3.5), col=nothing, bg=nothing, lty=nothing,
               llim=nothing, addyi::Bool=true, addvi::Bool=true, slab=nothing, draw::Bool=true, file=nothing)
    x isa RmaUni && !x.int_only && throw(ArgumentError("L'Abbe plots can only be drawn for models without moderators."))
    measure = x.measure
    measure in ("IRR", "IRD", "IRSD") && throw(NotImplementedInPort("labbe() for the person-time measures is not ported."))
    measure in ("RR", "OR", "RD", "AS") ||
        throw(ArgumentError("Argument 'measure' must have been set to one of the following: 'RR','OR','RD','AS','IRR','IRD','IRSD'."))
    tables === nothing && throw(ArgumentError("Information needed to construct the plot is not available in the model object (pass the 2x2 tables via 'tables')."))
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

    k_all = length(tables.ai)
    pch = _w3_expand(pch, k_all, "pch")
    psize === nothing || (psize = _w3_expand(psize, k_all, "psize"))
    col === nothing && (col = "black")
    col = _w3_expand(col, k_all, "col")
    bg === nothing && (bg = _grey(-0.35))
    bg = _w3_expand(bg, k_all, "bg")

    dat_ai = copy(float.(tables.ai)); dat_bi = copy(float.(tables.bi)); dat_ci = copy(float.(tables.ci)); dat_di = copy(float.(tables.di))
    yi_f = x isa RmaUni ? x.yi_f : x.yi
    length(yi_f) == k_all || throw(ArgumentError("Length of the tables does not match the fitted model."))
    yi_isna = isnan.(yi_f)
    dat_ai[yi_isna] .= NaN; dat_bi[yi_isna] .= NaN; dat_ci[yi_isna] .= NaN; dat_di[yi_isna] .= NaN

    pm = measure == "RR" ? "PLN" : measure == "OR" ? "PLO" : measure == "RD" ? "PR" : "PAS"
    es(xi, mi) = with_logger(NullLogger()) do
        escalc(pm; xi=xi, mi=mi, add=add, to=to, addyi=addyi, addvi=addvi, cutoff=NaN)
    end
    if flip
        dx = es(dat_ai, dat_bi); dy = es(dat_ci, dat_di)
    else
        dx = es(dat_ci, dat_di); dy = es(dat_ai, dat_bi)
    end
    nanv(v) = Float64[ismissing(e) ? NaN : e for e in v]
    xyi = nanv(dx.yi); xvi = nanv(dx.vi); yyi = nanv(dy.yi); yvi = nanv(dy.vi)

    has_na = isnan.(xyi) .| isnan.(xvi) .| isnan.(yyi) .| isnan.(yvi)
    not_na = .!has_na
    ids_all, slab_all = x isa RmaUni ? (x.ids, x.slab) : _w3_ids_slab(x, slab)
    if any(has_na)
        xyi = xyi[not_na]; xvi = xvi[not_na]; yyi = yyi[not_na]; yvi = yvi[not_na]
        pch = pch[not_na]; col = col[not_na]; bg = bg[not_na]
    end
    (isempty(xyi) || isempty(yyi)) && throw(ArgumentError("No information in object to compute the arm-level outcomes."))

    vi = xvi .+ yvi
    k = length(vi)
    if psize === nothing
        psize = _w3_psize(sqrt.(1 ./ vi), plim, k)
    end

    min_yi = min(minimum(xyi), minimum(yyi)); max_yi = max(maximum(xyi), maximum(yyi)); rng_yi = max_yi - min_yi
    len = 10000
    intrcpt = x isa RmaUni ? x.beta[1] : x.beta
    if llim === nothing
        if measure == "RD"
            x_vals = _w3_seq(intrcpt > 0 ? 0.0 : -intrcpt, intrcpt > 0 ? 1 - intrcpt : 1.0, len)
        elseif measure == "RR"
            x_vals = _w3_seq(min_yi - rng_yi, intrcpt > 0 ? -intrcpt : 0.0, len)
        elseif measure == "OR"
            x_vals = _w3_seq(min_yi - rng_yi, max_yi + rng_yi, len)
        else # AS
            x_vals = _w3_seq(intrcpt > 0 ? 0.0 : -intrcpt, intrcpt > 0 ? asin(sqrt(1.0)) - intrcpt : asin(sqrt(1.0)), len)
        end
    else
        length(llim) == 2 || throw(ArgumentError("Argument 'llim' must be of length 2."))
        x_vals = _w3_seq(llim[1], llim[2], len)
    end
    y_vals = intrcpt .+ 1 .* x_vals

    ci_lb_v = ci_ub_v = pi_lb_v = pi_ub_v = nothing
    if ci || pi
        if x isa RmaUni
            pr = predict(x)
            c_lb, c_ub, p_lb, p_ub = pr.ci_lb[1], pr.ci_ub[1], pr.pi_lb[1], pr.pi_ub[1]
        else
            pi && throw(NotImplementedInPort("pi=true for rma.mh / rma.peto objects is not ported."))
            c_lb, c_ub, p_lb, p_ub = x.ci_lb, x.ci_ub, x.ci_lb, x.ci_ub
        end
        ci_lb_v = c_lb .+ 1 .* x_vals; ci_ub_v = c_ub .+ 1 .* x_vals
        pi_lb_v = p_lb .+ 1 .* x_vals; pi_ub_v = p_ub .+ 1 .* x_vals
    end

    if transf isa Function
        if targs !== nothing && !applicable(transf, 1.0, targs)
            throw(ArgumentError("Function specified via 'transf' does not appear to have an argument for 'targs'."))
        end
        tf(v) = v === nothing ? nothing : _w3_apply_transf(transf, v, targs)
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

    ord = _w3_order_dec(psize)
    xo = xyi[ord]; yo = yyi[ord]; pch_o = pch[ord]; col_o = col[ord]; bg_o = bg[ord]; psize_o = psize[ord]

    xlab === nothing && (xlab = _w3_setlab_prop(pm, transf) * " (Group 1)")
    ylab === nothing && (ylab = _w3_setlab_prop(pm, transf) * " (Group 2)")

    plot!(r, NaN, NaN; xlim=xlim, ylim=ylim, xlab=xlab, ylab=ylab)
    pi && polygon!(r, [x_vals; reverse(x_vals)], [pi_lb_v; reverse(pi_ub_v)]; col=picol, border=missing)
    ci && polygon!(r, [x_vals; reverse(x_vals)], [ci_lb_v; reverse(ci_ub_v)]; col=cicol, border=missing)
    if grid === true
        grid!(r; col=gridcol)
        box!(r)
    end
    segments!(r, minimum(x_vals), minimum(x_vals), maximum(x_vals), maximum(x_vals); lty=lty[1])
    lines!(r, x_vals, y_vals; lty=lty[2])
    points!(r; x=xo, y=yo, cex=psize_o, pch=pch_o, col=col_o, bg=bg_o)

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
