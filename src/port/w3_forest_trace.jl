# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W3 (plots), round 2: forest() of rma objects and addpoly(), recording R's graphics calls (w3_trace.jl).
# Ported from metafor R/forest.rma.r, addpoly.r, addpoly.rma.r, addpoly.predict.rma.r, addpoly.default.r and
# forest.cumul.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# Everything is computed as R does; the graphics calls are recorded in R's order (`forest_trace`, `addpoly_*`,
# `forest_cumul_trace`) and can be replayed by `render_trace` (w3_render.jl).
#
# Not ported (raise NotImplementedInPort): forest of rma.mv / rma.ls / rma.glmm / selmodel objects, `preddist`,
# `predstyle = "shade"|"dist"` inside forest(), `showweights`, character `order`s other than the listed ones.
# Deviations (documented in PROVENANCE-W3-B.md): `cex` of forest() is derived with an approximation of R's
# `strheight("O")` (device metrics are not available); it is 1 (times `par("cex")`) for every case in the oracle.

# R's .metafor environment: forest() stores what addpoly() reads back
using Distributions: TDist

const _W3_FOREST_ENV = Ref{Union{Nothing,Dict{Symbol,Any}}}(nothing)
_w3_env(name::Symbol, default=nothing) = (e = _W3_FOREST_ENV[]; e === nothing ? default : get(e, name, default))

const _W3_POLYLEN = 10000

# sapply(v, f[, targs]) with NA kept
_w3_sapply(f, v, targs=nothing) = Float64[isnan(e) ? NaN : float(targs === nothing ? f(e) : f(e, targs)) for e in v]

# R: pmin/pmax ordering of an interval (.psort)
function _w3_psort(lo::AbstractVector, hi::AbstractVector)
    l = copy(Float64.(lo)); h = copy(Float64.(hi))
    for i in eachindex(l)
        (isnan(l[i]) || isnan(h[i])) && continue
        if l[i] > h[i]
            l[i], h[i] = h[i], l[i]
        end
    end
    l, h
end

# R: .applyolim
_w3_applyolim(v::AbstractVector, olim) = [isnan(e) ? e : clamp(e, olim[1], olim[2]) for e in v]

# R: .expand1 for colour-like values: a scalar is recycled, a vector is kept as is
_w3_cexp(v, n::Integer) = !(v isa AbstractVector) ? fill(v, n) : length(v) == 1 ? fill(v[1], n) : collect(v)

# R: .expand1(x, n)
function _w3_expand1(v, n::Integer, name="argument")
    (v isa AbstractString || !(v isa AbstractVector)) && return fill(v, n)
    length(v) == 1 && return fill(v[1], n)
    length(v) == n || throw(ArgumentError("Length of the '$name' argument ($(length(v))) does not correspond to the size of the original dataset ($n)."))
    collect(v)
end

# Approximation of `cex.adj <- ifelse(k * lheight > height * 0.8, height/(1.25 * k * lheight), 1)` with
# lheight = strheight("O") on the 7 x 7 inch device (12 pt font, "O" is about 0.72 em high)
function _w3_cexadj(k::Integer, height::Real; par_cex::Real=1.0, mfrow=(1, 1), mar=(5.1, 1.1, 3.1, 1.1))
    fig_h = 7.0 / mfrow[1]
    plot_h = fig_h - (mar[1] + mar[3]) * 0.2 * par_cex
    lheight = (0.72 * 12 * par_cex / 72) / plot_h * height
    k * lheight > height * 0.8 ? height / (1.25 * k * lheight) : 1.0
end

# R: the "diamond" polygon of forest() / addpoly(): xs, ys of the summary estimate polygon (points outside alim dropped)
function _w3_diamond(lb, b, ub, row, polheight, alim)
    pl = _W3_POLYLEN
    xs = vcat(_w3_seq(lb, b, pl), _w3_seq(b, ub, pl), _w3_seq(ub, b, pl), _w3_seq(b, lb, pl))
    poladds = [i * (polheight / (pl - 1)) for i in 0:pl-1]
    ys = vcat(row .+ poladds, row + polheight .- poladds, row .- poladds, row - polheight .+ poladds)
    sel = (xs .> alim[1]) .& (xs .< alim[2])
    xs[sel], ys[sel]
end

_w3_arrow_xy(side::Symbol, alim, arrowwidth, y, arrowheight) = side == :l ?
    ([alim[1], alim[1] + arrowwidth, alim[1] + arrowwidth, alim[1]], [y, y + arrowheight, y - arrowheight, y]) :
    ([alim[2], alim[2] - arrowwidth, alim[2] - arrowwidth, alim[2]], [y, y + arrowheight, y - arrowheight, y])

# R: .chkddd-like annosym handling
function _w3_annosym(a)
    a === nothing && return [" [", ", ", "]", "-", " "]
    a = collect(String, a)
    length(a) == 3 && (a = vcat(a, ["-", " "]))
    length(a) == 4 && (a = vcat(a, [" "]))
    length(a) == 5 || throw(ArgumentError("Argument 'annosym' must be a vector of length 3 (or 4 or 5)."))
    a
end

# digits: a single value, or a vector; R: digits[[1]] annotations, digits[[2]] axis labels, digits[[3]] weights.
# An Integer element mimics R's `2L` (trailing zeros of axis labels are dropped), a Float64 mimics `2`.
function _w3_digits3(d)
    dv = d isa AbstractVector ? collect(Any, d) : Any[d]
    length(dv) == 1 && (dv = Any[dv[1], dv[1], dv[1]])
    length(dv) == 2 && (dv = Any[dv[1], dv[2], dv[1]])
    dv
end

# R: annotation text of forest()/addpoly(): fmtx per column, formatC(width), paste0 of the pieces
function _w3_annotext(cols::Vector{Vector{Float64}}, digits1::Integer, width, annosym)
    f = [w3_fmtx(c, digits1) for c in cols]
    w = width === nothing ? [maximum(length.(c)) for c in f] : (width isa AbstractVector ? collect(Int, width) : fill(Int(width), length(cols)))
    length(w) == length(cols) || throw(ArgumentError("Length of the 'width' argument ($(length(w))) does not match the number of annotation columns ($(length(cols)))."))
    n = length(f[1])
    out = String[]
    for i in 1:n
        s = lpad(f[1][i], w[1]) * annosym[1] * lpad(f[2][i], w[2]) * annosym[2] * lpad(f[3][i], w[3]) * annosym[3]
        push!(out, s)
    end
    out, w
end

"""
    forest_trace(x; rec=nothing, par_cex=1.0, mfrow=(1,1), annotate=true, addfit=true, addpred=false, predstyle="line",
                 header=true, xlim, alim, olim, ylim, at, steps=5, level, refline=0, digits=2, width, xlab, slab, mlab,
                 ilab, ilab_lab, ilab_xpos, ilab_pos, order, transf, atransf, targs, rows, efac=1, pch=15, psize,
                 plim=(0.5,1.5), colout, colci, col, border, shade, colshade, lty, cex, cex_lab, cex_axis,
                 top=3, rowadj, textpos, annosym, xlabadj, xlabfont=1, at_lab) -> NamedTuple

Port of R's `forest.rma()` for `RmaUni`, `RmaMh` and `RmaPeto` fits, recording the graphics calls in R's order into
`rec` (a [`Recorder`](@ref); a new one if `nothing`). `par_cex`/`mfrow` mimic `par("cex")` and `par("mfrow")`
(0.83 and (2,2) inside `plot.rma.*`). `digits` elements given as `Integer` mimic R's `2L` (axis labels drop trailing
zeros), as `Float64` mimic `2`. Returns R's list (`xlim`, `alim`, `at`, `ylim`, `rows`, `cex`, `cex_lab`, `cex_axis`,
`ilab_xpos`, `ilab_pos`, `textpos`, `areas`) plus `trace`. As in R, the settings used by `addpoly` are kept.
"""
function forest_trace(x::Union{RmaUni,RmaMh,RmaPeto}; rec=nothing, par_cex::Real=1.0, mfrow=(1, 1),
                      annotate::Bool=true, addfit::Bool=true, addpred=false, predstyle=nothing, header=true,
                      xlim=nothing, alim=nothing, olim=nothing, ylim=nothing, at=nothing, steps::Int=5, level=nothing,
                      refline=0, digits=2, width=nothing, xlab=nothing, slab=nothing, mlab=nothing, ilab=nothing,
                      ilab_lab=nothing, ilab_xpos=nothing, ilab_pos=nothing, order=nothing, transf=nothing,
                      atransf=nothing, targs=nothing, rows=nothing, efac=1, pch=15, psize=nothing, plim=(0.5, 1.5),
                      colout=nothing, colci=nothing, col=nothing, border=nothing, shade=nothing, colshade=nothing,
                      lty=nothing, cex=nothing, cex_lab=nothing, cex_axis=nothing, top=3, rowadj=nothing,
                      textpos=nothing, annosym=nothing, xlabadj=nothing, xlabfont=1, at_lab=nothing,
                      showweights=false, preddist=nothing, predlim=nothing, predtail=nothing, order_call::Bool=false, draw::Bool=false, file=nothing)
    isuni = x isa RmaUni
    r = rec === nothing ? Recorder() : rec
    (transf isa Function && atransf isa Function) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    showweights isa Bool || showweights == "diagonal" || throw(NotImplementedInPort("forest_trace: showweights = \"$showweights\" is not ported."))
    showweights = showweights isa Bool ? showweights : true
    preddist === nothing || throw(NotImplementedInPort("forest_trace: preddist is not ported."))
    ps = predstyle === nothing ? "line" : String(predstyle)
    if predstyle !== nothing && addpred === false
        addpred = true       # specifying predstyle sets addpred = TRUE
    end
    ps in ("line", "line2", "polygon", "diamond", "bar", "shade", "dist") || throw(ArgumentError("'arg' should be one of 'line', 'line2', 'polygon', 'diamond', 'bar', 'shade', 'dist'"))
    ps_ext = ps in ("line2", "polygon", "diamond", "bar", "shade", "dist")
    lvl = _level(level === nothing ? x.level : level)
    digv = _w3_digits3(digits)
    dig1 = _w3_dig(digv[1]); dig2 = _w3_dig(digv[2])
    int_only = isuni ? x.int_only : true
    method = x.method
    fe = method in ("FE", "EE", "CE")
    colv = nothing; borderv = nothing
    col_in = col; border_in = border
    if int_only
        col2 = ps == "dist" ? _grey(-0.6) : "black"
        col3 = ps == "shade" ? _grey(-0.05) : _grey(-0.2)
        if col_in === nothing
            colv = Any["black", col2, col3, missing]
        else
            c = collect(Any, col_in isa AbstractVector ? col_in : [col_in])
            length(c) == 1 && (c = Any[c[1], col2, col3, missing])
            length(c) == 2 && (c = Any[c[1], c[2], col3, missing])
            length(c) == 3 && (c = Any[c[1], c[2], c[3], missing])
            colv = c
        end
        if border_in === nothing
            borderv = Any["black", "black"]
        else
            b = collect(Any, border_in isa AbstractVector ? border_in : [border_in])
            length(b) == 1 && (b = Any[b[1], "black"])
            borderv = b
        end
    else
        colv = col_in === nothing ? _grey(-0.2) : col_in
        borderv = border_in === nothing ? _grey(-0.3) : border_in
        ps_ext && @warn "Argument 'predstyle' not relevant for meta-regression models."
    end
    ltyv = lty === nothing ? ["solid", "dotted", "solid"] :
           (v = collect(Any, lty isa AbstractVector ? lty : [lty]); length(v) == 1 ? Any[v[1], "dotted", "solid"] : length(v) == 2 ? Any[v[1], v[2], "solid"] : v)
    ef = Float64[float(e) for e in (efac isa AbstractVector ? (length(efac) == 1 ? fill(efac[1], 4) : efac) : fill(efac, 4))]
    length(efac isa AbstractVector ? efac : [efac]) == 2 && (ef = ef[[1, 1, 2, 2]])
    length(efac isa AbstractVector ? efac : [efac]) == 3 && (ef = ef[[1, 2, 3, 3]])
    ef = [e == 0 ? NaN : e for e in ef]
    asym = _w3_annosym(annosym)
    measure = x.measure
    transf_f = transf isa Function ? transf : nothing
    atransf_f = atransf isa Function ? atransf : nothing
    estlab = _setlab(measure, transf_f, atransf_f, 3; short=true)
    header_right = string(estlab, asym[1], _pct(lvl, dig1), "% CI", asym[3])
    header_left = "Study"
    if header isa Bool
        header || (header_left = nothing; header_right = nothing)
    else
        header isa AbstractVector{<:AbstractString} || throw(ArgumentError("Argument 'header' must either be a logical or character vector."))
        if length(header) == 1
            header_left = header[1]
        else
            header_left = header[1]; header_right = header[2]
        end
    end
    annotate || (header_right = nothing)
    if olim !== nothing
        length(olim) == 2 || throw(ArgumentError("Argument 'olim' must be of length 2."))
        any(isnan, olim) && throw(ArgumentError("Argument 'olim' cannot contain NAs."))
        olim = sort(collect(Float64, olim))
    end
    rowadjv = rowadj === nothing ? [0.0, 0.0, 0.0] : (v = Float64.(rowadj isa AbstractVector ? rowadj : [rowadj]);
                                                    length(v) == 1 ? [v[1], v[1], 0.0] : length(v) == 2 ? [v[1], v[2], 0.0] : v)
    xlabadjv = xlabadj === nothing ? [NaN, NaN] : (v = Float64.(xlabadj isa AbstractVector ? xlabadj : [xlabadj]); length(v) == 1 ? [v[1], 1 - v[1]] : v)
    xlabfontv = xlabfont isa AbstractVector ? Float64.(xlabfont) : [float(xlabfont)]

    # ---------------------------------------------------------------- data
    yi = copy(isuni ? x.yi_f : x.yi_f); vi = copy(x.vi_f)
    X = copy(isuni ? x.X_f : ones(length(x.yi_f), 1))
    k = length(yi)
    slab_null = false
    local slabv::Vector{String}
    if slab === nothing
        if x.slab_null
            slabv = ["Study " * string(i) for i in x.ids]
            slab_null = true
        else
            slabv = copy(x.slab)
        end
    else
        if length(slab) == 1 && (slab[1] === missing || (slab[1] isa Number && isnan(slab[1])))
            slabv = fill("", x.k_all); slab_null = true
        else
            length(slab) == x.k_all || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the original dataset ($(x.k_all))."))
            slabv = String[string(s) for s in slab]
        end
    end
    ilabm = nothing
    if ilab !== nothing
        ilabm = ilab isa AbstractMatrix ? Matrix{Any}(ilab) : reshape(collect(Any, ilab), :, 1)
        size(ilabm, 1) == x.k_all || throw(ArgumentError("Length of the 'ilab' argument ($(size(ilabm, 1))) does not correspond to the size of the original dataset ($(x.k_all))."))
    end
    pchv = _w3_expand1(pch, x.k_all, "pch")
    psizev = psize === nothing ? nothing : _w3_expand1(psize, x.k_all, "psize")
    coloutv = _w3_expand1(colout === nothing ? "black" : colout, x.k_all, "colout")
    colciv = _w3_expand1(colci === nothing ? (colout === nothing ? "black" : colout) : colci, x.k_all, "colci")
    colshadev = colshade === nothing ? _grey(-0.1) : colshade
    shade_type = "none"
    shadev = shade
    if shade isa AbstractString
        shade_type = "character"
        shade in ("zebra", "zebra1", "zebra2", "all") || throw(ArgumentError("Unknown option specified for the 'shade' argument."))
    elseif shade isa Bool
        shade_type = "character"; shadev = "zebra"
    elseif shade isa AbstractVector{Bool}
        shade_type = "logical"
    elseif shade isa AbstractVector{<:Real} || shade isa Real
        shade_type = "numeric"; shadev = collect(Float64, shade isa Real ? [shade] : shade)
    end

    # fitted values
    local pred, pred_ci_lb, pred_ci_ub
    if int_only
        pred = x.X_f * (isuni ? x.beta : [x.beta])
        pred_ci_lb = fill(NaN, k); pred_ci_ub = fill(NaN, k)
    else
        pr = predict(x; level=lvl, na_action="na.pass")
        pred = collect(Float64, pr.pred)
        if addpred === true
            pred_ci_lb = collect(Float64, pr.pi_lb); pred_ci_ub = collect(Float64, pr.pi_ub)
        else
            pred_ci_lb = collect(Float64, pr.ci_lb); pred_ci_ub = collect(Float64, pr.ci_ub)
        end
    end
    weights_v = try
        collect(Float64, weights(x; na_action="na.pass"))
    catch
        ones(k)
    end

    # sort the data if requested
    if order !== nothing
        local sortvec
        if order isa AbstractString
            o = String(order)
            sortvec = o == "rev" ? collect(k:-1:1) : o in ("est", "obs", "yi") ? sortperm(yi) : o == "fit" ? sortperm(pred) :
                      o in ("prec", "vi") ? sortperm(collect(zip(vi, yi))) : o == "resid" ? sortperm(collect(zip(yi .- pred, yi))) :
                      o == "abs.resid" ? sortperm(collect(zip(abs.(yi .- pred), yi))) :
                      throw(NotImplementedInPort("forest_trace: order = \"$o\" is not ported."))
        else
            length(order) == x.k_all || throw(ArgumentError("Length of the 'order' argument ($(length(order))) does not correspond to the size of the original dataset ($(x.k_all))."))
            sortvec = order_call ? collect(Int, order) : sortperm(order)
        end
        yi = yi[sortvec]; vi = vi[sortvec]; X = X[sortvec, :]; slabv = slabv[sortvec]
        ilabm === nothing || (ilabm = ilabm[sortvec, :])
        pred = pred[sortvec]; pred_ci_lb = pred_ci_lb[sortvec]; pred_ci_ub = pred_ci_ub[sortvec]
        weights_v = weights_v[sortvec]; pchv = pchv[sortvec]
        psizev === nothing || (psizev = psizev[sortvec])
        coloutv = coloutv[sortvec]; colciv = colciv[sortvec]
        shade_type == "logical" && (shadev = shadev[sortvec])
    end
    k = length(yi)
    local rowsv::Vector{Float64}
    if rows === nothing
        rowsv = collect(Float64, k:-1:1)
    else
        rowsv = rows isa Real ? collect(float(rows):-1:(float(rows) - k + 1)) : collect(Float64, rows)
    end
    length(rowsv) == k || throw(ArgumentError("Length of the 'rows' argument ($(length(rowsv))) does not correspond to the number of outcomes ($k)."))
    # reverse order
    rv = collect(k:-1:1)
    yi = yi[rv]; vi = vi[rv]; X = X[rv, :]; slabv = slabv[rv]
    ilabm === nothing || (ilabm = ilabm[rv, :])
    pred = pred[rv]; pred_ci_lb = pred_ci_lb[rv]; pred_ci_ub = pred_ci_ub[rv]
    weights_v = weights_v[rv]; pchv = pchv[rv]
    psizev === nothing || (psizev = psizev[rv])
    coloutv = coloutv[rv]; colciv = colciv[rv]; rowsv = rowsv[rv]
    shade_type == "logical" && (shadev = shadev[rv])
    # NAs in yi / vi / X: omit (na.omit)
    yiviXna = [isnan(yi[i]) || isnan(vi[i]) || any(isnan, X[i, :]) for i in 1:k]
    if any(yiviXna)
        nn = .!yiviXna
        yi = yi[nn]; vi = vi[nn]; X = X[nn, :]; slabv = slabv[nn]
        ilabm === nothing || (ilabm = ilabm[nn, :])
        pred = pred[nn]; pred_ci_lb = pred_ci_lb[nn]; pred_ci_ub = pred_ci_ub[nn]
        weights_v = weights_v[nn]; pchv = pchv[nn]
        psizev === nothing || (psizev = psizev[nn])
        coloutv = coloutv[nn]; colciv = colciv[nn]
        rows_new = copy(rowsv); rows_na = rowsv[yiviXna]
        for j in eachindex(rows_na)
            sel = rowsv .>= rows_na[j]
            rows_new[sel] .-= 1
        end
        rowsv = rows_new[nn]
        shade_type == "logical" && (shadev = shadev[nn])
    end
    k = length(yi)

    crit = _qnorm_upper(lvl / 2)
    ci_lb = yi .- crit .* sqrt.(vi)
    ci_ub = yi .+ crit .* sqrt.(vi)
    if transf_f !== nothing
        yi = _w3_sapply(transf_f, yi, targs); ci_lb = _w3_sapply(transf_f, ci_lb, targs); ci_ub = _w3_sapply(transf_f, ci_ub, targs)
        pred = _w3_sapply(transf_f, pred, targs)
        pred_ci_lb = _w3_sapply(transf_f, pred_ci_lb, targs); pred_ci_ub = _w3_sapply(transf_f, pred_ci_ub, targs)
    end
    ci_lb, ci_ub = _w3_psort(ci_lb, ci_ub)
    pred_ci_lb, pred_ci_ub = _w3_psort(pred_ci_lb, pred_ci_ub)
    if olim !== nothing
        yi = _w3_applyolim(yi, olim); ci_lb = _w3_applyolim(ci_lb, olim); ci_ub = _w3_applyolim(ci_ub, olim)
        pred = _w3_applyolim(pred, olim); pred_ci_lb = _w3_applyolim(pred_ci_lb, olim); pred_ci_ub = _w3_applyolim(pred_ci_ub, olim)
    end
    local psize_
    if psizev === nothing
        length(plim) < 2 && throw(ArgumentError("Argument 'plim' must be of length 2 or 3."))
        wi = sqrt.(weights_v)
        pl1 = plim[1]; pl2 = plim[2]
        psize_ = nothing
        wmin = minimum(filter(!isnan, wi)); wmax = maximum(filter(!isnan, wi))
        if !isnan(pl1) && !isnan(pl2)
            rng = wmax - wmin
            if rng <= sqrt(eps(Float64))
                psize_ = ones(k)
            else
                psize_ = (wi .- wmin) ./ rng
                psize_ = (psize_ .* (pl2 - pl1)) .+ pl1
            end
        end
        if isnan(pl1) && !isnan(pl2)
            psize_ = wi ./ wmax .* pl2
            length(plim) == 3 && (psize_[psize_ .<= plim[3]] .= plim[3])
        end
        if !isnan(pl1) && isnan(pl2)
            psize_ = wi ./ wmin .* pl1
            length(plim) == 3 && (psize_[psize_ .>= plim[3]] .= plim[3])
        end
        (psize_ === nothing || all(isnan, psize_)) && (psize_ = ones(k))
    else
        psize_ = Float64.(psizev)
    end

    # ---------------------------------------------------------------- limits
    if at !== nothing
        any(isnan, at) && throw(ArgumentError("Argument 'at' cannot contain NAs."))
        any(isinf, at) && throw(ArgumentError("Argument 'at' cannot contain +-Inf values."))
    end
    cmin = minimum(filter(!isnan, ci_lb)); cmax = maximum(filter(!isnan, ci_ub))
    alim_spec = true
    local alimv::Vector{Float64}
    if alim === nothing
        if at === nothing
            pp = _r_pretty(cmin, cmax; n=steps - 1)
            alimv = [minimum(pp), maximum(pp)]; alim_spec = false
        else
            alimv = [minimum(at), maximum(at)]
        end
    else
        length(alim) == 2 || throw(ArgumentError("Argument 'alim' must be of length 2."))
        alimv = Float64.(alim)
    end
    sort!(alimv)
    any(isnan, alimv) && throw(ArgumentError("Argument 'alim' cannot contain NAs."))
    local atv::Vector{Float64}
    if at === nothing
        atv = alim_spec ? _w3_seq(alimv[1], alimv[2], steps) : _r_pretty(cmin, cmax; n=steps - 1)
    else
        atv = Float64.(collect(at))
        atv[atv .< alimv[1]] .= alimv[1]; atv[atv .> alimv[2]] .= alimv[2]
        atv = unique(atv)
    end
    local at_labv::Vector{String}
    if at_lab === nothing
        vv = atransf_f === nothing ? atv : _w3_sapply(atransf_f, atv, targs)
        at_labv = w3_fmtx(vv, dig2; drop0=_w3_isint(digv[2]))
    else
        at_labv = String.(at_lab)
    end
    ncol_ilab = ilabm === nothing ? 0 : size(ilabm, 2)
    area_slab = slab_null ? 25.0 : 40.0
    area_anno = annotate ? (showweights ? 30.0 : 25.0) : 10.0
    iadd = 5
    area_slab += iadd * ncol_ilab
    area_forest = 100 + iadd * ncol_ilab - area_slab - area_anno
    area_slab /= (100 + iadd * ncol_ilab); area_anno /= (100 + iadd * ncol_ilab); area_forest /= (100 + iadd * ncol_ilab)
    mult_l = area_slab / area_forest; mult_r = area_anno / area_forest
    local xlimv::Vector{Float64}
    if xlim === nothing
        f1 = cmin < alimv[1] ? alimv[1] : cmin
        f2 = cmax > alimv[2] ? alimv[2] : cmax
        rng = f2 - f1
        xlimv = [f1 - rng * mult_l, f2 + rng * mult_r]
        xlimv = [round(v; digits=dig2) for v in xlimv]
    else
        length(xlim) == 2 || throw(ArgumentError("Argument 'xlim' must be of length 2."))
        xlimv = Float64.(xlim)
    end
    sort!(xlimv)
    textposv = textpos === nothing ? copy(xlimv) : Float64.(collect(textpos))
    length(textposv) == 2 || throw(ArgumentError("Argument 'textpos' must be of length 2."))
    isnan(textposv[1]) && (textposv[1] = xlimv[1]); isnan(textposv[2]) && (textposv[2] = xlimv[2])
    local ylimv::Vector{Float64}
    maxrow = maximum(filter(!isnan, rowsv))
    if ylim === nothing
        ylimv = (int_only && addfit) ? [-2.0 - (ps == "line" ? 0.0 : 1.0), maxrow + top] : [0.0, maxrow + top]
    else
        ylimv = length(ylim) == 1 ? [float(ylim[1]), maxrow + top] : sort(Float64.(collect(ylim)))
    end

    # ---------------------------------------------------------------- plot
    plot!(r, NaN, NaN; xlim=xlimv, ylim=ylimv, xlab="", ylab="", yaxt="n", xaxt="n", xaxs="i", yaxs="i", bty="n")
    if shade_type == "character"
        tmp = shadev in ("zebra", "zebra1") ? [isodd(i) for i in 1:k] : shadev == "zebra2" ? [iseven(i) for i in 1:k] : fill(true, k)
        shadev = tmp; shade_type = "logical"
    end
    if shade_type == "logical"
        for i in 1:k
            shadev[i] && rect!(r, xlimv[1], rowsv[i] - 0.5, xlimv[2], rowsv[i] + 0.5; border=colshadev, col=colshadev)
        end
    end
    if shade_type == "numeric"
        for s in shadev
            rect!(r, xlimv[1], s - 0.5, xlimv[2], s + 0.5; border=colshadev, col=colshadev)
        end
    end
    abline!(r; h=ylimv[2] - (top - 1), lty=ltyv[3])
    usr = r.usr
    if refline isa Real
        segments!(r, refline, usr[3], refline, ylimv[2] - (top - 1); lty="dotted")
    end
    height = usr[4] - usr[3]
    local cexv, cex_labv, cex_axisv
    if cex === nothing
        cex_adj = _w3_cexadj(k, height; par_cex=par_cex, mfrow=mfrow)
        cexv = par_cex * cex_adj
        cex_labv = cex_lab === nothing ? par_cex * cex_adj : float(cex_lab)
        cex_axisv = cex_axis === nothing ? par_cex * cex_adj : float(cex_axis)
    else
        cexv = float(cex)
        cex_labv = cex_lab === nothing ? par_cex * cexv : float(cex_lab)
        cex_axisv = cex_axis === nothing ? cexv : float(cex_axis)
    end

    pl = _W3_POLYLEN
    polheight = (height / 100) * cexv * ef[3]
    if addfit && !int_only
        for i in 1:k
            isnan(pred[i]) && continue
            xs = vcat(_w3_seq(pred_ci_lb[i], pred[i], pl), _w3_seq(pred[i], pred_ci_ub[i], pl), _w3_seq(pred_ci_ub[i], pred[i], pl), _w3_seq(pred[i], pred_ci_lb[i], pl))
            poladds = [j * (polheight / (pl - 1)) for j in 0:pl-1]
            ys = vcat(rowsv[i] .+ poladds, rowsv[i] + polheight .- poladds, rowsv[i] .- poladds, rowsv[i] - polheight .+ poladds)
            sel = (xs .> alimv[1]) .& (xs .< alimv[2])
            polygon!(r; x=xs[sel], y=ys[sel], col=colv, border=borderv)
        end
    end
    ciendheight = height / 150 * cexv * ef[1]
    arrowwidth = 1.4 / 100 * cexv * (xlimv[2] - xlimv[1])
    arrowheight = height / 150 * cexv * ef[2]
    barheight = min(0.25, height / 150 * cexv * ef[4])
    pipolheight = (height / 100) * cexv * ef[4]
    beta = beta_ci_lb = beta_ci_ub = beta_pi_lb = beta_pi_ub = NaN
    pr_raw = nothing
    if addfit && int_only
        if isuni
            pr = predict(x; level=lvl)
            pr_raw = pr
            beta = pr.pred[1]; beta_ci_lb = pr.ci_lb[1]; beta_ci_ub = pr.ci_ub[1]
            beta_pi_lb = pr.pi_lb === nothing ? NaN : pr.pi_lb[1]; beta_pi_ub = pr.pi_ub === nothing ? NaN : pr.pi_ub[1]
        else
            beta = x.beta; beta_ci_lb = x.ci_lb; beta_ci_ub = x.ci_ub; beta_pi_lb = NaN; beta_pi_ub = NaN
        end
        if transf_f !== nothing
            beta = _w3_sapply(transf_f, [beta], targs)[1]
            beta_ci_lb = _w3_sapply(transf_f, [beta_ci_lb], targs)[1]; beta_ci_ub = _w3_sapply(transf_f, [beta_ci_ub], targs)[1]
            beta_pi_lb = _w3_sapply(transf_f, [beta_pi_lb], targs)[1]; beta_pi_ub = _w3_sapply(transf_f, [beta_pi_ub], targs)[1]
        end
        beta_ci_lb, beta_ci_ub = (v = _w3_psort([beta_ci_lb], [beta_ci_ub]); (v[1][1], v[2][1]))
        beta_pi_lb, beta_pi_ub = (v = _w3_psort([beta_pi_lb], [beta_pi_ub]); (v[1][1], v[2][1]))
        if olim !== nothing
            beta = _w3_applyolim([beta], olim)[1]
            beta_ci_lb = _w3_applyolim([beta_ci_lb], olim)[1]; beta_ci_ub = _w3_applyolim([beta_ci_ub], olim)[1]
            beta_pi_lb = _w3_applyolim([beta_pi_lb], olim)[1]; beta_pi_ub = _w3_applyolim([beta_pi_ub], olim)[1]
        end
        if !fe && addpred === true
            if ps == "line" || ps == "line2"
                segments!(r, max(beta_pi_lb, alimv[1]), -1.0, min(beta_pi_ub, alimv[2]), -1.0; lty=ltyv[2], col=colv[2])
                if beta_pi_lb >= alimv[1]
                    segments!(r, beta_pi_lb, -1 - ciendheight, beta_pi_lb, -1 + ciendheight; col=colv[2])
                else
                    ax, ay = _w3_arrow_xy(:l, alimv, arrowwidth, -1.0, arrowheight)
                    polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
                end
                if beta_pi_ub <= alimv[2]
                    segments!(r, beta_pi_ub, -1 - ciendheight, beta_pi_ub, -1 + ciendheight; col=colv[2])
                else
                    ax, ay = _w3_arrow_xy(:r, alimv, arrowwidth, -1.0, arrowheight)
                    polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
                end
            end
            if ps in ("polygon", "diamond")
                poladds = [j * (pipolheight / (pl - 1)) for j in 0:pl-1]
                xs = vcat(_w3_seq(beta_pi_lb, beta, pl), _w3_seq(beta, beta_pi_ub, pl), _w3_seq(beta_pi_ub, beta, pl), _w3_seq(beta, beta_pi_lb, pl))
                ys = vcat(-2 .+ poladds, -2 + pipolheight .- poladds, -2 .- poladds, -2 - pipolheight .+ poladds)
                sel = (xs .> alimv[1]) .& (xs .< alimv[2])
                polygon!(r; x=xs[sel], y=ys[sel], col=colv[2], border=borderv[2])
            end
            if ps == "bar"
                if beta_pi_lb >= alimv[1]
                    rect!(r, beta_pi_lb, -2 - barheight, beta, -2 + barheight; col=colv[2], border=borderv[2])
                else
                    rect!(r, alimv[1] + arrowwidth, -2 - barheight, beta, -2 + barheight; col=colv[2], border=borderv[2])
                    ax, ay = _w3_arrow_xy(:l, alimv, arrowwidth, -2.0, barheight)
                    polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
                end
                if beta_pi_ub <= alimv[2]
                    rect!(r, beta_pi_ub, -2 - barheight, beta, -2 + barheight; col=colv[2], border=borderv[2])
                else
                    rect!(r, alimv[2] - arrowwidth, -2 - barheight, beta, -2 + barheight; col=colv[2], border=borderv[2])
                    ax, ay = _w3_arrow_xy(:r, alimv, arrowwidth, -2.0, barheight)
                    polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
                end
            end
        end
        if !fe && addpred === true && ps in ("shade", "dist")
            _w3_forest_predshade!(r, pr_raw, ps, transf_f, targs, predlim, predtail, lvl, colv, borderv, alimv, olim, barheight, ef[4], beta_pi_lb, beta_pi_ub)
        end
        xs, ys = _w3_diamond(beta_ci_lb, beta, beta_ci_ub, -1.0, polheight, alimv)
        polygon!(r; x=xs, y=ys, col=colv[1], border=borderv[1])
        mlab_v = mlab === nothing ? [fe ? (method == "FE" ? "Fixed-Effect Model" : method == "EE" ? "Equal-Effects Model" : "Common-Effect Model") : "Random-Effects Model"] :
                 collect(String, mlab isa AbstractString ? [mlab] : mlab)
        if length(mlab_v) == 1 && ps_ext
            mlab_v = [mlab_v[1], string(ps == "dist" ? "Predictive Distribution" : "Prediction Interval", asym[1], _pct(lvl, dig1), "% PI", asym[3])]
        end
        text!(r, textposv[1], -1 + rowadjv[1], mlab_v[1]; pos=4.0, cex=cexv)
        ps_ext && text!(r, textposv[1], -2 + rowadjv[1], mlab_v[2]; pos=4.0, cex=cexv)
    end

    # ---------------------------------------------------------------- x-axis
    axis!(r; side=1.0, at=atv, labels=at_labv, var"cex.axis"=cex_axisv)
    xlab_v = xlab === nothing ? [_setlab(measure, transf_f, atransf_f, 1)] : collect(String, xlab isa AbstractString ? [xlab] : xlab)
    length(xlab_v) in 1:3 || throw(ArgumentError("Argument 'xlab' argument must be of length 1, 2, or 3."))
    mid = minimum(atv) + (maximum(atv) - minimum(atv)) / 2
    mgp1 = 3.0
    if length(xlab_v) == 1
        mtext!(r, xlab_v[1]; side=1.0, at=mid, line=mgp1 - 0.5, cex=cex_labv, font=xlabfontv[1])
    elseif length(xlab_v) == 2
        mtext!(r, xlab_v[1]; side=1.0, at=minimum(atv), line=mgp1 - 0.5, cex=cex_labv, adj=xlabadjv[1], font=xlabfontv[1])
        mtext!(r, xlab_v[2]; side=1.0, at=maximum(atv), line=mgp1 - 0.5, cex=cex_labv, adj=xlabadjv[2], font=xlabfontv[1])
    else
        mtext!(r, xlab_v[1]; side=1.0, at=minimum(atv), line=mgp1 - 0.5, cex=cex_labv, adj=xlabadjv[1], font=xlabfontv[1])
        mtext!(r, xlab_v[2]; side=1.0, at=mid, line=mgp1 - 0.5, cex=cex_labv, font=length(xlabfontv) >= 2 ? xlabfontv[2] : xlabfontv[1])
        mtext!(r, xlab_v[3]; side=1.0, at=maximum(atv), line=mgp1 - 0.5, cex=cex_labv, adj=xlabadjv[2], font=xlabfontv[1])
    end

    # ---------------------------------------------------------------- CI ends
    _w3_ci_ends!(r, yi, vi, ci_lb, ci_ub, rowsv, colciv, alimv, ltyv[1], ciendheight, arrowwidth, arrowheight)

    text!(r, textposv[1], rowsv .+ rowadjv[1], slabv; pos=4.0, cex=cexv)
    ilab_xposv = ilab_xpos; ilab_posv = ilab_pos
    if ilabm !== nothing
        if ilab_xposv === nothing
            dist = cmin - xlimv[1]
            ilab_xposv = ncol_ilab == 1 ? [xlimv[1] + dist * 0.75] : ncol_ilab == 2 ? xlimv[1] .+ dist .* [0.65, 0.85] :
                         ncol_ilab == 3 ? xlimv[1] .+ dist .* [0.60, 0.75, 0.90] : _w3_seq(xlimv[1] + dist * 0.5, xlimv[1] + dist * 0.9, ncol_ilab)
        end
        length(ilab_xposv) == ncol_ilab || throw(ArgumentError("Number of 'ilab' columns ($ncol_ilab) does not match the length of the 'ilab.xpos' argument ($(length(ilab_xposv)))."))
        (ilab_posv !== nothing && !(ilab_posv isa AbstractVector)) && (ilab_posv = fill(ilab_posv, ncol_ilab))
        (ilab_posv !== nothing && length(ilab_posv) == 1) && (ilab_posv = fill(ilab_posv[1], ncol_ilab))
        (ilab_lab !== nothing && length(ilab_lab) != ncol_ilab) && throw(ArgumentError("Number of 'ilab' columns ($ncol_ilab) does not match the length of the 'ilab.lab' argument ($(length(ilab_lab)))."))
        for l in 1:ncol_ilab
            kw = (; pos=ilab_posv === nothing ? nothing : float(ilab_posv[l]), cex=cexv)
            text!(r, ilab_xposv[l], rowsv .+ rowadjv[3], [string(v) for v in ilabm[:, l]]; kw...)
            if ilab_lab !== nothing
                kw2 = (; pos=ilab_posv === nothing ? nothing : float(ilab_posv[l]), font=2.0, cex=cexv)
                text!(r, ilab_xposv[l], ylimv[2] - (top - 1) + 1 + rowadjv[3], string(ilab_lab[l]); kw2...)
            end
        end
    end
    local width_out = nothing
    if annotate
        local cols::Vector{Vector{Float64}}
        if atransf_f !== nothing
            f(v) = _w3_sapply(atransf_f, v, targs)
            if addfit && int_only
                ps_ext ?
                    (cols = [f(vcat(yi, beta, NaN)), f(vcat(ci_lb, beta_ci_lb, beta_pi_lb)), f(vcat(ci_ub, beta_ci_ub, beta_pi_ub))]) :
                    (cols = [f(vcat(yi, beta)), f(vcat(ci_lb, beta_ci_lb)), f(vcat(ci_ub, beta_ci_ub))])
            else
                cols = [f(yi), f(ci_lb), f(ci_ub)]
            end
            cols[2], cols[3] = _w3_psort(cols[2], cols[3])
        else
            if addfit && int_only
                ps_ext ?
                    (cols = [vcat(yi, beta, NaN), vcat(ci_lb, beta_ci_lb, beta_pi_lb), vcat(ci_ub, beta_ci_ub, beta_pi_ub)]) :
                    (cols = [vcat(yi, beta), vcat(ci_lb, beta_ci_lb), vcat(ci_ub, beta_ci_ub)])
            else
                cols = [yi, ci_lb, ci_ub]
            end
        end
        if showweights
            fitrow = addfit && int_only
            wcol = fitrow ? (ps_ext ? vcat(weights_v, 100.0, NaN) : vcat(weights_v, 100.0)) : copy(weights_v)
            dig3 = _w3_dig(digv[3])
            fcols = [w3_fmtx(wcol, dig3), [w3_fmtx(c, dig1) for c in cols]...]
            fitrow && (fcols[1][ps_ext ? end - 1 : end] = "100")
            wv = width === nothing ? [maximum(length.(c)) for c in fcols] :
                 (width isa AbstractVector ? collect(Int, width) : fill(Int(width), 4))
            length(wv) == 4 || throw(ArgumentError("Length of the 'width' argument ($(length(wv))) does not match the number of annotation columns (4)."))
            fcols = [[lpad(v, wv[j]) for v in fcols[j]] for j in 1:4]
            width_out = wv[2:end]
            wsym = "%" * repeat(string(first(asym[1])), 3)
            annotext = [string(fcols[1][i], wsym, fcols[2][i], asym[1], fcols[3][i], asym[2], fcols[4][i], asym[3]) for i in eachindex(fcols[1])]
        else
            annotext, width_out = _w3_annotext(cols, dig1, width, asym)
        end
        isna = occursin.("NA", annotext)
        if ps_ext && addfit && int_only
            isna = isna[1:end-1]
            annotext[1:length(isna)][isna] .= ""
            annotext[end] = replace(annotext[end], "NA" => "")
            annotext[end] = replace(annotext[end], "%" => "")
        else
            annotext[isna] .= ""
        end
        annotext = [replace(replace(s, "-" => asym[4]), " " => asym[5]) for s in annotext]
        if addfit && int_only
            ypos = ps_ext ? vcat(rowsv, -1.0, -2.0) : vcat(rowsv, -1.0)
            text!(r, textposv[2], ypos .+ rowadjv[2], annotext; pos=2.0, cex=cexv)
        else
            text!(r, textposv[2], rowsv .+ rowadjv[2], annotext; pos=2.0, cex=cexv)
        end
    end
    for i in 1:k
        isnan(yi[i]) && continue
        (yi[i] >= alimv[1] && yi[i] <= alimv[2]) &&
            points!(r; x=yi[i], y=rowsv[i], pch=pchv[i], col=coloutv[i], cex=cexv * psize_[i])
    end
    (int_only && addfit) && abline!(r; h=0.0, lty=ltyv[3])
    text!(r, textposv[1], ylimv[2] - (top - 1) + 1 + rowadjv[1], header_left === nothing ? missing : header_left; pos=4.0, font=2.0, cex=cexv)
    text!(r, textposv[2], ylimv[2] - (top - 1) + 1 + rowadjv[2], header_right === nothing ? missing : header_right; pos=2.0, font=2.0, cex=cexv)

    res = (xlim=r.usr[1:2], alim=alimv, at=atv, ylim=ylimv, rows=rowsv, cex=cexv, cex_lab=cex_labv, cex_axis=cex_axisv,
           ilab_xpos=ilab_xposv, ilab_pos=ilab_posv, textpos=textposv, areas=[area_slab, area_forest, area_anno])
    _W3_FOREST_ENV[] = Dict{Symbol,Any}(:xlim => res.xlim, :alim => alimv, :at => atv, :ylim => ylimv, :rows => rowsv,
        :cex => cexv, :cex_lab => cex_labv, :cex_axis => cex_axisv, :textpos => textposv,
        :level => lvl, :annotate => annotate, :digits => digv[1], :width => width_out, :transf => transf_f,
        :atransf => atransf_f, :targs => targs, :olim => olim, :efac => ef, :rowadj => rowadjv,
        :fonts => nothing, :annosym => asym)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    merge(res, (trace=r.calls, rec=r, fig=fig))
end

# R: forest.rma(predstyle = "shade" | "dist") block: draws the prediction distribution under the summary polygon
function _w3_forest_predshade!(r, pr, ps, transf_f, targs, predlim, predtail, predlevel, colv, borderv, alimv, olim, barheight, efac4,
                               beta_pi_lb, beta_pi_ub)
    pred0 = pr.pred[1]; pse = pr.pi_se[1]; pdist = pr.pi_dist
    pddf = pdist == "norm" ? Inf : float(pr.pi_ddf[1])
    local kind = 0
    if transf_f isa Function
        kind = transf_f === exp ? 1 : transf_f === tanh ? 3 : throw(NotImplementedInPort("forest_trace: predstyle = \"$ps\" with this 'transf' is not ported (exp, tanh only)."))
    end
    (pdist != "norm" && pddf <= 1) && throw(ErrorException("Cannot draw/shade the predictive distribution when df <= 1."))
    xlen = 10000
    qlo, qhi = ps == "shade" ? (predlevel / 2, 1 - predlevel / 2) : (0.0001, 0.9999)
    local xs::Vector{Float64}, ys::Vector{Float64}
    dens(v) = pdist == "norm" ? _w3_dnorm_mean(v, pred0, pse) : pdf(TDist(pddf), (v - pred0) / pse) / pse
    if predlim === nothing || ps == "shade"
        if pdist == "norm"
            c1 = quantile(Normal(pred0, pse), qlo); c2 = quantile(Normal(pred0, pse), qhi)
        else
            td = TDist(pddf)
            c1 = quantile(td, qlo) * pse + pred0; c2 = quantile(td, qhi) * pse + pred0
        end
        xs = _w3_seq(c1, c2, xlen)
    else
        length(predlim) == 2 || throw(ErrorException("Argument 'predlim' must be of length 2."))
        kind == 0 || throw(NotImplementedInPort("forest_trace: predlim with transf is not ported."))
        xs = _w3_seq(predlim[1], predlim[2], xlen)
    end
    ys = Float64[dens(v) for v in xs]
    pred_lower_tail = true; ptail = 0.0
    if ps == "dist"
        if predtail === nothing
            ptail = 0.0; pred_lower_tail = pred0 > ptail
        else
            pred_lower_tail = occursin("<", String(predtail))
            ptail = parse(Float64, replace(String(predtail), r"[<=>]" => ""))
        end
    end
    sel_l0 = xs .< ptail; sel_g0 = xs .> ptail
    if transf_f isa Function
        xs = _w3_sapply(transf_f, xs, targs)
        xlo = xhi = 0.0
        if kind == 1
            ys = ys ./ xs; xlo = 0.01; xhi = Inf
        else
            ys = ys ./ (1 .- xs .^ 2); xlo = -0.99; xhi = 0.99
        end
        if predlim === nothing
            sel = (xs .> xlo) .& (xs .< xhi)
            sel_l0 = sel_l0[sel]; sel_g0 = sel_g0[sel]; ys = ys[sel]; xs = xs[sel]
        end
    end
    if ps == "shade"
        intensity = 1 .- (ys .- minimum(ys)) ./ (maximum(ys) - minimum(ys))
        sel = (xs .>= alimv[1]) .& (xs .<= alimv[2])
        olim !== nothing && (sel = sel .& ((xs .> olim[1]) .& (xs .< olim[2])))
        ys = ys[sel]; xs = xs[sel]; intensity = intensity[sel]
        f = _w3_colorramp([String(colv[2]), String(colv[3])])
        rectcol = Any[(v = f(t); any(isnan, v) ? missing : _w3_rgb255(v...)) for t in intensity]
        rect!(r, xs[2:end], -2 - barheight, xs[1:end-1], -2 + barheight; col=rectcol, border=rectcol)
    else
        ys = ys ./ maximum(ys)
        sel = predlim === nothing ? ys .> 0.005 : trues(length(ys))
        ys = ys .* efac4
        sel = sel .& (xs .>= alimv[1]) .& (xs .<= alimv[2])
        olim !== nothing && (sel = sel .& ((xs .> olim[1]) .& (xs .< olim[2])))
        xl0 = xs[sel_l0 .& sel]; xg0 = xs[sel_g0 .& sel]; yl0 = ys[sel_l0 .& sel]; yg0 = ys[sel_g0 .& sel]
        xs = xs[sel]; ys = ys[sel]
        drow = -2.5
        ys = ys .+ drow; yl0 = yl0 .+ drow; yg0 = yg0 .+ drow
        bd = c -> (ismissing(c) ? missing : borderv[2])
        poly(xx, yy, c) = polygon!(r; x=vcat(xx, reverse(xx)), y=vcat(yy, fill(drow, length(yy))), col=c, border=bd(c))
        if pred_lower_tail
            poly(xg0, yg0, colv[4]); poly(xl0, yl0, colv[3])
        else
            poly(xg0, yg0, colv[3]); poly(xl0, yl0, colv[4])
        end
        s1 = xs .<= beta_pi_lb; poly(xs[s1], ys[s1], colv[2])
        s2 = xs .>= beta_pi_ub; poly(xs[s2], ys[s2], colv[2])
        lines!(r; x=xs, y=fill(drow, length(ys)), col=borderv[2])
        lines!(r; x=xs, y=ys, col=borderv[2])
    end
end

# R: the loop adding the CI lines, CI end bars and arrows (forest.rma / forest.cumul.rma)
function _w3_ci_ends!(r, yi, vi, ci_lb, ci_ub, rowsv, colciv, alimv, lty1, ciendheight, arrowwidth, arrowheight)
    for i in eachindex(yi)
        (isnan(yi[i]) || isnan(vi[i]) || colciv[i] === missing) && continue
        if ci_lb[i] >= alimv[2]
            ax, ay = _w3_arrow_xy(:r, alimv, arrowwidth, rowsv[i], arrowheight)
            polygon!(r; x=ax, y=ay, col=colciv[i], border=colciv[i]); continue
        end
        if ci_ub[i] <= alimv[1]
            ax, ay = _w3_arrow_xy(:l, alimv, arrowwidth, rowsv[i], arrowheight)
            polygon!(r; x=ax, y=ay, col=colciv[i], border=colciv[i]); continue
        end
        segments!(r, max(ci_lb[i], alimv[1]), rowsv[i], min(ci_ub[i], alimv[2]), rowsv[i]; lty=lty1, col=colciv[i])
        if ci_lb[i] >= alimv[1]
            segments!(r, ci_lb[i], rowsv[i] - ciendheight, ci_lb[i], rowsv[i] + ciendheight; col=colciv[i])
        else
            ax, ay = _w3_arrow_xy(:l, alimv, arrowwidth, rowsv[i], arrowheight)
            polygon!(r; x=ax, y=ay, col=colciv[i], border=colciv[i])
        end
        if ci_ub[i] <= alimv[2]
            segments!(r, ci_ub[i], rowsv[i] - ciendheight, ci_ub[i], rowsv[i] + ciendheight; col=colciv[i])
        else
            ax, ay = _w3_arrow_xy(:r, alimv, arrowwidth, rowsv[i], arrowheight)
            polygon!(r; x=ax, y=ay, col=colciv[i], border=colciv[i])
        end
    end
end

# ================================================================================ addpoly

"""
    addpoly_default(x; vi, sei, ci_lb, ci_ub, pi_lb, pi_ub, rows=-1, level, annotate, predstyle, predlim, digits, width, mlab,
                    transf, atransf, targs, efac, col, border, lty, cex, constarea=false, rec, ...) -> NamedTuple

Port of R's `addpoly.default()` (also the engine of `addpoly.rma()` / `addpoly.predict.rma()`). Settings not given are
read from the last `forest_trace()` / `forest_cumul_trace()` call (R's `.metafor` environment). `predstyle = "bar"`,
`"polygon"`, `"diamond"`, `"line2"` and `"shade"` (single polygon, normal or t prediction distribution via `pi_se`,
`pi_dist`, `pi_ddf`) are ported; `"dist"` and `preddist` are not.
"""
function addpoly_default(x::AbstractVector; vi=nothing, sei=nothing, ci_lb=nothing, ci_ub=nothing, pi_lb=nothing, pi_ub=nothing,
                         rows=-1, level=nothing, annotate=nothing, predstyle=nothing, predlim=nothing, digits=nothing,
                         width=nothing, mlab=nothing, transf=nothing, atransf=nothing, targs=nothing, efac=nothing,
                         col=nothing, border=nothing, lty=nothing, cex=nothing, constarea::Bool=false, lcol=nothing,
                         rowadj=nothing, annosym=nothing, textpos=nothing, alim=nothing, olim=nothing,
                         pi_se=nothing, pi_dist="norm", pi_ddf=Inf, pi_level=nothing, rec=nothing, kwargs...)
    r = rec === nothing ? Recorder() : rec
    k = length(x)
    alimv = alim === nothing ? _w3_env(:alim) : Float64.(sort(collect(alim)))
    olimv = olim === nothing ? _w3_env(:olim) : Float64.(sort(collect(olim)))
    lvl = _level(level === nothing ? _w3_env(:level, 95) : level)
    pilevel = pi_level === nothing ? lvl : pi_level
    annotate_ = annotate === nothing ? _w3_env(:annotate, true) : annotate
    digits_ = digits === nothing ? _w3_env(:digits, 2) : digits
    dig1 = _w3_dig(digits_ isa AbstractVector ? digits_[1] : digits_)
    width_ = width === nothing ? _w3_env(:width) : width
    transf_f = transf === nothing ? _w3_env(:transf) : transf
    atransf_f = atransf === nothing ? _w3_env(:atransf) : atransf
    (transf_f isa Function && atransf_f isa Function) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    targs_ = targs === nothing ? _w3_env(:targs) : targs
    ps = predstyle === nothing ? "line" : String(predstyle)
    ps in ("line", "line2", "polygon", "diamond", "bar", "shade", "dist") || throw(ArgumentError("'arg' should be one of 'line', 'line2', 'polygon', 'diamond', 'bar', 'shade', 'dist'"))
    ps == "dist" && throw(NotImplementedInPort("addpoly_default: predstyle = \"dist\" is not ported."))
    # vertical expansion factors
    local ef::Vector{Float64}
    if efac === nothing
        e0 = _w3_env(:efac, 1.0)
        ef = Float64.(_w3_expand1(e0 isa AbstractVector && length(e0) == 4 ? e0 : e0, 4))
    else
        ev = efac isa AbstractVector ? collect(Float64, efac) : [float(efac)]
        ef = Float64.(_w3_expand1(ev, 4))
        if ps in ("line", "line2")
            length(ev) == 2 && (ef = ef[[2, 2, 1, 1]])
            length(ev) == 3 && (ef = ef[[2, 3, 1, 1]])
        else
            length(ev) == 2 && (ef = ef[[1, 1, 1, 2]])
            length(ev) == 3 && (ef = ef[[3, 3, 1, 2]])
        end
    end
    ef = [e == 0 ? NaN : e for e in ef]
    rowadjv = rowadj === nothing ? _w3_env(:rowadj, [0.0, 0.0, 0.0]) : (v = Float64.(rowadj isa AbstractVector ? rowadj : [rowadj]); length(v) == 1 ? [v[1], v[1]] : v)
    asym = annosym === nothing ? _w3_env(:annosym, nothing) : annosym
    asym = _w3_annosym(asym)
    # colours
    local colv, borderv
    if k == 1
        col2 = "black"
        col3 = ps == "shade" ? _grey(-0.05) : _grey(-0.2)
        if col === nothing
            colv = Any["black", col2, col3, missing]
        else
            c = collect(Any, col isa AbstractVector ? col : [col])
            length(c) == 1 && (c = Any[c[1], col2, col3, missing])
            length(c) == 2 && (c = Any[c[1], c[2], col3, missing])
            length(c) == 3 && (c = Any[c[1], c[2], c[3], missing])
            colv = c
        end
        if border === nothing
            borderv = Any["black", "black"]
        else
            b = collect(Any, border isa AbstractVector ? border : [border])
            length(b) == 1 && (b = Any[b[1], "black"])
            borderv = b
        end
    else
        ps != "line" && throw(ArgumentError("Can only use predstyle='$ps' when plotting a single polygon."))
        colv = col === nothing ? "black" : col
        borderv = border === nothing ? "black" : border
    end
    lcolv = lcol === nothing ? "black" : lcol
    ltyv = lty === nothing ? ["dotted", "solid"] : (v = collect(Any, lty isa AbstractVector ? lty : [lty]); length(v) == 1 ? Any[v[1], "solid"] : v)
    cexv = cex === nothing ? _w3_env(:cex) : float(cex)
    # mlab
    local mlabv
    if mlab === nothing
        if ps == "line"
            mlabv = fill("", k)
        else
            mlabv = ["", string("Prediction Interval", asym[1], _pct(pilevel, dig1), "% PI", asym[3])]
        end
    else
        m = collect(String, mlab isa AbstractString ? [mlab] : mlab)
        if ps == "line"
            length(m) == 1 && (m = fill(m[1], k))
            length(m) == k || throw(ArgumentError("Length of the 'mlab' argument ($(length(m))) does not correspond to the number of polygons to be plotted ($k)."))
        else
            length(m) == 1 && (m = [m[1], string("Prediction Interval", asym[1], _pct(pilevel, dig1), "% PI", asym[3])])
        end
        mlabv = m
    end
    yi = collect(Float64, x)
    local vi_
    local cil::Vector{Float64}, ciu::Vector{Float64}
    if ci_lb !== nothing && ci_ub !== nothing
        length(ci_lb) == length(ci_ub) || throw(ArgumentError("Length of 'ci.lb' and 'ci.ub' are not the same."))
        length(ci_lb) == k || throw(ArgumentError("Length of ('ci.lb','ci.ub') does not match the length of 'x'."))
        cil = Float64.(collect(ci_lb)); ciu = Float64.(collect(ci_ub))
        vi_ = [isnan(cil[i]) || isnan(ciu[i]) ? NaN : 1.0 for i in 1:k]
    else
        if vi === nothing
            sei === nothing && throw(ArgumentError("Must specify either 'vi', 'sei', or ('ci.lb','ci.ub')."))
            vi_ = Float64.(collect(sei)) .^ 2
        else
            vi_ = Float64.(collect(vi))
        end
        length(vi_) == k || throw(ArgumentError("Length of 'vi' (or 'sei') does not match the length of 'x'."))
        crit = _qnorm_upper(lvl / 2)
        cil = yi .- crit .* sqrt.(vi_); ciu = yi .+ crit .* sqrt.(vi_)
    end
    local pil::Vector{Float64}, piu::Vector{Float64}
    if pi_lb !== nothing && pi_ub !== nothing
        length(pi_lb) == length(pi_ub) || throw(ArgumentError("Length of 'pi.lb' and 'pi.ub' are not the same."))
        length(pi_lb) == k || throw(ArgumentError("Length of ('pi.lb', 'pi.ub') does not match the length of 'x'."))
        pil = Float64.(collect(pi_lb)); piu = Float64.(collect(pi_ub))
    else
        ps != "line" && throw(ArgumentError("Cannot add prediction interval if 'pi.lb' and 'pi.ub' are unspecified."))
        pil = fill(NaN, k); piu = fill(NaN, k)
    end
    rowsv = rows === nothing ? collect(Float64, -1:-1:-k) : (rows isa Real ? collect(float(rows):-1:(float(rows) - k + 1)) : collect(Float64, rows))
    if ps == "line"
        length(rowsv) == k || throw(ArgumentError("Length of the 'rows' argument ($(length(rowsv))) does not correspond to the number of polygons to be plotted ($k)."))
    else
        length(rowsv) == 1 && (rowsv = [rowsv[1], rowsv[1] - 1])
    end
    yivi_na = [isnan(yi[i]) || isnan(vi_[i]) for i in 1:k]
    if any(yivi_na)
        nn = .!yivi_na
        yi = yi[nn]; vi_ = vi_[nn]; cil = cil[nn]; ciu = ciu[nn]; pil = pil[nn]; piu = piu[nn]
        ps == "line" && (mlabv = mlabv[nn])
        if ps == "line"
            rows_new = copy(rowsv); rows_na = rowsv[yivi_na]
            for j in eachindex(rows_na)
                sel = rowsv .<= rows_na[j]
                rows_new[sel] .+= 1
            end
            rowsv = rows_new[nn]
        end
    end
    k = length(yi)
    k == 0 && throw(ErrorException("Processing terminated since k = 0."))
    yi_utransf = copy(yi)
    pil0 = copy(pil); piu0 = copy(piu)
    if transf_f isa Function
        yi = _w3_sapply(transf_f, yi, targs_); cil = _w3_sapply(transf_f, cil, targs_); ciu = _w3_sapply(transf_f, ciu, targs_)
        pil = _w3_sapply(transf_f, pil, targs_); piu = _w3_sapply(transf_f, piu, targs_)
    end
    cil, ciu = _w3_psort(cil, ciu)
    pil, piu = _w3_psort(pil, piu)
    if olimv !== nothing
        yi = _w3_applyolim(yi, olimv); cil = _w3_applyolim(cil, olimv); ciu = _w3_applyolim(ciu, olimv)
        pil = _w3_applyolim(pil, olimv); piu = _w3_applyolim(piu, olimv)
    end
    usr = r.usr
    height = usr[4] - usr[3]
    cex_adj = min(1.0, 20 / height)
    xlim_ = usr[1:2]
    cex === nothing && (cexv = (cexv === nothing ? 1.0 : cexv))
    # NB: R: if (is.null(cex)) cex <- par("cex") * cex.adj, where cex is first taken from forest's value if missing(cex).
    # Here cexv holds forest's cex (or the user's); only when no forest call was made R uses par("cex") * cex.adj.
    if cex === nothing && _w3_env(:cex) === nothing
        cexv = 1.0 * cex_adj
    end
    textposv = textpos === nothing ? _w3_env(:textpos, xlim_) : Float64.(collect(textpos))
    length(textposv) == 2 || throw(ArgumentError("Argument 'textpos' must be of length 2."))
    isnan(textposv[1]) && (textposv[1] = xlim_[1]); isnan(textposv[2]) && (textposv[2] = xlim_[2])
    # alim NULL behaves as in R: comparisons with NULL give logical(0)
    alim_ = alimv === nothing ? [-Inf, Inf] : alimv
    if annotate_
        local cols::Vector{Vector{Float64}}
        pstyle2 = ps in ("line2", "polygon", "diamond", "bar", "shade", "dist")
        if atransf_f isa Function
            f(v) = _w3_sapply(atransf_f, v, targs_)
            cols = pstyle2 ? [f(vcat(yi, NaN)), f(vcat(cil, pil)), f(vcat(ciu, piu))] : [f(yi), f(cil), f(ciu)]
            cols[2], cols[3] = _w3_psort(cols[2], cols[3])
        else
            cols = pstyle2 ? [vcat(yi, NaN), vcat(cil, pil), vcat(ciu, piu)] : [yi, cil, ciu]
        end
        annotext, _ = _w3_annotext(cols, dig1, width_, asym)
        pstyle2 && (annotext[2] = replace(annotext[2], "NA" => ""))
        annotext = [replace(replace(s, "-" => asym[4]), " " => asym[5]) for s in annotext]
        if pstyle2
            text!(r, textposv[1 + 1], [rowsv[1], rowsv[2]] .+ rowadjv[2], annotext; pos=2.0, cex=cexv)
        else
            text!(r, textposv[2], rowsv .+ rowadjv[2], annotext; pos=2.0, cex=cexv)
        end
    end
    colx = _w3_cexp(colv, k)
    borderx = _w3_cexp(borderv, k)
    lcolx = _w3_cexp(lcolv, k)
    pl = _W3_POLYLEN
    local polheight::Vector{Float64}
    if constarea
        area = (ciu .- cil) .* ((height / 100) * cexv * ef[1])
        area = area ./ minimum(filter(!isnan, area))
        polheight = (height / 100) * cexv * ef[3] ./ area
    else
        polheight = fill((height / 100) * cexv * ef[3], k)
    end
    ciendheight = height / 150 * cexv * ef[1]
    arrowwidth = 1.4 / 100 * cexv * (xlim_[2] - xlim_[1])
    arrowheight = height / 150 * cexv * ef[2]
    barheight = min(0.25, height / 150 * cexv * ef[4])
    pipolheight = (height / 100) * cexv * ef[4]
    for i in 1:k
        if ps == "line" || ps == "line2"
            segments!(r, max(pil[i], alim_[1]), rowsv[i], min(piu[i], alim_[2]), rowsv[i]; lty=ltyv[1], col=lcolx[i])
            if !isnan(pil[i])
                if pil[i] >= alim_[1]
                    segments!(r, pil[i], rowsv[i] - ciendheight, pil[i], rowsv[i] + ciendheight; lty=ltyv[2], col=lcolx[i])
                else
                    ax, ay = _w3_arrow_xy(:l, alim_, arrowwidth, rowsv[i], arrowheight)
                    polygon!(r; x=ax, y=ay, col=lcolx[i], border=lcolx[i])
                end
            end
            if !isnan(piu[i])
                if piu[i] <= alim_[2]
                    segments!(r, piu[i], rowsv[i] - ciendheight, piu[i], rowsv[i] + ciendheight; lty=ltyv[2], col=lcolx[i])
                else
                    ax, ay = _w3_arrow_xy(:r, alim_, arrowwidth, rowsv[i], arrowheight)
                    polygon!(r; x=ax, y=ay, col=lcolx[i], border=lcolx[i])
                end
            end
        end
        if ps in ("polygon", "diamond")
            poladds = [j * (pipolheight / (pl - 1)) for j in 0:pl-1]
            xs = vcat(_w3_seq(pil[i], yi[i], pl), _w3_seq(yi[i], piu[i], pl), _w3_seq(piu[i], yi[i], pl), _w3_seq(yi[i], pil[i], pl))
            ys = vcat(rowsv[2] .+ poladds, rowsv[2] + pipolheight .- poladds, rowsv[2] .- poladds, rowsv[2] - pipolheight .+ poladds)
            sel = (xs .> alim_[1]) .& (xs .< alim_[2])
            polygon!(r; x=xs[sel], y=ys[sel], col=colv[2], border=borderv[2])
        end
        if ps == "bar"
            if pil[i] >= alim_[1]
                rect!(r, pil[i], rowsv[2] - barheight, yi[i], rowsv[2] + barheight; col=colv[2], border=borderv[2])
            else
                rect!(r, alim_[1] + arrowwidth, rowsv[2] - barheight, yi[i], rowsv[2] + barheight; col=colv[2], border=borderv[2])
                ax, ay = _w3_arrow_xy(:l, alim_, arrowwidth, rowsv[2], barheight)
                polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
            end
            if piu[i] <= alim_[2]
                rect!(r, piu[i], rowsv[2] - barheight, yi[i], rowsv[2] + barheight; col=colv[2], border=borderv[2])
            else
                rect!(r, alim_[2] - arrowwidth, rowsv[2] - barheight, yi[i], rowsv[2] + barheight; col=colv[2], border=borderv[2])
                ax, ay = _w3_arrow_xy(:r, alim_, arrowwidth, rowsv[2], barheight)
                polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
            end
        end
        if ps == "shade"
            pse_i = pi_se !== nothing ? pi_se : (isnan(pil0[i]) || isnan(piu0[i]) ? nothing :
                    (piu0[i] - pil0[i]) / (2 * (pi_dist == "norm" ? _qnorm_upper(pilevel / 2) : quantile(TDist(pi_ddf), 1 - pilevel / 2))))
            pse_i === nothing && throw(ErrorException("Cannot extract the SE of the prediction interval."))
            if transf_f isa Function
                transf_f === exp || throw(NotImplementedInPort("addpoly_default: shade with transf other than exp is not ported."))
            end
            (pi_dist != "norm" && pi_ddf <= 1) && throw(ErrorException("Cannot draw/shade the predictive distribution when df <= 1."))
            xlen = 10000
            qlo = pilevel / 2; qhi = 1 - pilevel / 2
            local xs, ys
            if predlim === nothing || ps == "shade"
                if pi_dist == "norm"
                    c1 = quantile(Normal(yi_utransf[i], pse_i), qlo); c2 = quantile(Normal(yi_utransf[i], pse_i), qhi)
                    xs = _w3_seq(c1, c2, xlen)
                    ys = [_w3_dnorm_mean(v, yi_utransf[i], pse_i) for v in xs]
                else
                    td = TDist(pi_ddf)
                    c1 = quantile(td, qlo) * pse_i + yi_utransf[i]; c2 = quantile(td, qhi) * pse_i + yi_utransf[i]
                    xs = _w3_seq(c1, c2, xlen)
                    ys = [pdf(td, (v - yi_utransf[i]) / pse_i) / pse_i for v in xs]
                end
            end
            if transf_f isa Function
                xs = _w3_sapply(transf_f, xs)
                ys = ys ./ xs
            end
            intensity = 1 .- (ys .- minimum(ys)) ./ (maximum(ys) - minimum(ys))
            sel = (xs .>= alim_[1]) .& (xs .<= alim_[2])
            olimv !== nothing && (sel = sel .& ((xs .> olimv[1]) .& (xs .< olimv[2])))
            ys = ys[sel]; xs = xs[sel]; intensity = intensity[sel]
            f = _w3_colorramp([String(colv[2]), String(colv[3])])
            rectcol = Any[(v = f(t); any(isnan, v) ? missing : _w3_rgb255(v...)) for t in intensity]
            rect!(r, xs[2:end], rowsv[2] - barheight, xs[1:end-1], rowsv[2] + barheight; col=rectcol, border=rectcol)
        end
        xs, ys = _w3_diamond(cil[i], yi[i], ciu[i], rowsv[i], polheight[i], alim_)
        polygon!(r; x=xs, y=ys, col=colx[i], border=borderx[i])
        if mlabv !== nothing
            text!(r, textposv[1], rowsv[i] + rowadjv[1], mlabv[min(i, length(mlabv))]; pos=4.0, cex=cexv)
            ps in ("line2", "polygon", "diamond", "bar", "shade", "dist") && text!(r, textposv[1], rowsv[2] + rowadjv[1], mlabv[2]; pos=4.0, cex=cexv)
        end
    end
    (trace=r.calls, rec=r)
end

_w3_dnorm_mean(x, mu, sd) = (z = (x - mu) / sd; exp(-0.5 * z * z) * (1 / sqrt(2π)) / sd)

"""
    addpoly_rma(x; row=-2, level, annotate, addpred=false, predstyle, ..., rec) -> NamedTuple

Port of R's `addpoly.rma()`: adds a polygon for the estimate of an intercept-only `RmaUni`/`RmaMh`/`RmaPeto` fit
(from `predict`, so Knapp-Hartung CIs are respected) to the forest plot recorded in `rec`.
"""
function addpoly_rma(x::Union{RmaUni,RmaMh,RmaPeto}; row=-2, level=nothing, annotate=nothing, addpred=false, predstyle=nothing,
                     predlim=nothing, digits=nothing, width=nothing, mlab=nothing, transf=nothing, atransf=nothing,
                     targs=nothing, efac=nothing, col=nothing, border=nothing, lty=nothing, cex=nothing, rec=nothing, kwargs...)
    x isa RmaUni && !x.int_only && throw(ErrorException("Fitted model should not contain moderators."))
    if predstyle !== nothing
        addpred = true
    end
    lvl = level === nothing ? x.level : _level(level)
    local beta, cil, ciu, pil, piu
    pse = nothing; pdist = "norm"
    if x isa RmaUni
        pr = predict(x; level=lvl)
        beta = pr.pred[1]; cil = pr.ci_lb[1]; ciu = pr.ci_ub[1]
        if addpred
            pil = pr.pi_lb[1]; piu = pr.pi_ub[1]
            pdist = x.test == "z" ? "norm" : "t"
        else
            pil = NaN; piu = NaN
        end
    else
        beta = x.beta; cil = x.ci_lb; ciu = x.ci_ub; pil = NaN; piu = NaN
    end
    fe = x.method in ("FE", "EE", "CE")
    mlab_ = mlab === nothing ? (fe ? (x.method == "FE" ? "Fixed-Effect Model" : x.method == "EE" ? "Equal-Effects Model" : "Common-Effect Model") : "Random-Effects Model") : mlab
    pdf_ = (x isa RmaUni && addpred && pdist != "norm") ? Float64(x.k - x.p) : Inf
    addpoly_default([beta]; ci_lb=[cil], ci_ub=[ciu], pi_lb=[pil], pi_ub=[piu], rows=row, level=lvl, annotate=annotate,
                    predstyle=predstyle, predlim=predlim, digits=digits, width=width, mlab=mlab_, transf=transf,
                    atransf=atransf, targs=targs, efac=efac, col=col, border=border, lty=lty, cex=cex, rec=rec,
                    pi_se=pse, pi_dist=pdist, pi_ddf=pdf_, kwargs...)
end

"""
    addpoly_predict(p::PredictRma; rows=-2, annotate, addpred=false, predstyle, ..., constarea=false, rec)

Port of R's `addpoly.predict.rma()`.
"""
function addpoly_predict(p; rows=-2, annotate=nothing, addpred=false, predstyle=nothing, predlim=nothing, digits=nothing,
                         width=nothing, mlab=nothing, transf=nothing, atransf=nothing, targs=nothing, efac=nothing,
                         col=nothing, border=nothing, lty=nothing, cex=nothing, constarea::Bool=false, rec=nothing, kwargs...)
    if predstyle !== nothing
        addpred = true
    end
    pred = collect(Float64, p.pred)
    if addpred
        pi_lb = collect(Float64, p.pi_lb); pi_ub = collect(Float64, p.pi_ub)
    else
        pi_lb = fill(NaN, length(pred)); pi_ub = fill(NaN, length(pred))
    end
    pse = nothing
    pdist = p.test == "z" ? "norm" : "t"
    addpoly_default(pred; ci_lb=collect(Float64, p.ci_lb), ci_ub=collect(Float64, p.ci_ub), pi_lb=pi_lb, pi_ub=pi_ub, rows=rows,
                    annotate=annotate, predstyle=predstyle, predlim=predlim, digits=digits, width=width, mlab=mlab,
                    transf=transf, atransf=atransf, targs=targs, efac=efac, col=col, border=border, lty=lty, cex=cex,
                    constarea=constarea, rec=rec, pi_se=pse, pi_dist=pdist, kwargs...)
end

# ================================================================================ forest.cumul.rma

"""
    forest_cumul_trace(x; rec, par_cex=1.0, mfrow=(1,1), annotate, header, xlim, alim, olim, ylim, at, steps=5, refline=0,
                       digits=2, width, xlab, ilab, ilab_lab, ilab_xpos, ilab_pos, transf, atransf, targs, rows, efac=1,
                       pch=15, psize=1, col, colci, shade, colshade, lty, cex, cex_lab, cex_axis, top=3, ...) -> NamedTuple

Port of R's `forest.cumul.rma()` for the list returned by [`w3_cumul`](@ref).
"""
function forest_cumul_trace(x; rec=nothing, par_cex::Real=1.0, mfrow=(1, 1), annotate::Bool=true, header=true,
                            xlim=nothing, alim=nothing, olim=nothing, ylim=nothing, at=nothing, steps::Int=5, refline=0,
                            digits=2, width=nothing, xlab=nothing, ilab=nothing, ilab_lab=nothing, ilab_xpos=nothing,
                            ilab_pos=nothing, transf=nothing, atransf=nothing, targs=nothing, rows=nothing, efac=1,
                            pch=15, psize=1, col=nothing, colci=nothing, shade=nothing, colshade=nothing, lty=nothing,
                            cex=nothing, cex_lab=nothing, cex_axis=nothing, top=3, rowadj=nothing, textpos=nothing,
                            annosym=nothing, xlabadj=nothing, xlabfont=1, at_lab=nothing, draw::Bool=false, file=nothing)
    r = rec === nothing ? Recorder() : rec
    (transf isa Function && atransf isa Function) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    transf_f = transf isa Function ? transf : nothing
    atransf_f = atransf isa Function ? atransf : nothing
    yi = collect(Float64, x.estimate)
    lvl = _level(x.level)
    digv = _w3_digits3(digits)
    length(digits isa AbstractVector ? digits : [digits]) == 1 && (digv = Any[digv[1], digv[1], digv[1]])
    dig1 = _w3_dig(digv[1]); dig2 = _w3_dig(digv[2])
    colv = col === nothing ? "black" : col
    colciv = colci === nothing ? colv : colci
    colshadev = colshade === nothing ? _grey(-0.1) : colshade
    ltyv = lty === nothing ? ["solid", "solid"] : (v = collect(Any, lty isa AbstractVector ? lty : [lty]); length(v) == 1 ? Any[v[1], "solid"] : v)
    ef = Float64[float(e) for e in (efac isa AbstractVector ? (length(efac) == 1 ? fill(efac[1], 4) : efac) : fill(efac, 4))]
    ne = efac isa AbstractVector ? length(efac) : 1
    ne == 2 && (ef = Float64[ef[1], ef[2], 1, 1])
    ne == 3 && (ef = ef[[1, 2, 3, 3]])
    ef = [e == 0 ? NaN : e for e in ef]
    asym = _w3_annosym(annosym)
    measure = x.measure
    estlab = _setlab(measure, transf_f, atransf_f, 3; short=true)
    header_right = string(estlab, asym[1], _pct(lvl, dig1), "% CI", asym[3])
    header_left = "Study"
    if header isa Bool
        header || (header_left = nothing; header_right = nothing)
    else
        header_left = header[1]; length(header) > 1 && (header_right = header[2])
    end
    annotate || (header_right = nothing)
    if olim !== nothing
        olim = sort(Float64.(collect(olim)))
    end
    rowadjv = rowadj === nothing ? [0.0, 0.0, 0.0] : (v = Float64.(rowadj isa AbstractVector ? rowadj : [rowadj]); length(v) == 1 ? [v[1], v[1], 0.0] : length(v) == 2 ? [v[1], v[2], 0.0] : v)
    xlabadjv = xlabadj === nothing ? [NaN, NaN] : (v = Float64.(xlabadj isa AbstractVector ? xlabadj : [xlabadj]); length(v) == 1 ? [v[1], 1 - v[1]] : v)
    xlabfontv = xlabfont isa AbstractVector ? Float64.(xlabfont) : [float(xlabfont)]
    vi = collect(Float64, x.se) .^ 2
    ci_lb = collect(Float64, x.ci_lb); ci_ub = collect(Float64, x.ci_ub)
    k = length(yi)
    slab_null = x.slab_null
    if slab_null
        slabv = ["+ Study " * string(i) for i in x.ids]
        slabv[1] = "Study " * string(x.ids[1])
    else
        slabv = ["+ " * string(s) for s in x.slab]
        slabv[1] = string(x.slab[1])
    end
    ilabm = nothing
    if ilab !== nothing
        ilabm = ilab isa AbstractMatrix ? Matrix{Any}(ilab) : reshape(collect(Any, ilab), :, 1)
        size(ilabm, 1) == k || throw(ArgumentError("Length of the 'ilab' argument ($(size(ilabm, 1))) does not correspond to the number of outcomes ($k)."))
    end
    pchv = _w3_expand1(pch, k, "pch"); psizev = _w3_expand1(psize, k, "psize")
    colx = _w3_expand1(colv, k, "col"); colcix = _w3_expand1(colciv, k, "colci")
    shade_type = "none"; shadev = shade
    if shade isa AbstractString
        shade_type = "character"
        shade in ("zebra", "zebra1", "zebra2", "all") || throw(ArgumentError("Unknown option specified for the 'shade' argument."))
    elseif shade isa Bool
        shade_type = "character"; shadev = "zebra"
    elseif shade isa AbstractVector{Bool}
        shade_type = "logical"
    elseif shade isa AbstractVector{<:Real} || shade isa Real
        shade_type = "numeric"; shadev = collect(Float64, shade isa Real ? [shade] : shade)
    end
    rowsv = rows === nothing ? collect(Float64, k:-1:1) : (rows isa Real ? collect(float(rows):-1:(float(rows) - k + 1)) : collect(Float64, rows))
    length(rowsv) == k || throw(ArgumentError("Length of the 'rows' argument ($(length(rowsv))) does not correspond to the number of outcomes ($k)."))
    rv = collect(k:-1:1)
    yi = yi[rv]; vi = vi[rv]; ci_lb = ci_lb[rv]; ci_ub = ci_ub[rv]; slabv = slabv[rv]
    ilabm === nothing || (ilabm = ilabm[rv, :])
    pchv = pchv[rv]; psizev = psizev[rv]; colx = colx[rv]; colcix = colcix[rv]; rowsv = rowsv[rv]
    shade_type == "logical" && (shadev = shadev[rv])
    yivi_na = [isnan(yi[i]) || isnan(vi[i]) for i in 1:k]
    if any(yivi_na)
        nn = .!yivi_na
        yi = yi[nn]; vi = vi[nn]; ci_lb = ci_lb[nn]; ci_ub = ci_ub[nn]; slabv = slabv[nn]
        ilabm === nothing || (ilabm = ilabm[nn, :])
        pchv = pchv[nn]; psizev = psizev[nn]; colx = colx[nn]; colcix = colcix[nn]
        shade_type == "logical" && (shadev = shadev[nn])
        rows_new = copy(rowsv); rows_na = rowsv[yivi_na]
        for j in eachindex(rows_na)
            rows_new[rowsv .>= rows_na[j]] .-= 1
        end
        rowsv = rows_new[nn]
    end
    k = length(yi)
    if transf_f !== nothing
        yi = _w3_sapply(transf_f, yi, targs); ci_lb = _w3_sapply(transf_f, ci_lb, targs); ci_ub = _w3_sapply(transf_f, ci_ub, targs)
    end
    ci_lb, ci_ub = _w3_psort(ci_lb, ci_ub)
    if olim !== nothing
        yi = _w3_applyolim(yi, olim); ci_lb = _w3_applyolim(ci_lb, olim); ci_ub = _w3_applyolim(ci_ub, olim)
    end
    if at !== nothing
        any(isnan, at) && throw(ArgumentError("Argument 'at' cannot contain NAs."))
        any(isinf, at) && throw(ArgumentError("Argument 'at' cannot contain +-Inf values."))
    end
    cmin = minimum(filter(!isnan, ci_lb)); cmax = maximum(filter(!isnan, ci_ub))
    alim_spec = true
    local alimv::Vector{Float64}
    if alim === nothing
        if at === nothing
            pp = _r_pretty(cmin, cmax; n=steps - 1)
            alimv = [minimum(pp), maximum(pp)]; alim_spec = false
        else
            alimv = [minimum(at), maximum(at)]
        end
    else
        alimv = Float64.(alim)
    end
    alimv = sort(alimv)[1:2]
    local atv::Vector{Float64}
    if at === nothing
        atv = alim_spec ? _w3_seq(alimv[1], alimv[2], steps) : _r_pretty(cmin, cmax; n=steps - 1)
    else
        atv = Float64.(collect(at))
        atv[atv .< alimv[1]] .= alimv[1]; atv[atv .> alimv[2]] .= alimv[2]
        atv = unique(atv)
    end
    at_labv = at_lab === nothing ? w3_fmtx(atransf_f === nothing ? atv : _w3_sapply(atransf_f, atv, targs), dig2; drop0=_w3_isint(digv[2])) : String.(at_lab)
    ncol_ilab = ilabm === nothing ? 0 : size(ilabm, 2)
    area_slab = slab_null ? 25.0 : 40.0
    area_anno = annotate ? 25.0 : 10.0
    iadd = 5
    area_slab += iadd * ncol_ilab
    area_forest = 100 + iadd * ncol_ilab - area_slab - area_anno
    area_slab /= (100 + iadd * ncol_ilab); area_anno /= (100 + iadd * ncol_ilab); area_forest /= (100 + iadd * ncol_ilab)
    mult_l = area_slab / area_forest; mult_r = area_anno / area_forest
    local xlimv::Vector{Float64}
    if xlim === nothing
        f1 = cmin < alimv[1] ? alimv[1] : cmin
        f2 = cmax > alimv[2] ? alimv[2] : cmax
        rng = f2 - f1
        xlimv = [round(v; digits=dig2) for v in [f1 - rng * mult_l, f2 + rng * mult_r]]
    else
        length(xlim) == 2 || throw(ArgumentError("Argument 'xlim' must be of length 2."))
        xlimv = Float64.(xlim)
    end
    sort!(xlimv)
    textposv = textpos === nothing ? copy(xlimv) : Float64.(collect(textpos))
    isnan(textposv[1]) && (textposv[1] = xlimv[1]); isnan(textposv[2]) && (textposv[2] = xlimv[2])
    maxrow = maximum(filter(!isnan, rowsv))
    ylimv = ylim === nothing ? [0.0, maxrow + top] : (length(ylim) == 1 ? [float(ylim[1]), maxrow + top] : sort(Float64.(collect(ylim))))
    plot!(r, NaN, NaN; xlim=xlimv, ylim=ylimv, xlab="", ylab="", yaxt="n", xaxt="n", xaxs="i", yaxs="i", bty="n")
    if shade_type == "character"
        shadev = shadev in ("zebra", "zebra1") ? [isodd(i) for i in 1:k] : shadev == "zebra2" ? [iseven(i) for i in 1:k] : fill(true, k)
        shade_type = "logical"
    end
    if shade_type == "logical"
        for i in 1:k
            shadev[i] && rect!(r, xlimv[1], rowsv[i] - 0.5, xlimv[2], rowsv[i] + 0.5; border=colshadev, col=colshadev)
        end
    end
    if shade_type == "numeric"
        for s in shadev
            rect!(r, xlimv[1], s - 0.5, xlimv[2], s + 0.5; border=colshadev, col=colshadev)
        end
    end
    abline!(r; h=ylimv[2] - (top - 1), lty=ltyv[2])
    usr = r.usr
    refline isa Real && segments!(r, refline, usr[3], refline, ylimv[2] - (top - 1); lty="dotted")
    height = usr[4] - usr[3]
    local cexv, cex_labv, cex_axisv
    if cex === nothing
        cex_adj = _w3_cexadj(k, height; par_cex=par_cex, mfrow=mfrow)
        cexv = par_cex * cex_adj
        cex_labv = cex_lab === nothing ? par_cex * cex_adj : float(cex_lab)
        cex_axisv = cex_axis === nothing ? par_cex * cex_adj : float(cex_axis)
    else
        cexv = float(cex)
        cex_labv = cex_lab === nothing ? par_cex * cexv : float(cex_lab)
        cex_axisv = cex_axis === nothing ? cexv : float(cex_axis)
    end
    axis!(r; side=1.0, at=atv, labels=at_labv, var"cex.axis"=cex_axisv)
    xlab_v = xlab === nothing ? [_setlab(measure, transf_f, atransf_f, 2)] : collect(String, xlab isa AbstractString ? [xlab] : xlab)
    mid = minimum(atv) + (maximum(atv) - minimum(atv)) / 2
    if length(xlab_v) == 1
        mtext!(r, xlab_v[1]; side=1.0, at=mid, line=2.5, cex=cex_labv, font=xlabfontv[1])
    elseif length(xlab_v) == 2
        mtext!(r, xlab_v[1]; side=1.0, at=minimum(atv), line=2.5, cex=cex_labv, adj=xlabadjv[1], font=xlabfontv[1])
        mtext!(r, xlab_v[2]; side=1.0, at=maximum(atv), line=2.5, cex=cex_labv, adj=xlabadjv[2], font=xlabfontv[1])
    else
        mtext!(r, xlab_v[1]; side=1.0, at=minimum(atv), line=2.5, cex=cex_labv, adj=xlabadjv[1], font=xlabfontv[1])
        mtext!(r, xlab_v[2]; side=1.0, at=mid, line=2.5, cex=cex_labv, font=length(xlabfontv) >= 2 ? xlabfontv[2] : xlabfontv[1])
        mtext!(r, xlab_v[3]; side=1.0, at=maximum(atv), line=2.5, cex=cex_labv, adj=xlabadjv[2], font=xlabfontv[1])
    end
    ciendheight = height / 150 * cexv * ef[1]
    arrowwidth = 1.4 / 100 * cexv * (xlimv[2] - xlimv[1])
    arrowheight = height / 150 * cexv * ef[2]
    _w3_ci_ends!(r, yi, vi, ci_lb, ci_ub, rowsv, colcix, alimv, ltyv[1], ciendheight, arrowwidth, arrowheight)
    text!(r, textposv[1], rowsv .+ rowadjv[1], slabv; pos=4.0, cex=cexv, col=colx)
    ilab_xposv = ilab_xpos; ilab_posv = ilab_pos
    if ilabm !== nothing
        if ilab_xposv === nothing
            dist = cmin - xlimv[1]
            ilab_xposv = ncol_ilab == 1 ? [xlimv[1] + dist * 0.75] : ncol_ilab == 2 ? xlimv[1] .+ dist .* [0.65, 0.85] :
                         ncol_ilab == 3 ? xlimv[1] .+ dist .* [0.60, 0.75, 0.90] : _w3_seq(xlimv[1] + dist * 0.5, xlimv[1] + dist * 0.9, ncol_ilab)
        end
        length(ilab_xposv) == ncol_ilab || throw(ArgumentError("Number of 'ilab' columns ($ncol_ilab) does not match the length of the 'ilab.xpos' argument ($(length(ilab_xposv)))."))
        (ilab_posv !== nothing && !(ilab_posv isa AbstractVector)) && (ilab_posv = fill(ilab_posv, ncol_ilab))
        (ilab_posv !== nothing && length(ilab_posv) == 1) && (ilab_posv = fill(ilab_posv[1], ncol_ilab))
        for l in 1:ncol_ilab
            kw = (; pos=ilab_posv === nothing ? nothing : float(ilab_posv[l]), cex=cexv)
            text!(r, ilab_xposv[l], rowsv .+ rowadjv[3], [string(v) for v in ilabm[:, l]]; kw...)
            if ilab_lab !== nothing
                kw2 = (; pos=ilab_posv === nothing ? nothing : float(ilab_posv[l]), font=2.0, cex=cexv)
                text!(r, ilab_xposv[l], ylimv[2] - (top - 1) + 1 + rowadjv[3], string(ilab_lab[l]); kw2...)
            end
        end
    end
    local width_out = nothing
    if annotate
        local cols::Vector{Vector{Float64}}
        if atransf_f !== nothing
            cols = [_w3_sapply(atransf_f, yi, targs), _w3_sapply(atransf_f, ci_lb, targs), _w3_sapply(atransf_f, ci_ub, targs)]
            cols[2], cols[3] = _w3_psort(cols[2], cols[3])
        else
            cols = [yi, ci_lb, ci_ub]
        end
        annotext, width_out = _w3_annotext(cols, dig1, width, asym)
        annotext[occursin.("NA", annotext)] .= ""
        annotext = [replace(replace(s, "-" => asym[4]), " " => asym[5]) for s in annotext]
        text!(r, textposv[2], rowsv .+ rowadjv[2], annotext; pos=2.0, cex=cexv, col=colx)
    end
    for i in 1:k
        isnan(yi[i]) && continue
        (yi[i] >= alimv[1] && yi[i] <= alimv[2]) && points!(r; x=yi[i], y=rowsv[i], pch=pchv[i], cex=cexv * psizev[i], col=colx[i])
    end
    text!(r, textposv[1], ylimv[2] - (top - 1) + 1 + rowadjv[1], header_left === nothing ? missing : header_left; pos=4.0, font=2.0, cex=cexv)
    text!(r, textposv[2], ylimv[2] - (top - 1) + 1 + rowadjv[2], header_right === nothing ? missing : header_right; pos=2.0, font=2.0, cex=cexv)
    res = (xlim=r.usr[1:2], alim=alimv, at=atv, ylim=ylimv, rows=rowsv, cex=cexv, cex_lab=cex_labv, cex_axis=cex_axisv,
           ilab_xpos=ilab_xposv, ilab_pos=ilab_posv, textpos=textposv)
    _W3_FOREST_ENV[] = Dict{Symbol,Any}(:xlim => res.xlim, :alim => alimv, :at => atv, :ylim => ylimv, :rows => rowsv,
        :cex => cexv, :textpos => textposv, :level => lvl, :annotate => annotate, :digits => digv[1], :width => width_out,
        :transf => transf_f, :atransf => atransf_f, :targs => targs, :olim => olim, :efac => ef, :rowadj => rowadjv,
        :fonts => nothing, :annosym => asym)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    merge(res, (trace=r.calls, rec=r, fig=fig))
end
