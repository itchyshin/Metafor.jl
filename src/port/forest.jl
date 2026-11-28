# SPDX-License-Identifier: GPL-2.0-or-later
#
# Slice S4: forest() for rma.uni objects.
# Ported from metafor R/forest.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer.
# See PROVENANCE-S4S7.md. The layout values R returns (xlim, alim, at, ylim, rows, cex, textpos, areas,
# ...) are the parity target; the figure is drawn with CairoMakie (loaded on demand) and re-creates the
# same layout, it is not a pixel copy of R's base graphics.

_applyolim(v::AbstractVector, olim) = [isnan(e) ? e : clamp(e, olim[1], olim[2]) for e in v]
_applyolim(v::Real, olim) = isnan(v) ? v : clamp(v, olim[1], olim[2])

# R: .expand1(): scalar -> repeated; otherwise must be of length n
function _expand1(v, n, name)
    (v isa AbstractString || !(v isa AbstractVector)) && return fill(v, n)
    length(v) == 1 && return fill(v[1], n)
    length(v) == n || throw(ArgumentError("Length of the '$name' argument ($(length(v))) does not correspond to the size of the original dataset ($n)."))
    collect(v)
end

"""
    forest(x::RmaUni; annotate=true, addfit=true, addpred=false, predstyle="line", showweights=false,
           header=true, xlim, alim, olim, ylim, at, steps=5, level, refline=0, digits=2, width, xlab,
           slab, mlab, ilab, ilab_lab, ilab_xpos, ilab_pos, order, transf, atransf, targs, rows,
           efac=1, pch=15, psize, plim=(0.5,1.5), colout="black", colci, col, border, shade, colshade,
           lty, cex, cex_lab, cex_axis, textpos, top=3, rowadj=0, annosym, at_lab, decreasing=false,
           predtype="default", draw=true, file=nothing) -> NamedTuple

Port of R's `forest.rma()`. Returns a `NamedTuple` with R's returned list (`xlim`, `alim`, `at`, `ylim`,
`rows`, `cex`, `cex_lab`, `cex_axis`, `ilab_xpos`, `ilab_pos`, `textpos`, `areas`) plus `fig`. The study
labels and annotation strings are returned as `slab` and `annotext`. `ilab` columns, `order`, `slab`
need the length of the original data set (`k_all`) as in R. With `draw=true` CairoMakie is loaded on
demand (without it a warning is issued and only the layout is returned); `file` saves the figure.

Differences from R: `cex` is only reduced automatically for long plots (R measures `strheight("O")` on
the active 7 x 7 inch device; here that height is a fixed approximation, which only matters for more
than about 35 rows); the default study labels `"Study i"` are used when the model was fitted without
`slab` (detected as labels equal to the row ids); vectors for `pch`, `psize`, `colout`, `colci` and
`shade=` logical/numeric vectors are not ported; `predstyle` `"shade"`/`"dist"`, `preddist`, `fonts`,
`tabfig` and rma.mv / selection-model objects are not ported.
"""
function forest(x::RmaUni; annotate::Bool=true, addfit::Bool=true, addpred=false, predstyle::AbstractString="line",
                showweights::Bool=false, header=true, xlim=nothing, alim=nothing, olim=nothing, ylim=nothing,
                at=nothing, steps::Int=5, level=nothing, refline=0, digits=2, width=nothing, xlab=nothing,
                slab=nothing, mlab=nothing, ilab=nothing, ilab_lab=nothing, ilab_xpos=nothing, ilab_pos=nothing,
                order=nothing, transf=nothing, atransf=nothing, targs=nothing, rows=nothing, efac=1,
                pch=15, psize=nothing, plim=(0.5, 1.5), colout="black", colci=nothing, col=nothing, border=nothing,
                shade=nothing, colshade=nothing, lty=nothing, cex=nothing, cex_lab=nothing, cex_axis=nothing,
                textpos=nothing, top=3, rowadj=0, annosym=nothing, at_lab=nothing, decreasing::Bool=false,
                predtype::AbstractString="default", draw::Bool=true, file=nothing)
    (transf !== nothing && atransf !== nothing) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    predstyle in ("line", "line2", "polygon", "diamond", "bar", "shade", "dist") ||
        throw(ArgumentError("'predstyle' should be one of line, line2, polygon, diamond, bar, shade, dist"))
    predstyle in ("shade", "dist") && throw(NotImplementedInPort("predstyle='$predstyle' is not ported."))
    addpred === false && predstyle != "line" && (addpred = true)
    addpred isa Bool || throw(NotImplementedInPort("addpred with inner-factor levels needs rma.mv (not ported)."))
    predtype == "default" || throw(NotImplementedInPort("predtype='$predtype' is not ported."))
    for (nm, v) in (("pch", pch), ("psize", psize), ("colout", colout), ("colci", colci))
        v isa AbstractVector && length(v) > 1 && throw(NotImplementedInPort("vector '$nm' is not ported."))
    end
    shade isa AbstractVector && !(shade isa AbstractString) && throw(NotImplementedInPort("vector 'shade' is not ported."))
    lvl = _level(level === nothing ? x.level : level)
    digs = digits isa Integer ? (digits, digits, digits) : length(digits) == 2 ? (digits[1], digits[2], digits[1]) : Tuple(digits)
    ef = efac isa Number ? fill(float(efac), 4) : collect(Float64, efac)
    length(ef) == 2 && (ef = ef[[1, 1, 2, 2]])
    length(ef) == 3 && (ef = ef[[1, 2, 3, 3]])
    ef = [e == 0 ? NaN : e for e in ef]
    as = annosym === nothing ? [" [", ", ", "]", "-", " "] : collect(String, annosym)
    length(as) == 3 && (as = [as; "-"; " "]); length(as) == 4 && (as = [as; " "])
    measure = x.measure
    estlab = _setlab(measure, transf, atransf, 3; short=true)
    header_right = estlab * as[1] * _pct(lvl, digs[1]) * "% CI" * as[3]
    if header isa Bool
        header ? (header_left = "Study") : (header_left = nothing; header_right = nothing)
    else
        h = header isa AbstractString ? [header] : collect(String, header)
        header_left = h[1]; length(h) > 1 && (header_right = h[2])
    end
    annotate || (header_right = nothing)
    if olim !== nothing
        length(olim) == 2 || throw(ArgumentError("Argument 'olim' must be of length 2."))
        olim = sort(collect(Float64, olim))
    end
    rowadj = rowadj isa Number ? [float(rowadj), float(rowadj), 0.0] : length(rowadj) == 2 ? [collect(Float64, rowadj); 0.0] : collect(Float64, rowadj)
    lty_ = lty === nothing ? ["solid", "dotted", "solid"] : lty isa AbstractString ? [lty, "dotted", "solid"] : collect(String, lty)
    length(lty_) == 2 && (lty_ = [lty_; "solid"])
    int_only = x.int_only
    colshade === nothing && (colshade = _grey(-0.1))
    col_ = int_only ? (col === nothing ? ["black", _grey(-0.6), _grey(-0.2)] : col isa AbstractString ? [col, _grey(-0.6), _grey(-0.2)] : collect(col)) :
                      (col === nothing ? _grey(-0.2) : col)
    border_ = int_only ? (border === nothing ? ["black", "black"] : border isa AbstractString ? [border, "black"] : collect(border)) :
                         (border === nothing ? _grey(-0.3) : border)
    colci === nothing && (colci = colout)

    # ----- extract data
    yi = copy(x.yi_f); vi = copy(x.vi_f); X = copy(x.X_f)
    k = length(yi)
    slab_null = false
    if slab === nothing
        sl = copy(x.slab)
        if sl == string.(x.ids)           # default labels: "Study i" (R: x$slab.null)
            sl = ["Study " * string(i) for i in x.ids]; slab_null = true
        end
    else
        length(slab) == 1 && ismissing(slab[1]) && (slab = fill("", x.k_all))
        length(slab) == x.k_all || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the original dataset ($(x.k_all))."))
        sl = string.(slab)[x.ids]
        all(isempty, sl) && (slab_null = true)
    end
    ilabm = nothing
    if ilab !== nothing
        ilabm = ilab isa AbstractVector ? reshape(collect(ilab), :, 1) : ilab
        size(ilabm, 1) == x.k_all || throw(ArgumentError("Length of the 'ilab' argument ($(size(ilabm, 1))) does not correspond to the size of the original dataset ($(x.k_all))."))
        ilabm = ilabm[x.ids, :]
    end
    shade_type = :none
    if shade isa AbstractString
        shade in ("zebra", "zebra1", "zebra2", "all") || throw(ArgumentError("Unknown option specified for the 'shade' argument."))
        shade_type = :character
    elseif shade === true
        shade = "zebra"; shade_type = :character
    end

    pred_fit = X * x.beta                        # fitted values (NaN where a row of X is missing)
    if int_only
        pred = pred_fit
        pred_ci_lb = fill(NaN, k); pred_ci_ub = fill(NaN, k)
    else
        pr = predict(x; level=lvl)
        pred = pr.pred
        pred_ci_lb = addpred ? pr.pi_lb : pr.ci_lb
        pred_ci_ub = addpred ? pr.pi_ub : pr.ci_ub
    end
    wts = weights(x; na_action=:pass)

    # ----- order
    if order !== nothing
        if order isa AbstractString
            order in ("rev", "est", "obs", "yi", "fit", "prec", "vi", "resid", "rstandard", "abs.resid", "abs.rstandard") ||
                throw(ArgumentError("Unknown 'order' specified."))
            lexo(a, b) = sortperm(collect(zip(a, b)))
            sv = if order == "rev"; collect(k:-1:1)
            elseif order in ("est", "obs", "yi"); sortperm(yi)
            elseif order == "fit"; sortperm(pred)
            elseif order in ("prec", "vi"); lexo(vi, yi)
            elseif order == "resid"; lexo(yi .- pred, yi)
            elseif order == "rstandard"; lexo(invoke(rstandard, Tuple{Rma}, x; na_action=:pass).z, yi)
            elseif order == "abs.resid"; lexo(abs.(yi .- pred), yi)
            else lexo(abs.(invoke(rstandard, Tuple{Rma}, x; na_action=:pass).z), yi) end
        else
            length(order) == x.k_all || throw(ArgumentError("Length of the 'order' argument ($(length(order))) does not correspond to the size of the original dataset ($(x.k_all))."))
            sv = sortperm(collect(order)[x.ids]; rev=decreasing)
        end
        yi = yi[sv]; vi = vi[sv]; X = X[sv, :]; sl = sl[sv]
        ilabm === nothing || (ilabm = ilabm[sv, :])
        pred = pred[sv]; pred_ci_lb = pred_ci_lb[sv]; pred_ci_ub = pred_ci_ub[sv]; wts = wts[sv]
        (shade_type == :logical) && (shade = shade[sv])
    end
    k = length(yi)
    if rows === nothing
        rows = collect(k:-1:1)
    else
        rows = rows isa Number ? collect(Int(rows):-1:(Int(rows) - k + 1)) : collect(Int, rows)
    end
    length(rows) == k || throw(ArgumentError("Length of the 'rows' argument ($(length(rows))) does not correspond to the number of outcomes ($k)."))
    rev = k:-1:1
    yi = yi[rev]; vi = vi[rev]; X = X[rev, :]; sl = sl[rev]; ilabm === nothing || (ilabm = ilabm[rev, :])
    pred = pred[rev]; pred_ci_lb = pred_ci_lb[rev]; pred_ci_ub = pred_ci_ub[rev]; wts = wts[rev]; rows = rows[rev]
    # NAs: na.action = "na.omit" (R default): drop and shift the rows
    na = isnan.(yi) .| isnan.(vi) .| vec(any(isnan.(X); dims=2))
    if any(na)
        keep = .!na
        rows_new = copy(rows); rows_na = rows[na]
        for r in rows_na
            rows_new[rows .>= r] .-= 1
        end
        yi = yi[keep]; vi = vi[keep]; X = X[keep, :]; sl = sl[keep]; ilabm === nothing || (ilabm = ilabm[keep, :])
        pred = pred[keep]; pred_ci_lb = pred_ci_lb[keep]; pred_ci_ub = pred_ci_ub[keep]; wts = wts[keep]
        rows = rows_new[keep]
    end
    k = length(yi)

    crit = _qnorm_upper(lvl / 2)
    ci_lb = yi .- crit .* sqrt.(vi); ci_ub = yi .+ crit .* sqrt.(vi)
    tf(v) = transf === nothing ? v : (targs === nothing ? transf(v) : transf(v, targs))
    if transf !== nothing
        yi = tf.(yi); ci_lb = tf.(ci_lb); ci_ub = tf.(ci_ub)
        pred = tf.(pred); pred_ci_lb = tf.(pred_ci_lb); pred_ci_ub = tf.(pred_ci_ub)
    end
    for (a, b) in ((ci_lb, ci_ub), (pred_ci_lb, pred_ci_ub))
        for i in eachindex(a)
            a[i], b[i] = _psort2(a[i], b[i])
        end
    end
    if olim !== nothing
        yi = _applyolim(yi, olim); ci_lb = _applyolim(ci_lb, olim); ci_ub = _applyolim(ci_ub, olim)
        pred = _applyolim(pred, olim); pred_ci_lb = _applyolim(pred_ci_lb, olim); pred_ci_ub = _applyolim(pred_ci_ub, olim)
    end

    # ----- point sizes
    if psize === nothing
        wi = sqrt.(wts)
        pl = collect(plim)
        length(pl) < 2 && throw(ArgumentError("Argument 'plim' must be of length 2 or 3."))
        fin = filter(!isnan, wi)
        psz = fill(NaN, k)
        if !isnan(pl[1]) && !isnan(pl[2])
            rng = maximum(fin) - minimum(fin)
            psz = rng <= sqrt(eps(Float64)) ? ones(k) : ((wi .- minimum(fin)) ./ rng) .* (pl[2] - pl[1]) .+ pl[1]
        elseif isnan(pl[1]) && !isnan(pl[2])
            psz = wi ./ maximum(fin) .* pl[2]
            length(pl) == 3 && (psz[psz .<= pl[3]] .= pl[3])
        elseif !isnan(pl[1]) && isnan(pl[2])
            psz = wi ./ minimum(fin) .* pl[1]
            length(pl) == 3 && (psz[psz .>= pl[3]] .= pl[3])
        end
        all(isnan, psz) && (psz = ones(k))
    else
        psz = fill(float(psize isa AbstractVector ? psize[1] : psize), k)
    end

    # ----- x-axis limits, ticks, labels
    if at !== nothing
        (any(isnan, at) || any(isinf, at)) && throw(ArgumentError("Argument 'at' cannot contain NAs or +-Inf values."))
    end
    lo_ci = minimum(filter(!isnan, ci_lb)); hi_ci = maximum(filter(!isnan, ci_ub))
    alim_spec = true
    if alim === nothing
        if at === nothing
            pr_ = _r_pretty(lo_ci, hi_ci; n=steps - 1)
            alim = [minimum(pr_), maximum(pr_)]; alim_spec = false
        else
            alim = [minimum(at), maximum(at)]
        end
    else
        length(alim) == 2 || throw(ArgumentError("Argument 'alim' must be of length 2."))
    end
    alim = sort(collect(Float64, alim))
    if at === nothing
        at_ = alim_spec ? collect(range(alim[1], alim[2]; length=steps)) : _r_pretty(lo_ci, hi_ci; n=steps - 1)
    else
        at_ = unique(clamp.(collect(Float64, at), alim[1], alim[2]))
    end
    atf(v) = atransf === nothing ? v : (targs === nothing ? atransf(v) : atransf(v, targs))
    at_labels = at_lab === nothing ? _fmtx(atf.(at_), digs[2]; drop0ifint=true) : at_lab

    ncol_ilab = ilabm === nothing ? 0 : size(ilabm, 2)
    area_slab = slab_null ? 25.0 : 40.0
    area_anno = annotate ? (showweights ? 30.0 : 25.0) : 10.0
    iadd = 5
    area_slab = area_slab + iadd * ncol_ilab
    area_forest = 100 + iadd * ncol_ilab - area_slab - area_anno
    area_slab /= (100 + iadd * ncol_ilab); area_anno /= (100 + iadd * ncol_ilab); area_forest /= (100 + iadd * ncol_ilab)
    mult_l = area_slab / area_forest; mult_r = area_anno / area_forest
    if xlim === nothing
        f1 = lo_ci < alim[1] ? alim[1] : lo_ci
        f2 = hi_ci > alim[2] ? alim[2] : hi_ci
        rng = f2 - f1
        xlim = [round(f1 - rng * mult_l; digits=digs[2]), round(f2 + rng * mult_r; digits=digs[2])]
    else
        length(xlim) == 2 || throw(ArgumentError("Argument 'xlim' must be of length 2."))
    end
    xlim = sort(collect(Float64, xlim))
    tpos = textpos === nothing ? copy(xlim) : collect(Float64, textpos)
    length(tpos) == 2 || throw(ArgumentError("Argument 'textpos' must be of length 2."))
    isnan(tpos[1]) && (tpos[1] = xlim[1]); isnan(tpos[2]) && (tpos[2] = xlim[2])
    maxrow = maximum(rows)
    if ylim === nothing
        ylim = (int_only && addfit) ? [-2.0 - (predstyle == "line" ? 0 : 1), maxrow + top] : [0.0, maxrow + top]
    elseif length(ylim) == 1
        ylim = [float(ylim[1]), maxrow + top]
    else
        ylim = sort(collect(Float64, ylim))
    end

    # ----- cex (R: strheight("O") on a 7 x 7 inch device, margins c(5.1,1.1,3.1,1.1); approximated)
    height = ylim[2] - ylim[1]
    lheight = 0.1197 / (7 - 8.2 * 0.2) * height
    cex_adj = k * lheight > height * 0.8 ? height / (1.25 * k * lheight) : 1.0
    if cex === nothing
        cex = cex_adj
        cex_lab === nothing && (cex_lab = cex_adj)
        cex_axis === nothing && (cex_axis = cex_adj)
    else
        cex_lab === nothing && (cex_lab = cex)
        cex_axis === nothing && (cex_axis = cex)
    end
    ciendheight = height / 150 * cex * ef[1]
    arrowwidth = 1.4 / 100 * cex * (xlim[2] - xlim[1])
    arrowheight = height / 150 * cex * ef[2]
    polheight = (height / 100) * cex * ef[3]
    pipolheight = (height / 100) * cex * ef[4]
    barheight = min(0.25, height / 150 * cex * ef[4])

    # ----- model fit (intercept-only)
    beta = beta_ci_lb = beta_ci_ub = beta_pi_lb = beta_pi_ub = NaN
    mlab_ = nothing
    if addfit && int_only
        pr = predict(x; level=lvl)
        beta, beta_ci_lb, beta_ci_ub, beta_pi_lb, beta_pi_ub = pr.pred[1], pr.ci_lb[1], pr.ci_ub[1], pr.pi_lb[1], pr.pi_ub[1]
        beta, beta_ci_lb, beta_ci_ub, beta_pi_lb, beta_pi_ub = tf.((beta, beta_ci_lb, beta_ci_ub, beta_pi_lb, beta_pi_ub))
        beta_ci_lb, beta_ci_ub = _psort2(beta_ci_lb, beta_ci_ub); beta_pi_lb, beta_pi_ub = _psort2(beta_pi_lb, beta_pi_ub)
        if olim !== nothing
            beta, beta_ci_lb, beta_ci_ub, beta_pi_lb, beta_pi_ub = _applyolim.((beta, beta_ci_lb, beta_ci_ub, beta_pi_lb, beta_pi_ub), Ref(olim))
        end
        if mlab === nothing
            mlab_ = [x.method == "FE" ? "Fixed-Effect Model" : x.method == "EE" ? "Equal-Effects Model" :
                     x.method == "CE" ? "Common-Effect Model" : "Random-Effects Model"]
        else
            mlab_ = mlab isa AbstractString ? [mlab] : collect(String, mlab)
        end
        if length(mlab_) == 1 && predstyle in ("line2", "polygon", "diamond", "bar", "shade")
            push!(mlab_, "Prediction Interval" * as[1] * _pct(lvl, digs[1]) * "% PI" * as[3])
        end
    end
    piline = predstyle in ("line2", "polygon", "diamond", "bar", "shade", "dist")

    # ----- annotations
    annotext = nothing; awidth = nothing
    if annotate
        if addfit && int_only
            cols = piline ? [[yi; beta; NaN], [ci_lb; beta_ci_lb; beta_pi_lb], [ci_ub; beta_ci_ub; beta_pi_ub]] :
                            [[yi; beta], [ci_lb; beta_ci_lb], [ci_ub; beta_ci_ub]]
        else
            cols = [yi, ci_lb, ci_ub]
        end
        cols = [atf.(c) for c in cols]
        if atransf !== nothing
            for i in eachindex(cols[2])
                cols[2][i], cols[3][i] = _psort2(cols[2][i], cols[3][i])
            end
        end
        if showweights
            wcol = addfit && int_only ? (piline ? [wts; 100.0; NaN] : [wts; 100.0]) : wts
            cols = [[wcol]; cols]
            strs = [_fmtx(cols[1], digs[3]), _fmtx(cols[2], digs[1]), _fmtx(cols[3], digs[1]), _fmtx(cols[4], digs[1])]
            if addfit && int_only
                strs[1][piline ? end - 1 : end] = "100"
            end
        else
            strs = [_fmtx(c, digs[1]) for c in cols]
        end
        awidth = width === nothing ? [maximum(length.(s)) for s in strs] : (width isa Number ? fill(Int(width), length(strs)) : collect(Int, width))
        strs = [_pad.(strs[j], awidth[j]) for j in eachindex(strs)]
        showweights && (awidth = awidth[2:end])
        n = length(strs[1])
        annotext = if showweights
            [strs[1][i] * "%" * repeat(as[1][1:1], 3) * strs[2][i] * as[1] * strs[3][i] * as[2] * strs[4][i] * as[3] for i in 1:n]
        else
            [strs[1][i] * as[1] * strs[2][i] * as[2] * strs[3][i] * as[3] for i in 1:n]
        end
        isna = occursin.("NA", annotext)
        if piline
            annotext[1:end-1][isna[1:end-1]] .= ""
            annotext[end] = replace(replace(annotext[end], "NA" => ""), "%" => "")
        else
            annotext[isna] .= ""
        end
        annotext = [replace(replace(s, "-" => as[4]), " " => as[5]) for s in annotext]
    end

    # ----- info-label positions
    ilab_xpos_out = ilab_xpos; ilab_pos_out = ilab_pos
    if ilabm !== nothing
        if ilab_xpos === nothing
            dist = lo_ci - xlim[1]
            ilab_xpos_out = ncol_ilab == 1 ? [xlim[1] + dist * 0.75] :
                            ncol_ilab == 2 ? xlim[1] .+ dist .* [0.65, 0.85] :
                            ncol_ilab == 3 ? xlim[1] .+ dist .* [0.60, 0.75, 0.90] :
                            collect(range(xlim[1] + dist * 0.5, xlim[1] + dist * 0.9; length=ncol_ilab))
        end
        length(ilab_xpos_out) == ncol_ilab || throw(ArgumentError("Number of 'ilab' columns ($ncol_ilab) does not match the length of the 'ilab_xpos' argument ($(length(ilab_xpos_out)))."))
        ilab_pos_out !== nothing && length(ilab_pos_out) == 1 && (ilab_pos_out = fill(ilab_pos_out[1], ncol_ilab))
    end

    fig = nothing
    if draw
        M = _load_makie()
        if M === nothing
            @warn "CairoMakie is not available; forest() returns the plot layout only."
        else
            p = (; xlim, alim, at_, at_labels, ylim, rows, k, yi, ci_lb, ci_ub, pred, pred_ci_lb, pred_ci_ub, psz, sl, annotext,
                 tpos, cex, cex_lab, cex_axis, rowadj, top, header_left, header_right, ilabm, ilab_xpos_out, ilab_pos_out, ilab_lab,
                 refline, shade, shade_type, colshade, colout, colci, col_, border_, lty_, int_only, addfit, addpred,
                 predstyle, beta, beta_ci_lb, beta_ci_ub, beta_pi_lb, beta_pi_ub, mlab_, xlab, measure, transf, atransf,
                 height, ciendheight, arrowwidth, arrowheight, polheight, pipolheight, barheight, method=x.method,
                 piline, ncol_ilab)
            fig = Base.invokelatest(_draw_forest, M, p)
            file === nothing || Base.invokelatest(M.save, String(file), fig)
        end
    end
    return (xlim=xlim, alim=alim, at=at_, ylim=ylim, rows=rows, cex=cex, cex_lab=cex_lab, cex_axis=cex_axis,
            ilab_xpos=ilab_xpos_out, ilab_pos=ilab_pos_out, textpos=tpos, areas=[area_slab, area_forest, area_anno],
            slab=sl, annotext=annotext, fig=fig)
end

# Draws the forest plot; if the study labels (left-aligned at the left edge of the plot region) would reach into
# the area where intervals, polygons or arrows are drawn, the plotting region is widened to the left (the labels move
# with it) until they sit entirely left of everything else. The returned layout (`xlim` etc.) is not affected.
function _draw_forest(M, p)
    pp = p
    fig = nothing
    for _ in 1:4
        fig, lblplots, annoplots, ax = _draw_forest_once(M, pp)
        M.Makie.update_state_before_display!(fig)
        wpx = ax.scene.viewport[].widths[1]
        D = pp.xlim[2] - pp.xlim[1]
        gap = 0.015 * D
        # left-most / right-most x occupied by drawn graphics (clamped to alim, as drawn)
        lefts = Float64[pp.alim[1]]; rights = Float64[pp.alim[2]]
        for i in 1:pp.k
            (isnan(pp.yi[i]) || isnan(pp.ci_lb[i]) || pp.ci_ub[i] <= pp.alim[1] || pp.ci_lb[i] >= pp.alim[2]) && continue
            push!(lefts, max(pp.ci_lb[i], pp.alim[1])); push!(rights, min(pp.ci_ub[i], pp.alim[2]))
        end
        if pp.addfit
            vl = pp.int_only ? (pp.beta_ci_lb, pp.beta_pi_lb) : Tuple(pp.pred_ci_lb)
            vu = pp.int_only ? (pp.beta_ci_ub, pp.beta_pi_ub) : Tuple(pp.pred_ci_ub)
            for v in vl; isnan(v) || push!(lefts, max(v, pp.alim[1])); end
            for v in vu; isnan(v) || push!(rights, min(v, pp.alim[2])); end
        end
        lmin = minimum(lefts) - gap; rmax = maximum(rights) + gap
        wl = isempty(lblplots) ? 0.0 : maximum(M.Makie.boundingbox(lb, :pixel).widths[1] for lb in lblplots)
        wr = isempty(annoplots) ? 0.0 : maximum(M.Makie.boundingbox(an, :pixel).widths[1] for an in annoplots)
        x1, x2 = pp.xlim
        okl = pp.tpos[1] + wl / wpx * D <= lmin
        okr = pp.tpos[2] - wr / wpx * D >= rmax
        (okl && okr) && break
        # widen so that the label width (in pixels) fits left of lmin and the annotation width right of rmax:
        #   x1 + fl (x2 - x1) = lmin,  x2 - fr (x2 - x1) = rmax  (fl, fr = pixel fractions of the plot width)
        fl = wl / wpx; fr = wr / wpx
        okl || (x1 = min(x1, (lmin - fl * x2) / (1 - fl)))
        okr || (x2 = max(x2, (rmax - fr * x1) / (1 - fr)))
        (fl + fr >= 0.95) && break
        tp = copy(pp.tpos); tp[1] = x1; tp[2] = x2
        pp = merge(pp, (xlim=[x1, x2], tpos=tp))
    end
    fig
end

function _draw_forest_once(M, p)
    fig = M.Figure(size=(504, 504), backgroundcolor=:white)
    xl = p.xlab === nothing ? _setlab(p.measure, p.transf, p.atransf, 1) : p.xlab
    ax = M.Axis(fig[1, 1]; xlabel=xl isa AbstractString ? xl : join(xl, "  "), xticks=(p.at_, p.at_labels),
                xticklabelsize=12 * p.cex_axis, xlabelsize=12 * p.cex_lab, leftspinevisible=false, rightspinevisible=false,
                topspinevisible=false, bottomspinevisible=false, yticksvisible=false, yticklabelsvisible=false,
                xgridvisible=false, ygridvisible=false, xticksvisible=true,
                limits=((p.xlim[1], p.xlim[2]), (p.ylim[1], p.ylim[2])), xautolimitmargin=(0, 0), yautolimitmargin=(0, 0))
    M.xlims!(ax, p.xlim...); M.ylims!(ax, p.ylim...)
    fs = 12 * p.cex
    ls(v) = v in ("dotted", "dot") ? :dot : v == "dashed" ? :dash : :solid
    # shading
    if p.shade_type == :character
        flags = p.shade == "zebra2" ? [iseven(i) for i in 1:p.k] : p.shade == "all" ? fill(true, p.k) : [isodd(i) for i in 1:p.k]
        for i in 1:p.k
            flags[i] && M.poly!(ax, M.Rect(p.xlim[1], p.rows[i] - 0.5, p.xlim[2] - p.xlim[1], 1.0); color=p.colshade)
        end
    end
    M.hlines!(ax, [p.ylim[2] - (p.top - 1)]; color=:black, linewidth=1, linestyle=ls(p.lty_[3]))
    p.refline isa Number && M.lines!(ax, [p.refline, p.refline], [p.ylim[1], p.ylim[2] - (p.top - 1)]; color=:black, linestyle=:dot)
    dia(xlb, c, xub, y, h; fill, edge) = M.poly!(ax, M.Point2f[(xlb, y), (c, y + h), (xub, y), (c, y - h)]; color=fill, strokecolor=edge, strokewidth=1)
    # fitted polygons (meta-regression)
    if p.addfit && !p.int_only
        for i in 1:p.k
            isnan(p.pred[i]) && continue
            dia(max(p.pred_ci_lb[i], p.alim[1]), p.pred[i], min(p.pred_ci_ub[i], p.alim[2]), p.rows[i], p.polheight;
                fill=p.col_, edge=p.border_)
        end
    end
    arrow(side, y, h; color) = side == :left ?
        M.poly!(ax, M.Point2f[(p.alim[1], y), (p.alim[1] + p.arrowwidth, y + h), (p.alim[1] + p.arrowwidth, y - h)]; color=color) :
        M.poly!(ax, M.Point2f[(p.alim[2], y), (p.alim[2] - p.arrowwidth, y + h), (p.alim[2] - p.arrowwidth, y - h)]; color=color)
    mlabplots = Any[]
    # summary polygon / prediction interval (intercept-only)
    if p.addfit && p.int_only
        dia(max(p.beta_ci_lb, p.alim[1]), p.beta, min(p.beta_ci_ub, p.alim[2]), -1, p.polheight; fill=p.col_[1], edge=p.border_[1])
        push!(mlabplots, M.text!(ax, p.tpos[1], -1 + p.rowadj[1]; text=p.mlab_[1], align=(:left, :center), fontsize=fs))
        if !(p.method in ("FE", "EE", "CE")) && p.addpred
            if p.predstyle in ("line", "line2")
                M.lines!(ax, [max(p.beta_pi_lb, p.alim[1]), min(p.beta_pi_ub, p.alim[2])], [-1, -1]; color=p.col_[2], linestyle=ls(p.lty_[2]))
                for v in (p.beta_pi_lb, p.beta_pi_ub)
                    alim_in = p.alim[1] <= v <= p.alim[2]
                    alim_in ? M.lines!(ax, [v, v], [-1 - p.ciendheight, -1 + p.ciendheight]; color=p.col_[2]) :
                              arrow(v < p.alim[1] ? :left : :right, -1, p.arrowheight; color=p.col_[2])
                end
            else
                dia(max(p.beta_pi_lb, p.alim[1]), p.beta, min(p.beta_pi_ub, p.alim[2]), -2, p.pipolheight; fill=p.col_[2], edge=p.border_[2])
            end
        end
        length(p.mlab_) > 1 && push!(mlabplots, M.text!(ax, p.tpos[1], -2 + p.rowadj[1]; text=p.mlab_[2], align=(:left, :center), fontsize=fs))
        M.hlines!(ax, [0.0]; color=:black, linewidth=1, linestyle=ls(p.lty_[3]))
    end
    # confidence intervals
    for i in 1:p.k
        (isnan(p.yi[i]) || isnan(p.ci_lb[i])) && continue
        y = p.rows[i]
        if p.ci_lb[i] >= p.alim[2]; arrow(:right, y, p.arrowheight; color=p.colci); continue; end
        if p.ci_ub[i] <= p.alim[1]; arrow(:left, y, p.arrowheight; color=p.colci); continue; end
        M.lines!(ax, [max(p.ci_lb[i], p.alim[1]), min(p.ci_ub[i], p.alim[2])], [y, y]; color=p.colci, linestyle=ls(p.lty_[1]))
        p.ci_lb[i] >= p.alim[1] ? M.lines!(ax, [p.ci_lb[i], p.ci_lb[i]], [y - p.ciendheight, y + p.ciendheight]; color=p.colci) : arrow(:left, y, p.arrowheight; color=p.colci)
        p.ci_ub[i] <= p.alim[2] ? M.lines!(ax, [p.ci_ub[i], p.ci_ub[i]], [y - p.ciendheight, y + p.ciendheight]; color=p.colci) : arrow(:right, y, p.arrowheight; color=p.colci)
    end
    # labels, annotations, points, header
    lblplot = M.text!(ax, fill(p.tpos[1], p.k), p.rows .+ p.rowadj[1]; text=p.sl, align=(:left, :center), fontsize=fs)
    if p.ilabm !== nothing
        for l in 1:p.ncol_ilab
            al = p.ilab_pos_out === nothing ? :center : (p.ilab_pos_out[l] == 4 ? :left : p.ilab_pos_out[l] == 2 ? :right : :center)
            M.text!(ax, fill(p.ilab_xpos_out[l], p.k), p.rows .+ p.rowadj[3]; text=string.(p.ilabm[:, l]), align=(al, :center), fontsize=fs)
            p.ilab_lab === nothing || M.text!(ax, p.ilab_xpos_out[l], p.ylim[2] - (p.top - 1) + 1 + p.rowadj[3]; text=p.ilab_lab[l], align=(al, :center), font=:bold, fontsize=fs)
        end
    end
    annoplots = Any[]
    if p.annotext !== nothing
        ys = p.addfit && p.int_only ? (p.piline ? [p.rows; -1; -2] : [p.rows; -1]) : p.rows
        push!(annoplots, M.text!(ax, fill(p.tpos[2], length(ys)), ys .+ p.rowadj[2]; text=p.annotext, align=(:right, :center), fontsize=fs * 0.95))
    end
    for i in 1:p.k
        (isnan(p.yi[i]) || !(p.alim[1] <= p.yi[i] <= p.alim[2])) && continue
        M.scatter!(ax, [p.yi[i]], [p.rows[i]]; marker=:rect, color=p.colout, markersize=8 * p.cex * p.psz[i])
    end
    p.header_left === nothing || M.text!(ax, p.tpos[1], p.ylim[2] - (p.top - 1) + 1 + p.rowadj[1]; text=p.header_left, align=(:left, :center), font=:bold, fontsize=fs)
    p.header_right === nothing || M.text!(ax, p.tpos[2], p.ylim[2] - (p.top - 1) + 1 + p.rowadj[2]; text=p.header_right, align=(:right, :center), font=:bold, fontsize=fs)
    fig, Any[lblplot; mlabplots], annoplots, ax
end
