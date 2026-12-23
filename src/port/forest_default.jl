# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, round 3: forest.default() recording R's graphics calls (plot_trace.jl). Translated from metafor
# R/forest.default.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# Include after forest_trace.jl (reuses its helpers and the `.metafor` settings used by addpoly()).

"""
    forest_default_trace(x; vi, sei, ci_lb, ci_ub, measure=nothing, level=95, subset, order, showweights=false, ...) -> NamedTuple

Translation of R's `forest.default()`: `x` are the observed outcomes (`yi`), `measure` stands for R's `attr(yi, "measure")`
(`"GEN"` when `nothing`). All other arguments are as in [`forest_trace`](@ref) (those that need a fitted model are absent).
Returns R's list (`xlim`, `alim`, `at`, `ylim`, `rows`, `cex`, `cex_lab`, `cex_axis`, `ilab_xpos`, `ilab_pos`, `textpos`) plus `trace`.
`order` given as a vector is a set of sort keys, unless `order_call = true` (R: the call text starts with `order(`),
then it is the permutation itself.
"""
function forest_default_trace(x::AbstractVector; vi=nothing, sei=nothing, ci_lb=nothing, ci_ub=nothing, measure=nothing,
                              rec=nothing, par_cex::Real=1.0, mfrow=(1, 1), annotate::Bool=true, showweights::Bool=false,
                              header=true, xlim=nothing, alim=nothing, olim=nothing, clim=nothing, ylim=nothing, at=nothing, steps::Int=5,
                              level=95, refline=0, digits=2, width=nothing, xlab=nothing, slab=nothing, ilab=nothing,
                              ilab_lab=nothing, ilab_xpos=nothing, ilab_pos=nothing, order=nothing, order_call::Bool=false,
                              subset=nothing, transf=nothing, atransf=nothing, targs=nothing, rows=nothing, efac=1,
                              pch=15, psize=nothing, plim=(0.5, 1.5), col=nothing, colci=nothing, shade=nothing,
                              colshade=nothing, lty=nothing, cex=nothing, cex_lab=nothing, cex_axis=nothing, top=3,
                              rowadj=nothing, textpos=nothing, annosym=nothing, xlabadj=nothing, xlabfont=1, at_lab=nothing,
                              decreasing::Bool=false, tabfig=nothing, fonts=nothing, na_action="na.omit", draw::Bool=false, file=nothing)
    na = _naact(na_action)                     # R: na.act <- getOption("na.action")
    r = rec === nothing ? Recorder() : rec
    fnt = _plot_fonts(fonts, 3); fnt_i0 = length(r.calls); fnt_marks = [0, 0, 0, 0]
    (transf isa Function && atransf isa Function) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    transf_f = transf isa Function ? transf : nothing
    atransf_f = atransf isa Function ? atransf : nothing
    yi = collect(Float64, x)
    lvl = _level(level)
    crit = _qnorm_upper(lvl / 2)
    digv = _plot_digits3(digits)
    dig1 = _plot_dig(digv[1]); dig2 = _plot_dig(digv[2])
    colshadev = colshade === nothing ? _grey(-0.1) : colshade
    ltyv = _plot_lty_vec(lty, ["solid"], ["solid", "solid"])
    ef = Float64[float(e) for e in (efac isa AbstractVector ? (length(efac) == 1 ? fill(efac[1], 4) : efac) : fill(efac, 4))]
    ne = efac isa AbstractVector ? length(efac) : 1
    ne == 2 && (ef = Float64[ef[1], ef[2], 1, 1])
    ne == 3 && (ef = ef[[1, 2, 3, 3]])
    ef = [e == 0 ? NaN : e for e in ef]
    asym = _plot_tabfig(_plot_annosym(annosym), tabfig)
    meas = measure === nothing ? "GEN" : String(measure)
    estlab = _setlab(meas, transf_f, atransf_f, 3; short=true)
    header_right = string(estlab, asym[1], _pct(lvl, dig1), "% CI", asym[3])
    header_left = "Study"
    if header isa Bool
        header || (header_left = nothing; header_right = nothing)
    else
        header isa AbstractVector{<:AbstractString} || header isa AbstractString || throw(ArgumentError("Argument 'header' must either be a logical or character vector."))
        hv = header isa AbstractString ? [header] : header
        header_left = hv[1]; length(hv) > 1 && (header_right = hv[2])
    end
    annotate || (header_right = nothing)
    clim === nothing || (olim = clim)       # R: 'clim' (the older name, read from ...) replaces 'olim'
    if olim !== nothing
        length(olim) == 2 || throw(ArgumentError("Argument 'olim' must be of length 2."))
        any(isnan, olim) && throw(ArgumentError("Argument 'olim' cannot contain NAs."))
        olim = sort(Float64.(collect(olim)))
    end
    rowadjv = rowadj === nothing ? [0.0, 0.0, 0.0] : (v = Float64.(rowadj isa AbstractVector ? rowadj : [rowadj]);
                                                    length(v) == 1 ? [v[1], v[1], 0.0] : length(v) == 2 ? [v[1], v[2], 0.0] : v)
    xlabadjv = xlabadj === nothing ? [NaN, NaN] : (v = Float64.(xlabadj isa AbstractVector ? xlabadj : [xlabadj]); length(v) == 1 ? [v[1], 1 - v[1]] : v)
    xlabfontv = xlabfont isa AbstractVector ? Float64.(xlabfont) : [float(xlabfont)]

    # data
    local vi_::Vector{Float64}, cilb::Vector{Float64}, ciub::Vector{Float64}
    if ci_lb !== nothing && ci_ub !== nothing
        length(ci_lb) == length(ci_ub) || throw(ArgumentError("Length of 'ci.lb' and 'ci.ub' are not the same."))
        if vi === nothing && sei === nothing
            vi_ = ((Float64.(ci_ub) .- Float64.(ci_lb)) ./ (2 * crit)) .^ 2
        else
            vi_ = vi === nothing ? Float64.(sei) .^ 2 : Float64.(vi)
        end
        length(ci_lb) == length(vi_) || throw(ArgumentError("Length of 'vi' (or 'sei') does not match the length of ('ci.lb','ci.ub')."))
        cilb = Float64.(ci_lb); ciub = Float64.(ci_ub)
    else
        vi === nothing && sei === nothing && throw(ArgumentError("Must specify either 'vi', 'sei', or ('ci.lb','ci.ub')."))
        vi_ = vi === nothing ? Float64.(sei) .^ 2 : Float64.(vi)
        length(yi) == length(vi_) || throw(ArgumentError("Length of 'vi' (or 'sei') does not match the length of 'yi'."))
        cilb = yi .- crit .* sqrt.(vi_); ciub = yi .+ crit .* sqrt.(vi_)
    end
    vi = vi_
    k = length(yi)
    length(vi) == k || throw(ArgumentError("Length of 'yi' does not match the length of 'vi', 'sei', or the ('ci.lb','ci.ub')."))
    slab_null = false
    local slabv::Vector{String}
    if slab === nothing
        slabv = ["Study " * string(i) for i in 1:k]; slab_null = true
    elseif length(slab) == 1 && (slab[1] === missing || (slab[1] isa Number && isnan(slab[1])))
        slabv = fill("", k); slab_null = true
    else
        slabv = String[s === missing ? "NA" : _slabtext(s) for s in slab]     # R: an NA label is drawn as "NA"
    end
    length(slabv) == k || throw(ArgumentError("Length of the 'slab' argument ($(length(slabv))) does not correspond to the number of outcomes ($k)."))
    ilabm = nothing
    if ilab !== nothing
        ilabm = ilab isa AbstractMatrix ? Matrix{Any}(ilab) : reshape(collect(Any, ilab), :, 1)
        size(ilabm, 1) == k || throw(ArgumentError("Length of the 'ilab' argument ($(size(ilabm, 1))) does not correspond to the number of outcomes ($k)."))
    end
    pchv = _plot_expand1(pch, k, "pch")
    psizev = psize === nothing ? nothing : _plot_expand1(psize, k, "psize")
    colv = col === nothing ? fill("black", k) : _plot_expand1(col, k, "col")
    colciv = colci === nothing ? (col === nothing ? fill("black", k) : colv) : _plot_expand1(colci, k, "colci")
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
    subsetv = subset === nothing ? nothing : (subset isa AbstractVector{Bool} ? collect(Bool, subset) : (v = falses(k); v[subset] .= true; v))
    subsetv !== nothing && length(subsetv) != k && throw(ArgumentError("Length of the 'subset' argument does not match the number of outcomes."))

    function reindex(idx)
        yi = yi[idx]; vi = vi[idx]; cilb = cilb[idx]; ciub = ciub[idx]; slabv = slabv[idx]
        ilabm === nothing || (ilabm = ilabm[idx, :])
        pchv = pchv[idx]; psizev === nothing || (psizev = psizev[idx]); colv = colv[idx]; colciv = colciv[idx]
        subsetv === nothing || (subsetv = subsetv[idx])
        shade_type == "logical" && (shadev = shadev[idx])
        nothing
    end
    if order !== nothing
        local sortvec
        if order isa AbstractString
            o = String(order)
            sortvec = o == "rev" ? collect(k:-1:1) : o in ("est", "obs", "yi") ? sortperm(yi) :
                      o in ("prec", "vi") ? sortperm(collect(zip(vi, yi))) :
                      throw(ArgumentError("'arg' should be one of “rev”, “est”, “obs”, “yi”, “prec”, “vi”"))
        else
            length(order) == k || throw(ArgumentError("Length of the 'order' argument ($(length(order))) does not correspond to the number of outcomes ($k)."))
            sortvec = order_call ? collect(Int, order) : sortperm(order; rev=decreasing)
        end
        reindex(sortvec)
    end
    if subsetv !== nothing
        reindex(findall(subsetv))
    end
    k = length(yi)
    rowsv = rows === nothing ? collect(Float64, k:-1:1) : (rows isa Real ? collect(float(rows):-1:(float(rows) - k + 1)) : collect(Float64, rows))
    length(rowsv) == k || throw(ArgumentError("Length of the 'rows' argument ($(length(rowsv))) does not correspond to the number of outcomes ($k)."))
    reindex(collect(k:-1:1)); rowsv = rowsv[k:-1:1]
    yivi_na = [isnan(yi[i]) || isnan(vi[i]) for i in 1:k]
    any(yivi_na) && na == :fail && throw(ErrorException("Missing values in results."))
    if any(yivi_na) && na == :omit
        nn = .!yivi_na
        reindex(findall(nn))
        rows_new = copy(rowsv); rows_na = rowsv[yivi_na]
        for j in eachindex(rows_na)
            rows_new[rowsv .>= rows_na[j]] .-= 1
        end
        rowsv = rows_new[nn]
    end
    k = length(yi)
    if transf_f !== nothing
        yi = _plot_sapply(transf_f, yi, targs); cilb = _plot_sapply(transf_f, cilb, targs); ciub = _plot_sapply(transf_f, ciub, targs)
    end
    cilb, ciub = _plot_psort(cilb, ciub)
    if olim !== nothing
        yi = _plot_applyolim(yi, olim); cilb = _plot_applyolim(cilb, olim); ciub = _plot_applyolim(ciub, olim)
    end
    weights = nothing
    if showweights
        weights = 1 ./ vi
        weights = 100 .* weights ./ sum(filter(!isnan, weights))
    end
    local psize_::Vector{Float64}
    if psizev === nothing
        if any(<=(0), filter(!isnan, vi))
            psize_ = ones(k)
        else
            length(plim) < 2 && throw(ArgumentError("Argument 'plim' must be of length 2 or 3."))
            wi = 1 ./ sqrt.(vi)
            pl1 = plim[1]; pl2 = plim[2]
            psz = nothing
            wmin = minimum(filter(!isnan, wi)); wmax = maximum(filter(!isnan, wi))
            if !isnan(pl1) && !isnan(pl2)
                rng = wmax - wmin
                psz = rng <= sqrt(eps(Float64)) ? ones(k) : ((wi .- wmin) ./ rng .* (pl2 - pl1)) .+ pl1
            end
            if isnan(pl1) && !isnan(pl2)
                psz = wi ./ wmax .* pl2
                length(plim) == 3 && (psz[psz .<= plim[3]] .= plim[3])
            end
            if !isnan(pl1) && isnan(pl2)
                psz = wi ./ wmin .* pl1
                length(plim) == 3 && (psz[psz .>= plim[3]] .= plim[3])
            end
            (psz === nothing || all(isnan, psz)) && (psz = ones(k))
            psize_ = psz
        end
    else
        psize_ = Float64.(psizev)
    end

    if at !== nothing
        any(isnan, at) && throw(ArgumentError("Argument 'at' cannot contain NAs."))
        any(isinf, at) && throw(ArgumentError("Argument 'at' cannot contain +-Inf values."))
    end
    cmin = minimum(filter(!isnan, cilb)); cmax = maximum(filter(!isnan, ciub))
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
    any(isnan, alimv) && throw(ArgumentError("Argument 'alim' cannot contain NAs."))
    local atv::Vector{Float64}
    if at === nothing
        atv = alim_spec ? _plot_seq(alimv[1], alimv[2], steps) : _r_pretty(cmin, cmax; n=steps - 1)
    else
        atv = Float64.(collect(at))
        atv[atv .< alimv[1]] .= alimv[1]; atv[atv .> alimv[2]] .= alimv[2]
        atv = unique(atv)
    end
    at_labv = at_lab === nothing ? r_fmtx(atransf_f === nothing ? atv : _plot_sapply(atransf_f, atv, targs), dig2; drop0=_plot_isint(digv[2])) : String.(at_lab)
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
        xlimv = [round(v; digits=dig2) for v in [f1 - rng * mult_l, f2 + rng * mult_r]]
    else
        length(xlim) == 2 || throw(ArgumentError("Argument 'xlim' must be of length 2."))
        xlimv = Float64.(xlim)
    end
    sort!(xlimv)
    textposv = textpos === nothing ? copy(xlimv) : Float64.(collect(textpos))
    length(textposv) == 2 || throw(ArgumentError("Argument 'textpos' must be of length 2."))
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
    abline!(r; h=ylimv[2] - (top - 1), lty=_plot_lty_check(ltyv[2]))
    usr = r.usr
    refline isa Real && !isnan(refline) && segments!(r, refline, usr[3], refline, ylimv[2] - (top - 1); lty="dotted")
    height = usr[4] - usr[3]
    local cexv, cex_labv, cex_axisv
    if cex === nothing
        cex_adj = _plot_cexadj(k, height; par_cex=par_cex, mfrow=mfrow, ascent=_plot_font_ascent(fnt))
        cexv = par_cex * cex_adj
        cex_labv = cex_lab === nothing ? par_cex * cex_adj : float(cex_lab)
        cex_axisv = cex_axis === nothing ? par_cex * cex_adj : float(cex_axis)
    else
        cexv = float(cex)
        cex_labv = cex_lab === nothing ? par_cex * cexv : float(cex_lab)
        cex_axisv = cex_axis === nothing ? cexv : float(cex_axis)
    end
    axis!(r; side=1.0, at=atv, labels=at_labv, var"cex.axis"=cex_axisv)
    xlab_v = xlab === nothing ? [_setlab(meas, transf_f, atransf_f, 1)] : collect(String, xlab isa AbstractString ? [xlab] : xlab)
    length(xlab_v) in 1:3 || throw(ArgumentError("Argument 'xlab' argument must be of length 1, 2, or 3."))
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
    # R skips a row when yi, ci.lb, ci.ub or colci is NA (forest.default checks ci.lb / ci.ub, not vi)
    _plot_ci_ends!(r, yi, [(isnan(cilb[i]) || isnan(ciub[i])) ? NaN : 1.0 for i in 1:k], cilb, ciub, rowsv, colciv, alimv, ltyv[1], ciendheight, arrowwidth, arrowheight)
    text!(r, textposv[1], rowsv .+ rowadjv[1], slabv; pos=4.0, cex=cexv, col=colv)
    ilab_xposv = ilab_xpos; ilab_posv = ilab_pos
    if ilabm !== nothing
        if ilab_xposv === nothing
            dist = cmin - xlimv[1]
            ilab_xposv = ncol_ilab == 1 ? [xlimv[1] + dist * 0.75] : ncol_ilab == 2 ? xlimv[1] .+ dist .* [0.65, 0.85] :
                         ncol_ilab == 3 ? xlimv[1] .+ dist .* [0.60, 0.75, 0.90] : _plot_seq(xlimv[1] + dist * 0.5, xlimv[1] + dist * 0.9, ncol_ilab)
        end
        ilab_xposv isa AbstractVector || (ilab_xposv = [ilab_xposv])
        length(ilab_xposv) == ncol_ilab || throw(ArgumentError("Number of 'ilab' columns ($ncol_ilab) does not match the length of the 'ilab.xpos' argument ($(length(ilab_xposv)))."))
        (ilab_posv !== nothing && !(ilab_posv isa AbstractVector)) && (ilab_posv = fill(ilab_posv, ncol_ilab))
        (ilab_posv !== nothing && length(ilab_posv) == 1) && (ilab_posv = fill(ilab_posv[1], ncol_ilab))
        (ilab_lab !== nothing && length(ilab_lab) != ncol_ilab) && throw(ArgumentError("Number of 'ilab' columns ($ncol_ilab) does not match the length of the 'ilab.lab' argument ($(length(ilab_lab)))."))
        fnt_marks[1] = length(r.calls)
        for l in 1:ncol_ilab
            kw = (; pos=ilab_posv === nothing ? nothing : float(ilab_posv[l]), cex=cexv)
            text!(r, ilab_xposv[l], rowsv .+ rowadjv[3], [_plot_ilabstr(v) for v in ilabm[:, l]]; kw...)
            if ilab_lab !== nothing
                kw2 = (; pos=ilab_posv === nothing ? nothing : float(ilab_posv[l]), font=2.0, cex=cexv)
                text!(r, ilab_xposv[l], ylimv[2] - (top - 1) + 1 + rowadjv[3], string(ilab_lab[l]); kw2...)
            end
        end
        fnt_marks[2] = length(r.calls)
    end
    local width_out = nothing
    if annotate
        local cols::Vector{Vector{Float64}}
        if atransf_f !== nothing
            cols = [_plot_sapply(atransf_f, yi, targs), _plot_sapply(atransf_f, cilb, targs), _plot_sapply(atransf_f, ciub, targs)]
            cols[2], cols[3] = _plot_psort(cols[2], cols[3])
        else
            cols = [yi, cilb, ciub]
        end
        if showweights
            fcols = [r_fmtx(weights, _plot_dig(digv[3])), [r_fmtx(c, dig1) for c in cols]...]
            wv = width === nothing ? [maximum(length.(c)) for c in fcols] : (width isa AbstractVector ? collect(Int, width) : fill(Int(width), 4))
            length(wv) == 4 || throw(ArgumentError("Length of the 'width' argument ($(length(wv))) does not match the number of annotation columns (4)."))
            fcols = [_plot_fc_width(fcols[j], wv[j]) for j in 1:4]
            width_out = wv[2:end]
            wsym = "%" * repeat(string(first(asym[1])), 3)
            annotext = [string(fcols[1][i], wsym, fcols[2][i], asym[1], fcols[3][i], asym[2], fcols[4][i], asym[3]) for i in 1:k]
        else
            annotext, width_out = _plot_annotext(cols, dig1, width, asym)
        end
        annotext[occursin.("NA", annotext)] .= ""
        annotext = [replace(replace(s, "-" => asym[4]), " " => asym[5]) for s in annotext]
        fnt_marks[3] = length(r.calls)
        text!(r, textposv[2], rowsv .+ rowadjv[2], annotext; pos=2.0, cex=cexv, col=colv)
        fnt_marks[4] = length(r.calls)
    end
    for i in 1:k
        isnan(yi[i]) && continue
        (yi[i] >= alimv[1] && yi[i] <= alimv[2]) && points!(r; x=yi[i], y=rowsv[i], pch=pchv[i], cex=cexv * psize_[i], col=colv[i])
    end
    text!(r, textposv[1], ylimv[2] - (top - 1) + 1 + rowadjv[1], header_left === nothing ? nothing : header_left; pos=4.0, font=2.0, cex=cexv)
    text!(r, textposv[2], ylimv[2] - (top - 1) + 1 + rowadjv[2], header_right === nothing ? nothing : header_right; pos=2.0, font=2.0, cex=cexv)
    res = (xlim=r.usr[1:2], alim=alimv, at=atv, ylim=ylimv, rows=rowsv, cex=cexv, cex_lab=cex_labv, cex_axis=cex_axisv,
           ilab_xpos=ilab_xposv, ilab_pos=ilab_posv, textpos=textposv)
    _PLOT_FOREST_ENV[] = Dict{Symbol,Any}(:xlim => res.xlim, :alim => alimv, :at => atv, :ylim => ylimv, :rows => rowsv,
        :cex => cexv, :textpos => textposv, :level => lvl, :annotate => annotate, :digits => digv[1], :width => width_out,
        :transf => transf_f, :atransf => atransf_f, :targs => targs, :olim => olim, :efac => ef, :rowadj => rowadjv,
        :fonts => fnt, :annosym => asym)
    _plot_fonts_tag!(r.calls, fnt_i0, fnt, fnt_marks)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    merge(res, (trace=r.calls, rec=r, fig=fig))
end
