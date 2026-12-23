# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, round 3: the rest of funnel() (legend, several levels, funnel.default()). Translated from metafor
# R/funnel.rma.r, R/funnel.default.r and R/misc.func.hidden.funnel.r (.funnel.legend) (5.3-4, pinned commit 0031b3e),
# Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later. Include after funnel_trace.jl (which calls the helpers below).

using Printf

# R: shade handling at the top of funnel.rma() / funnel.default() for several `level` values
function _plot_funnel_shade(shade, nlev::Integer)
    sh = shade isa AbstractVector ? collect(Any, shade) : Any[shade]
    if nlev > 1 && length(sh) == 1
        shade2 = _grey(-0.5)             # .coladj(light = -0.5): 255 + round(-127.5) = 127
        p = _plot_colorramppalette([String(sh[1]), shade2], nlev)
        sh = Any[p[1]; reverse(p[2:end])]
    end
    sh
end

# ---- a miniature of R's deparse() line breaking (cutoff 60) for the legend expressions R builds with bquote()
mutable struct _PlotDp
    out::Vector{String}
    len::Int
    indent::Int
    start::Bool
end
_PlotDp() = _PlotDp(String[], 0, 0, true)

function _plotdp_p!(d::_PlotDp, t::AbstractString)
    if d.start
        d.start = false
        for i in 1:d.indent
            tab = i <= 4 ? "    " : "  "
            push!(d.out, tab); d.len += length(tab)
        end
    end
    push!(d.out, t); d.len += length(t)
end

function _plotdp_break!(d::_PlotDp, st::Base.RefValue{Bool})
    if d.len > 60
        if !st[]
            st[] = true; d.indent += 1
        end
        d.len = 0; d.start = true
    end
end

function _plotdp_node!(d::_PlotDp, n)
    kind = n[1]
    if kind == :str
        _plotdp_p!(d, "\"" * n[2] * "\"")
    elseif kind == :name
        _plotdp_p!(d, n[2])
    elseif kind == :bin
        st = Ref(false)
        _plotdp_node!(d, n[2]); _plotdp_p!(d, " "); _plotdp_p!(d, n[3]); _plotdp_p!(d, " ")
        _plotdp_break!(d, st)
        _plotdp_node!(d, n[4])
        st[] && (d.indent -= 1)
    elseif kind == :call
        _plotdp_p!(d, n[2] * "(")
        st = Ref(false)
        for (i, a) in enumerate(n[3])
            _plotdp_node!(d, a)
            if i < length(n[3])
                _plotdp_p!(d, ", "); _plotdp_break!(d, st)
            end
        end
        st[] && (d.indent -= 1)
        _plotdp_p!(d, ")")
    elseif kind == :expr
        _plotdp_p!(d, "expression(")
        st = Ref(false)
        for (i, a) in enumerate(n[2])
            if i > 1
                _plotdp_p!(d, ", ")
            end
            _plotdp_break!(d, st)
            _plotdp_node!(d, a)
        end
        st[] && (d.indent -= 1)
        _plotdp_p!(d, ")")
    end
end

function _plotdp_text(n)
    d = _PlotDp(); _plotdp_node!(d, n); join(d.out)
end

# nchar(as.character(x)) for numbers printed with options(scipen = 100)
function _plot_numchars(v::Real)
    s = @sprintf("%.15g", v)
    if occursin('e', s) || occursin('E', s)
        s = rstrip(rstrip(@sprintf("%.20f", v), '0'), '.')
    end
    length(s)
end

_plot_signif8(v::Real) = parse(Float64, @sprintf("%.8g", v))

# R: .funnel.legend()
function _plot_funnel_legend!(r, legend, level, shade, back, yaxis, pch, col, bg, pch_vec::Bool, col_vec::Bool, bg_vec::Bool, colci;
                              trimfill::Bool=false, pch_fill=21.0)
    legend === false && return nothing
    lopts = Dict{String,Any}("x" => "topright", "y" => nothing, "inset" => 0.01, "bty" => "o", "bg" => _grey(0.0), "studies" => true,
                             "show" => "pvals", "cex" => [1.0, 2.0, 1.0], "x.intersp" => 1.0, "y.intersp" => 1.0)
    leg = legend
    if legend isa AbstractDict || legend isa NamedTuple
        for (k, v) in pairs(legend)
            kk = string(k)
            hits = [t for t in keys(lopts) if t == kk]
            isempty(hits) && (hits = [t for t in keys(lopts) if startswith(t, kk)])
            length(hits) == 1 && (lopts[hits[1]] = v)
        end
        leg = true
        cx = lopts["cex"] isa AbstractVector ? Float64.(lopts["cex"]) : [float(lopts["cex"])]
        length(cx) == 1 && (cx = [cx[1], 2 * cx[1], cx[1]])
        length(cx) == 2 && (cx = [cx[1], cx[2], cx[1]])
        lopts["cex"] = cx
    elseif legend isa AbstractString
        lopts["x"] = legend; leg = true
    elseif !(legend isa Bool)
        throw(ArgumentError("Argument 'legend' must either be logical, a string, or a list."))
    end
    show = lopts["show"]
    (show === nothing || show === missing || (show isa Number && isnan(show))) && (show = nothing)
    show === nothing || show in ("pvals", "cis") || throw(ArgumentError("Valid options for 'show' are 'pvals, 'cis', or NA."))
    (leg && !(yaxis in ("sei", "vi", "seinv", "vinv"))) && (show = nothing)
    (pch_vec || col_vec || bg_vec) && (lopts["studies"] = false)
    (!lopts["studies"] && show === nothing) && (leg = false)
    leg || return nothing
    nodes = Any[]; plain = String[]
    pch_l = Any[]; col_l = Any[]; pt_cex = Float64[]; pt_bg = Any[]
    cex = lopts["cex"]
    if show == "pvals"
        lv = [_plot_signif8(v) for v in vcat(collect(Float64, level), 0.0)]
        lvals = length(lv)
        lchars = max(0, maximum(_plot_numchars.(lv)) - 2)
        f(v) = r_fmtx(v, lchars)[1]
        for i in 1:lvals
            a, b = i == 1 ? (f(lv[i]), f(1.0)) : i < lvals ? (f(lv[i]), f(lv[i-1])) : (f(0.0), f(lv[i-1]))
            push!(nodes, (:call, "paste", Any[(:bin, (:str, a), "<", (:name, "p")), (:bin, (:call, "phantom", Any[]), "<=", (:str, b))]))
            push!(plain, "$a < p <= $b")
        end
        pch_l = fill(22.0, lvals); col_l = fill(colci, lvals); pt_cex = fill(float(cex[2]), lvals)
        pt_bg = Any[shade; [back]]
    end
    if show == "cis"
        lv = 100 .- 100 .* collect(Float64, level)
        lvals = length(lv)
        lchars = max(0, maximum(_plot_numchars.(lv)) - 3)
        for i in 1:lvals
            push!(nodes, (:call, "paste", Any[(:bin, (:str, r_fmtx(lv[i], lchars)[1]), "*", (:str, "% CI Region"))]))
            push!(plain, r_fmtx(lv[i], lchars)[1] * "% CI Region")
        end
        pch_l = fill(22.0, lvals); col_l = fill(colci, lvals); pt_cex = fill(float(cex[2]), lvals)
        pt_bg = Any[shade...]
    end
    if lopts["studies"]
        if trimfill
            push!(nodes, (:call, "plain", Any[(:bin, (:name, "Observed"), "~", (:name, "Studies"))])); push!(plain, "Observed Studies")
        else
            push!(nodes, (:call, "plain", Any[(:name, "Studies")])); push!(plain, "Studies")
        end
        push!(pch_l, pch[1]); push!(col_l, col[1]); push!(pt_cex, float(cex[3])); push!(pt_bg, bg[1])
        if trimfill
            push!(nodes, (:call, "plain", Any[(:bin, (:name, "Imputed"), "~", (:name, "Studies"))])); push!(plain, "Imputed Studies")
            push!(pch_l, _plot_val(first(pch_fill))); push!(col_l, col[2]); push!(pt_cex, float(cex[3])); push!(pt_bg, bg[2])
        end
    end
    legend!(r; x=lopts["x"], y=lopts["y"], inset=lopts["inset"], bty=lopts["bty"], bg=lopts["bg"], cex=float(cex[1]),
            var"x.intersp"=lopts["x.intersp"], var"y.intersp"=lopts["y.intersp"], pch=pch_l, col=col_l,
            var"pt.cex"=pt_cex, var"pt.bg"=pt_bg, legend=_plotdp_text((:expr, nodes)), legend_plain=plain)
    nothing
end

"""
    funnel_default_trace(x; vi, sei, ni, yi_measure=nothing, subset, yaxis="sei", level=95, ...) -> NamedTuple

Translation of R's `funnel.default()` on top of the engine of [`funnel_trace`](@ref). `yi_measure` stands for R's
`attr(yi, "measure")` (lost by `subset`, as in R: the x-axis label is then "Observed Outcome"). A `measure` argument is
accepted and ignored: R's `funnel.default()` has no such argument, so the label stays "Observed Outcome". `ni` are the sample
sizes (R: also read from `attr(yi, "ni")`). Remaining keywords as in `funnel_trace` (`refline = 0`).
"""
function funnel_default_trace(x::AbstractVector; vi=nothing, sei=nothing, ni=nothing, yi_measure=nothing, measure=nothing, subset=nothing,
                              yaxis::AbstractString="sei", level=95, refline=0, slab=nothing, pch=19.0, col=nothing, bg=nothing,
                              kw...)
    yi = collect(Float64, x)
    k = length(yi)
    vi_ = vi === nothing ? (sei === nothing ? nothing : Float64.(sei) .^ 2) : Float64.(vi)
    sei_ = sei === nothing ? (vi_ === nothing ? nothing : sqrt.(vi_)) : Float64.(sei)
    yaxis in ("sei", "vi", "seinv", "vinv", "wi") && vi_ === nothing && throw(ErrorException("Must specify the 'vi' or 'sei' argument."))
    vi_ !== nothing && length(vi_) != k && throw(ErrorException("Length of 'yi' and 'vi' (or 'sei') are not the same."))
    vi_ !== nothing && (vi_ = [v < 0 ? 0.0 : v for v in vi_])
    sei_ !== nothing && (sei_ = [v < 0 ? 0.0 : v for v in sei_])
    slabv = slab === nothing ? String[string(i) for i in 1:k] : String[s === missing ? "NA" : _slabtext(s) for s in slab]     # R: an NA label is drawn as "NA"
    length(slabv) == k || throw(ArgumentError("Length of the 'slab' argument ($(length(slabv))) does not correspond to the number of outcomes ($k)."))
    nis = ni === nothing ? nothing : Float64.(collect(ni))
    pchv = _plot_cexp(pch, k); colv = _plot_cexp(col === nothing ? "black" : col, k); bgv = _plot_cexp(bg === nothing ? _grey(-0.1) : bg, k)
    meas = yi_measure     # R: attr(yi, "measure"); `measure` is not an argument of funnel.default() (it lands in `...` and is ignored)
    if subset !== nothing
        idx = _subset_idx(subset, k)         # R: .chksubset(subset, length(yi))
        yi = yi[idx]; vi_ === nothing || (vi_ = vi_[idx]); sei_ === nothing || (sei_ = sei_[idx])
        nis === nothing || (nis = nis[idx]); slabv = slabv[idx]; pchv = pchv[idx]; colv = colv[idx]; bgv = bgv[idx]
        meas = nothing                       # R: yi[subset] drops the attributes
    end
    # a missing vi removes the study for yaxis = "wi" as well (R stops there by accident; see COMPATIBILITY.md)
    has_na = [isnan(yi[i]) || (yaxis in ("vi", "vinv", "sei", "seinv", "wi") && vi_ !== nothing && isnan(vi_[i])) ||
              (yaxis in ("ni", "ninv", "sqrtni", "sqrtninv", "lni") && nis !== nothing && isnan(nis[i])) for i in eachindex(yi)]
    if any(has_na)
        nn = .!has_na
        yi = yi[nn]; vi_ === nothing || (vi_ = vi_[nn]); sei_ === nothing || (sei_ = sei_[nn])
        nis === nothing || (nis = nis[nn]); slabv = slabv[nn]; pchv = pchv[nn]; colv = colv[nn]; bgv = bgv[nn]
    end
    length(yi) < 2 && throw(ErrorException("Plotting terminated since k < 2."))
    wts = nothing
    if yaxis == "wi"
        any(<=(0), vi_) && throw(ErrorException("Cannot plot weights when there are non-positive sampling variances in the data."))
        w = 1 ./ vi_; wts = w ./ sum(w) .* 100
    end
    nn = length(yi)
    fake = (yi=yi, vi=vi_ === nothing ? fill(NaN, nn) : vi_, not_na=trues(nn), slab=slabv, beta=[refline === nothing ? NaN : float(refline)],
            measure=meas, level=_level(95), int_only=true, k_all=nn, tau2=0.0)
    vec1(v) = v isa AbstractVector && length(v) > 1
    funnel_trace(fake; yaxis=yaxis, level=level, refline=refline === nothing ? NaN : refline, ni=nis, wts_in=wts,
                 pch=vec1(pch) ? pchv : pch, col=vec1(col) ? colv : col, bg=vec1(bg) ? bgv : bg, level2=95, slab=slabv, kw...)
end

# ---------------------------------------------------------------- sample sizes of a fit (R: x$ni.f)

"""
    fit_ni(x) -> Union{Nothing,Vector{Float64}}

Sample sizes stored with the fit `x`, one value per study of the original (subsetted) data set, `NaN` where missing
(R: `x\$ni.f`). `nothing` when the fit has none. `RmaMh`, `RmaPeto` and `RmaGlmm` fits keep them (`ni_f`). For `RmaUni`
and `RmaMv` fits, which keep no `ni` field, the value is read from the recorded call: the `ni` argument (a vector or a
column name of `data`), otherwise the `"ni"` attribute of the `yi` column of an [`escalc`](@ref) result, as `rma.uni()` does;
for a fit made from raw data (`rma_uni(measure="OR", ai=..., ...)` or `rma_uni(measure="ZCOR", ri=..., ni=...)`) the sizes
are those of the `escalc` call made by the fit.
As in R, a `ni` whose length differs from the number of effect sizes is dropped. `funnel` and `funnel_trace` use
this for the `yaxis` values `"ni"`, `"ninv"`, `"sqrtni"`, `"sqrtninv"` and `"lni"`.
"""
function fit_ni(x)
    if x isa Union{RmaMh,RmaPeto,RmaGlmm}
        return collect(Float64, x.ni_f)
    end
    x isa RmaUniSelmodel && return fit_ni(x.uni)
    c = rcall(x)
    c === nothing && return nothing
    data = c[:data]
    cols = _fit_data(data)
    yi = c[:yi]
    ni = c[:ni]
    yattr = nothing
    if yi isa Escalc
        f = es_frame(yi)
        yn = something(eattr(f, "yi.names"), ["yi"])
        yattr = _fit_colattrs(yi, String(first(yn)))
        yi = _fit_getx(Symbol(first(yn)), _fit_data(yi), "yi")
    elseif yi isa Symbol || (yi isa AbstractString && cols !== nothing && haskey(cols, Symbol(yi)))
        yattr = _fit_yattr(data, cols, String(yi))
        yi = _fit_getx(yi, cols, "yi")
    elseif yi isa EscalcMethods.ECol
        yattr = EscalcMethods.attributes(yi)
    end
    if yi === nothing && c[:measure] !== nothing
        # R: rma.uni(measure=, ai=, bi=, ...) calls escalc() and keeps attr(yi, "ni") (the unadjusted total sample sizes);
        # an `ni` argument is then one of the inputs of escalc() (measures such as ZCOR, COR, PLO), not the stored sizes
        eargs = Dict{Symbol,Any}()
        for a in (_ESC_COLARGS_FIT..., :ni)
            v = c[a]
            v === nothing || (eargs[a] = _esc_na(_fit_getx(v, cols, String(a))))
        end
        ni = nothing
        isempty(eargs) && return nothing
        esc = try
            with_logger(() -> escalc(String(c[:measure]); eargs...), NullLogger())
        catch
            return nothing
        end
        yattr = _fit_colattrs(esc, "yi")
        yi = esc.yi
    end
    if ni !== nothing
        ni = _fit_getx(ni, cols, "ni")
    elseif yattr !== nothing
        ni = get(yattr, "ni", nothing)
    end
    (ni === nothing || !(yi isa AbstractVector)) && return nothing
    nif = Float64[ismissing(v) ? NaN : float(v) for v in ni]
    length(nif) == length(yi) || return nothing          # R: a 'ni' of the wrong length cannot be trusted
    sub = c[:subset]
    if sub !== nothing
        sub = _fit_getx(sub, cols, "subset")
        nif = nif[_subset_idx(sub, length(nif))]
    end
    length(nif) == (hasproperty(x, :not_na) ? length(x.not_na) : x.k_all) ? nif : nothing
end
