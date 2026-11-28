# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W3 (plots), round 3: the rest of funnel() (legend, several levels, funnel.default()). Ported from metafor
# R/funnel.rma.r, R/funnel.default.r and R/misc.func.hidden.funnel.r (.funnel.legend) (5.3-4, pinned commit 0031b3e),
# Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later. Include after w3_funnel_trace.jl (which calls the helpers below).

using Printf

# R: shade handling at the top of funnel.rma() / funnel.default() for several `level` values
function _w3_funnel_shade(shade, nlev::Integer)
    sh = shade isa AbstractVector ? collect(Any, shade) : Any[shade]
    if nlev > 1 && length(sh) == 1
        shade2 = _grey(-0.5)             # .coladj(light = -0.5): 255 + round(-127.5) = 127
        p = _w3_colorramppalette([String(sh[1]), shade2], nlev)
        sh = Any[p[1]; reverse(p[2:end])]
    end
    sh
end

# ---- a miniature of R's deparse() line breaking (cutoff 60) for the legend expressions R builds with bquote()
mutable struct _W3Dp
    out::Vector{String}
    len::Int
    indent::Int
    start::Bool
end
_W3Dp() = _W3Dp(String[], 0, 0, true)

function _w3dp_p!(d::_W3Dp, t::AbstractString)
    if d.start
        d.start = false
        for i in 1:d.indent
            tab = i <= 4 ? "    " : "  "
            push!(d.out, tab); d.len += length(tab)
        end
    end
    push!(d.out, t); d.len += length(t)
end

function _w3dp_break!(d::_W3Dp, st::Base.RefValue{Bool})
    if d.len > 60
        if !st[]
            st[] = true; d.indent += 1
        end
        d.len = 0; d.start = true
    end
end

function _w3dp_node!(d::_W3Dp, n)
    kind = n[1]
    if kind == :str
        _w3dp_p!(d, "\"" * n[2] * "\"")
    elseif kind == :name
        _w3dp_p!(d, n[2])
    elseif kind == :bin
        st = Ref(false)
        _w3dp_node!(d, n[2]); _w3dp_p!(d, " "); _w3dp_p!(d, n[3]); _w3dp_p!(d, " ")
        _w3dp_break!(d, st)
        _w3dp_node!(d, n[4])
        st[] && (d.indent -= 1)
    elseif kind == :call
        _w3dp_p!(d, n[2] * "(")
        st = Ref(false)
        for (i, a) in enumerate(n[3])
            _w3dp_node!(d, a)
            if i < length(n[3])
                _w3dp_p!(d, ", "); _w3dp_break!(d, st)
            end
        end
        st[] && (d.indent -= 1)
        _w3dp_p!(d, ")")
    elseif kind == :expr
        _w3dp_p!(d, "expression(")
        st = Ref(false)
        for (i, a) in enumerate(n[2])
            if i > 1
                _w3dp_p!(d, ", ")
            end
            _w3dp_break!(d, st)
            _w3dp_node!(d, a)
        end
        st[] && (d.indent -= 1)
        _w3dp_p!(d, ")")
    end
end

function _w3dp_text(n)
    d = _W3Dp(); _w3dp_node!(d, n); join(d.out)
end

# nchar(as.character(x)) for numbers printed with options(scipen = 100)
function _w3_numchars(v::Real)
    s = @sprintf("%.15g", v)
    if occursin('e', s) || occursin('E', s)
        s = rstrip(rstrip(@sprintf("%.20f", v), '0'), '.')
    end
    length(s)
end

_w3_signif8(v::Real) = parse(Float64, @sprintf("%.8g", v))

# R: .funnel.legend()
function _w3_funnel_legend!(r, legend, level, shade, back, yaxis, pch, col, bg, pch_vec::Bool, col_vec::Bool, bg_vec::Bool, colci)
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
        lv = [_w3_signif8(v) for v in vcat(collect(Float64, level), 0.0)]
        lvals = length(lv)
        lchars = max(0, maximum(_w3_numchars.(lv)) - 2)
        f(v) = w3_fmtx(v, lchars)[1]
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
        lchars = max(0, maximum(_w3_numchars.(lv)) - 3)
        for i in 1:lvals
            push!(nodes, (:call, "paste", Any[(:bin, (:str, w3_fmtx(lv[i], lchars)[1]), "*", (:str, "% CI Region"))]))
            push!(plain, w3_fmtx(lv[i], lchars)[1] * "% CI Region")
        end
        pch_l = fill(22.0, lvals); col_l = fill(colci, lvals); pt_cex = fill(float(cex[2]), lvals)
        pt_bg = Any[shade...]
    end
    if lopts["studies"]
        push!(nodes, (:call, "plain", Any[(:name, "Studies")])); push!(plain, "Studies")
        push!(pch_l, pch[1]); push!(col_l, col[1]); push!(pt_cex, float(cex[3])); push!(pt_bg, bg[1])
    end
    legend!(r; x=lopts["x"], y=lopts["y"], inset=lopts["inset"], bty=lopts["bty"], bg=lopts["bg"], cex=float(cex[1]),
            var"x.intersp"=lopts["x.intersp"], var"y.intersp"=lopts["y.intersp"], pch=pch_l, col=col_l,
            var"pt.cex"=pt_cex, var"pt.bg"=pt_bg, legend=_w3dp_text((:expr, nodes)), legend_plain=plain)
    nothing
end

"""
    funnel_default_trace(x; vi, sei, ni, measure=nothing, subset, yaxis="sei", level=95, ...) -> NamedTuple

Port of R's `funnel.default()` on top of the engine of [`funnel_trace`](@ref). `measure` stands for R's
`attr(yi, "measure")` (lost by `subset`, as in R: the x-axis label is then "Observed Outcome"). `ni` are the sample
sizes (R: also read from `attr(yi, "ni")`). Remaining keywords as in `funnel_trace` (`refline = 0`).
"""
function funnel_default_trace(x::AbstractVector; vi=nothing, sei=nothing, ni=nothing, measure=nothing, subset=nothing,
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
    slabv = slab === nothing ? String[string(i) for i in 1:k] : String[string(s) for s in slab]
    length(slabv) == k || throw(ArgumentError("Length of the 'slab' argument ($(length(slabv))) does not correspond to the number of outcomes ($k)."))
    nis = ni === nothing ? nothing : Float64.(collect(ni))
    pchv = _w3_cexp(pch, k); colv = _w3_cexp(col === nothing ? "black" : col, k); bgv = _w3_cexp(bg === nothing ? _grey(-0.1) : bg, k)
    meas = measure
    if subset !== nothing
        idx = subset isa AbstractVector{Bool} ? findall(subset) : collect(Int, subset)
        yi = yi[idx]; vi_ === nothing || (vi_ = vi_[idx]); sei_ === nothing || (sei_ = sei_[idx])
        nis === nothing || (nis = nis[idx]); slabv = slabv[idx]; pchv = pchv[idx]; colv = colv[idx]; bgv = bgv[idx]
        meas = nothing                       # R: yi[subset] drops the attributes
    end
    has_na = [isnan(yi[i]) || (yaxis in ("vi", "vinv", "sei", "seinv") && vi_ !== nothing && isnan(vi_[i])) ||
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
