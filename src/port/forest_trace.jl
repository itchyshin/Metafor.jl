# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, round 2: forest() of rma objects and addpoly(), recording R's graphics calls (plot_trace.jl).
# Translated from metafor R/forest.rma.r, addpoly.r, addpoly.rma.r, addpoly.predict.rma.r, addpoly.default.r and
# forest.cumul.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# Everything is computed as R does; the graphics calls are recorded in R's order (`forest_trace`, `addpoly_*`,
# `forest_cumul_trace`) and can be replayed by `render_trace` (plot_render.jl).
#
# forest of rma.ls objects stops as in R. `tabfig` and `fonts` are translated (`fonts` is recorded on the calls that draw text).
# `order` takes a vector or any of R's character choices (partial names are matched), `decreasing`, `predtype` (also `pi_type`),
# vector `pch`/`psize`/`colout`/`colci`, vector `shade` and numeric `addpred` are translated.
# `predstyle = "shade"|"dist"` (all transformations of R's list except plogis and pnorm, which have no counterpart here),
# `preddist`, `predlim` and `predtail` are translated for forest() and addpoly(); `showweights` accepts TRUE/FALSE,
# "diagonal" and "rowsum".
# Deviations (documented in PROVENANCE-plots-model.md): `cex` of forest() is derived from R's `strheight("O")` on the
# default 7 x 7 inch pdf device (the ascent of "M", 0.718 em in Helvetica, at the device's font size; the first of `fonts`
# changes it as on R's pdf device); other devices are not modelled.

# R's .metafor environment: forest() stores what addpoly() reads back
using Distributions: TDist

# R: if (is.numeric(refline)) lsegments(refline, ...): one dotted line for each value; NA draws none
function _reflines!(r, refline, y0, y1)
    if refline isa Real
        isnan(refline) || segments!(r, refline, y0, refline, y1; lty="dotted")
    elseif refline isa Union{AbstractVector,Tuple} && all(v -> v isa Union{Real,Missing}, refline)
        v = [ismissing(e) ? NaN : float(e) for e in refline]
        isempty(v) || segments!(r, v, y0, v, y1; lty="dotted")
    end
    return nothing
end

const _PLOT_FOREST_ENV = Ref{Union{Nothing,Dict{Symbol,Any}}}(nothing)
_plot_env(name::Symbol, default=nothing) = (e = _PLOT_FOREST_ENV[]; e === nothing ? default : get(e, name, default))

const _PLOT_POLYLEN = 10000

# R evaluates exp(), log(), tanh() and atanh() with the C library. Julia's own versions differ from it in the last bit for a
# few percent of arguments (enough to change a rounded label or a truncated colour), so a transformation given as one of
# these four functions is evaluated with the C library.
_plot_libm(f) = f === exp ? _cexp : f === log ? _clog : f === tanh ? _ctanh : f === atanh ? _catanh : f

# sapply(v, f[, targs]) with NA kept
_plot_sapply(f, v, targs=nothing) = (g = _plot_libm(f); Float64[isnan(e) ? NaN : float(targs === nothing ? g(e) : g(e, targs)) for e in v])

# R's qnorm() (nmath/qnorm.c, Wichura's AS 241) for a probability on the natural scale, bit for bit as the compiled R
# library computes it: on arm64 each `a * r + b` of the C source is one fused multiply-add (the C compiler contracts
# them; `_plot_fma`, plot_r_helpers.jl), on x86-64 a product and a sum, and log() is the C library's. Distributions' quantile differs from R's by a few units of 1e-16, which is enough
# to flip the last colour of a shaded prediction distribution (R's rgb() truncates), so the quantiles used for drawing
# and for the CI/PI critical values are computed as R does. Checked against R 4.6.0 (macOS arm64) on 30008 probabilities
# (hexadecimal comparison, with and without mean/sd): no difference.
@inline _plot_horner8(r, c1, c2, c3, c4, c5, c6, c7, c8) =
    _plot_fma(_plot_fma(_plot_fma(_plot_fma(_plot_fma(_plot_fma(_plot_fma(r, c1, c2), r, c3), r, c4), r, c5), r, c6), r, c7), r, c8)
function _plot_qnorm(p::Real, mu::Real=0.0, sigma::Real=1.0; lower_tail::Bool=true)
    p = Float64(p); mu = Float64(mu); sigma = Float64(sigma)
    (isnan(p) || isnan(mu) || isnan(sigma)) && return NaN
    (p < 0 || p > 1) && return NaN
    if p == 0; return lower_tail ? -Inf : Inf; end
    if p == 1; return lower_tail ? Inf : -Inf; end
    sigma < 0 && return NaN
    sigma == 0 && return mu
    p_ = lower_tail ? p : (0.5 - p + 0.5)
    q = p_ - 0.5
    local val::Float64
    if abs(q) <= 0.425
        r = _plot_fma(-q, q, 0.180625)
        val = q * _plot_horner8(r, 2509.0809287301226727, 33430.575583588128105, 67265.770927008700853,
                                45921.953931549871457, 13731.693765509461125, 1971.5909503065514427,
                                133.14166789178437745, 3.387132872796366608) /
              _plot_horner8(r, 5226.495278852854561, 28729.085735721942674, 39307.89580009271061,
                            21213.794301586595867, 5394.1960214247511077, 687.1870074920579083,
                            42.313330701600911252, 1.0)
    else
        lp = _clog(q > 0 ? (lower_tail ? 0.5 - p + 0.5 : p) : p_)
        r = sqrt(-lp)
        if r <= 5.0
            r += -1.6
            val = _plot_horner8(r, 7.7454501427834140764e-4, 0.0227238449892691845833, 0.24178072517745061177,
                                1.27045825245236838258, 3.64784832476320460504, 5.7694972214606914055,
                                4.6303378461565452959, 1.42343711074968357734) /
                  _plot_horner8(r, 1.05075007164441684324e-9, 5.475938084995344946e-4, 0.0151986665636164571966,
                                0.14810397642748007459, 0.68976733498510000455, 1.6763848301838038494,
                                2.05319162663775882187, 1.0)
        elseif r <= 27
            r += -5.0
            val = _plot_horner8(r, 2.01033439929228813265e-7, 2.71155556874348757815e-5, 0.0012426609473880784386,
                                0.026532189526576123093, 0.29656057182850489123, 1.7848265399172913358,
                                5.4637849111641143699, 6.6579046435011037772) /
                  _plot_horner8(r, 2.04426310338993978564e-15, 1.4215117583164458887e-7, 1.8463183175100546818e-5,
                                7.868691311456132591e-4, 0.0148753612908506148525, 0.13692988092273580531,
                                0.59983220655588793769, 1.0)
        else
            # p below exp(-729) (subnormal): R refines an asymptotic value; only the first step is taken here
            val = r >= 6.4e8 ? r * sqrt(2.0) : (x2 = -2 * lp - _clog(2π * (-2 * lp)); sqrt(x2))
        end
        q < 0 && (val = -val)
    end
    _plot_fma(sigma, val, mu)
end

# R's dnorm(x, mean, sd) (nmath/dnorm.c), bit for bit: exp() is the C library's and `(-0.5 * x2 - x1)` is one fused
# multiply-add. Checked against R 4.6.0 (macOS arm64) on 25000 values, with and without mean/sd: no difference.
function _plot_dnorm_r(x::Real, mu::Real=0.0, sigma::Real=1.0)
    x = Float64(x); mu = Float64(mu); sigma = Float64(sigma)
    (isnan(x) || isnan(mu) || isnan(sigma)) && return NaN
    sigma < 0 && return NaN
    !isfinite(sigma) && return 0.0
    (!isfinite(x) && mu == x) && return NaN
    sigma == 0 && return x == mu ? Inf : 0.0
    z = (x - mu) / sigma
    !isfinite(z) && return 0.0
    z = abs(z)
    z >= 2 * sqrt(floatmax(Float64)) && return 0.0
    M_1_SQRT_2PI = 0.398942280401432677939946059934
    z < 5 && return M_1_SQRT_2PI * _cexp(-0.5 * z * z) / sigma
    z > sqrt(-2 * 0.693147180559945309417232121458 * (-1021 + 1 - 53)) && return 0.0
    x1 = ldexp(round(ldexp(z, 16), RoundNearest), -16)
    x2 = z - x1
    M_1_SQRT_2PI / sigma * (_cexp(-0.5 * x1 * x1) * _cexp(_plot_fma(-0.5, x2, -x1) * x2))
end

# R: pmin/pmax ordering of an interval (.psort)
function _plot_psort(lo::AbstractVector, hi::AbstractVector)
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
_plot_applyolim(v::AbstractVector, olim) = [isnan(e) ? e : clamp(e, olim[1], olim[2]) for e in v]

# R: .expand1 for colour-like values: a scalar is recycled, a vector is kept as is
_plot_cexp(v, n::Integer) = !(v isa AbstractVector) ? fill(v, n) : length(v) == 1 ? fill(v[1], n) : collect(v)

# R: .expand1(x, n)
function _plot_expand1(v, n::Integer, name="argument")
    (v isa AbstractString || !(v isa AbstractVector)) && return fill(v, n)
    length(v) == 1 && return fill(v[1], n)
    length(v) == n || throw(ArgumentError("Length of the '$name' argument ($(length(v))) does not correspond to the size of the original dataset ($n)."))
    collect(v)
end

# `cex.adj <- ifelse(k * lheight > height * 0.8, height/(1.25 * k * lheight), 1)` with lheight = strheight("O") on the
# 7 x 7 inch pdf device: R measures the ascent of "M" (`ascent`, in em; 0.718 in Helvetica) at the font size of the
# device. The pdf device rounds that size to a whole number of points (floor(cex * 12 + 0.5): 10 pt, not 9.96, when
# par("cex") is 0.83 in a 2 x 2 layout), while the margins scale with par("cex") itself.
function _plot_cexadj(k::Integer, height::Real; par_cex::Real=1.0, mfrow=(1, 1), mar=(5.1, 1.1, 3.1, 1.1), ascent::Real=0.718)
    fig_h = 7.0 / mfrow[1]
    plot_h = fig_h - (mar[1] + mar[3]) * 0.2 * par_cex
    lheight = (ascent * floor(12 * par_cex + 0.5) / 72) / plot_h * height
    k * lheight > height * 0.8 ? height / (1.25 * k * lheight) : 1.0
end

# Ascent of "M" (in em) in the font R's pdf device uses for a family and face (1 plain, 2 bold, 3 italic, 4 bold italic),
# read from R (`strheight("O", units = "inches") * 72 / 12` after `par(family=, font=)`). forest() computes `cex` from
# it after setting the first of its `fonts`. A family that is not in the table (one the pdf device does not know, or one
# of its CID families such as "Japan1", "Korea1", "CNS1", "GB1") is measured by R with an ascent of 0.88 em in all faces.
const _PLOT_FONT_ASCENT = Dict{String,NTuple{4,Float64}}(
    "" => (0.718, 0.718, 0.718, 0.718), "sans" => (0.718, 0.718, 0.718, 0.718), "Helvetica" => (0.718, 0.718, 0.718, 0.718),
    "Helvetica-Narrow" => (0.718, 0.718, 0.718, 0.718), "NimbusSanCond" => (0.718, 0.718, 0.718, 0.718),
    "serif" => (0.662, 0.676, 0.653, 0.669), "Times" => (0.662, 0.676, 0.653, 0.669), "NimbusRom" => (0.662, 0.676, 0.653, 0.669),
    "URWTimes" => (0.662, 0.676, 0.653, 0.669), "URW2Times" => (0.662, 0.676, 0.653, 0.669),
    "mono" => (0.562, 0.562, 0.562, 0.562), "Courier" => (0.562, 0.562, 0.562, 0.562),
    "AvantGarde" => (0.74, 0.74, 0.74, 0.74), "Bookman" => (0.681, 0.681, 0.681, 0.681), "URWBookman" => (0.681, 0.681, 0.681, 0.681),
    "NewCenturySchoolbook" => (0.722, 0.722, 0.722, 0.722), "CenturySch" => (0.722, 0.722, 0.722, 0.722),
    "Palatino" => (0.692, 0.681, 0.692, 0.681), "URWPalladio" => (0.692, 0.681, 0.692, 0.681),
    "URWGothic" => (0.739, 0.739, 0.739, 0.739), "NimbusMon" => (0.563, 0.584, 0.563, 0.583),
    "NimbusMonoPS" => (0.563, 0.564, 0.563, 0.564), "NimbusSan" => (0.729, 0.729, 0.729, 0.729),
    "URWHelvetica" => (0.729, 0.729, 0.729, 0.729), "URW2Helvetica" => (0.729, 0.729, 0.729, 0.729),
    "URW2HelveticaItalic" => (0.729, 0.729, 0.729, 0.729), "ArialMT" => (0.715, 0.715, 0.715, 0.715))

const _PLOT_FONT_ASCENT_OTHER = (0.88, 0.88, 0.88, 0.88)

# `fnt` is the value of `_plot_fonts()`: (families, faces) or `nothing` (the device's family, face 1)
function _plot_font_ascent(fnt)
    fnt === nothing && return 0.718
    a = get(_PLOT_FONT_ASCENT, fnt[1][1], _PLOT_FONT_ASCENT_OTHER)
    face = fnt[2][1]
    a[(isinteger(face) && 1 <= face <= 4) ? Int(face) : 1]
end

# R: the "diamond" polygon of forest() / addpoly(): xs, ys of the summary estimate polygon (points outside alim dropped)
function _plot_diamond(lb, b, ub, row, polheight, alim)
    pl = _PLOT_POLYLEN
    xs = vcat(_plot_seq(lb, b, pl), _plot_seq(b, ub, pl), _plot_seq(ub, b, pl), _plot_seq(b, lb, pl))
    poladds = [i * (polheight / (pl - 1)) for i in 0:pl-1]
    ys = vcat(row .+ poladds, row + polheight .- poladds, row .- poladds, row - polheight .+ poladds)
    sel = (xs .> alim[1]) .& (xs .< alim[2])
    xs[sel], ys[sel]
end

_plot_arrow_xy(side::Symbol, alim, arrowwidth, y, arrowheight) = side == :l ?
    ([alim[1], alim[1] + arrowwidth, alim[1] + arrowwidth, alim[1]], [y, y + arrowheight, y - arrowheight, y]) :
    ([alim[2], alim[2] - arrowwidth, alim[2] - arrowwidth, alim[2]], [y, y + arrowheight, y - arrowheight, y])

# R: forest.rma() / forest.default() / forest.cumul.rma(), "adjust annosym for tabular figures" (the hidden `tabfig`
# argument): 1 = thin spaces, minus sign, en space; 2 = en dash instead of the minus; 3 = figure space instead of the en space
function _plot_tabfig(asym, tabfig)
    tabfig isa Real || return asym
    tabfig == 1 && return ["\u2009[", ",\u2009", "]", "\u2212", "\u2002"]
    tabfig == 2 && return ["\u2009[", ",\u2009", "]", "\u2013", "\u2002"]
    tabfig == 3 && return ["\u2009[", ",\u2009", "]", "\u2212", "\u2007"]
    asym
end

# R: the 'fonts' argument of forest() / addpoly(): the font families of the study labels, the annotations and (forest
# only) the ilab columns; a named vector in R gives family = font face, here pairs or a NamedTuple. Returns
# (families, faces) with `n` elements each, or `nothing` when not given (the device's family, face 1).
function _plot_fonts(fonts, n::Integer)
    fonts === nothing && return nothing
    fonts isa Tuple{Vector{String},Vector{Float64}} && return (fonts[1][1:min(n, end)], fonts[2][1:min(n, end)])   # from forest(), for addpoly()
    ps = fonts isa NamedTuple ? collect(pairs(fonts)) : fonts isa Union{AbstractString,Pair} ? [fonts] : collect(fonts)
    fam = String[string(p isa Pair ? p.first : p) for p in ps]
    face = Float64[p isa Pair ? float(p.second) : 1.0 for p in ps]
    if n == 3                          # R: forest.rma()
        length(fam) == 1 && (fam = fill(fam[1], 3); face = fill(face[1], 3))
        length(fam) == 2 && (fam = [fam[1], fam[2], fam[1]]; face = [face[1], face[2], face[1]])
    else                               # R: addpoly.default(), .expand1(fonts, 2L)
        length(fam) == 1 && (fam = fill(fam[1], n); face = fill(face[1], n))
    end
    length(fam) >= n || throw(ArgumentError("Argument 'fonts' must be of length 1 to $n."))
    (fam[1:n], face[1:n])
end

# R sets par(family=, font=) for the whole figure and switches it around the ilab columns (3rd font) and the annotations
# (2nd font). R's graphics calls do not carry these settings, so they are added to the recorded calls made since call `i0`:
# `family` on every call that draws text, and `font` on the text calls that give none (R: par("font") applies).
# `marks` holds the index ranges (after, upto) of the ilab calls and of the annotation calls.
function _plot_fonts_tag!(calls, i0::Integer, fnt, marks)
    fnt === nothing && return nothing
    fam, face = fnt
    for i in (i0 + 1):length(calls)
        c = calls[i]
        c.fn in ("text", "mtext", "axis") || continue
        g = (length(fam) >= 3 && marks[1] < i <= marks[2]) ? 3 : (marks[3] < i <= marks[4]) ? 2 : 1
        c.args["family"] = fam[g]
        (c.fn != "axis" && face[g] != 1 && !haskey(c.args, "font")) && (c.args["font"] = face[g])
    end
    nothing
end

# R: text(labels = ilab[, l]) of a numeric column draws as.character() of the numbers (7, not 7.0)
_plot_ilabstr(v) = (v isa AbstractFloat && !isnan(v)) ? _hrnum(v) : string(v)

# R: .chkddd-like annosym handling
function _plot_annosym(a)
    a === nothing && return [" [", ", ", "]", "-", " "]
    a = collect(String, a)
    length(a) == 3 && (a = vcat(a, ["-", " "]))
    length(a) == 4 && (a = vcat(a, [" "]))
    length(a) == 5 || throw(ArgumentError("Argument 'annosym' must be a vector of length 3 (or 4 or 5)."))
    a
end

# digits: a single value, or a vector; R: digits[[1]] annotations, digits[[2]] axis labels, digits[[3]] weights.
# An Integer element mimics R's `2L` (trailing zeros of axis labels are dropped), a Float64 mimics `2`.
function _plot_digits3(d)
    dv = d isa AbstractVector ? collect(Any, d) : Any[d]
    length(dv) == 1 && (dv = Any[dv[1], dv[1], dv[1]])
    length(dv) == 2 && (dv = Any[dv[1], dv[2], dv[1]])
    dv
end

# R: formatC(x, width = w) of a character vector goes through format(), which pads to the common width of the vector:
# at least `w`, and at least the longest string
_plot_fc_width(col::AbstractVector{<:AbstractString}, w::Integer) = (m = max(w, maximum(length.(col); init=0)); [lpad(v, m) for v in col])

# R: annotation text of forest()/addpoly(): fmtx per column, formatC(width), paste0 of the pieces
function _plot_annotext(cols::Vector{Vector{Float64}}, digits1::Integer, width, annosym)
    f = [r_fmtx(c, digits1) for c in cols]
    w = width === nothing ? [maximum(length.(c)) for c in f] : (width isa AbstractVector ? collect(Int, width) : fill(Int(width), length(cols)))
    length(w) == length(cols) || throw(ArgumentError("Length of the 'width' argument ($(length(w))) does not match the number of annotation columns ($(length(cols)))."))
    n = length(f[1])
    out = String[]
    f = [_plot_fc_width(f[j], w[j]) for j in 1:3]
    for i in 1:n
        s = f[1][i] * annosym[1] * f[2][i] * annosym[2] * f[3][i] * annosym[3]
        push!(out, s)
    end
    out, w
end

# R: the 'showweights' argument of forest.rma(): a logical, or "diagonal" / "rowsum" (match.arg). Row-sum weights only
# exist for rma.mv fits (other fits use the diagonal weights) and need an intercept-only model.
function _plot_showweights(showweights, x)
    weighttype = "diagonal"
    if showweights isa AbstractString
        sw = String(showweights)
        mt = sw in ("diagonal", "rowsum") ? [sw] : (isempty(sw) ? String[] : [o for o in ("diagonal", "rowsum") if startswith(o, sw)])
        length(mt) == 1 || throw(ArgumentError("'arg' should be one of \u201cdiagonal\u201d, \u201crowsum\u201d"))
        weighttype = mt[1]
        (weighttype == "rowsum" && !(x isa _PlotFitView && getfield(x, :fit) isa RmaMv)) && (weighttype = "diagonal")
        (weighttype == "rowsum" && !x.int_only) && throw(ErrorException("Row-sum weights are only meaningful for intercept-only models."))
        showweights = true
    end
    showweights isa Bool || throw(ErrorException("Argument 'showweights' must be a logical."))
    showweights, weighttype
end

"""
    forest_trace(x; rec=nothing, par_cex=1.0, mfrow=(1,1), annotate=true, addfit=true, addpred=false, predstyle="line",
                 header=true, xlim, alim, olim, ylim, at, steps=5, level, refline=0, digits=2, width, xlab, slab, mlab,
                 ilab, ilab_lab, ilab_xpos, ilab_pos, order, transf, atransf, targs, rows, efac=1, pch=15, psize,
                 plim=(0.5,1.5), colout, colci, col, border, shade, colshade, lty, cex, cex_lab, cex_axis,
                 top=3, rowadj, textpos, annosym, xlabadj, xlabfont=1, at_lab, showweights=false, preddist,
                 predlim, predtail, predtype, pi_type, decreasing=false) -> NamedTuple

Translation of R's `forest.rma()` for `RmaUni`, `RmaMh` and `RmaPeto` fits, recording the graphics calls in R's order into
`rec` (a [`Recorder`](@ref); a new one if `nothing`). `par_cex`/`mfrow` mimic `par("cex")` and `par("mfrow")`
(0.83 and (2,2) inside `plot.rma.*`). `digits` elements given as `Integer` mimic R's `2L` (axis labels drop trailing
zeros), as `Float64` mimic `2`.

- `order`: a vector (of the length of the original data set; `decreasing=true` reverses it as R's `order(decreasing=TRUE)`) or one
  of `"rev"`, `"est"`, `"obs"`, `"yi"`, `"fit"`, `"prec"`, `"vi"`, `"resid"`, `"rstandard"`, `"abs.resid"`, `"abs.rstandard"`
  (partial names are matched, with R's error otherwise).
- `predtype` (or `pi_type`): passed on to `predict` ("default", "simple", "riley", "t", "tN").
- `pch`, `psize`, `colout`, `colci`: scalars or vectors of the length of the original data set; `shade` can be a logical or numeric
  vector; `addpred` can be a number (true unless 0, as in R's `&& addpred`).
- `showweights`: `true`/`false`, or `"diagonal"` / `"rowsum"` (partial matching as in R; row-sum weights exist for
  `rma_mv` fits with an intercept-only model, other fits use the diagonal weights).
- `predstyle`: `"shade"` shades the prediction interval by the predictive density; `"dist"` draws the density. Both
  need a transformation that R knows how to back-transform (`exp`, `transf_ztor`, `tanh`, `transf_ilogit`,
  `transf_iarcsin`, `transf_iprobit`, `transf_iahw`, `transf_iabt`), otherwise an error as in R.
- `predlim`: two limits on the plotted scale for the drawn density (mapped back through the inverse of `transf`).
- `predtail`: for `"dist"`, the point at which the two tail colours switch, as a number or a string such as `"<0"`.
- `na_action`: R's `options(na.action)`. `"na.omit"` leaves studies with missing values out of the plot, `"na.exclude"` and
  `"na.pass"` keep a row (with its label) for them, `"na.fail"` stops. Give it here: the value a model was fitted with is not
  used. Also taken by `forest_default_trace`, `forest_cumul_trace` and `addpoly_default`.
- `clim`: the older name of `olim` (R reads it from `...`); when given it replaces `olim`. Also taken by
  `forest_default_trace` and `forest_cumul_trace`.
- `fonts`: the font families of the study labels, the annotations and the `ilab` columns (one, two or three names such as
  `"sans"`, `"serif"`, `"mono"`; pairs like `"serif" => 2` also set the font face, as a named vector does in R). R sets
  them with `par()`; here they are recorded as `family` (and `font`) on the calls that draw text, and `addpoly` reuses them.
  As in R, the first font also enters the default `cex` when the rows are dense (R measures a line of text in that font).
- `tabfig`: `1`, `2` or `3` replaces `annosym` by symbols for fonts with tabular figures, as R's hidden argument does
  (thin spaces around the brackets, a minus sign or an en dash, an en space or a figure space for padding).
- `preddist`: a custom predictive distribution: a numeric vector of draws (smoothed as R's `density()`), a pair
  `(xs, ys)` of vectors, or a `NamedTuple`/`Dict` with `x`, `y` (or `samples`) and optional `level`, `pi_lb`, `pi_ub`.
  Its `level` replaces the confidence level for the interval label, and the interval bounds come from it.

Returns R's list (`xlim`, `alim`, `at`, `ylim`, `rows`, `cex`, `cex_lab`, `cex_axis`,
`ilab_xpos`, `ilab_pos`, `textpos`, `areas`) plus `slab` and `annotext` (in plotting order), `trace`. As in R, the settings used by `addpoly` are kept.
"""
function forest_trace(x::Union{RmaUni,RmaMh,RmaPeto,_PlotFitView}; rec=nothing, par_cex::Real=1.0, mfrow=(1, 1),
                      annotate::Bool=true, addfit::Bool=true, addpred=false, predstyle=nothing, header=true,
                      xlim=nothing, alim=nothing, olim=nothing, clim=nothing, ylim=nothing, at=nothing, steps::Int=5, level=nothing,
                      refline=0, digits=2, width=nothing, xlab=nothing, slab=nothing, mlab=nothing, ilab=nothing,
                      ilab_lab=nothing, ilab_xpos=nothing, ilab_pos=nothing, order=nothing, transf=nothing,
                      atransf=nothing, targs=nothing, rows=nothing, efac=1, pch=15, psize=nothing, plim=(0.5, 1.5),
                      colout=nothing, colci=nothing, col=nothing, border=nothing, shade=nothing, colshade=nothing,
                      lty=nothing, cex=nothing, cex_lab=nothing, cex_axis=nothing, top=3, rowadj=nothing,
                      textpos=nothing, annosym=nothing, xlabadj=nothing, xlabfont=1, at_lab=nothing,
                      showweights=false, preddist=nothing, predlim=nothing, predtail=nothing, predtype=nothing, pi_type=nothing,
                      decreasing::Bool=false, order_call::Bool=false, tabfig=nothing, fonts=nothing, na_action="na.omit", draw::Bool=false, file=nothing, subset=nothing)
    subset === nothing || throw(ArgumentError("Function does not have a 'subset' argument."))     # R: forest.rma
    na = _naact(na_action)                     # R: na.act <- getOption("na.action")
    isuni = x isa Union{RmaUni,_PlotFitView}   # _PlotFitView: rma.mv and selmodel fits (forest_regplot_mv_selmodel.jl)
    r = rec === nothing ? Recorder() : rec
    fnt = _plot_fonts(fonts, 3); fnt_i0 = length(r.calls); fnt_marks = [0, 0, 0, 0]
    (transf isa Function && atransf isa Function) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    showweights, weighttype = _plot_showweights(showweights, x)
    if predstyle !== nothing && addpred === false
        addpred = true       # specifying predstyle sets addpred = TRUE
    end
    ps = predstyle === nothing ? "line" : _matcharg(predstyle, ("line", "line2", "polygon", "diamond", "bar", "shade", "dist"))
    # R: `addpred` is used as a logical (`&& addpred`, so a number counts as TRUE when it is not 0) in the intercept-only branch
    # and as `isTRUE(addpred)` for the meta-regression fitted values
    addpred_true = addpred === true
    if addpred isa Bool
        addpred_lgl = addpred
    elseif addpred isa Number
        addpred_lgl = addpred != 0
    elseif hasproperty(x, :int_only) && !x.int_only      # R: with moderators only isTRUE(addpred) is asked, so a text value has no effect
        addpred_lgl = false
    else
        throw(ErrorException("invalid 'y' type in 'x && y'"))
    end
    # R: predtype (also given as pi.type) is passed on to predict()
    ptype_kw = predtype !== nothing ? (; predtype=lowercase(String(predtype))) : pi_type !== nothing ? (; predtype=lowercase(String(pi_type))) : (;)
    ps_ext = ps in ("line2", "polygon", "diamond", "bar", "shade", "dist")
    lvl = _level(level === nothing ? x.level : level)
    predlevel = lvl      # R: needed when 'preddist' carries its own level
    pdist_p = nothing
    if preddist !== nothing
        pdist_p = _plot_prep_preddist(preddist, lvl, r)
        predlevel = pdist_p.level
    end
    digv = _plot_digits3(digits)
    dig1 = _plot_dig(digv[1]); dig2 = _plot_dig(digv[2])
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
    ltyv = _plot_lty_vec(lty, ["dotted", "solid"], ["solid", "dotted", "solid"])
    ef = Float64[float(e) for e in (efac isa AbstractVector ? (length(efac) == 1 ? fill(efac[1], 4) : efac) : fill(efac, 4))]
    length(efac isa AbstractVector ? efac : [efac]) == 2 && (ef = ef[[1, 1, 2, 2]])
    length(efac isa AbstractVector ? efac : [efac]) == 3 && (ef = ef[[1, 2, 3, 3]])
    ef = [e == 0 ? NaN : e for e in ef]
    asym = _plot_tabfig(_plot_annosym(annosym), tabfig)
    measure = x.measure
    transf_f = transf isa Function ? transf : nothing
    atransf_f = atransf isa Function ? atransf : nothing
    estlab = _setlab(measure, transf_f, atransf_f, 3; short=true)
    header_right = string(estlab, asym[1], _pct(lvl, dig1), "% CI", asym[3])
    header_left = "Study"
    if header isa Bool
        header || (header_left = nothing; header_right = nothing)
    else
        header isa AbstractString && (header = String[header])      # R: a character vector of length 1
        header isa AbstractVector{<:AbstractString} || throw(ArgumentError("Argument 'header' must either be a logical or character vector."))
        if length(header) == 1
            header_left = header[1]
        else
            header_left = header[1]; header_right = header[2]
        end
    end
    annotate || (header_right = nothing)
    clim === nothing || (olim = clim)       # R: 'clim' (the older name, read from ...) replaces 'olim'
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
    kall = _rkall(x)   # R: x$k.all, the rows of the original data (before 'subset')
    slab_null = false
    local slabv::Vector{String}
    if slab === nothing
        if x.slab_null
            slabv = ["Study " * string(i) for i in x.ids]
            slab_null = true
        else
            slabv = copy(_slabs(x))
        end
    else
        if length(slab) == 1 && (slab[1] === missing || (slab[1] isa Number && isnan(slab[1])))
            slabv = fill("", kall); slab_null = true
        else
            length(slab) == kall || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the original dataset ($(kall))."))
            slabv = String[s === missing ? "NA" : _slabtext(s) for s in slab]     # R: an NA label is drawn as "NA"
        end
        slabv = _rsub(slabv, x)
    end
    ilabm = nothing
    if ilab !== nothing
        ilabm = ilab isa AbstractMatrix ? Matrix{Any}(ilab) : reshape(collect(Any, ilab), :, 1)
        size(ilabm, 1) == kall || throw(ArgumentError("Length of the 'ilab' argument ($(size(ilabm, 1))) does not correspond to the size of the original dataset ($(kall))."))
        ilabm = _rsub(ilabm, x)
    end
    pchv = _rsub(_plot_expand1(pch, kall, "pch"), x)
    psizev = psize === nothing ? nothing : _rsub(_plot_expand1(psize, kall, "psize"), x)
    coloutv = _rsub(_plot_expand1(colout === nothing ? "black" : colout, kall, "colout"), x)
    colciv = _rsub(_plot_expand1(colci === nothing ? (colout === nothing ? "black" : colout) : colci, kall, "colci"), x)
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
        # R: .chksubset(shade, x$k.all) and .getsubset(shade, x$subset)
        length(shade) == kall || throw(ArgumentError("Length of the 'shade' argument ($(length(shade))) is not of length k = $kall."))
        shadev = _rsub(collect(shade), x)
    elseif shade isa AbstractVector{<:Real} || shade isa Real
        shade_type = "numeric"; shadev = collect(Float64, shade isa Real ? [shade] : shade)
    end

    # fitted values
    local pred, pred_ci_lb, pred_ci_ub
    pi_null = false
    if int_only
        pred = x.X_f * (isuni ? x.beta : [x.beta])
        pred_ci_lb = fill(NaN, k); pred_ci_ub = fill(NaN, k)
    else
        pr = predict(x; level=lvl, na_action="na.pass", ptype_kw...)
        pred = collect(Float64, pr.pred)
        # R: predict() of a FE / EE / CE fit has no pi.lb / pi.ub (NULL); pred.ci.lb is then NULL and seq() stops in the loop below
        pi_null = addpred_true && pr isa PredictRma && _pred_nopi(pr)
        if addpred_true
            pred_ci_lb = collect(Float64, _pi_lb(pr)); pred_ci_ub = collect(Float64, _pi_ub(pr))
        else
            pred_ci_lb = collect(Float64, pr.ci_lb); pred_ci_ub = collect(Float64, pr.ci_ub)
        end
    end
    weights_v = try
        collect(Float64, weights(x; type=weighttype, na_action="na.pass"))
    catch
        ones(k)
    end

    # sort the data if requested
    if order !== nothing
        local sortvec
        if order isa AbstractString
            o = _matcharg(order, ("rev", "est", "obs", "yi", "fit", "prec", "vi", "resid", "rstandard", "abs.resid", "abs.rstandard"))
            lexo(a, b) = sortperm(collect(zip(a, b)))
            zres() = collect(Float64, rstandard(x isa _PlotFitView ? getfield(x, :fit) : x; na_action="na.pass").z)
            sortvec = o == "rev" ? collect(k:-1:1) : o in ("est", "obs", "yi") ? sortperm(yi) : o == "fit" ? sortperm(pred) :
                      o in ("prec", "vi") ? lexo(vi, yi) : o == "resid" ? lexo(yi .- pred, yi) :
                      o == "rstandard" ? lexo(zres(), yi) : o == "abs.resid" ? lexo(abs.(yi .- pred), yi) : lexo(abs.(zres()), yi)
        else
            length(order) == kall || throw(ArgumentError("Length of the 'order' argument ($(length(order))) does not correspond to the size of the original dataset ($(kall))."))
            if order_call
                sortvec = collect(Int, order)
                # a fit made with 'subset': the positions among the rows of the fit, in the order given (R maps them
                # with .getsubset(sort.vec, x$subset) - sum(!x$subset), which can leave a study out; see COMPATIBILITY.md)
                length(x.ids) == kall || (sortvec = Int[findfirst(==(o), x.ids) for o in sortvec if o in x.ids])
            else
                # R: order(order, decreasing = decreasing): stable, NAs last; for a fit made with 'subset' the values
                # of the rows of the fit are sorted (R's mapping can leave a study out; see COMPATIBILITY.md)
                ov = collect(_rsub(order, x)); nn = findall(v -> !(v isa Number && isnan(v)) && v !== missing, ov)
                sortvec = vcat(nn[sortperm(ov[nn]; rev=decreasing)], setdiff(eachindex(ov), nn))
            end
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
    # NAs in yi / vi / X: left out of the plot only under "na.omit"; "na.exclude" / "na.pass" keep their rows
    yiviXna = [isnan(yi[i]) || isnan(vi[i]) || any(isnan, X[i, :]) for i in 1:k]
    any(yiviXna) && na == :fail && throw(ErrorException("Missing values in results."))
    if any(yiviXna) && na == :omit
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

    crit = _plot_qnorm(lvl / 2; lower_tail=false)
    ci_lb = yi .- crit .* sqrt.(vi)
    ci_ub = yi .+ crit .* sqrt.(vi)
    if transf_f !== nothing
        yi = _plot_sapply(transf_f, yi, targs); ci_lb = _plot_sapply(transf_f, ci_lb, targs); ci_ub = _plot_sapply(transf_f, ci_ub, targs)
        pred = _plot_sapply(transf_f, pred, targs)
        pred_ci_lb = _plot_sapply(transf_f, pred_ci_lb, targs); pred_ci_ub = _plot_sapply(transf_f, pred_ci_ub, targs)
    end
    ci_lb, ci_ub = _plot_psort(ci_lb, ci_ub)
    pred_ci_lb, pred_ci_ub = _plot_psort(pred_ci_lb, pred_ci_ub)
    if olim !== nothing
        yi = _plot_applyolim(yi, olim); ci_lb = _plot_applyolim(ci_lb, olim); ci_ub = _plot_applyolim(ci_ub, olim)
        pred = _plot_applyolim(pred, olim); pred_ci_lb = _plot_applyolim(pred_ci_lb, olim); pred_ci_ub = _plot_applyolim(pred_ci_ub, olim)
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
        atv = alim_spec ? _plot_seq(alimv[1], alimv[2], steps) : _r_pretty(cmin, cmax; n=steps - 1)
    else
        atv = Float64.(collect(at))
        atv[atv .< alimv[1]] .= alimv[1]; atv[atv .> alimv[2]] .= alimv[2]
        atv = unique(atv)
    end
    local at_labv::Vector{String}
    if at_lab === nothing
        vv = atransf_f === nothing ? atv : _plot_sapply(atransf_f, atv, targs)
        at_labv = r_fmtx(vv, dig2; drop0=_plot_isint(digv[2]))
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
    abline!(r; h=ylimv[2] - (top - 1), lty=_plot_lty_check(ltyv[3]))
    usr = r.usr
    _reflines!(r, refline, usr[3], ylimv[2] - (top - 1))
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

    pl = _PLOT_POLYLEN
    polheight = (height / 100) * cexv * ef[3]
    if addfit && !int_only
        for i in 1:k
            isnan(pred[i]) && continue
            pi_null && throw(ErrorException("'from' must be of length 1"))
            xs = vcat(_plot_seq(pred_ci_lb[i], pred[i], pl), _plot_seq(pred[i], pred_ci_ub[i], pl), _plot_seq(pred_ci_ub[i], pred[i], pl), _plot_seq(pred[i], pred_ci_lb[i], pl))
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
        if isuni || x isa Union{RmaMh,RmaPeto}    # R: predict(x, level = level) for every class, so rma.mh / rma.peto fits honour 'level'
            pr = predict(x; level=lvl, ptype_kw...)
            pr_raw = pr
            beta = pr.pred[1]; beta_ci_lb = pr.ci_lb[1]; beta_ci_ub = pr.ci_ub[1]
            beta_pi_lb = _pi_lb(pr) === nothing ? NaN : _pi_lb(pr)[1]; beta_pi_ub = _pi_ub(pr) === nothing ? NaN : _pi_ub(pr)[1]
        else
            beta = x.beta; beta_ci_lb = x.ci_lb; beta_ci_ub = x.ci_ub; beta_pi_lb = NaN; beta_pi_ub = NaN
        end
        if pdist_p !== nothing
            beta_pi_lb, beta_pi_ub = _plot_preddist_bounds(pdist_p, predlevel)
        end
        if transf_f !== nothing
            beta = _plot_sapply(transf_f, [beta], targs)[1]
            beta_ci_lb = _plot_sapply(transf_f, [beta_ci_lb], targs)[1]; beta_ci_ub = _plot_sapply(transf_f, [beta_ci_ub], targs)[1]
            beta_pi_lb = _plot_sapply(transf_f, [beta_pi_lb], targs)[1]; beta_pi_ub = _plot_sapply(transf_f, [beta_pi_ub], targs)[1]
        end
        beta_ci_lb, beta_ci_ub = (v = _plot_psort([beta_ci_lb], [beta_ci_ub]); (v[1][1], v[2][1]))
        beta_pi_lb, beta_pi_ub = (v = _plot_psort([beta_pi_lb], [beta_pi_ub]); (v[1][1], v[2][1]))
        if olim !== nothing
            beta = _plot_applyolim([beta], olim)[1]
            beta_ci_lb = _plot_applyolim([beta_ci_lb], olim)[1]; beta_ci_ub = _plot_applyolim([beta_ci_ub], olim)[1]
            beta_pi_lb = _plot_applyolim([beta_pi_lb], olim)[1]; beta_pi_ub = _plot_applyolim([beta_pi_ub], olim)[1]
        end
        if !fe && addpred_lgl
            if ps == "line" || ps == "line2"
                segments!(r, max(beta_pi_lb, alimv[1]), -1.0, min(beta_pi_ub, alimv[2]), -1.0; lty=_plot_lty_check(ltyv[2]), col=colv[2])
                if beta_pi_lb >= alimv[1]
                    segments!(r, beta_pi_lb, -1 - ciendheight, beta_pi_lb, -1 + ciendheight; col=colv[2])
                else
                    ax, ay = _plot_arrow_xy(:l, alimv, arrowwidth, -1.0, arrowheight)
                    polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
                end
                if beta_pi_ub <= alimv[2]
                    segments!(r, beta_pi_ub, -1 - ciendheight, beta_pi_ub, -1 + ciendheight; col=colv[2])
                else
                    ax, ay = _plot_arrow_xy(:r, alimv, arrowwidth, -1.0, arrowheight)
                    polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
                end
            end
            if ps in ("polygon", "diamond")
                poladds = [j * (pipolheight / (pl - 1)) for j in 0:pl-1]
                xs = vcat(_plot_seq(beta_pi_lb, beta, pl), _plot_seq(beta, beta_pi_ub, pl), _plot_seq(beta_pi_ub, beta, pl), _plot_seq(beta, beta_pi_lb, pl))
                ys = vcat(-2 .+ poladds, -2 + pipolheight .- poladds, -2 .- poladds, -2 - pipolheight .+ poladds)
                sel = (xs .> alimv[1]) .& (xs .< alimv[2])
                polygon!(r; x=xs[sel], y=ys[sel], col=colv[2], border=borderv[2])
            end
            if ps == "bar"
                if beta_pi_lb >= alimv[1]
                    rect!(r, beta_pi_lb, -2 - barheight, beta, -2 + barheight; col=colv[2], border=borderv[2])
                else
                    rect!(r, alimv[1] + arrowwidth, -2 - barheight, beta, -2 + barheight; col=colv[2], border=borderv[2])
                    ax, ay = _plot_arrow_xy(:l, alimv, arrowwidth, -2.0, barheight)
                    polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
                end
                if beta_pi_ub <= alimv[2]
                    rect!(r, beta_pi_ub, -2 - barheight, beta, -2 + barheight; col=colv[2], border=borderv[2])
                else
                    rect!(r, alimv[2] - arrowwidth, -2 - barheight, beta, -2 + barheight; col=colv[2], border=borderv[2])
                    ax, ay = _plot_arrow_xy(:r, alimv, arrowwidth, -2.0, barheight)
                    polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
                end
            end
        end
        if !fe && addpred_lgl && ps in ("shade", "dist")
            if pdist_p === nothing && pr_raw === nothing
                throw(ErrorException("Cannot extract the SE of the prediction interval."))
            end
            _plot_predshade!(r, ps, -2.0, -2.5; pred0=pr_raw.pred[1], pse=pr_raw.pi_se[1], pdist=pr_raw.pi_dist,
                             pddf=pr_raw.pi_dist == "norm" ? Inf : float(pr_raw.pi_ddf[1]), pd=pdist_p, predlim=predlim,
                             predtail=predtail, predlevel=predlevel, transf_f=transf_f, colv=colv, borderv=borderv, alimv=alimv,
                             olim=olim, barheight=barheight, efac4=ef[4], pi_lb=beta_pi_lb, pi_ub=beta_pi_ub)
        end
        xs, ys = _plot_diamond(beta_ci_lb, beta, beta_ci_ub, -1.0, polheight, alimv)
        polygon!(r; x=xs, y=ys, col=colv[1], border=borderv[1])
        mlab_v = mlab === nothing ? [fe ? (method == "FE" ? "Fixed-Effect Model" : method == "EE" ? "Equal-Effects Model" : "Common-Effect Model") : "Random-Effects Model"] :
                 collect(String, mlab isa AbstractString ? [mlab] : mlab)
        if length(mlab_v) == 1 && ps_ext
            mlab_v = [mlab_v[1], string(ps == "dist" ? "Predictive Distribution" : "Prediction Interval", asym[1], _pct(predlevel, dig1), "% PI", asym[3])]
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
    _plot_ci_ends!(r, yi, vi, ci_lb, ci_ub, rowsv, colciv, alimv, ltyv[1], ciendheight, arrowwidth, arrowheight)

    text!(r, textposv[1], rowsv .+ rowadjv[1], slabv; pos=4.0, cex=cexv)
    ilab_xposv = ilab_xpos; ilab_posv = ilab_pos
    if ilabm !== nothing
        if ilab_xposv === nothing
            dist = cmin - xlimv[1]
            ilab_xposv = ncol_ilab == 1 ? [xlimv[1] + dist * 0.75] : ncol_ilab == 2 ? xlimv[1] .+ dist .* [0.65, 0.85] :
                         ncol_ilab == 3 ? xlimv[1] .+ dist .* [0.60, 0.75, 0.90] : _plot_seq(xlimv[1] + dist * 0.5, xlimv[1] + dist * 0.9, ncol_ilab)
        end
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
    annotext_out = nothing
    if annotate
        local cols::Vector{Vector{Float64}}
        if atransf_f !== nothing
            f(v) = _plot_sapply(atransf_f, v, targs)
            if addfit && int_only
                ps_ext ?
                    (cols = [f(vcat(yi, beta, NaN)), f(vcat(ci_lb, beta_ci_lb, beta_pi_lb)), f(vcat(ci_ub, beta_ci_ub, beta_pi_ub))]) :
                    (cols = [f(vcat(yi, beta)), f(vcat(ci_lb, beta_ci_lb)), f(vcat(ci_ub, beta_ci_ub))])
            else
                cols = [f(yi), f(ci_lb), f(ci_ub)]
            end
            cols[2], cols[3] = _plot_psort(cols[2], cols[3])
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
            dig3 = _plot_dig(digv[3])
            fcols = [r_fmtx(wcol, dig3), [r_fmtx(c, dig1) for c in cols]...]
            fitrow && (fcols[1][ps_ext ? end - 1 : end] = "100")
            wv = width === nothing ? [maximum(length.(c)) for c in fcols] :
                 (width isa AbstractVector ? collect(Int, width) : fill(Int(width), 4))
            length(wv) == 4 || throw(ArgumentError("Length of the 'width' argument ($(length(wv))) does not match the number of annotation columns (4)."))
            fcols = [_plot_fc_width(fcols[j], wv[j]) for j in 1:4]
            width_out = wv[2:end]
            wsym = "%" * repeat(string(first(asym[1])), 3)
            annotext = [string(fcols[1][i], wsym, fcols[2][i], asym[1], fcols[3][i], asym[2], fcols[4][i], asym[3]) for i in eachindex(fcols[1])]
        else
            annotext, width_out = _plot_annotext(cols, dig1, width, asym)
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
        fnt_marks[3] = length(r.calls)
        if addfit && int_only
            ypos = ps_ext ? vcat(rowsv, -1.0, -2.0) : vcat(rowsv, -1.0)
            text!(r, textposv[2], ypos .+ rowadjv[2], annotext; pos=2.0, cex=cexv)
        else
            text!(r, textposv[2], rowsv .+ rowadjv[2], annotext; pos=2.0, cex=cexv)
        end
        fnt_marks[4] = length(r.calls)
        annotext_out = annotext
    end
    for i in 1:k
        isnan(yi[i]) && continue
        (yi[i] >= alimv[1] && yi[i] <= alimv[2]) &&
            points!(r; x=yi[i], y=rowsv[i], pch=pchv[i], col=coloutv[i], cex=cexv * psize_[i])
    end
    (int_only && addfit) && abline!(r; h=0.0, lty=_plot_lty_check(ltyv[3]))
    text!(r, textposv[1], ylimv[2] - (top - 1) + 1 + rowadjv[1], header_left === nothing ? nothing : header_left; pos=4.0, font=2.0, cex=cexv)
    text!(r, textposv[2], ylimv[2] - (top - 1) + 1 + rowadjv[2], header_right === nothing ? nothing : header_right; pos=2.0, font=2.0, cex=cexv)

    res = (xlim=r.usr[1:2], alim=alimv, at=atv, ylim=ylimv, rows=rowsv, cex=cexv, cex_lab=cex_labv, cex_axis=cex_axisv,
           ilab_xpos=ilab_xposv, ilab_pos=ilab_posv, textpos=textposv, areas=[area_slab, area_forest, area_anno],
           slab=slabv, annotext=annotext_out)
    _PLOT_FOREST_ENV[] = Dict{Symbol,Any}(:xlim => res.xlim, :alim => alimv, :at => atv, :ylim => ylimv, :rows => rowsv,
        :cex => cexv, :cex_lab => cex_labv, :cex_axis => cex_axisv, :textpos => textposv,
        :level => lvl, :annotate => annotate, :digits => digv[1], :width => width_out, :transf => transf_f,
        :atransf => atransf_f, :targs => targs, :olim => olim, :efac => ef, :rowadj => rowadjv,
        :fonts => fnt, :annosym => asym)
    _plot_fonts_tag!(r.calls, fnt_i0, fnt, fnt_marks)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    merge(res, (trace=r.calls, rec=r, fig=fig))
end

# ---- predictive distribution drawing shared by forest.rma() and addpoly.default() (predstyle "shade" and "dist") ----

# R: funmatch of forest.rma() / addpoly.default(): which of exp, transf.ztor, tanh, transf.ilogit, plogis,
# transf.iarcsin, transf.iprobit, pnorm, transf.iahw, transf.iabt the transformation is (1 to 10; plogis and pnorm have
# no Julia counterpart in this package, so 5 and 8 are never matched). Anything else is an error, as in R.
function _plot_funmatch(f)
    f === exp && return 1
    f === transf_ztor && return 2
    f === tanh && return 3
    f === transf_ilogit && return 4
    f === transf_iarcsin && return 6
    f === transf_iprobit && return 7
    f === transf_iahw && return 9
    f === transf_iabt && return 10
    throw(ErrorException("Chosen transformation not (currently) possible with this 'predstyle'."))
end

# R: the back-transformation applied to 'predlim' (log, atanh, qlogis, transf.arcsin, qnorm, transf.ahw, transf.abt);
# values outside the domain give NaN (R: suppressWarnings)
function _plot_predlim_inv(kind::Int, v::Real)
    isnan(v) && return NaN
    kind == 1 && return v > 0 ? _clog(v) : (v == 0 ? -Inf : NaN)
    (kind == 2 || kind == 3) && return abs(v) <= 1 ? _catanh(v) : NaN
    kind == 4 && return _k_logit(float(v))
    kind == 6 && return _k_arcsin(float(v))
    kind == 7 && return _k_probit(float(v))
    kind == 9 && return _k_ahw(float(v))
    return _k_abt(float(v))
end

# R's density() for a numeric vector (Gaussian kernel, bw = "nrd0", n = 512, as used for 'preddist' given as a sample).
# The FFT convolution of density.default is evaluated directly as a circular sum (same value, no FFT dependency).
function _plot_density(xin::AbstractVector{<:Real})
    x = Float64[v for v in xin if isfinite(v)]
    N = length(xin); nx = length(x)
    nx >= 2 || throw(ErrorException("need at least 2 points to select a bandwidth automatically"))
    totmass = nx / N
    wt = 1 / nx
    bw = _plot_bw_nrd0(x)      # R: bw.nrd0(x), one copy (plot_r_helpers.jl)
    n = 512
    from = minimum(x) - 3 * bw; to = maximum(x) + 3 * bw
    lo_ = from - 4 * bw; up = to + 4 * bw
    y = zeros(2n)
    ixmax = n - 2
    xdelta = (up - lo_) / (n - 1)
    for v in x
        xpos = (v - lo_) / xdelta
        ix = floor(Int, xpos); fx = xpos - ix
        if 0 <= ix <= ixmax
            y[ix + 1] += wt * (1 - fx); y[ix + 2] += wt * fx
        elseif ix == -1
            y[1] += wt * fx
        elseif ix == ixmax + 1
            y[ix + 1] += wt * (1 - fx)
        end
    end
    y .*= totmass
    kords = [(j - 1) * xdelta for j in 1:2n]
    for idx in (n + 2):(2n)
        kords[idx] = -kords[2n + 2 - idx]
    end
    kern = [exp(-0.5 * (k / bw)^2) / (sqrt(2π) * bw) for k in kords]
    N2 = 2n
    dens = zeros(n)
    for j in 0:n-1
        s = 0.0
        for m in 0:N2-1
            s += y[mod(m + j, N2) + 1] * kern[m + 1]
        end
        dens[j + 1] = max(0.0, s)
    end
    xords = _plot_seq_int(lo_, up, n)      # R: seq.int(lo, up, length.out = n)
    xo = _plot_seq_int(from, to, n)
    yo = Vector{Float64}(undef, n)
    for i in 1:n
        t = (xo[i] - lo_) / xdelta
        j = clamp(floor(Int, t), 0, n - 2)
        yo[i] = dens[j + 1] + (dens[j + 2] - dens[j + 1]) * (xo[i] - xords[j + 1]) / (xords[j + 2] - xords[j + 1])
    end
    (x=xo, y=yo)
end

# R: the processing of 'preddist' in forest.rma() / addpoly.default(). Accepted forms: a numeric vector of draws
# (R: density() of it), a two-element tuple/vector `(xs, ys)` (R: list), or a NamedTuple/Dict with `x` and `y` (or `xs`,
# `ys`), or `samples`, plus the optional `level`, `pi_lb`, `pi_ub` (R: list elements or attributes). Returns
# (xs, ys, pi_lb, pi_ub, level) with `nothing` for what is not supplied.
function _plot_prep_preddist(pd, predlevel, r=nothing)
    getf(o, names...) = (for nm in names
                             o isa AbstractDict && haskey(o, nm) && return o[nm]
                             o isa AbstractDict && haskey(o, String(nm)) && return o[String(nm)]
                             o isa NamedTuple && haskey(o, nm) && return o[nm]
                         end; nothing)
    isvec(v) = v isa AbstractVector && all(e -> e isa Real, v)
    lev = predlevel
    if isvec(pd) && !(pd isa Tuple)
        # numeric vector (R: attributes 'level', 'pi.lb', 'pi.ub' not available on a plain Julia vector)
        d = _plot_density(pd)
        r === nothing || push!(r.calls, TraceCall("density", Dict{String,Any}("x" => collect(Float64, pd)), nothing))
        plb = quantile(collect(Float64, pd), predlevel / 2); pub = quantile(collect(Float64, pd), 1 - predlevel / 2)
        return (xs=d.x, ys=d.y, pi_lb=plb, pi_ub=pub, level=lev)
    end
    if pd isa Union{NamedTuple,AbstractDict} && getf(pd, :samples) !== nothing
        s = collect(Float64, getf(pd, :samples))
        isvec(s) || throw(ErrorException("Argument 'preddist' must be a numeric vector."))
        l = getf(pd, :level); l !== nothing && (lev = _level(l))
        d = _plot_density(s)
        r === nothing || push!(r.calls, TraceCall("density", Dict{String,Any}("x" => s), nothing))
        plb0 = getf(pd, :pi_lb); pub0 = getf(pd, :pi_ub)
        # R: the pi.lb / pi.ub attributes are only checked for existence; the bounds then come from the cdf of the density
        if plb0 === nothing || pub0 === nothing
            return (xs=d.x, ys=d.y, pi_lb=quantile(s, lev / 2), pi_ub=quantile(s, 1 - lev / 2), level=lev)
        end
        return (xs=d.x, ys=d.y, pi_lb=nothing, pi_ub=nothing, level=lev)
    end
    local xs, ys, plb, pub
    if pd isa Union{NamedTuple,AbstractDict}
        xs = getf(pd, :x, :xs); ys = getf(pd, :y, :ys)
        (xs === nothing || ys === nothing) && throw(ErrorException("Argument 'preddist' must be a list of length >= 2."))
        l = getf(pd, :level); l !== nothing && (lev = _level(l))
        plb = getf(pd, :pi_lb); pub = getf(pd, :pi_ub)
    elseif pd isa Union{Tuple,AbstractVector} && length(pd) >= 2
        xs = pd[1]; ys = pd[2]; plb = nothing; pub = nothing
        length(pd) >= 3 && pd[3] isa NamedTuple && (plb = getf(pd[3], :pi_lb); pub = getf(pd[3], :pi_ub); l = getf(pd[3], :level); l !== nothing && (lev = _level(l)))
    elseif pd isa Union{Tuple,AbstractVector} && !isvec(pd)
        throw(ErrorException("Argument 'preddist' must be a list of length >= 2."))
    else
        throw(ErrorException("Argument 'preddist' must be a numeric vector."))
    end
    length(xs) == length(ys) || throw(ErrorException("Length of 'preddist[[1]]' does not match the length of 'preddist[[2]]'."))
    (xs=collect(Float64, xs), ys=collect(Float64, ys), pi_lb=plb === nothing ? nothing : float(plb), pi_ub=pub === nothing ? nothing : float(pub), level=lev)
end

# R: pi.lb / pi.ub from the cdf of the supplied density (trapezoid rule), used when 'preddist' carries no bounds
# forest.rma() ignores a lone bound and takes both from the cdf (`lone=false`); addpoly.default() keeps the bound that
# 'preddist' carries and only fills in the other one (`lone=true`).
function _plot_preddist_bounds(pd, predlevel; lone::Bool=false)
    if pd.pi_lb !== nothing && pd.pi_ub !== nothing
        return pd.pi_lb, pd.pi_ub
    end
    xs = pd.xs; ys = pd.ys
    cdf = cumsum(diff(xs) .* (ys[2:end] .+ ys[1:end-1]) ./ 2)
    cdf = cdf ./ maximum(cdf)
    lb = (lone && pd.pi_lb !== nothing) ? pd.pi_lb : xs[argmin(abs.(cdf .- predlevel / 2))]
    ub = (lone && pd.pi_ub !== nothing) ? pd.pi_ub : xs[argmin(abs.(cdf .- (1 - predlevel / 2)))]
    lb, ub
end

# R: forest.rma(predstyle = "shade" | "dist") and addpoly.default(predstyle = "shade" | "dist"): draws the prediction
# distribution of a single estimate. `rowy` is the row of the shade bar, `drow` the base line of the distribution
# (R: -2 and -2.5 in forest.rma, rows[2] and rows[2] - 0.5 in addpoly.default). `pred0`, `pse`, `pdist`, `pddf`: centre,
# SE, distribution ("norm" or "t") and df of the predictive distribution on the untransformed scale; `pd`: processed
# 'preddist' or nothing; `pi_lb`, `pi_ub`: PI bounds as used by R at this point (on the plotted scale).
function _plot_predshade!(r, ps, rowy, drow; pred0, pse, pdist, pddf, pd, predlim, predtail, predlevel, transf_f, colv,
                          borderv, alimv, olim, barheight, efac4, pi_lb, pi_ub)
    kind = transf_f isa Function ? _plot_funmatch(transf_f) : 0
    (pd === nothing && pdist != "norm" && pddf <= 1) && throw(ErrorException("Cannot draw/shade the predictive distribution when df <= 1."))
    xlen = 10000
    qlo, qhi = ps == "shade" ? (predlevel / 2, 1 - predlevel / 2) : (0.0001, 0.9999)
    dens(v) = pdist == "norm" ? _plot_dnorm_mean(v, pred0, pse) : pdf(TDist(pddf), (v - pred0) / pse) / pse
    local xs::Vector{Float64}, ys::Vector{Float64}
    if pd === nothing
        if predlim === nothing || ps == "shade"
            if pdist == "norm"
                c1 = _plot_qnorm(qlo, pred0, pse); c2 = _plot_qnorm(qhi, pred0, pse)
            else
                td = TDist(pddf)
                c1 = quantile(td, qlo) * pse + pred0; c2 = quantile(td, qhi) * pse + pred0
            end
            xs = _plot_seq(c1, c2, xlen)
        else
            length(predlim) == 2 || throw(ErrorException("Argument 'predlim' must be of length 2."))
            xs = _plot_seq(predlim[1], predlim[2], xlen)
            if kind != 0
                xs = Float64[_plot_predlim_inv(kind, v) for v in xs]
                xs = xs[isfinite.(xs)]
            end
        end
        ys = Float64[dens(v) for v in xs]
    else
        xs = copy(pd.xs); ys = copy(pd.ys)
        if predlim === nothing
            if ps == "shade"
                s = (xs .>= pi_lb) .& (xs .<= pi_ub)
                ys = ys[s]; xs = xs[s]
            end
        else
            length(predlim) == 2 || throw(ErrorException("Argument 'predlim' must be of length 2."))
            pl = Float64[float(v) for v in predlim]
            kind != 0 && (pl = Float64[_plot_predlim_inv(kind, v) for v in pl])
            s = (xs .> pl[1]) .& (xs .< pl[2])
            ys = ys[s]; xs = xs[s]
        end
    end
    pred_lower_tail = true; ptail = 0.0
    if ps == "dist"
        if predtail === nothing
            ptail = 0.0; pred_lower_tail = pred0 > ptail
        else
            ptxt = string(predtail)
            pred_lower_tail = occursin("<", ptxt)
            ptail = something(tryparse(Float64, replace(ptxt, r"[<=>]" => "")), NaN)
        end
    end
    sel_l0 = xs .< ptail; sel_g0 = xs .> ptail
    if kind != 0
        tf = _plot_libm(transf_f)
        xs = Float64[isnan(v) ? NaN : float(tf(v)) for v in xs]
        xlo = 0.01; xhi = 0.99
        if kind == 1
            ys = ys ./ xs; xhi = Inf
        elseif kind == 2 || kind == 3
            ys = ys ./ (1 .- xs .^ 2); xlo = -0.99
        elseif kind == 4 || kind == 5
            ys = ys ./ (xs .* (1 .- xs))
        elseif kind == 6
            ys = ys ./ (2 .* sqrt.(xs .* (1 .- xs)))
        elseif kind == 7 || kind == 8
            ys = ys ./ Float64[_plot_dnorm_r(_plot_qnorm(v)) for v in xs]
        elseif kind == 9
            ys = ys ./ (3 .* (1 .- xs) .^ (2 / 3))
        else
            ys = ys ./ (1 .- xs)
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
        f = _plot_colorramp([String(colv[2]), String(colv[3])])
        rectcol = Any[(v = f(t); any(isnan, v) ? missing : _plot_rgb255(v...)) for t in intensity]
        rect!(r, xs[2:end], rowy - barheight, xs[1:end-1], rowy + barheight; col=rectcol, border=rectcol)
    else
        ys = ys ./ maximum(ys)
        sel = predlim === nothing ? ys .> 0.005 : trues(length(ys))
        ys = ys .* efac4
        sel = sel .& (xs .>= alimv[1]) .& (xs .<= alimv[2])
        olim !== nothing && (sel = sel .& ((xs .> olim[1]) .& (xs .< olim[2])))
        if isnan(ptail)
            # R: a 'predtail' that is not a number (R: eval(parse()) fails, e.g. "upper") becomes NA_real_, so sel.l0 and
            # sel.g0 are all NA and xs[sel.l0 & sel] is one NA for each selected point: R passes all-NA polygons, which
            # draw nothing (the two tails are left unfilled)
            xl0 = fill(NaN, count(sel)); xg0 = copy(xl0); yl0 = copy(xl0); yg0 = copy(xl0)
        else
            xl0 = xs[sel_l0 .& sel]; xg0 = xs[sel_g0 .& sel]; yl0 = ys[sel_l0 .& sel]; yg0 = ys[sel_g0 .& sel]
        end
        xs = xs[sel]; ys = ys[sel]
        ys = ys .+ drow; yl0 = yl0 .+ drow; yg0 = yg0 .+ drow
        bd = c -> (ismissing(c) ? missing : borderv[2])
        poly(xx, yy, c) = polygon!(r; x=vcat(xx, reverse(xx)), y=vcat(yy, fill(float(drow), length(yy))), col=c, border=bd(c))
        if pred_lower_tail
            poly(xg0, yg0, colv[4]); poly(xl0, yl0, colv[3])
        else
            poly(xg0, yg0, colv[3]); poly(xl0, yl0, colv[4])
        end
        s1 = xs .<= pi_lb; poly(xs[s1], ys[s1], colv[2])
        s2 = xs .>= pi_ub; poly(xs[s2], ys[s2], colv[2])
        lines!(r; x=xs, y=fill(float(drow), length(ys)), col=borderv[2])
        lines!(r; x=xs, y=ys, col=borderv[2])
    end
end

# R: `lty <- c(lty, "dotted", "solid")` and the like: c() of a number and strings gives a character vector, so a numeric `lty`
# of length 1 (or 2 for forest.rma) turns into the strings "2", ... that segments() then reads as hex line types
# (the vector `fill` is what R appends: the defaults for the elements that were not given)
function _plot_lty_vec(lty, fill::AbstractVector, default::AbstractVector)
    lty === nothing && return collect(Any, default)
    v = collect(Any, lty isa AbstractVector ? lty : [lty])
    length(v) < length(fill) + 1 && (v = vcat(v, fill[length(v):end]))
    any(e -> e isa AbstractString, v) ? Any[e isa AbstractString ? e : (isinteger(e) ? string(Int(e)) : string(e)) for e in v] : v
end

# R: GE_LTYpar() for a character line type: a name, or a string of 2, 4, 6 or 8 hex digits (none of them 0)
function _plot_lty_check(l)
    l isa AbstractString || return l
    l in ("blank", "solid", "dashed", "dotted", "dotdash", "longdash", "twodash") && return l
    n = length(l)
    (n == 0 || isodd(n) || n > 8) && throw(ErrorException("invalid line type: must be length 2, 4, 6 or 8"))
    for c in l
        (isascii(c) && isxdigit(c)) || throw(ErrorException("invalid hex digit in 'color' or 'lty'"))
        c == '0' && throw(ErrorException("invalid line type: zeroes are not allowed"))
    end
    l
end

# R: the loop adding the CI lines, CI end bars and arrows (forest.rma / forest.cumul.rma)
function _plot_ci_ends!(r, yi, vi, ci_lb, ci_ub, rowsv, colciv, alimv, lty1, ciendheight, arrowwidth, arrowheight)
    for i in eachindex(yi)
        (isnan(yi[i]) || isnan(vi[i]) || colciv[i] === missing) && continue
        if ci_lb[i] >= alimv[2]
            ax, ay = _plot_arrow_xy(:r, alimv, arrowwidth, rowsv[i], arrowheight)
            polygon!(r; x=ax, y=ay, col=colciv[i], border=colciv[i]); continue
        end
        if ci_ub[i] <= alimv[1]
            ax, ay = _plot_arrow_xy(:l, alimv, arrowwidth, rowsv[i], arrowheight)
            polygon!(r; x=ax, y=ay, col=colciv[i], border=colciv[i]); continue
        end
        segments!(r, max(ci_lb[i], alimv[1]), rowsv[i], min(ci_ub[i], alimv[2]), rowsv[i]; lty=_plot_lty_check(lty1), col=colciv[i])
        if ci_lb[i] >= alimv[1]
            segments!(r, ci_lb[i], rowsv[i] - ciendheight, ci_lb[i], rowsv[i] + ciendheight; col=colciv[i])
        else
            ax, ay = _plot_arrow_xy(:l, alimv, arrowwidth, rowsv[i], arrowheight)
            polygon!(r; x=ax, y=ay, col=colciv[i], border=colciv[i])
        end
        if ci_ub[i] <= alimv[2]
            segments!(r, ci_ub[i], rowsv[i] - ciendheight, ci_ub[i], rowsv[i] + ciendheight; col=colciv[i])
        else
            ax, ay = _plot_arrow_xy(:r, alimv, arrowwidth, rowsv[i], arrowheight)
            polygon!(r; x=ax, y=ay, col=colciv[i], border=colciv[i])
        end
    end
end

# ================================================================================ addpoly

"""
    addpoly_default(x; vi, sei, ci_lb, ci_ub, pi_lb, pi_ub, rows=-1, level, annotate, predstyle, predlim, digits, width, mlab,
                    transf, atransf, targs, efac, col, border, lty, cex, constarea=false, rec, ...) -> NamedTuple

Translation of R's `addpoly.default()` (also the engine of `addpoly.rma()` / `addpoly.predict.rma()`). Settings not given are
read from the last `forest_trace()` / `forest_cumul_trace()` call (R's `.metafor` environment). `predstyle = "bar"`,
`"polygon"`, `"diamond"`, `"line2"`, `"shade"` and `"dist"` (single polygon, normal or t prediction distribution via `pi_se`,
`pi_dist`, `pi_ddf`, any transformation R supports for these styles) are translated, as are `predlim`, `predtail` and
`preddist` (see [`forest_trace`](@ref); `preddist` needs a single estimate).

- `preddist`: a custom predictive distribution to draw with `predstyle = "shade"` or `"dist"`: a numeric vector of draws, a pair `(xs, ys)`, or a `NamedTuple`/`Dict` with `x`, `y` and optionally `level`, `pi_lb`, `pi_ub`. Needs a single estimate.
- `predtail`: for `predstyle = "dist"`, the point at which the two tail colours switch, as a number or a string such as `"<0"`.
"""
function addpoly_default(x::AbstractVector; vi=nothing, sei=nothing, ci_lb=nothing, ci_ub=nothing, pi_lb=nothing, pi_ub=nothing,
                         rows=-1, level=nothing, annotate=nothing, predstyle=nothing, predlim=nothing, digits=nothing,
                         width=nothing, mlab=nothing, transf=nothing, atransf=nothing, targs=nothing, efac=nothing,
                         col=nothing, border=nothing, lty=nothing, cex=nothing, constarea::Bool=false, lcol=nothing,
                         rowadj=nothing, annosym=nothing, textpos=nothing, alim=nothing, olim=nothing,
                         pi_se=nothing, pi_dist="norm", pi_ddf=Inf, pi_level=nothing, preddist=nothing, predtail=nothing,
                         fonts=nothing, na_action="na.omit", rec=nothing, kwargs...)
    na = _naact(na_action)                     # R: na.act <- getOption("na.action")
    r = rec === nothing ? Recorder() : rec
    # R: fonts <- .getfromenv("forest", "fonts") when missing; 1st font for the labels, 2nd for the annotations
    fnt = _plot_fonts(fonts === nothing ? _plot_env(:fonts, nothing) : fonts, 2); fnt_i0 = length(r.calls); fnt_marks = [0, 0, 0, 0]
    k = length(x)
    alimv = alim === nothing ? _plot_env(:alim) : Float64.(sort(collect(alim)))
    olimv = olim === nothing ? _plot_env(:olim) : Float64.(sort(collect(olim)))
    lvl = _level(level === nothing ? _plot_env(:level, 95) : level)
    pilevel = pi_level === nothing ? lvl : pi_level
    pdist_p = nothing
    if preddist !== nothing
        k == 1 || throw(ErrorException("Can only use 'preddist' when plotting a single estimate."))
        pdist_p = _plot_prep_preddist(preddist, pilevel, r)
        pilevel = pdist_p.level
    end
    annotate_ = annotate === nothing ? _plot_env(:annotate, true) : annotate
    digits_ = digits === nothing ? _plot_env(:digits, 2) : digits
    dig1 = _plot_dig(digits_ isa AbstractVector ? digits_[1] : digits_)
    width_ = width === nothing ? _plot_env(:width) : width
    transf_f = transf === nothing ? _plot_env(:transf) : transf
    atransf_f = atransf === nothing ? _plot_env(:atransf) : atransf
    (transf_f isa Function && atransf_f isa Function) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    targs_ = targs === nothing ? _plot_env(:targs) : targs
    ps = predstyle === nothing ? "line" : String(predstyle)
    ps in ("line", "line2", "polygon", "diamond", "bar", "shade", "dist") || throw(ArgumentError("'arg' should be one of “line”, “line2”, “polygon”, “diamond”, “bar”, “shade”, “dist”"))
    # vertical expansion factors
    local ef::Vector{Float64}
    if efac === nothing
        e0 = _plot_env(:efac, 1.0)
        ef = Float64.(_plot_expand1(e0 isa AbstractVector && length(e0) == 4 ? e0 : e0, 4))
    else
        ev = efac isa AbstractVector ? collect(Float64, efac) : [float(efac)]
        ef = Float64.(_plot_expand1(ev, 4))
        if ps in ("line", "line2")
            length(ev) == 2 && (ef = ef[[2, 2, 1, 1]])
            length(ev) == 3 && (ef = ef[[2, 3, 1, 1]])
        else
            length(ev) == 2 && (ef = ef[[1, 1, 1, 2]])
            length(ev) == 3 && (ef = ef[[3, 3, 1, 2]])
        end
    end
    ef = [e == 0 ? NaN : e for e in ef]
    rowadjv = rowadj === nothing ? _plot_env(:rowadj, [0.0, 0.0, 0.0]) : (v = Float64.(rowadj isa AbstractVector ? rowadj : [rowadj]); length(v) == 1 ? [v[1], v[1]] : v)
    asym = annosym === nothing ? _plot_env(:annosym, nothing) : annosym
    asym = _plot_annosym(asym)
    # colours
    local colv, borderv
    if k == 1
        col2 = ps == "dist" ? _grey(-0.6) : "black"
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
    ltyv = _plot_lty_vec(lty, ["solid"], ["dotted", "solid"])
    cexv = cex === nothing ? _plot_env(:cex) : float(cex)
    # mlab
    local mlabv
    if mlab === nothing
        if ps == "line"
            mlabv = fill("", k)
        else
            mlabv = ["", string(ps == "dist" ? "Predictive Distribution" : "Prediction Interval", asym[1], _pct(pilevel, dig1), "% PI", asym[3])]
        end
    else
        m = collect(String, mlab isa AbstractString ? [mlab] : mlab)
        if ps == "line"
            length(m) == 1 && (m = fill(m[1], k))
            length(m) == k || throw(ArgumentError("Length of the 'mlab' argument ($(length(m))) does not correspond to the number of polygons to be plotted ($k)."))
        else
            length(m) == 1 && (m = [m[1], string(ps == "dist" ? "Predictive Distribution" : "Prediction Interval", asym[1], _pct(pilevel, dig1), "% PI", asym[3])])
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
        crit = _plot_qnorm(lvl / 2; lower_tail=false)
        cil = yi .- crit .* sqrt.(vi_); ciu = yi .+ crit .* sqrt.(vi_)
    end
    local pil::Vector{Float64}, piu::Vector{Float64}
    if pdist_p !== nothing
        # R: bounds from 'preddist' (its own pi.lb / pi.ub, else the cdf of the density), unless given explicitly
        plb_, pub_ = _plot_preddist_bounds((; pdist_p..., pi_lb=(pdist_p.pi_lb === nothing && pi_lb !== nothing ? float(pi_lb[1]) : pdist_p.pi_lb),
                                              pi_ub=(pdist_p.pi_ub === nothing && pi_ub !== nothing ? float(pi_ub[1]) : pdist_p.pi_ub)), pilevel; lone=true)
        pil = [plb_]; piu = [pub_]
    elseif pi_lb !== nothing && pi_ub !== nothing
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
    any(yivi_na) && na == :fail && throw(ErrorException("Missing values in results."))
    if any(yivi_na) && na == :omit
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
        yi = _plot_sapply(transf_f, yi, targs_); cil = _plot_sapply(transf_f, cil, targs_); ciu = _plot_sapply(transf_f, ciu, targs_)
        pil = _plot_sapply(transf_f, pil, targs_); piu = _plot_sapply(transf_f, piu, targs_)
    end
    cil, ciu = _plot_psort(cil, ciu)
    pil, piu = _plot_psort(pil, piu)
    if olimv !== nothing
        yi = _plot_applyolim(yi, olimv); cil = _plot_applyolim(cil, olimv); ciu = _plot_applyolim(ciu, olimv)
        pil = _plot_applyolim(pil, olimv); piu = _plot_applyolim(piu, olimv)
    end
    usr = r.usr
    height = usr[4] - usr[3]
    cex_adj = min(1.0, 20 / height)
    xlim_ = usr[1:2]
    cex === nothing && (cexv = (cexv === nothing ? 1.0 : cexv))
    # NB: R: if (is.null(cex)) cex <- par("cex") * cex.adj, where cex is first taken from forest's value if missing(cex).
    # Here cexv holds forest's cex (or the user's); only when no forest call was made R uses par("cex") * cex.adj.
    if cex === nothing && _plot_env(:cex) === nothing
        cexv = 1.0 * cex_adj
    end
    textposv = textpos === nothing ? _plot_env(:textpos, xlim_) : Float64.(collect(textpos))
    length(textposv) == 2 || throw(ArgumentError("Argument 'textpos' must be of length 2."))
    isnan(textposv[1]) && (textposv[1] = xlim_[1]); isnan(textposv[2]) && (textposv[2] = xlim_[2])
    # alim NULL behaves as in R: comparisons with NULL give logical(0)
    alim_ = alimv === nothing ? [-Inf, Inf] : alimv
    if annotate_
        local cols::Vector{Vector{Float64}}
        pstyle2 = ps in ("line2", "polygon", "diamond", "bar", "shade", "dist")
        if atransf_f isa Function
            f(v) = _plot_sapply(atransf_f, v, targs_)
            cols = pstyle2 ? [f(vcat(yi, NaN)), f(vcat(cil, pil)), f(vcat(ciu, piu))] : [f(yi), f(cil), f(ciu)]
            cols[2], cols[3] = _plot_psort(cols[2], cols[3])
        else
            cols = pstyle2 ? [vcat(yi, NaN), vcat(cil, pil), vcat(ciu, piu)] : [yi, cil, ciu]
        end
        annotext, _ = _plot_annotext(cols, dig1, width_, asym)
        pstyle2 && (annotext[2] = replace(annotext[2], "NA" => ""))
        annotext = [replace(replace(s, "-" => asym[4]), " " => asym[5]) for s in annotext]
        fnt_marks[3] = length(r.calls)
        if pstyle2
            text!(r, textposv[1 + 1], [rowsv[1], rowsv[2]] .+ rowadjv[2], annotext; pos=2.0, cex=cexv)
        else
            text!(r, textposv[2], rowsv .+ rowadjv[2], annotext; pos=2.0, cex=cexv)
        end
        fnt_marks[4] = length(r.calls)
    end
    colx = _plot_cexp(colv, k)
    borderx = _plot_cexp(borderv, k)
    lcolx = _plot_cexp(lcolv, k)
    pl = _PLOT_POLYLEN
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
            segments!(r, max(pil[i], alim_[1]), rowsv[i], min(piu[i], alim_[2]), rowsv[i]; lty=_plot_lty_check(ltyv[1]), col=lcolx[i])
            if !isnan(pil[i])
                if pil[i] >= alim_[1]
                    segments!(r, pil[i], rowsv[i] - ciendheight, pil[i], rowsv[i] + ciendheight; lty=_plot_lty_check(ltyv[2]), col=lcolx[i])
                else
                    ax, ay = _plot_arrow_xy(:l, alim_, arrowwidth, rowsv[i], arrowheight)
                    polygon!(r; x=ax, y=ay, col=lcolx[i], border=lcolx[i])
                end
            end
            if !isnan(piu[i])
                if piu[i] <= alim_[2]
                    segments!(r, piu[i], rowsv[i] - ciendheight, piu[i], rowsv[i] + ciendheight; lty=_plot_lty_check(ltyv[2]), col=lcolx[i])
                else
                    ax, ay = _plot_arrow_xy(:r, alim_, arrowwidth, rowsv[i], arrowheight)
                    polygon!(r; x=ax, y=ay, col=lcolx[i], border=lcolx[i])
                end
            end
        end
        if ps in ("polygon", "diamond")
            poladds = [j * (pipolheight / (pl - 1)) for j in 0:pl-1]
            xs = vcat(_plot_seq(pil[i], yi[i], pl), _plot_seq(yi[i], piu[i], pl), _plot_seq(piu[i], yi[i], pl), _plot_seq(yi[i], pil[i], pl))
            ys = vcat(rowsv[2] .+ poladds, rowsv[2] + pipolheight .- poladds, rowsv[2] .- poladds, rowsv[2] - pipolheight .+ poladds)
            sel = (xs .> alim_[1]) .& (xs .< alim_[2])
            polygon!(r; x=xs[sel], y=ys[sel], col=colv[2], border=borderv[2])
        end
        if ps == "bar"
            if pil[i] >= alim_[1]
                rect!(r, pil[i], rowsv[2] - barheight, yi[i], rowsv[2] + barheight; col=colv[2], border=borderv[2])
            else
                rect!(r, alim_[1] + arrowwidth, rowsv[2] - barheight, yi[i], rowsv[2] + barheight; col=colv[2], border=borderv[2])
                ax, ay = _plot_arrow_xy(:l, alim_, arrowwidth, rowsv[2], barheight)
                polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
            end
            if piu[i] <= alim_[2]
                rect!(r, piu[i], rowsv[2] - barheight, yi[i], rowsv[2] + barheight; col=colv[2], border=borderv[2])
            else
                rect!(r, alim_[2] - arrowwidth, rowsv[2] - barheight, yi[i], rowsv[2] + barheight; col=colv[2], border=borderv[2])
                ax, ay = _plot_arrow_xy(:r, alim_, arrowwidth, rowsv[2], barheight)
                polygon!(r; x=ax, y=ay, col=colv[2], border=colv[2])
            end
        end
        if ps in ("shade", "dist")
            # R: the SE of the PI only comes from the 'se' attribute of 'pi.lb' (as made by predict()); there is no fallback
            pse_i = pi_se === nothing ? nothing : float(pi_se isa AbstractVector ? pi_se[min(i, length(pi_se))] : pi_se)
            pddf_i = pi_ddf isa AbstractVector ? float(pi_ddf[min(i, length(pi_ddf))]) : float(pi_ddf)
            (pdist_p === nothing && pse_i === nothing) && throw(ErrorException("Cannot extract the SE of the prediction interval."))
            _plot_predshade!(r, ps, rowsv[2], rowsv[2] - 0.5; pred0=yi_utransf[i], pse=pse_i === nothing ? NaN : pse_i, pdist=pi_dist,
                             pddf=pi_dist == "norm" ? Inf : pddf_i, pd=pdist_p, predlim=predlim, predtail=predtail,
                             predlevel=pilevel, transf_f=transf_f, colv=colv, borderv=borderv, alimv=alim_, olim=olimv,
                             barheight=barheight, efac4=ef[4], pi_lb=pil[i], pi_ub=piu[i])
        end
        # R: seq(ci.lb[i], yi[i], ...) stops on a missing estimate, which na.action = "na.exclude" / "na.pass" keeps
        na != :omit && (isnan(cil[i]) || isnan(yi[i])) && throw(ErrorException("'from' must be a finite number"))
        xs, ys = _plot_diamond(cil[i], yi[i], ciu[i], rowsv[i], polheight[i], alim_)
        polygon!(r; x=xs, y=ys, col=colx[i], border=borderx[i])
        if mlabv !== nothing
            text!(r, textposv[1], rowsv[i] + rowadjv[1], mlabv[min(i, length(mlabv))]; pos=4.0, cex=cexv)
            ps in ("line2", "polygon", "diamond", "bar", "shade", "dist") && text!(r, textposv[1], rowsv[2] + rowadjv[1], mlabv[2]; pos=4.0, cex=cexv)
        end
    end
    _plot_fonts_tag!(r.calls, fnt_i0, fnt, fnt_marks)
    (trace=r.calls, rec=r)
end

_plot_dnorm_mean(x, mu, sd) = _plot_dnorm_r(x, mu, sd)

"""
    addpoly_rma(x; row=-2, level, annotate, addpred=false, predstyle, predtype, ..., rec) -> NamedTuple

Translation of R's `addpoly.rma()`: adds a polygon for the estimate of an intercept-only `RmaUni`/`RmaMh`/`RmaPeto`/`RmaMv`/`RmaGlmm` fit
(from `predict`, so Knapp-Hartung CIs are respected) to the forest plot recorded in `rec`. `predtype` (or `pi_type`) is
passed on to `predict` as in R, and the SE, distribution and degrees of freedom of the prediction interval come from it.
"""
# R: predict() has no pi.lb / pi.ub (NULL) for FE / EE / CE fits, rma.mh and rma.peto fits and rma.mv fits with struct GEN or GDIAG:
# addpoly() warns and addpoly.default() then stops for any predstyle but "line" (which draws no interval)
function _addpoly_nopi(predstyle, kwargs, k::Int=1)
    ps = predstyle === nothing ? "line" : _matcharg(predstyle, ("line", "line2", "polygon", "diamond", "bar", "shade", "dist"))
    @warn "Could not extract prediction interval bounds."
    (ps == "line" || get(kwargs, :preddist, nothing) !== nothing) && return nothing
    k == 1 || throw(ArgumentError("Can only use predstyle='$ps' when plotting a single polygon."))
    throw(ErrorException("Cannot add prediction interval if 'pi.lb' and 'pi.ub' are unspecified."))
end

function addpoly_rma(x::Union{RmaUni,RmaMh,RmaPeto,RmaMv,RmaGlmm}; row=-2, level=nothing, annotate=nothing, addpred=false, predstyle=nothing,
                     predlim=nothing, digits=nothing, width=nothing, mlab=nothing, transf=nothing, atransf=nothing,
                     targs=nothing, efac=nothing, col=nothing, border=nothing, lty=nothing, cex=nothing, rec=nothing,
                     predtype=nothing, pi_type=nothing, kwargs...)
    x isa Union{RmaUni,RmaMv,RmaGlmm} && !x.int_only && throw(ErrorException("Fitted model should not contain moderators."))
    if predstyle !== nothing
        addpred = true
    end
    # R passes `level` as given (default x$level) to predict() and to addpoly.default(); each converts it once
    lvl = level === nothing ? x.level : level
    ptype_kw = predtype !== nothing ? (; predtype=lowercase(String(predtype))) : pi_type !== nothing ? (; predtype=lowercase(String(pi_type))) : (;)
    local beta, cil, ciu, pil, piu
    pse = nothing; pdist = "norm"
    if x isa Union{RmaUni,RmaMv,RmaGlmm,RmaMh,RmaPeto}    # R: predict(x, level = level) for every class, rma.mh and rma.peto included
        pr = predict(x; level=lvl, ptype_kw...)
        # R: an rma.mv fit with several tau^2 levels gives one interval per level and addpoly.default() stops
        length(pr.ci_lb) > 1 && throw(ErrorException("Length of ('ci.lb','ci.ub') does not match the length of 'x'."))
        beta = pr.pred[1]; cil = pr.ci_lb[1]; ciu = pr.ci_ub[1]
        if addpred && x isa RmaMv && _pred_nopi(pr)    # struct GEN / GDIAG: pi.lb and pi.ub are NULL
            _addpoly_nopi(predstyle, kwargs)
            pil = NaN; piu = NaN
        elseif addpred && !(x isa Union{RmaMh,RmaPeto})    # rma.mh / rma.peto: no prediction interval (the warning below)
            pil = _pi_lb(pr)[1]; piu = _pi_ub(pr)[1]
            pdist = pr.pi_dist
            pse = pr.pi_se[1]
        else
            pil = NaN; piu = NaN
        end
    else
        beta = x.beta; cil = x.ci_lb; ciu = x.ci_ub; pil = NaN; piu = NaN
    end
    fe = x.method in ("FE", "EE", "CE")
    # R: predict() of a FE / EE / CE fit (and of rma.mh and rma.peto fits) has no pi.lb / pi.ub (NULL), so addpoly.rma() warns and
    # addpoly.default() gets no prediction interval: it stops for any predstyle but "line" and draws no interval for "line"
    if addpred && ((fe && !(x isa RmaMv)) || x isa Union{RmaMh,RmaPeto})
        _addpoly_nopi(predstyle, kwargs)
        pil = NaN; piu = NaN
    end
    mlab_ = mlab === nothing ? (fe ? (x.method == "FE" ? "Fixed-Effect Model" : x.method == "EE" ? "Equal-Effects Model" : "Common-Effect Model") : "Random-Effects Model") : mlab
    pdf_ = (x isa Union{RmaUni,RmaMv,RmaGlmm} && addpred && pdist != "norm") ? float(pr.pi_ddf[1]) : Inf
    addpoly_default([beta]; ci_lb=[cil], ci_ub=[ciu], pi_lb=[pil], pi_ub=[piu], rows=row, level=lvl, annotate=annotate,
                    predstyle=predstyle, predlim=predlim, digits=digits, width=width, mlab=mlab_, transf=transf,
                    atransf=atransf, targs=targs, efac=efac, col=col, border=border, lty=lty, cex=cex, rec=rec,
                    pi_se=pse, pi_dist=pdist, pi_ddf=pdf_, kwargs...)
end

# The level (alpha scale) a predict() object's prediction interval was made with. R keeps it as the "level" attribute of
# `pi.lb`; the Julia object does not store it, so it is recovered from the interval itself (pred - pi_lb = crit * pi_se)
# unless the bounds were back-transformed, in which case `fallback` is used.
function _plot_predict_pilevel(p, ex, fallback)
    l = get(ex, :level, nothing)
    l !== nothing && return _level(l)
    (getfield(p, :transf) || get(ex, :pi_se, nothing) === nothing) && return fallback
    se = ex.pi_se[1]; pred = p.pred[1]; lb = _pi_lb(p)[1]
    (isfinite(se) && se > 0 && isfinite(lb)) || return fallback
    crit = (pred - lb) / se
    dist = get(ex, :pi_dist, "norm")
    tail = dist == "norm" ? ccdf(Normal(), crit) : ccdf(TDist(float(ex.pi_ddf[1])), crit)
    round(2 * tail; sigdigits=12)
end

"""
    addpoly_predict(p::PredictRma; rows=-2, annotate, addpred=false, predstyle, ..., constarea=false, rec)

Translation of R's `addpoly.predict.rma()`. The SE, distribution (normal or t, with its degrees of freedom) and level of
the prediction interval are read from the `predict()` object, as R reads them from the attributes of `pi.lb`, so
`predstyle = "shade"` and `"dist"` work for objects made with Knapp-Hartung tests or `predtype = "t"` and the like.
Polygons cannot be added for predicted scale values (`predict()` of a location-scale model with `newscale`).
"""
function addpoly_predict(p; rows=-2, annotate=nothing, addpred=false, predstyle=nothing, predlim=nothing, digits=nothing,
                         width=nothing, mlab=nothing, transf=nothing, atransf=nothing, targs=nothing, efac=nothing,
                         col=nothing, border=nothing, lty=nothing, cex=nothing, constarea::Bool=false, rec=nothing, kwargs...)
    p isa PredictRma || throw(ErrorException("Argument 'x' must be an object of class \"predict.rma\"."))
    ex = get(_PRED_EXTRA, getfield(p, :pred), (;))
    get(ex, :pred_type, "location") == "scale" && throw(ErrorException("Cannot add polygons based on predicted scale values."))
    if predstyle !== nothing
        addpred = true
    end
    pred = collect(Float64, p.pred)
    pse = nothing; pdist = "norm"; pddf = Inf; pilevel = nothing
    if addpred && _pred_nopi(p)
        _addpoly_nopi(predstyle, kwargs, length(pred))
        pi_lb = fill(NaN, length(pred)); pi_ub = fill(NaN, length(pred))
    elseif addpred
        pi_lb = collect(Float64, _pi_lb(p)); pi_ub = collect(Float64, _pi_ub(p))
        # R: the 'level', 'dist', 'ddf' and 'se' attributes of pi.lb
        pdist = get(ex, :pi_dist, "norm")
        pdist == "t" && haskey(ex, :pi_ddf) && (pddf = collect(Float64, ex.pi_ddf))
        pse = get(ex, :pi_se, nothing)
        pse === nothing || (pse = collect(Float64, pse))
        pilevel = _plot_predict_pilevel(p, ex, nothing)
    else
        pi_lb = fill(NaN, length(pred)); pi_ub = fill(NaN, length(pred))
    end
    addpoly_default(pred; ci_lb=collect(Float64, p.ci_lb), ci_ub=collect(Float64, p.ci_ub), pi_lb=pi_lb, pi_ub=pi_ub, rows=rows,
                    annotate=annotate, predstyle=predstyle, predlim=predlim, digits=digits, width=width, mlab=mlab,
                    transf=transf, atransf=atransf, targs=targs, efac=efac, col=col, border=border, lty=lty, cex=cex,
                    constarea=constarea, rec=rec, pi_se=pse, pi_dist=pdist, pi_ddf=pddf, pi_level=pilevel, kwargs...)
end

# ================================================================================ forest.cumul.rma

"""
    forest_cumul_trace(x; rec, par_cex=1.0, mfrow=(1,1), annotate, header, xlim, alim, olim, ylim, at, steps=5, refline=0,
                       digits=2, width, xlab, ilab, ilab_lab, ilab_xpos, ilab_pos, transf, atransf, targs, rows, efac=1,
                       pch=15, psize=1, col, colci, shade, colshade, lty, cex, cex_lab, cex_axis, top=3, ...) -> NamedTuple

Translation of R's `forest.cumul.rma()` for the list returned by [`cumul_plot_data`](@ref).
"""
function forest_cumul_trace(x; rec=nothing, par_cex::Real=1.0, mfrow=(1, 1), annotate::Bool=true, header=true,
                            xlim=nothing, alim=nothing, olim=nothing, clim=nothing, ylim=nothing, at=nothing, steps::Int=5, refline=0,
                            digits=2, width=nothing, xlab=nothing, ilab=nothing, ilab_lab=nothing, ilab_xpos=nothing,
                            ilab_pos=nothing, transf=nothing, atransf=nothing, targs=nothing, rows=nothing, efac=1,
                            pch=15, psize=1, col=nothing, colci=nothing, shade=nothing, colshade=nothing, lty=nothing,
                            cex=nothing, cex_lab=nothing, cex_axis=nothing, top=3, rowadj=nothing, textpos=nothing,
                            annosym=nothing, xlabadj=nothing, xlabfont=1, at_lab=nothing, tabfig=nothing, fonts=nothing, na_action="na.omit", draw::Bool=false, file=nothing)
    na = _naact(na_action)                     # R: na.act <- getOption("na.action")
    r = rec === nothing ? Recorder() : rec
    fnt = _plot_fonts(fonts, 3); fnt_i0 = length(r.calls); fnt_marks = [0, 0, 0, 0]
    (transf isa Function && atransf isa Function) && throw(ArgumentError("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    transf_f = transf isa Function ? transf : nothing
    atransf_f = atransf isa Function ? atransf : nothing
    yi = collect(Float64, x.estimate)
    lvl = _level(x.level)
    digv = _plot_digits3(digits)
    length(digits isa AbstractVector ? digits : [digits]) == 1 && (digv = Any[digv[1], digv[1], digv[1]])
    dig1 = _plot_dig(digv[1]); dig2 = _plot_dig(digv[2])
    colv = col === nothing ? "black" : col
    colciv = colci === nothing ? colv : colci
    colshadev = colshade === nothing ? _grey(-0.1) : colshade
    ltyv = _plot_lty_vec(lty, ["solid"], ["solid", "solid"])
    ef = Float64[float(e) for e in (efac isa AbstractVector ? (length(efac) == 1 ? fill(efac[1], 4) : efac) : fill(efac, 4))]
    ne = efac isa AbstractVector ? length(efac) : 1
    ne == 2 && (ef = Float64[ef[1], ef[2], 1, 1])
    ne == 3 && (ef = ef[[1, 2, 3, 3]])
    ef = [e == 0 ? NaN : e for e in ef]
    asym = _plot_tabfig(_plot_annosym(annosym), tabfig)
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
    clim === nothing || (olim = clim)       # R: 'clim' (the older name, read from ...) replaces 'olim'
    if olim !== nothing
        length(olim) == 2 || throw(ArgumentError("Argument 'olim' must be of length 2."))
        any(isnan, olim) && throw(ArgumentError("Argument 'olim' cannot contain NAs."))
        olim = sort(Float64.(collect(olim)))
    end
    rowadjv = rowadj === nothing ? [0.0, 0.0, 0.0] : (v = Float64.(rowadj isa AbstractVector ? rowadj : [rowadj]); length(v) == 1 ? [v[1], v[1], 0.0] : length(v) == 2 ? [v[1], v[2], 0.0] : v)
    xlabadjv = xlabadj === nothing ? [NaN, NaN] : (v = Float64.(xlabadj isa AbstractVector ? xlabadj : [xlabadj]); length(v) == 1 ? [v[1], 1 - v[1]] : v)
    xlabfontv = xlabfont isa AbstractVector ? Float64.(xlabfont) : [float(xlabfont)]
    # R: if (x$transf) x$se <- rep(0, length(x$estimate)) (the standard errors of transformed results are NA)
    vi = (hasproperty(x, :transf) && x.transf === true) ? zeros(length(x.estimate)) : collect(Float64, x.se) .^ 2
    ci_lb = collect(Float64, x.ci_lb); ci_ub = collect(Float64, x.ci_ub)
    k = length(yi)
    slab_null = x.slab_null
    if slab_null
        slabv = ["+ Study " * string(i) for i in x.ids]
        slabv[1] = "Study " * string(x.ids[1])
    else
        slabv = ["+ " * string(s) for s in _slabs(x)]
        slabv[1] = string(_slabs(x)[1])
    end
    ilabm = nothing
    if ilab !== nothing
        ilabm = ilab isa AbstractMatrix ? Matrix{Any}(ilab) : reshape(collect(Any, ilab), :, 1)
        size(ilabm, 1) == k || throw(ArgumentError("Length of the 'ilab' argument ($(size(ilabm, 1))) does not correspond to the number of outcomes ($k)."))
    end
    pchv = _plot_expand1(pch, k, "pch"); psizev = _plot_expand1(psize, k, "psize")
    colx = _plot_expand1(colv, k, "col"); colcix = _plot_expand1(colciv, k, "colci")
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
    any(yivi_na) && na == :fail && throw(ErrorException("Missing values in results."))
    if any(yivi_na) && na == :omit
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
        yi = _plot_sapply(transf_f, yi, targs); ci_lb = _plot_sapply(transf_f, ci_lb, targs); ci_ub = _plot_sapply(transf_f, ci_ub, targs)
    end
    ci_lb, ci_ub = _plot_psort(ci_lb, ci_ub)
    if olim !== nothing
        yi = _plot_applyolim(yi, olim); ci_lb = _plot_applyolim(ci_lb, olim); ci_ub = _plot_applyolim(ci_ub, olim)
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
        atv = alim_spec ? _plot_seq(alimv[1], alimv[2], steps) : _r_pretty(cmin, cmax; n=steps - 1)
    else
        atv = Float64.(collect(at))
        atv[atv .< alimv[1]] .= alimv[1]; atv[atv .> alimv[2]] .= alimv[2]
        atv = unique(atv)
    end
    at_labv = at_lab === nothing ? r_fmtx(atransf_f === nothing ? atv : _plot_sapply(atransf_f, atv, targs), dig2; drop0=_plot_isint(digv[2])) : String.(at_lab)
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
    abline!(r; h=ylimv[2] - (top - 1), lty=_plot_lty_check(ltyv[2]))
    usr = r.usr
    _reflines!(r, refline, usr[3], ylimv[2] - (top - 1))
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
    _plot_ci_ends!(r, yi, vi, ci_lb, ci_ub, rowsv, colcix, alimv, ltyv[1], ciendheight, arrowwidth, arrowheight)
    text!(r, textposv[1], rowsv .+ rowadjv[1], slabv; pos=4.0, cex=cexv, col=colx)
    ilab_xposv = ilab_xpos; ilab_posv = ilab_pos
    if ilabm !== nothing
        if ilab_xposv === nothing
            dist = cmin - xlimv[1]
            ilab_xposv = ncol_ilab == 1 ? [xlimv[1] + dist * 0.75] : ncol_ilab == 2 ? xlimv[1] .+ dist .* [0.65, 0.85] :
                         ncol_ilab == 3 ? xlimv[1] .+ dist .* [0.60, 0.75, 0.90] : _plot_seq(xlimv[1] + dist * 0.5, xlimv[1] + dist * 0.9, ncol_ilab)
        end
        length(ilab_xposv) == ncol_ilab || throw(ArgumentError("Number of 'ilab' columns ($ncol_ilab) does not match the length of the 'ilab.xpos' argument ($(length(ilab_xposv)))."))
        (ilab_posv !== nothing && !(ilab_posv isa AbstractVector)) && (ilab_posv = fill(ilab_posv, ncol_ilab))
        (ilab_posv !== nothing && length(ilab_posv) == 1) && (ilab_posv = fill(ilab_posv[1], ncol_ilab))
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
            cols = [_plot_sapply(atransf_f, yi, targs), _plot_sapply(atransf_f, ci_lb, targs), _plot_sapply(atransf_f, ci_ub, targs)]
            cols[2], cols[3] = _plot_psort(cols[2], cols[3])
        else
            cols = [yi, ci_lb, ci_ub]
        end
        annotext, width_out = _plot_annotext(cols, dig1, width, asym)
        annotext[occursin.("NA", annotext)] .= ""
        annotext = [replace(replace(s, "-" => asym[4]), " " => asym[5]) for s in annotext]
        fnt_marks[3] = length(r.calls)
        text!(r, textposv[2], rowsv .+ rowadjv[2], annotext; pos=2.0, cex=cexv, col=colx)
        fnt_marks[4] = length(r.calls)
    end
    for i in 1:k
        isnan(yi[i]) && continue
        (yi[i] >= alimv[1] && yi[i] <= alimv[2]) && points!(r; x=yi[i], y=rowsv[i], pch=pchv[i], cex=cexv * psizev[i], col=colx[i])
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
