# SPDX-License-Identifier: GPL-2.0-only
#
# Plots: graphics recorder. Every translated plot function calls the methods below in R's order,
# with R's values and R's argument names; each call is stored as a `TraceCall`. `plot_render.jl` replays a
# trace with CairoMakie; the parity tests compare the trace with the one recorded from real R metafor 5.3-4
# (planning/w3/oracle-w3-*.json, trace-lib.R). The plot logic is translated from metafor (Copyright (C) Wolfgang
# Viechtbauer, GPL-2.0-or-later); the recorder idea mirrors planning/w3/trace-lib.R.
#
# Value conventions inside a trace: numbers are Float64 (NA = NaN), colours / line types / labels are
# Strings, an NA inside a character or mixed vector is `missing`, R's NULL is `nothing`.

"""
    TraceCall(fn, args, usr)

One recorded graphics primitive: `fn` (R's function name), `args` (R's argument names to values; positional
arguments are mapped to R's formals) and `usr` (the plot region `par("usr")` after a `plot` call, else `nothing`).
"""
struct TraceCall
    fn::String
    args::Dict{String,Any}
    usr::Union{Nothing,Vector{Float64}}
end

"""
    Recorder()

Recording stand-in for R's base graphics: `plot!`, `points!`, `lines!`, `segments!`, `text!`, `polygon!`,
`axis!`, `abline!`, `arrows!`, `rect!`, `mtext!`, `title!`, `legend!`, `box!`, `grid!`, `layout!`, `rug!`,
`qqnorm!`. `r.calls` is the trace, `r.usr` the current plot region.
"""
mutable struct Recorder
    calls::Vector{TraceCall}
    usr::Vector{Float64}
    mar::Vector{Float64}
    Recorder() = new(TraceCall[], [0.0, 1.0, 0.0, 1.0], [5.1, 4.1, 4.1, 2.1])
end

# R's formal argument names, used to map positional arguments (planning/w3/trace-lib.R: FORM)
const _PLOT_FORM = Dict(
    "plot" => ["x", "y"], "points" => ["x", "y"], "lines" => ["x", "y"], "segments" => ["x0", "y0", "x1", "y1"],
    "text" => ["x", "y", "labels"], "polygon" => ["x", "y"], "axis" => ["side", "at", "labels"],
    "abline" => ["a", "b"], "arrows" => ["x0", "y0", "x1", "y1"], "rect" => ["xleft", "ybottom", "xright", "ytop"],
    "mtext" => ["text", "side", "line"], "title" => ["main", "sub", "xlab", "ylab"],
    "legend" => ["x", "y", "legend"], "rug" => ["x"], "box" => String[], "grid" => ["nx", "ny"],
    "layout" => ["mat"], "qqnorm" => ["y"])

_plot_val(v) = v isa AbstractRange ? collect(v) : v isa Integer && !(v isa Bool) ? float(v) :
             (v isa AbstractVector{<:Integer} && !(v isa AbstractVector{Bool})) ? float.(v) : v

# generic recorder call: positional arguments take the unnamed formals of `fn` in order, as R does
function _plot_rec!(r::Recorder, fn::String, pos::Tuple, kw)
    args = Dict{String,Any}()
    names = Set(string(k) for (k, _) in kw)
    free = [f for f in _PLOT_FORM[fn] if !(f in names)]
    for (j, v) in enumerate(pos)
        j <= length(free) || error("too many positional arguments to $fn")
        args[free[j]] = _plot_val(v)
    end
    for (k, v) in kw
        args[string(k)] = _plot_val(v)
    end
    push!(r.calls, TraceCall(fn, args, nothing))
    return nothing
end

for fn in ("points", "lines", "segments", "text", "polygon", "axis", "abline", "arrows", "rect", "mtext",
           "title", "box", "grid", "layout", "rug")
    @eval $(Symbol(fn, "!"))(r::Recorder, pos...; kw...) = _plot_rec!(r, $fn, pos, kw)
end

const _PLOT_LEGEND_POS = ("bottomright", "bottom", "bottomleft", "left", "topleft", "top", "topright", "right", "center")

# R: graphics::legend() stops for a character `x` that is not one of its position keywords:
#    auto <- if (is.character(x)) match.arg(x, c("bottomright", ..., "center")) else NA
# match.arg() takes an exact match, or else a unique partial match ("topr" is "topright"); the call is recorded with `x` as given.
function legend!(r::Recorder, pos...; kw...)
    x = haskey(kw, :x) ? kw[:x] : (isempty(pos) ? nothing : pos[1])
    if x isa AbstractString && !(x in _PLOT_LEGEND_POS) && (isempty(x) || count(c -> startswith(c, x), _PLOT_LEGEND_POS) != 1)
        throw(ArgumentError("'arg' should be one of " * join(("“" * c * "”" for c in _PLOT_LEGEND_POS), ", ")))
    end
    _plot_rec!(r, "legend", pos, kw)
end

"""
    plot_usr(xlim, ylim; xaxs="r", yaxs="r") -> [x1, x2, y1, y2]

R's `par("usr")` after `plot.window()`: the limits extended by 4 percent unless the axis style is "i"; limits that are
equal, or equal to within 16 units in the last place, are widened first, as R does for every axis style.
"""
function plot_usr(xlim, ylim; xaxs::AbstractString="r", yaxs::AbstractString="r")
    ext(l, s) = begin
        lo, hi = float(l[1]), float(l[2])
        # R (GScale in graphics.c), for every axis style: a range of zero, or one below 16 units in the last place of the
        # larger limit, is widened (to -1, 1 at zero; by 40 percent of the value for equal limits; else by 1 percent)
        t = max(abs(hi), abs(lo))
        if t == 0
            lo = -1.0; hi = 1.0
        elseif abs(hi - lo) < t * 16 * eps(Float64)
            t *= (lo == hi) ? 0.4 : 1e-2
            lo -= t; hi += t
        end
        if s == "r"
            d = hi - lo
            lo -= 0.04 * d; hi += 0.04 * d
        end
        (lo, hi)
    end
    a = ext(xlim, xaxs); b = ext(ylim, yaxs)
    [a[1], a[2], b[1], b[2]]
end

"""
    plot!(r; x=NA, y=NA, xlim, ylim, xaxs, yaxs, ...)

Record R's `plot()`; `usr` is computed from `xlim`/`ylim` (and `xaxs`/`yaxs`) and stored on the call.
"""
function plot!(r::Recorder, pos...; kw...)
    d = Dict{Symbol,Any}(kw)
    _plot_rec!(r, "plot", pos, kw)
    xlim = get(d, :xlim, nothing); ylim = get(d, :ylim, nothing)
    if xlim !== nothing && ylim !== nothing
        lg = string(get(d, :log, ""))
        occursin("x", lg) && (xlim = log10.(float.(xlim)))
        occursin("y", lg) && (ylim = log10.(float.(ylim)))
        usr = plot_usr(xlim, ylim; xaxs=get(d, :xaxs, "r"), yaxs=get(d, :yaxs, "r"))
        r.usr = usr
        c = r.calls[end]
        r.calls[end] = TraceCall(c.fn, c.args, usr)
    end
    return nothing
end

"""
    qqnorm!(r, y; ...) -> (x = theoretical quantiles, y = y)

Record R's `qqnorm()` (which draws the plot) and return its value `qnorm(ppoints(n))[order(order(y))]`.
"""
function qqnorm!(r::Recorder, y::AbstractVector; kw...)
    _plot_rec!(r, "qqnorm", (y,), kw)
    (x=_plot_qqx(y), y=collect(Float64, y))
end

# R: qnorm(ppoints(n))[order(order(y))]
function _plot_qqx(y::AbstractVector)
    n = length(y)
    a = n <= 10 ? 3 / 8 : 1 / 2
    p = ((1:n) .- a) ./ (n + 1 - 2a)
    q = [quantile(Normal(), pi_) for pi_ in p]
    q[invperm(sortperm(y))]
end

# ----------------------------------------------------------------------------- shared helpers (R: .coladj etc.)

# R: .coladj(par("bg","fg"), dark, light) on the default theme (bg white, fg black). `light` is used.
_plot_coladj(light::Real) = _grey(light)

# R: seq(from, to, length.out = n)
function _plot_seq(from, to, n::Integer)
    n == 1 && return [float(from)]
    n < 1 && return Float64[]
    n == 2 && return [float(from), float(to)]
    from == to && return fill(float(from), n)
    by = (to - from) / (n - 1)
    out = Vector{Float64}(undef, n)
    out[1] = from; out[n] = to
    for i in 1:n-2
        out[i+1] = from + i * by
    end
    out
end

# R: rank(x) (ties.method = "average")
function _plot_rank(x::AbstractVector)
    o = sortperm(x)
    r = zeros(Float64, length(x))
    i = 1
    while i <= length(x)
        j = i
        while j < length(x) && x[o[j+1]] == x[o[i]]
            j += 1
        end
        r[o[i:j]] .= (i + j) / 2
        i = j + 1
    end
    r
end

# R: order(x, decreasing = TRUE) (stable)
_plot_order_dec(x) = sortperm(x; rev=true)

# convert a trace to a JSON-ready structure of the same schema as the R oracle (NA -> "NA", NaN -> "NaN")
function _plot_json_val(v)
    if v === nothing
        return nothing
    elseif v === missing
        return "NA"
    elseif v isa AbstractFloat
        return isnan(v) ? "NaN" : isinf(v) ? (v > 0 ? "Inf" : "-Inf") : v
    elseif v isa AbstractVector
        return [_plot_json_val(e) for e in v]
    elseif v isa Tuple
        return [_plot_json_val(e) for e in v]
    elseif v isa Function
        return "<function>"
    elseif v isa Symbol
        return string(v)
    elseif v isa NamedTuple || v isa AbstractDict
        return string(v)
    else
        return v
    end
end

"""
    trace_json(trace; ret=nothing, usr=nothing) -> Dict

Same schema as one case of the R oracle: `trace` (fn, args, usr), `ret`, `usr`.
"""
function trace_json(trace::AbstractVector{TraceCall}; ret=nothing, usr=nothing)
    tr = Any[]
    for c in trace
        rec = Dict{String,Any}("fn" => c.fn, "args" => Dict{String,Any}(k => _plot_json_val(v) for (k, v) in c.args))
        c.usr === nothing || (rec["usr"] = c.usr)
        push!(tr, rec)
    end
    Dict{String,Any}("trace" => tr, "ret" => _plot_json_val(ret), "usr" => usr === nothing ? nothing : usr)
end
