# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W3 (plots): replay a trace recorded by `Recorder` (w3_trace.jl) with CairoMakie, using R's base-graphics
# conventions (pch, lty, lwd, cex, colour names, text `pos`, `par("usr")`). CairoMakie is an optional dependency,
# loaded on demand (`_load_makie`, plot_utils.jl); without it `render_trace` warns and returns `nothing`.
# This is a re-drawing of R's figure, not a pixel copy. Known simplifications: `mtext` is mapped to the axis
# label / title of its side; `xpd = TRUE` clipping is not reproduced; fonts and margins differ from R.

const _W3_LTY = Dict("solid" => :solid, "dashed" => :dash, "dotted" => :dot, "dotdash" => :dashdot,
                     "longdash" => :dash, "twodash" => :dashdot)
const _W3_LTY_NUM = Dict(1 => :solid, 2 => :dash, 3 => :dot, 4 => :dashdot, 5 => :dash, 6 => :dashdot)

_w3_isna(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v)) || (v isa AbstractString && v == "NA")

# R colour name -> Makie colour (R's grayN/greyN are not CSS names)
function _w3_color(M, c; default="black")
    _w3_isna(c) && return M.RGBAf(0, 0, 0, 0)
    c isa Number && return _w3_color(M, ("black", "red", "green3", "blue", "cyan", "magenta", "yellow", "gray")[mod1(Int(c), 8)])
    s = String(c)
    m = match(r"^gr[ae]y(\d+)$", s)
    if m !== nothing
        g = clamp(round(Int, parse(Int, m[1]) * 2.55), 0, 255)
        return M.RGBAf(g / 255, g / 255, g / 255, 1)
    end
    s == "transparent" && return M.RGBAf(0, 0, 0, 0)
    try
        return M.Makie.to_color(s)
    catch
        return M.Makie.to_color(default)
    end
end

function _w3_linestyle(l)
    _w3_isna(l) && return :solid
    l isa Number && return get(_W3_LTY_NUM, Int(l), :solid)
    l == "blank" && return nothing
    get(_W3_LTY, String(l), :solid)
end

# R pch -> (marker, filled with `bg`?, filled with `col`?)
function _w3_pch(p)
    _w3_isna(p) && return (:circle, :none)
    p isa AbstractString && return (:circle, :col)
    k = Int(p)
    k == 0 ? (:rect, :open) : k == 1 ? (:circle, :open) : k == 2 ? (:utriangle, :open) : k == 3 ? (:cross, :open) :
    k == 4 ? (:xcross, :open) : k == 5 ? (:diamond, :open) : k == 15 ? (:rect, :col) : k in (16, 19, 20) ? (:circle, :col) :
    k == 17 ? (:utriangle, :col) : k == 18 ? (:diamond, :col) : k == 21 ? (:circle, :bg) : k == 22 ? (:rect, :bg) :
    k == 23 ? (:diamond, :bg) : k == 24 ? (:utriangle, :bg) : k == 25 ? (:dtriangle, :bg) : (:circle, :open)
end

_w3_vec(v) = v isa AbstractVector ? v : [v]
_w3_rep(v, n) = (vv = _w3_vec(v); length(vv) == n ? vv : length(vv) == 0 ? fill(missing, n) : [vv[mod1(i, length(vv))] for i in 1:n])
_w3_num(v) = [_w3_isna(e) ? NaN : float(e) for e in _w3_vec(v)]
_w3_str(v) = [_w3_isna(e) ? "" : string(e) for e in _w3_vec(v)]

"""
    render_trace(trace; file=nothing, size=(600, 600)) -> Figure | nothing

Replay a trace (a `Vector{TraceCall}`) with CairoMakie. `file` saves the figure (PNG or PDF).
"""
function render_trace(trace::AbstractVector{TraceCall}; file=nothing, size=(600, 600), mfrow=nothing)
    M = _load_makie()
    if M === nothing
        @warn "CairoMakie is not available; render_trace() returns nothing."
        return nothing
    end
    fig = Base.invokelatest(_w3_draw, M, trace, size, mfrow)
    file === nothing || Base.invokelatest(M.save, String(file), fig)
    fig
end

# R's n2mfrow(n) (grDevices): default panel grid of plot.infl() and friends
_w3_n2mfrow(n) = n <= 3 ? (n, 1) : n <= 6 ? ((n + 1) ÷ 2, 2) : n <= 12 ? ((n + 2) ÷ 3, 3) : (ceil(Int, sqrt(n)), ceil(Int, n / ceil(Int, sqrt(n))))

# Split a trace into panels (each plot()/qqnorm() starts one; earlier records join the first) and lay them out:
# layout(mat, widths, heights) records give a grid with spanning cells, otherwise `mfrow` or n2mfrow(#panels).
function _w3_draw(M, trace, size, mfrow=nothing)
    starts = [i for (i, c) in enumerate(trace) if c.fn in ("plot", "qqnorm")]
    if length(starts) <= 1
        fig = M.Figure(size=size, backgroundcolor=:white)
        ax = M.Axis(fig[1, 1]; xgridvisible=false, ygridvisible=false)
        _w3_panel!(M, ax, trace)
        return fig
    end
    bounds = [(i == 1 ? 1 : starts[i], i == length(starts) ? length(trace) : starts[i + 1] - 1) for i in eachindex(starts)]
    panels = [trace[a:b] for (a, b) in bounds]
    fig = M.Figure(size=size, backgroundcolor=:white)
    lay = findfirst(c -> c.fn == "layout" && length(_w3_num(get(c.args, "mat", 1.0))) > 1, trace)
    if lay !== nothing
        a = trace[lay].args
        mat = round.(Int, _w3_num(a["mat"]))
        wd = haskey(a, "widths") ? _w3_num(a["widths"]) : [1.0]; hd = haskey(a, "heights") ? _w3_num(a["heights"]) : [1.0]
        nr, nc = length(hd), length(wd)
        m = reshape(mat, nr, nc)               # recorded column-major
        order = collect(1:maximum(m))
        length(order) == 4 && (order = [1, 3, 4])   # xhist + yhist: plot.new() takes the empty panel 2
        for (pi, pnum) in enumerate(order)
            pi > length(panels) && break
            idx = findall(==(pnum), m)
            rows = unique(getindex.(idx, 1)); cols = unique(getindex.(idx, 2))
            ax = M.Axis(fig[minimum(rows):maximum(rows), minimum(cols):maximum(cols)]; xgridvisible=false, ygridvisible=false)
            _w3_panel!(M, ax, panels[pi])
        end
        for (j, w) in enumerate(wd); M.colsize!(fig.layout, j, M.Relative(w / sum(wd))); end
        for (j, h) in enumerate(hd); M.rowsize!(fig.layout, j, M.Relative(h / sum(hd))); end
    else
        nr, nc = mfrow === nothing ? _w3_n2mfrow(length(panels)) : mfrow
        for (pi, tr) in enumerate(panels)
            ax = M.Axis(fig[(pi - 1) ÷ nc + 1, (pi - 1) % nc + 1]; xgridvisible=false, ygridvisible=false)
            _w3_panel!(M, ax, tr)
        end
    end
    fig
end

function _w3_panel!(M, ax, trace)
    # ---- first pass: limits, labels, ticks
    xlim = ylim = nothing
    usr = nothing
    xaxt = yaxt = ""
    bty = "o"
    ticks = Dict(1 => Tuple{Float64,String}[], 2 => Tuple{Float64,String}[])
    has_axis_call = Dict(1 => false, 2 => false)
    default_axis = Dict(1 => false, 2 => false)   # axis(side) without `at`: R draws the default ticks and axis line
    xext = -Inf; has_text = false                  # drawing beyond the plot region on the right (R: par(xpd=TRUE))
    xlab = ylab = main = ""
    usr0 = nothing
    logax = ""
    for c in trace
        a = c.args
        if c.fn == "plot"
            usr = c.usr
            logax = string(get(a, "log", ""))
            xaxt = get(a, "xaxt", ""); yaxt = get(a, "yaxt", ""); bty = get(a, "bty", "o")
            haskey(a, "xlab") && (xlab = _w3_label(M, a["xlab"]))
            haskey(a, "ylab") && (ylab = _w3_label(M, a["ylab"]))
        elseif c.fn == "qqnorm"
            y = _w3_num(a["y"]); x = _w3_qqx(y)
            ux = extrema(x); uy = extrema(y)
            usr = [ux[1] - 0.04 * (ux[2] - ux[1]), ux[2] + 0.04 * (ux[2] - ux[1]),
                   uy[1] - 0.04 * (uy[2] - uy[1]), uy[2] + 0.04 * (uy[2] - uy[1])]
            xlab = "Theoretical Quantiles"; ylab = "Sample Quantiles"; bty = get(a, "bty", "o")
        elseif c.fn == "axis"
            side = Int(a["side"])
            if side in (1, 2) && haskey(a, "at")
                has_axis_call[side] = true
                at = _w3_num(a["at"])
                lab = haskey(a, "labels") ? (a["labels"] isa AbstractVector ? _w3_str(a["labels"]) : fill(_w3_isna(a["labels"]) ? "" : string(a["labels"]), length(at))) :
                      [(r = round(v; digits=6); isinteger(r) ? string(Int(r)) : string(r)) for v in at]
                for (v, l) in zip(at, lab)
                    j = findfirst(t -> t[1] == v, ticks[side])
                    if j === nothing
                        push!(ticks[side], (v, l))
                    elseif ticks[side][j][2] == "" && l != ""
                        ticks[side][j] = (v, l)
                    end
                end
            elseif side in (1, 2)
                has_axis_call[side] = false   # default axis: keep Makie's automatic ticks
                default_axis[side] = true
            end
        elseif c.fn in ("lines", "segments", "text") && usr !== nothing
            for k in ("x", "x0", "x1")
                haskey(a, k) && a[k] isa AbstractVector && (v = filter(!isnan, _w3_num(a[k])); isempty(v) || (xext = max(xext, maximum(v))))
            end
            c.fn == "text" && (has_text = true)
        elseif c.fn == "mtext"
            side = Int(get(a, "side", 3))
            t = _w3_label(M, get(a, "text", ""))
            side == 2 && (ylab = t); side == 1 && (xlab = t); side == 3 && (main = t)
        elseif c.fn == "title"
            haskey(a, "main") && (main = _w3_label(M, a["main"]))
            haskey(a, "xlab") && (xlab = _w3_label(M, a["xlab"]))
            haskey(a, "ylab") && (ylab = _w3_label(M, a["ylab"]))
        end
    end
    usr === nothing && (usr = [0.0, 1.0, 0.0, 1.0])
    ax.xlabel = xlab; ax.ylabel = ylab; ax.title = main
    if !occursin("x", logax) && xext > usr[2]
        usr0 = copy(usr); usr = copy(usr); usr[2] = xext + (has_text ? 0.2 : 0.04) * (xext - usr[1])
    end
    if occursin("x", logax); M.xlims!(ax, 10.0^usr[1], 10.0^usr[2]); ax.xscale = M.log10; ax.xtickformat = vs -> [string(round(v; sigdigits=3)) for v in vs]; else M.xlims!(ax, usr[1], usr[2]); end
    if occursin("y", logax); M.ylims!(ax, 10.0^usr[3], 10.0^usr[4]); ax.yscale = M.log10; ax.ytickformat = vs -> [string(round(v; sigdigits=3)) for v in vs]; else M.ylims!(ax, usr[3], usr[4]); end
    if bty == "n"
        ax.topspinevisible = false; ax.rightspinevisible = false; ax.leftspinevisible = false; ax.bottomspinevisible = false
    elseif bty == "l"
        ax.topspinevisible = false; ax.rightspinevisible = false
    end
    if default_axis[1] && usr0 !== nothing      # widened for drawing outside the region: axis line only from first to last tick
        tk = _axticks(usr0[1], usr0[2])
        ax.xticks = (tk, [(r = round(v; digits=6); isinteger(r) ? string(Int(r)) : string(r)) for v in tk])
        M.lines!(ax, [first(tk), last(tk)], fill(usr[3], 2); color=:black, linewidth=1)
    else
        default_axis[1] && (ax.bottomspinevisible = true)
    end
    default_axis[2] && (ax.leftspinevisible = true)
    for (side, n) in ((1, xaxt), (2, yaxt))
        if default_axis[side] && !has_axis_call[side]
            nothing     # default axis: Makie's automatic ticks
        elseif has_axis_call[side] && !isempty(ticks[side])
            tk = sort(ticks[side]; by=first)
            vals = [t[1] for t in tk]; labs = [replace(t[2], r"^(-?\d+)\.0$" => s"\1") for t in tk]   # R shows 1, not 1.0
            side == 1 ? (ax.xticks = (vals, labs)) : (ax.yticks = (vals, labs))
        elseif n == "n"
            side == 1 ? (ax.xticks = (Float64[], String[])) : (ax.yticks = (Float64[], String[]))
        end
    end
    # ---- second pass: draw
    shade_bg = nothing
    for c in trace
        a = c.args
        fn = c.fn
        if fn == "plot" && get(a, "type", "p") != "n" && haskey(a, "x") && haskey(a, "y") && a["x"] isa AbstractVector && a["y"] isa AbstractVector
            fn = "points"      # plot(x, y, ...) with data draws the points itself (plot.gosh main panel)
        end
        if fn == "points" || fn == "qqnorm"
            if fn == "qqnorm"
                yv = _w3_num(a["y"]); xv = _w3_qqx(yv)
                continue     # qqnorm only sets up the plot region; the points are drawn by the later points() call
            end
            x = _w3_num(a["x"]); y = _w3_num(a["y"]); n = length(x)
            pch = _w3_rep(get(a, "pch", 1), n); col = _w3_rep(get(a, "col", "black"), n); bg = _w3_rep(get(a, "bg", missing), n)
            cex = _w3_num(_w3_rep(get(a, "cex", 1.0), n))
            for i in 1:n
                (isnan(x[i]) || isnan(y[i])) && continue
                mk, fill = _w3_pch(pch[i])
                fill == :none && continue
                colr = _w3_color(M, col[i]); bgr = _w3_color(M, bg[i])
                ms = 6 * cex[i]
                if fill == :bg
                    M.scatter!(ax, [x[i]], [y[i]]; marker=mk, markersize=ms, color=bgr, strokecolor=colr, strokewidth=1)
                elseif fill == :col
                    M.scatter!(ax, [x[i]], [y[i]]; marker=mk, markersize=ms, color=colr, strokewidth=0)
                else
                    M.scatter!(ax, [x[i]], [y[i]]; marker=mk, markersize=ms, color=M.RGBAf(0, 0, 0, 0), strokecolor=colr, strokewidth=1)
                end
            end
        elseif fn == "lines"
            ls = _w3_linestyle(get(a, "lty", "solid")); ls === nothing && continue
            M.lines!(ax, _w3_num(a["x"]), _w3_num(a["y"]); color=_w3_color(M, get(a, "col", "black")),
                     linestyle=ls, linewidth=0.75 * first(_w3_num(get(a, "lwd", 1.0))))
        elseif fn == "segments"
            ls = _w3_linestyle(get(a, "lty", "solid")); ls === nothing && continue
            x0 = _w3_num(a["x0"]); y0 = _w3_num(a["y0"]); x1 = _w3_num(a["x1"]); y1 = _w3_num(a["y1"])
            n = max(length(x0), length(y0), length(x1), length(y1))
            pts = M.Point2f[]
            for i in 1:n
                push!(pts, M.Point2f(x0[mod1(i, end)], y0[mod1(i, end)])); push!(pts, M.Point2f(x1[mod1(i, end)], y1[mod1(i, end)]))
            end
            scol = get(a, "col", "black")
            scol = scol isa AbstractVector ? (isempty(scol) ? "black" : [_w3_color(M, scol[mod1(i, end)]) for i in 1:n for _ in 1:2]) : _w3_color(M, scol)   # per-segment colours
            scol isa AbstractVector && (scol = identity.(scol))
            M.linesegments!(ax, pts; color=scol, linestyle=ls,
                            linewidth=0.75 * first(_w3_num(get(a, "lwd", 1.0))))
        elseif fn == "polygon"
            x = _w3_num(a["x"]); y = _w3_num(a["y"]); ok = .!(isnan.(x) .| isnan.(y))
            any(ok) || continue
            border = get(a, "border", missing); pcol = get(a, "col", missing)
            pcol isa AbstractVector && (pcol = isempty(pcol) ? missing : first(pcol))   # vector col: first element (rendering only)
            border isa AbstractVector && (border = isempty(border) ? missing : first(border))
            M.poly!(ax, M.Point2f.(x[ok], y[ok]); color=_w3_color(M, pcol),
                    strokewidth=_w3_isna(border) ? 0 : 1, strokecolor=_w3_color(M, border))
        elseif fn == "abline"
            col = _w3_color(M, get(a, "col", "black")); ls = _w3_linestyle(get(a, "lty", "solid")); ls === nothing && continue
            lw = 0.75 * first(_w3_num(get(a, "lwd", 1.0)))
            if haskey(a, "h")
                for h in _w3_num(a["h"]); isnan(h) || M.hlines!(ax, [h]; color=col, linestyle=ls, linewidth=lw); end
            end
            if haskey(a, "v")
                for v in _w3_num(a["v"]); isnan(v) || M.vlines!(ax, [v]; color=col, linestyle=ls, linewidth=lw); end
            end
            if haskey(a, "a") || haskey(a, "b")
                M.ablines!(ax, first(_w3_num(get(a, "a", 0.0))), first(_w3_num(get(a, "b", 1.0))); color=col, linestyle=ls, linewidth=lw)
            end
        elseif fn == "text"
            x = _w3_num(a["x"]); y = _w3_num(a["y"]); lab = _w3_str(a["labels"]); n = max(length(x), length(y), length(lab))
            x = _w3_rep(x, n); y = _w3_rep(y, n)
            pos = _w3_num(_w3_rep(get(a, "pos", NaN), n)); cex = first(_w3_num(get(a, "cex", 1.0)))
            off = first(_w3_num(get(a, "offset", 0.5))) * 6
            for i in 1:n
                (isnan(x[i]) || isnan(y[i])) && continue
                p = isnan(pos[i]) ? 0 : Int(pos[i])
                al, of = p == 1 ? ((:center, :top), (0, -off)) : p == 2 ? ((:right, :center), (-off, 0)) :
                         p == 3 ? ((:center, :bottom), (0, off)) : p == 4 ? ((:left, :center), (off, 0)) : ((:center, :center), (0, 0))
                M.text!(ax, x[i], y[i]; text=lab[mod1(i, length(lab))], align=al, offset=of, fontsize=10 * cex)
            end
        elseif fn == "grid"
            gc = _w3_color(M, get(a, "col", "lightgray"))
            xt = has_axis_call[1] ? [t[1] for t in ticks[1]] : Float64[]
            yt = has_axis_call[2] ? [t[1] for t in ticks[2]] : Float64[]
            isempty(xt) && (xt = _axticks(usr[1], usr[2])); isempty(yt) && (yt = _axticks(usr[3], usr[4]))
            M.vlines!(ax, xt; color=gc, linestyle=:dot, linewidth=0.75); M.hlines!(ax, yt; color=gc, linestyle=:dot, linewidth=0.75)
        elseif fn == "rect"
            xl = _w3_num(a["xleft"]); yb = _w3_num(a["ybottom"]); xr = _w3_num(a["xright"]); yt = _w3_num(a["ytop"])
            nr = maximum(length, (xl, yb, xr, yt))
            if nr == 1
                M.poly!(ax, [M.Point2f(xl[1], yb[1]), M.Point2f(xr[1], yb[1]), M.Point2f(xr[1], yt[1]), M.Point2f(xl[1], yt[1])];
                        color=_w3_color(M, get(a, "col", missing)), strokewidth=_w3_isna(get(a, "border", "black")) ? 0 : 1)
            else
                cv = _w3_rep(get(a, "col", missing), nr)
                rects = [M.Rect2f(min(xl[mod1(i, end)], xr[mod1(i, end)]), min(yb[mod1(i, end)], yt[mod1(i, end)]),
                                  abs(xr[mod1(i, end)] - xl[mod1(i, end)]), abs(yt[mod1(i, end)] - yb[mod1(i, end)])) for i in 1:nr]
                M.poly!(ax, rects; color=[_w3_color(M, c) for c in cv], strokewidth=0)
            end
        elseif fn == "arrows"
            M.arrows!(ax, [first(_w3_num(a["x0"]))], [first(_w3_num(a["y0"]))],
                      [first(_w3_num(a["x1"])) - first(_w3_num(a["x0"]))], [first(_w3_num(a["y1"])) - first(_w3_num(a["y0"]))])
        elseif fn == "legend"
            labs = _w3_str(haskey(a, "legend_plain") ? a["legend_plain"] : a["legend"]); n = length(labs)
            tcol = _w3_rep(get(a, "text.col", "black"), n)
            ptbg = _w3_rep(get(a, "pt.bg", missing), n)
            if all(t -> t == "transparent", tcol)
                shade_bg = ptbg          # R draws the shaded keys with an invisible-text legend, then the real legend
                continue
            end
            pch = _w3_rep(get(a, "pch", missing), n); lty = _w3_rep(get(a, "lty", missing), n); col = _w3_rep(get(a, "col", "black"), n)
            elems = Any[]
            for i in 1:n
                if !_w3_isna(pch[i])
                    mk, fl = _w3_pch(pch[i])
                    cc = fl == :bg ? _w3_color(M, ptbg[i]) : _w3_color(M, col[i])
                    push!(elems, M.MarkerElement(marker=mk, color=cc, strokecolor=_w3_color(M, col[i]), markersize=10))
                elseif !_w3_isna(lty[i]) && lty[i] != "blank"
                    push!(elems, M.LineElement(color=_w3_color(M, col[i]), linestyle=_w3_linestyle(lty[i])))
                elseif shade_bg !== nothing && i <= length(shade_bg) && !_w3_isna(shade_bg[i])
                    push!(elems, M.PolyElement(color=_w3_color(M, shade_bg[i])))
                else
                    push!(elems, M.LineElement(color=_w3_color(M, col[i])))
                end
            end
            xp = get(a, "x", "topright")
            pos = xp == "topleft" ? :lt : xp == "bottomright" ? :rb : xp == "bottomleft" ? :lb : :rt
            M.axislegend(ax, elems, labs; position=pos, labelsize=10)
        end
    end
    nothing
end

# labels may be R expressions (deparsed strings). Expressions are typeset as LaTeX (stacked fractions, roots, hats) through
# Makie's MathTeXEngine; if the conversion fails the Unicode text from `_w3_plotmath` is used.
function _w3_label(M, v)
    v isa AbstractVector && return isempty(v) ? "" : _w3_label(M, first(v))
    _w3_isna(v) && return ""
    t = string(v)
    if startswith(t, "expression(") && endswith(t, ")")
        try
            return M.Makie.latexstring(_w3_tex(t[length("expression(")+1:end-1]))
        catch
        end
    end
    _w3_plotmath(t)
end

const _W3_GREEK = ("tau", "mu", "theta", "chi", "alpha", "beta", "sigma", "rho", "delta", "gamma", "lambda", "omega", "phi")

# index of the parenthesis closing the one at position i of s
function _w3_close(s, i)
    d = 0
    for j in i:lastindex(s)
        s[j] == '(' && (d += 1)
        s[j] == ')' && (d -= 1)
        d == 0 && return j
    end
    error("unbalanced parentheses in plotmath: $s")
end

# split at top-level commas
function _w3_args(s)
    out = String[]; d = 0; b = 1
    for j in eachindex(s)
        s[j] in ('(', '[') && (d += 1)
        s[j] in (')', ']') && (d -= 1)
        if s[j] == ',' && d == 0
            push!(out, s[b:prevind(s, j)]); b = nextind(s, j)
        end
    end
    push!(out, s[b:end])
    strip.(out)
end

# R plotmath (deparsed) -> LaTeX math: frac, sqrt, hat, paste, x[i], x^n, Greek names, quoted text, ==
function _w3_tex(s::AbstractString)
    o = IOBuffer(); i = firstindex(s); n = lastindex(s)
    while i <= n
        c = s[i]
        if isletter(c)
            j = i
            while j <= n && (isletter(s[j]) || isdigit(s[j]) || s[j] == '.')
                j = nextind(s, j)
            end
            w = s[i:prevind(s, j)]
            if j <= n && s[j] == '('
                k = _w3_close(s, j); a = _w3_args(s[nextind(s, j):prevind(s, k)])
                if w == "frac" && length(a) == 2
                    print(o, "\\frac{", _w3_tex(a[1]), "}{", _w3_tex(a[2]), "}")
                elseif w == "sqrt"
                    print(o, "\\sqrt{", _w3_tex(a[1]), "}")
                elseif w in ("hat", "bar", "tilde")
                    print(o, "\\", w, "{", _w3_tex(a[1]), "}")
                elseif w == "paste"
                    print(o, join(_w3_tex.(a), "\\,"))
                else
                    print(o, w, "(", _w3_tex(s[nextind(s, j):prevind(s, k)]), ")")
                end
                i = nextind(s, k); continue
            end
            print(o, w in _W3_GREEK ? "\\" * w * " " : w)
            i = j
        elseif c == '"'
            j = findnext('"', s, nextind(s, i)); j === nothing && error("unterminated string")
            print(o, "\\mathrm{", replace(s[nextind(s, i):prevind(s, j)], " " => "\\ "), "}")
            i = nextind(s, j)
        elseif c == '['
            j = findnext(']', s, i); j === nothing && error("unterminated subscript")
            print(o, "_{", _w3_tex(s[nextind(s, i):prevind(s, j)]), "}")
            i = nextind(s, j)
        elseif c == '^'
            i = nextind(s, i)
            if i <= n && s[i] == '('
                k = _w3_close(s, i); print(o, "^{", _w3_tex(s[nextind(s, i):prevind(s, k)]), "}"); i = nextind(s, k)
            else
                j = i
                while j <= n && (isletter(s[j]) || isdigit(s[j])); j = nextind(s, j); end
                print(o, "^{", s[i:prevind(s, j)], "}"); i = j
            end
        elseif c == '=' && i < n && s[nextind(s, i)] == '='
            print(o, "="); i = nextind(s, nextind(s, i))
        elseif c == '*'
            print(o, "\\,"); i = nextind(s, i)
        else
            print(o, c); i = nextind(s, i)
        end
    end
    String(take!(o))
end

const _W3_SUB = Dict('0' => '₀', '1' => '₁', '2' => '₂', '3' => '₃', '4' => '₄', '5' => '₅', '6' => '₆', '7' => '₇', '8' => '₈', '9' => '₉',
                     'i' => 'ᵢ', 'j' => 'ⱼ', 'k' => 'ₖ', 'n' => 'ₙ')
const _W3_SUP = Dict('0' => '⁰', '1' => '¹', '2' => '²', '3' => '³', '4' => '⁴', '5' => '⁵', '6' => '⁶', '7' => '⁷', '8' => '⁸', '9' => '⁹')
_w3_script(t, tbl, pre) = all(ch -> haskey(tbl, ch), t) ? String([tbl[ch] for ch in t]) : pre * "(" * t * ")"

# Best-effort text for R plotmath labels (deparsed `expression(...)` strings): Greek letters, sub/superscripts, frac, sqrt, paste.
function _w3_plotmath(t::AbstractString)
    startswith(t, "expression(") && endswith(t, ")") || return t
    t = t[length("expression(")+1:end-1]
    t = replace(t, r"paste\(\s*\"([^\"]*)\"\s*,\s*\((.*)\)\s*\)" => s"\1\2")     # paste("text", (expr))
    for (g, u) in ("tau" => "τ", "mu" => "μ", "theta" => "θ", "chi" => "χ", "alpha" => "α", "beta" => "β", "sigma" => "σ", "rho" => "ρ")
        t = replace(t, Regex("\\b" * g * "\\b") => u)
    end
    t = replace(t, r"frac\(([^,()]*(?:\([^()]*\))?[^,()]*),\s*(.*)\)$" => s"\1 / (\2)")
    t = replace(t, r"sqrt\(" => "√(")
    t = replace(t, r"\[([^\]]+)\]" => m -> _w3_script(m[2:end-1], _W3_SUB, "_"))
    t = replace(t, r"\^(\d+)" => m -> _w3_script(m[2:end], _W3_SUP, "^"))
    t = replace(t, "==" => "=")
    replace(t, r"\s+" => " ")
end
