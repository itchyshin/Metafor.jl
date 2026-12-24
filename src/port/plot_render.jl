# SPDX-License-Identifier: GPL-2.0-only
#
# Plots: replay a trace recorded by `Recorder` (plot_trace.jl) with CairoMakie, using R's base-graphics
# conventions (pch, lty, lwd, cex, colour names, text `pos`, `par("usr")`). CairoMakie is an optional dependency,
# loaded on demand (`_load_makie`, plot_utils.jl); without it `render_trace` warns and returns `nothing`.
# This is a re-drawing of R's figure, not a pixel copy. Known simplifications: `mtext` is mapped to the axis
# label / title of its side; `xpd = TRUE` clipping is not reproduced; fonts and margins differ from R.

# Units: the canvas `size` is read as 1/100 inch (the docs scripts pass `size = (100w, 100h)` for a w x h inch R device),
# so one R point (1/72 in) is 100/72 canvas units. Text, markers and line widths are scaled by `_PLOT_PT` so that they
# have the same size relative to the canvas as in R (12 pt text, pch 19 of 9 pt, lwd 1 = 0.75 pt).
const _PLOT_PT = 100 / 72
const _PLOT_FS = 12 * _PLOT_PT
# R's dash patterns (units of the line width): dashed 4 on 4 off, dotted 1 on 3 off, dotdash 1 on 3 off 4 on 3 off;
# Makie's :dash and :dot are much shorter at the thin line widths used here
const _PLOT_DASHED = [0.0, 6.0, 12.0]
const _PLOT_DOTTED = [0.0, 1.5, 4.5]
const _PLOT_DOTDASH = [0.0, 1.5, 4.5, 9.0, 12.0]
const _PLOT_LTY = Dict("solid" => :solid, "dashed" => _PLOT_DASHED, "dotted" => _PLOT_DOTTED, "dotdash" => _PLOT_DOTDASH,
                     "longdash" => [0.0, 9.0, 15.0], "twodash" => _PLOT_DOTDASH)
const _PLOT_LTY_NUM = Dict(1 => :solid, 2 => _PLOT_DASHED, 3 => _PLOT_DOTTED, 4 => _PLOT_DOTDASH, 5 => [0.0, 9.0, 15.0], 6 => _PLOT_DOTDASH)

_plot_isna(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v)) || (v isa AbstractString && v == "NA")

# R colour name -> Makie colour (R's grayN/greyN are not CSS names)
function _plot_color(M, c; default="black")
    _plot_isna(c) && return M.RGBAf(0, 0, 0, 0)
    c isa Number && return _plot_color(M, ("black", "red", "green3", "blue", "cyan", "magenta", "yellow", "gray")[mod1(Int(c), 8)])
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

function _plot_linestyle(l)
    _plot_isna(l) && return :solid
    l isa Number && return get(_PLOT_LTY_NUM, Int(l), :solid)
    l == "blank" && return nothing
    get(_PLOT_LTY, String(l), :solid)
end

# R pch -> (marker, filled with `bg`?, filled with `col`?)
function _plot_pch(p)
    _plot_isna(p) && return (:circle, :none)
    p isa AbstractString && return (:circle, :col)
    k = Int(p)
    k == 0 ? (:rect, :open) : k == 1 ? (:circle, :open) : k == 2 ? (:utriangle, :open) : k == 3 ? (:cross, :open) :
    k == 4 ? (:xcross, :open) : k == 5 ? (:diamond, :open) : k == 15 ? (:rect, :col) : k in (16, 19, 20) ? (:circle, :col) :
    k == 17 ? (:utriangle, :col) : k == 18 ? (:diamond, :col) : k == 21 ? (:circle, :bg) : k == 22 ? (:rect, :bg) :
    k == 23 ? (:diamond, :bg) : k == 24 ? (:utriangle, :bg) : k == 25 ? (:dtriangle, :bg) : (:circle, :open)
end

_plot_vec(v) = v isa AbstractVector ? v : [v]
_plot_rep(v, n) = (vv = _plot_vec(v); length(vv) == n ? vv : length(vv) == 0 ? fill(missing, n) : [vv[mod1(i, length(vv))] for i in 1:n])
_plot_num(v) = [_plot_isna(e) ? NaN : float(e) for e in _plot_vec(v)]
_plot_str(v) = [_plot_isna(e) ? "" : string(e) for e in _plot_vec(v)]
# labels of a text call: a whole number is written without decimals (as R does), a text label such as "6.0" is kept as it is
_plot_textlab(v) = [_plot_isna(e) ? "" : e isa AbstractFloat && isinteger(e) && abs(e) < 1e15 ? string(Int(e)) : string(e) for e in _plot_vec(v)]

# font of a text call: bold for R's font 2 and 4; `family` (recorded when forest() / addpoly() get `fonts`) picks the
# typeface, with R's generic families of the pdf device ("serif" = Times, "mono" = Courier, "sans" = the default one)
function _plot_font(a)
    f = get(a, "font", 1.0)
    fv = f isa Number || f isa AbstractVector{<:Number} ? first(_plot_num(f)) : 1.0
    bold = fv in (2.0, 4.0); italic = fv in (3.0, 4.0)          # R: 2 bold, 3 italic, 4 bold italic
    fam = get(a, "family", nothing)
    (fam isa AbstractString && !(fam in ("", "sans"))) || return bold && italic ? :bold_italic : bold ? :bold : italic ? :italic : :regular
    name = fam == "serif" ? "Times" : fam == "mono" ? "Courier" : String(fam)
    name * (bold && italic ? " Bold Italic" : bold ? " Bold" : italic ? " Italic" : "")
end

"""
    render_trace(trace; file=nothing, size=nothing, mfrow=nothing) -> Figure | nothing

Replay a trace (a `Vector{TraceCall}`) with CairoMakie. `file` saves the figure (PNG or PDF).
"""
function render_trace(trace::AbstractVector{TraceCall}; file=nothing, size=nothing, mfrow=nothing)
    M = _load_makie()
    if M === nothing
        @warn "CairoMakie is not available; render_trace() returns nothing."
        return nothing
    end
    fig = Base.invokelatest(_plot_draw, M, trace, size, mfrow)
    file === nothing || Base.invokelatest(M.save, String(file), fig)
    fig
end

# R's n2mfrow(n) (grDevices): default panel grid of plot.infl() and friends
_plot_n2mfrow(n) = n <= 3 ? (n, 1) : n <= 6 ? ((n + 1) ÷ 2, 2) : n <= 12 ? ((n + 2) ÷ 3, 3) : (ceil(Int, sqrt(n)), ceil(Int, n / ceil(Int, sqrt(n))))

# Split a trace into panels (each plot()/qqnorm() starts one; earlier records join the first) and lay them out:
# layout(mat, widths, heights) records give a grid with spanning cells, otherwise `mfrow` or n2mfrow(#panels).
function _plot_draw(M, trace, size, mfrow=nothing)
    starts = [i for (i, c) in enumerate(trace) if c.fn in ("plot", "qqnorm")]
    size0 = size === nothing ? (700, 700) : size        # R's default 7 x 7 inch device
    if length(starts) <= 1
        fig = M.Figure(size=size0, backgroundcolor=:white)
        ax = M.Axis(fig[1, 1]; xgridvisible=false, ygridvisible=false)
        _plot_panel!(M, ax, trace)
        return fig
    end
    bounds = [(i == 1 ? 1 : starts[i], i == length(starts) ? length(trace) : starts[i + 1] - 1) for i in eachindex(starts)]
    panels = [trace[a:b] for (a, b) in bounds]
    # several panels without a layout() call: R's 7 x 7 inch device shrinks the text (par(cex)); here the canvas grows instead
    nrc = mfrow === nothing ? _plot_n2mfrow(length(panels)) : mfrow
    size1 = size !== nothing ? size : trace_has_layout(trace) ? size0 : (max(600, 450 * nrc[2]), max(600, 330 * nrc[1]))
    fig = M.Figure(size=size1, backgroundcolor=:white)
    lay = findfirst(c -> c.fn == "layout" && length(_plot_num(get(c.args, "mat", 1.0))) > 1, trace)
    if lay !== nothing
        a = trace[lay].args
        mat = round.(Int, _plot_num(a["mat"]))
        wd = haskey(a, "widths") ? _plot_num(a["widths"]) : [1.0]; hd = haskey(a, "heights") ? _plot_num(a["heights"]) : [1.0]
        nr, nc = length(hd), length(wd)
        scl = size === nothing ? 1.0 : (nr == 2 && nc == 2) ? 0.83 : (nr >= 3 || nc >= 3) ? 0.66 : 1.0   # R's layout() sets cex as par(mfrow) does
        m = reshape(mat, nr, nc)               # recorded column-major
        order = collect(1:maximum(m))
        length(order) == 4 && (order = [1, 3, 4])   # xhist + yhist: plot.new() takes the empty panel 2
        for (pi, pnum) in enumerate(order)
            pi > length(panels) && break
            idx = findall(==(pnum), m)
            rows = unique(getindex.(idx, 1)); cols = unique(getindex.(idx, 2))
            ax = M.Axis(fig[minimum(rows):maximum(rows), minimum(cols):maximum(cols)]; xgridvisible=false, ygridvisible=false)
            _plot_panel!(M, ax, panels[pi]; sc=scl)
        end
        for (j, w) in enumerate(wd); M.colsize!(fig.layout, j, M.Relative(w / sum(wd))); end
        for (j, h) in enumerate(hd); M.rowsize!(fig.layout, j, M.Relative(h / sum(hd))); end
    else
        nr, nc = mfrow === nothing ? _plot_n2mfrow(length(panels)) : mfrow
        # R's par(mfrow): text and symbols shrink by 0.83 in a 2 x 2 grid and by 0.66 with three or more rows or columns.
        # A given canvas is R's device, so the same factor applies; a canvas grown here (size === nothing) needs none.
        sc = size === nothing ? 1.0 : (nr == 2 && nc == 2) ? 0.83 : (nr >= 3 || nc >= 3) ? 0.66 : 1.0
        for (pi, tr) in enumerate(panels)
            ax = M.Axis(fig[(pi - 1) ÷ nc + 1, (pi - 1) % nc + 1]; xgridvisible=false, ygridvisible=false)
            _plot_panel!(M, ax, tr; sc=sc)
        end
    end
    fig
end

# number of decimals R shows for a tick value (none for whole numbers)
_plot_ndec(v) = (r = round(v; digits=6); isinteger(r) ? 0 : length(last(split(string(r), "."))))

trace_has_layout(trace) = any(c -> c.fn == "layout" && length(_plot_num(get(c.args, "mat", 1.0))) > 1, trace)

function _plot_panel!(M, ax, trace; sc=1.0)
    fs = _PLOT_FS * sc                 # text size of this panel (R's cex of the multi-panel layout)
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
    cexv(v) = (x = _plot_num(v); isempty(x) || isnan(x[1]) ? 1.0 : x[1])
    axcex = Dict(1 => 1.0, 2 => 1.0); labcex = Dict(1 => 1.0, 2 => 1.0, 3 => 1.0)   # R's cex.axis, cex.lab / mtext cex, cex.main
    for c in trace
        a = c.args
        if c.fn == "plot"
            usr = c.usr
            haskey(a, "cex.axis") && (axcex[1] = axcex[2] = cexv(a["cex.axis"]))
            haskey(a, "cex.lab") && (labcex[1] = labcex[2] = cexv(a["cex.lab"]))
            haskey(a, "cex.main") && (labcex[3] = cexv(a["cex.main"]))
            logax = string(get(a, "log", ""))
            xaxt = get(a, "xaxt", ""); yaxt = get(a, "yaxt", ""); bty = get(a, "bty", "o")
            haskey(a, "main") && (m = _plot_label(M, a["main"]); isempty(m) || (main = m))
            haskey(a, "xlab") && (xlab = _plot_label(M, a["xlab"]))
            haskey(a, "ylab") && (ylab = _plot_label(M, a["ylab"]))
        elseif c.fn == "qqnorm"
            y = _plot_num(a["y"]); x = _plot_qqx(y)
            ux = extrema(x); uy = extrema(y)
            usr = [ux[1] - 0.04 * (ux[2] - ux[1]), ux[2] + 0.04 * (ux[2] - ux[1]),
                   uy[1] - 0.04 * (uy[2] - uy[1]), uy[2] + 0.04 * (uy[2] - uy[1])]
            # R: xlim / ylim passed on to qqnorm() set the plot region (extended by 4 percent on each side)
            if haskey(a, "xlim"); lx = _plot_num(a["xlim"]); usr[1] = lx[1] - 0.04 * (lx[2] - lx[1]); usr[2] = lx[2] + 0.04 * (lx[2] - lx[1]); end
            if haskey(a, "ylim"); ly = _plot_num(a["ylim"]); usr[3] = ly[1] - 0.04 * (ly[2] - ly[1]); usr[4] = ly[2] + 0.04 * (ly[2] - ly[1]); end
            xlab = haskey(a, "xlab") ? _plot_label(M, a["xlab"]) : "Theoretical Quantiles"
            ylab = haskey(a, "ylab") ? _plot_label(M, a["ylab"]) : "Sample Quantiles"; bty = get(a, "bty", "o")
            main = haskey(a, "main") ? _plot_label(M, a["main"]) : "Normal Q-Q Plot"      # R's qqnorm default
        elseif c.fn == "axis"
            side = Int(a["side"])
            side in (1, 2) && haskey(a, "cex.axis") && (axcex[side] = cexv(a["cex.axis"]))
            if side in (1, 2) && haskey(a, "at")
                has_axis_call[side] = true
                at = _plot_num(a["at"])
                lab = haskey(a, "labels") ? (a["labels"] isa AbstractVector ? _plot_str(a["labels"]) : fill(_plot_isna(a["labels"]) ? "" : string(a["labels"]), length(at))) :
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
                haskey(a, k) && a[k] isa AbstractVector && (v = filter(!isnan, _plot_num(a[k])); isempty(v) || (xext = max(xext, maximum(v))))
            end
            c.fn == "text" && (has_text = true)
        elseif c.fn == "mtext"
            side = Int(get(a, "side", 3))
            t = _plot_label(M, get(a, "text", ""))
            side in (1, 2, 3) && haskey(a, "cex") && (labcex[side] = cexv(a["cex"]))
            side == 2 && (ylab = t); side == 1 && (xlab = t); side == 3 && (main = t)
        elseif c.fn == "title"
            haskey(a, "main") && (main = _plot_label(M, a["main"]))
            haskey(a, "xlab") && (xlab = _plot_label(M, a["xlab"]))
            haskey(a, "ylab") && (ylab = _plot_label(M, a["ylab"]))
        end
    end
    usr === nothing && (usr = [0.0, 1.0, 0.0, 1.0])
    ax.xlabel = xlab; ax.ylabel = ylab; ax.title = main
    # R's text sizes: 12 pt at cex = 1 for the labels and tick labels (Makie's defaults are larger)
    ax.xticklabelsize = fs * axcex[1]; ax.yticklabelsize = fs * axcex[2]
    ax.xlabelsize = fs * labcex[1]; ax.ylabelsize = fs * labcex[2]; ax.titlesize = 1.2 * fs * labcex[3]
    if bty == "n" && !occursin("x", logax) && xext > usr[2] && (xaxt != "n" || has_text)   # a panel with no x axis and no text (gosh marginal histogram) keeps its xlim, so it lines up with the scatter below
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
        dec = maximum(_plot_ndec(v) for v in tk)      # R: common number of decimals
        ax.xticks = (tk, [dec == 0 ? string(Int(round(v))) : string(round(v; digits=dec)) |> t -> (d = length(last(split(t, "."))); d < dec ? t * "0"^(dec - d) : t) for v in tk])
        M.lines!(ax, [first(tk), last(tk)], fill(usr[3], 2); color=:black, linewidth=1)
    else
        default_axis[1] && (ax.bottomspinevisible = true)
    end
    default_axis[2] && (ax.leftspinevisible = true)
    # axis() with `at` and no box (bty = "n", as in forest plots): R draws the axis line from the first to the last tick
    if bty == "n"
        for side in (1, 2)
            (has_axis_call[side] && length(ticks[side]) > 1) || continue
            tv = extrema(first.(ticks[side]))
            side == 1 ? M.lines!(ax, [tv[1], tv[2]], fill(usr[3], 2); color=:black, linewidth=1) :
                        M.lines!(ax, fill(usr[1], 2), [tv[1], tv[2]]; color=:black, linewidth=1)
        end
    end
    for (side, n) in ((1, xaxt), (2, yaxt))
        if (default_axis[side] || n != "n") && !has_axis_call[side]
            # default axis: R's pretty() ticks (GEPretty), not Makie's automatic ones
            lg = side == 1 ? occursin("x", logax) : occursin("y", logax)
            lo, hi = side == 1 ? (usr[1], usr[2]) : (usr[3], usr[4])
            if lg
                if side == 2 && 10.0^hi / 10.0^lo < 10      # less than a decade: pretty ticks, one common number of decimals
                    tk = _axticks(10.0^lo, 10.0^hi)
                    dec = maximum(_plot_ndec(v) for v in tk)
                    ax.yticks = tk                    # log axis: tick values only; labels through the formatter
                    ax.ytickformat = vs -> [string(round(v; digits=dec)) |> t -> (d = length(last(split(t, "."))); d < dec ? t * "0"^(dec - d) : t) for v in vs]
                end
            elseif !(side == 1 && usr0 !== nothing)
                tk = _axticks(lo, hi)
                dec = maximum(_plot_ndec(v) for v in tk)      # R: common number of decimals
                labs = [dec == 0 ? string(Int(round(v))) : string(round(v; digits=dec)) |> t -> (d = length(last(split(t, "."))); d < dec ? t * "0"^(dec - d) : t) for v in tk]
                side == 1 ? (ax.xticks = (tk, labs)) : (ax.yticks = (tk, labs))
            end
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
                yv = _plot_num(a["y"]); xv = _plot_qqx(yv)
                continue     # qqnorm only sets up the plot region; the points are drawn by the later points() call
            end
            x = _plot_num(a["x"]); y = _plot_num(a["y"]); n = length(x)
            pch = _plot_rep(get(a, "pch", 1), n); col = _plot_rep(get(a, "col", "black"), n); bg = _plot_rep(get(a, "bg", missing), n)
            cex = _plot_num(_plot_rep(get(a, "cex", 1.0), n))
            ptype = string(get(a, "type", "p"))
            if ptype in ("l", "o", "b", "c")      # R: type "o"/"b"/"l" join the points with a line (drawn under the markers)
                ls = _plot_linestyle(get(a, "lty", "solid"))
                ls === nothing || M.lines!(ax, x, y; color=_plot_color(M, col[1]), linestyle=ls,
                                           linewidth=0.75 * _PLOT_PT * first(_plot_num(get(a, "lwd", 1.0))))
                ptype in ("l", "c") && continue
            end
            for i in 1:n
                (isnan(x[i]) || isnan(y[i])) && continue
                mk, fill = _plot_pch(pch[i])
                fill == :none && continue
                colr = _plot_color(M, col[i]); bgr = _plot_color(M, bg[i])
                ms = (mk == :rect ? 11 : 9) * _PLOT_PT * sc * cex[i]
                if fill == :bg
                    M.scatter!(ax, [x[i]], [y[i]]; marker=mk, markersize=ms, color=bgr, strokecolor=colr, strokewidth=1)
                elseif fill == :col
                    M.scatter!(ax, [x[i]], [y[i]]; marker=mk, markersize=ms, color=colr, strokewidth=0)
                else
                    M.scatter!(ax, [x[i]], [y[i]]; marker=mk, markersize=ms, color=M.RGBAf(0, 0, 0, 0), strokecolor=colr, strokewidth=1)
                end
            end
        elseif fn == "lines" && get(a, "x", nothing) isa AbstractDict && haskey(a["x"], "breaks")
            # R's lines() of a histogram object (lines.histogram -> plot.histogram(add = TRUE)): one bar per bin
            h = a["x"]; br = _plot_num(h["breaks"])
            ht = _plot_num(get(a, "freq", false) === true ? h["counts"] : h["density"])
            bars = [M.Rect2f(br[i], 0, br[i + 1] - br[i], ht[i]) for i in eachindex(ht) if isfinite(ht[i])]
            bcol = get(a, "border", "black")
            M.poly!(ax, bars; color=_plot_color(M, get(a, "col", missing)), strokecolor=_plot_color(M, bcol),
                    strokewidth=_plot_isna(bcol) ? 0 : 0.75 * _PLOT_PT)
        elseif fn == "lines"
            ls = _plot_linestyle(get(a, "lty", "solid")); ls === nothing && continue
            M.lines!(ax, _plot_num(a["x"]), _plot_num(a["y"]); color=_plot_color(M, get(a, "col", "black")),
                     linestyle=ls, linewidth=0.75 * _PLOT_PT * first(_plot_num(get(a, "lwd", 1.0))))
        elseif fn == "segments"
            ls = _plot_linestyle(get(a, "lty", "solid")); ls === nothing && continue
            x0 = _plot_num(a["x0"]); y0 = _plot_num(a["y0"]); x1 = _plot_num(a["x1"]); y1 = _plot_num(a["y1"])
            n = max(length(x0), length(y0), length(x1), length(y1))
            pts = M.Point2f[]
            for i in 1:n
                push!(pts, M.Point2f(x0[mod1(i, end)], y0[mod1(i, end)])); push!(pts, M.Point2f(x1[mod1(i, end)], y1[mod1(i, end)]))
            end
            scol = get(a, "col", "black")
            scol = scol isa AbstractVector ? (isempty(scol) ? "black" : [_plot_color(M, scol[mod1(i, end)]) for i in 1:n for _ in 1:2]) : _plot_color(M, scol)   # per-segment colours
            scol isa AbstractVector && (scol = identity.(scol))
            M.linesegments!(ax, pts; color=scol, linestyle=ls,
                            linewidth=0.75 * _PLOT_PT * first(_plot_num(get(a, "lwd", 1.0))))
        elseif fn == "polygon"
            x = _plot_num(a["x"]); y = _plot_num(a["y"]); ok = .!(isnan.(x) .| isnan.(y))
            any(ok) || continue
            border = get(a, "border", missing); pcol = get(a, "col", missing)
            pcol isa AbstractVector && (pcol = isempty(pcol) ? missing : first(pcol))   # vector col: first element (rendering only)
            border isa AbstractVector && (border = isempty(border) ? missing : first(border))
            M.poly!(ax, M.Point2f.(x[ok], y[ok]); color=_plot_color(M, pcol),
                    strokewidth=_plot_isna(border) ? 0 : 1, strokecolor=_plot_color(M, border))
        elseif fn == "abline"
            col = _plot_color(M, get(a, "col", "black")); ls = _plot_linestyle(get(a, "lty", "solid")); ls === nothing && continue
            lw = 0.75 * _PLOT_PT * first(_plot_num(get(a, "lwd", 1.0)))
            if haskey(a, "h")
                for h in _plot_num(a["h"]); isnan(h) || M.hlines!(ax, [h]; color=col, linestyle=ls, linewidth=lw); end
            end
            if haskey(a, "v")
                for v in _plot_num(a["v"]); isnan(v) || M.vlines!(ax, [v]; color=col, linestyle=ls, linewidth=lw); end
            end
            if haskey(a, "a") || haskey(a, "b")
                M.ablines!(ax, first(_plot_num(get(a, "a", 0.0))), first(_plot_num(get(a, "b", 1.0))); color=col, linestyle=ls, linewidth=lw)
            end
        elseif fn == "text"
            x = _plot_num(a["x"]); y = _plot_num(a["y"]); lab = _plot_textlab(a["labels"]); n = max(length(x), length(y), length(lab))
            x = _plot_rep(x, n); y = _plot_rep(y, n)
            pos = _plot_num(_plot_rep(get(a, "pos", NaN), n)); cex = first(_plot_num(get(a, "cex", 1.0)))
            off = first(_plot_num(get(a, "offset", 0.5))) * 6 * _PLOT_PT * sc
            tcol = _plot_rep(get(a, "col", "black"), n)
            for i in 1:n
                (isnan(x[i]) || isnan(y[i])) && continue
                p = isnan(pos[i]) ? 0 : Int(pos[i])
                al, of = p == 1 ? ((:center, :top), (0, -off)) : p == 2 ? ((:right, :center), (-off, 0)) :
                         p == 3 ? ((:center, :bottom), (0, off)) : p == 4 ? ((:left, :center), (off, 0)) : ((:center, :center), (0, 0))
                M.text!(ax, x[i], y[i]; text=lab[mod1(i, length(lab))], align=al, offset=of, fontsize=fs * cex, font=_plot_font(a),
                        color=_plot_color(M, tcol[i]))
            end
        elseif fn == "rug"      # R: rug(x) on side 1, ticksize 0.03, lwd 0.5
            rx = filter(!isnan, _plot_num(a["x"])); yr = usr[4] - usr[3]
            M.linesegments!(ax, [M.Point2f(v, yy) for v in rx for yy in (usr[3], usr[3] + 0.03 * yr)];
                            color=_plot_color(M, get(a, "col", "black")), linewidth=0.5 * 0.75 * _PLOT_PT)
        elseif fn == "grid"
            gc = _plot_color(M, get(a, "col", "lightgray"))
            xt = has_axis_call[1] ? [t[1] for t in ticks[1]] : Float64[]
            yt = has_axis_call[2] ? [t[1] for t in ticks[2]] : Float64[]
            isempty(xt) && (xt = _axticks(usr[1], usr[2])); isempty(yt) && (yt = _axticks(usr[3], usr[4]))
            M.vlines!(ax, xt; color=gc, linestyle=:dot, linewidth=0.75); M.hlines!(ax, yt; color=gc, linestyle=:dot, linewidth=0.75)
        elseif fn == "rect"
            xl = _plot_num(a["xleft"]); yb = _plot_num(a["ybottom"]); xr = _plot_num(a["xright"]); yt = _plot_num(a["ytop"])
            nr = maximum(length, (xl, yb, xr, yt))
            if nr == 1
                M.poly!(ax, [M.Point2f(xl[1], yb[1]), M.Point2f(xr[1], yb[1]), M.Point2f(xr[1], yt[1]), M.Point2f(xl[1], yt[1])];
                        color=_plot_color(M, get(a, "col", missing)), strokewidth=_plot_isna(get(a, "border", "black")) ? 0 : 1)
            else
                cv = _plot_rep(get(a, "col", missing), nr)
                rects = [M.Rect2f(min(xl[mod1(i, end)], xr[mod1(i, end)]), min(yb[mod1(i, end)], yt[mod1(i, end)]),
                                  abs(xr[mod1(i, end)] - xl[mod1(i, end)]), abs(yt[mod1(i, end)] - yb[mod1(i, end)])) for i in 1:nr]
                M.poly!(ax, rects; color=[_plot_color(M, c) for c in cv], strokewidth=0)
            end
        elseif fn == "arrows"
            M.arrows!(ax, [first(_plot_num(a["x0"]))], [first(_plot_num(a["y0"]))],
                      [first(_plot_num(a["x1"])) - first(_plot_num(a["x0"]))], [first(_plot_num(a["y1"])) - first(_plot_num(a["y0"]))])
        elseif fn == "legend"
            labs = _plot_str(haskey(a, "legend_plain") ? a["legend_plain"] : a["legend"]); n = length(labs)
            haskey(a, "legend_plain") && (labs = [replace(l, "<=" => "≤", ">=" => "≥") for l in labs])   # the plain text of R's plotmath legend
            tcol = _plot_rep(get(a, "text.col", "black"), n)
            ptbg = _plot_rep(get(a, "pt.bg", missing), n)
            if all(t -> t == "transparent", tcol)
                shade_bg = ptbg          # R draws the shaded keys with an invisible-text legend, then the real legend
                continue
            end
            pch = _plot_rep(get(a, "pch", missing), n); lty = _plot_rep(get(a, "lty", missing), n); col = _plot_rep(get(a, "col", "black"), n)
            elems = Any[]
            for i in 1:n
                if !_plot_isna(pch[i])
                    mk, fl = _plot_pch(pch[i])
                    cc = fl == :bg ? _plot_color(M, ptbg[i]) : _plot_color(M, col[i])
                    push!(elems, M.MarkerElement(marker=mk, color=cc, strokecolor=_plot_color(M, col[i]), markersize=10 * _PLOT_PT * sc,
                                                 strokewidth=fl == :col ? 0 : 1))     # R outlines open and filled-with-bg keys
                elseif !_plot_isna(lty[i]) && lty[i] != "blank"
                    push!(elems, M.LineElement(color=_plot_color(M, col[i]), linestyle=_plot_linestyle(lty[i])))
                elseif shade_bg !== nothing && i <= length(shade_bg) && !_plot_isna(shade_bg[i])
                    push!(elems, M.PolyElement(color=_plot_color(M, shade_bg[i]), strokecolor=:black, strokewidth=1))   # R outlines each key box
                else
                    push!(elems, M.LineElement(color=_plot_color(M, col[i])))
                end
            end
            xp = get(a, "x", "topright")
            pos = xp == "topleft" ? :lt : xp == "bottomright" ? :rb : xp == "bottomleft" ? :lb : :rt
            M.axislegend(ax, elems, labs; position=pos, labelsize=fs)
        end
    end
    nothing
end

# labels may be R expressions (deparsed strings): `expression(...)`, or a bare deparsed call such as
# `"Profile Plot for" ~ sigma[2]^2` (R's bquote() labels of profile() for models with several components).
# Simple expressions (text, Greek letters, digit or i/j/k/n indices, digit powers) are written as Unicode text in the
# plot's own sans-serif font, as R does; expressions with stacked fractions, roots or accents are typeset as LaTeX
# through Makie's MathTeXEngine. If the conversion fails the Unicode text from `_plot_plotmath` is used.
function _plot_label(M, v)
    v isa AbstractVector && return isempty(v) ? "" : _plot_label(M, first(v))
    _plot_isna(v) && return ""
    t = string(v)
    t = replace(t, r", \.\.\.\)$" => ")")      # the recorded call keeps R's empty `...` of expression(x, ...)
    body = startswith(t, "expression(") && endswith(t, ")") ? t[length("expression(")+1:end-1] :
           _plot_is_bare_plotmath(t) ? t : nothing
    if body !== nothing
        try
            tex = _plot_tex(body)
            u = _plot_tex_unicode(tex)
            return u === nothing ? M.Makie.latexstring(tex) : u
        catch
        end
    end
    _plot_plotmath(t)
end

# a deparsed plotmath call that is not wrapped in expression(): quoted text joined to symbols by `~` (space) or `*`
_plot_is_bare_plotmath(t) = occursin('"', t) && occursin(r"\"\s*[~*]|[~*]\s*\"", t)

const _PLOT_GREEK_U = Dict("tau" => "τ", "mu" => "μ", "theta" => "θ", "chi" => "χ", "alpha" => "α", "beta" => "β", "sigma" => "σ",
                           "rho" => "ρ", "delta" => "δ", "gamma" => "γ", "lambda" => "λ", "omega" => "ω", "phi" => "φ")

# LaTeX from `_plot_tex` -> plain Unicode text, or `nothing` when it needs real typesetting (fractions, roots, accents,
# or an index / power that has no Unicode sub- or superscript)
function _plot_tex_unicode(tex::AbstractString)
    occursin(r"\\(frac|sqrt|hat|bar|tilde)", tex) && return nothing
    s = replace(tex, r"\\mathrm\{([^{}]*)\}" => s"\1")
    s = replace(s, "\\ " => " ", "\\," => "", "~" => " ")             # R plotmath: `~` is a space, paste() and `*` join directly
    for (g, u) in _PLOT_GREEK_U
        s = replace(s, Regex("\\\\" * g * "\\b ?") => u)
    end
    ok = true
    s = replace(s, r"_\{([^{}]*)\}" => m -> (i = m[3:end-1]; all(ch -> haskey(_PLOT_SUB, ch), i) ? String([_PLOT_SUB[ch] for ch in i]) : (ok = false; m)))
    s = replace(s, r"\^\{([^{}]*)\}" => m -> (i = m[3:end-1]; all(ch -> haskey(_PLOT_SUP, ch), i) ? String([_PLOT_SUP[ch] for ch in i]) : (ok = false; m)))
    (ok && !occursin(r"[\\{}]", s)) || return nothing
    String(strip(replace(s, r"\s+" => " ")))
end

const _PLOT_GREEK = ("tau", "mu", "theta", "chi", "alpha", "beta", "sigma", "rho", "delta", "gamma", "lambda", "omega", "phi")

# index of the parenthesis closing the one at position i of s
function _plot_close(s, i)
    d = 0
    for j in i:lastindex(s)
        s[j] == '(' && (d += 1)
        s[j] == ')' && (d -= 1)
        d == 0 && return j
    end
    error("unbalanced parentheses in plotmath: $s")
end

# split at top-level commas
function _plot_args(s)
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
function _plot_tex(s::AbstractString)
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
                k = _plot_close(s, j); a = _plot_args(s[nextind(s, j):prevind(s, k)])
                if w == "frac" && length(a) == 2
                    print(o, "\\frac{", _plot_tex(a[1]), "}{", _plot_tex(a[2]), "}")
                elseif w == "sqrt"
                    print(o, "\\sqrt{", _plot_tex(a[1]), "}")
                elseif w in ("hat", "bar", "tilde")
                    print(o, "\\", w, "{", _plot_tex(a[1]), "}")
                elseif w == "paste"
                    print(o, join(_plot_tex.(a), "\\,"))
                else
                    print(o, w, "(", _plot_tex(s[nextind(s, j):prevind(s, k)]), ")")
                end
                i = nextind(s, k); continue
            end
            print(o, w in _PLOT_GREEK ? "\\" * w * " " : w)
            i = j
        elseif c == '"'
            j = findnext('"', s, nextind(s, i)); j === nothing && error("unterminated string")
            print(o, "\\mathrm{", replace(s[nextind(s, i):prevind(s, j)], " " => "\\ "), "}")
            i = nextind(s, j)
        elseif c == '['
            j = findnext(']', s, i); j === nothing && error("unterminated subscript")
            print(o, "_{", _plot_tex(s[nextind(s, i):prevind(s, j)]), "}")
            i = nextind(s, j)
        elseif c == '^'
            i = nextind(s, i)
            if i <= n && s[i] == '('
                k = _plot_close(s, i); print(o, "^{", _plot_tex(s[nextind(s, i):prevind(s, k)]), "}"); i = nextind(s, k)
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

const _PLOT_SUB = Dict('0' => '₀', '1' => '₁', '2' => '₂', '3' => '₃', '4' => '₄', '5' => '₅', '6' => '₆', '7' => '₇', '8' => '₈', '9' => '₉',
                     'i' => 'ᵢ', 'j' => 'ⱼ', 'k' => 'ₖ', 'n' => 'ₙ')
const _PLOT_SUP = Dict('0' => '⁰', '1' => '¹', '2' => '²', '3' => '³', '4' => '⁴', '5' => '⁵', '6' => '⁶', '7' => '⁷', '8' => '⁸', '9' => '⁹')
_plot_script(t, tbl, pre) = all(ch -> haskey(tbl, ch), t) ? String([tbl[ch] for ch in t]) : pre * "(" * t * ")"

# Best-effort text for R plotmath labels (deparsed `expression(...)` strings): Greek letters, sub/superscripts, frac, sqrt, paste.
function _plot_plotmath(t::AbstractString)
    startswith(t, "expression(") && endswith(t, ")") || return t
    t = t[length("expression(")+1:end-1]
    t = replace(t, r"paste\(\s*\"([^\"]*)\"\s*,\s*\((.*)\)\s*\)" => s"\1\2")     # paste("text", (expr))
    for (g, u) in ("tau" => "τ", "mu" => "μ", "theta" => "θ", "chi" => "χ", "alpha" => "α", "beta" => "β", "sigma" => "σ", "rho" => "ρ")
        t = replace(t, Regex("\\b" * g * "\\b") => u)
    end
    t = replace(t, r"frac\(([^,()]*(?:\([^()]*\))?[^,()]*),\s*(.*)\)$" => s"\1 / (\2)")
    t = replace(t, r"sqrt\(" => "√(")
    t = replace(t, r"\[([^\]]+)\]" => m -> _plot_script(m[2:end-1], _PLOT_SUB, "_"))
    t = replace(t, r"\^(\d+)" => m -> _plot_script(m[2:end], _PLOT_SUP, "^"))
    t = replace(t, "==" => "=")
    replace(t, r"\s+" => " ")
end
