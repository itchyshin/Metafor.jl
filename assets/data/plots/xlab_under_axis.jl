# render_trace() hands the title to Makie's Axis, which centres it on the whole panel (the full xlim), so in a
# forest plot it lands under the text columns. Here the Axis title is kept for spacing but made transparent,
# and the same text is written in the figure at the centre of the first and last tick of the side-1 axis.
# Usage: include(joinpath(@__DIR__, "xlab_under_axis.jl")); save_xlab(trace, "img/jl/<id>-jl.png", (900, 700); cex=0.75)
using Metafor
using Metafor: render_trace, TraceCall, _load_makie

# `cex`, when given, scales the tick labels and the title as forest() does (cex.axis and cex.lab default to cex);
# render_trace() draws them at 12 pt (Metafor._PLOT_FS canvas units) whatever the cex of the plot.
function save_xlab(trace::AbstractVector{TraceCall}, file, size; cex=nothing)
    M = _load_makie()                                     # CairoMakie is loaded on demand, so call the rest in the newest world
    fig = render_trace(trace; size=size)
    Base.invokelatest(_xlab_draw_save, M, fig, trace, file, cex)
end

function _xlab_draw_save(M, fig, trace, file, cex)
    ax = first(c for c in fig.content if c isa M.Axis)
    if cex !== nothing
        ax.xticklabelsize = Metafor._PLOT_FS * cex; ax.xlabelsize = Metafor._PLOT_FS * cex   # render_trace's 12 pt
    end
    at = Float64[]
    for c in trace
        if c.fn == "axis" && Int(c.args["side"]) == 1 && haskey(c.args, "at")
            v = c.args["at"]; append!(at, Float64.(v isa AbstractVector ? v : [v]))
        end
    end
    lab = ax.xlabel[]
    if !isempty(at) && !isempty(lab)
        ax.xlabelcolor = M.RGBAf(0, 0, 0, 0)              # keep the space the title takes, hide the text
        M.Makie.update_state_before_display!(fig)         # settle the layout so the positions below are final
        vp = ax.scene.viewport[]                          # plot area in figure units
        lim = ax.finallimits[]
        xc = (minimum(at) + maximum(at)) / 2
        px = vp.origin[1] + (xc - lim.origin[1]) / lim.widths[1] * vp.widths[1]
        lt = ax.xaxis.elements[:labeltext]
        # top of the title: bottom of the tick labels (their bounding box, in figure units) minus Makie's label padding
        tb = M.Makie.boundingbox(ax.xaxis.elements[:ticklabels], :data)
        py = tb.origin[2] - ax.xlabelpadding[]
        M.text!(fig.scene, px, py; text=lab, align=lt.align[], fontsize=ax.xlabelsize[], font=lt.font[], color=:black)
    end
    M.save(String(file), fig)
    fig
end
