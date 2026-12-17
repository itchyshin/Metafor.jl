# ------------------------------------------------------------------ the draw loop
# Makie access through the module the port loaded on demand
M = Metafor._load_makie()
M === nothing && error("CairoMakie not found")
nax(fig) = Base.invokelatest(() -> count(b -> b isa M.Axis, fig.content))
results = Dict{String,Any}()
for c in O["cases"]
    id = c["id"]
    (startswith(id, "radial/") || startswith(id, "plot_infl/") || startswith(id, "labbe/")) || continue
    haskey(C, id) || continue
    rerr = get(c, "error", nothing)
    rerr !== nothing && (results[id] = Dict("record" => c["record"], "status" => "R stops (no figure to draw)", "ok" => true, "drawn" => false); continue)
    CURFILE[] = joinpath(OUTDIR, replace(id, "/" => "__") * ".png")
    isfile(CURFILE[]) && rm(CURFILE[])
    err = nothing; fig = nothing
    try fig = quiet(C[id]) catch e; err = e; end
    nplot = count(t -> t["fn"] == "plot", rtrace(c))
    if err !== nothing
        msg = first(replace(sprint(showerror, err), r"\s+" => " "), 300)
        stat = occursin("FIT FAILED", msg) ? "fit failed (R fit also failed)" : "draw failed"
        results[id] = Dict("record" => c["record"], "status" => stat, "ok" => stat != "draw failed", "drawn" => false, "error" => msg)
    else
        # the runner's helper returns the NamedTuple; its fig field is the Figure
        f = hasproperty(fig, :fig) ? fig.fig : fig
        n = f === nothing ? 0 : nax(f)
        sz = isfile(CURFILE[]) ? filesize(CURFILE[]) : 0
        results[id] = Dict("record" => c["record"], "status" => (f !== nothing && n >= 1 && sz > 0) ? "drawn" : "no figure", "ok" => (f !== nothing && n >= 1 && sz > 0),
                           "drawn" => true, "axes" => n, "r_plot_calls" => nplot, "axes_equal_r_plots" => n == nplot, "png_bytes" => sz)
    end
    r = results[id]
    @printf("%-40s %-28s axes %s / R plots %s\n", id, r["status"], get(r, "axes", "-"), get(r, "r_plot_calls", "-")); flush(stdout)
end
open(joinpath(OUTDIR, "draw-results.json"), "w") do io; JSON.print(io, results, 1); end
for rec in ("radial", "plot_infl", "labbe")
    rs = [r for (k, r) in results if startswith(k, rec * "/")]
    nd = count(r -> r["drawn"], rs)
    @printf("%-10s cases %d, R stops %d, fit failed %d, drawn %d, drawn with axes == R plot() calls %d, draw failed %d\n", rec, length(rs), count(r -> r["status"] == "R stops (no figure to draw)", rs),
            count(r -> r["status"] == "fit failed (R fit also failed)", rs), nd, count(r -> get(r, "axes_equal_r_plots", false), rs), count(r -> r["status"] == "draw failed" || r["status"] == "no figure", rs))
end
