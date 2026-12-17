# JP lane (17 Dec 2026): the port's labbe() trace for the same calls as labbe-lty-R.R, compared with the lane's compare.jl (tolerance kind A).
using JSON, Logging, Printf
include(ARGS[1]); using .Metafor; const MP = Metafor
const LANE = "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/julia-merge-c-16dec/rerun/lanes/plotdata"
include(joinpath(LANE, "compare.jl"))
O = JSON.parsefile(joinpath(LANE, "oracle-jl-w2-plot-data-thin.json")); B = O["data"]["bcg"]
col(v) = Float64[x for x in v]
TB = (ai=col(B["ai"]), bi=col(B["bi"]), ci=col(B["ci"]), di=col(B["di"]))
x = with_logger(NullLogger()) do; MP.rma_uni(; measure="RR", TB..., method="DL", slab=B["slab"]) end
R = JSON.parsefile(joinpath(@__DIR__, "labbe-lty-R.json"))
LT = Dict("lty2" => ["solid", "dashed"], "lty3" => ["dashed", "dotted", "solid"], "lty4" => ["solid", "dashed", "dotted", "dotdash"])
println("case\tstatus\tport legend text\tport legend lty\tR legend text\tR legend lty\tfirst issue")
for c in R["cases"]
    m = match(r"labbe/(lty\d)-(legend|nolegend)-ci(\d)pi(\d)", c["id"])
    res = MP.labbe(x; draw=false, ci=m[3] == "1", pi=m[4] == "1", legend=(m[2] == "legend"), lty=LT[m[1]])
    issues = String[]; T = Tally()
    compare_trace(rtrace(c), res.trace, TOL_A, issues, T)
    pl = [t for t in res.trace if t.fn == "legend"]; rl = [t for t in c["trace"] if t["fn"] == "legend"]
    f(v) = join(string.(v isa AbstractVector ? v : [v]), " | ")
    @printf("%s\t%s\t%s\t%s\t%s\t%s\t%s\n", c["id"], isempty(issues) ? "match" : "differs", isempty(pl) ? "" : f(pl[1].args["legend"]), isempty(pl) ? "" : f(pl[1].args["lty"]),
            isempty(rl) ? "" : f(rl[1]["args"]["legend"]), isempty(rl) ? "" : f(rl[1]["args"]["lty"]), isempty(issues) ? "" : first(issues[1], 160))
end
