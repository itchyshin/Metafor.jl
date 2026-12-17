# JP lane (17 Dec 2026): the port's radial() trace for the CM.EL fit gEL against R's radial.rma trace under three R Hessian settings.
# Uses the lane's compare.jl (read-only, tolerance kind B: rtol 1e-6, atol 1e-8). Run: julia --project=<env-scratch copy> radial-gEL-compare.jl <src/Metafor.jl>
using JSON, Logging, Printf
include(ARGS[1]); using .Metafor; const MP = Metafor
const LANE = "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/julia-merge-c-16dec/rerun/lanes/plotdata"
include(joinpath(LANE, "compare.jl"))
O = JSON.parsefile(joinpath(LANE, "oracle-jl-w2-plot-data-thin.json")); B = O["data"]["bcg"]
col(v) = Float64[x for x in v]
TB = (ai=col(B["ai"]), bi=col(B["bi"]), ci=col(B["ci"]), di=col(B["di"]))
x = with_logger(NullLogger()) do; MP.rma_glmm(; measure="OR", TB..., model="CM.EL", slab=B["slab"]) end
@printf("port: beta %.15g se %.12g tau2 %.15g ci %.12g %.12g\n", x.beta[1], x.se[1], x.tau2, x.ci_lb[1], x.ci_ub[1])
res = MP.radial(x; draw=false)
R = JSON.parsefile(joinpath(@__DIR__, "radial-gEL-settings.json"))
println("case\tpass\tmax_rel_gap\tmax_abs_gap\tfirst issue")
for c in R["cases"]
    issues = String[]; T = Tally()
    compare_trace(rtrace(c), res.trace, TOL_B, issues, T); compare_ret(get(c, "ret", nothing), res, TOL_B, issues, T)
    @printf("%s\t%s\t%.3g\t%.3g\t%s\n", c["id"], isempty(issues) ? "match" : "differs", T.rel, T.abs, isempty(issues) ? "" : first(issues[1], 200))
end
