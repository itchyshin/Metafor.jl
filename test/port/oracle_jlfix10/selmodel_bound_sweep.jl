push!(LOAD_PATH, "$(joinpath(@__DIR__, ".."))")
using JSON, Logging, Printf
include(joinpath(@__DIR__, "..", "..", "..", "src", "Metafor.jl")); using .Metafor
J = JSON.parsefile(joinpath(@__DIR__, "selmodel_bound_sweep.json"))
f(v) = v === nothing ? NaN : Float64(v)
rel(a, b) = abs(a - b) / max(abs(b), 1e-300)
open(joinpath(@__DIR__, "selmodel_bound_sweep.txt"), "w") do io
for r in J["res"]
    r["ok"] || (println(io, r["data"], " ", r["sign"], " ", r["type"], " R-ERROR"); continue)
    d = J["data"][r["data"]]; y = r["sign"] .* Float64.(d["yi"]); v = Float64.(d["vi"])
    s = try with_logger(() -> selmodel(rma(y, v; method="ML"); type=r["type"]), NullLogger()) catch e; e end
    if s isa Exception
        println(io, r["data"], " ", r["sign"], " ", r["type"], " JL-ERROR ", sprint(showerror, s)[1:min(end, 80)]); continue
    end
    est = maximum(rel.([s.beta[1], s.tau2, s.delta[1]], [f(r["beta"]), f(r["tau2"]), f(r["delta"])]) .* ([f(r["tau2"]), f(r["delta"])] .|> x -> 1.0)[1])
    est = maximum([rel(s.beta[1], f(r["beta"])), f(r["tau2"]) > 1e-8 ? rel(s.tau2, f(r["tau2"])) : abs(s.tau2 - f(r["tau2"])), rel(s.delta[1], f(r["delta"]))])
    se = [rel(s.se[1], f(r["se"])), rel(s.se_tau2, f(r["se.tau2"])), rel(s.se_delta[1], f(r["se.delta"]))]
    @printf(io, "%s %d %s delta=%.3g est=%.2g ll=%.2g se_b=%.3g se_t=%.3g se_d=%.3g (R se_d %.5g JL %.5g)\n", r["data"], r["sign"], r["type"],
            f(r["delta"]), est, rel(logLik(s), f(r["ll"])), se..., f(r["se.delta"]), s.se_delta[1])
end
end
