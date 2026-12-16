# lane JD: the port's selmodel Hessian under the same settings (same models and data as hess-settings.R)
include("/private/tmp/claude-503/s/432053107523/scratchpad/jl-jd-1/jd/src/Metafor.jl")
using .Metafor, JSON, Logging
const MP = Metafor
b = JSON.parsefile("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-fits-j24/oracle-jl-fits.json")["datasets"]
fl(v) = Float64[x === nothing ? NaN : Float64(x) for x in v]
bc = (yi = fl(b["bcg"]["yi"]), vi = fl(b["bcg"]["vi"]), ablat = fl(b["bcg"]["ablat"]))
O2 = JSON.parsefile("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-argsweep-r4-j23/oracle-jl-argsweep.json")["data"]
rr = (yi = Float64.(O2["yi"]["data"]), vi = Float64.(O2["vi"]["data"]))
O3 = JSON.parsefile("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-matreg-selconfint-r2-12dec/objects/oracle-jl-w2-summary-sel-matreg-objects.json")["data"]
hk = (yi = fl(O3["hack"]["yi"]), vi = fl(O3["hack"]["vi"])); ex = (yi = fl(O3["ex14"]["yi"]), vi = fl(O3["ex14"]["vi"])); k3 = (yi = fl(O3["k3"]["yi"]), vi = fl(O3["k3"]["vi"]))
sm = (yi = [0.31, 0.12, 0.55, 0.42, 0.08, 0.66, 0.27, 0.49], vi = [0.05, 0.08, 0.04, 0.06, 0.09, 0.03, 0.07, 0.05])
CASES = Tuple[
 ("S_beta_small", () -> MP.rma_uni(sm.yi, sm.vi; method="REML"), (type="beta",)),
 ("S_step_fe", () -> MP.rma_uni(bc.yi, bc.vi; method="FE"), (type="stepfun", steps=0.05)),
 ("S_step3", () -> MP.rma_uni(bc.yi, bc.vi; method="REML"), (type="stepfun", steps=[0.025, 0.5, 1.0])),
 ("S_step_mods", () -> MP.rma_uni(bc.yi, bc.vi; mods=reshape(bc.ablat, :, 1), method="REML"), (type="stepfun", steps=0.05)),
 ("S_negexp", () -> MP.rma_uni(hk.yi, hk.vi; method="REML"), (type="negexp",)),
 ("S_hn_less", () -> MP.rma_uni(hk.yi, hk.vi; method="REML"), (type="halfnorm", alternative="less")),
 ("S_step4", () -> MP.rma_uni(hk.yi, hk.vi; method="REML"), (type="stepfun", steps=[0.025, 0.10, 0.50, 1.0])),
 ("S_ex14_hn", () -> MP.rma_uni(ex.yi, ex.vi; method="REML"), (type="halfnorm",)),
 ("S_k3_hn", () -> MP.rma_uni(k3.yi, k3.vi; method="REML"), (type="halfnorm",)),
 ("prec", () -> MP.rma_uni(rr.yi, rr.vi; method="ML"), (type="negexp", prec="sei")),
]
SET = Pair{String,Any}["r4" => (hessianCtrl=(r=4,),), "r6" => nothing, "r8" => (hessianCtrl=(r=8,),), "r10" => (hessianCtrl=(r=10,),), "r12" => (hessianCtrl=(r=12,),), "r16" => (hessianCtrl=(r=16,),), "calculus" => (hesspack="calculus",)]
out = Dict{String,Any}()
for (cn, mk, a) in CASES
    base = mk()
    for (sn, ctl) in SET
        r = try
            s = with_logger(NullLogger()) do
                ctl === nothing ? MP.selmodel(base; a...) : MP.selmodel(base; a..., control=ctl)
            end
            Dict("beta" => collect(Float64, vec(s.beta)), "se" => collect(Float64, vec([s.se;])), "delta" => collect(Float64, vec(s.delta)), "se.delta" => collect(Float64, vec(s.se_delta)), "tau2" => s.tau2, "se.tau2" => s.se_tau2, "vb" => collect(Float64, vec(s.vb)))
        catch e
            Dict("error" => first(sprint(showerror, e), 200))
        end
        out[cn * "|" * sn] = r
    end
end
open("hess-port.json", "w") do io; write(io, JSON.json(out; allownan=true)); end
println("done ", length(out))
