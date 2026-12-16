# rma_glmm(model = "CM.EL"), ML: the accurate Hessian (owner ruling of 16 Dec 2026, option B). R's default numDeriv Hessian
# (r = 16) is noise-dominated and is not copied; the port's se must agree with R's own other settings where those agree with
# each other. Reference cases: R's hessianCtrl r = 4 and hesspack = "pracma" results agree to 1e-6 relative (lao, egger: 4e-8;
# dat.bcg: 3e-7). Oracle: oracle_cmel_accurate_hessian/cmel_accurate_oracle.json (live R 4.6.0 + metafor 5.3-4, scripts beside it).
# All platforms (the CM.EL Hessian does not depend on the lme4-order switch).
using Test, JSON
using Metafor
const MC = Metafor
const OC = JSON.parsefile(joinpath(@__DIR__, "oracle_cmel_accurate_hessian", "cmel_accurate_oracle.json"))
hxv(v) = [parse(Float64, s) for s in v]
qc(f) = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do; f(); end
rel(a, b) = maximum(abs.(a .- b) ./ abs.(b))

@testset "CM.EL ML: accurate Hessian against R's own non-default settings" begin
    for n in ("lao", "egger")
        D = OC["data"][n]; c = OC["cases"][n]
        fit = qc(() -> MC.rma_glmm(; measure="OR", ai=Float64.(D["ai"]), n1i=Float64.(D["n1i"]), ci=Float64.(D["ci"]),
                                   n2i=Float64.(D["n2i"]), model="CM.EL"))
        @testset "$n" begin
            @test rel(fit.se, hxv(c["pracma_se"])) <= 1e-6
            @test rel(fit.se, hxv(c["r4_se"])) <= 1e-6
        end
    end
    bcg = MC.load_dataset("dat.bcg"); c = OC["cases"]["bcg"]
    fit = qc(() -> MC.rma_glmm(; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, measure="OR", model="CM.EL"))
    @testset "bcg" begin
        @test rel(fit.se, hxv(c["pracma_se"])) <= 1e-6
        @test rel(fit.se, hxv(c["r4_se"])) <= 1e-6
        @test rel([fit.se_tau2], hxv(c["pracma_se_tau2"])) <= 1e-6
    end
end
