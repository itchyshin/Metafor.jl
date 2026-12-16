# rma_glmm()'s glmer() fits in lme4's own order of arithmetic (default on macOS arm64 when R's libRlapack is found;
# METAFOR_GLMM_VECLIB=0/1, Metafor.glmm_rorder!), bit for bit against R 4.6.0 + metafor 5.3-4 + lme4 2.0-1 on macOS
# arm64. The bitwise cases are skipped everywhere else. Tolerances are never loosened: the comparison is bitwise.
# Oracle: oracle_glmm_rorder/glmm_rorder_oracle.json (R's estimates and the deviance of every first-stage evaluation,
# from the trace script planning/w5/julia-l2-build-16dec/scripts/r_trace.R).
using Test, JSON
using Metafor
const MG = Metafor
const OR_ = JSON.parsefile(joinpath(@__DIR__, "oracle_glmm_rorder", "glmm_rorder_oracle.json"))

hx(s) = parse(Float64, s)
const _B = OR_["data"]["bcg"]; const _Z = OR_["data"]["BZ"]; const _G = OR_["data"]["RG"]
iv(x) = Int.(x); fv(x) = Float64.(x)
bcg4() = (; ai=iv(_B["ai"]), bi=iv(_B["bi"]), ci=iv(_B["ci"]), di=iv(_B["di"]))
rg4() = (; x1i=iv(_G["x1i"]), x2i=iv(_G["x2i"]), t1i=fv(_G["t1i"]), t2i=fv(_G["t2i"]))
const CASES = Dict(
    "bcg_umfs" => () -> (; bcg4()..., measure="OR", model="UM.FS"),
    "rr_umfs" => () -> (; bcg4()..., measure="RR", model="UM.FS"),
    "rd_umfs" => () -> (; bcg4()..., measure="RD", model="UM.FS"),
    "pln_umfs" => () -> (; xi=iv(_B["ai"]), mi=iv(_B["bi"]), measure="PLN", model="UM.FS"),
    "g_irr" => () -> (; rg4()..., measure="IRR", model="UM.FS"),
    "plo_umfs_mod" => () -> (; xi=iv(_B["ai"]), mi=iv(_B["bi"]), mods=fv(_B["ablatc"]), measure="PLO", model="UM.FS"),
    "glZ" => () -> (; ai=iv(_Z["tpos"]), bi=iv(_Z["tneg"]), ci=iv(_Z["cpos"]), di=iv(_Z["cneg"]), measure="OR", model="UM.FS"),
    "bcg_umrs_mod" => () -> (; bcg4()..., mods=fv(_B["ablatc"]), measure="OR", model="UM.RS"),
    "bcg_umrs" => () -> (; bcg4()..., measure="OR", model="UM.RS"),
    "bcg_umfs_mod" => () -> (; bcg4()..., mods=fv(_B["ablatc"]), measure="OR", model="UM.FS"),
    "bcg_umfs_n1" => () -> (; bcg4()..., measure="OR", model="UM.FS", nAGQ=1),
    "bcg_cmal" => () -> (; bcg4()..., measure="OR", model="CM.AL"),
    "plo_umfs" => () -> (; xi=iv(_B["ai"]), mi=iv(_B["bi"]), measure="PLO", model="UM.FS"),
    "pr_umfs" => () -> (; xi=iv(_B["ai"]), mi=iv(_B["bi"]), measure="PR", model="UM.FS"),
    "irln_umfs" => () -> (; xi=iv(_G["x1i"]), ti=fv(_G["t1i"]), measure="IRLN", model="UM.FS"),
    "irr_umrs" => () -> (; rg4()..., measure="IRR", model="UM.RS"),
)
quiet(f) = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do; f(); end

@testset "glmm lme4-order: default resolution (all platforms)" begin
    G = MG.GlmmROrder
    ok() = true; bad() = false
    @test G.resolve_default("0", true, ok) == (false, "")
    @test G.resolve_default("", true, ok) == (true, "")
    @test G.resolve_default("", true, bad) == (false, "")            # libraries missing: silently off
    @test G.resolve_default("", false, ok) == (false, "")            # Linux, Windows, Intel Mac: off
    @test G.resolve_default("1", false, ok)[1] == true
    r = G.resolve_default("1", false, bad)                            # forced but not possible: off with one message
    @test r[1] == false && occursin("METAFOR_GLMM_VECLIB=1 cannot be honored", r[2])
    @test G._platform_ok() == (Sys.isapple() && Sys.ARCH === :aarch64)
    Sys.isapple() && Sys.ARCH === :aarch64 || @test G.ON[] == false   # default off away from macOS arm64
end

if MG.GlmmROrder._platform_ok() && MG.MvROrder.available()
    @testset "glmm lme4-order: bit for bit against R (macOS arm64)" begin
        was = MG.GlmmROrder.ON[]
        MG.glmm_rorder!(true)
        try
            for (case, mk) in sort(collect(CASES); by=first)
                o = OR_["cases"][case]
                log1 = Vector{Vector{Float64}}(); starts = Int[]
                MG._L4_STAGE1_LOG[] = log1; MG._L4X_CALL_START[] = starts
                fit = try
                    quiet(() -> MG.rma_glmm(; mk()...))
                finally
                    MG._L4_STAGE1_LOG[] = nothing; MG._L4X_CALL_START[] = nothing
                end
                @test fit.beta == hx.(o["beta"])
                @test fit.se == hx.(o["se"])
                @test fit.tau2 == hx(o["tau2"])
                # every first-stage deviance (bobyqa calls) of every glmer() call equals R's, in R's order
                bounds = vcat(starts, length(log1))
                calls = [log1[(bounds[i] + 1):bounds[i + 1]] for i in 1:length(starts)]
                @test length(calls) == length(o["glmer"])
                for (g, c) in zip(o["glmer"], calls)
                    @test [v[end] for v in c] == hx.(g["stage1_f"])
                end
            end
        finally
            MG.glmm_rorder!(was)
        end
    end
    @testset "glmm lme4-order: switch scope" begin
        was = MG.GlmmROrder.ON[]
        try
            MG.glmm_rorder!(false)
            f0 = quiet(() -> MG.rma_glmm(; CASES["bcg_umfs"]()...))
            MG.glmm_rorder!(true)
            f1 = quiet(() -> MG.rma_glmm(; CASES["bcg_umfs"]()...))
            @test f0.beta != f1.beta                                   # the switch changes rma_glmm ...
            yi = [-0.889, -1.585, -1.348, -1.442, -0.218, -0.786]; vi = [0.326, 0.195, 0.415, 0.020, 0.051, 0.007]
            MG.glmm_rorder!(false); u0 = MG.rma_uni(yi, vi)
            MG.glmm_rorder!(true); u1 = MG.rma_uni(yi, vi)
            @test u0.beta == u1.beta && u0.tau2 == u1.tau2             # ... and nothing else
        finally
            MG.glmm_rorder!(was)
        end
    end
else
    @info "glmm lme4-order bitwise cases skipped (they need macOS arm64 and R's libRlapack)"
end
