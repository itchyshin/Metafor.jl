# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm with many studies: glmer() of lme4 2.0-1 computes the finite-difference derivatives at the end point only when
# the model frame has fewer than check.conv.nobsmax = 10000 rows and the second stage has fewer than check.conv.nparmax = 20
# parameters (theta and beta); otherwise vcov() comes from RX and no convergence check is made (lane jl-port-glmm,
# 19 Dec 2026). Before this lane the port always took the derivatives, so for UM.FS with 18 or more studies (p = 1) its
# standard errors were those of the Hessian (2.7e-4 relative from R's on the 22-study table below), and QE.Wld of UM.RS
# with 18 or more studies was 2e-3 to 1.3e-2 relative from R's.
# Oracle: oracle_glmm_nparmax/oracle_glmm_nparmax.json (made by make_oracle.R in that folder; hexadecimal doubles).
# The rule and the direction of the standard error are tested on every platform; the comparison with R is bitwise on
# macOS arm64 (lme4's own arithmetic) and skipped elsewhere. Tolerances are never loosened.
using Test, JSON, LinearAlgebra, Logging
using Metafor
const MN = Metafor
const ORN = JSON.parsefile(joinpath(@__DIR__, "oracle_glmm_nparmax", "oracle_glmm_nparmax.json"))

nhx(s) = parse(Float64, s)
nhv(x) = x isa AbstractVector ? nhx.(x) : [nhx(x)]
ntab(nm, r=:) = (; (Symbol(v) => Int.(ORN["data"][nm][v])[r] for v in ("ai", "bi", "ci", "di"))...)
const NCASES = Dict(
    "r17_umfs" => () -> (; ntab("r22", 1:17)..., measure="OR", model="UM.FS"),
    "r18_umfs" => () -> (; ntab("r22", 1:18)..., measure="OR", model="UM.FS"),
    "r22_umfs" => () -> (; ntab("r22")..., measure="OR", model="UM.FS"),
    "r22_umrs" => () -> (; ntab("r22")..., measure="OR", model="UM.RS"),
    "r22_umrs_cor" => () -> (; ntab("r22")..., measure="OR", model="UM.RS", cor=true),
    "r22_umfs_cd" => () -> (; ntab("r22")..., measure="OR", model="UM.FS", control=Dict("glmerCtrl" => Dict("calc.derivs" => true))),
    "r17_umfs_cd0" => () -> (; ntab("r22", 1:17)..., measure="OR", model="UM.FS", control=Dict("glmerCtrl" => Dict("calc.derivs" => false))),
    "r22_umfs_npm" => () -> (; ntab("r22")..., measure="OR", model="UM.FS", control=Dict("glmerCtrl" => Dict("check.conv.nparmax" => 100))),
    "bcg_umfs_npm5" => () -> (; ntab("bcg")..., measure="OR", model="UM.FS", control=Dict("glmerCtrl" => Dict("check.conv.nparmax" => 5))),
    "bcg_umfs_nobs" => () -> (; ntab("bcg")..., measure="OR", model="UM.FS", control=Dict("glmerCtrl" => Dict("check.conv.nobsmax" => 26))),
)
# the fit, and the warnings it raises
function nfit(case)
    tl = Test.TestLogger(; min_level=Logging.Warn)
    f = Logging.with_logger(() -> MN.rma_glmm(; NCASES[case]()...), tl)
    return f, [String(r.message) for r in tl.logs]
end
nconv(w) = sort([replace(s, r"\s+" => " ") for s in w if occursin("converge", s) || occursin("Hessian", s) || occursin("gradient", s)])

@testset "rma_glmm: lme4's calc.derivs rule (nobs and number of parameters)" begin
    @testset "the rule (all platforms)" begin
        c = MN._L4Ctrl()
        @test MN._l4_derivs_rule(c, 26, 15) == (true, true)                 # dat.bcg UM.FS: 1 + 13 + 1 parameters
        @test MN._l4_derivs_rule(c, 34, 19) == (true, true)
        @test MN._l4_derivs_rule(c, 36, 20) == (false, false)               # npar < 20 fails
        @test MN._l4_derivs_rule(c, 9999, 5) == (true, true)
        @test MN._l4_derivs_rule(c, 10000, 5) == (false, false)             # nobs < 10000 fails
        on = MN._l4_ctrl(Dict("calc.derivs" => true))
        @test MN._l4_derivs_rule(on, 36, 20) == (true, true)                # forced on; checkConv() skips only when npar > nparmax
        @test MN._l4_derivs_rule(on, 44, 24) == (true, false)
        @test MN._l4_derivs_rule(MN._l4_ctrl(Dict("calc.derivs" => false)), 26, 15) == (false, false)
        @test MN._l4_derivs_rule(MN._l4_ctrl(Dict("check.conv.nparmax" => 100)), 44, 24) == (true, true)
        @test MN._l4_derivs_rule(MN._l4_ctrl(Dict("check.conv.nparmax" => 5)), 26, 15) == (false, false)
        @test MN._l4_derivs_rule(MN._l4_ctrl(Dict("check.conv.nobsmax" => 26)), 26, 15) == (false, false)
        @test MN._l4_derivs_rule(MN._l4_ctrl(Dict("check.conv.nobsmax" => 27)), 26, 15) == (true, true)
    end
    @testset "which vcov the fit takes (all platforms, default arithmetic)" begin
        was = MN.GlmmROrder.ON[]
        MN.GlmmROrder.ON[] = false
        try
            # 22 studies, UM.FS (24 parameters): R's se is the one from RX (0.12136), not the one from the Hessian (0.12133)
            se_rx = nhx(ORN["cases"]["r22_umfs"]["se"][1]); se_h = nhx(ORN["cases"]["r22_umfs_cd"]["se"][1])
            f, _ = nfit("r22_umfs")
            @test abs(f.se[1] - se_rx) < abs(f.se[1] - se_h)
            f, _ = nfit("r22_umfs_cd")
            @test abs(f.se[1] - se_h) < abs(f.se[1] - se_rx)
            # 17 studies (19 parameters): the Hessian, unless calc.derivs = FALSE
            se_h = nhx(ORN["cases"]["r17_umfs"]["se"][1]); se_rx = nhx(ORN["cases"]["r17_umfs_cd0"]["se"][1])
            f, _ = nfit("r17_umfs")
            @test abs(f.se[1] - se_h) < abs(f.se[1] - se_rx)
            f, _ = nfit("r17_umfs_cd0")
            @test abs(f.se[1] - se_rx) < abs(f.se[1] - se_h)
            # UM.RS, 22 studies: the saturated model has 24 parameters, so QE.Wld rests on its RX-based vcov
            f, _ = nfit("r22_umrs")
            @test isapprox(f.QE_Wld, nhx(ORN["cases"]["r22_umrs"]["QE_Wld"][1]); rtol=1e-5)
        finally
            MN.GlmmROrder.ON[] = was
        end
    end
    if MN.GlmmROrder._platform_ok() && MN.MvROrder.available()
        @testset "bit for bit against R (macOS arm64)" begin
            was = MN.GlmmROrder.ON[]
            MN.glmm_rorder!(true)
            try
                for case in sort(collect(keys(NCASES)))
                    o = ORN["cases"][case]
                    log1 = Vector{Vector{Float64}}(); log2 = Vector{Vector{Float64}}(); starts = Int[]
                    MN._L4_STAGE1_LOG[] = log1; MN._L4_STAGE2_LOG[] = log2; MN._L4X_CALL_START[] = starts
                    fit, w = try
                        nfit(case)
                    finally
                        MN._L4_STAGE1_LOG[] = nothing; MN._L4_STAGE2_LOG[] = nothing; MN._L4X_CALL_START[] = nothing
                    end
                    @testset "$case" begin
                        @test fit.beta == nhv(o["beta"])
                        @test fit.se == nhv(o["se"])
                        @test vec(fit.vb) == nhv(o["vb"])
                        @test fit.tau2 == nhx(o["tau2"][1])
                        @test isapprox(fit.QE_Wld, nhx(o["QE_Wld"][1]); rtol=1e-10, atol=1e-12)     # closed form of the saturated fit (kind A)
                        @test isapprox(fit.QE_LRT, nhx(o["QE_LRT"][1]); rtol=1e-10, atol=1e-12)
                        @test nconv(w) == nconv(String.(o["warnings"]))                            # lme4's convergence warnings, R's text
                        @test length(starts) == length(o["glmer"])
                        bounds = vcat(starts, length(log1))
                        calls1 = [log1[(bounds[i] + 1):bounds[i + 1]] for i in 1:length(starts)]
                        mark = findall(isempty, log2)
                        b2 = vcat(mark, length(log2) + 1)
                        calls2 = [log2[(b2[i] + 1):(b2[i + 1] - 1)] for i in 1:length(mark)]
                        for (g, c1, c2) in zip(o["glmer"], calls1, calls2)
                            @test [v[end] for v in c1] == nhx.(g["stage1_f"])
                            n2 = Int(g["stage2_n"][1]); tail3 = nhx.(g["stage2_f_tail"])
                            @test length(c2) >= n2 && [v[end] for v in c2[(n2 - 2):n2]] == tail3
                            # after Nelder-Mead the port's log goes on with deriv12 (more than 2 n^2 values) and optwrap's last
                            # call; without derivatives only that last call (and check.boundary's few) is left
                            @test (length(c2) - n2 > Int(g["npar"][1])) == (g["deriv12"][1] == true)
                        end
                    end
                end
            finally
                MN.glmm_rorder!(was)
            end
        end
    else
        @info "rma_glmm calc.derivs rule: bitwise cases skipped (they need macOS arm64 and R's libRlapack)"
    end
end
