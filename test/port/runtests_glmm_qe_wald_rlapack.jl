# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(): the Wald-type heterogeneity statistic on the lme4-order path uses R's own LAPACK.
#
# R: QE.Wld <- c(t(b2.QE) %*% chol2inv(chol(vb2.QE)) %*% b2.QE). On table c24 (8 studies with large n, two studies
# without events in both groups, drop00 = FALSE) the saturated model of model = "UM.RS" is a singular fit; all three
# glmer() fits of the port equal R's bit for bit (parameters, gradient, Hessian, vcov; traced on 22 December 2026).
# vb2.QE is singular to rounding there (reciprocal condition number 5.8e-16, variances 5e12), so its Cholesky factor
# depends on the LAPACK used: with Julia's the statistic was 16.8300 against R's 16.7985 (1.9e-3). With R's
# DPOTRF, DPOTRI and matrix product it is R's value.
#
# Reference: R 4.6.0, metafor 5.3-4, lme4 2.0-1, macOS arm64, values written with sprintf("%a") (adv22/fix-julia-check/c
# r.tsv and adv22/round2-julia/c24 of the evidence folder). The lme4-order path exists on macOS arm64 only.
using Test, Logging
using Metafor

@testset "QE.Wld of UM.RS on table c24 (lme4-order path)" begin
    ai = [10, 28, 34, 3, 0, 3, 21, 0]; bi = [1233, 2599, 2811, 1871, 1639, 959, 2766, 981]
    ci = [8, 3, 1, 0, 5, 3, 7, 0]; di = [2258, 931, 1276, 707, 1057, 2422, 2740, 928]
    if Metafor.GlmmROrder.ON[]
        r = with_logger(NullLogger()) do
            rma_glmm(; measure="OR", model="UM.RS", ai=ai, bi=bi, ci=ci, di=di, drop00=false)
        end
        @test isapprox(r.QE_Wld, 0x1.0cc67e7fe9974p+4; rtol=1e-10)      # 16.798460..., before 16.8300
        @test isapprox(r.QEp_Wld, 0x1.3315da79dd6b8p-6; rtol=1e-9)
        @test isapprox(r.QE_LRT, 0x1.21bc66fac1abfp+5; rtol=1e-12)
        @test r.beta[1] === 0x1.b000af5c3a9a6p-1 && r.se[1] === 0x1.f89e2fbb3b7b2p-2 && r.tau2 === 0x1.3d5d3dac40b89p+0
    else
        @test_skip "lme4-order path is off"
    end
end
