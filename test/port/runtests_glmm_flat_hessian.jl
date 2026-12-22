# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(model = "UM.RS") on tables with a cell without events: QE.Wld and QEp.Wld against R.
#
# The coefficient of such a study runs to -Inf in the saturated model, the deviance is flat in it, and the entry of
# lme4's finite-difference Hessian is rounding noise. Until 21 December 2026 a rule of this port (not in lme4) turned a
# negative noise entry positive; the Hessian was then used where R had fallen back to RX, and QE.Wld differed from R
# by up to five orders of magnitude (n18: R 13.907, here 1753241; n34: R 18.71, here 26424).
#   lme4-order path (macOS arm64, Metafor.GlmmROrder): no rule; the Hessian is R's.
#   default path: a Hessian with an unresolved diagonal entry is not used; vcov comes from RX (src/port/glmm_lme4.jl).
#
# Reference: R 4.6.0, metafor 5.3-4, lme4 2.0-1, macOS arm64, rma.glmm(measure="OR", model="UM.RS", drop00=TRUE);
# values written by R with sprintf("%a") (script and output: adv22/fix-julia/rmac.R, rmac.tsv of the evidence folder
# of 21 December 2026). Tables n18 and n34 are tables 18 and 34 of adv22/umrs-check/gen.R (set.seed(4711)).
# The default-path tolerances are the measured agreement, not a loosened bitwise claim: on that path the deviance is
# not R's bit for bit, and for dat.nielweise2007 R itself used the noise Hessian (R on Linux with lme4 2.0-6 did not:
# 12.96615 there against 12.92040 on macOS arm64).
using Test, Logging
using Metafor
const MF = Metafor

# (name, ai, bi, ci, di, drop00)
const FLAT_TABLES = [
("dat.nielweise2007", [0, 1, 2, 0, 5, 1, 1, 1, 1, 1, 0, 0, 3, 6, 0, 0, 1, 4], [116, 43, 206, 130, 146, 97, 173, 73, 96, 112, 66, 70, 185, 181, 118, 252, 344, 60], [3, 3, 9, 7, 6, 4, 3, 2, 19, 2, 7, 1, 5, 11, 0, 1, 3, 1], [114, 32, 186, 129, 151, 135, 174, 37, 84, 120, 57, 57, 170, 169, 105, 261, 359, 68], true),
("dat.egger2001", [1, 9, 2, 1, 10, 1, 1, 0, 6, 1, 2, 5, 4, 90, 4, 2216], [39, 126, 198, 47, 140, 58, 24, 22, 70, 26, 87, 18, 126, 1069, 103, 26795], [2, 23, 7, 1, 8, 9, 3, 1, 11, 7, 12, 13, 8, 118, 17, 2103], [34, 112, 193, 45, 140, 47, 20, 20, 64, 20, 68, 20, 114, 1039, 91, 26936], true),
("n18", [2, 2, 9, 6, 12, 6, 2, 2, 3, 1, 8, 0, 9, 6, 38, 1], [13, 93, 19, 43, 135, 108, 54, 44, 56, 68, 89, 46, 134, 114, 75, 68], [5, 1, 12, 10, 1, 4, 0, 4, 0, 2, 5, 1, 0, 2, 29, 3], [73, 37, 101, 125, 40, 131, 25, 121, 54, 30, 122, 85, 75, 29, 58, 99], true),
("n34", [0, 5, 12, 0, 0, 1, 9, 42, 5, 3, 18, 15, 27, 4, 1], [36, 73, 106, 91, 43, 49, 55, 70, 80, 143, 23, 132, 46, 51, 55], [1, 3, 9, 0, 6, 0, 5, 6, 1, 5, 35, 9, 22, 5, 13], [41, 94, 130, 51, 67, 17, 72, 23, 119, 127, 71, 114, 98, 30, 84], true),
]
# name => (QE.Wld, QEp.Wld, QE.LRT) of R
const FLAT_R = Dict(
    "dat.nielweise2007" => (0x1.9d73eb63901a2p+3, 0x1.5b6d5bff6e30ep-1, 0x1.c6ecbf397bffp+4),   # 12.920400328120028  0.67856872075125962
    "dat.egger2001" => (0x1.653d72c144308p+5, 0x1.6bffd5c99d41p-14, 0x1.daab4b62eafbp+5),   # 44.65500403394077  8.6784209224991188e-05
    "n18" => (0x1.bd06f5eaff611p+3, 0x1.10af2688af51ep-1, 0x1.1d37119c9beb8p+4),   # 13.907099684695853  0.53258629244342948
    "n34" => (0x1.2b5e129a73481p+4, 0x1.0f11a59ceb525p-3, 0x1.1ebeabe6e2f98p+5),   # 18.710466960259968  0.13235787758950682
)
# default path: relative tolerance of QE.Wld (measured: macOS arm64 3.5e-3, 3.3e-6, 5.3e-12, 9.6e-10; x86-64 Linux
# against the macOS values 3.6e-3, 2.8e-6, 1.4e-10, 2.1e-10)
const FLAT_PLAIN_RTOL = Dict("dat.nielweise2007" => 1e-2, "dat.egger2001" => 1e-4, "n18" => 1e-6, "n34" => 1e-6)

flatfit(t) = with_logger(NullLogger()) do
    rma_glmm(; measure="OR", model="UM.RS", ai=t[2], bi=t[3], ci=t[4], di=t[5], drop00=t[6])
end

@testset "rma_glmm UM.RS, cells without events: QE.Wld against R" begin
    on0 = MF.GlmmROrder.ON[]
    try
        if on0
            @testset "lme4-order path: $(t[1])" for t in FLAT_TABLES
                r = flatfit(t); R = FLAT_R[t[1]]
                @test isapprox(r.QE_Wld, R[1]; rtol=1e-12)
                @test isapprox(r.QEp_Wld, R[2]; rtol=1e-10)
                @test isapprox(r.QE_LRT, R[3]; rtol=1e-12)
            end
        end
        MF.glmm_rorder!(false)
        @test !MF.GlmmROrder.ON[]
        @testset "default path: $(t[1])" for t in FLAT_TABLES
            r = flatfit(t); R = FLAT_R[t[1]]
            @test isapprox(r.QE_Wld, R[1]; rtol=FLAT_PLAIN_RTOL[t[1]])
            @test isapprox(r.QE_LRT, R[3]; rtol=1e-6)
        end
    finally
        on0 && MF.glmm_rorder!(true)
    end
    @test MF.GlmmROrder.ON[] == on0
end

@testset "finite-difference Hessian: an unresolved diagonal entry is reported, the Hessian is not changed" begin
    H = [2.0 0.0; 0.0 -1.9073486328125e-6]
    @test MF._l4_flat_hess(H, 138.0)                                  # one quantum of the second difference at 138
    @test MF._l4_flat_hess([2.0 0.0; 0.0 1.9073486328125e-6], 138.0)   # either sign
    @test MF._l4_flat_hess([2.0 0.0; 0.0 0.0], 138.0)
    @test !MF._l4_flat_hess([2.0 0.0; 0.0 -3.0], 138.0)                # a resolved negative entry is lme4's business
    @test !MF._l4_flat_hess([2.0 0.0; 0.0 1e-3], 138.0)
    @test H == [2.0 0.0; 0.0 -1.9073486328125e-6]
end
