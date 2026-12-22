# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm() on tables with a cell without events, default path (not the lme4-order path): which covariance matrix
# glmer() returns when an entry of its finite-difference Hessian is near zero, and the factor of the downdated V'V.
#
# 1. model = "UM.FS": the standard error and p-value of the estimate against R on six tables where the near-zero
#    entry is a real curvature of 8 to 64 ulp of the deviance. R used the Hessian there on macOS arm64 and on x86-64
#    Linux. From 21 to 22 December 2026 this port returned RX for every entry below 64 ulp, and the standard error
#    was 0.4 to 1.1 percent from R on these tables.
# 2. Two tables where the entry is noise (it does not grow with the step) although this port's own second difference
#    came out at +60 and +9 ulp on macOS arm64: R fell back to RX on both platforms, and so must this port. A plain
#    lower threshold (16 or 8 ulp) fails here by 0.35 and 14 percent.
# 3. Table d26-t4, measure "IRR", model = "UM.RS": the saturated fit ended with lme4's error "Downdated VtV is not
#    positive definite" on macOS arm64, by rounding in this port's own arithmetic, and QE.Wld was missing where R
#    gives 16.18.
#
# Reference: R 4.6.0, metafor 5.3-4, lme4 2.0-1, macOS arm64; values written by R as hexadecimal doubles. Script,
# tables and output: perfect22/glmm-default (fit.R, tables.tsv, r_mac.tsv) of the evidence folder of 22 December 2026;
# R 4.6.1 with lme4 2.0-6 on x86-64 Linux agrees with these values to 5e-7 (r_L6.tsv). The tolerances are the measured
# agreement of the default path (at most 8.5e-7 in the standard error and 2.1e-6 in the p-value on macOS arm64 and
# on x86-64 Linux), not a bitwise claim: on this path the deviance is not R's bit for bit.
using Test, Logging, LinearAlgebra
using Metafor
const MF = Metafor

# (table, measure, ai, bi, ci, di, drop00, se of R, pval of R); for "IRR": x1i = ai, t1i = ai + bi, x2i = ci, t2i = ci + di
const RESOLVED = [
    ("d51-t1", "OR", [0, 3, 7, 1, 1, 0, 7, 1, 46, 2], [47, 75, 67, 73, 43, 66, 46, 15, 4, 62], [0, 7, 4, 7, 1, 1, 14, 0, 14, 3], [27, 50, 82, 79, 21, 54, 24, 16, 34, 82], false, 0x1.3df8a3b5af13fp-1, 0x1.c81c2c856573ep-1),   # se 0.621037593773089, pval 0.890839949878433
    ("a-n40-keep00", "OR", [0, 0, 3, 3, 7, 1, 34, 23, 9, 30, 18, 45], [76, 16, 64, 79, 34, 54, 33, 95, 118, 115, 129, 87], [2, 0, 2, 1, 2, 7, 8, 1, 4, 12, 7, 5], [69, 19, 87, 54, 29, 104, 24, 29, 77, 60, 33, 114], false, 0x1.4a0198c307942p-2, 0x1.b17c4d53df666p-5),   # se 0.322271716025984, pval 0.0529157171540476
    ("e66-t1", "OR", [7, 15, 2, 16, 3, 8, 5, 21, 7, 0, 3, 4, 1, 0, 19], [37, 16, 58, 38, 89, 98, 12, 50, 101, 53, 44, 44, 41, 21, 40], [5, 14, 6, 7, 0, 3, 6, 17, 1, 23, 1, 7, 0, 0, 6], [33, 96, 50, 58, 82, 84, 45, 63, 62, 82, 101, 43, 17, 29, 107], false, 0x1.821ce7f916426p-2, 0x1.4331cda3f9b45p-4),   # se 0.377063393190442, pval 0.0789049179871713
    ("d30-t1", "OR", [29, 41, 3, 2, 0, 0, 2, 8, 0, 2], [34, 19, 19, 31, 43, 50, 44, 52, 10, 50], [1, 11, 6, 0, 0, 2, 0, 6, 9, 3], [15, 50, 35, 64, 17, 43, 13, 45, 72, 8], false, 0x1.383ad6b55d261p-1, 0x1.fea7380e94434p-2),   # se 0.609823903693336, pval 0.498684764757005
    ("d24-t2", "IRR", [1, 0, 8, 3, 0, 3, 60, 18, 1, 0, 12, 8, 27, 1], [1095, 1497, 2802, 964, 1227, 3380, 1200, 2265, 1941, 3786, 522, 3245, 3566, 1150], [4, 1, 5, 11, 0, 6, 16, 7, 5, 3, 1, 6, 3, 0], [2010, 2984, 3974, 1558, 2105, 3683, 2507, 3566, 1994, 2794, 437, 3145, 1840, 2427], false, 0x1.835c7891804e5p-2, 0x1.18337b1544cep-2),   # se 0.378282436257065, pval 0.273633883641379
    ("e60-t3", "IRR", [0, 2, 2, 0, 21, 3, 14, 3], [10, 108, 60, 19, 62, 51, 85, 8], [4, 4, 2, 0, 2, 7, 0, 1], [66, 39, 116, 47, 59, 54, 22, 22], false, 0x1.12a331ffa7531p-1, 0x1.7582dcbcba171p-2),   # se 0.536401331384388, pval 0.364757012385346
]
const NOISE = [
    ("d03-t2", "OR", [1, 15, 2, 0, 182, 30, 4, 22, 3, 0, 38, 17], [1389, 2669, 1169, 372, 3290, 2879, 544, 1419, 1031, 1916, 2267, 2973], [1, 4, 3, 3, 12, 12, 9, 26, 4, 0, 3, 18], [1221, 3131, 964, 2450, 691, 2659, 1311, 1671, 2277, 506, 1325, 2789], false, 0x1.cf290d29eb1dep-3, 0x1.1deb76871bfdp-7),   # se 0.22615251812148, pval 0.00872557914246377
    ("c32-keep00", "OR", [6, 0, 9, 0, 47, 2, 11, 27, 12], [26, 12, 121, 26, 45, 28, 8, 77, 131], [6, 3, 7, 0, 26, 4, 11, 4, 7], [110, 35, 143, 59, 107, 50, 14, 25, 139], false, 0x1.b6abcd6b55169p-3, 0x1.f9a051c498693p-15),   # se 0.214194874609017, pval 6.02753457641495e-05
]
const D26 = ([0, 27, 21, 8, 0, 15, 4, 3, 0], [30, 53, 37, 42, 20, 63, 50, 26, 74], [2, 1, 0, 2, 2, 12, 1, 2, 1], [53, 20, 13, 52, 80, 69, 63, 17, 29], true)   # QE.Wld of R: 16.1830417288401

umfs(t) = with_logger(NullLogger()) do
    t[2] == "OR" ? rma_glmm(; measure="OR", model="UM.FS", ai=t[3], bi=t[4], ci=t[5], di=t[6], drop00=t[7]) :
                   rma_glmm(; measure="IRR", model="UM.FS", x1i=t[3], t1i=t[3] .+ t[4], x2i=t[5], t2i=t[5] .+ t[6], drop00=t[7])
end

@testset "rma_glmm, cells without events, default path: Hessian or RX" begin
    @testset "rule" begin
        u = eps(Float64) * 138.0                        # one ulp of a deviance of 138
        quad(c) = x -> 138.0 + c * x[2]^2               # second difference at step h: 2 c h^2
        H(c) = [2.0 0.0; 0.0 2c]
        x0 = [1.0, 0.0]
        c20 = 20u / 2e-8; c2 = 2u / 2e-8
        @test MF._l4_flat_hess(H(c20), 138.0)                               # suspect: below 64 ulp
        @test !MF._l4_flat_hess(H(c20), 138.0, quad(c20), x0)               # a curvature of 20 ulp is resolved
        @test MF._l4_flat_hess(H(c2), 138.0, quad(c2), x0)                  # 2 ulp is not
        @test MF._l4_flat_hess(H(c20), 138.0, x -> 138.0, x0)               # an entry of +20 ulp over a flat deviance: noise
        @test MF._l4_flat_hess(H(-c20), 138.0, quad(-c20), x0)              # a suspect negative entry is never resolved
        calls = Ref(0)
        @test !MF._l4_flat_hess([2.0 0.0; 0.0 1e-3], 138.0, x -> (calls[] += 1; 138.0), x0)   # outside the band: lme4's business
        @test calls[] == 0
    end
    @testset "factor of the downdated V'V" begin
        V = [1.0 1.0; 1.0 1.0; 1.0 1.0; 0.0 1.4901161193847656e-8]          # V'V = [3 3; 3 3 + 2.2e-16]: 3 in double
        @test !issuccess(cholesky(Symmetric(V' * V); check=false))
        RX = MF._l4_rx_wide(V, zeros(1, 2))
        @test RX !== nothing && isapprox(RX, [sqrt(3.0) sqrt(3.0); 0.0 1.4901161193847656e-8]; rtol=1e-15)
        @test MF._l4_rx_wide([1.0 1.0; 1.0 1.0], zeros(1, 2)) === nothing   # singular: lme4's error stands
    end
    on0 = MF.GlmmROrder.ON[]
    try
        MF.glmm_rorder!(false)
        @test !MF.GlmmROrder.ON[]
        @testset "UM.FS, resolved curvature: $(t[1]) $(t[2])" for t in RESOLVED
            r = umfs(t)
            @test isapprox(r.se[1], t[8]; rtol=1e-5)
            @test isapprox(r.pval[1], t[9]; rtol=1e-4)
        end
        @testset "UM.FS, noise entry: $(t[1]) $(t[2])" for t in NOISE
            r = umfs(t)
            @test isapprox(r.se[1], t[8]; rtol=1e-4)
        end
        @testset "UM.RS, IRR, d26-t4: QE.Wld is a number" begin
            r = with_logger(NullLogger()) do
                rma_glmm(; measure="IRR", model="UM.RS", x1i=D26[1], t1i=D26[1] .+ D26[2], x2i=D26[3], t2i=D26[3] .+ D26[4], drop00=D26[5])
            end
            # measured on this path: 16.733 on macOS arm64 (3.4 percent from R), 16.141 on x86-64 Linux (0.26 percent);
            # the saturated fit is singular and its covariance matrix is singular to rounding
            @test r.QE_Wld !== missing && isapprox(r.QE_Wld, 0x1.02edbd29f2becp+4; rtol=0.05)
            @test isapprox(r.QE_LRT, 0x1.d98bb02a297bep+4; rtol=1e-8)
        end
    finally
        MF.glmm_rorder!(on0)
    end
end
