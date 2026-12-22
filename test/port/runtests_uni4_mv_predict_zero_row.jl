# SPDX-License-Identifier: GPL-2.0-only
# predict() of an rma_mv fit with test = "t" and dfs = "residual" (case 1271 of the multivariate campaign): the port stopped with
# "reducing over an empty collection" where R predicts. R takes min(x$ddf[X.new[j, ] != 0]); when no coefficient is selected that
# is Inf with the warning "no non-missing arguments to min; returning Inf", and qt(, df = Inf) is qnorm().
# Values: make_uni4_mv_predict_zero_row.R (R 4.6.0, metafor 5.3-4, macOS arm64), as hexadecimal doubles.
using Test, Logging
using Metafor

@testset "rma_mv predict(): min over no coefficient is Inf, as R" begin
    d = (yi=[-1.46875, NaN, -1.65625, -0.890625], vi=[0.02734375, 0.12890625, 0.15234375, 0.08203125],
         study=["s01", "s01", "s02", "s03"], grp=["g1", "g2", "g4", "g1"])
    fit = with_logger(NullLogger()) do
        rma_mv("yi", "vi"; mods="~ grp - 1", random="~ 1 | study", data=d, method="REML", test="t", dfs="residual")
    end
    p = with_logger(NullLogger()) do
        predict(fit)
    end
    R = Dict(:pred => [-0x1.3a1bacf895c95p+0, -0x1.a8p+0, -0x1.3a1bacf895c95p+0],
             :se => [0x1.2402c2ef5e4c6p-2, 0x1.077438195e07cp-1, 0x1.2402c2ef5e4c6p-2],
             :ci_lb => [-0x1.366c801c0f042p+2, -0x1.063800e7f1d12p+3, -0x1.366c801c0f042p+2],
             :ci_ub => [0x1.32bd533f883eep+1, 0x1.387001cfe3a23p+2, 0x1.32bd533f883eep+1],
             :pi_lb => [-0x1.b4782cad2d0cfp+2, -0x1.2eb7d82d621c8p+3, -0x1.b4782cad2d0cfp+2],
             :pi_ub => [0x1.176a5630e2285p+2, 0x1.896fb05ac438fp+2, 0x1.176a5630e2285p+2])
    for (s, v) in R
        @test getproperty(p, s) ≈ v rtol=1e-9
    end
    # a row of zeros: no coefficient is selected, ddf is Inf, the critical value is the normal one
    pz = with_logger(NullLogger()) do
        predict(fit; newmods=[0.0 0.0])
    end
    @test pz.pred ≈ [0.0] atol=1e-12
    @test pz.ci_ub[1] ≈ 1.959963984540054 * pz.se[1] atol=1e-12
    # the same rule in the older prediction routine of rma_mv.jl
    MP = isdefined(Metafor, :MetaforPort) ? Metafor.MetaforPort : Metafor
    pc = with_logger(NullLogger()) do
        MP._predict_rma_mv_core(fit; newmods=[0.0 0.0])
    end
    @test all(isinf, pc.ddf)
end
