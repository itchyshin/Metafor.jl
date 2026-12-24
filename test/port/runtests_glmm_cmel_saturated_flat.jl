# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(model = "CM.EL", drop00 = false) when a study has all events (or no events) in both groups: the
# heterogeneity tests.
#
# The table of such a study has one possible value given its margins, so the conditional likelihood does not depend
# on its log odds ratio. In the saturated model its coefficient (or, when it is the first study, a sum of
# coefficients) is flat. R fits the saturated model with nlminb(), which leaves a flat coefficient where it is and
# ends with code 0, and R returns QE.LRT and QE.Wld. The port's Newton iteration cannot solve with the singular
# Hessian: it gave the warning "Cannot fit saturated model. Optimizer (nlminb) did not achieve convergence
# (convergence = 1)." and returned NA for QE.Wld, QE.LRT, their p-values and QE.df.
#
# Reference: glmm_cmel_saturated_flat_r_22dec.tsv, R 4.6.0 with metafor 5.3-4 on macOS arm64, hexadecimal doubles,
# integer counts as input. Tolerances: QE.LRT and its p-value 1e-8 relative (measured: 4.4e-12 and 7.8e-12); QE.Wld
# 2 percent (measured: 1.0 percent), because R takes it from a numerical Hessian with 16 Richardson steps that moves
# by about 1 percent with the order of the studies (0.15257 and 0.15070 for the two orders of the first table), see
# COMPATIBILITY.md; its p-value is not compared.
using Test, Logging
using Metafor

@testset "rma_glmm(CM.EL, drop00 = false): saturated model with a flat coefficient, against R" begin
    num(s) = (u = lowercase(s); u in ("na", "nan") ? NaN : parse(Float64, s))
    val(v) = v === missing ? NaN : Float64(v)
    n = 0
    for line in eachline(joinpath(@__DIR__, "glmm_cmel_saturated_flat_r_22dec.tsv"))
        startswith(line, "#") && continue
        f = split(line, '\t'); v = [parse.(Int, split(x)) for x in f[3:6]]; want = num.(split(f[7]))
        r = with_logger(NullLogger()) do
            rma_glmm(; measure="OR", ai=v[1], bi=v[2], ci=v[3], di=v[4], model="CM.EL", method=String(f[2]), drop00=false)
        end
        @testset "$(f[1]) $(f[2])" begin
            @test isapprox(val(r.QE_LRT), want[1]; rtol=1e-8, atol=1e-10)
            @test isapprox(val(r.QEp_LRT), want[2]; rtol=1e-8)
            @test val(r.QE_df) == want[3]
            @test isapprox(val(r.QE_Wld), want[4]; rtol=2e-2, atol=1e-10)
        end
        n += 1
    end
    @test n == 22
end
