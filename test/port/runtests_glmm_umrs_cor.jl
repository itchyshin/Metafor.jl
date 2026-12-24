# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(model = "UM.RS", cor = true): the glmer() fit with the correlated term (group | study) in lme4's own order of
# arithmetic (lane jl-port-glmm, 19 Dec 2026). Before this lane the correlated term kept the default arithmetic and the
# standard error on dat.bcg was 1.04e-6 from R's (5.7e-6 relative), outside the spread of R's own optimiser settings.
# Bit for bit against R 4.6.0 + metafor 5.3-4 + lme4 2.0-1 on macOS arm64; the bitwise cases are skipped everywhere else.
# Tolerances are never loosened: the comparison is bitwise.
# Oracle: oracle_glmm_umrs_cor/oracle_glmm_umrs_cor.json (made by make_oracle.R in that folder: R's estimates and the
# deviance of every first-stage and second-stage evaluation of every glmer() call, as hexadecimal doubles).
using Test, JSON, LinearAlgebra
using Metafor
const MC = Metafor
const ORC = JSON.parsefile(joinpath(@__DIR__, "oracle_glmm_umrs_cor", "oracle_glmm_umrs_cor.json"))

hxc(s) = parse(Float64, s)
hxv(x) = x isa AbstractVector ? hxc.(x) : [hxc(x)]
const _CB = ORC["data"]["bcg"]; const _CG = ORC["data"]["RG"]
civ(x) = Int.(x); cfv(x) = Float64.(x)
cbcg(r=1:13) = (; ai=civ(_CB["ai"])[r], bi=civ(_CB["bi"])[r], ci=civ(_CB["ci"])[r], di=civ(_CB["di"])[r])
const CCASES = Dict(
    "bcg_cor" => () -> (; cbcg()..., measure="OR", model="UM.RS", cor=true),
    "bcg_cor_mod" => () -> (; cbcg()..., mods=cfv(_CB["ablatc"]), measure="OR", model="UM.RS", cor=true),
    "bcg6_cor" => () -> (; cbcg(1:6)..., measure="OR", model="UM.RS", cor=true),
    "bcg_cor_c1" => () -> (; cbcg()..., measure="OR", model="UM.RS", cor=true, coding=1),
    "bcg_cor_c0" => () -> (; cbcg()..., measure="OR", model="UM.RS", cor=true, coding=0),
    "irr_cor" => () -> (; x1i=civ(_CG["x1i"]), x2i=civ(_CG["x2i"]), t1i=cfv(_CG["t1i"]), t2i=cfv(_CG["t2i"]), measure="IRR",
                        model="UM.RS", cor=true),
)
cquiet(f) = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do; f(); end

@testset "rma_glmm cor = true on lme4's arithmetic" begin
@testset "glmm lme4-order, (group | study): structure of Lambdat (all platforms)" begin
    k = 4
    Z = zeros(2k, 2k)
    for i in 1:k, j in 1:2
        Z[2(i - 1) + j, 2i - 1] = 1.0
        Z[2(i - 1) + j, 2i] = (0.5, -0.5)[j]
    end
    re = MC._l4x_re_structure(Z, MC._l4_lam_us2(k), 3)
    @test re !== nothing
    @test re.lind == repeat([1, 2, 3], k)                       # Lambdat column 2i-1: theta1; column 2i: theta2, theta3
    @test re.lam_i == [v for i in 1:k for v in (2i - 1, 2i - 1, 2i)]
    @test re.lam_p == [v for i in 0:(k - 1) for v in (3i + 1, 3i + 2)] |> x -> vcat(x, 3k + 1)
    @test re.perm == collect(1:(2k))                            # CHOLMOD's ordering of the 2 x 2 blocks, as R gives it
    # the two structures that were on this path before are unchanged
    r1 = MC._l4x_re_structure(Matrix{Float64}(I, k, k), MC._l4_lam_scalar(k), 1)
    @test r1.lind == fill(1, k) && r1.perm == collect(1:k) && r1.lam_i == collect(1:k) && r1.lam_p == collect(1:(k + 1))
    r2 = MC._l4x_re_structure(zeros(2k, 2k), MC._l4_lam_diag2(k), 2)
    @test r2.lind == vcat(fill(1, k), fill(2, k)) && r2.perm == [v for i in 1:k for v in (i, k + i)] && r2.lam_i == collect(1:(2k))
    # a structure that is not translated still falls back
    @test MC._l4x_re_structure(zeros(3, 3), th -> [th[1] 0 0; th[2] th[3] 0; th[4] th[5] th[6]], 6) === nothing
end

if MC.GlmmROrder._platform_ok() && MC.MvROrder.available()
    @testset "glmm lme4-order, cor = true: bit for bit against R (macOS arm64)" begin
        was = MC.GlmmROrder.ON[]
        MC.glmm_rorder!(true)
        try
            for (case, mk) in sort(collect(CCASES); by=first)
                o = ORC["cases"][case]
                log1 = Vector{Vector{Float64}}(); log2 = Vector{Vector{Float64}}(); starts = Int[]
                MC._L4_STAGE1_LOG[] = log1; MC._L4_STAGE2_LOG[] = log2; MC._L4X_CALL_START[] = starts
                fit = try
                    cquiet(() -> MC.rma_glmm(; mk()...))
                finally
                    MC._L4_STAGE1_LOG[] = nothing; MC._L4_STAGE2_LOG[] = nothing; MC._L4X_CALL_START[] = nothing
                end
                @testset "$case" begin
                    @test fit.beta == hxv(o["beta"])
                    @test fit.se == hxv(o["se"])
                    @test vec(fit.vb) == hxv(o["vb"])
                    @test fit.tau2 == hxc(o["tau2"][1])
                    @test fit.sigma2 == hxc(o["sigma2"][1])
                    @test fit.rho == hxc(o["rho"][1])
                    # all three glmer() calls of the fit are on the path: every first-stage deviance (bobyqa) and every
                    # second-stage deviance (Nelder-Mead) equals R's, in R's order
                    @test length(starts) == length(o["glmer"]) == 3
                    bounds = vcat(starts, length(log1))
                    calls1 = [log1[(bounds[i] + 1):bounds[i + 1]] for i in 1:length(starts)]
                    mark = findall(isempty, log2)
                    b2 = vcat(mark, length(log2) + 1)
                    calls2 = [log2[(b2[i] + 1):(b2[i + 1] - 1)] for i in 1:length(mark)]
                    @test length(calls2) == length(o["glmer"])
                    for (g, c1, c2) in zip(o["glmer"], calls1, calls2)
                        @test [v[end] for v in c1] == hxc.(g["stage1_f"])
                        n2 = length(g["stage2_f"])                 # Nelder-Mead's calls; the port's log goes on with deriv12
                        @test length(c2) >= n2 && [v[end] for v in c2[1:min(n2, length(c2))]] == hxc.(g["stage2_f"])
                    end
                end
            end
        finally
            MC.glmm_rorder!(was)
        end
    end
    @testset "glmm lme4-order, cor = true: the switch still gives the default arithmetic" begin
        was = MC.GlmmROrder.ON[]
        try
            o = ORC["cases"]["bcg_cor"]
            MC.glmm_rorder!(false)
            f0 = cquiet(() -> MC.rma_glmm(; CCASES["bcg_cor"]()...))
            MC.glmm_rorder!(true)
            f1 = cquiet(() -> MC.rma_glmm(; CCASES["bcg_cor"]()...))
            @test f0.se != f1.se                                         # two different arithmetics
            @test isapprox(f0.se[1], hxc(o["se"][1]); rtol=1e-5)         # the default one stays near R, not on it
            @test f1.se == hxv(o["se"])
        finally
            MC.glmm_rorder!(was)
        end
    end
else
    @info "glmm lme4-order cor = true bitwise cases skipped (they need macOS arm64 and R's libRlapack)"
end
end
