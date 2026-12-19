# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm with 32 or more fixed-effect columns in the glmer() call (model = "UM.FS" with p + k >= 32): Eigen's llt(),
# which lme4 uses for RX, takes its blocked branch from 32 columns on (blocks of 8, of 16 from 128 columns: unblocked
# factor of the diagonal block, triangular solve from the right in panels of 4 columns, rank update of the trailing
# block). Before this lane (jl-port-glmm, 19 Dec 2026) the lme4-order path stopped at 31 columns and such fits fell
# back to the default arithmetic, up to 3.7e-4 (relative) from R on the 31-study table below.
# Oracle: oracle_glmm_blocked_llt/oracle_glmm_blocked_llt.json (made by make_oracle.R in that folder; hexadecimal
# doubles; 19 fits with 31 to 141 columns).
# The factorisation itself is tested on every platform; the comparison with R is on macOS arm64 only (lme4's own
# arithmetic) and skipped elsewhere: beta and tau2 bitwise; the standard error within 4 ulp (from 65 columns R's
# chol2inv() runs LAPACK's blocked dtrtri/dlauum, which the port does not translate; the number of bitwise standard
# errors is printed, not asserted); QE.Wld and QE.LRT to 1e-12 relative.
using Test, JSON, LinearAlgebra, Logging, Random
using Metafor
const MB = Metafor
const ORB = JSON.parsefile(joinpath(@__DIR__, "oracle_glmm_blocked_llt", "oracle_glmm_blocked_llt.json"))
bhx(s) = parse(Float64, s)
bhv(x) = x isa AbstractVector ? bhx.(x) : [bhx(x)]
bone(x) = x isa AbstractVector ? x[1] : x

@testset "rma_glmm: Eigen's blocked llt() (32 or more fixed-effect columns)" begin
    @testset "the factor on every platform (n = $n)" for n in (8, 31, 32, 33, 40, 47, 64, 100, 127, 128, 129, 150)
        rng = MersenneTwister(n)
        B = randn(rng, n + 5, n)
        A = B' * B + I
        Lf = MB._l4x_llt(Matrix(A))
        @test istril(Lf)
        @test isapprox(Lf * Lf', A; rtol=1e-12)
        @test isapprox(Lf, cholesky(Symmetric(A)).L; rtol=1e-10)
    end
    @testset "not positive definite" begin
        A = Matrix{Float64}(I, 40, 40); A[37, 37] = -1.0
        @test_throws ErrorException MB._l4x_llt(A)
    end
    if MB.GlmmROrder._platform_ok() && MB.MvROrder.available()
        old = MB.GlmmROrder.ON[]
        MB.GlmmROrder.ON[] = true
        nse = 0
        try
            for c in ORB["cases"]
                k = bone(c["k"]); cols = bone(c["columns"])
                kw = (; measure="OR", model="UM.FS", ai=Int.(c["ai"]), bi=Int.(c["bi"]), ci=Int.(c["ci"]), di=Int.(c["di"]))
                c["mods"] === nothing || (kw = (; kw..., mods=Float64.(c["mods"])))
                @testset "k = $k, $cols columns" begin
                    f = with_logger(() -> MB.rma_glmm(; kw...), NullLogger())
                    b = bhv(c["beta"]); s = bhv(c["se"]); t = bhx(bone(c["tau2"]))
                    @test f.beta == b
                    @test f.tau2 == t
                    @test all(abs.(f.se .- s) .<= 4 .* eps.(s))
                    nse += f.se == s
                    @test isapprox(f.QE_Wld, bhx(bone(c["QE_Wld"])); rtol=1e-12)
                    @test isapprox(f.QE_LRT, bhx(bone(c["QE_LRT"])); rtol=1e-12)
                end
            end
        finally
            MB.GlmmROrder.ON[] = old
        end
        @info "standard errors bitwise equal to R's" nse of = length(ORB["cases"])
    else
        @info "comparison with R skipped: lme4's own arithmetic is available on macOS arm64 only"
    end
end
