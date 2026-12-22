# SPDX-License-Identifier: GPL-2.0-only
# The Julia translation of R's qnorm (src/port/rnmath_qnorm_pure.jl) against Rf_qnorm5 of R's own libR.dylib, bit for bit.
#
# selmodel(type = "stepcon") starts from sv * qnorm(steps), and its fit moves in the sixth digit when one start value moves
# in its last bit. With R installed the R-order path calls libR's qnorm; without R it calls the translation, which must
# return the same 64 bits for every 0 < p < 1 that it covers. Compared here: a grid, random p, both tails down to 1e-300,
# the branch boundaries (|p - 0.5| = 0.425, r = 5) and the step values of selection models.
# The comparison needs macOS arm64 with R installed (the reference); elsewhere only the values are checked.
using Test, Random
using Metafor
using Distributions: Normal, quantile

const M = Metafor
@testset "qnorm: Julia translation" begin
    for p in (0.001, 0.025, 0.05, 0.1, 0.5, 0.9, 0.995, 1e-20, 1 - 1e-12, 1e-300)
        v = M._selr_qnorm_pure(p)
        @test v isa Float64 && isapprox(v, quantile(Normal(), p); rtol=1e-13, atol=1e-16)
    end
    @test M._selr_qnorm_pure(0.5) === 0.0
    @test M._selr_qnorm_pure(0.0) === nothing && M._selr_qnorm_pure(1.0) === nothing && M._selr_qnorm_pure(NaN) === nothing
    @test M._selr_qnorm_pure(5e-324) === nothing        # r > 27: not covered, the caller keeps its own value
end

nm = (Sys.isapple() && Sys.ARCH === :aarch64 && M._selr_on()) ? M._selr_nmath() : nothing
if nm !== nothing
    @testset "qnorm: Julia translation equals libR's Rf_qnorm5 bit for bit" begin
        rq(p) = ccall(nm[1], Float64, (Float64, Float64, Float64, Cint, Cint), p, 0.0, 1.0, 1, 0)
        rng = MersenneTwister(20261222)
        ps = Float64[]
        append!(ps, (1:99999) ./ 100000)                                   # a grid
        append!(ps, rand(rng, 200000))                                     # random
        append!(ps, exp10.(-300 .* rand(rng, 100000)))                     # lower tail
        append!(ps, 1 .- exp10.(-16 .* rand(rng, 100000)))                 # upper tail
        for c in (0.075, 0.925, exp(-25.0), 1 - exp(-25.0), 0.5, 0.025, 0.05, 0.1, 0.25, 0.01, 0.001, 0.995)   # branch boundaries and steps
            x = c
            for _ in 1:200; x = prevfloat(x); end
            for _ in 1:400; push!(ps, x); x = nextfloat(x); end
        end
        filter!(p -> 0 < p < 1, ps)
        nbad = count(p -> M._selr_qnorm_pure(p) !== rq(p), ps)
        @test length(ps) > 500000
        @test nbad == 0
    end
    @testset "with R's library hidden, _selr_qnorm is the translation and equals R's value" begin
        withR = [M._selr_qnorm(p, quantile(Normal(), p)) for p in (0.025, 0.05, 0.1, 0.5, 0.995)]
        old = M._SELR_NMATH[]
        M._SELR_NMATH[] = nothing                       # what _selr_nmath() gives on a Mac without R
        try
            noR = [M._selr_qnorm(p, quantile(Normal(), p)) for p in (0.025, 0.05, 0.1, 0.5, 0.995)]
            @test all(noR .=== withR)
        finally
            M._SELR_NMATH[] = old
        end
    end
else
    @testset "R's libR is not available here: no reference to compare with" begin
        @test_skip "needs macOS arm64 with R installed"
    end
end
