# SPDX-License-Identifier: GPL-2.0-only
# set_seed() and rnorm_r() against R 4.6.0 (5 Dec 2026, planning/w5/jl-model-utils; expected values from R):
#   set.seed(1.7) uses 1 (R: as.integer(seed)); set.seed("a") stops with "supplied seed is not a valid integer"; rnorm(-1) stops with
#   "invalid arguments".
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 julia --project=. test/port/runtests_w5_wp5_rng.jl
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MF = Metafor
errmsg(f) = try f(); nothing catch e; e isa ArgumentError ? e.msg : sprint(showerror, e) end
const U1 = [0.2655086631421, 0.37212389963679016, 0.5728533633518964, 0.9082077899947762, 0.2016819310374558]   # R: set.seed(1); runif(5)
@testset "set_seed with a non-integer seed (R: as.integer(seed))" begin
    set_seed(1.7); @test MF.RRngCore.runif(5) == U1
    set_seed(-0.5); u0 = MF.RRngCore.runif(5); set_seed(0); @test MF.RRngCore.runif(5) == u0      # as.integer(-0.5) is 0
    set_seed("1"); @test MF.RRngCore.runif(5) == U1                                                # as.integer("1") is 1
    for bad in ("a", NaN, Inf, 2^31, -2147483648, -2147483648.0, 2147483648.0)     # R: as.integer() gives NA
        @test errmsg(() -> set_seed(bad)) == "supplied seed is not a valid integer"
    end
    set_seed(1); @test MF.RRngCore.runif(5) == U1                                                  # the Integer method is unchanged
end
@testset "rnorm_r with a negative n" begin
    @test errmsg(() -> MF.rnorm_r(-1)) == "invalid arguments"
    @test MF.rnorm_r(0) == Float64[]
    set_seed(42); @test isapprox(MF.rnorm_r(2), [1.3709584471466685, -0.5646981713960888]; rtol=1e-12)   # R: set.seed(42); rnorm(2)
end
