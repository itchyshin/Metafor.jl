# SPDX-License-Identifier: GPL-2.0-only
# selmodel on the R-order path without an installed R: qnorm() and qchisq() must be R's to the bit.
#
# With R installed the path takes both from libR.dylib. Two results depend on their last bits:
#   * the start values of type = "stepcon" are sv * qnorm(steps); with another qnorm the 11 fits measured on 22 December 2026
#     were up to 2.3e-4 from R, with R's they are R's to the bit;
#   * confint() of a selection model searches for the point where the likelihood ratio equals qchisq(level, 1); for the
#     beta model below, with a qchisq four units in the last place away, the upper bound of delta.1 is not found at all
#     (NaN and a warning) where R gives 3.7695.
# Without R both now come from the port's own nmath translation (module RNmath). Checked here: the two functions return
# libR's bits with libR dropped, and the confidence interval is the same to the bit with and without libR.
# The comparison needs macOS arm64 with R installed (the reference); elsewhere the file checks only the values.
using Test, Random, Logging
using Metafor
using Distributions: Normal, Chisq, quantile

const M = Metafor
const NMATH = (Sys.isapple() && Sys.ARCH === :aarch64 && M._selr_on()) ? M._selr_nmath() : nothing

# runs f as on a Mac without R: libR dropped (what _selr_nmath() returns when the library is not found)
function without_libr(f)
    M._selr_nmath()
    old = M._SELR_NMATH[]
    M._SELR_NMATH[] = nothing
    try
        return f()
    finally
        M._SELR_NMATH[] = old
    end
end

@testset "RNmath's qnorm and qchisq are close to the exact quantiles" begin
    for p in (0.001, 0.025, 0.05, 0.1, 0.5, 0.9, 0.995, 1e-20, 1e-300)
        @test isapprox(M.RNmath._qnorm(p, true, false), quantile(Normal(), p); rtol=1e-13, atol=1e-16)
    end
    for p in (0.5, 0.9, 0.95, 0.99, 0.999)
        @test isapprox(M.RNmath.qchisq(p, 1.0), quantile(Chisq(1), p); rtol=1e-12)
    end
end

if NMATH !== nothing
    rq(p) = ccall(NMATH[1], Float64, (Float64, Float64, Float64, Cint, Cint), p, 0.0, 1.0, 1, 0)
    rc(p) = ccall(NMATH[2], Float64, (Float64, Float64, Cint, Cint), p, 1.0, 1, 0)
    @testset "without libR, _selr_qnorm and _selr_qchisq return libR's bits" begin
        rng = MersenneTwister(20261222)
        ps = vcat((1:9999) ./ 10000, rand(rng, 20000), exp10.(-300 .* rand(rng, 10000)), 1 .- exp10.(-15 .* rand(rng, 10000)),
                  [0.001, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 0.9, 0.95, 0.975, 0.99, 0.995, 0.999])
        filter!(p -> 0 < p < 1, ps)
        pc = ps[1:10:end]
        qn(p) = M._selr_qnorm(p, quantile(Normal(), p)); qc(p) = M._selr_qchisq(p, 1.0, quantile(Chisq(1), p))
        withR = (qn.(ps), qc.(pc))                       # libR's values (the caller's own where libR's is not within 1e-10 of it)
        noR = without_libr(() -> (qn.(ps), qc.(pc)))
        @test length(ps) > 49000
        @test all(noR[1] .=== withR[1])
        @test all(noR[2] .=== withR[2])
        @test count(withR[1] .=== rq.(ps)) > 49000 && count(withR[2] .=== rc.(pc)) > 3900      # nearly all are libR's own values
        @test all(M.RNmath._qnorm.(ps, true, false) .=== rq.(ps))                              # and the translations equal libR directly
        @test all(M.RNmath.qchisq.(pc, 1.0) .=== rc.(pc))
    end

    @testset "confint of a selection model is the same to the bit with and without libR" begin
        # the data of test/port/oracle_j28 (escalc values of dat.hackshaw1998 after serialisation)
        txt = read(joinpath(@__DIR__, "oracle_j28", "oracle-j28-selconfint-identical.json"), String)
        vecp(key) = (m = match(Regex("\"$key\":\\[([^\\]]*)\\]"), txt); parse.(Float64, split(m.captures[1], ",")))
        yi = vecp("yi"); vi = vecp("vi"); expected = vecp("random")
        ci() = with_logger(NullLogger()) do
            sel = M.selmodel(M.rma_uni(yi, vi; method="ML"); type="beta")
            vec(M.confint(sel; delta=1).random)
        end
        a = ci()
        b = without_libr(ci)
        @test all(isfinite, a) && all(isfinite, b)
        @test a[1] === b[1] && a[2] === b[2] && a[3] === b[3]
        @test isapprox(b[3], expected[3]; atol=1e-4)          # R: 3.7694675733; NaN before 22 December 2026 without libR
    end
else
    @testset "R's libR is not available here: no reference to compare with" begin
        @test_skip "needs macOS arm64 with R installed"
    end
end
