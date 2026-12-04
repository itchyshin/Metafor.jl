# SPDX-License-Identifier: GPL-2.0-only
# rma_mv: when nlminb reports singular (7) or false (8) convergence, R may stop with an error; this package retries
# with the BFGS + Newton stand-in and must say so with a warning (deliberate difference from R, see COMPATIBILITY.md).
# The warning does not claim that R stops: the fits where R stops and where the warning appears are not the same set.
# A variance component at zero is the usual cause. Which seeds hit code 7 depends on the last bits of the objective,
# so the test scans 60 seeds (on arm64 macOS seeds 7, 23, 31, 38 and 46 of this data generator do; R 5.3-4 on the same
# 60 data sets stops with its convergence error for seeds 7, 42 and 59, so only seed 7 is in both sets) and requires at
# least one warning, and that every warning has the documented text and a fit that used the fallback.
# Run: JULIA_NUM_THREADS=2 julia --project=. test/port/runtests_rma_mv_nlminb_warning.jl
using Test, Logging, Random
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MF = Metafor

function degenerate_fit(seed; k=20, ng=5)
    rng = MersenneTwister(seed)
    vi = 0.05 .+ 0.1 .* rand(rng, k)
    yi = 0.3 .+ sqrt.(vi) .* randn(rng, k)         # no heterogeneity: both variance components go to zero
    D = Dict{Symbol,Any}(:yi => yi, :vi => vi, :cl => repeat(string.("c", 1:ng), inner=k ÷ ng), :id => string.("i", 1:k))
    logger = Test.TestLogger(min_level=Logging.Warn)
    res = with_logger(logger) do
        MF.fit_call(MF.rma_mv, yi, vi; random="~ 1 | cl/id", data=D)
    end
    return res, [string(l.message) for l in logger.logs]
end

@testset "rma_mv: nlminb code 7/8 falls back with a warning" begin
    hits = 0
    for seed in 1:60
        res, msgs = degenerate_fit(seed)
        w = filter(m -> occursin("nlminb reported", m), msgs)
        if isempty(w)
            @test !occursin("after nlminb code", res.opt_res.algorithm)
        else
            hits += 1
            @test length(w) == 1
            @test occursin("singular convergence (code 7)", w[1]) || occursin("false convergence (code 8)", w[1])
            @test occursin("R may stop with an error in this situation", w[1])
            @test occursin("retried with another optimizer", w[1])
            @test occursin("close but not identical", w[1])
            @test !occursin("would raise", w[1])
            @test occursin("fallback BFGS + Newton", w[1])
            @test occursin("after nlminb code", res.opt_res.algorithm)
            @test all(res.sigma2 .< 1e-6)           # the degenerate fit: variance components at zero
        end
    end
    @test hits >= 1
end
