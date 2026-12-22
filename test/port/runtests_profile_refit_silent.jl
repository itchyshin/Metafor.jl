# SPDX-License-Identifier: GPL-2.0-only
# profile() of an rma_uni or rma_mv fit gives no warnings from its refits.
#
# R refits the model at each point with try(suppressWarnings(...)), so a warning that the original fit gave (here
# "Ratio of largest to smallest sampling variance extremely large.") is not repeated by profile(). The port repeated
# it once for each refit.
#
# Reference: profile_refit_silent_r_22dec.tsv, R 4.6.0 with metafor 5.3-4 on macOS arm64. The log-likelihoods are
# compared at 1e-12 relative.
using Test, Logging
using Metafor

struct _ProfSilentLog <: AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::_ProfSilentLog) = Logging.Warn
Logging.shouldlog(::_ProfSilentLog, a...) = true
Logging.handle_message(l::_ProfSilentLog, level, msg, a...; kw...) = (push!(l.msgs, string(msg)); nothing)

@testset "profile(): no warnings from the refits, against R" begin
    y = [0.3, 0.1, 0.5, -0.2, 0.4, 0.25]; v = [1e-9, 0.04, 0.03, 0.05, 1e4, 0.02]
    f, fm, fd, g = with_logger(NullLogger()) do
        rma(y, v), rma(y, v; method="ML"), rma(y, v; method="DL"), rma_mv(y, v; random="~ 1 | id", data=(id=1:6,))
    end
    calls = Dict("uni.reml.xlim" => () -> profile(f; xlim=[0, 1], steps=5), "uni.ml.xlim" => () -> profile(fm; xlim=[0, 1], steps=5),
                 "uni.dl.xlim" => () -> profile(fd; xlim=[0, 1], steps=5), "mv.xlim" => () -> profile(g; sigma2=1, xlim=[0, 1], steps=5))
    n = 0
    for line in eachline(joinpath(@__DIR__, "profile_refit_silent_r_22dec.tsv"))
        startswith(line, "#") && continue
        id, vals, w = split(line, '\t'); n += 1
        lg = _ProfSilentLog(String[])
        q = with_logger(lg) do; calls[id](); end
        @testset "$id" begin
            @test w == "[W: ]"
            @test isempty(lg.msgs)
            @test isapprox(Float64.(q.ll), parse.(Float64, split(vals)); rtol=1e-12)
        end
    end
    @test n == 4
    # with the default range (from confint()) R gives no warning either
    lg = _ProfSilentLog(String[])
    with_logger(lg) do; profile(f; steps=5); end
    @test isempty(lg.msgs)
end
