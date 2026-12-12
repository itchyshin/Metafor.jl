# SPDX-License-Identifier: GPL-2.0-only
# j28: reporter() names the measure as R does (here PLO: 'the log odds'), not 'the outcome'. Oracle: real R metafor 5.3-4,
# oracle_j28/make_reporter_plo.R (seed 2812; PLO, OR, RR). R's results text pluralises PLO as 'log oddss' (an R fault, whose
# copying is a user decision); that one token is normalised in the R line before comparing.
# Run: julia --project=. test/port/runtests_j28_reporter_measure_label.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j28", "reporter_plo.json"))
@testset "reporter measure label" begin
    for m in ("PLO", "OR", "RR")
        c = O[m]
        yi = Float64.(c["yi"]); vi = Float64.(c["vi"])
        x = with_logger(NullLogger()) do; Metafor.rma_uni(yi, vi; measure=m, method="REML"); end
        td = mktempdir()
        with_logger(NullLogger()) do
            Metafor.reporter(x; dir=td, open=false, verbose=false, call="rma(yi, vi)")
        end
        f = first(filter(p -> endswith(lowercase(p), ".rmd"), readdir(td; join=true)))
        pl = readlines(f)
        pick(ls, rx) = first(filter(l -> occursin(rx, l), ls))
        rl = c["lines"]
        @testset "$m methods" begin
            @test occursin(r"using the [a-z ]+ as the outcome measure\. ", pick(pl, "outcome measure"))
            @test match(r"using the ([a-z ]+) as the outcome measure", pick(pl, "outcome measure"))[1] ==
                  match(r"using the ([a-z ]+) as the outcome measure", pick(rl, "outcome measure"))[1]
        end
        @testset "$m results" begin
            norm(s) = replace(s, "log oddss" => "log odds")
            g(ls, rx) = match(rx, norm(pick(ls, "ranged")))
            @test g(pl, r"The observed ([a-z ]+?)s? ranged")[1] == g(rl, r"The observed ([a-z ]+?)s? ranged")[1]
            @test match(r"estimated average ([a-z ]+) based", pick(pl, "estimated average"))[1] ==
                  match(r"estimated average ([a-z ]+) based", pick(rl, "estimated average"))[1]
        end
    end
end
