# SPDX-License-Identifier: GPL-2.0-only
using DelimitedFiles, Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))

function read_parameters(path)
    rows = split.(readlines(path), ',')
    return Dict(Symbol(row[1]) => parse.(Float64, row[2:end]) for row in rows)
end

@testset "two-UN-HCS on identical recorded inputs" begin
    if Metafor.MvROrder.ON[]
        fixture = joinpath(@__DIR__, "oracle_two_un_hcs_identical")
        values, _ = readdlm(joinpath(fixture, "input.csv"), ','; header=true)
        study, outc, grp, yi, vi = eachcol(values)
        data = (study=Int.(study), outc=String.(outc), grp=String.(grp))
        fixed = read_parameters(joinpath(fixture, "fixed.csv"))

        for mode in ("fixed", "free")
            @testset "$mode" begin
                parameters = mode == "fixed" ? fixed : (;)
                fit = Metafor.rma_mv(Float64.(yi), Float64.(vi); data,
                    random=["~outc | study", "~outc | grp"], struct_=["UN", "HCS"], parameters...)
                expected = read_parameters(joinpath(fixture, "expected-$mode.csv"))
                for field in sort!(collect(keys(expected)))
                    actual = field == :ll ? fit.fit_stats.REML[1] : getproperty(fit, field)
                    actual = actual isa Number ? [actual] : vec(collect(actual))
                    @testset "$field" begin
                        @test length(actual) == length(expected[field])
                        @test all(isapprox(a, b; rtol=1e-8, atol=1e-10)
                            for (a, b) in zip(actual, expected[field]))
                    end
                end
            end
        end
    else
        @test_skip Metafor.MvROrder.ON[]
    end
end
