# SPDX-License-Identifier: GPL-2.0-only
using DelimitedFiles, Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))

function read_parameters(path)
    rows = split.(readlines(path), ',')
    return Dict(Symbol(row[1]) => parse.(Float64, row[2:end]) for row in rows)
end

@testset "sp-SPEXP-2groups on identical recorded inputs" begin
    if Metafor.MvROrder.ON[]
        fixture = joinpath(@__DIR__, "oracle_sp_spexp_identical")
        values, _ = readdlm(joinpath(fixture, "input.csv"), ','; header=true)
        px, py, g2, yi, vi = eachcol(values)
        data = (px=Float64.(px), py=Float64.(py), g2=Int.(g2))
        fixed = read_parameters(joinpath(fixture, "fixed.csv"))

        for mode in ("fixed", "free")
            @testset "$mode" begin
                parameters = mode == "fixed" ? fixed : (;)
                fit = Metafor.rma_mv(Float64.(yi), Float64.(vi); data,
                    random="~px + py | g2", struct_="SPEXP", parameters...)
                expected = read_parameters(joinpath(fixture, "expected-$mode.csv"))
                for field in sort!(collect(keys(expected)))
                    actual = field == :ll ? fit.fit_stats.REML[1] : getproperty(fit, field)
                    actual = actual isa Number ? [actual] : vec(collect(actual))
                    # Match the legacy sp-SPEXP-2groups bounds, including its range override.
                    rtol, atol = field == :rho ? (5.4e-6, 1e-8) :
                        mode == "fixed" ? (1e-8, 1e-10) : (1e-6, 1e-8)
                    @testset "$field" begin
                        @test length(actual) == length(expected[field])
                        @test all(isapprox(a, b; rtol, atol)
                            for (a, b) in zip(actual, expected[field]))
                    end
                end
            end
        end
    else
        @test_skip Metafor.MvROrder.ON[]
    end
end
