# SPDX-License-Identifier: GPL-2.0-only
# The lower bound that commit 37388a86 (21 December 2026) took out of runtests_sel_rorder.jl, as its own test.
#
# "selmodel R-order: switch scope" had `@test 1e-6 < r0 < 1e-4`, where r0 is the distance from R of the standard error of
# beta of the logistic selection model on the BCG data when the R-order path is switched off. The lower bound failed with
# Julia 1.10 (r0 = 2.4e-7 there, 1.3e-5 with Julia 1.13), so it was replaced by checks of the switch state and of
# `f0.se[1] !== f1.se[1]`. What the lower bound protected and those checks do not: that the portable path gives a
# measurably different number from R's on this flat likelihood, so that the bitwise match with the switch on is the work
# of the R-order path and not something the portable path would give by itself. A switch that changed only the last bit
# would pass the replacement checks.
# This file restores it: the original bound on Julia 1.11 and later, and for Julia 1.10 the bound that its measured
# distance allows (1e-7 < r0; measured 2.4e-7), both far above the last bit (1e-16). It also holds the distance of the
# switched-on fit at exactly zero.
# Runs where the R-order path exists (macOS arm64 with R's libraries); elsewhere there is no switched-on fit to compare.
using Test, Logging
using Metafor
const MG = Metafor
const GDIR = joinpath(@__DIR__, "oracle_sel_rorder")
ghx(s) = s == "NA" ? NaN : parse(Float64, s)

@testset "selmodel R-order: the switched-off fit is measurably away from R, the switched-on fit is R's" begin
    if Sys.isapple() && Sys.ARCH === :aarch64 && MG.MvROrder.available()
        O = Dict{Tuple{String,String},Vector{Float64}}()
        for l in readlines(joinpath(GDIR, "fits.tsv"))
            c = split(l, '\t'); O[(String(c[1]), String(c[2]))] = ghx.(split(c[3], ','))
        end
        rows = [split(l, '\t') for l in readlines(joinpath(GDIR, "data-bcg.tsv"))]      # yi, vi, moderator; hexadecimal
        yi = ghx.(getindex.(rows, 1)); vi = ghx.(getindex.(rows, 2))
        fit() = with_logger(NullLogger()) do
            MG.selmodel(MG.rma(yi, vi; method="REML"); type="logistic")       # case bcg_logistic of make_sel_rorder.R
        end
        was = MG.SelROrder.ON[]
        try
            MG.sel_rorder!(false); f0 = fit()
            MG.sel_rorder!(true); f1 = fit()
            want = O[("bcg_logistic", "se")][1]
            r0 = abs(f0.se[1] - want) / want
            r1 = abs(f1.se[1] - want) / want
            @info "distance from R of se(beta), logistic model on the BCG data" switched_off=r0 switched_on=r1 julia=VERSION
            @test r1 == 0
            if VERSION >= v"1.11"
                @test 1e-6 < r0 < 1e-4          # the bound as it stood before commit 37388a86
            else
                @test 1e-7 < r0 < 1e-4          # Julia 1.10: measured 2.4e-7
            end
        finally
            MG.sel_rorder!(was)
        end
    else
        @info "selmodel R-order path does not exist here: nothing to compare"
        @test_skip false
    end
end
