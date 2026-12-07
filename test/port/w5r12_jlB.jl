# SPDX-License-Identifier: GPL-2.0-only
# W5 round 12, cluster jl-B: deparse_formula / update_formula (numbers, %%, strings, non-ASCII names, `(a | g)`, parse errors),
# the order of the stored call (R's match.call()), rtext(summary(x); showfit = false), baujat() of rma.mh / rma.peto fits
# without `tables`, the "Method not available" text of baujat(rma.mv), the class check of plot_selmodel, and the refit of
# confint() / profile() for rma.mv models with gamma2 / phi. Every expected value is R metafor 5.3-4 (R 4.6.0) output of 6 Dec 2026.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/w5r12_jlB.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

quiet(f) = with_logger(f, NullLogger())
emsg(f) = try quiet(f); "no error" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
sameA(got, want) = length(got) == length(want) && all(abs(g - w) <= 1e-12 + 1e-10 * abs(w) for (g, w) in zip(got, want))

const tab = (; ai=[4.0, 6, 3, 62, 33, 180, 8, 505], bi=[119.0, 300, 228, 13536, 5036, 1361, 2537, 87886],
             ci=[11.0, 29, 11, 248, 47, 372, 10, 499], di=[128.0, 274, 209, 12619, 5761, 1079, 619, 87892])
const yi = [0.2, -0.1, 0.5, 0.0, 0.3, -0.2, 0.7, 0.1]; const vi = [0.05, 0.02, 0.07, 0.01, 0.03, 0.04, 0.08, 0.02]

@testset "w5r12 jl-B" begin
    @testset "deparse_formula" begin
        @test MP.deparse_formula("~ x + 1e3") == "~x + 1000"
        @test MP.deparse_formula("~ x + 1e5") == "~x + 1e+05"
        @test MP.deparse_formula("~ x %% 2") == "~x%%2"
        @test MP.deparse_formula("~ \"a\"") == "~\"a\""
        @test MP.deparse_formula("~ größe + alter") == "~größe + alter"
        @test MP.deparse_formula("~ factor(g, levels=c('a','b'))") == "~factor(g, levels = c(\"a\", \"b\"))"
        @test_throws ArgumentError MP.deparse_formula("~ x +")
        @test_throws ArgumentError MP.deparse_formula("~ (x")
    end
    @testset "update_formula" begin
        @test MP.update_formula("~ a | g", "~ .") == "~(a | g)"
        @test MP.update_formula("~ größe", "~ . + alter") == "~größe + alter"
        @test MP.update_formula("~ x", "~ . + factor(g, levels = c('a', 'b'))") == "~x + factor(g, levels = c(\"a\", \"b\"))"
    end
    @testset "stored call is in the order of R's formals" begin
        f = quiet(() -> MP.rma_uni(yi, vi; method="REML", data=Dict{Symbol,Any}(:a => collect(1.0:8)), mods="~ a"))
        @test first.(MP.rcall(f).args) == [:yi, :vi, :mods, :data, :method]
    end
    @testset "print.summary.rma showfit" begin
        f = MP.rma_uni(yi, vi)
        @test occursin("logLik", MP.rtext(MP.summary(f)))
        @test !occursin("logLik", MP.rtext(MP.summary(f); showfit=false))
        @test !occursin("logLik", MP.rtext(f))
    end
    @testset "baujat" begin
        mh = MP.rma_mh(; tab...); pe = MP.rma_peto(; tab...)
        @test sameA(MP.baujat(mh; draw=false).x, [0.59017980010829, 6.76491935207291, 1.89679476428117, 46.9727769559010,
                                                  1.30579865265046, 23.1173881389405, 5.86813371798101, 60.3175864077829])
        @test sameA(MP.baujat(pe; draw=false).x, [0.514792807479298, 7.049559015001116, 1.905707883400441, 48.037445025920775,
                                                  1.357871722783695, 22.627197610266450, 9.038164872020360, 60.125223487362369])
        @test MP.baujat(MP.rma_uni(yi, vi); draw=false, progbar=false).x isa AbstractVector
        mv = quiet(() -> MP.rma_mv(yi, vi; random="~ 1 | g", data=Dict{Symbol,Any}(:g => 1:8)))
        @test emsg(() -> MP.baujat(mv)) == "Method not available for objects of class \"rma.mv\"."
    end
    @testset "plot_selmodel class check" begin
        @test emsg(() -> MP.plot_selmodel(MP.rma_uni(yi, vi))) == "Argument 'x' must be an object of class \"rma.uni.selmodel\"."
    end
    @testset "rma.mv with gamma2 / phi: refit of confint() and profile()" begin
        kon = MP.read_metadat("dat.konstantopoulos2011")
        d = (district=Int.(kon.district), school=Int.(kon.school), year=Int.(kon.year), yi=Float64.(kon.yi), vi=Float64.(kon.vi))
        g = quiet(() -> MP.rma_mv(d.yi, d.vi; random=["~ factor(school) | district", "~ factor(school) | year"], data=d, subset=d.district .< 40))
        ci = quiet(() -> MP.confint(g; gamma2=1))
        @test abs(ci.random[1, 3] - 0.502137891750446) < 1e-6                       # R: gamma^2 upper bound
        pr = quiet(() -> MP.profile(g; gamma2=1, steps=4, plot=false, progbar=false))
        @test all(abs.(pr.ll .- [-1.63513118779, -2.01218409064, -2.26737886631, -2.46291983220]) .< 1e-6)
    end
end
