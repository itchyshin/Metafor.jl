# SPDX-License-Identifier: GPL-2.0-only
# Phase 2 fix lane 2 (3 Dec 2026): differences from R metafor 5.3-4 found by the Phase 2 plots record (funnel, baujat,
# plot.infl, qqnorm, cumulative forest). Every expected value or text below was produced by R 5.3-4 (R 4.6.0, arm64) with
# the call given in the comment; the plot functions were traced (the arguments R hands to plot(), axis(), ...).
# Run: julia --project=<environment with DataFrames, Distributions, JSON> test/port/runtests_w5_jlfix2.jl   (from the worktree root)

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

function errtext(f)
    try
        f()
        return ""
    catch e
        return replace(e isa Union{ErrorException,ArgumentError} ? e.msg : sprint(showerror, e), r"\s+" => " ")
    end
end
quiet(f) = with_logger(f, NullLogger())
callnamed(tr, nm) = [c for c in tr if c.fn == nm]

yi = [.3, .5, -.1, .2, .4]; vi = [.04, .09, .05, .02, .06]
res = quiet(() -> MP.rma_uni(yi, vi; method="DL", measure="RR"))

@testset "w5 jlfix2" begin

@testset "funnel: atransf given as a string" begin
    # R: funnel(res, atransf = "exp")  -- match.fun is not used: the tick labels stay untransformed, the label says "Transformed"
    f = quiet(() -> MP.funnel_trace(res; atransf="exp"))
    pl = callnamed(f.trace, "plot")[1]
    @test pl.args["xlab"] == "Transformed Log Risk Ratio"
    ax = callnamed(f.trace, "axis")
    @test ax[2].args["labels"] == ["-0.4", "-0.2", "0", "0.2", "0.4", "0.6", "0.8"]
    # a function still transforms the labels and gives R's "(log scale)" label
    f2 = quiet(() -> MP.funnel_trace(res; at=[0, 1], atransf=exp, xlim=[-1.0]))
    @test callnamed(f2.trace, "plot")[1].args["xlab"] == "Risk Ratio (log scale)"
end

@testset "funnel: length-1 xlim with at" begin
    # R: funnel(res, at = c(0, 1), atransf = exp, xlim = -1)   -> xlim c(-1, 1), tick labels "1" "2.72"
    f = quiet(() -> MP.funnel_trace(res; at=[0, 1], atransf=exp, xlim=[-1.0]))
    @test f.xlim == [-1.0, 1.0]
    @test callnamed(f.trace, "axis")[2].args["labels"] == ["1", "2.72"]
end

@testset "funnel.default has no measure argument" begin
    # R: funnel.default(yi, vi, measure = "RR")  -> xlab "Observed Outcome"
    g = quiet(() -> MP.funnel_default_trace(yi; vi=vi, measure="RR"))
    @test callnamed(g.trace, "plot")[1].args["xlab"] == "Observed Outcome"
    # the measure of an escalc object (R: attr(yi, "measure")) still labels the axis
    g2 = quiet(() -> MP.funnel_default_trace(yi; vi=vi, yi_measure="RR"))
    @test callnamed(g2.trace, "plot")[1].args["xlab"] == "Log Risk Ratio"
end

ZT = (ai=[12, 0, 5, 30, 0, 7, 3, 20.0], bi=[88, 40, 0, 70, 25, 93, 47, 80.0], ci=[8, 3, 0, 20, 0, 0, 6, 25.0], di=[92, 47, 55, 80, 30, 100, 44, 75.0])

@testset "baujat on rma.mh / rma.peto with a double-zero study" begin
    # R: baujat(rma.mh(ai, bi, ci, di, measure = "OR"))  returns 8 points; the double-zero study (5) has x = NA, y = 0
    zmh = quiet(() -> MP.rma_mh(; ZT..., measure="OR"))
    b = quiet(() -> MP.baujat(zmh; tables=ZT, draw=false))
    @test length(b.x) == 8 && length(b.y) == 8
    @test b.x[[1, 2, 3, 4, 6, 7, 8]] ≈ [0.0592750569206763, 1.92680043888634, 10.9272555594418, 0.38530830104465, 2.78041675665569, 2.19248251877784, 3.32599099431528] rtol = 1e-9
    @test isnan(b.x[5])
    @test b.y ≈ [0.010786357562875, 0.0873275723392538, 0.552784329235301, 0.180174518701483, 0, 0.318941012138218, 0.181827951541623, 1.48658040661861] rtol = 1e-9 atol = 1e-12
    @test b.ids == collect(1:8)
    # R: baujat(rma.peto(ai, bi, ci, di))
    zp = quiet(() -> MP.rma_peto(; ZT...))
    bp = quiet(() -> MP.baujat(zp; tables=ZT, draw=false))
    @test length(bp.x) == 8 && isnan(bp.x[5])
    @test bp.y ≈ [0.00693362986562659, 0.0941794879203801, 0.730522588415357, 0.15305645112026, 0, 0.325134817528536, 0.195458311845176, 1.66940509505097] rtol = 1e-9 atol = 1e-12
end

@testset "baujat and plot.infl: limits that are not finite" begin
    # R: baujat(rma(c(1.3,-.9,.4,2.2,-1.1,.1), c(.04,0,.05,.02,.06,.03), method="FE", weighted=FALSE))
    r0 = quiet(() -> MP.rma_uni([1.3, -.9, .4, 2.2, -1.1, .1], [.04, 0, .05, .02, .06, .03]; method="FE", weighted=false))
    @test errtext(() -> quiet(() -> MP.baujat(r0; draw=false))) == "need finite 'xlim' values"
    # R: k = 3 with a moderator, baujat() and plot(influence(.), plotdfbs = TRUE)
    k3 = quiet(() -> MP.rma_uni([.3, .5, -.1], [.04, .09, .05]; method="DL", mods="~x", data=(x=[1.0, 2, 4],)))
    @test errtext(() -> quiet(() -> MP.baujat(k3; draw=false))) == "need finite 'ylim' values"
    @test errtext(() -> quiet(() -> MP.plot_infl(MP.influence(k3); plotdfbs=true))) == "need finite 'ylim' values"
end

@testset "plot.infl: slab.style outside 1:3" begin
    # R: plot(influence(res), slab.style = 5) draws; ids is NULL, so axis(labels = NULL)
    p = quiet(() -> MP.plot_infl(MP.influence(res); slab_style=5))
    ax = callnamed(p.trace, "axis")
    @test length(ax) == 8 && all(a -> get(a.args, "labels", nothing) === nothing, ax)
end

@testset "qqnorm: type" begin
    # R: qqnorm(res, type = "foo")
    @test errtext(() -> quiet(() -> MP.qqnorm(res; type="foo", envelope=false, draw=false))) == "'arg' should be one of “rstandard”, “rstudent”"
    @test errtext(() -> quiet(() -> MP.qqnorm(res; type=:foo, envelope=false, draw=false))) == "'arg' should be one of “rstandard”, “rstudent”"
    @test length(quiet(() -> MP.qqnorm(res; type="rstudent", envelope=false, draw=false)).x) == 5
end

@testset "cumulative forest: digits as double or integer" begin
    # R: forest(cumul(res, order = order(yi)), digits = 3) keeps trailing zeros ("-1.000"); digits = 3L drops them ("-1")
    cu = quiet(() -> MP.cumul_plot_data(res; order=sortperm(yi)))
    ax(d) = callnamed(quiet(() -> MP.forest_cumul_trace(cu; digits=d)).trace, "axis")[end].args["labels"]
    @test ax(3.0) == ["-1.000", "-0.500", "0.000", "0.500", "1.000"]
    @test ax(3) == ["-1", "-0.5", "0", "0.5", "1"]
end

end
