# SPDX-License-Identifier: GPL-2.0-only
# emmprep() for rma.mh and rma.peto fits (16 Dec 2026). R 4.6.0 / metafor 5.3-4 / emmeans 2.0.3, live:
#   x <- rma.mh(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "RR")     (and rma.peto(...))
#   g <- emmprep(x): the coefficient handed to qdrg() has the name NA (rma.mh and rma.peto have no coefficient names), so the
#   grid is degenerate: g@bhat = NA, g@V is 0 x 0, g@linfct = 1, one grid row (variable "1"), g@misc$tran = "log"; the
#   data handed to qdrg() has the 13 rows of dat.bcg, df = Inf, sigma = 0, coef and vcov as in the fit.
#   summary(emmeans(g, ~1)): emmean 0, SE 0, df Inf, limits 0, 0; with type = "response": response 1, SE 0, limits 1, 1.
# The NA coefficient NAME is an R fault (ruling of the owner, rule R2); the port keeps "(Intercept)" in g.names.
# Not part of test/runtests.jl. Run: OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_mhfix_emmprep.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())

b = MP.load_dataset("dat.bcg")
fits = Dict(
    "mh" => (quiet(() -> MP.rma_mh(ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg, data=b, measure="RR")), -0.45370960468375404, 0.0015474284323668088),
    "peto" => (quiet(() -> MP.rma_peto(ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg, data=b)), -0.47444631094063655, 0.0016531608469998287))
@testset "emmprep: rma.$k gives R's degenerate grid" for k in ("mh", "peto")
    x, coef, vcov = fits[k]
    g = MP.emmprep(x)
    @test g isa MP.EmmGrid
    @test g.tran == "log"
    @test g.names == ["(Intercept)"]                          # R2: R's NA name is not copied
    @test g.call.coef ≈ [coef] atol = 1e-12
    @test g.call.vcov ≈ fill(vcov, 1, 1) atol = 1e-14
    @test g.call.df == Inf && g.call.sigma == 0.0
    @test length(first(values(g.call.data))) == 13
    @test [p.first for p in g.levels] == ["1"] && g.levels[1].second == [1.0]
    @test g.linfct == ones(1, 1)
    @test isnan(g.bhat[1]) && size(g.V) == (0, 0)             # R: g@bhat NA, g@V 0 x 0
    s = quiet(() -> MP.emmeans(g, "~1"))
    @test s["emmean"] == [0.0] && s["SE"] == [0.0] && s["asymp.LCL"] == [0.0] && s["asymp.UCL"] == [0.0] && s["df"] == [Inf]
    r = quiet(() -> MP.emmeans(g, "~1"; type="response"))
    @test r["response"] == [1.0] && r["SE"] == [0.0] && r["asymp.LCL"] == [1.0] && r["asymp.UCL"] == [1.0]
end
