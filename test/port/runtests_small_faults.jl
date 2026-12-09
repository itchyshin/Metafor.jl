# SPDX-License-Identifier: GPL-2.0-only
# Small user-facing differences from metafor 5.3-4; expected values and texts are from R.
# Run: julia --project=. test/port/runtests_small_faults.jl   (from the Julia worktree root)
using Test, DataFrames
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

@testset "as_data_frame of influence()" begin
    d = MP.load_dataset("dat.bcg")
    e = MP.escalc("RR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg)
    x = MP.influence(MP.rma_uni(e.yi, e.vi))
    # R: as.data.frame() has no method for class "infl.rma.uni"; its parts x$inf and x$dfbs are list.rma objects
    msg = try; MP.as_data_frame(x); ""; catch err; sprint(showerror, err); end
    @test occursin("cannot coerce class ‘\"infl.rma.uni\"’ to a data.frame", msg)
    @test size(MP.as_data_frame(x.inf)) == (13, 9)
end

@testset "factor levels of bundled datasets in fits" begin
    near(r, v) = isapprox(vec(r.beta), v; rtol=1e-6)
    d = MP.load_dataset("dat.anker2025")          # 'size' is a factor in R with levels small, large
    fit(; kw...) = MP.rma_uni(Symbol("total.logrr"), nothing; sei=Symbol("total.se"), mods="~size", data=d, kw...)
    r = fit()
    @test r.coefnames == ["intrcpt", "sizelarge"]
    @test near(r, [-0.6989121, 0.5367461])
    @test near(fit(subset=[true, true, true, true, true, false]), [-0.6991709, 0.5473587])

    nd = MP.load_dataset("dat.nissen2007")        # 'type' is a factor, 'phase' an ordered factor
    n = MP.escalc("RD"; ai=Symbol("treat.infarction"), n1i=Symbol("treat.total"), ci=Symbol("cont.infarction"),
                  n2i=Symbol("cont.total"), data=nd)
    r = MP.rma_uni(:yi, :vi; mods="~type", data=n)
    @test r.coefnames == ["intrcpt", "typeadditional phase II-IV", "typerecent randomized"]
    @test near(r, [-0.000529447, 0.0009903623, 0.003154165])
    r = MP.rma_uni(:yi, :vi; mods="~phase", data=n)
    @test r.coefnames == ["intrcpt", "phase.L", "phase.Q"]
    @test near(r, [-0.0009699667, 0.004913935, -0.0006992777])
    @test MP.rma_uni(:yi, :vi; slab=:phase, data=n).slab[1:3] == ["III.1", "III.2", "III.3"]
    # the labels are unchanged
    @test n.phase[1:2] == ["III", "III"] && count(==("IV"), n.phase) == count(==("IV"), nd.phase)

    # 'alloc' is a character column in R: alphabetical reference level
    b = MP.load_dataset("dat.bcg")
    e = MP.escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=b)
    r = MP.rma_uni(:yi, :vi; mods="~alloc", data=e)
    @test r.coefnames == ["intrcpt", "allocrandom", "allocsystematic"]
    @test near(r, [-0.51795581, -0.44781822, 0.08903815])

    # values outside the stored levels (an edited column): the stored levels are disregarded
    d2 = copy(d); d2[!, :size] = ["a", "a", "b", "b", "b", "b"]
    DataFrames.colmetadata!(d2, :size, "levels", ["small", "large"]; style=:note)
    r = MP.rma_uni(Symbol("total.logrr"), nothing; sei=Symbol("total.se"), mods="~size", data=d2)
    @test r.coefnames == ["intrcpt", "sizeb"]
end
