# SPDX-License-Identifier: GPL-2.0-only
# Small user-facing differences from metafor 5.3-4 (round 2); expected values and texts are from R.
# Run: julia --project=. test/port/runtests_small2.jl   (from the Julia worktree root)
using Test, DataFrames
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

@testset "stored factor levels survive dropmissing" begin
    d = DataFrames.dropmissing(MP.load_dataset("dat.mccurdy2020"), :gen_difficulty)   # levels: low, high (R factor order)
    r = MP.rma_uni(:yi, :vi; mods="~ gen_difficulty", data=d)
    @test r.coefnames[2] == "gen_difficultyhigh"
end

@testset "cumul(order = <factor>) sorts by the level codes" begin
    d = MP.load_dataset("dat.spooner2002")
    e = MP.escalc("MD"; m1i=d.Me, m2i=d.Mc, sd1i=d.Se, sd2i=d.Sc, n1i=d.Ne, n2i=d.Nc, data=d)
    r = MP.rma_uni(e.yi, e.vi)
    f = MP.EsFactor(["Children", "Adults"], Union{Missing,String}[x for x in d.agegroup])
    c = MP.cumul(r; order=f)
    @test collect(c.ids) == collect(1:17)                              # R: Children (code 1) first, data order kept
    @test isapprox(c.estimate[1:3], [-7.23, -7.07041882380987, -11.08867184591402]; rtol=1e-10)
    @test isapprox(c.estimate[end], -15.64702204232798; rtol=1e-10)
    cc = MP.cumul(r; order=f, collapse=true)
    @test collect(cc.slab) == ["Children", "Adults"]
    # a plain character vector sorts alphabetically (R: character order)
    c2 = MP.cumul(r; order=d.agegroup)
    @test c2.ids[1] == 12
end

@testset "rma_mh() / rma_peto(): slab given as a column of data" begin
    b = MP.load_dataset("dat.bcg")
    b[!, :lab] = string.(b.author, " ", Int.(b.year))
    r = MP.rma_mh(ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=b, slab=:lab)
    @test r.slab[1:2] == ["Aronson 1948", "Ferguson & Simes 1949"]
    @test !r.slab_null
    p = MP.rma_peto(ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=b, slab=:lab)
    @test p.slab[1:2] == ["Aronson 1948", "Ferguson & Simes 1949"]
    # a vector still works
    @test MP.rma_mh(ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg, slab=b.lab).slab == r.slab
end
