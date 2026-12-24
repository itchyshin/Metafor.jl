# SPDX-License-Identifier: GPL-2.0-only
# Differences found by the comparisons of December 2026; every expected value is what R 5.3-4 gives.
using Test, Logging
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
const M3 = Main.Metafor
q(f) = with_logger(f, NullLogger())

@testset "R behaviour: result containers and small methods" begin
    bcg = M3.load_dataset("dat.bcg")
    d = M3.escalc("RR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, data=bcg)
    yi = Float64.(collect(d.yi)); vi = Float64.(collect(d.vi)); ab = Float64.(bcg.ablat)

    @testset "fsn: method is NA, not absent, without a model" begin
        f = M3.fsn(yi; vi=vi)
        @test f["method"] === missing
    end
    @testset "leave1out of rma.mh lists R's elements only" begin
        l = M3.leave1out(M3.rma_mh(; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, measure="OR"))
        @test !(:method in propertynames(l)) && !(:test in propertynames(l))
        @test l.method == "FE"
    end
    @testset "profile with a zero sampling variance" begin
        x = q(() -> M3.rma_uni([0.3, 0.5, -0.1, 0.2, 0.4, 0.1], [0.04, 0, 0.05, 0.02, 0.06, 0.03]))
        p = q(() -> M3.profile(x; xlim=[0, 1], steps=7, plot=false))
        @test isnan(p["ll"][1]) && isapprox(p["ll"][2], -1.1499426318149597; rtol=1e-10)
        @test !haskey(p, "warnings") && p.warnings == String[]
    end
    @testset "one row with drop=true is a list" begin
        r = M3.rsubset(d, 2, ["yi", "vi"]; drop=true)
        @test r isa M3.RList
        @test r.names == ["yi", "vi"] && r[1] ≈ -1.5853886572014306 && r[2] ≈ 0.19458112139814385
    end
    @testset "influence print follows the width" begin
        x = M3.rma_uni(yi, vi; mods=reshape(ab, :, 1))
        i = M3.influence(x)
        old = M3.rwidth(40); t = M3.rtext_infl(i); M3.rwidth(old)
        @test occursin("rstudent  dffits cook.d  cov.r", t) && !occursin("cov.r tau2.del", t)
    end
    @testset "funnel takes type as a string" begin
        x = M3.rma_uni(yi, vi; mods=reshape(ab, :, 1))
        @test M3.funnel(x; type="rstudent", draw=false).x == M3.funnel(x; type=:rstudent, draw=false).x
    end
    @testset "vif of rma.glmm has a vif element" begin
        g = M3.rma_glmm(; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, measure="OR", mods="~ ablat + year", data=bcg)
        v = M3.vif(g)
        @test haskey(v, "vif") && length(M3.as_data_frame(v).rownames) == 2
    end
    @testset "predict of rma.mv: tau2.level column and na.exclude" begin
        yn = Vector{Union{Missing,Float64}}(yi); yn[7] = missing
        dd = (; trial=collect(1:13), ablat=ab, yi=yn, vi=vi)
        m = q(() -> M3.rma_mv(yn, vi; mods="~ ablat", random="~ 1 | trial", data=dd, na_action="na.exclude"))
        p = M3.predict(m; na_action="na.exclude")
        @test length(p.pred) == 13 && isnan(p.pred[7]) && isnan(p.se[7]) && !isnan(p.pred[8])
        out = repeat(1:2, 13)
        dm = (; trial=repeat(1:13; inner=2), outcome=ifelse.(out .== 1, "a", "b"), yi=[yi[(i + 1) ÷ 2] + 0.1 * (out[i] == 2) * sin(i) for i in 1:26], vi=[vi[(i + 1) ÷ 2] for i in 1:26])
        u = q(() -> M3.rma_mv(dm.yi, dm.vi; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=dm))
        @test "tau2.level" in names(M3.as_data_frame(M3.predict(u)))
    end
    @testset "addpoly of rma.mv" begin
        m = M3.rma_mv(yi, vi; random="~ 1 | trial", data=(; trial=collect(1:13)))
        r = M3.addpoly_rma(m; row=-2, rec=M3.Recorder())
        @test r !== nothing
    end
end

@testset "addpoly generic and several tau^2 levels" begin
    d = M3.load_dataset("dat.berkey1998")
    sub = filter(:outcome => o -> String(o) in ("PD", "AL"), d)
    m = M3.rma_mv(sub.yi, sub.vi; random="~ outcome | trial", struct_="UN", data=sub)
    @test_throws ErrorException M3.addpoly(m)
    @test hasmethod(M3.addpoly, Tuple{M3.RmaGlmm})
end
