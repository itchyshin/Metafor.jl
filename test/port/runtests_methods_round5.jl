# SPDX-License-Identifier: GPL-2.0-only
# Round 5 method and text differences from R 5.3-4 (each case was run in R 5.3-4 on 22 December 2026).
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
quiet(f) = with_logger(f, NullLogger())
dat = Metafor.load_dataset("dat.bcg"); tab = (ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg)
es = escalc("RR"; tab...)
const ARM = Sys.isapple() && Sys.ARCH === :aarch64

@testset "1 rstudent / cooks.distance / dfbetas of rma.uni: 'cluster' is an extra argument" begin
    res = rma_uni(es.yi, es.vi)
    # R: rstudent(res, cluster=cl) warns "Extra argument ('cluster') disregarded." and gives the usual result
    r0 = rstudent(res); c0 = cooks_distance(res); d0 = dfbetas(res)
    r1 = @test_logs (:warn, "Extra argument ('cluster') disregarded.") rstudent(res; cluster=1:13)
    c1 = @test_logs (:warn, "Extra argument ('cluster') disregarded.") cooks_distance(res; cluster=1:13)
    d1 = @test_logs (:warn, "Extra argument ('cluster') disregarded.") dfbetas(res; cluster=1:13)
    @test r1.resid == r0.resid && r1.se == r0.se && r1.z == r0.z
    @test c1 == c0
    @test d1["intrcpt"] == d0["intrcpt"]
    # call order is kept; R: rstudent(res, parallel="no", ncpus=2, cluster=1) -> 'parallel', 'ncpus', 'cluster'
    @test_logs (:warn, "Extra arguments ('parallel', 'ncpus', 'cluster') disregarded.") rstudent(res; parallel="no", ncpus=2, cluster=1)
    @test_logs (:warn, "Extra argument ('foo') disregarded.") cooks_distance(res; foo=1)
    @test_logs (:warn, "Extra arguments ('cluster', 'foo') disregarded.") influence(res; cluster=1:13, foo=2)
end

@testset "2 permutest of a location-scale fit: no Hessian gives NaN, not 0" begin
    # R 5.3-4: rma(yi, vi, mods=~ablat, scale=~ablat) on the first four rows of dat.bcg (RR); permutest(exact=TRUE)
    # gives pval 0.9047619 0.1428571, QMp 0.1428571, pval.alpha NaN NaN, QSp NaN (se.alpha is NA: the Hessian is not invertible)
    dd = (yi=es.yi[1:4], vi=es.vi[1:4], ablat=Float64.(dat.ablat[1:4]))
    f = quiet(() -> rma_uni(dd.yi, dd.vi; mods="~ablat", scale="~ablat", data=dd))
    p = permutest(f; exact=true, progbar=false)
    @test all(isnan, f.zval_alpha)
    @test p["pval"] ≈ [19/21, 1/7] atol = 1e-14
    @test p["QMp"] ≈ 1/7 atol = 1e-14
    @test length(p["pval.alpha"]) == 2 && all(isnan, p["pval.alpha"])
    @test isnan(p["QSp"])
end
