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

@testset "3 dfbetas of rma.mv: clusters that cannot be refitted, na.action, column order" begin
    # R 5.3-4 (same data, set out in r3d.R of the evidence folder): rma.mv(yi, vi, mods = ~f, random = ~1 | g) with a factor f
    # that is constant within each cluster g. Every leave-one-cluster-out model loses a level, so every cluster gives one NA;
    # rbind() then has one column and dfbetas(res, cluster = g) stops with the error below (na.omit); with na.exclude it
    # returns a 4 x 4 matrix of NA; with na.fail it stops with "object 'out' not found".
    d = (yi=[0.35,-0.12,0.88,0.41,-0.27,0.64,0.05,-0.46,0.72,0.19,0.93,-0.08],
         vi=[0.12,0.2,0.15,0.1,0.25,0.18,0.3,0.22,0.14,0.16,0.11,0.27], g=repeat(1:4, inner=3),
         f=repeat(["a","b","c","d"], inner=3), f3=["a","b","c","a","b","c","a","b","c","d","d","d"],
         x=[0.1,-0.5,0.3,1.2,-0.7,0.4,0.9,-1.1,0.2,0.6,-0.3,0.8])
    fit(m) = quiet(() -> rma_mv(d.yi, d.vi; mods=m, random="~ 1 | g", data=d))
    ff = fit("~ f")
    e = try; quiet(() -> dfbetas(ff; cluster=d.g, reestimate=false)); nothing; catch ex; ex; end
    @test e isa Exception && sprint(showerror, e) == "ArgumentError: length of 'dimnames' [2] not equal to array extent"
    r = quiet(() -> dfbetas(ff; cluster=d.g, reestimate=false, na_action="na.exclude"))
    @test all(isnan, vcat((r[n] for n in ("intrcpt", "fb", "fc", "fd"))...)) && length(r["intrcpt"]) == 4
    e = try; quiet(() -> dfbetas(ff; cluster=d.g, reestimate=false, na_action="na.fail")); nothing; catch ex; ex; end
    @test e isa Exception && occursin("object 'out' not found", sprint(showerror, e))
    # a level that drops out for some clusters only: those rows are NA, the others are numbers; columns in coefficient order
    r3 = quiet(() -> dfbetas(fit("~ f3"); cluster=d.g, reestimate=false))
    @test collect(keys(r3)) == ["intrcpt", "f3b", "f3c", "f3d", "rownames"]
    @test r3["rownames"] == ["1", "2", "3", "4"]
    @test all(isnan, [r3[n][4] for n in ("intrcpt", "f3b", "f3c", "f3d")])
    @test r3["intrcpt"][1:3] ≈ [0.05370862, 0.31304450, -0.23827095] atol = 1e-6
    @test r3["f3d"][1:3] ≈ [-0.03673438, -0.21410893, 0.16296705] atol = 1e-6
    # one coefficient: no stop
    r1 = quiet(() -> dfbetas(fit("~ x"); cluster=d.g, reestimate=false))
    @test collect(keys(r1)) == ["intrcpt", "x", "rownames"]
    @test r1["x"] ≈ [0.3051741, 0.1382057, 0.7111484, -1.0381486] atol = 1e-6
end
