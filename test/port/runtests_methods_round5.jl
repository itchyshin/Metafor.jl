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

@testset "4 robust() of an rma.uni fit has the elements of the fit, as R's robust.rma object does" begin
    # R 5.3-4: names(robust(res, cluster = trial)) holds the 76 names of the rma.uni fit plus n, tcl, vbest, robumethod,
    # cluster, meat; tau2, QE, k, yi, X, method, ... are the fit's, se, zval, pval, ci.lb, ci.ub, vb, QM, QMdf, QMp, test,
    # dfs, ddf are the robust ones.
    f = rma_uni(es.yi, es.vi; mods=Float64.(dat.ablat))
    rb = quiet(() -> robust(f, dat.trial))
    for k in ("tau2", "QE", "QEp", "k", "k.f", "k.all", "p", "I2", "H2", "yi", "vi", "X", "weights", "M", "method", "slab",
              "ids", "not.na", "btt", "m", "level", "b", "beta", "n", "tcl", "vbest", "robumethod", "cluster", "meat")
        @test haskey(rb, k)
    end
    @test rb["tau2"] == f.tau2 && rb["QE"] == f.QE && rb["k"] == f.k && rb["yi"] == f.yi
    @test rb["se"] != f.se && rb["test"] == "t" && rb["dfs"] == 11
    @test length(unique(propertynames(rb))) == length(propertynames(rb))
    @test !haskey(rb, "user_control") && !haskey(rb, "coefnames")
end

@testset "5 confint of rma.uni: the message for an empty tau^2 interval is printed" begin
    # R 5.3-4, yi = c(0.2,0.21,0.19,0.2,0.205,0.195), vi = 0.1 (six times): print(confint(res)) shows the table and the message
    # "\nThe upper and lower CI bounds for tau^2 both fall below 0.\nThe CIs are therefore equal to the null/empty set."
    res = rma_uni([0.2, 0.21, 0.19, 0.2, 0.205, 0.195], fill(0.1, 6))
    ci = confint(res)
    @test ci.ci_null
    txt = @test_logs (:info, "\nThe upper and lower CI bounds for tau^2 both fall below 0.\nThe CIs are therefore equal to the null/empty set.") repr("text/plain", ci)
    @test occursin("<0.0000 <0.0000", txt)
    ci3 = confint(res; control=(tau2_min=-0.05,))
    @test_logs (:info, "\nThe upper and lower CI bounds for tau^2 both fall below -0.05.\nThe CIs are therefore equal to the null/empty set.") repr("text/plain", ci3)
    # no message when the interval is not empty
    @test_logs repr("text/plain", confint(res; type="PL"))
end

@testset "7 relevel() and droplevels() with more arguments in a formula" begin
    # R 5.3-4 (r7.R of the evidence folder): rma(yi, vi, mods = ~ <term>) on 24 rows with two missing values of g.
    # relevel(x, ref, ...) and droplevels(x, exclude, ...) ignore what falls into '...'; ref = TRUE is 1 and ref = 2.5 is 2;
    # `exclude` drops the levels it matches (compared as text) and, without an NA in it, the missing values become a level "NA".
    yi = [0.405, -0.466, 0.182, 0.062, 0.298, 0.386, -0.132, -0.334, 0.294, -0.395, 0.148, -0.169, 0.483, 0.085, 0.507, 0.562, -0.199, 0.473, 0.813, -0.411, -0.175, 0.161, 0.128, 0.274]
    vi = [0.034, 0.037, 0.047, 0.034, 0.072, 0.086, 0.06, 0.057, 0.038, 0.089, 0.041, 0.057, 0.041, 0.042, 0.059, 0.071, 0.051, 0.044, 0.057, 0.08, 0.059, 0.038, 0.063, 0.048]
    x = [-0.256, -0.213, 0.305, 0.394, -0.808, 1.306, 0.38, -0.361, 0.258, 0.996, -0.085, 0.55, -0.902, -0.104, 0.866, 0.516, 0.682, 1.231, -0.088, -1.147, 1.473, 1.589, 1.452, 0.124]
    g = Union{Missing,String}[repeat(["a", "b", "c"], 8)...]; g[[4, 9]] .= missing
    h = repeat(["p", "p", "q", "q"], 6)
    d = (yi=yi, vi=vi, x=x, g=Metafor.EsFactor(["a", "b", "c"], g, false), h=Metafor.EsFactor(["p", "q"], h, false))
    cases = [
    ("relevel(g, 'a', 'b')", 22, "intrcpt,relevel(g, \"a\", \"b\")b,relevel(g, \"a\", \"b\")c", "0x1.2fed420bd932fp-2;-0x1.933b275000f52p-2;-0x1.5c6fd4f053b5ep-4"),
    ("relevel(g,'c',foo=1)", 22, "intrcpt,relevel(g, \"c\", foo = 1)a,relevel(g, \"c\", foo = 1)b", "0x1.b1a2999f888abp-3;0x1.5c6fd4f053b53p-4;-0x1.3c1f3213ec077p-2"),
    ("relevel(g, ref=TRUE)", 22, "intrcpt,relevel(g, ref = TRUE)b,relevel(g, ref = TRUE)c", "0x1.2fed420bd932fp-2;-0x1.933b275000f52p-2;-0x1.5c6fd4f053b5ep-4"),
    ("relevel(g, ref=2.5)", 22, "intrcpt,relevel(g, ref = 2.5)a,relevel(g, ref = 2.5)c", "-0x1.8d3795109f07ap-4;0x1.933b275000f4ap-2;0x1.3c1f3213ec074p-2"),
    ("relevel(g, re=3)", 22, "intrcpt,relevel(g, re = 3)a,relevel(g, re = 3)b", "0x1.b1a2999f888abp-3;0x1.5c6fd4f053b53p-4;-0x1.3c1f3213ec077p-2"),
    ("relevel(r='b', x=g)", 22, "intrcpt,relevel(r = \"b\", x = g)a,relevel(r = \"b\", x = g)c", "-0x1.8d3795109f07ap-4;0x1.933b275000f4ap-2;0x1.3c1f3213ec074p-2"),
    ("relevel(g, 2, 3, 4)", 22, "intrcpt,relevel(g, 2, 3, 4)a,relevel(g, 2, 3, 4)c", "-0x1.8d3795109f07ap-4;0x1.933b275000f4ap-2;0x1.3c1f3213ec074p-2"),
    ("droplevels(g, x)", 24, "intrcpt,droplevels(g, x)b,droplevels(g, x)c,droplevels(g, x)NA", "0x1.30e0a606af1ap-2;-0x1.946333d39f92bp-2;-0x1.5fbf61dc9617dp-4;-0x1.f6d5ad40d220dp-4"),
    ("droplevels(g, exclude='a')", 17, "intrcpt,droplevels(g, exclude = \"a\")c,droplevels(g, exclude = \"a\")NA", "-0x1.922d2f2b2ada9p-4;0x1.3e26c48c3df76p-2;0x1.16e17a40a0894p-2"),
    ("droplevels(g, exclude=c('a','z'))", 17, "intrcpt,droplevels(g, exclude = c(\"a\", \"z\"))c,droplevels(g, exclude = c(\"a\", \"z\"))NA", "-0x1.922d2f2b2ada9p-4;0x1.3e26c48c3df76p-2;0x1.16e17a40a0894p-2"),
    ("droplevels(g, e='b')", 16, "intrcpt,droplevels(g, e = \"b\")c,droplevels(g, e = \"b\")NA", "0x1.2fad7744f6a18p-2;-0x1.5b901ed90a936p-4;-0x1.f131cbf090a12p-4"),
    ("droplevels(g, 'c', foo)", 17, "intrcpt,droplevels(g, \"c\", foo)b,droplevels(g, \"c\", foo)NA", "0x1.2f3b10e1653c3p-2;-0x1.9263dc3c4eb6ap-2;-0x1.ef1ac1dd15622p-4"),
    ("droplevels(g, exclude=NULL)", 24, "intrcpt,droplevels(g, exclude = NULL)b,droplevels(g, exclude = NULL)c,droplevels(g, exclude = NULL)NA", "0x1.30e0a606af1ap-2;-0x1.946333d39f92bp-2;-0x1.5fbf61dc9617dp-4;-0x1.f6d5ad40d220dp-4"),
    ("droplevels(g, exclude=TRUE)", 24, "intrcpt,droplevels(g, exclude = TRUE)b,droplevels(g, exclude = TRUE)c,droplevels(g, exclude = TRUE)NA", "0x1.30e0a606af1ap-2;-0x1.946333d39f92bp-2;-0x1.5fbf61dc9617dp-4;-0x1.f6d5ad40d220dp-4"),
    ("droplevels(g, exclude=1)", 24, "intrcpt,droplevels(g, exclude = 1)b,droplevels(g, exclude = 1)c,droplevels(g, exclude = 1)NA", "0x1.30e0a606af1ap-2;-0x1.946333d39f92bp-2;-0x1.5fbf61dc9617dp-4;-0x1.f6d5ad40d220dp-4"),
    ("droplevels(relevel(g,'c'), exclude='a')", 17, "intrcpt,droplevels(relevel(g, \"c\"), exclude = \"a\")b,droplevels(relevel(g, \"c\"), exclude = \"a\")NA", "0x1.b336f182e6817p-3;-0x1.3e26c48c3df75p-2;-0x1.3a2a525ceb6edp-5"),
    ("droplevels(g, h)", 24, "intrcpt,droplevels(g, h)b,droplevels(g, h)c,droplevels(g, h)NA", "0x1.30e0a606af1ap-2;-0x1.946333d39f92bp-2;-0x1.5fbf61dc9617dp-4;-0x1.f6d5ad40d220dp-4"),
    ]
    for (f, k, names, hexs) in cases
        @testset "$f" begin
            fit = quiet(() -> rma_uni(d.yi, d.vi; mods="~ " * f, data=d, method="REML"))
            @test fit.k == k
            @test join(fit.coefnames, ",") == names
            # the estimates agree with R to the last few bits (the fit's arithmetic is not R's, as for every formula)
            @test isapprox(fit.beta, parse.(Float64, split(hexs, ";")); rtol=1e-11)
        end
    end
end
