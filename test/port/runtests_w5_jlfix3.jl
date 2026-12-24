# SPDX-License-Identifier: GPL-2.0-only
# Phase 2 fix lane 3 (3 Dec 2026): differences from R metafor 5.3-4 found by the FITS record (regtest with ni, rma.ls with
# k = 1, selmodel coef/vcov/confint, robust methods, profile lists, permutest elements and seeds, error texts). Expected
# values come from R 5.3-4 (R 4.6.0, arm64); the R call is in the comment above each testset.
# Run: julia --project=<environment with DataFrames, Distributions, JSON> test/port/runtests_w5_jlfix3.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
function errtext(f)
    try
        f(); return ""
    catch e
        return replace(e isa Union{ErrorException,ArgumentError} ? e.msg : sprint(showerror, e), r"\s+" => " ")
    end
end
quiet(f) = with_logger(f, NullLogger())

d = MP.load_dataset("dat.bcg")
es = MP.escalc("OR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg); yi = Float64.(es.yi); vi = Float64.(es.vi)
ni = Float64.(d.tpos .+ d.tneg .+ d.cpos .+ d.cneg); ab = Float64.(d.ablat)

# d <- escalc("OR", ...dat.bcg); d$ni <- tpos+tneg+cpos+cneg; x <- rma(yi, vi, data=d, ni=d$ni); regtest(x, predictor="ni")
@testset "regtest predictor='ni' uses the ni stored with the fit" begin
    x = quiet(() -> MP.rma_uni(yi, vi; method="REML", ni=ni))
    r = MP.regtest(x; predictor="ni")
    @test r.zval ≈ 2.116038 atol = 1e-6
    @test r.pval ≈ 0.03434155 atol = 1e-8
    @test occursin("No sample size information", errtext(() -> MP.regtest(MP.rma_uni(yi, vi); predictor="ni")))
end

# rma(yi, vi, data=d, method="REML", scale=~1, subset=1)  (also ML)
@testset "rma.ls with k = 1" begin
    for m in ("REML", "ML")
        x = quiet(() -> MP.rma_uni(yi[1:1], vi[1:1]; method=m, scale="~ 1"))
        @test x.alpha == [-10000.0]
        @test x.tau2 == [0.0] || x.tau2 == 0.0
        @test x.beta[1] ≈ -0.9386941 atol = 1e-7
        @test x.se[1] ≈ 0.5975993 atol = 1e-7
        @test isnan(x.se_alpha[1])
    end
    # rma(..., subset=1, tau2=0.5): k = 1 with a fixed tau2 (profile() needs it)
    x = quiet(() -> MP.rma_uni(yi[1:1], vi[1:1]; method="ML", tau2=0.5))
    @test x.se[1] ≈ 0.925810429977 atol = 1e-10
    @test MP.logLik(x) ≈ -0.841852748663 atol = 1e-10
    p = quiet(() -> MP.profile(MP.rma_uni(yi[1:1], vi[1:1]); xlim=[0, 1], steps=3))
    @test all(abs.(p["ll"]) .< 1e-12)
end

# s <- selmodel(rma(yi, vi, data=d), type="stepfun", steps=0.05); coef(s); vcov(s); confint(s)
@testset "selmodel coef, vcov, confint as R lists" begin
    s = quiet(() -> MP.selmodel(quiet(() -> MP.rma_uni(yi, vi; method="REML")); type="stepfun", steps=0.05))
    cf = MP.coef(s)
    @test keys(cf) == (:beta, :delta)
    @test cf.beta[1] ≈ -0.6558801 atol = 1e-6
    @test cf.delta[1] == 1.0
    @test cf.delta[2] ≈ 96.52391 atol = 1e-4
    @test MP.coef(s; type="delta") == cf.delta
    v = MP.vcov(s)
    @test keys(v) == (:beta, :delta)
    @test v.beta[1, 1] ≈ 0.05996662 atol = 1e-6
    @test isnan(v.delta[1, 1])
    @test v.delta[2, 2] ≈ 526881.3 rtol = 1e-4
    @test MP.vcov(s; type="delta")[2, 2] ≈ v.delta[2, 2]
    ci = quiet(() -> MP.confint(s))
    @test length(ci) == 2
    @test ci[1].random[1, :] ≈ [0.4047, 0.1295, 2.3226] atol = 3e-4
    @test ci[1].ci_null == false && ci[1].lb_sign == "" && ci[1].ub_sign == ""
    @test ci[2].random[1, 1] ≈ 96.5239 atol = 1e-3
    @test ci[2].lb_sign == "<" && ci[2].ub_sign == ">"
    # profile() of a model with two parameters is a list of profiles
    pr = quiet(() -> MP.profile(s))
    @test haskey(pr[1], "tau2") && haskey(pr[2], "delta")
    @test haskey(pr.var"1", "ll")
end

# u <- rma(yi, vi, data=d); ru <- robust(u, cluster=d$alloc); summary(ru); confint(ru); robust(rma.ls, ...)
@testset "robust: confint, summary, other classes" begin
    u = quiet(() -> MP.rma_uni(yi, vi; method="REML"))
    ru = quiet(() -> MP.robust(u; cluster=String.(d.alloc)))
    txt = sprint(show, MIME("text/plain"), MP.summary(ru))
    @test occursin("-12.5757   25.1513   29.1513   30.1211   30.4847", txt)
    @test occursin("Number of clusters:    3", txt)
    @test occursin("results based on cluster-robust inference", txt)
    c = MP.confint(ru)
    @test c.random[1, :] ≈ MP.confint(u).random[1, :]
    um = quiet(() -> MP.rma_uni(yi, vi; method="REML", mods=(ablat=ab,)))
    cf = MP.confint(quiet(() -> MP.robust(um; cluster=String.(d.alloc))); fixed=true)
    @test cf.fixed[1, :] ≈ [0.3010, -1.0324, 1.6345] atol = 3e-4
    @test cf.fixed[2, :] ≈ [-0.0315, -0.0889, 0.0259] atol = 3e-4
    ls = quiet(() -> MP.rma_uni(yi, vi; scale="~ 1"))
    @test errtext(() -> MP.robust(ls; cluster=String.(d.alloc))) == "Method not available for objects of class \"rma.ls\"."
    m = quiet(() -> MP.rma_mh(ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg))
    @test errtext(() -> MP.robust(m; cluster=1:13)) == "no applicable method for 'robust' applied to an object of class \"c('rma.mh', 'rma')\""
end

# dat <- dat.konstantopoulos2011; x <- rma.mv(yi, vi, random=~1|district/school, data=dat); r <- robust(x, cluster=dat$district)
@testset "robust(rma.mv): n and ddf" begin
    dk = MP.load_dataset("dat.konstantopoulos2011")
    x = quiet(() -> MP.rma_mv(dk.yi, dk.vi; random=["~ 1 | district/school"], data=dk))
    r = quiet(() -> MP.robust(x; cluster=dk.district))
    @test r.n == 11
    @test r.ddf == [10.0]
    @test r.dfs == 10
    # permutest has no method for rma.mv
    @test errtext(() -> MP.permutest(x)) == "no applicable method for 'permutest' applied to an object of class \"c('rma.mv', 'rma')\""
end

# set.seed(1); permutest(rma(yi, vi, data=d, method="REML"), iter=20, progbar=FALSE)
@testset "permutest: R's random stream, ddf, skip.beta" begin
    x = quiet(() -> MP.rma_uni(yi, vi; method="REML"))
    MP.set_seed(1)
    p = quiet(() -> MP.permutest(x; iter=20))
    @test p.pval == [0.05] && p.QMp == 0.05
    @test p.QM_perm[1:4] ≈ [16.04588, 0.6590948, 0.05446612, 0.001517615] rtol = 1e-6
    @test ismissing(p.ddf) && p.skip_beta === false
    # permutest(x, iter=20, seed=1) re-seeds inside the call
    p2 = quiet(() -> MP.permutest(x; iter=20, seed=1))
    @test p2.QM_perm[2:3] ≈ [0.2478999690, 0.2053124572] rtol = 1e-8
    # rma.ls: the elements R returns next to the permutation results
    l = quiet(() -> MP.rma_uni(yi, vi; method="ML", mods="~ ablat", scale="~ ablat", data=(ablat=ab,)))
    q = quiet(() -> MP.permutest(l; iter=20, seed=1))
    for k in ("QMdf", "QSdf", "se", "ci.lb", "ci.ub", "alpha", "se.alpha", "zval.alpha", "ci.lb.alpha", "ci.ub.alpha",
              "k", "p", "q", "btt", "att", "m", "m.alpha", "test", "dfs", "ddf", "ddf.alpha", "int.only", "int.incl", "Z.int.only",
              "Z.int.incl", "permci")
        @test haskey(q, k)
    end
    @test isequal(q["QMdf"], (1, missing))
    @test q["se"] ≈ l.se
end

# rma(yi=yi[1:3], vi=vi[1:2]); rma(vi=vi)
@testset "error texts" begin
    @test errtext(() -> MP.rma_uni(yi[1:3], vi[1:2])) == "Length of 'yi' and 'vi' (or 'sei') are not the same."
    @test errtext(() -> MP.rma_uni(nothing, vi)) == "argument \"vi\" is missing, with no default"
end
