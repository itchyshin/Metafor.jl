# SPDX-License-Identifier: GPL-2.0-only
# J24 (10 December 2026): four small port faults found by the Julia argument sweep (lane jl-argsweep-r4-j23, post-hoc table).
# Every expected number and text is R 4.6.0 / metafor 5.3-4 output of 10 December 2026:
#   predict(rma(yi, vi, mods=~mods, scale=~mods), prob=0.3), prob="<0.3", transf=transf.ilogit.int with targs: pi.lb, pi.ub, cr.lb, cr.ub kept
#   rma.mv(..., subset=district>20)$k.all is 56 (the rows before subset), k and k.f 45; vc.fix$tau2 etc. are NA (length one)
#   print(robust(rma.mv fit, cluster, digits=d)): the digits are stored in the robust fit and used by print
#   selmodel(type="stepfun", steps=c(0.05, 0.5, 1), decreasing=TRUE)$defmap is TRUE
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j24_small2.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
sameA(got, want; rtol=1e-8) = length(got) == length(want) && all(abs(g - w) <= 1e-12 + rtol * abs(w) for (g, w) in zip(got, want))
cleantxt(s) = [rstrip(l) for l in split(s, "\n") if !isempty(strip(l))]

yi = [0.2, -0.1, 0.5, 0.0, 0.3, -0.2, 0.7, 0.1]; vi = [0.05, 0.02, 0.07, 0.01, 0.03, 0.04, 0.08, 0.02]
mv_ = Float64.(1:8)
ls = quiet(() -> MP.rma_uni(yi, vi; mods="~ mods", scale="~ mods", data=(mods=mv_,), method="REML"))

@testset "J24 predict.rma.ls" begin
    @testset "prob given as a number or as text" begin
        want_up = [0.119041711585537, 0.123430758596861, 0.145176728894491]
        want_lo = [0.880958288414463, 0.876569241403139, 0.854823271105509]
        @test sameA(MP.predict(ls; prob=0.3).prob[1:3], want_up)
        @test sameA(MP.predict(ls; prob="0.3").prob[1:3], want_up)
        @test sameA(MP.predict(ls; prob=">0.3").prob[1:3], want_up)
        @test sameA(MP.predict(ls; prob="<0.3").prob[1:3], want_lo)
        p = MP.predict(ls; newmods=[1.0, 2.0], newscale=[1.0, 2.0], addx=true, addz=true, prob=0.3)
        @test sameA(p.prob, want_up[1:2])
    end
    @testset "transf with targs keeps the prediction interval" begin
        p = MP.predict(ls; transf=MP.transf_ilogit_int, targs=(tau2=0.1,))
        @test sameA(p.pred[1:3], [0.514985464618754, 0.519688918405051, 0.524388962293924])
        @test sameA(p.pi_lb[1:3], [0.418970128841242, 0.429585655009693, 0.434313688400375])
        @test sameA(p.pi_ub[1:3], [0.609930452300469, 0.608556247108562, 0.612937935772297])
        @test sameA(p.cr_lb[1:3], [0.418970128841242, 0.429585655009693, 0.434313688400375])
        @test sameA(p.cr_ub[1:3], [0.609930452300469, 0.608556247108562, 0.612937935772297])
        @test :cr_lb in propertynames(p) && :cr_ub in propertynames(p) && :pi_se in propertynames(p)
    end
    @testset "addx / addz column names (R: colnames of out\$X and out\$Z are intrcpt, mods; as.data.frame gives X.intrcpt, ...)" begin
        p = MP.predict(ls; newmods=[1.0, 2.0], newscale=[1.0, 2.0], addx=true, addz=true)
        @test p.Xnames == ["intrcpt", "mods"] && p.Znames == ["intrcpt", "mods"]
        @test p.X == [1.0 1.0; 1.0 2.0]
        @test MP.as_data_frame(p).names == ["pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub", "X.intrcpt", "X.mods", "Z.intrcpt", "Z.mods"]
    end
end

@testset "J24 rma.mv with subset" begin
    dk = MP.load_dataset("dat.konstantopoulos2011")
    D = (district=dk.district, school=dk.school)
    f = quiet(() -> MP.rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=D, subset=dk.district .> 20))
    @test (f.k, f.k_f, f.k_all) == (45, 45, 56)
    @test length(f.ids) == 45
    f3 = quiet(() -> MP.rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=D, subset=dk.district .> 20, sigma2=[0.05, NaN]))
    @test f3.vc_fix.sigma2 == [true, false]
    for nm in (:tau2, :rho, :gamma2, :phi)
        v = getproperty(f3.vc_fix, nm)
        @test length(v) == 1 && isnan(v[1])
    end
    g = quiet(() -> MP.rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=D))
    @test g.k_all == 56
    # robust() takes a cluster variable with one value per row of the original data (k.all rows)
    r = quiet(() -> MP.robust(f, dk.district))
    @test r.k_all == 56 && r.k == 45
end

@testset "J24 robust.rma.mv keeps and prints digits" begin
    dk = MP.load_dataset("dat.konstantopoulos2011")
    D = (district=dk.district, school=dk.school, year=Float64.(dk.year))
    f = quiet(() -> MP.rma_mv(dk.yi, dk.vi; mods="~ year", random="~ 1 | district/school", data=D))
    txt(r) = begin io = IOBuffer(); show(io, MIME("text/plain"), r); String(take!(io)) end
    r2 = quiet(() -> MP.robust(f, dk.district; digits=2))
    @test cleantxt(txt(r2)) == [
    "Multivariate Meta-Analysis Model (k = 56; method: REML)",
    "Variance Components:",
    "           estim  sqrt  nlvls  fixed           factor",
    "sigma^2.1   0.07  0.27     11     no         district",
    "sigma^2.2   0.03  0.18     56     no  district/school",
    "Test for Residual Heterogeneity:",
    "QE(df = 54) = 550.26, p-val < .01",
    "Number of estimates:   56",
    "Number of clusters:    11",
    "Estimates per cluster: 3-11 (mean: 5.09, median: 4)",
    "Test of Moderators (coefficient 2):¹",
    "F(df1 = 1, df2 = 9) = 0.31, p-val = 0.59",
    "Model Results:",
    "         estimate     se¹   tval¹  df¹  pval¹   ci.lb¹  ci.ub¹",
    "intrcpt    -10.39  18.85   -0.55    9   0.59   -53.02   32.24",
    "year         0.01   0.01    0.56    9   0.59    -0.02    0.03",
    "---",
    "Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1",
    "1) results based on cluster-robust inference (var-cov estimator: CR1,",
    "   approx t/F-tests and confidence intervals, df: residual method)"
]
    rn = quiet(() -> MP.robust(f, dk.district; digits=(est=2, se=3, test=1, pval=5, ci=2, var=2, sevar=3, fit=1, het=1)))
    @test cleantxt(txt(rn)) == [
    "Multivariate Meta-Analysis Model (k = 56; method: REML)",
    "Variance Components:",
    "           estim  sqrt  nlvls  fixed           factor",
    "sigma^2.1   0.07  0.27     11     no         district",
    "sigma^2.2   0.03  0.18     56     no  district/school",
    "Test for Residual Heterogeneity:",
    "QE(df = 54) = 550.3, p-val < .00001",
    "Number of estimates:   56",
    "Number of clusters:    11",
    "Estimates per cluster: 3-11 (mean: 5.09, median: 4)",
    "Test of Moderators (coefficient 2):¹",
    "F(df1 = 1, df2 = 9) = 0.3, p-val = 0.58851",
    "Model Results:",
    "         estimate      se¹  tval¹  df¹     pval¹   ci.lb¹  ci.ub¹",
    "intrcpt    -10.39  18.845   -0.6    9   0.59484   -53.02   32.24",
    "year         0.01   0.009    0.6    9   0.58851    -0.02    0.03",
    "---",
    "Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1",
    "1) results based on cluster-robust inference (var-cov estimator: CR1,",
    "   approx t/F-tests and confidence intervals, df: residual method)"
]
    r5 = quiet(() -> MP.robust(f, dk.district; digits=5))
    @test cleantxt(txt(r5)) == [
    "Multivariate Meta-Analysis Model (k = 56; method: REML)",
    "Variance Components:",
    "             estim     sqrt  nlvls  fixed           factor",
    "sigma^2.1  0.07227  0.26882     11     no         district",
    "sigma^2.2  0.03265  0.18069     56     no  district/school",
    "Test for Residual Heterogeneity:",
    "QE(df = 54) = 550.25968, p-val < .00001",
    "Number of estimates:   56",
    "Number of clusters:    11",
    "Estimates per cluster: 3-11 (mean: 5.09, median: 4)",
    "Test of Moderators (coefficient 2):¹",
    "F(df1 = 1, df2 = 9) = 0.31469, p-val = 0.58851",
    "Model Results:",
    "          estimate        se¹      tval¹  df¹     pval¹      ci.lb¹     ci.ub¹",
    "intrcpt  -10.38980  18.84539   -0.55132    9   0.59484   -53.02103   32.24143",
    "year       0.00531   0.00947    0.56097    9   0.58851    -0.01611    0.02673",
    "intrcpt",
    "year",
    "---",
    "Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1",
    "1) results based on cluster-robust inference (var-cov estimator: CR1,",
    "   approx t/F-tests and confidence intervals, df: residual method)"
]
    # the fit that was robustified keeps its own digits; the default digits print as before
    @test occursin("0.0723  0.2688", txt(f))
    @test occursin("0.0723  0.2688", txt(quiet(() -> MP.robust(f, dk.district))))
    # numbers unchanged by the digits argument
    @test r2.se == MP.robust(f, dk.district).se
end

@testset "J24 selmodel(decreasing=TRUE) records defmap" begin
    dat = MP.escalc("RR"; ai=MP.load_dataset("dat.bcg").tpos, bi=MP.load_dataset("dat.bcg").tneg,
                    ci=MP.load_dataset("dat.bcg").cpos, di=MP.load_dataset("dat.bcg").cneg)
    res = quiet(() -> MP.rma_uni(dat.yi, dat.vi; method="ML"))
    s = quiet(() -> MP.selmodel(res; type="stepfun", steps=[0.05, 0.5, 1], decreasing=true))
    @test s.defmap === true
    @test sameA(s.delta, [1.0, 0.999172095378, 0.689080050745]; rtol=1e-6)
    @test sameA([s.tau2], [0.254766250878]; rtol=1e-6)
    @test sameA([MP.logLik(s)], [-12.6133226078]; rtol=1e-8)
    s0 = quiet(() -> MP.selmodel(res; type="stepfun", steps=[0.05, 0.5, 1]))
    @test s0.defmap === false
    @test sameA(s0.delta[1:1], [1.0])
end
