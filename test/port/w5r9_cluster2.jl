# SPDX-License-Identifier: GPL-2.0-only
# W5 round 9, Julia fix cluster 2: port bugs listed by the record lanes jl-predict-confint-allclasses,
# jl-update-simulate-allclasses, jl-fit-prints-sel-r2 and jl-matrix-helpers-r2. Every expected value is R metafor 5.3-4
# output (R 4.6.0), typed in from a fresh R run on 5 December 2026.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/w5r9_cluster2.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const RS = MP.Reshape

quiet(f) = with_logger(f, NullLogger())
emsg(f) = try quiet(f); "no error" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
lines(s) = String.(rstrip.(split(s, "\n")))

const b = load_dataset("dat.bcg")
const dat = escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
const D = (yi=collect(dat.yi), vi=collect(dat.vi), ablat=Float64.(b.ablat), alloc=String.(b.alloc), trial=Int.(b.trial))
const f = quiet(() -> rma_uni(D.yi, D.vi))

@testset "summary(x; digits = d) keeps d when printed (R: print(summary(x, digits = 2)))" begin
    t = lines(MP.rtext(MP.summary(f; digits=2)))
    @test "  -12.20     24.40     28.40     29.37     29.74" in t
    @test "tau^2 (estimated amount of total heterogeneity): 0.31 (SE = 0.17)" in t
    @test "Q(df = 12) = 152.23, p-val < .01" in t
    @test "   -0.71  0.18  -3.97  <.01  -1.07  -0.36  ***" in t
    # R: print(summary(x, digits = 2), digits = 3): the argument of the print call wins
    t = lines(MP.rtext(MP.summary(f; digits=2); digits=3))
    @test "tau^2 (estimated amount of total heterogeneity): 0.313 (SE = 0.166)" in t
    # without digits the fit's own digits are used, as before
    @test "tau^2 (estimated amount of total heterogeneity): 0.3132 (SE = 0.1664)" in lines(MP.rtext(MP.summary(f)))

    mh = quiet(() -> rma_mh(ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg))
    t = lines(MP.rtext(MP.summary(mh; digits=2)))
    @test "  -76.42    163.94    154.84    155.40    155.20" in t
    @test "   -0.47  0.04  -11.54  <.01  -0.55  -0.39" in t
    @test "Cochran-Mantel-Haenszel Test:    CMH = 135.69, df = 1,  p-val < 0.01" in t

    pe = quiet(() -> rma_peto(ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg))
    t = lines(MP.rtext(MP.summary(pe; digits=2)))
    @test "  -77.44    167.73    156.87    157.44    157.24" in t
    @test "   -0.47  0.04  -11.67  <.01  -0.55  -0.39" in t

    ls = quiet(() -> rma_uni(D.yi, D.vi; scale="~ ablat", data=D))
    t = lines(MP.rtext(MP.summary(ls; digits=2)))
    @test "  -12.20     24.40     30.40     31.86     33.40" in t
    @test "   -0.72  0.18  -3.98  <.01  -1.07  -0.36  ***" in t
end

@testset "predict(x; transf = transf_ilogit_int) (R: 0.3391, 0.2692, 0.4164)" begin
    p = MP.predict(f; transf=MP.transf_ilogit_int)
    @test [p.pred[1], p.ci_lb[1], p.ci_ub[1]] ≈ [0.339130300217446, 0.269231482777653, 0.416379512457899] rtol = 1e-8
    fm = quiet(() -> rma_uni(D.yi, D.vi; mods="~ ablat", data=D))
    p = MP.predict(fm; newmods=[10.0, 40.0], transf=MP.transf_ilogit_int)
    @test p.pred ≈ [0.490295028076313, 0.28971083660125] rtol = 1e-8
    @test p.ci_lb ≈ [0.401807187318951, 0.243154749511759] rtol = 1e-8
    @test p.ci_ub ≈ [0.579384799575129, 0.341084434037616] rtol = 1e-8
end

@testset "fitstats prints a negative zero as R does" begin
    cf = quiet(() -> rma_uni(fill(0.2, 6), [.04, .05, .03, .06, .02, .05]; method="FE"))
    t = lines(MP.rtext(MP.fitstats(cf)))
    @test "deviance  0.000000" in t
    @test "logLik    4.207535" in t
end

@testset "anova of two fits of different class stops with R's text" begin
    m1 = quiet(() -> rma_mv(D.yi, D.vi; random="~ 1 | trial", method="ML", mods="~ ablat", data=D))
    m0 = quiet(() -> rma_uni(D.yi, D.vi; method="ML", mods="~ ablat", data=D))
    ls = quiet(() -> rma_uni(D.yi, D.vi; scale="~ ablat", data=D))
    cls = "Class of 'object' must be the same as class of 'object2'."
    @test emsg(() -> MP.anova(m1, m0)) == cls
    @test emsg(() -> MP.anova(m0, m1)) == cls
    @test emsg(() -> MP.anova(ls, f)) == cls
    # same class: unchanged
    r0 = quiet(() -> rma_uni(D.yi, D.vi; method="ML"))
    @test emsg(() -> MP.anova(m0, r0)) == "no error"
    @test emsg(() -> MP.anova(m0, m0)) == "Models have the same number of parameters."
end

@testset "an invalid regular expression in btt stops with R's text" begin
    fa = quiet(() -> rma_uni(D.yi, D.vi; mods="~ alloc", data=D))
    for (pat, why) in (("alloc[", "Missing ']'"), ("alloc(", "Missing ')'"), ("alloc\\", "Trailing backslash"),
                       ("[[:foo:]]", "Unknown character class name"), ("a\\1", "Invalid back reference"),
                       ("[b-a]", "Invalid character range"), ("a{2,1}", "Invalid contents of {}"))
        want = "invalid regular expression '$pat', reason '$why'"
        @test emsg(() -> pairmat(fa; btt=pat)) == want
        @test emsg(() -> MP.anova(fa; btt=pat)) == want
        @test emsg(() -> rma_uni(D.yi, D.vi; mods="~ alloc", data=D, btt=pat)) == want
    end
    @test size(pairmat(fa; btt="alloc").data) == (1, 3)        # a valid expression still works
end

@testset "contrmat with a single group level stops as R does" begin
    one = RS.RFrame(["t1", "t2"], Any[Union{Missing,String}["A", "A"], Union{Missing,String}["A", "A"]])
    @test emsg(() -> contrmat(one; grp1="t1", grp2="t2", append=false)) == "contrasts can be applied only to factors with 2 or more levels"
    two = RS.RFrame(["t1", "t2"], Any[Union{Missing,String}["A", "B"], Union{Missing,String}["B", "A"]])
    @test size(contrmat(two; grp1="t1", grp2="t2", append=false).data) == (2, 2)
end

@testset "model_matrix: rma.peto column name and the na.fail stop" begin
    pe = quiet(() -> rma_peto(ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg))
    @test MP.model_matrix(pe; asdf=true).names == ["V1"]
    @test MP.model_matrix(f; asdf=true).names == ["intrcpt"]
    @test emsg(() -> MP.model_matrix(f; na_action="na.fail")) == "object 'out' not found"
end

@testset "fixed by the earlier wave, kept here as a guard (lanes jl-fit-prints-sel-r2, jl-matrix-helpers-r2)" begin
    @test emsg(() -> MP.rtext(1.0)) == "Argument 'x' must be an object of class \"rma.uni\"."
    @test emsg(() -> MP.rtext_mv(f)) == "Argument 'x' must be an object of class \"rma.mv\"."
    @test emsg(() -> MP.rtext_permutest(1.0)) == "Argument 'x' must be an object of class \"permutest.rma.uni\"."
    @test emsg(() -> MP.rtext_profile(1.0)) == "Argument 'x' must be an object of class \"profile.rma\"."
    @test emsg(() -> MP.rtext_selmodel(1.0)) == "Argument 'x' must be an object of class \"rma.uni\"."
    @test cmicalc([5.0, 20.0]; method=missing) == [1.0, 1.0]
    @test vec2mat([0.3, 0.2, 0.1]; dimnames=[1.5, 2.0, 3.0]).dimnames[1] == ["1.5", "2", "3"]
    @test RS._make_names(["a b", "a.b"]; unique=true) == ["a.b.1", "a.b"]
end

@testset "rma.mv with p == k: the estimated variance components are set to 0 (R: sigma2[is.na(sigma2)] <- 0)" begin
    # R: k2 <- data.frame(yi = c(0.1, 0.5), vi = c(0.05, 0.08), x = c(0, 1), id = 1:2)
    #    x <- rma.mv(yi, vi, mods = ~ x, random = ~ 1 | id, data = k2); x$sigma2 is 0, x$se 0.2236068 0.3605551
    k2 = (yi=[0.1, 0.5], vi=[0.05, 0.08], x=[0.0, 1.0], id=[1, 2])
    x = quiet(() -> rma_mv(:yi, :vi; mods="~ x", random="~ 1 | id", data=k2))
    @test x.sigma2 == [0.0]
    @test x.se ≈ [0.22360679774997896, 0.36055512754639890] rtol = 1e-12
    @test x.vc_fix.sigma2 == [false] && x.parms == 3           # R: vc.fix$sigma2 FALSE, parms 3 (still counted as estimated)
    @test "sigma^2    0.0000  0.0000      2     no      id" in lines(MP.rtext(x))
    # lane case update/MV_k2-formula_plus: yi 0.3 0.5, vi 0.04 0.09, x 1 2; R: se 0.5 0.3605551, sigma2 0
    k2b = (yi=[0.3, 0.5], vi=[0.04, 0.09], x=[1.0, 2.0], id=[1, 2])
    x = quiet(() -> rma_mv(:yi, :vi; mods="~ x", random="~ 1 | id", data=k2b))
    @test x.sigma2 == [0.0]
    @test x.se ≈ [0.5, 0.360555127546399] rtol = 1e-12
end

@testset "rtext_selmodel on an ordinary rma.uni fit prints it (R: print.rma.uni(x) is the same function for both)" begin
    @test MP.rtext_selmodel(f) == MP.rtext(f)
    @test MP.rtext_selmodel(f; digits=2, signif_stars=false) == MP.rtext(f; digits=2, signif_stars=false)
    @test "tau^2 (estimated amount of total heterogeneity): 0.3132 (SE = 0.1664)" in lines(MP.rtext_selmodel(f))
    @test emsg(() -> MP.rtext_selmodel([1.0])) == "Argument 'x' must be an object of class \"rma.uni\"."
end
