# SPDX-License-Identifier: GPL-2.0-only
# J24 (10 December 2026): faults found by the independent check of 10 December 2026 (check-jl-r24-10dec.md): U1-U9, M1, M2.
# Every expected number and text is R 4.6.0 / metafor 5.3-4 output of 10 December 2026:
#   U1-U3  make.names() of coefficient names in names(dfbetas()), names(influence()$dfbs) and the X. columns of predict(addx=TRUE)
#   U4     digits stored in a fit (rma(..., digits=2)) used by rstandard, rstudent, influence, dfbetas and summary() of an rma.ls fit
#   U5, U9 predict.rma.ls: prob with test = "t" / "knha", prob as a vector, hetvar disregarded with a warning
#   U6     anova(full, reduced) with a tau^2 estimator other than ML/REML: "LRTs should be based on ML/REML estimation."
#   U7     a row table (vector of NamedTuples) as mods
#   U8     knha with FE and k = p: the chol() error of chol2inv(chol(vb))
#   M1     rma.mv: digits of the fit (and of robust(..., digits=)) used by confint and rstandard
#   M2     coef(summary(<rma.mv fit>)) and coef(summary(robust(<rma.mv fit>)))
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j24_names_digits.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
quiet(f) = with_logger(f, NullLogger())
sameA(got, want; rtol=1e-6) = length(got) == length(want) && all(abs(g - w) <= 1e-12 + rtol * abs(w) for (g, w) in zip(got, want))
cleantxt(s) = [strip(l) for l in split(s, "\n") if !isempty(strip(l))]
shown(x) = cleantxt(sprint(show, MIME"text/plain"(), x))
keyvec(x) = String.(collect(keys(x)))

# BCG, log risk ratios (escalc("RR")): yi, vi, ablat
yi = [-0.889311333920205, -1.58538865720143, -1.34807314829969, -1.44155119002131, -0.217547322211296, -0.786115585818864, -1.62089822359839, 0.011952333523841, -0.469417648738149, -1.37134480347278, -0.339358828338391, 0.445913400571379, -0.01731394821688]
vi = [0.325584765003961, 0.194581121398144, 0.415367965367965, 0.0200100319022476, 0.0512101721696309, 0.00690561845590876, 0.223017247572315, 0.00396157929781773, 0.056434210463249, 0.0730247936130289, 0.0124122139715597, 0.532505845200153, 0.0714046596839863]
ablat = Float64.([44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33]); year = Float64.([1948, 1949, 1960, 1977, 1973, 1953, 1973, 1980, 1968, 1961, 1974, 1969, 1976])
DB = (ablat=ablat,)

@testset "J24 U1-U3 make.names of coefficient names" begin
    # R: names(dfbetas(rma(y, v, mods=<matrix with these colnames>))) and names(predict(..., addx=TRUE)) (as.data.frame)
    want = Dict(
        ["if", "TRUE"] => (["intrcpt", "if.", "TRUE.", "slab", "digits"], ["X.intrcpt", "X.if", "X.TRUE"]),
        ["NA", "NaN"] => (["intrcpt", "NA.", "NaN.", "slab", "digits"], ["X.intrcpt", "X.NA", "X.NaN"]),
        ["(Intercept)", "é"] => (["intrcpt", "X.Intercept.", "é", "slab", "digits"], ["X.intrcpt", "X..Intercept.", "X.é"]),
        ["a:b", "a*b"] => (["intrcpt", "a.b", "a.b.1", "slab", "digits"], ["X.intrcpt", "X.a.b", "X.a.b.1"]),
        ["slab", "digits"] => (["intrcpt", "slab", "digits", "slab", "digits"], ["X.intrcpt", "X.slab", "X.digits"]),
        ["a b", "c-d"] => (["intrcpt", "a.b", "c.d", "slab", "digits"], ["X.intrcpt", "X.a.b", "X.c.d"]),
        ["x[1]", "y(2)"] => (["intrcpt", "x.1.", "y.2.", "slab", "digits"], ["X.intrcpt", "X.x.1.", "X.y.2."]),
        ["log(x)", "_x"] => (["intrcpt", "log.x.", "X_x", "slab", "digits"], ["X.intrcpt", "X.log.x.", "X._x"]),
        ["1a", ".1"] => (["intrcpt", "X1a", "X.1", "slab", "digits"], ["X.intrcpt", "X.1a", "X..1"]),
        ["else", "function"] => (["intrcpt", "else.", "function.", "slab", "digits"], ["X.intrcpt", "X.else", "X.function"]),
        ["..1", "a..b"] => (["intrcpt", "..1", "a..b", "slab", "digits"], ["X.intrcpt", "X...1", "X.a..b"]),
        ["", "b"] => (["intrcpt", "V2", "b", "slab", "digits"], ["X.intrcpt", "X.V2", "X.b"]))
    for (nn, (dn, xn)) in want
        m = NamedTuple{Tuple(Symbol.(nn))}((ablat, year))
        f = quiet(() -> MP.rma(yi, vi; mods=m))
        @test keyvec(MP.dfbetas(f)) == dn
        @test keyvec(MP.influence(f).dfbs) == dn
        p = MP.predict(f; newmods=[10.0 1950; 20 1960], addx=true)
        @test MP.as_data_frame(p).names == vcat(["pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub"], xn)
        @test split(shown(p)[1])[7:end] == xn
    end
    @testset "a lone unnamed column is V2 (R: as.data.frame of a one-column matrix without names)" begin
        f = quiet(() -> MP.rma(yi, vi; mods=reshape(ablat, :, 1)))
        @test keyvec(MP.dfbetas(f)) == ["intrcpt", "V2", "slab", "digits"]
        @test keyvec(MP.influence(f).dfbs) == ["intrcpt", "V2", "slab", "digits"]
        @test MP.as_data_frame(MP.predict(f; newmods=reshape([10.0, 20], :, 1), addx=true)).names[7:end] == ["X.intrcpt", "X.V2"]
    end
end

@testset "J24 U4 digits stored in the fit" begin
    f = quiet(() -> MP.rma(yi, vi; mods="~ablat", data=DB, digits=2))
    @test shown(MP.rstandard(f))[1:4] == ["resid   se     z", "1   0.14 0.62  0.23", "2  -0.24 0.48 -0.49", "3  -0.38 0.69 -0.55"]
    @test shown(MP.rstudent(f))[1:4] == ["resid   se     z", "1   0.15 0.66  0.23", "2  -0.28 0.58 -0.48", "3  -0.39 0.72 -0.54"]
    ti = shown(MP.influence(f))
    @test ti[1:3] == ["\$inf", "rstudent dffits cook.d cov.r tau2.del QE.del  hat weight inf", "1      0.23   0.06   0.00  1.24     0.09  30.72 0.05   2.82"]
    @test any(==("\$dfbs"), ti) && any(==("1     0.01  0.02"), ti)
    @test shown(MP.dfbetas(f))[1:3] == ["intrcpt ablat", "1     0.01  0.02", "2     0.14 -0.19"]
    # an explicit digits argument still wins
    @test shown(MP.rstandard(f; digits=3))[2] == "1   0.140 0.618  0.226"
    g = quiet(() -> MP.rma(yi, vi; mods="~ablat", scale="~ablat", data=DB, digits=2))
    ts = shown(MP.summary(g))
    @test ts[2:3] == ["logLik  deviance       AIC       BIC      AICc", "-8.09     16.17     24.17     25.77     30.84"]
    @test "QE(df = 11) = 30.73, p-val < .01" in ts
    @test "intrcpt      0.25  0.25   1.00  0.32  -0.24   0.74" in ts
    # Pinned R 5.3-4 refit with the stored yi and vi above gives -9.24.
    # The historical row was generated from R's full-precision escalc values.
    expected_scale = if MP.LsROrder.ON[]
        "intrcpt     -2.54  3.42  -0.74  0.46  -9.24   4.16"
    else
        "intrcpt     -2.54  3.42  -0.74  0.46  -9.25   4.16"
    end
    # the limit -9.245 sits on a rounding boundary: with Julia 1.10 on x86-64 Linux the other digit is printed (xfail_off_arm64_mac.jl)
    xf_test(xf_list(String[], ["u4-scale"]), "u4-scale", expected_scale in ts)
end

@testset "J24 U5, U9 predict.rma.ls with prob" begin
    h = quiet(() -> MP.rma(yi, vi; mods="~ablat", scale="~ablat", data=DB, test="t"))
    p = MP.predict(h; prob=0.2)
    @test sameA(p.prob[1:3], [0.00109571107798706, 0.000414394188934483, 0.00139857907822496])
    @test sameA(p.pred[1:3], [-1.02938691045252, -1.3496026483264, -0.971165867202725])
    @test shown(p)[1] == "pred     se   ci.lb   ci.ub   pi.lb   pi.ub   prob"
    h2 = quiet(() -> MP.rma(yi, vi; mods="~ablat", scale="~ablat", data=DB, test="knha"))
    @test sameA(MP.predict(h2; newmods=[10.0, 20], newscale=[10.0, 20], prob=">0.3").prob, [0.17759355735761, 0.036405714616482])
    @test sameA(MP.predict(h2; newmods=[10.0, 20], newscale=[10.0, 20], prob="<0.3").prob, [0.82240644264239, 0.963594285383518])
    g = quiet(() -> MP.rma(yi, vi; mods="~ablat", scale="~ablat", data=DB))
    # R: a vector 'prob': the first element gives lower.tail, the last gives the value
    @test sameA(MP.predict(g; prob=[0.1, 0.5]).prob[1:3], [3.89965309624245e-07, 2.7854521185884e-08, 7.53303944629316e-07])
    @test sameA(MP.predict(g; prob=["<0.1", ">0.5"]).prob[1:3], [0.99999961003469, 0.999999972145479, 0.999999246696055])
    @test :prob in propertynames(MP.predict(g; prob=[0.1, 0.5])) || hasproperty(MP.predict(g; prob=[0.1, 0.5]), :prob)
    # R: predict.rma.ls has no 'hetvar' argument
    @test_logs (:warn, "Extra argument ('hetvar') disregarded.") MP.predict(g; hetvar=0.5)
    @test sameA(quiet(() -> MP.predict(g; hetvar=0.5)).pred, MP.predict(g).pred)
end

@testset "J24 U6 anova(full, reduced) with a tau^2 estimator other than ML/REML" begin
    y = [0.1, 0.4, -0.2, 0.3, 0.6, 0.2]; v = [0.05, 0.08, 0.04, 0.1, 0.06, 0.07]; x = [1.0, 2, 3, 4, 5, 7]
    for (meth, lrt, pv) in (("DL", 0.2361, 0.6270), ("HE", 0.6507, 0.4199))
        full = quiet(() -> MP.rma(y, v; mods=reshape(x, :, 1), method=meth)); red = quiet(() -> MP.rma(y, v; method=meth))
        a = @test_logs (:warn, "LRTs should be based on ML/REML estimation.") MP.anova(full, red)
        @test round(a.LRT; digits=4) == lrt && round(a.pval; digits=4) == pv
    end
    # no warning for ML (R: none either)
    full = quiet(() -> MP.rma(y, v; mods=reshape(x, :, 1), method="ML")); red = quiet(() -> MP.rma(y, v; method="ML"))
    @test_logs MP.anova(full, red)
end

@testset "J24 U7 a row table as mods" begin
    y = [0.1, 0.4, -0.2, 0.3, 0.6, 0.2, 0.5, -0.1]; v = [0.05, 0.08, 0.04, 0.1, 0.06, 0.07, 0.09, 0.05]
    a = [1.0, 2, 3, 4, 5, 7, 6, 2]; b = [2.0, 1, 4, 3, 7, 5, 6, 1]
    rows = [(a=a[i], b=b[i]) for i in eachindex(a)]
    f = quiet(() -> MP.rma(y, v; mods=rows, method="REML"))
    @test f.coefnames == ["intrcpt", "a", "b"]
    @test sameA(f.beta, [-0.0739518038397711, 0.026960020307707, 0.0464814648997547])
end

@testset "J24 U8 knha with FE and k = p: the error of chol()" begin
    f = quiet(() -> MP.rma([0.1, 0.4], [0.05, 0.08]; mods=reshape([1.0, 2], :, 1), method="FE", test="knha"))
    msg = "error in evaluating the argument 'x' in selecting a method for function 'chol2inv': the leading minor of order 1 is not positive"
    for fn in (MP.dfbetas, MP.rstudent, MP.cooks_distance)
        e = try; fn(f); nothing; catch err; err; end
        @test e isa ErrorException && e.msg == msg
    end
end

@testset "J24 M1 rma.mv: digits of the fit" begin
    dk = MP.load_dataset("dat.konstantopoulos2011")
    D = (district=dk.district, school=dk.school)
    f = quiet(() -> MP.rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=D, digits=2))
    @test shown(MP.confint(f)) == ["estimate ci.lb ci.ub", "sigma^2.1     0.07  0.02  0.21", "sigma.1       0.26  0.15  0.46",
                                   "estimate ci.lb ci.ub", "sigma^2.2     0.03  0.02  0.06", "sigma.2       0.18  0.13  0.25"]
    @test shown(MP.rstandard(f))[1:5] == ["resid   se     z", "1  -0.36 0.46 -0.80", "2  -0.40 0.46 -0.89", "3   0.05 0.48  0.09", "4  -0.48 0.48 -1.00"]
    rb = quiet(() -> MP.robust(f, dk.district; digits=3))
    @test shown(MP.confint(rb)) == ["estimate ci.lb ci.ub", "sigma^2.1    0.065 0.022 0.207", "sigma.1      0.255 0.149 0.455",
                                    "estimate ci.lb ci.ub", "sigma^2.2    0.033 0.016 0.063", "sigma.2      0.181 0.128 0.251"]
end

@testset "J24 M2 coef(summary(<rma.mv fit>))" begin
    dk = MP.load_dataset("dat.konstantopoulos2011")
    D = (district=dk.district, school=dk.school, year=Float64.(dk.year))
    f = quiet(() -> MP.rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=D))
    ct = MP.coef(MP.summary(f))
    @test ct.names == ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"]
    @test sameA([c[1] for c in ct.columns], [0.1847132, 0.08455592, 2.184509, 0.02892487, 0.01898661, 0.3504397]; rtol=1e-6)
    rb = quiet(() -> MP.robust(f, dk.district))
    cr = MP.coef(MP.summary(rb))
    @test cr.names == ["estimate", "se", "tval", "df", "pval", "ci.lb", "ci.ub"]
    @test sameA([c[1] for c in cr.columns], [0.1847132, 0.08450222, 2.185897, 10, 0.05370731, -0.003569509, 0.3729958]; rtol=1e-6)
end
