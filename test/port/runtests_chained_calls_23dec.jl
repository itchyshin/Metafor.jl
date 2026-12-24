# SPDX-License-Identifier: GPL-2.0-only
# Calls that take the result of another call (HUNT-chained-calls-23dec): conv_*(), to_long() and to_wide() results as `data`, robust() of
# a robust() fit, selmodel() of a selmodel() fit, na_action in rma_mh(), rma_peto() and forest(), and the methods that R refuses.
# Every expected value comes from R 4.6.0 with metafor 5.3-4: oracle_chained_calls_23dec/make_oracle.R wrote oracle.tsv, one result per line.
# Run: julia --project=. test/port/runtests_chained_calls_23dec.jl   (from the package root)

using Test, Logging
using Metafor
const MP = Metafor

const O = Dict{String,String}(split(l, '\t'; limit=2)[1] => split(l, '\t'; limit=2)[2] for l in eachline(joinpath(@__DIR__, "oracle_chained_calls_23dec", "oracle.tsv")))
txt(key) = String.(split(O[key], '|'))
num(key) = [s == "NA" ? NaN : parse(Float64, s) for s in txt(key)]
f64(x) = Float64[ismissing(v) || v === nothing ? NaN : v for v in (x isa AbstractArray ? x : [x])]
near(x, key; rtol=1e-8) = (a = vec(f64(x)); b = num(key); length(a) == length(b) && all(isapprox.(a, b; rtol=rtol, atol=1e-10, nans=true)))
quiet(f) = with_logger(f, NullLogger())
msg(f) = quiet(() -> try; f(); "no error"; catch e; replace(hasproperty(e, :msg) ? string(e.msg) : sprint(showerror, e), '\n' => ' ') end)
function warns(f)
    l = Test.TestLogger(min_level=Logging.Warn); with_logger(f, l)
    isempty(l.logs) ? "none" : join([replace(string(r.message), '\n' => ' ') for r in l.logs], "|")
end
lines(x) = join(rstrip.(split(strip(sprint(show, MIME"text/plain"(), x; context=:displaysize => (100, 80)), '\n'), '\n')), "|")
rlines(key) = join(rstrip.(filter(!isempty, split(O[key], '|'))), "|")
function checkfit(r, key; rtol=1e-8)
    @test near(r.beta, key * ".beta"; rtol=rtol)
    @test near(r.se, key * ".se"; rtol=rtol)
    @test string.(r.slab) == txt(key * ".slab")
    @test r.measure == O[key * ".measure"]
end

const DB = load_dataset("dat.bcg")
const Q = (ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg)
const bcg = escalc("RR"; data=DB, slab=:author, Q...)

@testset "chained calls, 23 December 2026" begin

@testset "conv_*() results are escalc data" begin
    pr = escalc("PR"; xi=:xi, ni=:ni, data=load_dataset("dat.pritz1997"), slab=:authors)
    cd = conv_delta(yi=:yi, vi=:vi, data=pr, transf=transf_logit)
    checkfit(rma(:yi, :vi; data=cd), "cd")
    @test near(regtest(rma(:yi, :vi; data=cd); predictor="ni").zval, "cd.regni")
    @test near(summary(cd).zi, "cd.sum.zi")
    @test names(cd) == txt("cd.names")
    checkfit(rma(cd.yi, cd.vi), "cdvec")
    @test near(regtest(rma(cd.yi, cd.vi); predictor="ni").zval, "cdvec.regni")
    cv = conv_delta(yi=pr.yi, vi=pr.vi, transf=transf_logit)
    @test near(regtest(rma(:yi, :vi; data=cv); predictor="ni").zval, "cv.regni")
    # the measure and the sample sizes of an escalc() result pass through conv_wald(), which fills in two missing outcomes
    or1 = escalc("OR"; data=DB, Q...); s1 = summary(or1; transf=exp)
    y = or1.yi; y[[2, 5]] .= missing; or1.yi = y; v = or1.vi; v[[2, 5]] .= missing; or1.vi = v
    or1.or = s1.yi; or1.lb = getproperty(s1, Symbol("ci.lb")); or1.ub = getproperty(s1, Symbol("ci.ub"))
    co = conv_wald(out=:or, ci_lb=:lb, ci_ub=:ub, data=or1, transf=log)
    checkfit(rma(:yi, :vi; data=co), "co")
    @test near(regtest(rma(co.yi, co.vi); predictor="ni").zval, "co.regni")
    # values set to missing keep the labels and sample sizes
    b2 = escalc("RR"; data=DB, slab=:author, Q...); y = b2.yi; y[[2, 5]] .= missing; b2.yi = y
    r2 = quiet(() -> rma(:yi, :vi; data=b2))
    @test r2.slab == txt("setna.slab")
    @test near(quiet(() -> regtest(r2; predictor="ni")).zval, "setna.regni")
    @test occursin("Giannotta", sprint(show, MIME"text/plain"(), summary(cd)))
    d = (or=[0.5, 0.8, 1.2], lb=[0.3, 0.5, 0.7], ub=[0.83, 1.28, 2.06], n=[100, 200, 300])
    cw = conv_wald(out=:or, ci_lb=:lb, ci_ub=:ub, n=:n, data=d, transf=log)
    checkfit(rma(:yi, :vi; data=cw), "cw")
    @test near(regtest(rma(:yi, :vi; data=cw); predictor="ni").zval, "cw.regni")
    @test near(summary(cw).pval, "cw.sum.pval")
    d2 = (ori=[missing, 1.5], ri=[0.2, missing], ni=[100, 200], n1i=[50, 100], n2i=[40, 90])
    @test near(escalc("OR"; data=conv_2x2(ori=:ori, ri=:ri, ni=:ni, n1i=:n1i, n2i=:n2i, data=d2), ai=:ai, bi=:bi, ci=:ci, di=:di).yi, "c2.yi")
    d5 = (min=[2.0, 1], med=[6.0, 5], max=[14.0, 12], n=[20, 35])
    @test near(escalc("MN"; mi=:mean, sdi=:sd, ni=:n, data=conv_fivenum(min=:min, median=:med, max=:max, n=:n, data=d5)).vi, "c5.vi")
end

@testset "to_long() and to_wide() results are data" begin
    L = to_long("MD"; m1i=:m1i, sd1i=:sd1i, n1i=:n1i, m2i=:m2i, sd2i=:sd2i, n2i=:n2i, data=load_dataset("dat.normand1999"))
    e = escalc("MN"; mi=:mean, sdi=:sd, ni=:n, data=L)
    @test names(e) == txt("long.enames")
    @test near(e.yi, "long.yi")
    @test near(rma_mv(:yi, :vi; mods="~ factor(group)", random="~ 1 | study", data=e).beta, "long.beta"; rtol=1e-6)
    W = to_wide(load_dataset("dat.senn2013")[:, [1, 4, 3, 2, 5, 6]]; study="study", grp="treatment", ref="placebo", grpvars=4:6)
    s = Symbol
    W = escalc("MD"; m1i=s("mi.1"), sd1i=s("sdi.1"), n1i=s("ni.1"), m2i=s("mi.2"), sd2i=s("sdi.2"), n2i=s("ni.2"), data=W)
    cm = contrmat(W; grp1="treatment.1", grp2="treatment.2")
    @test cm.names == txt("wide.cnames")
    V = vcalc(:vi; cluster=:study, grp1=s("treatment.1"), grp2=s("treatment.2"), w1=s("ni.1"), w2=s("ni.2"), data=W)
    @test near(Matrix(V)[1:6, 1:6], "wide.V")
    X = hcat(f64(cm.acarbose), f64(cm.benfluorex), f64(cm.metformin))
    @test near(rma_mv(W.yi, V; mods=X, random="~ comp | study", rho=0.5, data=cm).beta, "wide.fit"; rtol=1e-6)
    @test near(rma(:yi, :vi; data=cbind(bcg[:, 1:2], bcg[:, ["yi", "vi"]])).beta, "cbind.beta")
    @test msg(() -> rma(:yi, :vi; data=bcg[:, 1:3])) == O["novi"]
end

@testset "unusually large SMD values: rma() warns once" begin
    @test warns(() -> for _ in 1:2; rma([2.5, 0.3, 0.8], [0.1, 0.1, 0.1]; measure="SMD"); end) == O["smd"]
end

@testset "selections of list.rma results, labels, blsplit(), matreg()" begin
    p = predict(rma(:yi, :vi; mods="~ ablat", data=bcg); transf=exp)
    @test lines(MP.subset_list_rma(p, [1, 3])) == rlines("sub.pred")
    cu = cumul(rma(:yi, :vi; data=bcg, digits=2))
    @test lines(MP.subset_list_rma(cu, [1, 3, 5])) == rlines("sub.cumul")
    @test lines(MP.subset_list_rma(leave1out(rma_mh(; Q..., data=DB, digits=2)), 1:2)) == rlines("sub.l1o.mh")
    @test MP.nrow(as_data_frame(MP.subset_list_rma(cu, fill(false, 13)))) == 0
    k5 = load_dataset("dat.konstantopoulos2011")[1:5, :]
    @test rma_mv(:yi, :vi; data=k5, slab=:study).slab == txt("slab.num")
    @test string.(rma(:yi, :vi; data=bcg, slab=DB.trial .+ 0.5).slab) == txt("slab.dbl")
    @test rma_mh(; Q..., data=DB, slab=Float64.(DB.trial)).slab == string.(1:13)
    S = blsplit([1.23456 0 0; 0 2.34567 0; 0 0 3.5]; cluster=[1, 1, 2], fun="round", args=[3])
    @test near(vcat(vec(S[1]), vec(S[2])), "round")
    m = matreg("y", ["a", "b"]; R=vec2mat([0.5, 0.3, 0.2]; dimnames=["a", "b", "y"]), n=100)
    @test near(m.tab.beta, "matreg.beta")
    @test m.rownames == txt("matreg.names")
end

@testset "na_action = \"$na\"" for na in ("na.omit", "na.exclude", "na.pass", "na.fail")
    tp = Union{Missing,Float64}[i == 2 ? missing : v for (i, v) in enumerate(DB.tpos)]
    cells = (ai=tp, bi=DB.tneg, ci=DB.cpos, di=DB.cneg)
    @test msg(() -> rma_mh(; cells..., na_action=na)) == O[na * ".mh"]
    @test msg(() -> rma_peto(; cells..., na_action=na)) == O[na * ".peto"]
    y3 = Union{Missing,Float64}[i == 3 ? missing : v for (i, v) in enumerate(f64(bcg.yi))]; vi = f64(bcg.vi)
    f = quiet(() -> rma(y3, vi)); mh = quiet(() -> rma_mh(; cells...))
    if na == "na.fail"
        @test msg(() -> forest(f; na_action=na, draw=false)) == O[na * ".forest.err"]
        @test msg(() -> forest(mh; na_action=na, draw=false)) == O[na * ".forest.mh.err"]
        @test msg(() -> forest(y3, vi; na_action=na, draw=false)) == O[na * ".forest.def.err"]
    else
        z = forest(f; na_action=na, draw=false)
        @test near(z.rows, na * ".forest.rows")
        @test near(z.ylim, na * ".forest.ylim")
        @test near(forest(mh; na_action=na, draw=false).rows, na * ".forest.mh.rows")
        @test near(forest(y3, vi; na_action=na, draw=false).rows, na * ".forest.def.rows")
    end
end

@testset "profile(), baujat(), qqnorm()" begin
    @test warns(() -> profile(rma(:yi, :vi; data=bcg, tau2=0.2); steps=5, progbar=false)) == O["profile"]
    nw = load_dataset("dat.nielweise2008")
    for m in ("IRR", "IRD")
        z = baujat(rma_mh(; measure=m, x1i=:x1i, t1i=:t1i, x2i=:x2i, t2i=:t2i, data=nw); draw=false)
        @test near(z.x, "baujat.$m.x")
        @test near(z.y, "baujat.$m.y")
    end
    @test msg(() -> qqnorm(rma(:yi, :vi; mods="~ ablat", data=bcg, subset=1:3); type="rstudent", draw=false)) == O["qq.all.na"]
    ls = rma(:yi, :vi; scale="~ ablat", data=bcg)
    @test near(qqnorm(ls; envelope=false, draw=false).x, "qq.ls")
    @test near(qqnorm(ls; reps=100, seed=1, draw=false).y, "qq.ls.y"; rtol=1e-5)
end

@testset "robust(), selmodel(), predict()" begin
    kd = load_dataset("dat.konstantopoulos2011")
    r = rma_mv(:yi, :vi; random="~ 1 | district/school", data=kd)
    r2 = robust(robust(r; cluster=kd.district); cluster=kd.district, clubSandwich=true)
    @test near(r2.se, "C01.se"; rtol=1e-6)
    @test near(r2.ddf, "C01.ddf"; rtol=1e-6)
    ry = rma_mv(:yi, :vi; mods="~ year", random="~ 1 | district/school", data=kd, test="t")
    r2 = robust(robust(ry; cluster=kd.district); cluster=kd.district, clubSandwich=true)
    @test near(r2.se, "C01b.se"; rtol=1e-6)
    @test near(r2.QM, "C01b.QM"; rtol=1e-6)
    @test near(r2.QMp, "C01b.QMp"; rtol=1e-6)
    f0 = rma(:yi, :vi; data=bcg)
    s2 = quiet(() -> selmodel(selmodel(f0; type="beta"); type="logistic"))
    @test near(s2.beta, "C12.beta"; rtol=1e-5)
    @test near(s2.delta, "C12.delta"; rtol=1e-5)
    @test near(s2.tau2, "C12.tau2"; rtol=1e-5)
    @test collect(selmodel(rma(:yi, :vi; mods="~ ablat", data=bcg, test="knha"); type="beta").QMdf) == num("C17")
    @test near(vif(selmodel(rma(:yi, :vi; mods="~ ablat + year", data=bcg); type="beta")).vifs, "vif.sel"; rtol=1e-5)
    p = predict(r; predtype="simple")
    @test near([p.pi_lb; p.pi_ub], "simple.pi"; rtol=1e-6)
    @test near(p.pi_se, "simple.pi.se"; rtol=1e-6)
    @test near(predict(ry; predtype="simple").pi_se, "simple.mod.pi.se"; rtol=1e-6)
    @test near(predict(ry; newmods=[1980, 1990, 2000], predtype="simple").pi_se, "simple.mod.new"; rtol=1e-6)
    # no prediction interval after transf_*_int and transf_*_mode
    q = predict(f0; transf=transf_exp_int)
    @test sort(replace.(collect(string.(propertynames(q))), "_" => ".")) == sort(txt("int.names"))
    @test q.pi_lb === nothing && q.pi_ub === nothing
    @test lines(q) == rlines("int.print")
    q = predict(r; transf=transf_exp_mode, targs=(tau2=0.1,))
    @test sort(replace.(collect(string.(propertynames(q))), "_" => ".")) == sort(txt("int.mv.names"))
    @test q.pi_lb === nothing
    @test near([q.pred; q.ci_lb; q.ci_ub], "int.mv"; rtol=1e-6)
end

@testset "calls that R refuses, with R's message" begin
    kd = load_dataset("dat.konstantopoulos2011")
    s1 = selmodel(rma(:yi, :vi; data=bcg); type="beta"); sm = selmodel(rma(:yi, :vi; mods="~ ablat", data=bcg); type="beta")
    ls = rma(:yi, :vi; scale="~ ablat", data=bcg); mh = rma_mh(; Q..., data=DB); pe = rma_peto(; Q..., data=DB)
    for fn in (leave1out, cumul, influence, dfbetas, rstandard, rstudent, cooks_distance, hatvalues, weights, blup, ranef, permutest, baujat, radial, qqnorm, trimfill, hc, gosh, labbe)
        @test msg(() -> fn(s1)) == O["no.sel." * replace(string(nameof(fn)), "_" => ".")]
    end
    for fn in (baujat, radial, labbe, MP.plot)
        @test msg(() -> fn(ls)) == O["no.ls." * string(nameof(fn))]
    end
    @test msg(() -> selmodel(ls; type="beta")) == O["no.ls.selmodel"]
    @test msg(() -> regplot(mh)) == O["no.mh.regplot"]
    @test msg(() -> regplot(pe)) == O["no.peto.regplot"]
    @test msg(() -> funnel(sm; draw=false)) == O["no.selm.funnel"]
    @test length(funnel(s1; draw=false).x) == 13                            # R draws it for a model without moderators
    @test msg(() -> residuals(s1; type="rstandard")) == O["no.sel.res"]
    @test msg(() -> vcov(s1; type="resid")) == O["no.sel.vcov"]
    @test msg(() -> vcov(mh; type="resid")) == O["no.mh.vcov"]
    r = rma_mv(:yi, :vi; random="~ 1 | district/school", data=kd); r1 = robust(r; cluster=kd.district)
    @test msg(() -> residuals(r1; type="rstudent")) == O["no.robmv.res"]
    @test msg(() -> anova(r1, r)) == O["no.anova.classes"]
    @test msg(() -> predict(robust(r; cluster=kd.district, clubSandwich=true, coef_test="saddlepoint"))) == O["C04"]
end

@testset "kept differences (COMPATIBILITY.md)" begin
    # R stops with "incorrect number of dimensions" for one moderator without an intercept
    @test O["acc.permutest"] == "incorrect number of dimensions"
    @test isfinite(permutest(rma(:yi, :vi; mods="~ ablat - 1", data=bcg); iter=20, seed=1, progbar=false).pval[1])
    # the bundled datasets do not carry the 'measure' attribute
    kd = load_dataset("dat.konstantopoulos2011")
    @test rma(:yi, :vi; data=kd).measure == "GEN"
    @test rma(:yi, :vi; data=escalc("SMD"; yi=:yi, vi=:vi, data=kd)).measure == "SMD"
end

end
