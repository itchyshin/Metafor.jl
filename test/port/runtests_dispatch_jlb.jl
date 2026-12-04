# SPDX-License-Identifier: GPL-2.0-only
# Class-dispatched R generics (lane Jl-B) through the user path: the R-named generic on the fitted object, and its
# REPL display (show(io, MIME"text/plain"(), obj)), compared with R's output (metafor 5.3-4).
# Covers confint/profile/rstudent/predict on rma.mv fits; confint/predict/fitted/residuals/anova on selection models;
# predict(hetvar=), anova(btt=<regex>), the same-data warning of AIC(); coef/vcov/confint/predict/AIC/BIC/sigma/
# logLik/summary on matreg fits; model_matrix(); permutest() on rma.ls.
# Oracle: oracle_tr/dispatch_jlb.json (oracle_tr/make_dispatch_jlb.R; simulated data only).
# Tolerances: profile-likelihood bounds are uniroot roots (tol = eps^0.25) of iterative refits and rstudent() refits
# the model once per study, so RTOL_PL = 1e-6 (as in runtests_tr_confint_rma_mv.jl); closed-form values RTOL = 1e-8.
# Run: julia --project=. test/port/runtests_dispatch_jlb.jl   (DISPATCH_PKG=1 uses the precompiled package)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
if get(ENV, "DISPATCH_PKG", "") == "1"
    using Metafor
else
    include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
    using .Metafor
end
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "dispatch_jlb.json"))
const R = O["cases"]
const RTOL_PL = 1e-6; const RTOL = 1e-8
fv(v) = Float64[z === nothing ? NaN : Float64(z) for z in v]
col(d, n) = [r[n] for r in O["data"][d]]
shown(x) = sprint(show, MIME"text/plain"(), x)
chomp1(s) = endswith(s, "\n") ? s[1:end-1] : s
same(x, id) = chomp1(shown(x)) == R[id]
quiet(f) = with_logger(f, NullLogger())
close(a, b, rtol) = length(a) == length(b) && all(isapprox(x, y; rtol=rtol, atol=1e-10) || (isnan(x) && isnan(y)) for (x, y) in zip(a, b))
mat(v) = permutedims(reduce(hcat, fv.(v)))            # JSON rows -> matrix

const A = (yi=fv(col("A", "yi")), vi=fv(col("A", "vi")), xi=fv(col("A", "xi")), study=Int.(col("A", "study")), id=Int.(col("A", "id")))
const B = (yi=fv(col("B", "yi")), vi=fv(col("B", "vi")), xi=fv(col("B", "xi")))

mv = rma_mv(A.yi, A.vi; random=["~ 1 | study", "~ 1 | id"], data=Dict(:study => A.study, :id => A.id))
mvx = rma_mv(A.yi, A.vi; mods="~ xi", random=["~ 1 | study", "~ 1 | id"], data=Dict(:study => A.study, :id => A.id, :xi => A.xi))
res = rma(A.yi, A.vi)
resm = rma(A.yi, A.vi; mods="~ xi", data=A)

@testset "rma.mv: confint, profile, rstudent" begin
    ci_all = quiet(() -> confint(mv))
    @test close(ci_all[Symbol("1")].random[1, :], fv(R["mv_confint_all"]["s1"]), RTOL_PL)
    @test close(ci_all[Symbol("2")].random[1, :], fv(R["mv_confint_all"]["s2"]), RTOL_PL)
    ci1 = quiet(() -> confint(mv; sigma2=1))
    @test close(ci1.random[:, 1], fv(R["mv_confint_s1"]["est"]), RTOL_PL)
    @test close(ci1.random[:, 2], fv(R["mv_confint_s1"]["lb"]), RTOL_PL)
    @test close(ci1.random[:, 3], fv(R["mv_confint_s1"]["ub"]), RTOL_PL)
    @test ci1.random_names == ["sigma^2.1", "sigma.1"]
    cif = quiet(() -> confint(mv; fixed=true, sigma2=2))
    @test close(cif.fixed[1, :], fv(R["mv_confint_fixed_s2"]["fixed"]), RTOL)
    @test close(cif.random[1, :], fv(R["mv_confint_fixed_s2"]["random"]), RTOL_PL)
    # the display of a single Confint uses the fit's row names (sigma^2.1, sigma.1)
    @test chomp1(shown(ci1)) == R["mv_confint_s1"]["text"]
    @test chomp1(shown(ci_all)) == R["mv_confint_all"]["text"]
    pr = quiet(() -> profile(mv; sigma2=1, steps=5))
    @test close(pr["sigma2"], fv(R["mv_profile_s1"]["sigma2"]), RTOL)
    @test close(pr["ll"], fv(R["mv_profile_s1"]["ll"]), RTOL_PL)
    rs = quiet(() -> rstudent(mv))
    @test close(rs["resid"], fv(R["mv_rstudent"]["resid"]), RTOL_PL)
    @test close(rs["se"], fv(R["mv_rstudent"]["se"]), RTOL_PL)
    @test close(rs["z"], fv(R["mv_rstudent"]["z"]), RTOL_PL)
end

@testset "rma.mv: predict with R's arguments and display" begin
    # predict(::RmaMv) gives R's printable result (the numerical core in rma_mv.jl is _predict_rma_mv_core)
    @test quiet(() -> predict(mv)) isa PredictRma
    @test same(predict(mv), "mv_predict")
    @test same(predict(mv; transf=exp), "mv_predict_exp")
    @test same(predict(mvx; newmods=[-1, 0, 1], hetvar=0.1), "mvx_predict_hetvar")
    @test same(predict(mvx; newmods=[-1, 0, 1], transf=exp, digits=3), "mvx_predict_exp_d3")
end

@testset "rma.uni: profile(), predict(hetvar=), anova(btt=regex), model_matrix(), AIC same-data warning" begin
    pru = quiet(() -> profile(res; steps=5))
    @test close(pru["tau2"], fv(R["uni_profile"]["tau2"]), RTOL_PL)
    @test close(pru["ll"], fv(R["uni_profile"]["ll"]), RTOL_PL)
    @test same(predict(res; hetvar=0.05), "uni_predict_hetvar")
    @test same(anova(resm; btt="^x"), "uni_anova_btt_regex")
    @test_throws ArgumentError anova(resm; btt="^xi\$x")
    @test model_matrix(resm) == mat(R["uni_model_matrix"])
    r15 = rma(A.yi[1:15], A.vi[1:15])
    @test_logs (:warn, R["aic_same_data_warning"]) AIC(res, r15)
    @test_logs (:warn, R["aic_same_data_warning"]) BIC(res, r15)
    @test_logs (:warn, R["aic_same_data_warning"]) fitstats(res, r15)
    @test_logs AIC(res, rma(A.yi, A.vi; method="ML"))          # same data: no warning
end

@testset "rma.ls: permutest()" begin
    ls = quiet(() -> rma(A.yi, A.vi; mods="~ xi", scale="~ xi", data=A))
    pl = quiet(() -> permutest(ls; iter=100, seed=11))
    E = R["ls_permutest"]
    @test close(fv(pl["pval"]), fv(E["pval"]), RTOL)
    @test close(fv(pl["pval.alpha"]), fv(E["pval_alpha"]), RTOL)
    @test isapprox(pl["QMp"], E["QMp"]; rtol=RTOL)
    @test isapprox(pl["QSp"], E["QSp"]; rtol=RTOL)
end

@testset "selection models: confint, predict, fitted, residuals, anova" begin
    sel = quiet(() -> selmodel(rma(B.yi, B.vi); type="stepfun", steps=0.05))
    cs = quiet(() -> confint(sel))
    @test cs isa ListSelmodelConfint
    @test close(cs.parts[1].random[1, :], fv(R["sel_confint"]["tau2"]), RTOL_PL)
    @test close(cs.parts[2].random[1, :], fv(R["sel_confint"]["delta"]), RTOL_PL)
    @test chomp1(shown(cs)) == R["sel_confint"]["text"]
    @test same(predict(sel), "sel_predict")
    @test same(predict(sel; transf=exp), "sel_predict_exp")
    @test close(fitted(sel), fv(R["sel_fitted"]), RTOL)
    @test close(residuals(sel), fv(R["sel_residuals"]), RTOL)
    sel2 = quiet(() -> selmodel(rma(B.yi, B.vi; mods=B.xi); type="stepfun", steps=0.05))
    @test same(anova(sel2), "sel2_anova")
    @test close(fitted(sel2), fv(R["sel2_fitted"]), 1e-6)
    @test same(predict(sel2; newmods=[0, 1]), "sel2_predict")
end

@testset "matreg: R generics" begin
    Rm = [1.0 0.4 0.3; 0.4 1.0 0.2; 0.3 0.2 1.0]
    mr = matreg(1, [2, 3]; R=Rm, n=100)
    E = R["matreg"]
    @test close(coef(mr), fv(E["coef"]), RTOL)
    @test close(vec(vcov(mr)), vec(mat(E["vcov"])), RTOL)
    @test isapprox(AIC(mr), E["AIC"]; rtol=RTOL)
    @test isapprox(BIC(mr), E["BIC"]; rtol=RTOL)
    @test isapprox(sigma(mr), E["sigma"]; rtol=RTOL)
    @test isapprox(logLik(mr), E["logLik"]; rtol=RTOL)
    @test chomp1(shown(confint(mr))) == E["confint"]
    @test chomp1(shown(predict(mr, [1, 0]))) == E["predict"]
    @test chomp1(shown(predict(mr; newmods=[1, 0]))) == E["predict"]
    @test chomp1(shown(summary(mr))) == E["summary"]
end
