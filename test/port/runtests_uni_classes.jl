# SPDX-License-Identifier: GPL-2.0-only
# Every function that takes a fit, called on trimfill() results, robust() results and robust(clubSandwich = TRUE) results, against
# R (metafor 5.3-4, clubSandwich 0.6.1), where such objects are rma.uni fits with a class on top (src/port/uni_classes.jl).
# oracle_uni_classes/oracle.tsv (make_oracle.R there) has 27 fits times 78 calls: numbers (rtol 1e-6 for calls that maximise a
# likelihood by numerical search, else 1e-8), labels, printed text and error messages.
# ACCIDENT lists the calls in which R stops for a reason that has nothing to do with the request (COMPATIBILITY.md); the port
# answers there, and the test only checks that it does.
using Test, Logging
isdefined(Main, :Metafor) || @eval using Metafor
const MU = Main.Metafor
const MI = MU.InfluenceFamily

const B = MU.load_dataset("dat.bcg")
const ES = MU.escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=B)
const DAT = (yi=Float64.(ES.yi), vi=Float64.(ES.vi), ablat=Float64.(B.ablat), year=Float64.(B.year) .- 1950)
const DNA = merge(DAT, (yi=[i == 4 ? NaN : DAT.yi[i] for i in 1:13],))
const G = [mod1(i, 5) for i in 1:13]
const LAB = ["S$c" for c in 'A':'M']
const A1 = "~ ablat"; const A2 = "~ ablat + year"
uni(d=DAT; kw...) = MU.rma_uni(d.yi, d.vi; data=d, kw...)
cs(x, cl=G; kw...) = MU.robust(x; cluster=cl, clubSandwich=true, kw...)
rb(x, cl=G; kw...) = MU.robust(x; cluster=cl, kw...)
const FITS = [
    "tf" => () -> MU.trimfill(uni()), "tfFE" => () -> MU.trimfill(uni(method="FE")),
    "tfsub" => () -> MU.trimfill(uni(subset=[!(i in (4, 9)) for i in 1:13])), "tf0" => () -> MU.trimfill(uni(); side="left"),
    "tfna" => () -> MU.trimfill(uni(DNA; method="FE")),
    "tfslab" => () -> MU.trimfill(uni(slab=LAB, method="ML", digits=6); estimator="R0"),
    "tfwt" => () -> MU.trimfill(uni(weights=1 ./ DAT.vi)), "tfkn" => () -> MU.trimfill(uni(test="knha")),
    "tftf" => () -> MU.trimfill(MU.trimfill(uni(method="FE"))),
    "rb" => () -> rb(uni()), "rbmod" => () -> rb(uni(mods=A2, digits=6)), "rbmod1" => () -> rb(uni(mods=A1); adjust=false, digits=3),
    "rbna" => () -> rb(uni(DNA; mods=A1, slab=LAB, method="ML")), "rbFE" => () -> rb(uni(method="FE")),
    "rbuw" => () -> rb(uni(mods=A1, weighted=false)), "rbkn" => () -> rb(uni(mods=A1, test="knha")),
    "rbtf" => () -> rb(MU.trimfill(uni()), 1:14), "rbrb" => () -> rb(rb(uni(mods=A1))),
    "cs" => () -> cs(uni()), "csmod" => () -> cs(uni(mods=A1)), "csmod2" => () -> cs(uni(mods=A2, digits=6)),
    "csna" => () -> cs(uni(DNA; mods=A1, slab=LAB)), "csnt" => () -> cs(uni(mods=A1); coef_test="naive-t", wald_test="Naive-F"),
    "csz" => () -> cs(uni(mods=A1); coef_test="z"), "cssp" => () -> cs(uni(mods=A1); coef_test="saddlepoint"),
    "cstf" => () -> cs(MU.trimfill(uni()), [mod1(i, 7) for i in 1:14]), "rbcs" => () -> rb(cs(uni()))]

# results as (numbers, labels, text); `nothing` = not compared
txt(x) = sprint(show, MIME"text/plain"(), x)
el(x, s) = x isa AbstractDict ? x[s] : getproperty(x, Symbol(replace(s, "." => "_")))
cat_(v...) = reduce(vcat, [w isa Union{AbstractArray,Tuple} ? vec(collect(w)) : hasproperty(w, :values) ? collect(w.values) : [w] for w in v])
hasel(x, s) = x isa AbstractDict ? haskey(x, s) : hasproperty(x, Symbol(replace(s, "." => "_")))
utxt(r, slab) = allunique(slab) ? txt(r) : nothing     # R cannot print these with labels that are not unique
lst(r, nm) = (cat_((hasel(r, n) && el(r, n) !== nothing ? el(r, n) : fill(NaN, length(el(r, nm[1]))) for n in nm)...), el(r, "slab"), utxt(r, el(r, "slab")))
fr(d, nm) = (cat_((getproperty(d, n) for n in nm)...), d.slab, nothing)
num(v...) = (cat_(v...), nothing, nothing)
np(x) = length(MU.coef(x))
const CALLS = [
    "coef" => x -> num(MU.coef(x)), "vcov" => x -> num(MU.vcov(x)), "se" => x -> num(MU.se(x)),
    "vcov_obs" => x -> num(MU.vcov(x; type="obs")), "vcov_fitted" => x -> num(MU.vcov(x; type="fitted")), "vcov_resid" => x -> num(MU.vcov(x; type="resid")),
    "confint" => x -> (nothing, nothing, txt(MU.confint(x))), "confint_fixed" => x -> (nothing, nothing, txt(MU.confint(x; fixed=true, random=false))),
    "predict" => x -> lst(MU.predict(x), ("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")),
    "predict_new" => x -> lst(MU.predict(x; newmods=np(x) == 3 ? [10.0 0; 50 20] : [10.0, 50], level=90), ("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")),
    "anova" => x -> (r = MU.anova(x); (cat_(r.QM, r.QMdf, r.QMp), r.class, txt(r))),
    "anova_btt" => x -> (r = MU.anova(x; btt=1); (cat_(r.QM, r.QMdf, r.QMp), nothing, txt(r))),
    "anova_X" => x -> (r = MU.anova(x; X=[Float64(i == j) for i in 1:np(x), j in 1:np(x)]); (cat_(r.Xb, r.se, r.zval, r.pval, r.QM), nothing, txt(r))),
    "anova_self" => x -> num(MU.anova(x, x)), "print" => x -> (nothing, nothing, txt(x)), "summary" => x -> (summary(x).k, nothing, txt(summary(x))),
    "coef_summary" => x -> (r = MU.coef(summary(x)); (cat_(r.columns...), [String.(r.names); String.(r.rownames)], nothing)),
    "fitstats" => x -> num(MU.fitstats(x)), "AIC" => x -> num(MU.AIC(x)), "AICc" => x -> num(MU.AIC(x; correct=true)), "BIC" => x -> num(MU.BIC(x)),
    "AIC2" => x -> num(MU.AIC(x, x).AIC), "logLik" => x -> num(MU.logLik(x)), "deviance" => x -> num(MU.deviance(x)),
    "nobs" => x -> num(MU.nobs(x)), "df_residual" => x -> num(MU.df_residual(x)), "residuals" => x -> num(MU.residuals(x)),
    ("residuals_$t" => (x -> num(MU.residuals(x; type=t))) for t in ("rstandard", "rstudent", "pearson", "cholesky"))...,
    "fitted" => x -> num(MU.fitted(x)), "weights" => x -> num(MU.weights(x)), "weights_matrix" => x -> num(MU.weights(x; type="matrix")),
    "hatvalues" => x -> num(MU.hatvalues(x)), "hatvalues_matrix" => x -> num(MU.hatvalues(x; type="matrix")),
    "blup" => x -> lst(MU.blup(x), ("pred", "se", "pi.lb", "pi.ub")), "ranef" => x -> lst(MU.ranef(x), ("pred", "se", "pi.lb", "pi.ub")),
    "rstandard" => x -> lst(MU.rstandard(x), ("resid", "se", "z")), "rstudent" => x -> lst(MU.rstudent(x), ("resid", "se", "z")),
    "influence" => x -> (r = MU.influence(x); (cat_((r["inf"][n] for n in ("rstudent", "dffits", "cook.d", "cov.r", "tau2.del", "QE.del", "hat", "weight"))..., r["ids"][Bool.(r["not.na"])]), r["inf"]["slab"], utxt(r, r["inf"]["slab"]))),
    "cooks_distance" => x -> num(MU.cooks_distance(x)), "dfbetas" => x -> (r = MU.dfbetas(x); (cat_((r[n] for n in first(keys(r), np(x)))...), r["slab"], nothing)),
    "leave1out" => x -> lst(MU.leave1out(x), ("estimate", "se", "pval", "ci.lb", "ci.ub", "Q", "Qp")),
    "cumul" => x -> lst(MI.cumul(x), ("estimate", "se", "pval", "ci.lb", "ci.ub")),
    "baujat" => x -> fr(MU.baujat(x; draw=false), (:x, :y, :ids)), "radial" => x -> fr(MU.radial(x; draw=false), (:x, :y, :ids)),
    "qqnorm" => x -> (r = MU.qqnorm(x; envelope=false, draw=false); num(r.x, r.y)), "forest" => x -> num(MU.forest(x; draw=false).rows),
    "funnel" => x -> fr(MU.funnel(x; draw=false), (:x, :y)), "regplot" => x -> fr(MU.regplot(x; mod="ablat", draw=false), (:ids, :xi, :yi)),
    "labbe" => x -> (MU.labbe(x); num(0)), "llplot" => x -> (MU.llplot(x); num(0)), "plot" => x -> (MU.plot(x; draw=false); num(0)),
    "gosh" => x -> num(length(MU.gosh(x; subsets=5, progbar=false).res.QE)),
    "permutest" => x -> num(MU.permutest(x; iter=20, seed=1).pval), "profile" => x -> num(MU.profile(x; steps=4)["ll"]),
    "simulate" => x -> (r = MU.simulate(x; nsim=2, seed=1); (vec(r.values), r.rownames, nothing)),
    "ranktest" => x -> (r = MU.ranktest(x); num(r["tau"], r["pval"])), "regtest" => x -> (r = MU.regtest(x); num(r["zval"], r["pval"])),
    "fsn" => x -> num(MU.fsn(x)["fsnum"]), "tes" => x -> (r = MU.tes(x); num(r["O"], r["E"], r["pval"])), "hettest" => x -> num(MU.hettest(x; seed=1)["pval"]),
    "hc" => x -> (r = MU.hc(x); num(r["beta"], r["se"], r["ci.lb"], r["ci.ub"])),
    "selmodel" => x -> (r = MU.selmodel(x; type="stepfun", steps=0.5); num(r.beta, r.delta)),
    "trimfill" => x -> (r = MU.trimfill(x); (cat_(r["k0"], r["se.k0"], MU.coef(r), r["k.all"], r["ids"]), r["slab"], txt(r))),
    "robust" => x -> (r = MU.robust(x; cluster=[mod1(i, 6) for i in 1:x.k_all]); (cat_(r["se"], r["dfs"], r["zval"]), nothing, txt(r))),
    "update" => x -> (r = MU.update(x; method="DL"); (cat_(r.beta, r.se, r.tau2, r.k), r.slab, txt(r))),
    "formula" => x -> (nothing, [something(MU.formula(x), "NULL")], nothing), "formula_yi" => x -> (nothing, [something(MU.formula(x; type="yi"), "NULL")], nothing),
    "model_matrix" => x -> num(MU.model_matrix(x)),
    "vif" => x -> (r = MU.vif(x); (cat_(r["vifs"]), nothing, txt(r))), "vif_table" => x -> (nothing, nothing, txt(MU.vif(x; table=true))),
    "vif_sim" => x -> num(MU.vif(x; sim=5, seed=1)["prop"]), "vif_reest" => x -> num(MU.vif(x; reestimate=true)["vifs"]),
    "deltamethod" => x -> (r = MU.deltamethod(x; fun=np(x) == 1 ? (b -> b .^ 2) : np(x) == 2 ? ((b1, b2) -> b1 + 3 * b2) : ((b1, b2, b3) -> b1 + 3 * b2)); num(r.tab.coef, r.tab.se)),
    "pairmat" => x -> (r = MU.pairmat(x; btt=1:np(x)); num(vec(collect(r)))), "reporter" => x -> (x isa MU.RobustRma && MU.reporter(x); num(0))]

const ACCIDENT = Set([
    [("tfsub", f) for f in ("leave1out", "cumul", "robust")];                    # x$k.all is wrong after trimfill() of a fit with 'subset'
    ("tftf", "simulate");                                                        # two studies are called "Filled 1"
    ("extra", "emm_tf");                                                         # the refit has no data frame
    ("csna", "forest");                                                          # clubSandwich and rows that were dropped
    [(f, "deltamethod") for f in ("csmod", "csmod2", "csna", "csnt", "csz", "cssp")]])   # isSymmetric() of a clubSandwich matrix
const SEARCH = ("selmodel", "profile", "tes")   # numerical searches

function call(f, x)
    with_logger(NullLogger()) do
        try
            MU.RRngCore.set_seed(1)
            (f(x), nothing)
        catch e
            (nothing, hasproperty(e, :msg) ? String(e.msg) : sprint(showerror, e))
        end
    end
end
tonum(v) = v === missing || v === nothing ? NaN : Float64(v)
near(a, b, tol) = (isnan(a) && isnan(b)) || a == b || abs(a - b) <= tol * max(1e-6, abs(a), abs(b))
lines_(s) = filter(!isempty, rstrip.(split(s, '\n')))
rmsg(s) = replace(s, r"^(error in evaluating the argument '\w+' in selecting a method for function '[\w.]+': )+" => "")

# calls that take several fits, or that are made on chosen fits only; `F` maps the names of the fits to the fits
ap(r) = (cat_(r.parms_f, r.parms_r, r.LRT, r.pval, r.QE_f, r.QE_r, r.R2 === nothing ? () : r.R2), nothing, txt(r))
em(r) = num(r.bhat, r.V, r.df, r.sigma)
const EXTRA = [
    "anova_rb" => F -> ap(MU.anova(F["rbmod1"], F["rb"])), "anova_rml" => F -> ap(MU.anova(F["rml1"], F["rml0"])), "anova_cml" => F -> ap(MU.anova(F["cml1"], F["cml0"])),
    "anova_mix1" => F -> ap(MU.anova(F["ml1"], F["rml0"])), "anova_mix2" => F -> ap(MU.anova(F["rml1"], F["ml0"])), "anova_mix3" => F -> ap(MU.anova(F["tf"], F["re"])),
    "anova_mix4" => F -> ap(MU.anova(F["re"], F["tf"])),
    "aic_rb_re" => F -> num(MU.AIC(F["rb"], F["re"]).AIC), "bic_re_cs" => F -> num(MU.BIC(F["re"], F["cs"]).BIC), "fit_tf_re" => F -> num(MU.fitstats(F["re"], F["tf"])),
    "cook_rb" => F -> num(MU.influence(F["rbmod1"]; measure="cooks.distance")), "upd_tf" => F -> (r = MU.update(F["tf"]; method="ML"); num(r.k, r.tau2, r.beta)),
    "upd_tfdig" => F -> (nothing, nothing, txt(MU.update(F["tfslab"]; method="REML"))), "upd_tfrob" => F -> (nothing, nothing, txt(MU.update(F["rbtf"]; method="ML"))),
    "perm_FE" => F -> num(MU.permutest(F["tfFE"]; iter=20, seed=1).pval),
    "emm_rb" => F -> em(MU.emmprep_args(F["rbmod"])), "emm_cs" => F -> em(MU.emmprep_args(F["csmod"])), "emm_tf" => F -> (r = MU.emmprep_args(F["tf"]); num(r.bhat, r.V)),
    "addpoly_rb" => F -> (MU.addpoly(F["rb"]; rec=MU.forest(F["re"]; draw=false).rec); num(0)), "addpoly_cs" => F -> (MU.addpoly(F["cs"]; rec=MU.forest(F["re"]; draw=false).rec); num(0)),
    "vif_btt" => F -> (r = MU.vif(F["csmod2"]; btt=2:3); (cat_(r["vifs"]), nothing, txt(r))),
    "robust_rob3" => F -> (r = MU.robust(F["rbmod"]; cluster=G, digits=3); (r["se"], nothing, txt(r))),
    "digits_tf" => F -> (nothing, nothing, txt(F["tfslab"]) * "\n" * txt(MU.robust(F["tfslab"]; cluster=1:F["tfslab"].k_all)))]

# "" when the port agrees with R
function difference(fit, name, res, err, status, slab, vals, text)
    status == "err" && return (fit, name) in ACCIDENT ? (err === nothing ? "" : "stops: $err") :
        err === nothing ? "R stops: $(rmsg(text))" : rstrip(err) == rstrip(rmsg(text)) ? "" : "message: $err | R: $(rmsg(text))"
    err === nothing || return "stops: $err"
    v, s, t = res
    out = String[]
    if v !== nothing
        g = tonum.(v isa AbstractArray ? vec(v) : [v]); w = isempty(vals) ? Float64[] : parse.(Float64, split(vals, ','))
        tol = name in SEARCH ? 1e-6 : 1e-8
        length(g) == length(w) && all(near.(g, w, tol)) || push!(out, "numbers: $(first(g, 6)) ($(length(g))) | R: $(first(w, 6)) ($(length(w)))")
    end
    s === nothing || isempty(slab) || join(string.(s), "|") == slab || push!(out, "labels: $(join(string.(s), "|")) | R: $slab")
    if t !== nothing && !isempty(text)
        a, b = lines_(t), lines_(replace(text, "\\n" => "\n"))
        i = findfirst(i -> get(a, i, "") != get(b, i, ""), 1:max(length(a), length(b)))
        i === nothing || push!(out, "text line $i: $(repr(get(a, i, ""))) | R: $(repr(get(b, i, "")))")
    end
    return join(out, "; ")
end

@testset "rma.uni methods on trimfill() and robust() results" begin
    want = Dict((c[1], c[2]) => c[3:6] for c in (split(l, '\t') for l in eachline(joinpath(@__DIR__, "oracle_uni_classes", "oracle.tsv"))))
    @test length(want) == length(FITS) * length(CALLS) + length(EXTRA)
    for (fit, mk) in FITS
        x = with_logger(mk, NullLogger())
        @testset "$fit" begin
            for (name, f) in CALLS
                res, err = call(f, x)
                d = difference(fit, name, res, err, want[(fit, name)]...)
                isempty(d) || println("DIFF $fit $name: $d")
                @test isempty(d)
            end
        end
    end
    F = with_logger(NullLogger()) do
        F = Dict{String,Any}(k => mk() for (k, mk) in FITS)
        F["ml1"] = uni(mods=A1, method="ML"); F["ml0"] = uni(method="ML"); F["re"] = uni()
        F["rml1"] = rb(F["ml1"]); F["rml0"] = rb(F["ml0"]); F["cml1"] = cs(F["ml1"]); F["cml0"] = cs(F["ml0"])
        F
    end
    @testset "extra" begin
        for (name, f) in EXTRA
            res, err = call(f, F)
            d = difference("extra", name, res, err, want[("extra", name)]...)
            isempty(d) || println("DIFF extra $name: $d")
            @test isempty(d)
        end
    end
end
