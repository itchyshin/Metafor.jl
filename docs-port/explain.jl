# SPDX-License-Identifier: GPL-2.0-only
#
# Plain-language layer for the Julia documentation site (included by gen.jl).
# Nothing here measures anything. Every number quoted in a "Reading this" line is read from the printed or
# recorded values of the page it appears on (the example spec's comparison rows, or the fitted objects that the
# Getting started code just created). Statistics glosses use the standard definitions:
#   tau^2 = between-study variance; I^2 = estimated share of the total variability that is due to between-study heterogeneity rather than sampling error;
#   Q tests whether studies differ more than chance; QM tests the moderators; REML = default estimator for tau^2.

using Printf

const NV_DEF = "Not verified (written NOT VERIFIED in the lists of the worked examples) means no comparison with R is on record for this output. Where a function was checked in one worked example, or in the R 5.3-4 cross-check on simulated data, its page says so, but that does not turn Not verified into a match label. It may well be right, but we cannot say so. It does not mean the result is wrong."
const NV_SHORT = "not yet compared with R"

# ---------------------------------------------------------------- number helpers
f4(x) = @sprintf("%.4f", x)
f2(x) = @sprintf("%.2f", x)
function fp(p)
    p < 1e-4 && return "< 0.0001"
    return "= " * f4(p)
end
fnum(x) = x isa Real ? string(round(x; digits = 4)) : string(x)
cmprow(d, q) = (i = findfirst(r -> r["quantity"] == q, d["comparison"]); i === nothing ? nothing : d["comparison"][i])
cmpj(d, q) = (r = cmprow(d, q); r === nothing ? nothing : r["julia"])
realvec(x) = [Float64(v) for v in x if v isa Real]

# largest recorded absolute difference between Julia and R over the comparison table of one example
function maxdiff(d)
    vals = Float64[]
    for r in d["comparison"]
        v = get(r, "abs_diff_julia", nothing)
        v isa Real && push!(vals, Float64(v))
    end
    isempty(vals) ? nothing : maximum(vals)
end

function diff_sentence(d)
    m = maxdiff(d)
    m === nothing && return ""
    s = "The largest absolute difference between Julia and the R reference anywhere in the table is $(@sprintf("%.2g", m))."
    # which row it comes from, and whether R only printed that value rounded
    big = nothing
    for r in d["comparison"]
        v = get(r, "abs_diff_julia", nothing)
        v isa Real && Float64(v) == m && (big = r; break)
    end
    if big !== nothing
        s *= " It comes from the row \"$(big["quantity"])\"."
        rounded = occursin("rounded", string(get(big, "r_provenance", ""))) || haskey(big, "rounding_note")
        rounded && m > 1e-8 && (s *= " R printed that reference value rounded (to 4 decimals, or 2 for I^2, H^2 and R^2), so a difference of this size is R's rounding, not a difference in the computation.")
    end
    if m <= 1e-8
        s *= " That is about the size of floating-point rounding noise for numbers of this size, far too small to change any conclusion."
    elseif m <= 1e-3
        s *= " That is small."
    end
    s
end

# ---------------------------------------------------------------- shared glosses
const GL = Dict(
    "yivi"   => "<strong>yi</strong> is the effect size of each study and <strong>vi</strong> its sampling variance (how uncertain that study's estimate is; smaller means more precise).",
    "logrr"  => "A <strong>risk ratio</strong> compares the chance of the event (here tuberculosis) in two groups. It is analysed on the log scale: a log risk ratio below 0 means a risk ratio below 1, that is fewer cases in the vaccinated group.",
    "tau2"   => "<strong>tau^2</strong> is the between-study variance: how much the true effects differ from study to study.",
    "I2"     => "<strong>I^2</strong> is the estimated share of the total variability (between-study heterogeneity plus sampling error) that is due to between-study heterogeneity rather than to sampling error. It is an estimate, and it is not the size of the differences between studies.",
    "H2"     => "<strong>H^2</strong> is the total variability divided by the sampling variability (a value of 1 means no extra variability between studies).",
    "Q"      => "<strong>Q</strong> tests whether the studies differ more than chance alone would produce.",
    "REML"   => "<strong>REML</strong> is the default way of estimating tau^2.",
    "ci"     => "A <strong>confidence interval</strong> (ci) is the range of plausible values for the average effect; a <strong>prediction interval</strong> (pi) is the range in which the true effect of a new study would be expected to fall, so it is wider.",
    "mod"    => "A <strong>moderator</strong> is a study-level variable (such as latitude) that might explain why effects differ between studies.",
    "QM"     => "<strong>QM</strong> tests whether the moderators, taken together, explain any of the differences between studies; <strong>QE</strong> tests whether the studies still differ more than chance after accounting for the moderators.",
    "wald"   => "A <strong>Wald test</strong> asks whether one coefficient (or a set of them) is different from zero.",
    "transf" => "<strong>transf = exp</strong> converts results from the log scale back to a plain ratio.",
    "ctrl"   => "The fitting routine stops when the estimate changes by less than a threshold or after a maximum number of rounds (maxiter). On some pages these settings were tightened (threshold 1e-12, maxiter 1000) so that R and Julia reach the same answer; for your own data you normally do not need to set them.",
    "absdiff" => "<strong>Absolute difference</strong> is |Julia value minus R value|; a very small number means the two agree to nearly every digit. Where R printed a value to only 2 or 4 decimals, the difference can be much larger because it is R's rounding; the page says so for those rows.",
    "smd"    => "A <strong>standardized mean difference</strong> is the difference between two group means expressed in standard-deviation units, so studies on different scales can be combined.",
    "funnel" => "A <strong>funnel plot</strong> shows each study's effect against its precision; if small studies report systematically different effects from large ones the plot is lopsided (asymmetric), which can be a sign of publication bias.",
)
glossary(keys) = "<ul class=\"gloss-list\">" * join(["<li>$(GL[k])</li>" for k in keys], "") * "</ul>"

# ---------------------------------------------------------------- per-example plain text
# id => (plain title, what the page does in plain words, glossary keys, Getting-the-data reminder is added by gen.jl)
const EXPLAIN = Dict(
    "escalc-rr-bcg" => ("Turning the 13 BCG vaccine trials' 2x2 counts into one effect size per trial",
        "Each trial counted how many vaccinated and unvaccinated people did and did not get tuberculosis. escalc turns those four counts into one number per trial (the log risk ratio) plus a measure of how uncertain it is. This is the first step before any meta-analysis.",
        ["yivi", "logrr", "absdiff"]),
    "rma-reml-confint-predict-bcg" => ("Pooling the 13 BCG trials into one average effect, and how much trials differ",
        "A random-effects model averages the 13 trials while allowing the true effect to differ between trials. The page then gives a confidence interval for how much trials differ, and converts the average back from the log scale to a risk ratio, with a prediction interval.",
        ["tau2", "I2", "H2", "Q", "REML", "ci", "transf", "ctrl", "absdiff"]),
    "rma-moderators-bcg" => ("Does the vaccine's effect change with latitude and year?",
        "A meta-regression asks whether trial-level variables explain why the trials' effects differ. Here the two variables are absolute latitude (ablat, the distance of the trial site from the equator in degrees) and the year of the trial. The page also tests the latitude coefficient on its own and predicts the effect for one new combination of latitude and year.",
        ["mod", "QM", "wald", "tau2", "I2", "REML", "ci", "absdiff"]),
    "escalc-smd-normand" => ("Comparing treatment and control group means across nine studies, then pooling them",
        "Nine studies each report a mean, a standard deviation and a sample size for a treatment group and a control group. escalc turns each study into a standardized mean difference, a random-effects model pools the nine, and a prediction interval shows where the true effect of a new study would be expected to fall.",
        ["smd", "yivi", "tau2", "I2", "Q", "REML", "ci", "ctrl", "absdiff"]),
    "leave1out-bcg" => ("Does any single trial drive the pooled result? (leave-one-out analysis)",
        "Leave-one-out analysis refits the random-effects model once for each trial, leaving that trial out, to see whether the pooled result depends on any single trial. The same call can also drop a whole group of trials at once (here the trials are grouped by how participants were assigned to treatment: alternate, random or systematic) and can report risk ratios instead of log risk ratios.",
        ["tau2", "I2", "H2", "Q", "transf", "logrr"]),
    "regtest-ranktest-bcg" => ("Checking for funnel-plot asymmetry (a possible sign of publication bias) with two tests",
        "A funnel plot is only a picture, so asymmetry is usually checked with a test. Both tests below ask whether small studies report different effects from large ones. The first is a regression test of the same kind as Egger's test (the metafor default, which also lets you add other moderators); the second is the rank correlation test (Begg and Mazumdar's test). A small p-value suggests asymmetry. Both have low power with few studies (here 13).",
        ["funnel", "ctrl", "absdiff"]),
)

# Julia-specific code notes (plain language) shown under the Julia code block
const CODENOTE = Dict(
    "escalc-rr-bcg" => "<code>read_metadat</code> loads a CSV file that you export once from R's metadat package; <code>escalc(\"RR\"; ai, bi, ci, di)</code> asks for the log risk ratio from the four cell counts of each 2x2 table (events and non-events in the vaccinated group, then in the control group).",
    "rma-reml-confint-predict-bcg" => "<code>summary</code>, <code>confint</code> and <code>predict(res; transf = exp)</code> each print one block of output below. <code>transf = exp</code> converts the log risk ratio back to a risk ratio, where a value below 1 means fewer tuberculosis cases among the vaccinated.",
    "rma-moderators-bcg" => "In R you write <code>mods = ~ ablat + year</code>. In Julia you pass the columns by name: <code>mods = (ablat = ..., year = ...)</code> (a small named set of columns of decimal numbers, called a NamedTuple).",
    "escalc-smd-normand" => "<code>summary(e)</code> adds the standard error of each study, its z value, p-value and confidence limits. Julia prints a warning (not an error) that some effect sizes are larger than 2 in absolute value; it is not part of the output blocks and does not change the numbers.",
    "leave1out-bcg" => "In Julia the code writes <code>Metafor.leave1out(...)</code> with the package name in front. That is optional: <code>leave1out</code> is an exported name, so plain <code>leave1out(...)</code> is the same function (the earlier version of the influence functions; see Limitations). The <code>cluster</code> option drops a whole group of trials at once. The <code>NA</code> in the standard-error column after <code>transf = exp</code> is expected: a standard error is not defined after back-transformation, in R and Julia alike.",
    "regtest-ranktest-bcg" => "<code>regtest(res)</code> uses the default <code>model = \"rma\"</code>; <code>model = \"lm\"</code> is the classical Egger test, which reports a t value (stored under the name zval). <code>predictor = sei</code> means the standard error of each effect. The results come back as a lookup table (a Julia Dict): read a value by name, for example <code>rt[\"pval\"]</code>. The R block shows saved reference numbers, not what R prints on screen. The rank test's <code>tau</code> is Kendall's rank correlation, not the heterogeneity tau of the other pages.",
)

# Plain-words glosses for the NOT VERIFIED items of the specs (matched by a distinctive substring; the original item is always shown unchanged)
const NVGLOSS = [
    "ni attribute" => "In plain words: the stored sample sizes in the Julia result were not looked at.",
    "R output block is from R metafor 5.0-1" => "In plain words: the R text on this page came from an older R version (5.0-1), so it is a cross-check, not a 5.3-4 result.",
    "prediction interval is verified only to the 4 decimals" => "In plain words: the interval was compared after rounding to four decimals, not at full precision.",
    "R code block was run live only in metafor 5.0-1" => "In plain words: the R code was run only in the older R version as a cross-check; the 5.3-4 numbers are stored reference values.",
    "formatted print() text" => "In plain words: the exact text R prints on screen was not captured; the page shows R's stored numbers instead.",
    "BCG data used for the reference output" => "In plain words: the data behind the stored R numbers and the CSV you load yourself were not compared row by row.",
    "A fresh run of R metafor 5.3-4" => "In plain words: R 5.3-4 was not re-run for this page; the R column is its stored output.",
    "printed predict(transf=exp) text" => "In plain words: R's printed text was made with R's default fitting settings, and was only checked to four decimals.",
    "That the CSV export used here" => "In plain words: it was not checked that the CSV you export is identical to the data behind the stored R numbers, beyond the agreement of the computed values in the table.",
    "printed precision (4 dp" => "In plain words: R printed these values rounded (dp = decimal places; 4 decimals, or 2 for I^2, H^2 and R^2), so agreement beyond that rounding was not checked.",
    "Full-precision standard errors, test statistics" => "In plain words: these values were compared only at R's printed precision; the older R 5.0-1 numbers are a cross-check, not the reference.",
    "The R code on this page was run live only with R 5.0-1" => "In plain words: the R code was run only in the older R version; the 5.3-4 numbers are stored reference output.",
    "Only the default optimiser control" => "In plain words: only R's default fitting settings were compared with R; other settings were not.",
    "The printed text for leave1out(res, transf=exp)" => "In plain words: the numbers were compared with R 5.3-4, but the printed layout of these two variants was compared only with the older R 5.0-1.",
    "influence(), cooks_distance, rstudent" => "In plain words: these outlier and influence diagnostics were not run in this example. Read \"covered by the test suites\" with care: the test cases that match R (446 of 446) were run through a newer set of these functions that is not exported. The versions you get under these names are not measured against R by any test group (see Limitations).",
]
nvgloss(x) = (i = findfirst(p -> occursin(p.first, x), NVGLOSS); i === nothing ? "" : " <span class=\"gloss\">" * NVGLOSS[i].second * "</span>")

# An item that is only a template artifact (no content) is not shown
skip_nv(x) = occursin(r"^\W*The\W*$", x)

# ---------------------------------------------------------------- "Reading this" for each example, from the recorded values
function reading(d)
    id = d["id"]
    if id == "escalc-rr-bcg"
        ys = [(i, cmpj(d, "yi[$i]")) for i in 1:50 if cmprow(d, "yi[$i]") !== nothing]
        vs = [(i, cmpj(d, "vi[$i]")) for i in 1:50 if cmprow(d, "vi[$i]") !== nothing]
        k = length(ys); neg = count(t -> t[2] < 0, ys); pos = [t[1] for t in ys if t[2] >= 0]
        lo = argmin([t[2] for t in vs]); hi = argmax([t[2] for t in vs])
        return "The table has one row per trial ($k trials). yi is the log risk ratio: $neg of the $k trials have yi below 0 (fewer tuberculosis cases among the vaccinated), and trial" * (length(pos) == 1 ? " " : "s ") * join(string.(pos), " and ") * (length(pos) == 1 ? " has" : " have") * " yi above 0. vi says how uncertain each trial's estimate is: trial $(vs[lo][1]) is the most precise (vi = $(f4(vs[lo][2]))) and trial $(vs[hi][1]) the least precise (vi = $(f4(vs[hi][2])))."
    elseif id == "rma-reml-confint-predict-bcg"
        est = cmpj(d, "estimate"); lb = cmpj(d, "ci_lb"); ub = cmpj(d, "ci_ub"); p = cmpj(d, "pval")
        t2 = cmpj(d, "tau2"); t2l = cmpj(d, "confint tau2 ci_lb"); t2u = cmpj(d, "confint tau2 ci_ub")
        i2 = cmpj(d, "I2"); qe = cmpj(d, "QE"); qp = cmpj(d, "QEp")
        pr = cmpj(d, "predict exp pred"); pl = cmpj(d, "predict exp ci_lb"); pu = cmpj(d, "predict exp ci_ub")
        il = cmpj(d, "predict exp pi_lb"); iu = cmpj(d, "predict exp pi_ub")
        pct = abs(1 - pr) * 100
        s = "The pooled log risk ratio is $(f4(est)) (95% confidence interval $(f4(lb)) to $(f4(ub)), p $(fp(p))). On the risk-ratio scale that is $(f4(pr)) ($(f4(pl)) to $(f4(pu))): " * (pr < 1 ? "about $(round(Int, pct))% fewer tuberculosis cases among the vaccinated, on average. " : "about $(round(Int, pct))% more tuberculosis cases among the vaccinated, on average. ")
        s *= "The trials differ from one another: tau^2 = $(f4(t2)) (95% confidence interval $(f4(t2l)) to $(f4(t2u))), I^2 = $(f2(i2))%, and the Q test gives Q = $(f4(qe)), p $(fp(qp)). "
        s *= "The 95% prediction interval, $(f4(il)) to $(f4(iu)), is the range in which the true risk ratio of a new trial would be expected to fall" * (iu > 1 ? ". Because the upper limit is above 1, the interval includes true effects up to about $(round(Int, (iu - 1) * 100))% higher risk in the vaccinated group, so in a new setting the true effect could range from strongly protective to possibly harmful (the upper limit is a risk ratio of $(f4(iu)); it is the edge of the range, so a harmful true effect cannot be ruled out, but it is not an estimate of harm). The average of $(f4(pr)) therefore hides a wide range of true effects: with I^2 about $(round(Int, i2))% (the estimated share of total variability due to between-study heterogeneity rather than sampling error; it is not the size of the differences between trials), most of the variability between trials is estimated to be real heterogeneity, so the average alone does not describe what a new trial would show." : ".")
        return s
    elseif id == "rma-moderators-bcg"
        ea = cmpj(d, "estimate: ablat"); la = cmpj(d, "ci lower: ablat"); ua = cmpj(d, "ci upper: ablat"); pa = cmpj(d, "p-value: ablat")
        ey = cmpj(d, "estimate: year"); py = cmpj(d, "p-value: year")
        qm = cmpj(d, "QM (df=2)"); qmp = cmpj(d, "QM p-value"); qe = cmpj(d, "QE (df=10)"); qep = cmpj(d, "QE p-value")
        bq = cmpj(d, "anova btt=2: QM (df=1)"); bp = cmpj(d, "anova btt=2: p-value")
        pm = cmpj(d, "prediction at (ablat=30, year=1950)"); pl = cmpj(d, "prediction ci lower"); pu = cmpj(d, "prediction ci upper")
        il = cmpj(d, "prediction interval lower"); iu = cmpj(d, "prediction interval upper"); r2 = cmpj(d, "R2 (%)")
        s = "Latitude: the coefficient for ablat is $(f4(ea)) per degree (95% confidence interval $(f4(la)) to $(f4(ua)), p $(fp(pa))). " * (ea < 0 && pa < 0.05 ? "The log risk ratio is lower, meaning stronger protection, in trials farther from the equator. " : "")
        s *= "Year: the coefficient is $(f4(ey)) (p $(fp(py)))" * (py >= 0.05 ? ", so there is no clear evidence of a time trend once latitude is in the model. " : ". ")
        s *= "QM = $(f4(qm)) (p $(fp(qmp))) tests the two moderators together; QE = $(f4(qe)) (p $(fp(qep))) asks whether the trials still differ more than chance after accounting for them. R^2 = $(f2(r2))% is the share of the between-trial variance (tau^2) that the moderators account for. "
        s *= "The separate Wald test of the latitude coefficient gives QM = $(f4(bq)), p $(fp(bp)). The intercept (intrcpt) is the predicted log risk ratio at latitude 0 and year 0, which is not meaningful on its own. "
        s *= "At latitude 30 and year 1950 the predicted log risk ratio is $(f4(pm)) (95% confidence interval $(f4(pl)) to $(f4(pu)); prediction interval $(f4(il)) to $(f4(iu))). "
        s *= "These results match R only at R's default fitting settings, that is, at the point where R's own routine stops, which is not necessarily the best fit. With tighter settings (threshold 1e-12, maxiter 1000) the intercept and tau^2 move slightly in Julia, and then the printed intercept and QM no longer match R 5.3-4 (the sizes are in the Notes)."
        return s
    elseif id == "escalc-smd-normand"
        est = cmpj(d, "pooled estimate (rma REML, control threshold 1e-12, maxiter 1000); R metafor 5.3-4")
        lb = cmpj(d, "pooled ci_lb (rma REML, control threshold 1e-12, maxiter 1000); R metafor 5.3-4"); ub = cmpj(d, "pooled ci_ub (rma REML, control threshold 1e-12, maxiter 1000); R metafor 5.3-4")
        p = cmpj(d, "pooled p-value (rma REML, control threshold 1e-12, maxiter 1000); R metafor 5.3-4")
        t2 = cmpj(d, "tau2 (rma REML, control threshold 1e-12, maxiter 1000); R metafor 5.3-4"); i2 = cmpj(d, "I2 (%) (rma REML, control threshold 1e-12, maxiter 1000); R metafor 5.3-4")
        q = cmpj(d, "Q (df = 8) (rma REML, control threshold 1e-12, maxiter 1000); R metafor 5.3-4"); qp = cmpj(d, "Q p-value (rma REML, control threshold 1e-12, maxiter 1000); R metafor 5.3-4")
        il = cmpj(d, "95% prediction interval lower (predict, same model); R metafor 5.3-4 printed text, 4 decimals"); iu = cmpj(d, "95% prediction interval upper (predict, same model); R metafor 5.3-4 printed text, 4 decimals")
        ys = Float64[]; lo_ = Float64[]; hi_ = Float64[]
        for r in d["comparison"]
            startswith(r["quantity"], "yi (effect size") && (ys = realvec(r["julia"]))
            startswith(r["quantity"], "ci.lb (per study)") && (lo_ = realvec(r["julia"]))
            startswith(r["quantity"], "ci.ub (per study)") && (hi_ = realvec(r["julia"]))
        end
        k_ = length(ys); negs = [i for i in 1:k_ if ys[i] < 0]
        sig = [i for i in 1:k_ if lo_[i] > 0 || hi_[i] < 0]
        big = [i for i in 1:k_ if abs(ys[i]) > 1]
        s = "Each yi is the effect size (SMD): the difference between the two group means in standard-deviation units. This page does not define which direction is better, so read the sign only as the direction of the difference. $(length(negs)) of the $k_ studies have yi below 0 (" * (length(negs) == 1 ? "study " : "studies ") * join(string.(negs), ", ") * "). Studies " * join(string.(big), " and ") * " are far larger in size ($(join(f4.(ys[big]), " and "))); the other negative studies lie between $(f4(minimum(ys[setdiff(negs, big)]))) and $(f4(maximum(ys[setdiff(negs, big)]))). The studies whose own 95% confidence interval excludes 0 are " * join(string.(sig), ", ") * ". "
        s *= "The pooled estimate is $(f4(est)) (95% confidence interval $(f4(lb)) to $(f4(ub)), p $(fp(p)))" * (lb < 0 < ub ? ": the interval includes 0, so this average is not statistically distinguishable from 0, although most individual studies are negative. " : ". ")
        s *= "The studies differ by more than chance: tau^2 = $(f4(t2)) (between-study variance), I^2 = $(f2(i2))% (the estimated share of total variability due to between-study heterogeneity rather than sampling error), and the Q test gives Q = $(f4(q)), p $(fp(qp)). The 95% prediction interval is $(f4(il)) to $(f4(iu)), so the true effect of a new study could plausibly lie on either side of 0."
        return s
    elseif id == "leave1out-bcg"
        est = realvec(cmprow(d, "leave1out(res): estimate")["julia"]); ex = realvec(cmprow(d, "leave1out(res, transf=exp): estimate")["julia"])
        cu = realvec(cmprow(d, "leave1out(res): ci.ub")["julia"]); i2 = realvec(cmprow(d, "leave1out(res): I2")["julia"]); t2 = realvec(cmprow(d, "leave1out(res): tau2")["julia"])
        ce = realvec(cmprow(d, "leave1out(res, cluster=alloc): estimate")["julia"]); cp = realvec(cmprow(d, "leave1out(res, cluster=alloc): pval")["julia"])
        qpv = realvec(cmprow(d, "leave1out(res): Qp")["julia"]); qv = realvec(cmprow(d, "leave1out(res): Q")["julia"])
        full_q = cmpj(JSON.parsefile(joinpath(@__DIR__, "examples", "rma-reml-confint-predict-bcg.json")), "QE")
        full_i2 = cmpj(JSON.parsefile(joinpath(@__DIR__, "examples", "rma-reml-confint-predict-bcg.json")), "I2")
        s = "Dropping any single trial moves the pooled log risk ratio only between $(f4(minimum(est))) and $(f4(maximum(est))) (risk ratios $(f4(minimum(ex))) to $(f4(maximum(ex))))" * (all(<(0), cu) ? ", and the 95% confidence interval stays below 0 in every refit, so no single trial drives the result. " : ". ")
        s *= "The heterogeneity measures change noticeably across the refits: I^2 ranges from $(f2(minimum(i2)))% (lowest when trial $(argmin(i2)) is left out) to $(f2(maximum(i2)))%, and tau^2 from $(f4(minimum(t2))) (lowest when trial $(argmin(t2)) is left out) to $(f4(maximum(t2))). Heterogeneity stays high in every refit: I^2 never falls below $(f2(minimum(i2)))%, and Q stays highly significant (largest Q p-value over the refits $(fp(maximum(qpv)))). One trial does matter for the amount of heterogeneity, though: leaving out trial $(argmin(i2)) lowers I^2 from $(f2(full_i2))% (all $(length(est)) trials) to $(f2(minimum(i2)))% and Q from $(f2(full_q)) to $(f2(qv[argmin(i2)])) (about $(round(Int, (1 - qv[argmin(i2)] / full_q) * 100))% lower). Even so, the remaining trials still differ far more than chance would produce, so no single trial accounts for all of the differences between trials. In the output the row labelled -8 means the fit with trial 8 left out. "
        s *= "Leaving out a whole allocation group gives pooled log risk ratios of $(f4(ce[1])) (without alternate), $(f4(ce[2])) (without random) and $(f4(ce[3])) (without systematic); the weakest of these, $(f4(ce[2])) (closest to 0), still has p $(fp(cp[2]))."
        return s
    elseif id == "regtest-ranktest-bcg"
        z = cmpj(d, "regtest, model = rma: z value"); pz = cmpj(d, "regtest, model = rma: p value")
        t = cmpj(d, "regtest, model = lm: t value (reported as zval)"); pt = cmpj(d, "regtest, model = lm: p value")
        k = cmpj(d, "ranktest: Kendall tau"); pk = cmpj(d, "ranktest: p value (exact)"); pe = cmpj(d, "ranktest, exact = FALSE: p value")
        allp = [pz, pt, pk, pe]
        s = "The regression test gives z = $(f4(z)), p $(fp(pz)); the classical version (model = lm) gives t = $(f4(t)), p $(fp(pt)). The rank correlation test gives Kendall's tau = $(f4(k)), p $(fp(pk)) (p $(fp(pe)) with exact = FALSE). "
        s *= all(>=(0.05), allp) ? "All four p-values are above 0.05, so there is no evidence of funnel-plot asymmetry in these trials. With so few trials the tests have low power, so this is not proof that publication bias is absent." : "At least one p-value is below 0.05, which suggests funnel-plot asymmetry; with so few trials the tests have low power."
        return s
    end
    ""
end

# ---------------------------------------------------------------- Getting started: "Reading this" from the fitted objects
function getting_started_reading(title, sandbox)
    ev(x) = Core.eval(sandbox, x)
    try
        if title == "Effect sizes with escalc"
            yi = collect(ev(:(dat.yi))); k = length(yi); neg = count(<(0), yi)
            return "Each row is one study (here $k invented 2x2 tables). The columns ai and bi are the counts with and without the event in group 1, and ci and di are the same for group 2; \"RR\" asks for the log risk ratio. yi is that log risk ratio ($neg of the $k are below 0, meaning lower risk in group 1) and vi is its sampling variance (how uncertain each study's estimate is; smaller is more precise)."
        elseif title == "Random-effects model"
            f = ev(:fit); b = f.beta[1]; l = f.ci_lb[1]; u = f.ci_ub[1]; p = f.pval[1]
            s = "The pooled log risk ratio is $(f4(b)) (95% confidence interval $(f4(l)) to $(f4(u)), p $(fp(p)))" * (l < 0 < u ? ": the interval includes 0, so these six invented studies show no clear overall effect. " : ". ")
            s *= "tau^2 = $(f4(f.tau2)) is the between-study variance (how much the true effects differ from study to study). I^2 = $(f2(f.I2))% is the estimated share of the total variability that is due to between-study heterogeneity rather than sampling error; H^2 = $(f2(f.H2)) is total variability divided by sampling variability. "
            s *= "The Q test (Q = $(f4(f.QE)), p $(fp(f.QEp))) asks whether the studies differ more than chance alone would produce" * (f.QEp < 0.05 ? "; here they do." : "; here there is no clear evidence that they do.") * " REML is the default way of estimating tau^2."
            return s
        elseif title == "Confidence intervals and predictions"
            out = ev(:(sprint(print, rtext(confint(fit)))))
            m = match(r"tau\^2\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", out)
            pr = ev(:(predict(fit; transf=exp)))
            s = ""
            if m !== nothing
                e, l, u = parse.(Float64, m.captures)
                s *= "The first table gives 95% confidence intervals for the heterogeneity measures; for tau^2 the estimate is $(f4(e)) with interval $(f4(l)) to $(f4(u))" * (u > 2 * e ? ". The interval is wide: with only a few studies, the amount of heterogeneity cannot be pinned down precisely. " : ". ")
            end
            p0 = pr.pred[1]
            s *= "In the second table, transf = exp turns the log risk ratio back into a plain risk ratio: pred = $(f4(p0))" * (p0 < 1 ? ", about $(round(Int, (1 - p0) * 100))% lower risk in group 1 than in group 2 on average" : ", about $(round(Int, (p0 - 1) * 100))% higher risk in group 1 than in group 2 on average") * ". "
            s *= "ci.lb and ci.ub are the confidence interval for that average ($(f4(pr.ci_lb[1])) to $(f4(pr.ci_ub[1]))" * (pr.ci_lb[1] < 1 < pr.ci_ub[1] ? ", which includes 1, so no clear difference" : "") * "); pi.lb and pi.ub are the prediction interval, the range in which the true effect of a new study would be expected to fall ($(f4(pr.pi_lb[1])) to $(f4(pr.pi_ub[1])))."
            return s
        elseif title == "A meta-regression"
            f = ev(:fm)
            return "A moderator is a study-level variable that might explain why effects differ; here it is the invented column x, labelled X1 in the output (intrcpt is the intercept). QM = $(f4(f.QM)) (p $(fp(f.QMp))) tests whether the moderator explains any of the differences" * (f.QMp >= 0.05 ? ": here the test is not significant. With only a few studies the test has little power, so this is no clear evidence of an effect, which is not the same as proof that there is none. " : ": there is evidence that it does. ") * "QE = $(f4(f.QE)) (p $(fp(f.QEp))) tests whether the studies still differ more than chance after accounting for the moderator. R^2 = $(f2(f.R2))% is the share of the between-study variance (tau^2) that the moderator accounts for." * (f.R2 <= 0 ? " It is 0.00% because the leftover tau^2 after adding the moderator ($(f4(f.tau2))) is larger than the tau^2 without it ($(f4(ev(:fit).tau2))): the share is cut off at 0 rather than shown as negative. With so few studies the tau^2 values are imprecise, so a gain or loss of this size says little either way." : "") * " A one-column matrix is just a single column of numbers; <code>reshape(x, :, 1)</code> turns the vector x into that column."
        elseif title == "Publication-bias and sensitivity helpers"
            rt = ev(:rt)
            return "regtest asks whether small studies show systematically different effects from large ones (funnel-plot asymmetry), which can signal publication bias. Here p $(fp(rt["pval"]))" * (rt["pval"] < 0.05 ? ", which suggests asymmetry. " : ", so there is no clear sign of asymmetry. ") * "With only six invented studies this test has little power; the numbers only demonstrate the call."
        end
    catch e
        warn!("Getting started reading for '$title' failed: $(sprint(showerror, e))")
        return ""
    end
    ""
end
