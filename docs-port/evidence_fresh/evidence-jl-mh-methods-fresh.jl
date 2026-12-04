# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for rma.mh, rma.peto and the result methods (uni, mv, glmm) of the Julia port, in the SAME format as
# Metafor.jl-m2/docs-port/evidence.jl (struct Ev(id, title, names, loose, rcases, julia, gaps, source; note)). NOT wired into any
# generator: the old records in evidence.jl are untouched. A generator owner would replace the old groups "rma_mh_peto", "methods",
# "print" and "glmm_methods" (and, for the glmm fits, "glmm") by these. Only part of each old group is re-measured here, see the notes.
#
# Every number below is read from results-jl-mh-methods.json (run-jl-mh-methods.jl, 3 December 2026) against oracle-jl-mh-methods.json
# (make-jl-mh-methods.R: real R 5.3-4, metafor 5.3.4, R 4.6.0, arm64). Same inputs on both sides: Metadat data sets bcg,
# molloy2014, konstantopoulos2011, hart1999 plus small synthetic 2x2 tables (zero cells, a double-zero study, NA, a single study, k = 2).
# Tolerance, fixed before the run and never changed per case: relative 1e-8 plus absolute 1e-10 for rma.uni, rma.mh, rma.peto results;
# relative 1e-6 plus absolute 1e-8 for rma.mv and rma.glmm results (optimiser-dependent fits). Exact: names, text, logical values,
# array dimensions, NA/NaN positions (NA and NaN are not told apart), +-Inf, printed text (line by line, trailing blanks and trailing
# empty lines ignored), whether R's error is raised, and the error text (whitespace normalised).
# NOTE: the id for the glmm fits is "glmm_fresh", not "glmm": gen.jl (count_conflict) has a hard-coded branch for id "glmm".
# Sources are tagged "fresh run" so the generator's wording for source tags can be added.

struct Ev
    id::String
    title::String
    names::Vector{String}
    loose::Vector{String}
    rcases::String
    julia::String
    gaps::String
    source::String
    note::String
end
Ev(id, title, names, loose, rcases, julia, gaps, source; note="") = Ev(id, title, names, loose, rcases, julia, gaps, source, note)

const EVIDENCE_FRESH = Ev[
    Ev("rma_mh_peto_fresh", "rma.mh and rma.peto (fits and the result methods applied to them)",
       ["rma_mh", "rma_peto", "RmaMh", "RmaPeto"], String[],
       "506 (fresh R 5.3-4 calls on 22 rma.mh and rma.peto fits: OR, RR, RD, IRR, IRD, zero cells, double-zero study, NA, one study, k = 2, correct, add and to, drop00, level; the fit's own elements plus coef, vcov, fitted, residuals, weights, predict, confint, anova, logLik, AIC, BIC, nobs, df.residual, deviance, fitstats, ranef, blup and their options; 81 of them are R errors); rtol 1e-8 (plus atol 1e-10) for every numeric element",
       "454 of 506 matched (fresh run, same inputs both sides). 3357 finite numeric values compared, 3350 within rtol 1e-8 (largest relative gap among the ones that matched, where the R value is at least 1e-3: 2.3e-14; largest absolute gap 4.0e-11); array dimensions and text elements exact. 81 R errors: the port raised an error in 81 of 81 and gave R's exact message in 36.",
       "52 cases do not match. (1) 44 cases: ranef and blup on rma.mh and rma.peto fits (22 each): R stops with \"no applicable method for 'ranef' applied to an object of class \"c('rma.mh', 'rma')\"\" (and the same for blup, rma.peto); the port stops with \"Method not available for objects of class \"rma.mh\".\". Minimal reproduction: blup(rma_mh(ai = d.tpos, bi = d.tneg, ci = d.cpos, di = d.cneg)) with d = load_dataset(\"dat.bcg\"). (2) 7 cases: nobs(x, all = TRUE) on rma.mh and rma.peto: R gives the third element (subset) as 0 because no subset was given (sum of NULL), the port gives the number of studies. (3) 1 case: anova(rma_mh_fit, rma_peto_fit): R \"Method not applicable to objects of class \"rma.mh\".\", port \"Function not applicable to objects of class \"rma.mh\" or \"rma.peto\".\". All three are error-text or reporting differences; no numeric result of any fit differs from R beyond 1e-13.",
       "fresh run 3 Dec 2026: planning/w5/jl-mh-methods/results-jl-mh-methods.json",
       note="Run on arm64 (macOS) only. Printed text of the rma.mh and rma.peto objects (print, summary, predict, confint) is in the print record, not counted here. Not covered: rma.mh and rma.peto with large k, with slab or subset, with the vectors-instead-of-data interface of the p-value-only measures, and the influence generics (leave1out, cumul, rstandard and so on; own group). Julia warned in the same cases as R in all but a few cases (presence only; texts not compared)."),
    Ev("methods_fresh", "Result methods on rma.uni and rma.mv fits: predict, confint, anova, coef, vcov, residuals, weights, blup, ranef, fitstats and the scalar accessors",
       ["predict", "confint", "anova", "coef", "vcov", "residuals", "blup", "ranef", "fitstats", "weights"],
       ["AIC", "BIC", "deviance", "df_residual", "fitted", "logLik", "nobs", "FitStats", "Confint", "AnovaWald", "AnovaLRT", "PredictRma", "RmaList"],
       "754 (fresh R 5.3-4 calls on 31 fits: 26 rma.uni fits (REML, ML, FE, DL, HS, EB, SJ, PM, knha and t tests, moderators, no intercept, NA rows, k = 1, a fixed tau2, unweighted, ZCOR data) and 5 rma.mv fits (two nested random effects, a moderator, ML); the fit's own elements plus every method above with its options (level, transf, newmods, digits, pi.type, type, na.action, btt, X, rhs, REML, refit, likelihood ratio tests between fits); 23 of them are R errors); rtol 1e-8 (plus atol 1e-10) for rma.uni objects and rtol 1e-6 (plus atol 1e-8) for rma.mv objects",
       "743 of 754 matched (fresh run). rma.uni: 12833 numeric values compared, 12828 within rtol 1e-8 (largest relative gap among the ones that matched, where the R value is at least 1e-3: 1.2e-9; largest absolute gap 5.1e-8). rma.mv: 23567 numeric values compared, 23552 within rtol 1e-6 (largest relative gap among the ones that matched: 1.8e-6, reached where an R value of about 1e-3 passes on the absolute term 1e-8; largest absolute gap 7.0e-5). Array dimensions, row labels and text elements exact. 23 R errors: the port raised an error in 23 of 23 and gave R's exact message in 18.",
       "11 cases do not match. (1) 5 cases: blup on rma.mv fits: R stops with \"no applicable method for 'blup' applied to an object of class \"c('rma.mv', 'rma')\"\"; the port stops with an internal \"FieldError: type RmaMv has no field `weights`\". Minimal reproduction: blup(rma_mv(yi, vi; random = [\"~ 1 | trial\"], data = (trial = d.trial,))) on the BCG log odds ratios. (2) 5 cases: nobs(x, all = TRUE) on rma.uni fits: R gives the third element (subset) as 0 when no subset was given, the port gives the number of studies (13). Minimal reproduction: nobs(rma_uni(yi, vi); all = true) gives [13, 13, 13, 13, 13, 12], R gives 13 13 0 13 13 12. (3) 1 case: predict on the rma.mv fit with moderator year (dat.konstantopoulos2011, random ~ 1 | district/school): ci.lb of row 5 is -0.00092377 in the port and -0.00092375 in R (absolute gap 1.6e-8, over the absolute tolerance 1e-8; cause not investigated).",
       "fresh run 3 Dec 2026: planning/w5/jl-mh-methods/results-jl-mh-methods.json",
       note="Covers the methods named, on rma.uni and rma.mv. Not covered: the influence generics (leave1out, hatvalues, rstandard, rstudent, cooks_distance, dfbetas, influence; they stay in the old group), rma.ls fits, selmodel fits, confint type GENQ, confint for rma.mv with several variance components beyond the two nested-effects case, Julia versions of the methods on rma.uni with a scale model. The 31 fit-element cases (the fit's own beta, se, zval, pval, ci, tau2, I2, QE, QM and so on) are counted here. R's na.action is read from options(na.action=); the oracle sets it, the port takes it as a keyword. Run on arm64 only."),
    Ev("print_fresh", "print and summary texts of rma.uni, rma.mh, rma.peto and rma.mv objects (and of predict, confint, anova, ranef, blup and fitstats results)",
       ["SummaryRma", "SummaryRmaX"], ["rtext"],
       "198 (fresh R 5.3-4: print and summary of 53 fits with digits and showfit variants, plus the printed predict, confint, anova, ranef, blup and fitstats results; 195 are printed texts, line by line; 3 are R errors); printed text compared line by line (exact, trailing blanks ignored)",
       "193 of 198 matched (fresh run): 193 of 195 printed texts identical to R's lines; the 3 R-error cases (print of blup for rma.mv) raised an error but not with R's message.",
       "5 cases do not match. (1) 3 cases: print of blup(rma.mv) (the internal FieldError described under the methods group). (2) 2 cases: print of ranef(rma.mv) for V_kon (dat.konstantopoulos2011, random ~ 1 | district/school): the last printed digit of an interval bound differs (0.274760309 against R's 0.274760308; -0.14745372 against -0.14745370), the numeric comparison of the same objects stays inside the rma.mv tolerance 1e-6; cause not investigated.",
       "fresh run 3 Dec 2026: planning/w5/jl-mh-methods/results-jl-mh-methods.json",
       note="Width 80 on both sides. Texts of rma.ls, selmodel, permutest, forest and the other print methods of other groups are not covered. print(x, digits) is compared through rtext in the port. Run on arm64 only."),
    Ev("glmm_fresh", "rma.glmm fits (UM.FS, UM.RS, CM.AL, CM.EL, a moderator model, method FE; odds ratios, dat.bcg)",
       ["rma_glmm", "RmaGlmm"], String[],
       "6 (fresh R 5.3-4 fits, comparing beta, se, zval, pval, ci, tau2, QE (Wald and LRT), QM, k, p and vb; the other elements of the fits are in the glmm methods group); rtol 1e-6 (plus atol 1e-8) for every numeric element",
       "3 of 6 matched (fresh run). 111 finite numeric values compared, 89 within rtol 1e-6 (largest relative gap among the ones that matched: 5.0e-8).",
       "3 cases do not match. UM.FS (glmer): beta -0.745001 in the port, -0.745023 in R (relative 3.0e-5), deviance 3.593306 against 3.593369. UM.RS: se 0.18146410 against R's 0.18146451 (relative 2.2e-6). CM.EL: se 0.18007227 against 0.18006604 (3.5e-5). Minimal reproduction: rma_glmm(ai = d.tpos, bi = d.tneg, ci = d.cpos, di = d.cneg, measure = \"OR\", model = \"UM.FS\").beta with d = load_dataset(\"dat.bcg\"). The earlier record reported gaps of 0.4 to 3.7 percent for UM.RS standard errors; here they are 2e-6.",
       "fresh run 3 Dec 2026: planning/w5/jl-mh-methods/results-jl-mh-methods.json",
       note="Only OR on dat.bcg; no RR, RD, PR, IRR, IRLN, PLO or MH-type data. CM.EL used R's default control. Run on arm64 only."),
    Ev("glmm_methods_fresh", "rma.glmm methods (print, summary, predict, coef, vcov, fitted, residuals, logLik, AIC, BIC, nobs, df.residual, deviance, fitstats, and the S3 errors)",
       ["print_rma_glmm"], ["SummaryGlmm"],
       "171 (fresh R 5.3-4 calls on 6 rma.glmm fits: print and summary with digits and showfit, predict with level and transf and newmods, confint, anova and anova between two fits, weights, ranef, blup, residuals types, vcov types, and the accessors; 58 of them are R errors, most of them methods R does not have for rma.glmm); rtol 1e-6 (plus atol 1e-8) for every numeric element, printed text compared line by line",
       "148 of 171 matched (fresh run). 690 finite numeric values compared, 620 within rtol 1e-6 (largest relative gap among the ones that matched: 8.0e-7). 28 printed texts compared line by line, 23 identical. 58 R errors: the port raised an error in 58 of 58 and gave R's exact message in 54.",
       "23 cases do not match. (1) 4 cases: vcov(x, type = \"obs\") on rma.glmm fits: R \"Extraction of marginal var-cov matrix not available for objects of this class.\", the port stops with an internal \"FieldError: type RmaGlmm has no field `M`\". (2) 19 cases follow from the fit gaps under the glmm fits group: UM.FS coef, fitted, residuals, vcov, deviance, fitstats, predict (relative gaps 2e-5 to 1.2e-4), UM.RS predict and vcov (2e-6 to 4e-6), CM.EL predict and vcov (3.5e-5, 6.9e-5), and 5 printed texts that differ in the last digit or more: CM.EL print and summary give the Wald test QE (df = 12) as 163.0895 where R gives 268.4537; UM.FS print and summary differ in the fourth decimal of tau and of the deviance. Minimal reproduction of the QE difference: rma_glmm(ai = d.tpos, bi = d.tneg, ci = d.cpos, di = d.cneg, measure = \"OR\", model = \"CM.EL\").QE_Wld is 163.0895 in the port and 268.4537 in R.",
       "fresh run 3 Dec 2026: planning/w5/jl-mh-methods/results-jl-mh-methods.json",
       note="Counts here are of oracle cases, not of Julia test assertions. Not covered: labels, update, emmprep, to_long style helpers and plots of rma.glmm fits; the old record's 36 not-implemented cases are not re-run here. Run on arm64 only."),
]
