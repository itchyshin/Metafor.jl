# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records, FITS lane, Phase 2 (oracle 3 Dec 2026, port rerun 4 Dec 2026): rma.uni, rma.ls, rma.mv, rma.glmm, selmodel, robust, permutest, profile, regtest and
# the result methods (predict, confint, anova, ...) of the Julia port against real R 5.3-4 (metafor 5.3.4, R 4.6.0, arm64). Same format as
# Metafor.jl-m2/docs-port/evidence.jl (struct Ev). NOT wired into any generator; the old records are untouched.
# Every number is read from results-jl-fits.json (run-jl-fits.jl) against oracle-jl-fits.json (make-jl-fits.R). Same inputs on both sides.
# Tolerance, fixed before the first run and never changed per case: "uni" (rma.uni fits without scale model and the methods run on them,
# regtest, permutest): relative 1e-8 plus absolute 1e-10; "opt" (rma.ls, rma.mv, rma.glmm, selmodel, robust on those, every profile()):
# relative 1e-6 plus absolute 1e-8. Exact: names, text, logicals, dimensions, NA/NaN positions (not told apart), +-Inf, printed text (line by
# line, trailing blanks and empty lines ignored), whether R's error is raised, error text (whitespace normalised).
# NOTE: new ids ("..._fresh") because gen.jl hard-codes some ids; "rma_uni_methods_fresh" re-measures predict, confint, anova, fitstats on rma.uni.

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
    Ev("rma_uni_fits_fresh", "rma.uni fits and the result methods applied to them",
       ["rma_uni", "rma", "RmaUni"], String[],
       "1851 (fresh R 5.3-4 cases: 103 fits (REML, ML, FE, EE, CE, HS, HSk, HE, DL, DLIT, SJ, SJIT, EB, PM, PMM, GENQ; test z, t, knha, adhoc; weighted = FALSE; moderators incl. factor and interaction, intercept off, ni, sei, slab, subset, tau2 fixed, btt, level; NA rows, k = 1, 2, 3, ties, zero variance, equal variances, 9 error paths), each with fit elements, coef, vcov, fitted, residuals, weights, logLik, AIC, BIC, nobs, df.residual, deviance, fitstats, ranef, blup, predict, confint, anova, print, summary; 93 of them are R errors); rtol 1e-8 (plus atol 1e-10) for every numeric element",
       "1848 of 1851 matched (fresh run, same inputs both sides). 18540 of 18582 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 3.4e-08); text and logical elements exact in the matching cases. 93 of 93 R errors are also errors in the port, 93 with R's exact message.",
       "3 cases do not match, all on one fit: ML with mods = ~ ablat * year on bcg (fit, confint, ranef). tau2 is 3.4e-6 (practically zero; year is not centred) and the results built on it (I2, the confidence limits of tau2 and I2, ranef) differ by 6.9e-7 to 1.4e-6 relative, above the 1e-8 tolerance; the coefficients match. R's own tau2 moves by 7.8e-7 relative when one outcome is changed by 1e-12. Not covered: weights= other than GENQ, control= options, vi given as matrix, data frames with factor columns other than strings, x86-64.",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("rma_uni_methods_fresh", "predict, confint, anova, fitstats, vcov, residuals and print options on rma.uni fits",
       ["predict", "confint", "anova", "fitstats"], String[],
       "107 (fresh R 5.3-4 cases: 10 fits (REML, DL, with moderators, knha, NA rows, intercept off), variants: level, transf = exp, newmods (matrix, no intercept, wrong columns), confint fixed, vcov type obs and resid, rstandard and pearson residuals, weights matrix, na.pass, anova btt and X and rhs, LRT between fits, fitstats of several fits, print and summary digits; 2 of them are R errors); rtol 1e-8 (plus atol 1e-10) for every numeric element",
       "107 of 107 matched (fresh run, same inputs both sides). 5351 of 5351 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 1.1e-10); text and logical elements exact in the matching cases. 2 of 2 R errors are also errors in the port, 2 with R's exact message.",
       "none found in the cases run (no case fails). Not covered: pi.type, newslab, predict with vcov = TRUE, anova of more than two models, transf functions other than exp.",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("rma_ls_fresh", "rma.uni with a scale model (location-scale) and the result methods",
       ["RmaLs"], String[],
       "338 (fresh R 5.3-4 cases: 15 fits (ML and REML, with and without moderators, scale = ~ ablat, ~ year, ~ 1, link log and identity, test t and knha, NA rows, level 90, k = 1) with the same operations as rma.uni plus predict newscale and anova att; 25 of them are R errors); rtol 1e-6 (plus atol 1e-8) for every numeric element",
       "318 of 338 matched (fresh run, same inputs both sides). 5935 of 6096 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 1.2e-06); text and logical elements exact in the matching cases. 25 of 25 R errors are also errors in the port, 25 with R's exact message.",
       "20 cases do not match; the estimates agree and the differences sit in standard errors and limits that come from a numerical Hessian (numDeriv) or from a flat optimum. (1) 12 cases, mods = ~ ablat + year with scale = ~ ablat + year (alpha about -190, a flat optimum): relative gaps 1e-6 to 2.3e-4 (largest in vcov); a printed coefficient differs in the last digit (-48.6445 against R -48.6446). (2) 4 cases, ML with mods = ~ ablat and scale = ~ year (tau2 goes to 0): se.alpha 893.07 against R 893.16 (1.1e-4 relative). (3) predict with newscale (2 cases, 1.2e-6 and 3.3e-6) and vcov of the REML scale fit (1 case, 1.2e-6). (4) scale = ~ quality on molloy2014, lower confidence limit of alpha: -19.460 against R -19.515 (2.8e-3 relative), 1 case. R against itself with one outcome changed by 1e-12 moves se.alpha by 3.7e-7 to 9.9e-5 on these fits and that confidence limit by 4e-3.",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("rma_mv_fits_fresh", "rma.mv fits and the result methods applied to them",
       ["rma_mv", "RmaMv"], String[],
       "742 (fresh R 5.3-4 cases: 37 fits (nested, crossed, observation level, random slope with struct GEN, FE, W, fixed sigma2, V matrix with struct UN, CS, HCS, AR, HAR, ID, DIAG on berkey1998 with REML and ML, two random terms, test z, t, knha, NA rows, subset, slab, 5 error paths) with the same operations as rma.uni (ranef, blup, predict, confint, anova, profile excluded); 62 of them are R errors); rtol 1e-6 (plus atol 1e-8) for every numeric element",
       "720 of 742 matched (fresh run, same inputs both sides). 32978 of 33237 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 1.9e-06); text and logical elements exact in the matching cases. 62 of 62 R errors are also errors in the port, 62 with R's exact message.",
       "22 cases do not match. (1) 17 cases, random slope (random = ~ year | district, struct = GEN, konstantopoulos2011, year not centred): the two programs stop in different basins, logLik -32.2046 in the port against -31.8685 in R (AIC 72.409 against 71.737). R lands on the port's answer when one outcome is changed by 1e-12, and with year measured from 1976 both give logLik -31.8685. (2) confint of one struct UN fit on berkey1998, lower limit of rho: -0.599644 against R -0.599619 (4.2e-5 relative), 1 case. (3) 2 predict cases (nested with year, test z and test t): confidence limits near zero differ by 2.3e-6 to 1.7e-5 relative. (4) predict on a fit with NA rows: the port returns 11 values for pi.se where R returns 13 (1 case). (5) ranef on an FE fit: the oracle holds no comparable element, harness limit (1 case). Not covered: struct SP*, GDIAG, R matrices, Rscale, phylogenetic structures, confint of the two-term UN + ID fit (R used more than 8 GB and was stopped).",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("glmm_fits_fresh", "rma.glmm fits and the result methods applied to them",
       ["rma_glmm", "RmaGlmm"], String[],
       "284 (fresh R 5.3-4 cases: 15 fits (UM.FS, UM.RS, CM.AL, CM.EL on bcg OR; with moderators; FE; test t; level 90; zero cells; IRR on hart1999 with UM.FS, UM.RS, CM.EL; 2 error paths) with fit elements, coef, vcov, fitted, residuals, logLik, AIC, BIC, deviance, fitstats, predict, confint, anova, print, summary; 61 of them are R errors); rtol 1e-6 (plus atol 1e-8) for every numeric element",
       "243 of 284 matched (fresh run, same inputs both sides). 1192 of 1380 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 9.5e-07); text and logical elements exact in the matching cases. 61 of 61 R errors are also errors in the port, 61 with R's exact message.",
       "41 cases do not match. (1) 32 cases, UM.FS on bcg OR (also with level 90 and test t): beta -0.7450010 against R -0.7450233 (3.0e-5 relative); deviance 3.59331 against 3.59337; printed values differ in the last digit. R fits this model with lme4, and R's own beta moves by 9e-5 with another lme4 optimiser setting. (2) 4 cases, UM.RS: se differs by 2.2e-6, vcov by 4.5e-6. (3) 5 cases, CM.EL: se 0.180072 against R 0.180066 (3.5e-5); the Wald-type heterogeneity statistic is 163.0895 in the port and 268.4537 in R's default output. R's value is a fault in R and is not copied: R takes the Hessian from numDeriv with r = 16, whose step for a coefficient near zero is about 5e-8; R's value changes with the order of the studies (177.6 to 275.0); the exact value is 163.0895, and R with hessianCtrl = list(r = 4) gives 163.0902, with r = 2 163.0895. Not covered: nAGQ, control, CM.AL with moderators beyond one, measures other than OR and IRR.",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("selmodel_fresh", "selmodel() on rma.uni fits and the result methods",
       ["selmodel", "RmaUniSelmodel"], String[],
       "156 (fresh R 5.3-4 cases: 20 fits (types beta, halfnorm, negexp, logistic, power, negexppow, stepfun with 1 to 3 steps, alternative greater, less, two.sided, base fits REML, ML, DL, FE, with moderators, level 90, k = 8; 2 error paths, 1 R convergence error) with fit elements, coef, vcov, predict, confint, anova, print, summary; 9 of them are R errors); rtol 1e-6 (plus atol 1e-8) for every numeric element",
       "142 of 156 matched (fresh run, same inputs both sides). 1267 of 1299 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 5.8e-07); text and logical elements exact in the matching cases. 9 of 9 R errors are also errors in the port, 9 with R's exact message.",
       "14 cases do not match; the estimates agree and the differences are in standard errors that come from a numerical Hessian. (1) 6 cases, beta model on k = 8 (tau2 and delta.2 at their bounds): relative gaps 1.1e-6 to 5.5e-5 (printed se of delta.2 1.8522 against R 1.8521). (2) 4 cases, step function on an FE fit: se.delta 1516.6046 against R 1516.6065 (1.3e-6 relative). (3) 4 print and summary cases of two other step-function fits: the numbers are inside the tolerance and one printed value differs in the fourth decimal (614.5307 against R 614.5308; 1813.5928 against R 1813.5933). R against itself with one outcome changed by 1e-12 moves these standard errors by 9e-8 to 2.7e-4. Not covered: confint of types other than those run; plot.",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("robust_fresh", "robust() on rma.uni and rma.mv fits and the result methods",
       ["robust", "RobustRma"], String[],
       "136 (fresh R 5.3-4 cases: 18 fits (cluster-robust fits of REML, DL, ML, FE, moderators, intercept off, adjust = FALSE; of nested, crossed and berkey rma.mv fits; 2 error paths) with fit elements, coef, vcov, predict, confint, anova, print, summary; clubSandwich is not installed in the R library used, so no clubSandwich = TRUE case was run; 3 of them are R errors); rtol 1e-6 (plus atol 1e-8) for every numeric element",
       "136 of 136 matched (fresh run, same inputs both sides). 2971 of 2971 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 2.5e-07); text and logical elements exact in the matching cases. 3 of 3 R errors are also errors in the port, 3 with R's exact message.",
       "none found in the cases run (no case fails). Not covered here: clubSandwich = TRUE (it has its own record).",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("permutest_fresh", "permutest() on rma.uni and rma.ls fits",
       ["permutest", "PermutestRmaUni"], String[],
       "40 (fresh R 5.3-4 cases: 22 fits (seeded random permutations with iter 200 and 300, exact permutations, btt, att, intercept off, NA rows, test knha, unweighted, k = 1, 2; rma.ls; rma.mv as error path) with the returned elements and print; 3 of them are R errors); rtol 1e-8 (plus atol 1e-10) for every numeric element",
       "33 of 40 matched (fresh run, same inputs both sides). 246650 of 249927 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 4.9e-10); text and logical elements exact in the matching cases. 1 of 3 R errors are also errors in the port, 1 with R's exact message.",
       "7 cases do not match. (1) 5 cases on rma.ls fits (seeded draws): permutation p-values differ, mostly those of the scale part (for example pval.alpha 0.635 against R 0.695, QMp 0.04 against R 0.035 on one fit). The record passes the data with 15 significant digits, and on these fits whether one refit inside the loop stops depends on the last bit of the data; the scale statistics also rest on a numerical Hessian. R against itself with one outcome changed by 1e-12 moves pval.alpha from 0.695 to 0.70. (2) 2 cases, permutest on a fit without intercept and with one covariate: R stops with \"incorrect number of dimensions\"; the port returns a result (R's own fault, not copied). Seeds: R runs set.seed(s) and then permutest(x); the port runs set_seed(s) and then permutest(x). exact = TRUE with moderators at k = 13 was not run (R used more than 18 GB).",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("profile_fresh", "profile() on rma.uni, rma.ls, rma.mv and selmodel fits",
       ["profile"], String[],
       "50 (fresh R 5.3-4 cases: 31 fits (rma.uni REML and ML with and without moderators, NA rows, xlim, level 90, k = 1, 2; DL, HE and FE as error paths; rma.mv nested, crossed, struct CS and HCS, one parameter at a time via sigma2, tau2, rho; rma.ls; selmodel) with the returned elements (grid, log-likelihood, coefficients, limits) and one printed profile; 2 of them are R errors); rtol 1e-6 (plus atol 1e-8) for every numeric element",
       "48 of 50 matched (fresh run, same inputs both sides). 4184 of 4192 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 9.7e-07); text and logical elements exact in the matching cases. 2 of 2 R errors are also errors in the port, 2 with R's exact message.",
       "2 cases do not match. (1) profile of the REML location-scale fit: one alpha value 0.0980853 against R 0.0980858 (5.8e-6 relative; R's own value moves by 3.7e-6 when one outcome is changed by 1e-12). (2) profile of a half-normal selection model: the confidence limits of the intercept along the profile differ by 3.5e-5 to 2.6e-2 relative (lower limit -1.59928 against R -1.60136 at one point; R with one outcome changed by 1e-12 gives -1.60047). Not covered: plot output, parallel, the profile of rma.mv beyond one run each.",
       "fresh run 2026-12-04 (R 5.3-4)"),
    Ev("regtest_fresh", "regtest() on rma.uni fits",
       ["regtest", "RegtestResult"], String[],
       "115 (fresh R 5.3-4 cases: 16 fits (REML, FE, DL, with moderators, NA rows, knha, test t, k = 1, 2, ties, small k; ni given), predictors sei, vi, ninv, sqrtninv, ni, sqrtni, models rma and lm, printed text, 3 error paths (predictor, model, missing ni); 47 of them are R errors); rtol 1e-8 (plus atol 1e-10) for every numeric element",
       "115 of 115 matched (fresh run, same inputs both sides). 326 of 326 numeric values within the tolerance in the cases compared (largest relative gap among the cases that matched, where the R value is at least 1e-3: 5.8e-14); text and logical elements exact in the matching cases. 47 of 47 R errors are also errors in the port, 47 with R's exact message.",
       "none found in the cases run (no case fails). Not covered: regtest on rma.mv or rma.ls (R and the port were only compared on rma.uni plus one rma.mv error case).",
       "fresh run 2026-12-04 (R 5.3-4)"),
]
