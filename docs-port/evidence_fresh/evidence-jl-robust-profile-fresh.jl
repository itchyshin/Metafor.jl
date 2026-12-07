# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for robust, profile (rma.uni/rma.mv, rma.ls, selmodel), matreg, bldiag, blsplit of the Julia port, in the format of
# Metafor.jl-m2/docs-port/evidence.jl (struct Ev). WRITTEN BY gen-evidence.py (4 Dec 2026); do not edit by hand, rerun the script.
# Every number is read from results-jl-robust.json, results-jl-profile.json, results-jl-matreg.json (run-jl-*.jl, rerun 4 Dec 2026 on the current
# source) against the oracles oracle-jl-*.json (make-jl-*.R: real R 5.3-4, metafor 5.3.4, R 4.6.0, arm64; clubSandwich 0.6.1 for robust;
# unchanged since 3 Dec). Same inputs on both sides.
# Tolerances, fixed before the first run: deterministic quantities rtol 1e-10 + atol 1e-12; quantities from an optimizer refit at every grid point
# (profile of rma.mv, rma.ls, selmodel) rtol 1e-4 + atol 1e-7. Names, text and error messages (whitespace normalised) exact.
# The matreg record is split into matreg() calls and predict() calls (rule in gen-evidence.py). Gap texts are made from the failing-case list only.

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
    Ev("robust_fresh", "robust (including clubSandwich CR2 and Satterthwaite)",
       ["robust"], String[],
       "196 (fresh R 5.3-4 calls: with clubSandwich 0.6.1: rma.uni 10 fits and rma.mv 6 fits; adjust, digits, vcov CR0 to CR3, coef_test, conf_test, wald_test, NA, subset, weights, level, character clusters; 11 of them are R errors); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "195 of 196 matched (fresh run, same inputs both sides; the port fits every model itself). 185 of 185 successful R results within the tolerance (largest relative gap among the matching cases 3e-12). 11 R errors: the port raised an error in 10 of 11 and gave R's exact message in 10.",
       "1 case does not match. (1) 1 case, a rounding-level tie on a singular matrix (rma.mv with mods = ~ deltype on assink2016, clubSandwich = TRUE, vcov = \"CR3\"): R's reciprocal condition number falls just below machine epsilon and R stops with \"Could not obtain the cluster-robust variance-covariance matrix\"; the port returns a result (REPORT-jl-robust-profile.md item 1, repro-other.R and .jl; not rerun here). Case id and first recorded difference: M_assmod/CS/vcov=CR3: error raised where R stops: R error 'Could not obtain the cluster-robust variance-covariance matrix (use verbose=TRUE for more details).' but the port returned a result.",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-robust-profile/results-jl-robust.json",
       note="clubSandwich 0.6.1 was loaded from the R 4.5 user library (pure R; not in the 5.3-4 library). rma.mv variance components were fixed at the values R used, so the comparison does not depend on the optimizer. Compared: se, ci, pvals, QM, vb, meat and the clubSandwich tables; vbest, test, tcl, digits exact. Not covered: rma.ls (error path not run), cluster given as a column name, warning texts."),
    Ev("profile_fresh", "profile.rma.uni and profile.rma.mv",
       ["profile_rma_uni", "profile_rma_mv"], String[],
       "39 (fresh R 5.3-4 calls: rma.uni with methods REML, ML, DL, HS, EB, mods, knha, NA; rma.mv with nested sigma2, UN tau2 and rho, fixed components; 11 of them are R errors); rtol 1e-10 (plus atol 1e-12) for rma.uni, rtol 1e-4 (plus atol 1e-7) for rma.mv",
       "39 of 39 matched (fresh run, same inputs both sides; the port fits every model itself). 28 of 28 successful R results within the tolerance (largest relative gap among the matching cases 1.7e-8). rma.uni 25 of 25 (largest relative gap among its matching cases 2.1e-13); rma.mv 14 of 14 (largest relative gap among its matching cases 1.7e-8). 11 R errors: the port raised an error in 11 of 11 and gave R's exact message in 11.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-robust-profile/results-jl-profile.json",
       note="Entry point used: the profile() generic. Compared: grid, ll, beta, ci, ylim, I2, H2; warning texts. confint for variance components is not part of this record."),
    Ev("profile_sel_fresh", "profile.rma.uni.selmodel",
       ["profile_selmodel"], String[],
       "17 (fresh R 5.3-4 calls: 8 selection models, tau2 and delta profiles, steps, xlim; 8 of them are R errors); rtol 1e-4 (plus atol 1e-7) for refit quantities",
       "16 of 17 matched (fresh run, same inputs both sides; the port fits every model itself). 8 of 9 successful R results within the tolerance (largest relative gap among the matching cases 8.6e-5). 8 R errors: the port raised an error in 8 of 8 and gave R's exact message in 8.",
       "1 case does not match. (1) 1 case, the default grid of the selection-model profile (FE model, negexp selection) is built from the standard error of delta, which comes from a numerical Hessian: R 1.59024, the port 1.58762 (1.6e-3 relative), so the grid points differ (REPORT-jl-robust-profile.md item 3, repro-profile-grid.R and .jl; not rerun here). Case id and first recorded difference: S_fe/all/steps=3: profile sel: grid S_fe/all/steps=3/delta[2]: got 2.0455998266004034, R 2.04897842421185 (abs gap 0.0033785976114466543, rel 0.0016489181006121374) ; profile sel: grid ....",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-robust-profile/results-jl-profile.json"),
    Ev("profile_ls_fresh", "profile.rma.ls",
       ["profile_rma_ls"], String[],
       "16 (fresh R 5.3-4 calls: 4 location-scale models, alpha profiles, xlim, steps vector, ylim; 6 of them are R errors); rtol 1e-4 (plus atol 1e-7) for refit quantities",
       "14 of 16 matched (fresh run, same inputs both sides; the port fits every model itself). 8 of 10 successful R results within the tolerance (largest relative gap among the matching cases 3.2e-6). 6 R errors: the port raised an error in 6 of 6 and gave R's exact message in 6.",
       "2 cases do not match. (1) 2 cases, the default grid of profile.rma.ls is built from se.alpha, which comes from a numerical Hessian: R 2.37099, the port 2.37042 (2.4e-4 relative), so the grid points differ; every case with an explicit grid matches (REPORT-jl-robust-profile.md item 2, repro-profile-grid.R and .jl; not rerun here). Case id and first recorded difference: LS_REML/all/steps=4: profile ls: grid LS_REML/all/steps=4[1]/alpha[1]: got -7.259389013325059, R -7.26086160544326 (abs gap 0.0014725921182012769, rel 0.00020281231046978182) ; profile ls:...; LS_REML/alpha=1/steps=5: profile ls: grid LS_REML/alpha=1/steps=5/alpha[1]: got -7.259389013325059, R -7.26086160544326 (abs gap 0.0014725921182012769, rel 0.00020281231046978182) ; profile ls....",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-robust-profile/results-jl-profile.json"),
    Ev("matreg_fresh", "matreg (fit, print, summary, confint)",
       ["matreg", "Matreg", "matreg_summary", "matreg_print", "matreg_confint"], String[],
       "26 (fresh R 5.3-4 calls: matreg() fits from correlation or covariance matrices with n or V, ztor, nearpd, means, formulas, levels; each case compares the coefficient table, vb, R2, F, QM, the fit statistics, coef, sigma, logLik, AIC, BIC, confint (two levels) and the printed text of print, summary and confint; 8 of them are R errors); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "25 of 26 matched (fresh run, same inputs both sides). 17 of 18 successful R results within the tolerance (largest relative gap among the matching cases 4.4e-13). 8 R errors: the port raised an error in 8 of 8 and gave R's exact message in 8.",
       "1 case does not match. (1) 1 case, an ill-conditioned input: matreg with nearpd = TRUE on a correlation matrix that is not positive definite gives coefficients near 5e7, which differ by 4.5e-9 relative (REPORT-jl-robust-profile.md item 4, repro-other.R and .jl; not rerun here). Case id and first recorded difference: matreg/cor-nearpd: matreg numeric: tab matreg numeric: tab[1]: got 4.72061993855301e7, R 4.72061991739322e7 (abs gap 0.21159789711236954, rel 4.4824175810624526e-9) ; matreg numeric: tab....",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-robust-profile/results-jl-matreg.json",
       note="One case is one matreg() call; coef, sigma, logLik, AIC, BIC, confint, print and summary are also evaluated inside that case. Since 5 Dec 2026 coef, vcov, sigma, AIC and BIC of the same fits have records of their own, one case per call (the names matreg_coef, matreg_vcov, matreg_sigma, matreg_AIC, matreg_BIC were loose members of this record until then). Until 4 Dec 2026 the predict() calls were counted in this record (35 cases); they now have their own record (26 + 9 = 35)."),
    Ev("matreg_predict_fresh", "predict on matreg fits",
       ["matreg_predict"], String[],
       "9 (fresh R 5.3-4 calls: predict() on three matreg fits (n given, V given, covariance matrix with means): newmods as vector and matrix, level, adjust; pred, se, ci.lb, ci.ub and the printed text; 2 of them are R errors); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "9 of 9 matched (fresh run, same inputs both sides). 7 of 7 successful R results within the tolerance (largest relative gap among the matching cases 4.4e-15). 2 R errors: the port raised an error in 2 of 2 and gave R's exact message in 2.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-robust-profile/results-jl-matreg.json",
       note="Until 4 Dec 2026 these 9 cases were counted in the matreg record (35 cases)."),
    Ev("bldiag_fresh", "bldiag",
       ["bldiag"], String[],
       "18 (fresh R 5.3-4 calls: matrices, scalars, vectors, NULL, NA, logical, order variable and permutation, list argument; 1 of them is an R error); rtol 1e-10 for values",
       "18 of 18 matched (fresh run, same inputs both sides). 17 of 17 successful R results within the tolerance (largest relative gap among the matching cases 0). 1 R errors: the port raised an error in 1 of 1 and gave R's exact message in 1.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-robust-profile/results-jl-matreg.json"),
    Ev("blsplit_fresh", "blsplit",
       ["blsplit"], String[],
       "20 (fresh R 5.3-4 calls: numeric, character, factor and NA clusters, sort, fun det/diag/sum/round with args, dimnames; 5 of them are R errors); rtol 1e-10 for values",
       "20 of 20 matched (fresh run, same inputs both sides). 15 of 15 successful R results within the tolerance (largest relative gap among the matching cases 4.9e-15). 5 R errors: the port raised an error in 5 of 5 and gave R's exact message in 5.",
       "none",
       "fresh run 4 Dec 2026 (rerun on current source; oracle of 3 Dec 2026): planning/w5/jl-robust-profile/results-jl-matreg.json",
       note="R function names were mapped to Julia functions by the harness (det, diag, sum; round via a small wrapper)."),
]
