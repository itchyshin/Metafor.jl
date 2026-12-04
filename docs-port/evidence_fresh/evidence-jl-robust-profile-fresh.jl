# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for robust, profile (rma.uni/rma.mv, rma.ls, selmodel), matreg, bldiag, blsplit of the Julia port, in the same format as
# Metafor.jl-m2/docs-port/evidence.jl (struct Ev(id, title, names, loose, rcases, julia, gaps, source; note)). NOT wired into any generator.
# Every number is read from results-jl-robust.json, results-jl-profile.json, results-jl-matreg.json (run-jl-*.jl, 3 December 2026) against the
# oracles oracle-jl-*.json (make-jl-*.R: real R 5.3-4, metafor 5.3.4, R 4.6.0, arm64; clubSandwich 0.6.1 for robust). Same inputs on both sides.
# Tolerances, fixed before the first run: deterministic quantities rtol 1e-10 + atol 1e-12; quantities from an optimizer refit at every grid point
# (profile of rma.mv, rma.ls, selmodel) rtol 1e-4 + atol 1e-7. Names, text and error messages (whitespace normalised) exact.
# Ids carry "_fresh" to avoid the hard-coded ids of gen.jl. Replace the old groups "robust", "profile", "profile_sel", "profile_ls", "matreg" and split "reshape".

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
       "196 (fresh R 5.3-4 calls with clubSandwich 0.6.1: rma.uni 10 fits and rma.mv 6 fits; adjust, digits, vcov CR0 to CR3, coef_test, conf_test, wald_test, NA, subset, weights, level, character clusters; 87 use clubSandwich = TRUE; 11 are R errors); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "195 of 196 matched (fresh run, public robust() on the port's own fits; rma.mv variance components fixed at the values R used). 185 successful results: se, ci, pvals, QM, vb, meat and all clubSandwich tables within rtol 1e-10 (largest relative gap among matching cases 3.0e-12); vbest, test, tcl, digits exact. 11 R errors: the port raised an error in 10 of 11, with R's exact message in 10.",
       "1 case: rma.mv with mods = ~deltype on assink2016, robust(clubSandwich = TRUE, vcov = \"CR3\"): R stops with \"Could not obtain the cluster-robust variance-covariance matrix\"; the port returns a result. Known rounding-level tie on a singular matrix (see planning/w5/jl-robust-profile/repro-other.R and .jl).",
       "fresh run 3 Dec 2026: planning/w5/jl-robust-profile/results-jl-robust.json",
       note="clubSandwich 0.6.1 was loaded from the R 4.5 user library (pure R; not in the 5.3-4 library). rma.mv variance components were fixed so the comparison does not depend on the optimizer. Not covered: rma.ls (error path not run), cluster given as a column name, warning texts."),
    Ev("profile_fresh", "profile.rma.uni and profile.rma.mv",
       ["profile_rma_uni", "profile_rma_mv"], String[],
       "39 (fresh R 5.3-4 calls: rma.uni 25 with methods REML, ML, DL, HS, EB, mods, knha, NA; 5 are R errors; rma.mv 14 with nested sigma2, UN tau2 and rho, fixed components; 6 are R errors); rtol 1e-10 (plus atol 1e-12) for rma.uni, rtol 1e-4 (plus atol 1e-7) for rma.mv",
       "39 of 39 matched (fresh run; the port fits every model itself and calls profile()). rma.uni 25 of 25: grid, ll, beta, ci, ylim, I2, H2 within rtol 1e-10 (largest relative gap 2.1e-13). rma.mv 14 of 14 within rtol 1e-4 (largest relative gap 1.7e-8). 11 R errors raised with R's exact message in 11 of 11; warning texts equal in every case.",
       "none",
       "fresh run 3 Dec 2026: planning/w5/jl-robust-profile/results-jl-profile.json",
       note="Entry point used: the profile() generic. confint for variance components is not part of this record."),
    Ev("profile_sel_fresh", "profile.rma.uni.selmodel",
       ["profile_selmodel"], String[],
       "17 (fresh R 5.3-4 calls: 8 selection models, tau2 and delta profiles, steps, xlim; 8 are R errors); rtol 1e-4 (plus atol 1e-7) for refit quantities",
       "16 of 17 matched (fresh run). Within rtol 1e-4 on 16 cases (largest relative gap 8.6e-5); 8 R errors raised with R's exact message in 8 of 8.",
       "1 case: S_fe/all/steps=3 (FE model, negexp selection, default grid). The default grid depends on the standard error of delta: R 1.59024, port 1.58762 (relative 1.6e-3), so grid points differ by up to 1.6e-3 relative. See repro-profile-grid.R and .jl.",
       "fresh run 3 Dec 2026: planning/w5/jl-robust-profile/results-jl-profile.json"),
    Ev("profile_ls_fresh", "profile.rma.ls",
       ["profile_rma_ls"], String[],
       "16 (fresh R 5.3-4 calls: 4 location-scale models, alpha profiles, xlim, steps vector, ylim; 6 are R errors); rtol 1e-4 (plus atol 1e-7) for refit quantities",
       "14 of 16 matched (fresh run). Within rtol 1e-4 on 14 cases (largest relative gap 3.2e-6); 6 R errors raised with R's exact message in 6 of 6.",
       "2 cases: LS_REML/all/steps=4 and LS_REML/alpha=1/steps=5. Default grid depends on se.alpha: R 2.37099, port 2.37042 (relative 2.4e-4); grid points differ by up to 5.6e-4 relative. See repro-profile-grid.R and .jl.",
       "fresh run 3 Dec 2026: planning/w5/jl-robust-profile/results-jl-profile.json"),
    Ev("matreg_fresh", "matreg (fit, print, summary, confint, predict)",
       ["matreg", "Matreg", "matreg_summary", "matreg_print", "matreg_confint", "matreg_predict"], ["matreg_coef", "matreg_vcov", "matreg_sigma", "matreg_AIC", "matreg_BIC"],
       "35 (fresh R 5.3-4 calls: 26 fits from correlation or covariance matrices with n or V, ztor, nearpd, means, formulas, levels; 9 predict calls; 10 are R errors); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "34 of 35 matched (fresh run). Coefficient tables, vb, fit statistics, confint, predict within rtol 1e-10 (largest relative gap 2.6e-13); printed text of print, summary, confint and predict identical to R; 10 R errors raised with R's exact message in 10 of 10.",
       "1 case: matreg with nearpd = TRUE on a non-positive-definite correlation matrix: coefficients near 5e7 differ by relative 4.5e-9 (port 47206199.39, R 47206199.17). Ill-conditioned input; see repro-other.R and .jl, item 4.",
       "fresh run 3 Dec 2026: planning/w5/jl-robust-profile/results-jl-matreg.json"),
    Ev("bldiag_fresh", "bldiag",
       ["bldiag"], String[],
       "18 (fresh R 5.3-4 calls: matrices, scalars, vectors, NULL, NA, logical, order variable and permutation, list argument; 1 is an R error); rtol 1e-10 for values",
       "16 of 18 matched (fresh run): values and dimensions equal to R, storage type equal, the R error raised with R's exact message.",
       "2 cases: bldiag(\"3\", A) gives NaN in the port where R coerces to 3; bldiag(list(A, list(1, 2))) raises \"'list' object cannot be coerced to type 'double'\" in the port where R flattens the nested list. See repro-other.R and .jl, items 2 and 3.",
       "fresh run 3 Dec 2026: planning/w5/jl-robust-profile/results-jl-matreg.json"),
    Ev("blsplit_fresh", "blsplit",
       ["blsplit"], String[],
       "20 (fresh R 5.3-4 calls: numeric, character, factor and NA clusters, sort, fun det/diag/sum/round with args, dimnames; 5 are R errors); rtol 1e-10 for values",
       "20 of 20 matched (fresh run): block names, dimensions, dimnames and values equal to R (largest relative gap 4.9e-15); 5 R errors raised with R's exact message in 5 of 5.",
       "none",
       "fresh run 3 Dec 2026: planning/w5/jl-robust-profile/results-jl-matreg.json",
       note="R function names were mapped to Julia functions by the harness (det, diag, sum; round via a small wrapper)."),
]
