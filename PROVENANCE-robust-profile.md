# PROVENANCE: group "robust" (robust and profile)

Source: R metafor 5.3-4, pinned commit 0031b3e: robust.r, robust.rma.uni.r, robust.rma.mv.r, profile.rma.uni.r,
profile.rma.mv.r, misc.func.hidden.profile.r (Copyright (C) Wolfgang Viechtbauer, GPL >= 2). For
robust(clubSandwich=TRUE), the computations metafor calls in the R package clubSandwich (as installed in the oracle
library: vcovCR.rma.uni / vcovCR.rma.mv, vcov_CR, CR0/CR1/CR1p/CR1S/CR2/CR3, get_GH, get_P_array, Satterthwaite_df,
saddlepoint_pval, coef_test, conf_int, Wald_test / Wald_testing, covariance_array, total_variance_mat, Hotelling_Tsq,
test_nested; Copyright (C) James E. Pustejovsky, GPL-3) were read from the installed package and translated line by
line. No R and no new packages are used at run time.

Files: Python src/metafor_port/w4_robust.py, profile.py, robust.py (now dispatches to robust_methods; the old
rma.mv-only body is kept as _pilot_robust_mv); Julia src/port/robust_methods.jl (submodule RobustCore, included from
robust.jl), profile.jl (submodule ProfileLikelihood, not yet included in src/Metafor.jl), robust.jl.
Oracles: make-w4-robust.R (192 cases), make-w4-profile.R (30 cases).

## Tolerances (default rtol 1e-10, atol 1e-12)
* robust: no override. All matched cases agree to 1e-10 in both languages, core (R's fitted quantities) and end to end.
* KNOWN MISMATCH (robust, 1 case): `M_assmod/CS/vcov=CR3`. R stops with "Could not obtain the cluster-robust
  variance-covariance matrix" because solve() of one cluster's I - H_jj reports rcond 1.25e-16 < eps (2.2e-16).
  That matrix is singular in exact arithmetic (a cluster with leverage 1); this package uses the same LAPACK check
  (dgecon on the LU factors) and gets rcond 2.9e-16 for the same matrix: a rounding-level tie. The tests check
  that this package's rcond is below 1e-15 and report the case as unmatched.
* profile.rma.uni: no override (largest relative gap 3.7e-14).
* profile.rma.mv: MV_TOL rtol 1e-5, atol 1e-7. Each grid point re-estimates the other variance components (R
  nlminb, BFGS plus Newton (own implementation)), and the automatic grid is set from the base fit's estimates. Measured largest
  relative gaps: grid 4.5e-7, ll 1.3e-6, ylim 1.5e-6, beta 1.4e-7, ci.lb 4.1e-6, ci.ub 4.5e-6, rho grid 9.8e-7.

## Quirks of R reproduced
* robust.rma.uni (clubSandwich=FALSE) uses x$vb in the bread, so for a test="knha" fit any s2w factor in vb
  enters the robust vcov (R sets s2w=1 only afterwards). This package also uses x.vb (case U_knha matches).
* clubSandwich: saddlepoint coef_test gives dfs = NA (length 1) and conf_test falls back to Satterthwaite with a
  warning; QMdf for an intercept-only model is c(1, dfs).
* R's uniroot() truncates f(lower), f(upper) to +-DBL_MAX before Brent's method; the saddlepoint equation has
  f(upper) = Inf. robust_methods uses its own _uniroot_r for this. NOTE: _optim.uniroot (Python) passes
  infinite end values unchanged, unlike R; this changes the iterates whenever f(lower) or f(upper) is infinite.
* jsonlite writes Inf as null, so the oracle encodes +-Inf as the strings "Inf" / "-Inf".

## anova() and predict() of robust(clubSandwich=TRUE) fits (Julia, 23 December 2026)
Source: anova.rma.r lines 155-185 (btt) and 325-375 (X), predict.rma.r lines 365-395 (metafor 5.3-4), and linear_contrast()
and Wald_test() of clubSandwich 0.6.1, read from the installed package. As in R, every call works out the tests, degrees of
freedom and intervals afresh from the vcovCR object; the degrees of freedom stored by robust() are not used. Files:
src/port/robust_cs.jl (rebuilds the clubSandwich state from the original fit, calls it), cs_contrast() and cs_wald() in
src/port/robust_methods.jl. Fits without clubSandwich do not reach this code.
Reproduced from R: 'rhs' with X is ignored with a warning; the printed test statistic of X uses one df per row; with weights
other than inverse variance, linear_contrast() stops ("non-conformable arguments", seen as metafor's own message), except for a
one-coefficient fit, where its product recycles; "NaNs produced" where R's sqrt(), pt(), qt() or pf() warn (degrees of freedom
<= 0); vcov="CR1p" with as many clusters as coefficients gives Inf / NaN instead of stopping.
Tests: runtests_cs_anova_predict.jl (1233 calls, live R; rtol 1e-8, or R's own change under a 1e-12 change of yi where that is
larger, jitter_gaps.tsv) and runtests_cs_review_23dec.jl (the review cases of metafor-py; rtol 1e-8).
* NOT MATCHED (1 case): anova(btt=1:3) with 3 clusters and 3 coefficients. The covariance matrix is singular in exact
  arithmetic; R's chol() just succeeds (QM 4.1e15), here it stops with R's message for a failed chol() on macOS arm64 and
  succeeds on x86-64 Linux (QM 2.4e15). A rounding tie.
* Off macOS arm64, 8 of the 1233 calls are strict expected failures (XF_CS in the test file): Wald tests of ill-conditioned fits.
* Not compared for rma.mv predict() (differences that fits without clubSandwich show too): 'prob', and pi.se for
  predtype="simple" and for struct="UN" (44 calls).
* confint(), coef() and vcov() of such a fit of rma_uni still stop with NotImplementedInPort.
* Second review (runtests_cs_review2_23dec.jl): predict(level = 0 or 100) stops as linear_contrast() does; print(), anova() and predict()
  of rma.uni fits use the digits of robust() or, without them, of the fit; coef_test="saddlepoint" fits of rma.uni print; its error text for
  vcov="CR1p" with as many clusters as coefficients. Without clubSandwich, anova() and predict() of rma.uni robust fits still ignore the
  digits given to robust() (left unchanged here).

## Not translated / not covered
print.robust.rma; sparse=TRUE meat (same values as dense, not tested); clubSandwich with R= (withR) only gives
R's error path; profile.rma.ls, profile.rma.uni.selmodel; profile pred/blup/code1/code2/time options; plotting.
