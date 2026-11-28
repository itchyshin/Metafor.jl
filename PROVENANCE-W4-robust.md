# PROVENANCE: W4 group "robust" (robust and profile)

Source: R metafor 5.3-4, pinned commit 0031b3e: robust.r, robust.rma.uni.r, robust.rma.mv.r, profile.rma.uni.r,
profile.rma.mv.r, misc.func.hidden.profile.r (Copyright (C) Wolfgang Viechtbauer, GPL >= 2). For
robust(clubSandwich=TRUE), the computations metafor calls in the R package clubSandwich (as installed in the oracle
library: vcovCR.rma.uni / vcovCR.rma.mv, vcov_CR, CR0/CR1/CR1p/CR1S/CR2/CR3, get_GH, get_P_array, Satterthwaite_df,
saddlepoint_pval, coef_test, conf_int, Wald_test / Wald_testing, covariance_array, total_variance_mat, Hotelling_Tsq,
test_nested; Copyright (C) James E. Pustejovsky, GPL-3) were read from the installed package and ported line by
line. No R and no new packages are used at run time.

Files: Python src/metafor_port/w4_robust.py, w4_profile.py, robust.py (now dispatches to w4_robust; the old
rma.mv-only body is kept as _pilot_robust_mv); Julia src/port/w4_robust.jl (submodule W4Robust, included from
robust.jl), w4_profile.jl (submodule W4Profile, not yet included in MetaforPort.jl), robust.jl.
Oracles: planning/w4/make-w4-robust.R (192 cases), make-w4-profile.R (30 cases).

## Tolerances (default rtol 1e-10, atol 1e-12)
* robust: no override. All matched cases agree to 1e-10 in both languages, core (R's fitted quantities) and end to end.
* KNOWN MISMATCH (robust, 1 case): `M_assmod/CS/vcov=CR3`. R stops with "Could not obtain the cluster-robust
  variance-covariance matrix" because solve() of one cluster's I - H_jj reports rcond 1.25e-16 < eps (2.2e-16).
  That matrix is singular in exact arithmetic (a cluster with leverage 1); the port uses the same LAPACK check
  (dgecon on the LU factors) and gets rcond 2.9e-16 for the same matrix: a rounding-level tie. The tests check
  that the port's rcond is below 1e-15 and report the case as unmatched.
* profile.rma.uni: no override (largest relative gap 3.7e-14).
* profile.rma.mv: MV_TOL rtol 1e-5, atol 1e-7. Each grid point re-estimates the other variance components (R
  nlminb, port BFGS + Newton), and the automatic grid is set from the base fit's estimates. Measured largest
  relative gaps: grid 4.5e-7, ll 1.3e-6, ylim 1.5e-6, beta 1.4e-7, ci.lb 4.1e-6, ci.ub 4.5e-6, rho grid 9.8e-7.

## Quirks of R reproduced
* robust.rma.uni (clubSandwich=FALSE) uses x$vb in the bread, so for a test="knha" fit any s2w factor in vb
  enters the robust vcov (R sets s2w=1 only afterwards). The port also uses x.vb (case U_knha matches).
* clubSandwich: saddlepoint coef_test gives dfs = NA (length 1) and conf_test falls back to Satterthwaite with a
  warning; QMdf for an intercept-only model is c(1, dfs).
* R's uniroot() truncates f(lower), f(upper) to +-DBL_MAX before Brent's method; the saddlepoint equation has
  f(upper) = Inf. w4_robust uses its own _uniroot_r for this. NOTE for W2: _optim.uniroot (Python) passes
  infinite end values unchanged, unlike R; this changes the iterates whenever f(lower) or f(upper) is infinite.
* jsonlite writes Inf as null, so the oracle encodes +-Inf as the strings "Inf" / "-Inf".

## Not ported / not covered
print.robust.rma; sparse=TRUE meat (same values as dense, not tested); clubSandwich with R= (withR) only gives
R's error path; profile.rma.ls, profile.rma.uni.selmodel; profile pred/blup/code1/code2/time options; plotting.
