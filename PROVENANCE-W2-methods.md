# PROVENANCE: W2 group "methods" (result methods of rma.uni / rma.ls / rma.mh / rma.peto)

Files: `src/port/uni_methods.jl`; tests `test/port/runtests_w2_methods.jl`, helpers `test/port/w2_calls.jl`, `w2_common.jl`,
`w2_tol_methods.jl`. Oracle `planning/w2/oracle-w2-methods.json` (1295 calls, real R, metafor 5.3-4, pinned commit 0031b3e).
Ported line by line from `predict.rma.r`, `confint.rma.uni.r`, `confint.rma.mh.r`, `confint.rma.peto.r`, `confint.rma.ls.r`,
`anova.rma.r`, `blup.rma.uni.r`, `ranef.rma.uni.r`, `leave1out.rma.{uni,mh,peto}.r`, `influence.rma.uni.r`, `rstandard.rma.*.r`,
`rstudent.rma.*.r`, `hatvalues.rma.uni.r`, `cooks.distance.rma.uni.r`, `dfbetas.rma.uni.r`, `weights.rma.uni.r`, `fitstats.rma.r`,
`vcov.rma.r`, `residuals.rma.r`, `fitted.rma.r` and the helpers `.profile.rma.ls`, `.GENQ.func`.
Original R code Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.

## Added in W2

* `predict`: `newmods`, `intercept`, `level`, `adjust`, `transf`, `targs`, `vcov`, `addx`, `newscale`, `addz`, `prob`, `digits`,
  `pi_type`, `predtype`, `newvi`, `na_action`; rma.ls (predicted tau^2 and scale intervals), rma.mh/peto (fixed effects).
* `anova`: `btt`, `X` (Wald.Xb), `att` (Wald.att), `Z` (Wald.Za), `rhs`, `adjust` (all `p.adjust` methods), `L`, `abbrev`, `test`,
  `df`, `refit`, `fixed`; the two-model form (LRT, and Wald via `test="Wald"`) with R's errors (ls vs uni mismatch, mh/peto).
* `confint`: uni (all `type`, `transf`, `targs`, `xlim`, `control`), mh/peto (fixed part), ls (profile likelihood for alpha:
  refit with one alpha fixed, search window, 10 retries, `<` / `>` signs; Wald for beta; one result or a `list.confint.rma`).
* `leave1out`, `influence` (nested list: inf, dfbs, ids, not.na, is.infl, tau2, QE, k, p, m), `rstandard`, `rstudent`, `hatvalues`,
  `cooks_distance`, `dfbetas`, `weights`, `blup`, `ranef`, `coef`, `vcov`, `fitted`, `residuals`, `nobs`, `df_residual`,
  `fitstats` (R's matrix layout), `logLik`, `deviance`, `AIC`, `BIC` for all four fit types, with R's errors.

## R quirks reproduced

* `predict`: `pi.se`, `ddf`, `pi.ddf` keep the full length; the `predtype` prefix quirk.
* `anova` with a rank-deficient `Z`: `object 'QSdf' not found`.
* mh/peto `leave1out` refits from the adjusted cells (see PROVENANCE-W2-mhpeto.md).

## Tolerances

Default rtol 1e-8, atol 1e-10 (p-values purely relative). `test/port/w2_tol_methods.jl` holds the documented overrides. All of them
are rma.ls results: alpha comes from a different optimiser than R's `nlminb` (BFGS + Newton, PORT in R), so alpha and everything derived
from it (vcov, se, weights, residuals, predict intervals, Wald tests of the scale coefficients, profile CIs) differ from R by the
relative gap measured per call and written next to each entry (tolerance = 1.5 times the largest gap of the call). No override is
larger than 1e-2; calls with a larger gap are listed below as not matched. `W2_NOOVER=1` runs the suite with the overrides removed.

## Not matched (measured)

confint for rma.ls: the profile likelihood of the scale coefficients has several local optima (alpha[1] large, alpha[2] very negative
gives the same fit as the plateau), and R's `nlminb` and the port's optimiser stop in different ones. Measured:
* `confint-ls_REML` and `confint-alpha1-ls_REML`: upper bound of alpha.1 is 2.3535 in the port, 2.3114 in R (relative 1.8e-2). At 2.3114
  the port's profile fit reaches a higher likelihood than R's, so the two uniroot searches cross zero at different points.
* `confint-ls_ML`, `confint-alpha2-ls_ML`: the lower/upper bound of alpha.2 is found inside the search window by the port
  (-0.467, 0.322) but R reports the window edges with signs `<` and `>` (-0.533, 0.652): the signs differ.

## Not covered

`confint(type="GENQ")` (the Farebrother function exists as `_genq_func`, the confint route is not wired), `anova` with `btt` lists,
`predict(newmods=)` column-name matching, `optbeta` models, `cumul`, `permutest` (other lanes).
