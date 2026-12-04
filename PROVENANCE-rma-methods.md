# PROVENANCE: group "methods" (result methods of rma.uni / rma.ls / rma.mh / rma.peto)

Files: `src/port/uni_methods.jl`; tests `test/port/runtests_rma_methods.jl`, helpers `test/port/rma_calls.jl`, `rma_common.jl`,
`tol_methods.jl`. Oracle `oracle-w2-methods.json` (1295 calls, real R, metafor 5.3-4, pinned commit 0031b3e).
Translated line by line from `predict.rma.r`, `confint.rma.uni.r`, `confint.rma.mh.r`, `confint.rma.peto.r`, `confint.rma.ls.r`,
`anova.rma.r`, `blup.rma.uni.r`, `ranef.rma.uni.r`, `leave1out.rma.{uni,mh,peto}.r`, `influence.rma.uni.r`, `rstandard.rma.*.r`,
`rstudent.rma.*.r`, `hatvalues.rma.uni.r`, `cooks.distance.rma.uni.r`, `dfbetas.rma.uni.r`, `weights.rma.uni.r`, `fitstats.rma.r`,
`vcov.rma.r`, `residuals.rma.r`, `fitted.rma.r` and the helpers `.profile.rma.ls`, `.GENQ.func`.
Original R code Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.

## Added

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
* mh/peto `leave1out` refits from the adjusted cells (see PROVENANCE-rma-mh-peto.md).

## Tolerances

Default rtol 1e-8, atol 1e-10 (p-values purely relative). `test/port/tol_methods.jl` holds the documented overrides. All of them
are rma.ls results. Changed 2026-11-30: alpha is now estimated with R's own `nlminb` (the PORT routine DRMNF, see
`PROVENANCE-rma-uni.md`), so results that depend on alpha alone agree with R to 1e-8 or better. The 82 call tolerances
`(id, "*")`, which were 1e-7 to 3.9e-3, are now all 1e-7 (the rounding sensitivity of the stopping point, measured in
`PROVENANCE-rma-uni.md`). 37 `(id, path)` entries remain for 15 calls that use the numerical Hessian of the scale part (vcov of
alpha, its standard errors, Wald tests, intervals of predicted tau^2): 2 times the larger of the gaps measured on arm64 macOS and
x86_64 Linux, rounded up, never above the old call tolerance; a gap of half the call tolerance or more gets its own entry (largest: `predict-ls-scale-only-ns`, gap 1.6e-3 on x86_64 Linux,
tolerance 3.2e-3, old tolerance 3.9e-3). One entry is new: `confint-ls_REML` at 1e-7 (2.8e-8 on x86_64 Linux); the call failed before with NaN bounds.
No tolerance was raised. `RMA_NOOVER=1` runs the suite with the overrides removed (14 calls then differ on arm64 macOS, 17 on
x86_64 Linux, all through the Hessian or below 3e-8).

## Not matched (measured)

None left in this suite. The four confint calls for rma.ls that did not match before (`confint-ls_REML`,
`confint-alpha1-ls_REML`, `confint-ls_ML`, `confint-alpha2-ls_ML`: NaN bounds, a bound of 2.3535 against R's 2.3114, and
different `<`/`>` signs) match now, because every profile refit stops where R's nlminb stops.

## Not covered

`confint(type="GENQ")` (the Farebrother function exists as `_genq_func`, the confint route is not wired), `anova` with `btt` lists,
`predict(newmods=)` column-name matching, `optbeta` models, `cumul`, `permutest` (other groups).
