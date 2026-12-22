# PROVENANCE: group "rma" (rma.uni, rma.ls)

Files: `src/port/rma_uni.jl`, `src/port/optim_s2.jl`; tests `test/port/runtests_rma_uni.jl`, helpers `test/port/rma_common.jl`,
`rma_fit.jl`, `tol_rma.jl`. Oracle `oracle-w2-rma.json` (409 cases, real R, metafor 5.3-4, pinned commit 0031b3e).

Translated line by line from `rma.uni.r` and its hidden helpers (`misc.func.hidden.rma.uni.r`, `misc.func.hidden.rma.ls.r`).
Original R code Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.

## Added (on top of the pilot)

* Formula engine for `mods` / `scale`: `+ - * : ( )`, `0`/`1`/`-1`, `I()`, `log(x[, base])` `exp() sqrt() abs() log10() log2() log1p() sin() cos() tanh() floor() ceiling() round(x)`, `poly(x, n[, raw=TRUE])`
  (orthogonal polynomials by Gram-Schmidt, same columns and signs as R), `factor()`, treatment coding, R's term ordering by
  interaction degree and R's term labels (`I(2 * ablat)`, `poly(ablat, 2)1`).
  A power of a term (`x^2`) is the term, as in R; a term without a variable (`I(1)`) has length 1 and stops as in R; `0:x` is the
  empty model, as in R (tests: `test/port/runtests_gaps22_formula.jl`, values from live R in `test/port/oracle_gaps22`).
  Formula functions: `offset()` (a term with an offset leaves the model matrix, the offset is still evaluated), `relevel(x, ref)` and
  `droplevels(x)` of a factor, the `%in%` operator, the comparisons `< > <= >= == !=` and `!` inside `I()` and `factor()` (logical
  columns, coded as R codes them; `==` and `!=` also between text and text), `as.numeric()`, `as.integer()`, and `pi` (a data column
  named `pi` wins). Anything else stays a clean refusal (tests: `test/port/runtests_fn22_formula.jl`, values from live R in
  `test/port/oracle_fn22`).
* Raw 2x2 / mean-SD / other inputs (`ai, bi, ci, di, m1i, ...`, `measure`, `add`, `to`, `drop00`, `vtype`, `correct`, ...):
  passed to `escalc()` (subset applied before, as in R, so `to="if0all"` sees the subset).
* `method="GENQM"` through `_farebrother()`, a Ruben (1962) series with beta = min(lambda), the algorithm of
  `CompQuadForm::farebrother` (mode 1, eps 1e-16). `se.tau2` as for GENQ.
* `r2def` = 1, 1v, 2, 2v, 3, 3v, 4, 4w, 5, 6, 7, 8; `i2def`; fixed `alpha` for location-scale models (values on the original
  scale, rescaling of Z only when `alpha[1]` is free, Hessian over the free coefficients only, `va`/`se.alpha` NA for fixed ones);
  `skiphes`; `beta` (ignored without `optbeta`, as in R); extra arguments (`digits`, unknown names: warning as `.chkdots`).
* Validation: slab length / NA / duplicates (`.make.unique`: every instance gets `.1`, `.2`), `measure` name, `method` vector
  (first element used), `mods` vector gets the name `mods`, `mods` given as a plain list is an error.

## R quirks reproduced (this package raises where R raises)

* `i2def="3"`: `object 'vt' not found`; `r2def="9"`: `object 'R2' not found` (only on the code path that reaches them).
* `tau2=Inf` (non-FE): `invalid 'nrow' value (too large or NA)`.
* `mods` as a list (the oracle `mods-matrix`): `missing value where TRUE/FALSE needed`. A `NamedTuple` is treated as a data frame.
* Wrong slab length: the check is against the size before subsetting.

## Tolerances

Default rtol 1e-8, atol 1e-10. Every override is in `test/port/tol_rma.jl` with its measured gap. All overrides are rma.ls fits.

Changed 2026-11-30: alpha is now estimated with R's own `nlminb` (the PORT routine DRMNF translated in
`src/port/nlminb_drmnf.jl`; credits and the open licence question are in `NOTICE` and `src/port/PROVENANCE.md`), so alpha, beta,
tau2 and the log-likelihood of every listed case agree with R to 1e-8 or better on arm64 macOS and on x86_64 Linux. Before, a BFGS
stand-in reached the exact optimum while R stops a little before it, and the case tolerances were 2e-6 to 2e-3 for all fields.
Now:

* `(case, "*")` is 1e-7 for all fields (was up to 2e-3). It is not 1e-8 because the point where nlminb stops on a flat likelihood
  depends on the last bits of the objective: a relative change of 1e-16 in the objective moves alpha by up to 3e-8 (ls-REML; 12
  perturbed runs), and R evaluates its objective with another BLAS.
* `(case, field)` entries remain only for the fields that come from the numerical Hessian of the scale part (`se.alpha`,
  `zval.alpha`, `pval.alpha`, `ci.lb.alpha`, `ci.ub.alpha`, `QS`, `QSp`, `va`): 2 times the larger of the gaps measured on the two
  systems, rounded up, never above the old case tolerance. Largest: ls-scale-only and its relatives, 8.0e-4 in `va` on x86_64 Linux
  (5.1e-4 on arm64 macOS); ls-REML 1.4e-4. The Hessian gap is a separate cause (numDeriv's Richardson scheme on a flat likelihood
  rounds differently from R's) and is not changed by nlminb.
* Unchanged entries: ls-optimizer-optim (`optimizer="optim"` is still fitted by the BFGS stand-in), ls-btt and ls-beta-fixed (see
  below) and ls-alpha-fixed (already 1e-7). No tolerance was raised; 23 case tolerances went down to 1e-7, with 142 Hessian-field
  entries over 20 cases (a gap of 5e-8 or more gets its own entry).

## Not matched (measured)

| case | what | gap |
|---|---|---|
| ls-norm | flat likelihood at the boundary (tau2 of the second group is 3e-11). With R's nlminb, alpha[2] = -24.161669 (arm64 macOS), -24.161662 (x86_64 Linux) vs -24.161683 (R); before, the BFGS stand-in gave -37.2. A relative change of 1e-16 in the objective moves alpha by 4e-7 (median of 12 runs), so the rest is rounding. The Hessian is nearly singular there: `se.alpha[2]` 43673 vs 45096 | alpha rel 5.8e-7 (macOS), 8.8e-7 (Linux); tau2 rel 1.4e-5; se.alpha rel 3.2e-2 |
| ls-btt | flat likelihood (se.alpha[1] is 9.9): alpha rel 1.6e-5 to R, and a relative change of 1e-16 in the objective moves alpha by 5e-6 (median) to 1.6e-5 (max of 12 runs). The Hessian-based fields differ by up to 1.3e-3 on x86_64 Linux, above the case tolerance 6e-4 (unchanged) | fails as before |
| ls-beta-fixed | the same fit as ls-REML (beta is ignored without optbeta, as in R). alpha, beta, tau2, logLik agree to 1e-8; the Hessian-based fields differ by 1.4e-4 (macOS), 4e-6 (Linux), above the case tolerance 1e-7 (unchanged, no Hessian-field entries were added) | fails as before |
| measure-GEN | R reports `RR` because the `yi` column of dat.bcg carries a `measure` attribute; the JSON data has no attributes | not representable |
| ls-link-identity | needs `constrOptim` (inequality constrained optimiser) | not translated |
| ls-optbeta, ls-randhet | joint optimisation of beta, and the random-heterogeneity integral | not translated |

## Not covered

`optbeta`, `randhet`, `omega2`, `link="identity"`, `alpha.min`/`alpha.max` constraints, `con$scaleZ=FALSE`, parallel optimisers,
`optimizer=` choices other than `nlminb` (accepted, fitted by the BFGS stand-in with a warning), `.` in formulas, `formula` interactions of a
factor without its main effect (full dummy coding), `time`, `outlist`.

## Pilot tests that now conflict with the oracle (not edited, they belong to other groups)

* `test/port/runtests_s2.jl:271`: expects `rma_uni(method="GENQM")` to raise `NotImplementedInPort`. W2 ports GENQM (the oracle
  has 3 GENQM cases), so the call now fits.
* `test/port/runtests_s2.jl:272`: expects `rma_mh(ai, bi, ci, di; measure="IRR")` to raise `NotImplementedInPort`. W2 ports IRR / IRD, and
  R raises an ordinary error for IRR with 2x2 cells (`Must specify arguments x1i, x2i, t1i, t2i for this measure.`), which this package now
  reproduces as an `ArgumentError`.
These should be changed two lines (for example to `@test_throws ArgumentError`).
