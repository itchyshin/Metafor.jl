# PROVENANCE: W2 group "mhpeto" (rma.mh, rma.peto and their methods)

Files: `src/port/rma_mh_peto.jl`; tests `test/port/runtests_w2_mhpeto.jl`. Oracle `planning/w2/oracle-w2-mhpeto.json`
(137 cases, real R, metafor 5.3-4, pinned commit 0031b3e). Ported line by line from `rma.mh.r` and `rma.peto.r`.
Original R code Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.

## Added in W2

* Full argument handling of both functions: `ai/bi/ci/di` and `x1i/x2i/t1i/t2i` (IRR, IRD), `data`, `slab`, numeric and
  logical `subset`, `add` and `to` as vectors (first and second value, as in R), `drop00`, `level`, `digits`, `correct`,
  `verbose`, `measure` validation, the R error messages for wrong input.
* Result fields as in R: `beta, se, zval, pval, ci.lb, ci.ub, QE, QEp, MH, MHp, TA, TAp, k, k.f, k.yi, k.pos, k.eff, yi, vi,
  yi.f, vi.f, ni, ni.f, outdat, outdat.f, not.na, ids, slab, slab.null, tau2 = 0, I2, H2, int.only, int.incl, test, method,
  measure, add, to, drop00, correct, fit.stats, ...`. Extra fields are kept in the struct `RmaMh` / `RmaPeto`.
* Methods that accept these fits: coef, vcov, fitted, residuals, weights, rstandard, rstudent, hatvalues, leave1out, confint
  (fixed part only), logLik, deviance, AIC, BIC, fitstats, nobs, df.residual, print and summary (see PROVENANCE-W2-print.md).

## R quirks reproduced

* `leave1out` for rma.mh / rma.peto refits from `x$outdat`, the cells AFTER the `to[2]`/`add[2]` adjustment of the original fit,
  and applies `add`/`to` again (as `leave1out.rma.mh.r` does).
* Fixed-effect fits report `tau2 = 0`; `I2` comes from `QE` and `H2 = QE/(k-1)`.

## Tolerances

Default rtol 1e-8, atol 1e-10. No overrides, no measured gaps: no optimiser is involved.

## Not covered

`transf` on `confint` for the random part (rma.mh has none), `cumul`, plots (other lanes), `time`.
