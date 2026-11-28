# PROVENANCE W6 (Julia port lane)

Source: metafor 5.3-4 (R sources at commit 0031b3e: `rma.glmm.r`, `print.rma.glmm.r`, `mfopt.r`,
`reporter.rma.uni.r`, `emmprep.r`), GPL-2.0-or-later. Oracle: real R metafor 5.3.4,
`planning/w6/oracle-w6-glmm.json` (1017 cases: 339 `rma.glmm` fits, the rest method cases) and
`oracle-w6-util.json` (257 cases). No dataset is bundled.

## Files (this lane)
`src/port/rma_glmm.jl`, `glmm_engine.jl`, `w6_cmel.jl`, `w6_methods.jl`, `w6_util.jl`, `w6_datasets.jl`;
tests `test/port/runtests_w6_{load,glmm,methods,util}.jl`, `w6_common.jl`, `w6_tol_glmm.jl`.
Include order and exports: `W6-EXPORTS-julia.txt`. `MetaforPort.jl` was not edited.

## How it works (and quirks reproduced)
- `glm.fit` is replicated iteration by iteration (zero-weight rows are dropped before the QR step, as in R: aliased
  columns for `drop00 = FALSE`).
- lme4 `glmer` is replaced by an own engine (adaptive Gauss-Hermite or Laplace, BFGS, exact observed-information vcov).
  For nAGQ > 1, lme4's `logLik` equals the marginal log-likelihood minus the saturated-cell term; reproduced.
- CM.EL: noncentral hypergeometric by log-sum-exp, `_qagi` quadrature (R `integrate()` default rel.tol 1.2e-4, so R's
  objective is itself noisy), numDeriv Richardson Hessian. Method "T0" when tau2 < tau2tol: beta and vb come from the FE
  fit, tau2 = exp(par), se.tau2 = 0. The port minimises with a tight tolerance, then evaluates ll and Hessian at R's.
- `summary()` bakes the digits in force into the object; the oracle prints after options were reset (harness does too).
- Errors: R's messages are reproduced verbatim (49 of 49 matched error cases identical). Methods unavailable for
  `rma.glmm` raise R's S3 messages ("Method not available ..." and "no applicable method ...").
- Utilities: `getmfopt`, `setmfopt` (all validations), `reporter` (all argument/model checks, then
  `NotImplementedInPort`), `emmprep_args` (the inputs of `emmeans::qdrg`), `read_metadat` (user CSV dir).

## Accepted adaptations and tolerance classes (`test/port/w6_tol_glmm.jl`, first match wins)
- UM.RS: exact observed Hessian instead of lme4's finite-difference one. Measured: se differs 0.4-1.8% (21% in `vb` for
  the `cor` case, 3.7% for mods). p-values class 0.2, se class 2e-2.
- CM.EL optimizer-dependent fields: beta/se 3e-3, p 2e-2, tau2-type 2e-3. R's own `QE.Wld`/`QEp.Wld`/`QE.LRT`/`QEp.LRT`
  vary from 131 to 269 across control settings, so they are skipped (Inf).
- Default optimizer-dependent fields 1e-2 (p-values 5e-2); `calc.derivs` 5e-3; Laplace `nAGQ-1` 2e-2; I2 absolute
  tolerance where R has ~4e-7 and the port 0.

## Measured gaps (not matched)
Exact per-case list with gaps: see the final report of the lane and the TSV from `W6_GAPS_OUT`. Summary:
UM.RS (Hessian; `QE.Wld` NaN in 5 cases where R gives a number; I2 4e-7 vs 0), PLO nAGQ-1 (se 1%, p 26%),
OR.bcg.mods-alloc CM.EL ML (se 0.56%), OR.nw07.sparse UM.FS ML mods (ci 9%), CM.EL optimizer sweeps (R returns NaN for
QE.df and dev with Nelder-Mead, CG, nloptr, ucminf, subplex), SANN dev 1.8% (stochastic), nloptr-ftol dev 1.4%.
Port fails to converge where R converges (CM.EL ML near tau2 = 0, objective flat/noisy): `mods-noint`, `btt-2`, `k2`
(3 cases; the lme4 start and BFGS stop on a flat boundary). R errors but the port returns a fit (not emulable):
`Brent` (CM.EL FE), `optCtrl rel.tol` with nlminb, `optCtrl newuoa maxfun`.

## NOT ported / NOT VERIFIED
- `rma.glmm` measures RR, RD, PR, PLN (throw `NotImplementedInPort`); `clogit` cases (R crashes in the oracle); the
  absent-package paths other than R's "Please install" error; verbose `glm` trace stdout; finite `intCtrl` bounds
  (ignored); lme4 `maxfun`/`calc.derivs` behaviour; `scaleX = FALSE` CM.AL (R's own glm diverges, se 3.19).
- `update`, `labels`, `emmprep` reference grid (emmeans), `reporter` rendering (rmarkdown/pandoc), `metafor.news`,
  `deltamethod`, pdf output: not ported.
- `residuals(type = "pearson"/"cholesky")` raise R's errors; only "response" works.
- SANN is not run as a test (stochastic). Optimizer failure modes of R's other optimizers are not emulated.
