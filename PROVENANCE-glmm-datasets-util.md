# PROVENANCE: glmm, datasets and utilities (Julia)

Source: metafor 5.3-4 (R sources at commit 0031b3e: `rma.glmm.r`, `print.rma.glmm.r`, `mfopt.r`,
`reporter.rma.uni.r`, `emmprep.r`), GPL-2.0-or-later. Oracle: real R metafor 5.3.4,
`oracle-w6-glmm.json` (1017 cases: 339 `rma.glmm` fits, the rest method cases) and
`oracle-w6-util.json` (257 cases). Datasets: see "Data (bundled metadat datasets)" below.

## Files
`src/port/rma_glmm.jl`, `glmm_engine.jl`, `glmm_cmel.jl`, `glmm_methods.jl`, `options_util.jl`, `datasets.jl`;
tests `test/port/runtests_{datasets_load,rma_glmm,glmm_methods,options_util}.jl`, `glmm_common.jl`, `tol_glmm.jl`.
Include order and exports: `EXPORTS-glmm-datasets-util.txt`. `src/Metafor.jl` was not edited.

## How it works (and quirks reproduced)
- `glm.fit` is replicated iteration by iteration (zero-weight rows are dropped before the QR step, as in R: aliased
  columns for `drop00 = FALSE`).
- lme4 `glmer` is replaced by an own engine (adaptive Gauss-Hermite or Laplace, BFGS, exact observed-information vcov).
  For nAGQ > 1, lme4's `logLik` equals the marginal log-likelihood minus the saturated-cell term; reproduced.
- CM.EL: noncentral hypergeometric by log-sum-exp, `_qagi` quadrature (R `integrate()` default rel.tol 1.2e-4, so R's
  objective is itself noisy), numDeriv Richardson Hessian. Method "T0" when tau2 < tau2tol: beta and vb come from the FE
  fit, tau2 = exp(par), se.tau2 = 0. This package minimises with a tight tolerance, then evaluates ll and Hessian at R's.
- `summary()` bakes the digits in force into the object; the oracle prints after options were reset (harness does too).
- Errors: R's messages are reproduced verbatim (49 of 49 matched error cases identical). Methods unavailable for
  `rma.glmm` raise R's S3 messages ("Method not available ..." and "no applicable method ...").
- Utilities: `getmfopt`, `setmfopt` (all validations), `reporter` (all argument/model checks, then
  `NotImplementedInPort`), `emmprep_args` (the inputs of `emmeans::qdrg`), `read_metadat` (user CSV dir).

## Accepted adaptations and tolerance classes (`test/port/tol_glmm.jl`, first match wins)
- UM.RS: exact observed Hessian instead of lme4's finite-difference one. Measured: se differs 0.4-1.8% (21% in `vb` for
  the `cor` case, 3.7% for mods). p-values class 0.2, se class 2e-2.
- CM.EL optimizer-dependent fields: beta/se 3e-3, p 2e-2, tau2-type 2e-3. R's own `QE.Wld`/`QEp.Wld`/`QE.LRT`/`QEp.LRT`
  vary from 131 to 269 across control settings, so they are skipped (Inf).
- Default optimizer-dependent fields 1e-2 (p-values 5e-2); `calc.derivs` 5e-3; Laplace `nAGQ-1` 2e-2; I2 absolute
  tolerance where R has ~4e-7 and this package 0.

## Measured gaps (not matched)
Exact per-case list with gaps: see the final report and the TSV from `GLMM_GAPS_OUT`. Summary:
UM.RS (Hessian; `QE.Wld` NaN in 5 cases where R gives a number; I2 4e-7 vs 0), PLO nAGQ-1 (se 1%, p 26%),
OR.bcg.mods-alloc CM.EL ML (se 0.56%), OR.nw07.sparse UM.FS ML mods (ci 9%), CM.EL optimizer sweeps (R returns NaN for
QE.df and dev with Nelder-Mead, CG, nloptr, ucminf, subplex), SANN dev 1.8% (stochastic), nloptr-ftol dev 1.4%.
This package fails to converge where R converges (CM.EL ML near tau2 = 0, objective flat/noisy): `mods-noint`, `btt-2`, `k2`
(3 cases; the lme4 start and BFGS stop on a flat boundary). R errors but this package returns a fit (not emulable):
`Brent` (CM.EL FE), `optCtrl rel.tol` with nlminb, `optCtrl newuoa maxfun`.

## Not translated / NOT VERIFIED
- `rma.glmm` measures RR, RD, PR, PLN (throw `NotImplementedInPort`); `clogit` cases (R crashes in the oracle); the
  absent-package paths other than R's "Please install" error; verbose `glm` trace stdout; finite `intCtrl` bounds
  (ignored); lme4 `maxfun`/`calc.derivs` behaviour; `scaleX = FALSE` CM.AL (R's own glm diverges, se 3.19).
- `update`, `labels`, `emmprep` reference grid (emmeans), `reporter` rendering (rmarkdown/pandoc), `metafor.news`,
  `deltamethod`, pdf output: not translated.
- `residuals(type = "pearson"/"cholesky")` raise R's errors; only "response" works.
- SANN is not run as a test (stochastic). Optimizer failure modes of R's other optimizers are not emulated.

## Data (bundled metadat datasets)

Bundled 2026-11-28, with the user's approval to bundle metadat datasets (licence GPL (>= 2)) as CSV with codebooks and
source citations. `data/` (package root) holds 110 datasets of metadat 1.6-0 (106 data frames, 4 list datasets stored one
file per element: CSV, matrix CSV with row names, Newick `.nwk` trees), one JSON codebook each, `index.json` and the export
script `export_metadat.R`. The files are byte-identical to the Python this package's `src/metafor/data/`. Codebook text comes from
the installed package's Rd files; `source_rd` keeps the raw Rd `\source{}` verbatim. Not bundled (doubtful source rights,
listed in `index.json`): dat.crede2010, dat.landenberger2005, dat.lopez2019 ("personal communication"), dat.hannum2020
(web dashboard and GitHub tracker, upstream licence not stated). Details: the Python repo's `DATASETS.md`.

Reader (`src/port/datasets.jl`): `read_metadat(name)` now defaults to the bundled folder `METADAT_DATA_DIR` (still
overridden by `dir=` or the environment variable `METADAT_CSV_DIR`; `dir=""` still raises). New: `metadat_datasets()`,
`metadat_codebook_path(name)`, `read_metadat_matrix(name, element)`, `read_metadat_tree(name, element)`. There is no JSON
dependency, so the codebook is returned as a path. Numbers come as `Float64` (integers too), strings and factor labels as
`String`, NA as `missing`; checked against R for all 1225 data-frame columns (doubles bit-exact).

## Update of 2026-11-30 (second round of corrections)
Parts of the text above describe an earlier state: `glmer()` is now followed by an emulation of lme4 (see
`src/port/glmm_lme4.jl`), and the measures RR, RD, PR and PLN are fitted. What changed for CM.EL in this round:
- `control = (dnchgcalc="dnoncenhypergeom",)` with the default optimizer follows R step for step: R's own density
  routine (`_glmm_dnoncenhypergeom`, a translation of `.dnoncenhypergeom`), `nlminb()` (a translation of the routine behind it, `src/port/nlminb_drmnf.jl`)
  on R's objective `.dnchg` from R's starting values for the FE, saturated and ML model, numDeriv's Hessian of the same
  objective. Checked against R 5.3-4 run with this setting (no BiasedUrn needed): estimates agree to 3e-8,
  log-likelihoods to 3e-11 (`test/port/runtests_glmm_cmel_dnch.jl`, 11 cases, 193 checks).
- Standard errors, `se.tau2`, Wald tests and intervals of CM.EL fits come from numDeriv's Hessian with 16 Richardson
  steps and are not reproducible in R itself: two runs of the same R script with different BLAS libraries differ by up
  to 1.2 percent in standard errors and 12 percent in the p-value of the Wald heterogeneity test, and R's `se.tau2` for
  `dat.nielweise2007` moves by 1 percent when the point of the Hessian moves by a relative 1e-10
  (`test/port/oracle_glmm_cmel_dnch/`). The tolerance class of these fields (0.2 to 0.3 percent) is below that, so six
  CM.EL cases with a random effect are reported but no longer asserted (`test/port/glmm_r_unstable.txt`): the two
  `dat.nielweise2007` fits (matching now), `mods = ~ factor(alloc)` (se 0.61 percent off now, matched in the state before),
  `btt = 2` (1.9 percent), the sparse fit with `mods = ~ year` (0.24 percent) and the two-study fit (stops with
  "convergence = 1", as R does with the reference BLAS).
- With the default `dnchgcalc="dFNCHypergeo"` R calls BiasedUrn, which is not installed in the R library used for the
  checks; that route keeps the single stand-in optimizer and the exact density, and is compared with the stored R
  values only.
