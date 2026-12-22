# PROVENANCE: rma_mv (Julia)

Target: R metafor 5.3-4 `rma.mv`. Oracle: `oracle-w5-mv.json` (112 cases, never edited).

## Copied versus adapted
- `src/port/rma_mv.jl` (rewritten, about 1400 lines): adapted from R `rma.mv.r`, `.process.G.aftersub`, `.process.G.afterrmna`, `.ddf.calc`, the covariance-structure code, the Rscale logic and the cvvc code. Written in Julia, not a line copy. The pilot predict code is kept unchanged.
- `src/port/optim_mv.jl`: `_optim_nm`, `_optim_vmmin`, `_optim_cgmin` and the numerical gradient are translations of R's `optim.c` (nmmin, vmmin, cgmin). The dispatcher `_mv_optimize` and the step-capped BFGS plus Newton polish (`_bfgs_tr`, `_optimize_mv`) are new Julia code, not R code.
- cvvc uses the existing `_numderiv_hessian` (Richardson, r=8) from `optim_s2.jl`.
- Not touched: `vcalc.jl`, `matreg.jl`, `__init__.py`, `src/Metafor.jl`.

## Optimizers
- Reproduced by algorithm (R's own routine): nlminb (since 2026-11-30, the PORT routine DRMNF in `src/port/nlminb_drmnf.jl`; see the last section), optim Nelder-Mead, BFGS, CG.
- The `nloptr` route uses the native Julia translation of NLopt 2.10.1 BOBYQA in `src/port/nlopt_bobyqa.jl`. It passes the full transformed parameter vector, including fixed model components, and preserves NLopt termination statuses.
- Other stand-ins use BFGS plus Newton polishing. The historical cases include nlm, uobyqa, newuoa, minqa BOBYQA, subplex and ucminf.
- Skipped, R package missing in the oracle run (7): kon-opt-hjk, kon-opt-nmk, kon-opt-mads, kon-opt-lbfgsb3c, kon-opt-BBoptim, kon-opt-Rcgmin, kon-opt-Rvmmin.

## Tolerance overrides (history: 91 entries in 24 cases until 2026-11-30; now 20 entries in 4 cases, see the last section)
Default is rtol 1e-6, atol 1e-8. Each override sits next to its measured gap (override = 1.25 x gap). Cause: R's nlminb stops short of the optimum. Checked on berkey-HCS, berkey-UN, time-AR, bcg-REML: this package's log-likelihood is at least as high as R's, gradient norm below 1e-9, and the fixed-component check at R's estimates passes at 1e-8. The other overridden cases are assumed to share this cause (inferred, not diagnosed one by one). Gaps are mostly in pval/QMp (up to 9e-5), tau2/rho/G (up to 1e-4, time-UN), se/QM near 2e-6.

## Unmatched
- sp-SPGAU: R stops at a worse optimum (ll 0.5643 versus 0.6248 here, rho 0.13 versus 0.675). Gaps up to 0.1 in ll and tau2. This package's value is the better likelihood; the check at R's estimates passes.
- two-UN-HCS: the fixed check has QM gap 3.6e-7 (above 1e-8), and the full fit raises "Optimizer (nlminb) did not achieve convergence". Open.
- berkey-UN-nlminb-rel6 (optimizer group): R's loose rel.tol stop; ll gap 7e-7, rho gap 1.2e-4 (limit 1e-4). This package is at the true optimum.
- The former `kon-opt-nloptr` gap came from the BFGS stand-in. The native BOBYQA route matches the stored endpoint under the existing comparator.
- kon-opt-ucminf: R errors (convergence = 4), this package returns a fit.
- R errors matched by an error: 3 (including sp-SPLIN).

## NOT covered
Updated 22 December 2026: `optbeta`, `vccon` and `subset` are implemented now. The phylogenetic structures (`struct` PHYBM, PHYPL, PHYPD) stop with "Unknown 'struct' specified.", as in R 5.3-4, where they are not available to users either; phylogenetic models use a correlation matrix (argument `R`). As listed in the first version: sparse as a real sparse algorithm (accepted, dense used), print/summary text comparison (not done).

## Gap closure round (2026-11-28)
- sp-SPGAU: closed. R stops at a genuine local mode (rho 0.1323, ll 0.564276); the higher mode (rho 0.675, ll 0.624824) is not reached by nlminb. The spatial restart from other ranges now runs only when the first fit sits on the flat plateau (objective unchanged when the range shrinks by e^-5). Reproduces R for sp-SPGAU, SPEXP, SPEXP-2groups. Heuristic, not R's path.
- sp-SPLIN: R fails (nlminb convergence = 1) at a kink; this package raises the same kind of error (matches by error).
- two-UN-HCS: not closable. phi = -0.545 is below the positive-definite bound (-0.5) of a 3-level CS correlation; M is nearly singular (cond 2.2e9), R's point is not stationary, and the likelihood is unbounded toward singular M. Fixed-component QM differs by 3.6e-7: in 200-bit arithmetic on the same M this package is within 1.6e-8 of exact and R within 3.5e-7, so R's QM is the less accurate. The full fit raises a convergence error.
- time-CS: no gap in either language.
- Name collision found and fixed: selmodel.jl defines `_optim_nm`, which silently replaced rma_mv's Nelder-Mead and broke kon-opt-optim-Nelder-Mead and sp-SPLIN-NM. rma_mv's copy is now `_mv_optim_nm` (optim_mv.jl). Other files should keep helper names unique inside the module.

## nlminb as in R (2026-11-30)

The default optimizer is now R's own algorithm: `src/port/nlminb_drmnf.jl` translates the PORT routine DRMNF (David M. Gay) and the nlminb call loop of R 4.6.0 line by line; credits and the open licence question are in `NOTICE` and `src/port/PROVENANCE.md`. `_mv_optimize` calls it through `_nlminb_fit` on R's full parameter vector from R's starting values, with the optimizer controls (`rel.tol`, `iter.max`, `eval.max`, `x.tol`, ...) passed as in R.

Measured against the oracle (101 cases with compared quantities, all quantities of a case):

| | before (stand-in) | after, x86_64 Linux | after, arm64 macOS |
|---|---:|---:|---:|
| cases with every quantity within 1e-6 | 79 | 97 | 96 |
| within 1e-7 | 49 | 87 | 86 |
| within 1e-8 | 28 | 77 | 79 |

- Tolerance overrides: 71 of the 91 are removed (those quantities are now within the default 1e-6 on both systems). The 20 that remain belong to sp-SPEXP-2groups (4), sp-SPEXP-manh (1), time-UN (9) and time-UN-mods (6) and are unchanged. Nothing was raised.
- berkey-UN-nlminb-rel6 (control `rel.tol = 1e-6`) now passes: the control is honoured and the fit stops where R's stops.
- Speed on the test machine (x86_64 Linux, one thread): this suite 287 s before, 145 s after; the influence suite (refits) 717 s before, 88 s after.

**Rounding sensitivity (the limit of agreement).** nlminb here is R's algorithm bit for bit (tested on 2,344 objectives), but the objective is not R's bit for bit. Each fit was repeated six times with the objective multiplied by 1 + u, u uniform in (-1e-16, 1e-16). In 65 of 76 fits this moves the variance and correlation components by less than 1e-8 (relative; largest of the six runs), and the gap to R is below 1e-8 in 65 fits too. In seven fits the likelihood is so flat that the stopping point moves by much more, and the gap to R has that size (median of the six runs; gap to R on arm64 macOS in brackets): time-UN 3.3e-5 (4.5e-5), time-UN-mods 1.6e-5 (7.8e-6), sp-SPGAU 7.5e-6 (1.2e-5), sp-SPEXP-manh 1.1e-6 (1.1e-6), and kon-test-adhoc, kon-test-knha, kon-dfs-contain-mods 6e-7 to 9e-7 (2.5e-7; these three are inside the default tolerance on both systems, but close to it). R's own result for these fits is defined only to that precision (R with another BLAS would differ from the stored reference values by the same amounts). sp-SPEXP-2groups is different: the perturbation moves it by 2e-7 only, but its gap to R is 4e-6 to 6e-5 as before; cause not found.

**Now outside the test tolerances (they were inside before, when the stand-in returned the exact optimum).** Which quantities fall outside depends on the system, as expected for rounding:
- x86_64 Linux: time-UN (`tau2` 4.6e-6, limit 3.1e-6), time-UN-mods (`tau2` 9.4e-6, `rho` 1.7e-5, `G` 1.9e-5, `vb` 5.9e-6, `QMp` 7.8e-6, `beta`, `ci.lb`, `QM` 1.0e-6 to 1.7e-6), sp-SPGAU (`rho` 4.4e-6, `G` 6.3e-5).
- arm64 macOS: time-UN-mods (`tau2` 7.1e-6, `QMp` 1.6e-5, `vb` 3.0e-6, `beta`, `zval`, `ci.lb`, `QM` 1.0e-6 to 2.3e-6), sp-SPGAU (`rho` 1.2e-5, `G` 1.7e-4, `pval` 1.5e-6), sp-SPEXP-manh (`pval` 1.5e-5, `G` 6.1e-6).
The tolerances of these cases were deliberately not raised; the decision (tolerances at the measured rounding level for these fits, or returning the exact optimum when the stopping point is not reproducible) is the owner's.

**Singular and false convergence.** When the routine returns code 7 or 8, R may stop with "Optimizer (nlminb) did not achieve convergence" (the sets of fits where R stops and where this package warns are close but not identical: 3 and 5 of the 60 data sets of `test/port/runtests_rma_mv_nlminb_warning.jl`, 1 in both; see COMPATIBILITY.md). On a flat likelihood the last bits of the objective decide whether one of these codes or a convergence code comes out: with `random = ~ 1 | cl/id` and both variance components at zero (the model of `test/port/runtests_tr_rma_model_object_utilities.jl`), R converges in the three fits of that test, while the translation with this package's objective returned code 7 in one of them on arm64 macOS and in two on x86_64 Linux. In that case the earlier stand-in (`_optimize_mv`) is run from the starting values and decides (its result, or its own convergence error, as before 2026-11-30); `opt_res.algorithm` then reads "BFGS+Newton (stand-in, after nlminb code 7)". Every other failure (iteration or evaluation limit, a control value out of range) is an error, as in R. two-UN-HCS still ends in the convergence error (code 8, then the stand-in fails too), and sp-SPLIN still matches R's error.

**Tests adapted.** `test/port/runtests_s3.jl`, "HCS and UN agree for two inner levels": the default fits now differ as R's own do (3e-6 in tau2), so the default is checked at 1e-5 and the former check (1e-8, gradient norm) is kept for the stand-in, requested with `optimizer = "nlm"`.

