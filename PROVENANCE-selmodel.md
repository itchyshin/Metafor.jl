# PROVENANCE: group "selmodel" (selmodel, permutest, profile.rma.ls, profile.rma.uni.selmodel)

Source: R metafor 5.3-4, pinned commit 0031b3e (selmodel.rma.uni.r, misc.func.hidden.selmodel.r, permutest.rma.uni.r,
permutest.rma.ls.r, misc.func.hidden.permutest.r, profile.rma.ls.r, profile.rma.uni.selmodel.r,
misc.func.hidden.profile.r) and R's src/appl/optim.c (vmmin), src/main/RNG.c and random.c (Mersenne-Twister,
set.seed, R_unif_index). GPL-2.0-or-later. The same file is at the root of both worktrees.

Oracles (real R, metafor 5.3.4 asserted): make-w4-selmodel.R (212 cases), make-w4-permutest.R (72 cases
plus R RNG streams), make-w4-profile-ls-sel.R (33 cases). Data: dat.bcg (escalc RR, ni kept), dat.hackshaw1998.

## Changes to the pilot code (each change is marked "W4" in the code)
_selmodel.py / selmodel.jl:
1. type matched as R does (grep anywhere in the type names, first hit), alternative and prec by match.arg (partial:
   prec="sqrtni" is "sqrtninv"), R's wording for every error ('arg' should be one of ..., delta / delta.min / delta.max /
   delta.init bound checks with > / >= / < / <= and R number format, tau2.init (3 checks), beta.init, k_subset, pval
   argument checks against k.all), R's .chkdots warning text, htransf with decreasing=TRUE is an error.
2. delta.min, delta.max, delta.init get R's length / NA / bound checks (the pilot had none).
3. ptable labels as in R (as.character of the bounds, left side padded).
4. optim BFGS (vmmin) loops written in R's order (lower-triangle B, R's sums) so the floating-point path is R's.
5. LRT for tau2: R does not check the optimiser's convergence code there (pilot did). R quirk reproduced: at that
   point R has already put back the unscaled moderators (X <- Xsave), so the tau2 = 0 fit uses unscaled X with
   starting values on the rescaled scale (changes LRT.tau2 for models with moderators, e.g. hack_mods/stepfun).
6. Python only: R's integrate() stops on any QUADPACK error code; this package now raises "Could not integrate over
   density in study i." too (Julia already did); exp() overflow gives Inf as in R (math.exp raised); numpy
   floating-point warnings are silenced (they are not R warnings).
7. Julia only: steps-length check for halfnorm/negexp/... types used length 1 instead of R's 2 (steps=0.05 failed);
   prec="ninv"/"sqrtninv" now work given ni= (the Julia RmaUni has no ni); R's `...` extra arguments warn.
8. Result keeps what profile() needs (Python: scaleprec, defmap, mapfun, mapinvfun; Julia: uni, tau2_fix, betaspec,
   prec, scaleprec, control, defmap, ni).
_permutest.py / permutest.jl:
9. The random version uses a translation of R's generator (r_rng.py / r_rng.jl: set.seed scrambling, MT19937,
   unif_rand fixup, R_unif_index rejection sampling, sample()); seed= reproduces R; as in R a seed is first drawn
   from the running stream (as.integer(runif(1)*2e9)), and permci's inner calls draw from it without a seed.
   A numpy Generator / Julia AbstractRNG passed as rng keeps the old non-R draws (pilot S7 tests use it).
10. Random meta-regression permutations use R's sorted X (do.call(order, X)) before X[sample(k),].
11. match.arg for alternative / p2defn / stat with R's message; .chkdots warning; Julia exact permutations are now
    in R's order (sorted rows), so zval.perm rows match R; Julia warning numbers in R format ("95%", not "95.0%").
New files: w4_selmodel.py (ni= adapter), r_rng.*, permutest_ls.* (permutest.rma.ls), profile_ls.*,
profile_sel.* (Julia: submodules using ..Metafor).

## R quirks reproduced
* permutest.rma.ls with p2defn="px2", stat="test": R reads x$zval.alpha.[j] (typo, NULL), so pval.alpha is NaN.
* permutest.rma.ls with a one-column scale matrix (or one-column X without intercept): R's sorting step drops the
  matrix to a vector and the permutation fails with "incorrect number of dimensions"; the Python and Julia versions raise the same error.
* att=2 on a one-column Z gives R's "... specified via 'btt'." message (R uses .set.btt for att).
* selmodel tau2 LRT with unscaled X (item 5). profile.rma.uni.selmodel refits on the selection-model object
  itself, so beta.init / tau2.init are the selection-model estimates (the Python and Julia versions do the same).

## Tolerances (default rtol 1e-10, atol 1e-12; overrides are MEASURED, rule: next power of ten above 2x the gap)
selmodel: the log-likelihood at R's own estimates equals R's (176 fitted cases, largest gap 1.8e-14 relative; no
override). Fitted values: R and both versions run the same BFGS path, but last-bit differences in the likelihood
(QUADPACK sums, pnorm/dnorm implementations) move the final iterate, and numDeriv's Richardson Hessian (r=6)
amplifies them. Per-quantity overrides in selmodel-tol.json (written by selmodel-calibrate.py):
see the table filled in by the final run below. Per-case overrides (selmodel-case-tol.json) cover
two groups: (a) ill-conditioned Hessians (delta estimate near 0 or at a bound, e.g. hack/negexp/less, where R
warns; Hessian-derived quantities differ up to 100%: R's own values are numerical noise there), (b) cases whose
optimum differs from R's (relative ll gap > 1e-10).
permutest: p-values and exact counts at the default tolerance. rma.uni refit statistics UNI_TOL 1e-9 (measured
5.5e-10); rma.ls model quantities 1e-5 (measured 4.8e-7) and per-permutation refits 1e-2 (measured 1.2e-3): both
come from the rma.ls optimiser, not from permutest. RNG streams: exact (JSON keeps 15 digits, so rtol 1e-14).
profile: ls (1e-4; measured 3.1e-5 from the rma.ls fit moving the automatic grid), REML ls 1e-2 (se.alpha gap
8.9e-4), selmodel 1e-5 for ll/beta/grid and 1e-3 for CI bounds (Hessian noise, measured 1.0e-4), S_fe 1e-2
(ill-conditioned se.delta, 1.5e-3). A core check profiles at R's own grid (separates the grid gap).

## Final measured gaps and per-case list (selmodel; selmodel-calibration.txt, max over both versions)
```
per-quantity overrides (all cases):
  LRT          rtol 1e-07 atol 1e-12   measured rel 5.56e-09 abs 0.00e+00
  LRT.tau2     rtol 1e-05 atol 1e-12   measured rel 1.17e-06 abs 0.00e+00
  LRTp         rtol 1e-09 atol 1e-12   measured rel 8.82e-11 abs 0.00e+00
  LRTp.tau2    rtol 1e-08 atol 1e-12   measured rel 1.40e-09 abs 7.61e-19
  QM           rtol 1e-05 atol 1e-12   measured rel 3.02e-07 abs 0.00e+00
  QMp          rtol 1e-05 atol 1e-12   measured rel 3.10e-07 abs 2.12e-30
  beta         rtol 1e-07 atol 1e-12   measured rel 4.24e-08 abs 0.00e+00
  ci.lb        rtol 1e-05 atol 1e-12   measured rel 8.06e-07 abs 0.00e+00
  ci.lb.delta  rtol 1e-05 atol 1e-12   measured rel 2.26e-06 abs 0.00e+00
  ci.lb.tau2   rtol 1e-05 atol 1e-12   measured rel 9.66e-09 abs 0.00e+00
  ci.ub        rtol 1e-05 atol 1e-12   measured rel 3.20e-07 abs 0.00e+00
  ci.ub.delta  rtol 1e-05 atol 1e-12   measured rel 7.25e-08 abs 0.00e+00
  ci.ub.tau2   rtol 1e-05 atol 1e-12   measured rel 2.48e-08 abs 0.00e+00
  delta        rtol 1e-06 atol 1e-12   measured rel 1.37e-07 abs 0.00e+00
  hessian      rtol 1e-05 atol 1e-12   measured rel 1.04e-06 abs 0.00e+00
  pval         rtol 1e-05 atol 1e-12   measured rel 3.10e-07 abs 2.12e-30
  pval.delta   rtol 1e-05 atol 1e-12   measured rel 4.79e-07 abs 4.68e-24
  se           rtol 1e-05 atol 1e-12   measured rel 1.51e-07 abs 0.00e+00
  se.delta     rtol 1e-05 atol 1e-12   measured rel 1.21e-07 abs 0.00e+00
  se.tau2      rtol 1e-05 atol 1e-12   measured rel 3.95e-08 abs 0.00e+00
  tau2         rtol 1e-07 atol 1e-12   measured rel 1.69e-08 abs 0.00e+00
  vb           rtol 1e-05 atol 1e-12   measured rel 3.02e-07 abs 0.00e+00
  vd           rtol 1e-05 atol 1e-12   measured rel 2.42e-07 abs 0.00e+00
  zval         rtol 1e-05 atol 1e-12   measured rel 1.51e-07 abs 0.00e+00
  zval.delta   rtol 1e-05 atol 1e-12   measured rel 1.21e-07 abs 0.00e+00
per-case overrides (19 cases; * = optimum differs from R):
   bcg/power2/less                          2 quantities, largest hessian rtol 1e-02
   bcg_EE/halfnorm/less                     12 quantities, largest se.delta rtol 1e-01
   bcg_FE/halfnorm/less                     12 quantities, largest se.delta rtol 1e-01
   bcg_mods/halfnorm/beta-fixed             4 quantities, largest se.delta rtol 1e-04
   bcg_mods2/halfnorm/less                  14 quantities, largest pval rtol 1e-02
   bcg_t2fix/halfnorm/less                  13 quantities, largest pval rtol 1e+00
   hack/halfnorm/less                       15 quantities, largest pval rtol 1e+00
   hack/halfnorm1/less                      15 quantities, largest pval rtol 1e+00
  *hack/halfnorm2/two.sided                 11 quantities, largest vd rtol 1e-02
   hack/logistic/less                       12 quantities, largest pval rtol 1e+00
   hack/logistic1/less                      12 quantities, largest pval rtol 1e+00
  *hack/logistic2/two.sided                 9 quantities, largest se.delta rtol 1e-03
   hack/negexp/less                         17 quantities, largest pval rtol 1e+01
   hack/negexp1/less                        17 quantities, largest pval rtol 1e+01
   hack/negexp2/subset                      6 quantities, largest se.delta rtol 1e-03
   hack/negexp2/two.sided                   4 quantities, largest vd rtol 1e-03
  *hack/power2/less                         7 quantities, largest delta rtol 1e-03
   hack/stepfun/decreasing                  1 quantities, largest pval.delta rtol 1e-04
  *hack_mods/truncest                       4 quantities, largest tau2 rtol 1e-06
```
Cases marked * have an optimum that differs from R's (relative ll gap 2e-10 to 2.3e-8; Julia ll higher in
power2/less, halfnorm2/two.sided, logistic2/two.sided, lower in hack_mods/truncest). The others are
ill-conditioned Hessians (delta at or near 0; the parameters themselves match at the bulk tolerance).
The earlier case hack/halfnorm/delta.max=Inf was an oracle input bug (jsonlite wrote Inf in args as null);
fixed in make-w4-selmodel.R, it now matches at the bulk tolerance.

## Known mismatches (not fixed here; owned by the rma group)
* permutest.rma.ls LSA6 (4 cases): refits of rma.ls fail at different permutations (location: R 16/360 fail,
  Python 1, Julia 0; scale: R 99/720, Python 131, Julia 251), so permutation p-value counts differ.
* profile.rma.ls: Python rma.ls returns se.alpha NaN when another alpha is fixed (LS_fix); one refit at alpha
  516.7 fails in both versions but not in R (LS_mods); Julia rma.ls refits at extreme fixed alpha reach a worse
  optimum (ll -70.2 vs R -22.5; LS_ML, LS_REML, LS_mods; 4 more Julia-only failures).
* Licence: `solnp.jl` translates Rsolnp (GPL-2 only) and is tagged GPL-2.0-only (decision of 2026-12-02, see NOTICE).
* Not available: the selmodel optimizers nloptr, alabama and constrOptim.nl. `type="stepcon"` and `optimizer="solnp"` are fitted since JLFIX15 (Rsolnp translation, `solnp.jl`); see COMPATIBILITY.md for the accuracy limits.
* 2026-11-30: `optimizer = "nlminb"` is R's own algorithm (the PORT routine DRMNF, `src/port/nlminb_drmnf.jl`, with the
  optimizer controls passed as in R); the case `hack/halfnorm/nlminb` passes at the suite default tolerance. rma.ls refits in
  permutest and profile use it too: the profile cases LS_mods and LS_fix pass now (33 of 33). permutest LSA6 (4 cases) still
  differs: with k = 6 the refits that do not converge are R 99 of 720 (scale part) and 104 here, 40 of them the same; a
  relative change of 1e-16 in the objective changes which refits fail (100 of 720 differ between two such runs), so R's set of
  failing permutations cannot be reproduced. The permutation p-values are 0.808 and 0.100 (location) against R's 0.805 and
  0.102; before they were 0.789 and 0.097.
