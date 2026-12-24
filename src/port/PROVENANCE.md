# Provenance: slice S1 (effect sizes)

Ported from R metafor 5.3-4 (pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer,
GPL (>= 2) in the original; this port is distributed under GPL-2.0-only (NOTICE). Module name `MetaforPort` is provisional.

## Follows the R structure (statement by statement)

- `escalc.jl`, `_es_binary`, `_es_cont2`, `_es_cor`, `_es_prop`, `_es_rate`, `_es_mean`,
  `_es_change`: one function per block of `escalc.r`. Formulas, the order of the argument checks, the
  `add`/`to`/`drop00` handling, the per-measure `vtype` sets, and the error messages (including R's
  inconsistent ones, e.g. the SMD message listing `'H0'`) are copied from `escalc.r`.
- Final clean-up: `Inf` -> NA (with warning), `NaN` -> NA, negative `vi` -> NA, as at the end of `escalc()`.
- Helpers `_cmicalc`, `_wmean`, `_replmiss`, `_equal_length`, `_all_specified`, `_expand1`: from
  `cmicalc.r`, `.wmean`, `replmiss`, `.equal.length`, `.all.specified`, `.expand1`.
- `transf.jl`: `transf.r` (`rtoz` truncation to [-1, 1]; `iarcsin` clamping).
- `tetrachoric.jl`, `_rtet`: `.rtet()` from `misc.func.hidden.escalc.r`; `_optimize` follows R's
  `Brent_fmin`, `_nelder_mead` follows `nmmin`, `_optimhess` follows `optimhess` (all in R's C sources).

## Adapted (differs from R)

- Interface: `escalc(measure; kwargs...)` takes plain vectors and returns an `Escalc` struct.
  Not implemented: `data`, `slab`, `subset`, `include`, `flip`, `append`, `var.names`, `add.measure`,
  `replace`, `cutoff`, `digits`, the `...` options `onlyo1`/`addyi`/`addvi`, the `di`/`ti`/`pi`/`ri`
  conversion inputs for SMD-type measures, and the `.chkyisize()` warning.
- `add = nothing` is a sentinel meaning "R default" (1/2, or 0 for AS, PHI, ZPHI, RTET, PAS, PFT,
  IRS, IRFT), because R detects an explicit `add` via `match.call()`.
- NA is carried internally as `NaN`; `missing` appears in inputs and results. R's warnings use `@warn`.
- Out-of-domain `log`, `sqrt`, `asin`, `qnorm` return `NaN` (as R does) instead of throwing.
- `.Fcalc()` (R: `gsl::hyperg_2F1`): 2F1 for UCOR. The Gauss series for x = 1 - r^2 up to 0.9 and for ni above 62;
  for x above 0.9 the two connection formulas to 1 - x (Abramowitz and Stegun 15.3.6 and 15.3.11), which need a few
  terms however close x is to 1. `escalc()` hands over r^2 itself, since 1 - r^2 keeps few digits of it for a small r.
  Checked against a 256-bit sum of the series on dat.cohen1981 (2e-14) and against an adaptive quadrature of Euler's
  integral for ni from 5 to 40001 and abs(r) from 1e-7 to 0.9999 (1e-13 for ni up to 22, 3e-12 overall;
  `test/port/runtests_jlfix6.jl`). Before, the series was cut after 2e7 terms, which was off by up to 8e-5 (relative)
  for ni = 5 and abs(r) below 0.0005. R's value from gsl is too large where 1 - r^2 is above about 0.995 and ni is
  even and between 8 and 22, and it is the value at r = 0 for abs(r) below 4.71e-7, which makes R's yi too large by up
  to 3.0e-7 (relative, at ni = 5; below 1e-10 for ni of 6 and more) (COMPATIBILITY.md, `escalc("UCOR")`), so the two
  differ there. Limit that is left: a sample size that is not a whole number and lies
  within 0.002 of an even number, with abs(r) below 0.001, uses the cut series (error at most 2e-8, relative).
- RTET: R uses `mvtnorm::pmvnorm` (exact bivariate normal, error ~1e-15). `_bvn` evaluates the same
  probabilities by Plackett's identity with a composite Gauss-Legendre rule (checked against
  `pmvnorm`, max abs diff 1.3e-15). Because R's optimiser and its finite-difference Hessian work
  at round-off level, `yi` agrees with R to ~6e-11 and `vi` to ~7e-10 (relative), not 1e-10;
  the test uses rtol 1e-8 for this case. Zero-cell tables with a flat likelihood (oracle row 4)
  can differ in whether the Hessian is positive definite (R: `vi = NA`; port: large noise value).
- Dependencies: `Distributions` (Normal, quantile, pdf, cdf) and `SpecialFunctions.loggamma` (reached
  through `Distributions`; declare it directly in the final package). Tests also need `JSON`
  (`test/port/Project.toml`).

## Not yet ported from the S1 block of `escalc.r`

ZTET, MP* (matched pairs), IRR/IRD/IRSD, POMP*, SMCRH/SMCRP/SMCRPH, CLES/AUC*, PCOR family, R2/ZR2 family,
PRZ, MNLN/SDLN/CVLN/SMN, ARAW/AHW/ABT, REH, HR/HD, GEN. These raise an `ArgumentError`
("not implemented in this port yet").

# Provenance: slice S2 (univariate meta-analysis)

Ported from R metafor 5.3-4 (pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL (>= 2) in the original; this port is distributed under GPL-2.0-only (NOTICE).
Files: `rma_uni.jl` (`rma.uni.r`, `misc.func.hidden.rma.ls.r`), `optim_s2.jl` (numerical helpers),
`uni_methods.jl` (`predict.rma.r`, `confint.rma.uni.r`, `anova.rma.r`, `fitstats.rma.r`, `logLik.rma.r`,
`leave1out.rma.uni.r`, `blup.rma.uni.r`, `ranef.rma.uni.r`, `rstandard.rma.uni.r`, `hatvalues.rma.uni.r`,
`influence.rma.uni.r`, `weights.rma.uni.r`), `rma_mh_peto.jl` (`rma.mh.r`, `rma.peto.r`).
Test: `test/port/runtests_s2.jl` against `planning/p5/oracle-s2.json` (R 5.3-4 output): 605 checks, 0 fail.

## Follows the R structure (statement by statement)

- `rma_uni`: argument checks and their messages, NA removal (`k` is the number after removal, `k_f` before; the
  warning text is R's), the `vi <= 0` handling, redundant-predictor detection (`lm(yi ~ 0 + X)`, rank rule of
  LINPACK `dqrdc2`, tol 1e-7), intercept detection/moving, `btt`, the default `control` list (`threshold`=1e-5,
  `maxiter`=100, `tol`=eps^0.25, `tau2.max` = max(100, 10 mad(yi)^2), `stepadj`, ...), every heterogeneity
  estimator (HS, HSk, HE/CO/VC, DL, DLIT, GENQ, SJ, SJIT, PM/MP, PMM, ML, REML, EB), the Fisher scoring loop incl.
  step halving at `tau2.min`, the `ll0 - ll > tol` local-maximum check and R's `se.tau2` formulas; weighted /
  unweighted / custom-`weights` estimation, Knapp-Hartung (`knha`, `adhoc`), `t` test, QM/QE/I2/H2/vt, fit
  statistics (full REML likelihood), pseudo R^2 (`r2def = "1"`: refit of the intercept-only model; FE: weighted
  adjusted R^2 of `lm`).
- `PM`/`PMM` and the Q-profile CI of `confint` use `_zeroin2`, a line-by-line port of R's `R_zeroin2` (Brent) with
  `uniroot`'s defaults (`tol = eps^0.25`). This matters: with that tolerance R's PM estimate and CI limits are
  accurate only to ~1e-4 by design, so they are reproduced only by running the identical iteration.
- `_invcalc` (`.invcalc`, QR of `sqrt(W) X`), `_QE_func` (`.QE.func`), `.set.btt`, `.make.unique`, `.chkpd`.
- `_numderiv_hessian`: `numDeriv::genD` / `hessian` (Richardson, `d = 0.1`, `eps = 1e-4`, `v = 2`, `r = 8` as
  metafor sets for location-scale models).
- Methods follow R's formulas: `predict` (CI with `qt`/`qnorm`, PI with `vpred + tau2`, `newmods` handling incl.
  the single-moderator case and intercept insertion), `confint` (Q-profile branch incl. the `tau2.min/max`
  sign logic), `anova` (Wald `btt`/`X`, LRT with parameter-count swap, `refit`, pseudo R^2), `fitstats`, `logLik`,
  `leave1out` and `influence` (each deleted model refitted with the original `control`), `blup`/`ranef`,
  `rstandard` (marginal and conditional), `rstudent`, `cooks_distance`, `hatvalues`, `weights`.
- `rma_mh` (OR, RR, RD incl. CO, MH, Breslow-Day, Tarone) and `rma_peto`: formulas, `add`/`to`/`drop00` pairs
  (1st element for `escalc`, 2nd for the method) and table-NA handling from `rma.mh.r` / `rma.peto.r`.

## Adapted (differs from R)

- Interface: `rma_uni(yi, vi; ...)` takes plain vectors (or an `Escalc`) and returns `RmaUni` / `RmaLs`
  structs. `rma` is the same function (`const rma = rma_uni`). Arguments are Julia keywords with R's names
  (`.` -> `_` in `control` keys, both accepted). `data=` is a `NamedTuple`/`Dict` of columns used only for
  formulas. No `slab`/`subset` partial matching, no `...` options other than `knha`, `dfs`, `skipr2`, `i2def`,
  `r2def="1"`, `link="log"`.
- `mods` is a vector, matrix, `NamedTuple` of numeric columns, or a minimal formula string: variable names with
  `+`, `~ 1`, `0`/`-1`, numeric columns, treatment-coded categoricals (levels sorted alphabetically, first =
  reference; the first factor gets full dummy coding when the intercept is removed), `Bool` columns as `<var>TRUE`.
  Interactions, `poly()`, `I()`, `.`, `-term` raise `NotImplementedInPort`. Unnamed matrix columns are named
  `X1`, `X2`, ... (R: blank).
- Result fields: vectors use `NaN` for NA (`beta`, `se`, `pval`, ...); scalar statistics (`QE`, `QEp`, `I2`,
  `H2`, `QM`, `QMp`, `se_tau2`, `dfs`) use `missing`; `R2` is `nothing` (R: `NULL`) for intercept-only models.
  `fit_stats` is `(ML = [ll, dev, AIC, BIC, AICc], REML = [...])`. `RmaLs` wraps an `RmaUni` (`.uni`) and forwards
  its fields; `tau2`, `I2`, `H2` are vectors there.
- The generic functions `predict`, `confint`, `anova`, `fitstats`, `logLik`, `leave1out`, `blup`, `ranef`,
  `rstandard`, `rstudent`, `hatvalues`, `cooks_distance`, `influence`, `weights` belong to this module (they do
  not extend StatsBase); only `na.omit`-style output (`na_action = :omit`, or `:exclude` for full length).
- `confint` returns a `Confint` struct (`random` is the 4 x 3 matrix tau^2, tau, I^2, H^2 by estimate, ci_lb,
  ci_ub); `anova` returns `AnovaWald` / `AnovaLRT`; `predict`, `blup`, `ranef`, `rstandard`, `rstudent`,
  `leave1out`, `influence` return `NamedTuple`s.
- **Location-scale optimiser (changed 2026-11-30).** R maximises the (REML/ML) likelihood with `nlminb()` (PORT
  library, numerical gradient). `nlminb` is now R's own algorithm: `src/port/nlminb_drmnf.jl` is a line-by-line
  translation of the PORT routine DRMNF and of the nlminb call loop (see the section "nlminb" at the end of this
  file), called through `_nlminb_fit` with the optimizer controls and followed by R's convergence check. alpha is
  optimised over all q coefficients, as in R (a fixed coefficient stays in the parameter vector). alpha, beta, tau2
  and the log-likelihood agree with R to 1e-8 or better. The BFGS stand-in with Newton polishing (`_minimize_bfgs`)
  is kept for the other optimizers, which are not translated. The Hessian is evaluated, as in R, with numDeriv's
  Richardson scheme at the rescaled estimates, but its round-off differs from R's (changing the order of floating
  point operations alone moves `se.alpha` by ~2e-5 relative), so Hessian-based quantities cannot be reproduced to
  better than ~1e-4.

### Tolerance exceptions (all in `test/port/runtests_s2.jl`, `TOL`)

Everything else (all non-location-scale cases, `predict`, `confint`, `anova`, `fitstats`, `leave1out`, `blup`,
`ranef`, `rstandard`, `rstudent`, `hatvalues`, `cooks_distance`, `rma_mh`, `rma_peto`) is compared at rtol 1e-8
(p-values with atol 0, others atol 1e-10); the largest measured relative gap over those 589 checks is 1.8e-13.

| case / quantity | tolerance (rtol) | measured gap |
|---|---|---|
| ls-ablat `beta` | 5e-8 | 1.07e-8 |
| ls-ablat `alpha` | 2e-5 | 5.3e-6 |
| ls-ablat `se` | 5e-7 | 5.5e-8 |
| ls-ablat `QM` | 5e-7 | 7.5e-8 |
| ls-ablat `se.alpha`, `zval.alpha`, `pval.alpha` | 5e-4 | 1.3e-4, 1.25e-4, 1.2e-4 |
| ls-ablat `QS` | 1e-3 | 2.5e-4 |

Evaluated at R's own `alpha` (`_alpha_at`, an internal validation keyword), `beta`, `se`, `QE`, `QM`, `ll` agree
to < 1e-14 and `se.alpha` to 7e-5 (the round-off limit above), which shows that the entire machinery downstream
of the optimiser is exact.

## Not ported (raise `NotImplementedInPort` or `ArgumentError`)

`method = "GENQM"` (needs `CompQuadForm::farebrother`); `optbeta`, `randhet`, fixed `alpha`, `link = "identity"`
(constrained optimisers) and `tau2 = Inf`; `r2def` other than `"1"`; `confint` types other than `"qp"`;
`predict` for `RmaLs`, `tau2.levels`, `hetvar`, `prob`, `targs`, `pi.type = "riley"/"t"`; `rma_mh` for IRR/IRD
(needs the person-time `escalc`, outside S1); `data`/`subset`/`slab`-by-name inputs of `rma.mh`/`rma.peto`;
`robust`, `permutest`, `profile`, `trimfill`, `cumul`, `dfbetas` printing, plotting.

## Surprises in the R source / oracle

- `uniroot()` is called with `tol = .Machine$double.eps^0.25` for PM, PMM and the Q-profile CI, so those
  results are only ~1e-4-accurate and depend on Brent's iteration path (hence the exact `zeroin` port). The
  `control$threshold` of the oracle (1e-12) affects only the Fisher scoring / DLIT / SJIT loops.
- `confint.rma.uni` profiles the *uncentred* `yi`, `rma.uni` the mean-centred `yi` (`ymci`), with identical
  results up to round-off.
- `length(x$tau2 == 1L)` in `predict`/`confint`/`leave1out` (misplaced parenthesis, always evaluates the same way
  for scalars) is harmless but obviously intended as `length(x$tau2) == 1L`.
- `make-s2.R` reads `f$CMH` from `rma.mh()` results, but the field is `CO`; the oracle therefore has `CMH = {}` and
  does not check `CO`/`COp` (the Cochran-Mantel-Haenszel statistic); the port computes them from R's formula
  unverified. `MH` is stored only for OR (`NULL` for RR/RD), as in R.
- `numDeriv::hessian` fills the lower triangle in `genD`'s row order; only the 2 x 2 case occurs in the oracle,
  and the port assigns each pair `(i, j)` explicitly.
- The test needs the BCG 2 x 2 counts for `rma_mh`/`rma_peto` (the oracle stores only `yi`, `vi`, `ablat`,
  `alloc`); they are `dat.bcg` typed in from memory and verified by reproducing the oracle `yi`/`vi` to 5e-15.

# Provenance: slice S3 (dependent effects: vcalc, rma_mv, robust)

Ported from R metafor 5.3-4 (pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL (>= 2) in the original; this port is distributed under GPL-2.0-only (NOTICE):
`vcalc.r`; `rma.mv.r`; `misc.func.hidden.rma.mv.r` (`.process.G.aftersub/afterrmna`, `.con.E`,
`.con.vcov.UN[.chol]`, `.ll.rma.mv`, `.ddf.calc`); `robust.r`, `robust.rma.mv.r`; the `rma.mv` branches of
`predict.rma.r` and `logLik.rma.r` (`logLik` is the S2 method, which reads `fit_stats`).
Files: `vcalc.jl`, `rma_mv.jl`, `robust.jl`, `optim_mv.jl`; test `test/port/runtests_s3.jl`.

## Test data

`test/port/data/dat.konstantopoulos2011.csv`, `dat.berkey1998.csv`, `dat.assink2016.csv`: exported once from R
(`write.csv(dat.xxx, ...)`) from the R package `metadat` 1.7-2 (GPL >= 2), which ships these datasets. The oracle
JSON contains no raw data. 15 significant digits are kept by `write.csv`; the oracle `V` (rvars) and
`V.diag`/`V.sum` of `vcalc` are reproduced to 1e-10 relative, which also confirms the data are exact.

## Follows the R structure

- `vcalc`: the double loop over the lower triangle (including the diagonal, as R does) with R's `ifelse` formula
  for `rho`, `phi`, `grp1/grp2`, `time1/time2`, `w1/w2`; `V = S R S` evaluated as `(s_i R_ij) s_j`; the
  `rvars` branch assembles the blocks with `bldiag()` in order of first appearance of the clusters (so rows must
  be sorted by cluster, as in R); the `checkpd` warning.
- `rma_mv`: factor construction for `~ 1 | a/b` (one interaction factor per prefix, `lex.order`), Z/D matrices,
  `G` for CS/HCS/UN/ID/DIAG, `.con.E`, the starting values (`total`, divided by
  `sigma2s + tau2s + gamma2s` where an absent component counts 1, rho.init 0.5, Cholesky of the initial `G`
  for UN), the transformations (log for variances, atanh for correlations, Cholesky factor for UN), the
  `eps*10 -> 0` rule, `-1/2 log|M| - ...` ML and (full) REML likelihoods, `QE` from the GLS fit of V, `QM`,
  `.ddf.calc` (`"residual"`, `"contain"`, numeric), `fit.stats` including `parms` (only estimated components),
  `dev` relative to the saturated model, `BIC.REML` with `k - p`.
- `robust`: bread/meat in the cluster-sorted order, `n/(n-p)` (CR1) and the Stata adjustments, `t` tests with
  `n - p` df, `is0` check. Output replaces the same fields as R (`test = "t"`, `dfs`, `ddf`, `s2w = 1`, ...).
- `predict`: the `newmods`/`intercept`/`tau2.levels` logic and the prediction-interval variance
  (`vpred + sum(sigma2) + tau2`).

## Adapted (differs from R)

- Interface: vectors/matrices/`NamedTuple` data instead of formulas with `model.frame`; `random` is a formula
  string (or vector of strings) with plain variable names, `mods` a numeric matrix or the S2 formula parser
  (`"~ outcome - 1"` works). `struct` is a Julia keyword, so the argument is `struct_`. `vcalc` returns a dense
  `Matrix{Float64}`. `robust(x, cluster)` takes the cluster vector (R: column name evaluated in `x$data`).
- **Optimiser (changed 2026-11-30).** R uses `nlminb()` (PORT library) on the transformed parameters. The default
  optimizer is now R's own algorithm (`src/port/nlminb_drmnf.jl`, the PORT routine DRMNF, called through
  `_nlminb_fit` with the optimizer controls `rel.tol`, `iter.max`, `eval.max`, ...), run on R's full parameter vector
  from R's starting values, so a fit stops where R stops (variance components within 1e-9 of R in most cases).
  When PORT returns singular (7) or false (8) convergence, the earlier stand-in (BFGS with a five-point
  finite-difference gradient and Newton polishing, `_optimize_mv`) decides instead of R's error, because on a flat
  likelihood (a variance component at zero) the last bits of the objective decide which code comes out; details and
  measurements in `PROVENANCE-rma-mv.md`. The stand-in also serves the optimizers that are not translated. The test
  "log-likelihood at R's variance components" (R's estimates passed as fixed values; log-likelihood, deviance, GLS
  `beta`, `vb` and `QM` compared) still separates the objective from the optimizer.
- Not ported (raise `NotImplementedInPort`): `W`, `R`/`Rscale`, `sparse`, `subset`, a second `~ inner | outer`
  term (`gamma2`, `phi`), structures AR/HAR/CAR/SP*/GEN/GDIAG/PHY*, `optbeta`, `cvvc`, `vccon`, `dist`;
  inner-factor levels lost to NAs, UN/HCS with a level occurring in a single outer group or never together
  (R fixes those components to 0), UN with some but not all components fixed; `vcalc(sparse = TRUE)`, `nearpd`,
  matrix/list `rho`; `robust(clubSandwich = TRUE)` (CR2): no `clubSandwich`, and the oracle has no CR2 case;
  `predict` with `hetvar`, `prob`, `transf`, `pi.type = "riley"/"t"`; `blup`, `ranef`, `influence` etc. for `rma.mv`.

## Results (429 tests: 429 pass, 0 fail, 0 broken)

Every quantity of every oracle case (k, p, beta, se, zval, pval, ci.lb, ci.ub, sigma2, tau2, rho, gamma2, phi,
QE, QEp, QM, QMp, dfs, test, s.nlevels, logLik, fit.stats ML/REML, vb, struct), the `vcalc` matrices (rtol 1e-10),
`predict` (intercept-only and `newmods`) and `robust` (classical sandwich, `adjust = TRUE/FALSE`) is compared at
rtol 1e-6 / atol 1e-8 (p-values purely relative). Largest gap among the checks at that default: 8.5e-7
(kon-mods-year `sigma2`; R's own convergence error, port log-likelihood higher by 3e-11). Exceptions
(all berkey, all caused by R's flat-likelihood stopping point; tolerance about twice the measured gap):

| case / quantity | tolerance (rtol) | measured gap |
|---|---|---|
| berkey-UN `pval` | 5e-6 | 2.6e-6 |
| berkey-UN `fit.ML` (ML likelihood at R's REML estimates) | 5e-6 | 2.2e-6 |
| berkey-UN-ML `QMp` (~1e-34) | 1e-5 | 4.6e-6 |
| berkey-HCS `se`, `zval`, `ci.ub` | 5e-6, 4e-6, 2.5e-6 | 2.0e-6, 1.9e-6, 1.05e-6 |
| berkey-HCS `pval`, `QMp` | 1.5e-4, 6e-5 | 6.9e-5, 2.6e-5 |
| berkey-HCS `tau2`, `vb`, `fit.ML` | 1.2e-5, 8e-6, 8e-6 | 5.7e-6, 4.1e-6, 4.0e-6 |

## Surprises in the R source / oracle

- `rma.mv()` has no field `g.nlevels.k` (the oracle's `g.nlevels.k` is therefore `{}` for all cases); the field is
  `g.levels.k` (k per inner level). The port stores `g_levels_k` and answers `x.g_nlevels_k` as an alias.
- `s.nlevels` is `NULL` (not `0`) and `sigma2`, `tau2`, `rho`, `gamma2`, `phi` are `0` when a component is absent;
  in the starting values an absent component still counts as 1 in `sigma2s + tau2s + gamma2s`.
- `vcalc()` `rvars` builds `R` with `bldiag()` in order of the clusters, not by row index: with rows not sorted
  by cluster the result silently has the wrong row order. The port copies this (documented in the docstring).
- `vcalc()` loops `j in 1:i` (including `j == i`), recomputing the diagonal from the formula (equal to 1 up to
  round-off); `rho` is ignored (not even checked) when only `time1` is given.
- `robust.rma.mv` takes `cluster` through `.getx(..., data = x$data)`; with `dfs <- n - p` printed as `ddf`.
  In the oracle the robust model keeps the REML `logLik`/`fit.stats` of the original fit.
- `dfs` of an `rma.mv` object is the argument as given (`"residual"`/`"contain"`), so the oracle's `as.numeric(dfs)`
  is `NA` unless the model went through `robust()` (then `n - p`).
- In `make-s3.R`, `predict(f3)` for an intercept-only model returns a single value, so the oracle's `pred[1:5]`
  is `[value, null, null, null, null]`.

## nlminb (PORT routine DRMNF), added 2026-11-30

`src/port/nlminb_drmnf.jl` (submodule `NlminbDrmnf`) is R's `nlminb()` without bounds, gradient or Hessian, which
is the only form metafor 5.3-4 uses.

- **Source and credit.** Translated line by line from the Fortran of the PORT library by David M. Gay (AT&T Bell
  Laboratories, distributed through netlib) as shipped in R 4.6.0 (`src/library/stats/src/portsrc.f`): DRMNF, DRMNG,
  DA7SST, DPARCK, DS7GRD, DD7DOG, DL7UPD, DW7ZBF, DV7DFL, DL7TVM, DL7ITV, DL7IVM, DL7VML, DRLDST, DV7VMP. The C glue
  is from `src/library/stats/src/port.c` (R Core Team): `Rf_divset`, the call loop, the trace output, DV7SCP,
  DV7CPY, DV2AXY, and DD7TPR and DV2NRM, which R maps to the BLAS routines `ddot` and `dnrm2` (written here in the
  operation order of the reference BLAS, LAPACK 3.12). The R interface `nlminb()` (control list, partial name
  matching, messages) is by Douglas Bates and Deepayan Sarkar (`src/library/stats/R/nlminb.R`). Reference: Gay, D. M.
  (1990), Usage summary for selected optimization routines, Computing Science Technical Report 153, AT&T Bell
  Laboratories.
- **Licence of the original PORT code: UNRESOLVED.** `portsrc.f` has no licence header; the netlib PORT readme calls
  these routines "publicly available" without stating redistribution terms. The package owner approved crediting
  David M. Gay on 2026-11-30. The licence question is still open (see `NOTICE`).
- **What follows the source statement by statement.** Everything: the goto structure is kept with labels of the same
  number, the reverse communication is kept, subscripts are those of the Fortran. Not translated: the bounded drivers
  (DRMNFB, DRMNGB), the drivers with a supplied gradient or Hessian as entry points (DRMNG itself is translated, DRMNF
  calls it), and DRMNH.
- **Floating point.** The compiled R code on arm64 fuses `a*b + c`; Julia's `fma` is placed exactly where the
  disassembly of `stats.so` shows a fused instruction (three places in DS7GRD, and in DD7DOG, DL7UPD, DW7ZBF, DL7TVM,
  DL7ITV, DL7VML, DV2AXY, `ddot`, `dnrm2`). `DMAX1` is the instruction `fmaxnm` (a NaN operand is ignored). `pow` is
  the function of the system math library. No other expression is contracted.
- **Test.** `test/port/runtests_nlminb_drmnf.jl`: 44 named cases and 2,300 seeded random objectives; par and
  objective as bit patterns, convergence code, iteration and evaluation counts, message, NaN count. Expected values:
  `test/port/oracle_nlminb_drmnf/expected.json`, produced by `make_expected.py` there from a Python translation of the
  same Fortran and checked case by case against real R 4.6.0 `nlminb()` (arm64, reference BLAS). Result: 2344 of 2344
  identical on arm64 macOS; on x86_64 Linux (glibc) 2279 identical, and all 65 that differ are in the four families
  whose objective calls `exp` or `log` (the system math library rounds some values differently there).
- **Limit of agreement with R on metafor fits.** nlminb here is R's algorithm bit for bit, but the objective is
  not R's bit for bit (R evaluates it with its BLAS, vecLib on the machine that made the reference values). A
  relative change of 1e-16 in the objective moves the stopping point by 1e-10 to 3e-8 in most fits and by 1e-6 to
  4e-5 in fits with a flat likelihood (measured, see `PROVENANCE-rma-uni.md` and `PROVENANCE-rma-mv.md`).

