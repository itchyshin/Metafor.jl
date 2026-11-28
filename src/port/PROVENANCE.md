# Provenance: slice S1 (effect sizes)

Ported from R metafor 5.3-4 (pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer,
GPL-2.0-or-later. Module name `MetaforPort` is provisional.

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
- `.Fcalc()` (R: `gsl::hyperg_2F1`): direct power series of 2F1 for UCOR, up to 2e7 terms; slow
  only when 1 - r^2 is close to 1 and ni is tiny.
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

Ported from R metafor 5.3-4 (pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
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
- **Location-scale optimiser.** R maximises the (REML/ML) likelihood with `nlminb()` (PORT library, numerical
  gradient, `rel.tol` 1e-10). PORT is not ported. The port runs BFGS with the analytic gradient plus Newton
  polishing (`_minimize_bfgs`) and therefore reaches the exact optimum, whereas R's estimate sits ~5e-6
  (relative) away along a flat direction (log-likelihoods agree to 1.4e-14; the port's is higher by that
  amount). The Hessian is evaluated, as in R, with numDeriv's Richardson scheme at the rescaled estimates, but
  its round-off differs from R's (changing the order of floating point operations alone moves `se.alpha` by
  ~2e-5 relative), so Hessian-based quantities cannot be reproduced to better than ~1e-4.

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

Ported from R metafor 5.3-4 (pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later:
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
- **Optimiser.** R uses `nlminb()` (PORT library) on the transformed parameters with `rel.tol = 1e-10` (the oracle
  setting). This is not ported. `optim_mv.jl` minimises the identical objective with R's starting values by BFGS
  with a five-point finite-difference gradient (S2's `_minimize_bfgs`, which adds Newton polishing), reaching
  gradient sup-norm < 1e-9 (most fits ~1e-11). Differences to R therefore have two possible sources:
  (a) the objective, which is excluded by the test "log-likelihood at R's variance components": R's estimates are
  passed as fixed values and the log-likelihood, deviance, GLS `beta`, `vb` and `QM` are compared
  (log-likelihood agreement <= 1.6e-14 absolute in all 8 fitted cases; `beta`/`vb`/`QM` to 1e-8);
  (b) nlminb stopping early: the log-likelihood of this port is >= R's in every case (higher by up to 3e-11,
  berkey-HCS; kon-ML is lower by 1.2e-14, round-off), and the two-level UN and HCS fits of the same data agree
  to 1e-10 here but differ by 3e-6 in R, so the gaps below are R's, not the port's.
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
