# Provenance: slices S4 (forest, funnel) and S7 (permutest, selmodel)

Julia port of R `metafor` 5.3-4 (pinned commit `0031b3e`, GPL (>= 2) in the original; this port is distributed under GPL-2.0-only (NOTICE), Copyright (C) Wolfgang Viechtbauer).
Files: `forest.jl`, `funnel.jl`, `plot_utils.jl` (S4); `permutest.jl`, `selmodel.jl`, `quadpack_qagi.jl` (S7).
Tests: `test/port/runtests_s4.jl`, `test/port/runtests_s7.jl`. Oracle: `planning/p5/oracle-s4s7.json`
(`make-s4s7.R`). A Python port of the same slice (`metafor_port/{forest,funnel,permutest,selmodel}.py`) was read
for orientation only; every function below was checked against the R source.

## Follows R closely (line-by-line)

| Julia | R source | Notes |
|---|---|---|
| `funnel` | `funnel.rma.r` | y-axis/x-axis limits, CI bounds at the bottom of the plot, `refline`, residuals for moderator models, labels, `axTicks()` ticks |
| `forest` | `forest.rma.r` | ordering, row shifting for NAs, CI bounds, `olim`, point sizes (`plim`), `alim`/`at`/`xlim` (areas), `textpos`, `ylim`, `cex`, annotation text, `ilab.xpos` defaults, summary row/PI rows |
| `_r_pretty`, `_axticks` | `src/appl/pretty.c` (`R_pretty`), `GEPretty()` of `src/main/graphics.c` | verified against R's `pretty()` / `axTicks()` outputs (tests) |
| `permutest` | `permutest.rma.uni.r`, `misc.func.hidden.permutest.r` | exact enumeration (2^k sign flips via `expand.grid` order; all distinct row permutations, count formula), p-value definitions (`two.sided` abs/px2, `less`, `greater`; `stat` test/coef), `QMp`, `permci` with `uniroot` (`_uniroot` = R's `zeroin2`) |
| `selmodel` | `selmodel.rma.uni.r`, `misc.func.hidden.selmodel.r` | types beta, halfnorm, negexp, logistic, power (+`1`/`2` variants, negexppow), stepfun (incr./decr.), trunc, truncest; parameter mappings, `scaleX` moderator rescaling, ML refit, Hessian (`numDeriv::hessian`, `r = 6`, `_numderiv_hessian` of S2), Wald/LRT inference, LRT for tau^2 = 0 |
| `_optim_bfgs` | `src/appl/optim.c` (`vmmin`, `fmingr` with `ndeps = 1e-3`) | R's `optim(method = "BFGS")`; same iterates as R (iteration counts differ only through round-off) |
| `_qagi` (`quadpack_qagi.jl`) | `src/appl/integrate.c` (QUADPACK `dqagie`, `dqk15i`, `dqelg`, `dqpsrt`) | R's `integrate(-Inf, Inf, rel.tol = eps^(1/4), subdivisions = 100)`; checked against `scipy.integrate.quad` (same QUADPACK code) to 1e-15 incl. a case that triggers the epsilon extrapolation |

## Adapted / not identical

* **Drawing**: R draws with base graphics. The Julia figures are re-drawn with CairoMakie following the same layout
  (rows, polygons, arrows at `alim`, annotation columns, shaded funnel regions, 4 percent axis extension); they are not
  pixel copies (fonts, line widths, tick sizes differ). CairoMakie is loaded on demand by name (`Base.require`), because it
  is not a dependency of the package or of `test/port/Project.toml`; without it `forest`/`funnel` return their data and
  warn. Figure tests need `METAFOR_FIGENV=<env with CairoMakie>`.
* **Return values**: R returns a list (forest) / data frame (funnel); Julia returns `NamedTuple`s with `.` -> `_`
  (`cex_lab`, `ilab_xpos`). Extra fields: `slab`, `annotext`, `fig` (forest); `xlim`, `ylim`, `refline`, `fig` (funnel).
  `slab` and `annotext` of `forest` are in plotting order (aligned with `rows`, row 1 = last study), as R draws them.
* **`cex`**: R reduces `cex` for long plots using `strheight("O")` of the active device; Julia uses a fixed approximation
  of that height for a 7 x 7 inch device (matters only above about 35 rows; the BCG oracle has `cex = 1`).
* **Default study labels**: R knows `x$slab.null`; `RmaUni` does not store it, so default labels are detected as
  `slab == string.(ids)` (then `"Study i"` is used).
* **`permutest` random version**: R's `set.seed()` + `sample()` stream (Mersenne-Twister, rejection sampling) is not
  reproduced. `rng` (any `AbstractRNG`) or `seed` (a `MersenneTwister`) is used instead, so the random p-value agrees with R
  only up to Monte Carlo error. **Known gap.** The exact test is identical to R.
* `permutest`: no progress bar (`progbar` is accepted and ignored); `uniroot(extendInt = ...)` for `permci` is not ported
  (`NotImplementedInPort`); R's inner `.permci()` draws a fresh random `seed` per call; Julia continues the same `rng`.
  `permutest` returns the p-values as a vector (length `p`; R: scalar for intercept-only models, equal length 1 vector).
* `selmodel`: the object is a new type `RmaUniSelmodel` (R: class `rma.uni.selmodel`) with the fields listed in its docstring;
  `ptable` is a vector of `label => count` pairs (R: data frame).

## Not ported (raise `NotImplementedInPort` or are documented)

`funnel`: trim-and-fill, rma.mv / rma.ls input, `legend`, sample-size y-axes (`ni`, `ninv`, `sqrtni`, `sqrtninv`, `lni`:
`RmaUni` stores no `ni`), vectors for `pch`/`col`/`bg`. `forest`: `predstyle` `"shade"`/`"dist"`, `preddist`, `fonts`,
`tabfig`, `rma.mv`/selection-model objects, vector `pch`/`psize`/`colout`/`colci`/`shade`. `selmodel`: `type = "stepcon"`
(Rsolnp/nloptr), other optimisers than `optim`/BFGS, `prec = "ninv"/"sqrtninv"`, `verbose` plots, parallel evaluation,
pracma/calculus Hessians. `permutest`: `time`, `code1`/`code2`.

## Measured gaps against the oracle (BCG, RR)

| Quantity | Tolerance used | Measured gap |
|---|---|---|
| `funnel` x, y; `forest` xlim, alim, at, ylim, rows, cex, textpos, areas | rtol 1e-8 | exact (0) |
| `permutest` exact p, QMp, ci, zval (k = 8; intercept-only and `ablat`) | rtol 1e-8 | exact |
| `selmodel` log-likelihood AT R's parameter values (beta, halfnorm, negexp, logistic, power) | 1e-8 | <= 4.3e-14 |
| `selmodel` estimates (beta, tau2, delta), halfnorm / beta / power | 1e-8 | <= 2.4e-11 |
| `selmodel` se, se.delta, halfnorm / beta / power | 1e-8 | <= 2.2e-10 |
| `selmodel` negexp: delta; se; se.delta | 2e-6; 1e-5; 2e-5 | 4.5e-7; 3.7e-6; 5.6e-6 |
| `selmodel` logistic: delta; se; se.delta | 5e-7; 5e-6; 5e-6 | 7.5e-8; 7.1e-7; 8.6e-7 |
| `selmodel` ll at the optimum, LRT, LRTp | 1e-10 / 1e-8 | <= 1.1e-11 |
| `selmodel` stepfun `steps = c(0.025, 0.5, 1)` | R's message reproduced | R: "Optimizer (optim) did not achieve convergence (convergence = 1)." |

negexp / logistic have a flat likelihood in `delta` (estimates 0.017 and 0.042 with enormous SEs); R's BFGS and the port take
the same path but stop at the last ~1e-7 apart because the integrals carry round-off.
