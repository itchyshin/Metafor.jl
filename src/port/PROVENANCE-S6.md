# PROVENANCE, slice S6 (rma_glmm)

Julia port of `rma.glmm()` from R metafor 5.3-4 (pinned commit 0031b3e; `R/rma.glmm.r`), Copyright (C) Wolfgang
Viechtbauer, GPL (>= 2) in the original; this port is distributed under GPL-2.0-only (NOTICE). Files: `rma_glmm.jl` (structure follows `rma.glmm.r` for `measure="OR"`,
`model="UM.FS"` / `"UM.RS"`), `glmm_engine.jl` (replacement for R's `glm()` and `lme4::glmer()`). The algorithms
follow the already validated Python port (metafor-py, `_glmm.py`, `rma_glmm.py`).

## Scope

Ported: `measure="OR"`; `model="UM.FS"` (`method` FE / ML) and `model="UM.RS"` (FE / ML, `cor`), `mods`, `intercept`,
`coding`, `nAGQ`, `test`, `level`, `btt`, `subset`, `drop00`, `add`, `to`, `i2def`, `control$scaleX`.
`NotImplementedInPort`: `model="CM.EL"` (needs BiasedUrn's noncentral hypergeometric density; the oracle holds R's
own "install BiasedUrn" error), `model="CM.AL"`, measures RR / RD / IRR / PLO / PR / PLN / IRLN, packages
GLMMadaptive / glmmTMB, any other argument.

## What R does, and what replaces it

| R | here |
|---|---|
| `glm(cbind(x, n-x) ~ 0 + X.fit + study, binomial)` (FE, saturated models of UM.FS) | `_gl_glm_binomial` (IRLS, aliasing as `dqrdc2` via `_redundant`) |
| `glmer(~ 0 + X.fit + study + (0 + group | study), nAGQ = 7)` (UM.FS, ML) | own adaptive Gauss-Hermite quadrature (`_gl_cluster_ll`), projected-BFGS outer optimiser, per-study intercepts profiled out |
| `glmer(~ 0 + X.fit + const + (1 | study))` etc. (UM.RS) | same engine, random intercept (FE) or intercept + slope (ML, Laplace) |
| `vcov(glmer)` | inverse of the finite-difference observed information (`_gl_observed_vcov`) |

Each study is a cluster of two binomial cells; random effects u ~ N(0, I) scaled as in lme4. Laplace for
`nAGQ = 1` or more than one random effect, adaptive quadrature for one random effect and `nAGQ > 1`.

## MixedModels.jl: usable or not

Question asked: can MixedModels.jl (binomial GLMM, `nAGQ`, `(0 + group | study)`) do the job directly?
Offline resolution works (MixedModels 4.36.0, GLM 1.9.5; `JULIA_PKG_OFFLINE=true`, scratch environment).

* The model that R fits is reproducible: `fit(MixedModel, @formula(p ~ 0 + g1 + study + (0 + group | study)),
  df, Binomial(); wts = n, nAGQ = 7)` gives the same optimum as the engine here (beta -0.74501, tau2 0.29489 with
  `ftol_rel = ftol_abs = 1e-12`; with MixedModels' default tolerance beta is -0.74472, a 4e-4 gap). UM.FS with
  moderators (tau2 = 0 boundary) and UM.RS (`(1 | study) + (0 + group | study)`, Laplace) reproduce the oracle beta
  and variance components to 1e-4 as well.
* It does NOT reproduce the quantities that depend on lme4's own conventions: (1) `stderror()` is the Schur
  complement of the penalised system (`X'WX` minus the random-effect correction), whereas lme4's `vcov()` for these
  fits is the inverse finite-difference Hessian: se 0.17525 vs oracle 0.17557 (1.8e-3) for UM.FS-ML, 0.18088 vs
  0.18146 (3.2e-3) for UM.RS-ML, against 1.4e-5 for the engine here (UM.FS); (2) its `loglikelihood` is
  deviance-residual based, so it differs from metafor's `ll.QE - deviance/2` (conditional deviance, not
  available as such), and from lme4's nAGQ > 1 logLik quirk (below); (3) the saturated models of UM.RS (study
  shifts as fixed effects) and the QE-Wald statistic would need an extra 13-parameter fit each.
* A dependency on MixedModels / GLM would also have to be added to `Project.toml` of the port (heavy, pulls
  TimeZones, etc.) and to the test environment (`test/port/Project.toml` is not part of this slice).

Decision: own engine (no new dependencies). The MixedModels runs above were made in a separate scratch environment
(`Pkg.add(["MixedModels","GLM","JSON","DataFrames"])` with `JULIA_PKG_OFFLINE=true`); loading MixedModels inside the
stacked test environment of `test/port` (LOAD_PATH push) fails at precompilation, so no MixedModels check is in
`runtests_s6.jl`.

## lme4 quirks replicated explicitly (all verified against R through diagnostic runs, see test header)

1. UM.FS with ML: metafor reports `ll.ML = ll.QE - 0.5 * deviance(res.ML)`; for a glmerMod, `deviance()` is the
   *conditional* deviance (sum of squared deviance residuals at the conditional modes), not the marginal one.
   Verified at lme4's own parameters (match to 1e-8).
2. For `nAGQ > 1`, `logLik(glmer)` equals the true marginal log likelihood minus the saturated-cell log likelihood;
   this offset is applied to `ll.FE` / `ll.QE` of UM.RS (FE keeps `nAGQ = 7`; ML forces `nAGQ = 1` with a warning).
3. UM.RS (Laplace): lme4's `vcov` comes from a noisy finite-difference Hessian (PIRLS tolerance); the engine
   returns the much more accurate inverse observed information, so Wald se / z / QM differ from R by 0.4-0.7%.
4. glmer's optimiser (bobyqa, ftol 1e-8) stops short of the exact optimum; the engine converges to the optimum
   (differences 3e-5 in beta, 6e-5 in tau2 for UM.FS-ML).

## Deviations

* No quasi-Newton optimiser of R's stack is ported: a projected BFGS with central-difference gradients (envelope
  theorem for the profiled study intercepts) replaces bobyqa. Convergence is reported in the `converged` field.
* Update, 14 Dec 2026 (lane jl-glmm-14dec, patch v6): items 4 above and this bullet describe the original engine.
  The current code (glmm_lme4.jl) runs stage 1 of glmer() with a translation of minqa::bobyqa (src/port/bobyqa.jl;
  RESCUE not translated, see its header) for the UM.FS and UM.RS fits; CM.AL and the CM.EL start keep the old
  derivative-free stage-1 search. Tests: runtests_j29_glmm_bobyqa.jl, runtests_j32_glmm_stage1.jl.
* The glm() IRLS iterates to a deviance tolerance of 1e-12 instead of R's 1e-8 (se differences 1.3e-6).
* NA is `missing` for scalar statistics, `NaN` in vectors (as in S2).
* Package-level `Rma` generics `fitstats` / `logLik` work on `RmaGlmm` (fields `method`, `fit_stats`); `predict`,
  `anova`, `confint`, residual methods and `ranef` for `RmaGlmm` are not ported.
