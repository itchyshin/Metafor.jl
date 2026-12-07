# Coverage inventory: Metafor.jl against R metafor 5.3-4

## Baseline and method

The comparison target is R metafor 5.3-4 (commit `0031b3e` of the metafor sources). The inventory is the set of names that `getNamespaceExports("metafor")` returns for that release: **279 exported names**, including S3 methods and operators as well as user-facing functions. Each name has one row in the verification ledger, which records the Julia counterpart, the tests that compare it with R, and any gap.

Metafor.jl is a native Julia implementation with its own types. Function names follow R with dots replaced by underscores (`rma.mv()` is `rma_mv()`), and S3 methods become Julia methods of the generic (`confint.rma.uni` is a method of `confint`). A name counts as **done** only when an independent reviewer ran its Julia counterpart against R 5.3-4, every claim passed and no gap is open (tolerances are stated in [COMPATIBILITY.md](COMPATIBILITY.md)). A name counts as **partial** when some cases or options are not covered or a documented floor remains; the gap is listed below. The counts in this file are those of the ledger recount of 2 December 2026, computed from the ledger and not typed by hand; earlier versions of this file showed the count before the recounts of 1 and 2 December (258 done, 20 partial). Differences from R that were measured and kept on purpose are in COMPATIBILITY.md.

## Native API and runtime boundary

The package does not require R or the R `metafor` package at run time. R and metafor 5.3-4 are used to regenerate the saved reference results that the tests read. The declared dependencies are DataFrames, Distributions, Optim, StatsModels, Tables and the standard libraries DelimitedFiles, LinearAlgebra, Logging, Printf, Random, SparseArrays and Statistics.

## Coverage by family

This table counts R's 279 names. The documentation site also labels each of the 327 names that Metafor.jl itself exports by its recorded comparisons with R (76 Measured, 90 Partly matches R, 110 Not verified and five smaller classes in the build of 4 December 2026); that is a different count with a different rule, explained in COMPATIBILITY.md under "Where the package stands".

| Family | Names | Done | Partial | No Julia counterpart |
|---|---:|---:|---:|---:|
| Effect sizes: escalc and its methods | 9 | 9 | 0 | 0 |
| Containers (list.rma, vcovmat) and as.data.frame methods | 13 | 13 | 0 | 0 |
| Plots and visual summaries | 40 | 40 | 0 | 0 |
| matreg and deltamethod | 16 | 16 | 0 | 0 |
| Extractors (coef, fitted, logLik, AIC and so on) | 26 | 26 | 0 | 0 |
| Inference (confint, anova, predict, blup, permutest) | 22 | 21 | 1 | 0 |
| Reshaping and block matrices | 6 | 6 | 0 | 0 |
| Utilities and options | 9 | 5 | 3 | 1 |
| Conversions (conv) | 4 | 4 | 0 | 0 |
| Influence and leave-one-out diagnostics | 26 | 26 | 0 | 0 |
| Formatting helpers | 6 | 6 | 0 | 0 |
| Bias and small-study tests, vif | 11 | 11 | 0 | 0 |
| Model fitting | 10 | 4 | 6 | 0 |
| Print and summary methods | 23 | 23 | 0 | 0 |
| Transformations (transf) | 58 | 58 | 0 | 0 |
| **Total** | **279** | **268** | **10** | **1** |

The one name without a Julia counterpart is `metafor.news`, which opens the NEWS file of the R package.

## Partial names

- `emmprep`: returns the inputs for emmeans (`emmprep_args`) but not an emmeans object, because emmeans exists only in R.
- `permutest.rma.ls`: 68 of 72 cases match R; in the other 4, the refits of a flat ridge fail for different permutations, so p-values differ by up to 0.007.
- `reporter`, `reporter.rma.uni`: argument checks and the report text are done; the R Markdown report is not rendered.
- `rma`, `rma.uni`: `link="identity"`, `optbeta` and `randhet` are available and equal R on fresh cases (24 calls in the independent check JLFIX12-VERIFY, 19 location-scale fits in JLGAP4-VERIFY). Open: for location-scale fits the optimizers of alabama, minqa, ucminf, nlm and nloptr are not available; `randhet` and free-scale fits at the boundary are unstable in R itself (6 of 30 refits stop in R after a 1e-13 change of the data), and Julia fits or stops differently in some; standard errors of location-scale fits agree with R within 2e-3 (numerical Hessian).
- `rma.glmm`: the optimizers `optimParallel` and `clogit` are not available; `model="CM.EL"` with `method="ML"` is fragile near tau^2 = 0 (the fit stops in one program and not in the other on some data sets, and R itself differs between machines there); the model engine is Julia's own, not lme4, so coefficients agree with R to about 1.2e-4 (relative) and some standard errors differ by a few percent.
- `rma.mv`: `optbeta`, `lambda1`/`lambda2`, `vccon`, control `nearpd` and `restart` are available and equal R (independent check JLFIX12-VERIFY). Open: `optbeta` together with `cvvc`, `interaction()` and other calls in `random`, the phylogenetic structures, real sparse algebra, the optimizers dfoptim, lbfgsb3c, BB, optimx and ucminf, and SPLIN fits on a knife edge (of 16 new inputs 14 give R's outcome; in the other 2 one program fits and the other stops).
- `selmodel`, `selmodel.rma.uni`: `type="stepcon"` is fitted (Rsolnp translation); interior fits agree to about 5e-7, flat-ridge fits can differ by up to 1.6e-2 on Julia 1.10 (R is unstable there too), and `LRT.tau2` of stepcon is decided by rounding in R. `nloptr`, `alabama` and `constrOptim.nl` are not available. The recorded 212-case comparison matched 210; the 2 that did not are stepcon cases whose old oracle was made without Rsolnp (stale oracle).

Ten names that earlier versions of this file listed as partial are done since the recounts of 1 and 2 December 2026, each after an independent check on new cases: `deltamethod`, `coef.deltamethod`, `print.deltamethod` and `vcov.deltamethod` (compared with R's own `deltamethod()` and the package calculus: 17 fresh cases, orders 1 to 3, coefficients within 4.5e-15, variance-covariance matrix within 9.7e-10); `conv.fivenum` (`"blue"`, `"bc"` and `"mln"` within 4e-15, `"qe"` within 6.8e-8 relative; `"qe"`, `"bc"` and `"mln"` need the optional add-on package MetaforEstmeansd); `funnel` and `funnel.rma` (subset fits, trim and fill, `yaxis="wi"`; one deliberate difference from R is in COMPATIBILITY.md); `llplot` (`measure="OR"` compared with fresh R runs with BiasedUrn within 1.3e-12; `measure="GEN"` with `subset=` stops as in R); `plot.rma.mh` and `plot.rma.peto` (14 of 14 new subset fits equal R).

## What this inventory does not show

The inventory counts exported names. It does not list every option of every function, and a name marked done is only as complete as its tests; the tests that compare printed text, fitted numbers and recorded graphics calls with R are in `test/port/`. Rendered figures are not compared pixel by pixel. Where an option is not available, the function stops with an error that says so, and COMPATIBILITY.md lists the known cases.
