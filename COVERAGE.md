# Coverage inventory: Metafor.jl against R metafor 5.3-4

## Baseline and method

The comparison target is R metafor 5.3-4 (commit `0031b3e` of the metafor sources). The inventory is the set of names that `getNamespaceExports("metafor")` returns for that release: **279 exported names**, including S3 methods and operators as well as user-facing functions. Each name has one row in the verification ledger, which records the Julia counterpart, the tests that compare it with R, and any gap.

Metafor.jl is a native Julia implementation with its own types. Function names follow R with dots replaced by underscores (`rma.mv()` is `rma_mv()`), and S3 methods become Julia methods of the generic (`confint.rma.uni` is a method of `confint`). A name counts as **done** when its Julia counterpart was compared with R and the comparison agrees within the tolerances stated in [COMPATIBILITY.md](COMPATIBILITY.md). A name counts as **partial** when some cases or options are not covered; the gap is listed below. Differences from R that were measured and kept on purpose are in COMPATIBILITY.md.

## Native API and runtime boundary

The package does not require R or the R `metafor` package at run time. R and metafor 5.3-4 are used to regenerate the saved reference results that the tests read. The declared dependencies are DataFrames, Distributions, Optim, StatsModels, Tables and the standard libraries DelimitedFiles, LinearAlgebra, Logging, Printf, Random, SparseArrays and Statistics.

## Coverage by family

| Family | Names | Done | Partial | No Julia counterpart |
|---|---:|---:|---:|---:|
| Effect sizes: escalc and its methods | 9 | 9 | 0 | 0 |
| Containers (list.rma, vcovmat) and as.data.frame methods | 13 | 13 | 0 | 0 |
| Plots and visual summaries | 40 | 35 | 5 | 0 |
| matreg and deltamethod | 16 | 12 | 4 | 0 |
| Extractors (coef, fitted, logLik, AIC and so on) | 26 | 26 | 0 | 0 |
| Inference (confint, anova, predict, blup, permutest) | 22 | 21 | 1 | 0 |
| Reshaping and block matrices | 6 | 6 | 0 | 0 |
| Utilities and options | 9 | 5 | 3 | 1 |
| Conversions (conv) | 4 | 3 | 1 | 0 |
| Influence and leave-one-out diagnostics | 26 | 26 | 0 | 0 |
| Formatting helpers | 6 | 6 | 0 | 0 |
| Bias and small-study tests, vif | 11 | 11 | 0 | 0 |
| Model fitting | 10 | 4 | 6 | 0 |
| Print and summary methods | 23 | 23 | 0 | 0 |
| Transformations (transf) | 58 | 58 | 0 | 0 |
| **Total** | **279** | **258** | **20** | **1** |

The one name without a Julia counterpart is `metafor.news`, which opens the NEWS file of the R package.

## Partial names

- `deltamethod`, `coef.deltamethod`, `print.deltamethod`, `vcov.deltamethod`: R's `deltamethod()` needs the R package calculus, which is not installed in the reference library, so the tests compare with exact derivatives, not with R's own output. The third-order results differ by about 2e-8 and are marked as broken tests.
- `conv.fivenum`: all methods are available; `"qe"`, `"bc"` and `"mln"` need the optional add-on package MetaforEstmeansd (`addons/MetaforEstmeansd`) and stop with a message without it. `"blue"`, `"bc"` and `"mln"` agree with R to 4e-15 (`bc`/`mln` with `seed=`); `"qe"` agrees to 6.8e-8 (relative).
- `emmprep`: returns the inputs for emmeans (`emmprep_args`) but not an emmeans object, because emmeans exists only in R.
- `funnel`, `funnel.rma`: partial after checks that found and fixed five defects; remaining differences are listed in COMPATIBILITY.md.
- `llplot`: `measure="OR"` could not be re-run in R (the package BiasedUrn is not installed); `measure="GEN"` with `subset=` stops in R and draws here.
- `permutest.rma.ls`: 68 of 72 cases match R; in the other 4, the refits of a flat ridge fail for different permutations, so p-values differ by up to 0.007.
- `plot.rma.mh`, `plot.rma.peto`: partial after checks that found and fixed two defects (the forest panel text size and the number of points in the funnel panel for fits with missing estimates).
- `reporter`, `reporter.rma.uni`: argument checks and the report text are done; the R Markdown report is not rendered.
- `rma`, `rma.uni`: `optbeta`, `randhet` and `link="identity"` are not implemented; standard errors of some location-scale models differ from R by up to about 1e-3 (numerical Hessian).
- `rma.glmm`: the optimizers `optimParallel` and `clogit` are not available; the model engine is Julia's own, not lme4, so coefficients agree with R to about 1.2e-4 (relative) and some standard errors differ by a few percent.
- `rma.mv`: `optbeta`, `vccon`, `restart`, `interaction()` in `random`, and the optimizers dfoptim, lbfgsb3c, BB, optimx and ucminf are not available.
- `selmodel`, `selmodel.rma.uni`: `type="stepcon"` is fitted (Rsolnp translation); interior fits agree to about 5e-7, flat-ridge fits can differ by up to 1.6e-2 on Julia 1.10 (R is unstable there too), and `LRT.tau2` of stepcon is decided by rounding in R. `nloptr`, `alabama` and `constrOptim.nl` are not available. The recorded 212-case comparison matched 210; the 2 that did not are stepcon cases whose old oracle was made without Rsolnp (stale oracle).

## What this inventory does not show

The inventory counts exported names. It does not list every option of every function, and a name marked done is only as complete as its tests; the tests that compare printed text, fitted numbers and recorded graphics calls with R are in `test/port/`. Rendered figures are not compared pixel by pixel. Where an option is not available, the function stops with an error that says so, and COMPATIBILITY.md lists the known cases.
