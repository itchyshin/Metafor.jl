# Base-R functions in the Julia port: audit of the "not confirmed yet" row

Date: 2026-11-28. Scope: `src/port` of Metafor.jl-m2 against metafor 5.3-4 (`Rlib-5.3-4`).
Read-only audit; no source changed. `docs-port/base-functions.json` row 33 ("qr, svd, ...",
unconfirmed) was replaced by 11 checked rows (now 43 rows).

Call sites were found by scanning every function in the metafor 5.3-4 namespace (deparsed).
Numerical checks: one R script and one Julia script (`using Metafor`), 10-value test vectors.

## The nine functions in the unconfirmed row

| R function | Where metafor 5.3-4 calls it | src/port today | Well-known Julia equivalent | Faithful to R? | Decision |
|---|---|---|---|---|---|
| `qr` | Never directly. `qr.solve(sWX, diag(k))` in `.invcalc`; `qr.solve(h)` in `rma.glmm`; QR inside `lm()` | `qr(sWX).R` then `inv(UpperTriangular(R))` (`optim_s2.jl:124`); `inv`/Cholesky for glmm vcov | `LinearAlgebra.qr(A, ColumnNorm())` | Unpivoted QR equals R for full-rank X. **ColumnNorm differs**: on `X = [1 a b 10(a+b)]` R drops column 4, ColumnNorm pivots `[4,2,1,3]` and drops column 3 | Keep |
| `svd` | Never called | none | `LinearAlgebra.svd` | n/a | Nothing to port |
| `weighted.mean` | `.fsn.gen`, `ranktest` | `sum(w .* y) / sum(w)` (`bias.jl:595`, `:1103`) | `Statistics.mean(x, StatsBase.weights(w))` | Same formula; R uses no `na.rm` here. Julia 0.83428767675886661 = R | Keep (StatsBase would add a dependency for no gain) |
| `cor` | `rma.uni` R2 definition `"4"`: `cor(yi, Xb)^2` | explicit centred formula (`rma_uni.jl:1437`) | `Statistics.cor` | `Statistics.cor` vs R: difference 3e-18 | Keep; swap is optional |
| `cor.test(method="kendall")` | `ranktest` | `_kendall_test` + `_ckendall_cdf` (`bias.jl:437`) | `StatsBase.corkendall` | corkendall gives tau-b only, no p-value. Port matched R on a tied case: tau -0.17978662999019790, p 0.47249761400068852 | Keep |
| `quantile` (type 7) | `forest.rma`, `addpoly.default`, `plot.permutest.rma.uni`, `plot.gosh.rma`, `plot.vif.rma`, `plot.rma.uni.selmodel`, `print.tes`, `.process.G.afterrmna` | three hand copies: `_plot_quantile7` (`plot_r_helpers.jl:13`), `_tr_quantile7` (`tr_missing_plot_methods.jl:83`, duplicated in `tr_Missing_plot_methods_and_plot_family_exports.jl:83`) | `Statistics.quantile` (default alpha=beta=1 = type 7) | Bit-identical to R at p = .025, .25, .5, .9, .975. Caveats: `Statistics.quantile` throws on NaN (R uses `na.rm=TRUE`), and has no R `4*eps` fuzz (`_tr_quantile7` keeps it) | Replaceable after NaN filtering; not done here |
| `lm` | `lm(yi ~ 0 + X)` for redundant predictors in `rma`, `rma.uni`, `rma.mv`, `rma.glmm`, `regtest`; `coef(lm())` start values; `sigma(lm())` in `rma.mv`; `summary(lm())$adj.r.squared`; `anova.rma` | `_redundant` (in-order Gram-Schmidt, dqrdc2 rule tol 1e-7, `optim_s2.jl:132`); WLS by backslash in `_lm_sigma2` (`uni_methods.jl:755`), `_adj_r2` (`rma_uni.jl:1522`) | `GLM.lm` | GLM.lm drops collinear columns by pivoted Cholesky, so it can drop a different predictor than R. `_redundant` agreed with R on the aliased test design | Keep |
| `glm` | `rma.glmm` (binomial / poisson, saturated and FE models) | `_gl_glm`, iteration-by-iteration port of `glm.fit` (`glmm_engine.jl:110`) | `GLM.glm` | Not tested here. GLM.jl uses other stopping rule, iteration limit and collinearity handling; R's are `epsilon=1e-8`, `maxit=25`, `\|dev-devold\|/(\|dev\|+0.1)` | Keep |
| `model.matrix` / `model.frame` | `rma`, `rma.uni` (`mods`, `scale`), `rma.mv`, `rma.glmm`, `contrmat`, `.process.G.*` | own R formula engine, right-hand side (`rma_uni.jl:163`); accessor `model_matrix_rma` | `StatsModels.@formula` + `modelmatrix` | Not tested here. StatsModels differs from R in `poly()`, column names and some term handling. It is in Project.toml but used only by `src/legacy` | Keep |
| `rstandard` | `residuals.rma`, plot / qqnorm methods | `rstandard` method (`uni_methods.jl:1173`) | none | **Not base R.** It is metafor's own method (`rstandard.rma.uni`, `.rma.mh`, `.rma.peto`, `.rma.mv`) of the `stats` generic | Ported directly |

Two more functions, `sd` and `var`, appear in the same R call sites (`.fsn.scale`, `selmodel`,
`rma.uni`, `rma.mv`). The port uses `Statistics.std` / `Statistics.var`. Their default is n-1, as in R.
`var(ymci; corrected=false)` stands for R's `var(ymci)*(k-1)/k`. Values matched R to 1 ulp.

## The other 32 rows (already confirmed; unchanged)

| R function | src/port today | Well-known package already used? | Note |
|---|---|---|---|
| `q/p/d norm, t, chisq, f, binom` | Distributions.jl `quantile/cdf/ccdf/pdf` | yes (Distributions) | Callers guard NaN, df=Inf, df<=0 |
| `lgamma`, `choose` | `loggamma`, `binomial(BigInt, ...)` | yes (SpecialFunctions via Distributions) | |
| `qlogis/plogis`, `exp/log/tanh/...` | libm `ccall`s (`transf.jl:17`) | deliberately not Base | Matches R's libm path |
| `chol2inv(chol())`, `eigen` | LinearAlgebra `cholesky`, `eigen(Symmetric)` | yes | eigen order is ascending in Julia |
| `median`, `mad`, `diff`, `order`, `is.na` | Base/Statistics | yes | |
| `uniroot`, `optim` (BFGS, NM, CG), `optimHess`, `optimize`, `integrate` | hand ports of zeroin, vmmin, nmmin, cgmin, fmin, QUADPACK dqagi | Optim.jl is a dependency but not used for these | Hand ports reproduce R's iteration paths; Optim.jl would not |
| `set.seed/runif/sample` | own Mersenne Twister (`r_rng.jl`) | Random not used | Needed for identical permutest draws |
| `density` / `bw.nrd0` | own (`plot_r_helpers.jl:22`) | | |

## Dependencies

No package was added. None of the approved packages reproduces R more exactly than the current
helper for `qr`, `lm`, `glm`, `model.matrix` or `cor.test`. `Statistics.quantile` and
`Statistics.cor` are exact substitutes but are already available from Statistics, so no new
dependency is involved. StatsBase is only an indirect dependency (through Distributions).

## Not covered

- `GLM.glm` and `StatsModels.modelmatrix` were not run against R; the reasons to keep the hand ports
  are the documented differences, not a measured failure.
- One test design for aliasing and one 10-value vector for quantile/Kendall; full suites were not
  run (no source changed).

## Applied (2026-11-28, second pass)

- A 1,320-case oracle (R 4.6.0, `test/port/oracle_basefn/`) showed that neither `Statistics.quantile`
  (41 mismatches, up to ~70 ulp) nor the old hand copies (same `a + h*(b-a)` form) equals R, which uses
  `(1-h)*a + h*b` with no fuzz for type 7. `_plot_quantile7` now transcribes R exactly; `_tr_quantile7`
  drops NaN and calls it; `rma_mv.jl` rho.init now uses it instead of `Statistics.quantile`.
- `cor`: Statistics.cor and the hand formula both agree with R to rounding only (rtol 1e-12); kept.
- No package added: none of the approved packages reproduces R more exactly for any of these functions.
- `src/port/tr_missing_plot_methods.jl` is a stale duplicate that `src/Metafor.jl` does not include; left unchanged.
