# Differences from R metafor

This page links each tutorial to the function-level compatibility record. Status applies to a named function or option and fixture rather than to the whole package.

| Status | Meaning |
|---|---|
| Verified | Exercised against R metafor 5.2-1 using the recorded fixture and tolerance. |
| Partial | The listed subset is checked; other options or edge cases remain incomplete or unverified. |
| Unsupported | The function or option is not implemented. |
| Intentional difference | This package behaves differently by design; the consequence is documented. |

See [`COMPATIBILITY.md`](../assets/generated/references/COMPATIBILITY.md) for the detailed table. The reference scripts under `reference/` create versioned fixtures and outputs. Julia runs without R.

The [comparison index](../compare.md) links to the BCG, dependent-effects, and phylogeny reports comparing R and Julia results. Their static HTML outputs are linked from the comparison index.

## Known differences

The three items below are known differences from R metafor 5.3-4 for `permutest`, for `rma_glmm` with model `CM.EL`, and for meta-regression with `ablat` and `year`. The second and third items were checked against exact calculations on 4 December 2026 (R 4.6.0, metafor 5.3-4, numDeriv 2016.8-1.1; scripts and outputs are kept with the project records). Each is a single case, not a group record with a case count and a tolerance, so neither carries a status label.

### Random numbers: `set_seed` and `permutest`

Julia's own random number generators give different draws than R's for the same seed. `permutest` therefore uses a translation of R's generator (Mersenne-Twister with R's `set.seed()` seed scrambling and the default "Rejection" sampling of `sample()`), and the package exports `set_seed(s)` to seed that stream the way R's `set.seed(s)` does.

- `set_seed(s)` followed by `permutest(x)` draws the permutations that R draws after `set.seed(s); permutest(x)`.
- `permutest(x; seed=s)` is R's `permutest(x, seed = s)`.
- The two forms do **not** give the same draws. In R, `permutest()` first draws one `runif()` value from the current stream to make a seed (`seed <- as.integer(runif(1) * 2e9)`), and with `seed = s` it then re-seeds with `s`. With `set.seed(s); permutest(x)` the seed drawn from the stream is used instead. Julia follows both paths. This was read from the body of `permutest.rma.uni` in R 5.3-4 and from the Julia source; no new side-by-side run was made for this page.
- Passing an `AbstractRNG` as `rng` uses that generator instead and does not reproduce R's draws.
- Without `set_seed` or `seed`, the stream is seeded from the clock, as in R, so results are not reproducible.

### `rma_glmm`, model `CM.EL`: R's default Wald heterogeneity test is an R fault

For the BCG data (`dat.bcg`, `measure = "OR"`, `model = "CM.EL"`, default call) R prints a Wald-type heterogeneity statistic (`QE.Wld`) of 268.45, and Julia returns 163.0895. The Julia value is the exact one. The R value is a fault of R's numerical Hessian, and Julia does not copy it.

R takes this statistic from a Hessian that it computes by numerical differentiation (`numDeriv::hessian()` with 16 Richardson steps, the setting `r = 16` that `rma.glmm()` uses). At the smallest steps the differences are dominated by rounding noise, so two diagonal entries of the Hessian come out far too large (54672 and 19099 where the exact values are 559.9 and 249.6).

Checked on 4 December 2026:

- The exact analytic Hessian (the sum of the conditional variances) and a 256-bit finite-difference Hessian agree to 3e-11 and give 163.0894 at R's estimates; the exact maximum with the exact Hessian gives 163.0895.
- R with `control = list(hessianCtrl = list(r = 4))` gives 163.0902, and with `r = 2` 163.0895. The value grows with `r`: 163.27 at `r = 8`, 184.03 at `r = 12`, 268.45 at `r = 16`.
- R's default value changes with the order of the studies: six orders of the 13 studies gave 177.6 to 275.0, while the `r = 4` value stayed between 163.0895 and 163.0915.
- The likelihood-ratio statistic (`QE.LRT`, 176.87) is not affected.

To compare this statistic with R, run R with `control = list(hessianCtrl = list(r = 4))`.

This is separate from the other recorded `CM.EL` differences (optimiser sweeps, and fits near zero heterogeneity that may stop in one program and not the other); see the compatibility table.

### Meta-regression with `ablat` and `year` is ill-conditioned: centre `year`

In the BCG data, a model with `ablat` and `year` as moderators has a badly scaled design matrix, because `year` is about 1950 to 1980 and the intercept is then estimated at year 0. Computed in R 5.3-4 for this page, the condition number of the design matrix is about 5.0e5 with raw `year` and about 1.2e2 with `year` centred at its mean. Both give the same `ablat` and `year` coefficients (-0.028011 and 0.001908) and the same tau^2 (0.1108) to the printed precision; only the intercept changes (-3.5455 raw, 0.2052 centred).

Advice: centre `year` (for example `year - mean(year)`) before fitting, in Julia and in R. The intercept then refers to the mean year, and the fit is better conditioned.

A small difference between Julia and R in the last digits of this fit is expected with raw `year`. It was checked against a high-precision calculation (400-bit arithmetic) on 4 December 2026. For the fixed-effect and DerSimonian-Laird fits Julia is nearer the exact values than R: the largest relative error of the predicted values is 2.2e-11 in Julia against 3.4e-10 in R for the fixed-effect fit, and 2.1e-11 against 2.9e-10 for the DerSimonian-Laird fit (each program compared with exact arithmetic at its own tau^2). For the REML fit this does not hold: Julia and R are equally close (about 3e-11 in the predicted values), and with default settings both are 2.4e-5 (relative) from the exact tau^2, because the REML iteration stops at its default threshold; with the convergence threshold tightened to 1e-10 both reach 3e-10. All of these differences are far below the printed digits.
