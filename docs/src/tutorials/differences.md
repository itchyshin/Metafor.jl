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

The three items below are known differences from R metafor 5.3-4 for `permutest`, for `rma_glmm` with model `CM.EL`, and for meta-regression with `ablat` and `year`. The second and third items rest on claims by working agents that have not been re-run for this page; they are marked **unverified** and are not counted as a recorded match or mismatch.

### Random numbers: `set_seed` and `permutest`

Julia's own random number generators give different draws than R's for the same seed. `permutest` therefore uses a translation of R's generator (Mersenne-Twister with R's `set.seed()` seed scrambling and the default "Rejection" sampling of `sample()`), and the package exports `set_seed(s)` to seed that stream the way R's `set.seed(s)` does.

- `set_seed(s)` followed by `permutest(x)` draws the permutations that R draws after `set.seed(s); permutest(x)`.
- `permutest(x; seed=s)` is R's `permutest(x, seed = s)`.
- The two forms do **not** give the same draws. In R, `permutest()` first draws one `runif()` value from the current stream to make a seed (`seed <- as.integer(runif(1) * 2e9)`), and with `seed = s` it then re-seeds with `s`. With `set.seed(s); permutest(x)` the seed drawn from the stream is used instead. Julia follows both paths. This was read from the body of `permutest.rma.uni` in R 5.3-4 and from the Julia source; no new side-by-side run was made for this page.
- Passing an `AbstractRNG` as `rng` uses that generator instead and does not reproduce R's draws.
- Without `set_seed` or `seed`, the stream is seeded from the clock, as in R, so results are not reproducible.

### `rma_glmm`, model `CM.EL`: Wald heterogeneity test differs from R (unverified)

For `CM.EL` fits, the Wald-type heterogeneity statistic differs between Julia and R: 163.09 in Julia and 268.45 in R's default call. The fixture is not named in the record that was passed to this page, and no recorded R case count or tolerance was found for it, so this entry carries no status label.

The explanation given by working agents is that R's `numDeriv` Hessian is noisy for this model, and that R with `control = list(hessianCtrl = list(r = 4))` gives 163.09, the Julia value. **Unverified:** this has not been re-run for this page. Until it is, treat R's default value as the less stable of the two, and check the R value with a different `hessianCtrl` before comparing.

This is separate from the other recorded `CM.EL` differences (optimiser sweeps, and fits near zero heterogeneity that may stop in one program and not the other); see the compatibility table.

### Meta-regression with `ablat` and `year` is ill-conditioned: centre `year`

In the BCG data, a model with `ablat` and `year` as moderators has a badly scaled design matrix, because `year` is about 1950 to 1980 and the intercept is then estimated at year 0. Computed in R 5.3-4 for this page, the condition number of the design matrix is about 5.0e5 with raw `year` and about 1.2e2 with `year` centred at its mean. Both give the same `ablat` and `year` coefficients (-0.028011 and 0.001908) and the same tau^2 (0.1108) to the printed precision; only the intercept changes (-3.5455 raw, 0.2052 centred).

Advice: centre `year` (for example `year - mean(year)`) before fitting, in Julia and in R. The intercept then refers to the mean year, and the fit is better conditioned.

A small difference between Julia and R in the last digits of this fit is expected with raw `year`. The claim that Julia is closer to exact arithmetic than R for this fit is by working agents and is **unverified**: it has not been checked against a high-precision calculation.
