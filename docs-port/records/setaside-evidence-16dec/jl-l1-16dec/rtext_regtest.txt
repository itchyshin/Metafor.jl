# rtext_regtest: two failing cases, k2-vec-lm (R2) and consty-vec (R3)

Record `rtext_regtest_fresh` (39 of 41; lane jl-bias-infl-prints-r2-fix1-j23; only covering record).

## rtext_regtest/k2-vec-lm : rule R2 (R fault, not copied)

Call: `print(regtest(yi, vi, model = "lm"))` with k = 2 studies (logs/01-r2-faults.log, section 6; R 4.6.0 / metafor 5.3-4).
- R's `print.regtest` stops in the middle of the line `Limit Estimate (as sei -> 0):` with the error `'flag' should contain only characters from [0+- #'I]` (log: header, model, test line printed, then the error).
  Cause: with k = 2 the `lm` regression has 0 residual df, so `zval` is NaN and `sign(x$zval) != sign(x$est)` is NA; the `flag = ifelse(!is.null(x$est) && sign(x$zval) != sign(x$est), ...)` argument (source lines 48 and 53 of `print.regtest`) then passes an NA flag to the number formatter.
  A k = 3 `lm` regtest prints without error (log), so only the NaN z of the 0-df case trips it. R's own result object is complete (est = -0.1, ddf = 0, zval NaN, pval NaN); the failure is in the printing code, which did not guard NA.
- Port: prints the whole block, `Test for Funnel Plot Asymmetry: t = NA, df = 0, p = NA` and `Limit Estimate (as sei -> 0):   b = -0.1000 (CI: NA, NA)`.
- Reference for working behaviour: R's own `print.regtest` with the NA flag wrapped in `isTRUE()` in a copy of the function (R/02-r-repaired.R) prints the same text as the port, line for line
  (evidence/r2-port-vs-repaired-R.txt, last section; out/r-regtest-k2-lm-repaired.txt).

## rtext_regtest/consty-vec : rule R3 (printed last-digit flip; numbers behind the text match or are R noise)

Call: `print(regtest(rep(0.2, 6), vi = c(.04, .05, .03, .06, .02, .05)))`. All yi are equal, so the true z is exactly 0 and R prints the sign of a rounding residue.

Texts side by side (seed 0, no jitter; only the two lines that differ):

| | R (oracle) | port |
|---|---|---|
| z line | `Test for Funnel Plot Asymmetry: z = 0.0000, p = 1.0000` | `Test for Funnel Plot Asymmetry: z = -0.0000, p = 1.0000` |
| b line | `Limit Estimate (as sei -> 0):   b = 0.2000 (CI: -0.5897, 0.9897)` | `Limit Estimate (as sei -> 0):   b =  0.2000 (CI: -0.5897, 0.9897)` |

The second difference is the extra space that R's own formatting adds when the z field has a minus sign. Every other line is equal.

Numbers behind the text (out/jl-regtest-consty-values.tsv against out/r-regtest-consty-jitter.tsv, seed 0):
- z: port -2.2358e-15, R +1.9824e-15 (both zero to 1e-14; gap 4.2e-15).
- est relative difference 7.4e-15, ci.lb 1.1e-15, ci.ub 3.6e-15, pval 2.2e-16 (all far inside rtol 1e-10).

R's own text under the agreed jitter (relative 1e-12 * U(-1,1) on every non-integer input, set.seed(s), s = 1..20; R/03b-jitter-regtest-consty.R; per seed in out/r-regtest-consty-jitter.tsv, texts in out/r-regtest-consty-jitter.txt):
- R's z moves by up to 1.6e-12, 380 times the gap to the port, and in all 20 seeds by at least the gap.
- R prints `z = -0.0000` and the wide `b =  0.2000` line in 10 of the 20 seeds (2, 3, 4, 6, 9, 13, 14, 16, 19, 20) and **in each of these the whole R block equals the port's block exactly**.
