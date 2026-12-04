# PROVENANCE: group "print" (print / summary / predict / confint / anova / leave1out / ranef / blup text)

Files: `src/port/print_rma.jl` (included by the last line of `rma_mh_peto.jl`), appended methods at the end of `src/port/print_s5.jl`;
tests `test/port/runtests_print_rma.jl`. Oracle `oracle-w2-print.json` (520 printed texts, real R, metafor 5.3-4,
pinned commit 0031b3e). Translated from `print.rma.uni.r`, `summary.rma.r`, `print.rma.mh.r`, `print.rma.peto.r`, `print.list.rma.r`,
`print.confint.rma.r`, `print.list.confint.rma.r`, `print.anova.rma.r`, `methods.vcovmat.r`.
Original R code Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.

## Entry point

`rtext(x; digits, showfit, signif_stars, signif_legend, num)` returns the text R prints for `x`. `x` may be an `RmaUni`, `RmaLs`,
`RmaMh`, `RmaPeto`, the result of `summary(x)` (`SummaryRmaX` for ls/mh/peto), `PredictRma`, `Confint`, `AnovaWald`, `AnovaLRT`,
`Leave1outRma`, or an `RmaList` (blup, ranef, rstandard, `predict(..., vcov=true)`, confint lists). `digits` is an integer, or a
named tuple `(est, se, test, pval, ci, var, sevar, fit, het)`; objects that remember their own `digits` argument (confint, anova,
predict, blup, ranef, leave1out) use it when `digits` is not given, as R does.

## Deviation from the ownership rule (print_s5.jl)

The extra list elements of R's `predict()` and `leave1out()` results do not fit the existing struct fields `PredictRma` and
`Leave1outRma` (print_s5.jl, not owned by this group). They are kept in two side tables (`_PRED_EXTRA`, `_L1O_EXTRA`, weak-key dictionaries
keyed by the field vector) in `uni_methods.jl`, and read through `getproperty` / `propertynames` methods appended to the end
of print_s5.jl. Nothing in print_s5.jl was edited, only appended. The old `show` methods of print_s5.jl for `AnovaWald` and the others
still exist; `rtext()` does not use them.

## R quirks reproduced

* `predict()`: `pi.se`, `ddf` and `pi.ddf` keep the full length (they are not subset by `not.na`).
* The `predtype` prefix quirk (any prefix of "default", "simple", "riley" is accepted, only the exact word acts).
* `anova()` with a rank-deficient `Z` matrix: `object 'QSdf' not found`.
* print.anova.rma wraps the LRT table at width 80; the Full row has blank test cells; the `tau^2` column is dropped for FE or NA.

## Tolerance rule for rma.ls texts (the only non-exact comparison)

Until 2026-11-30 rma.ls was fitted with a BFGS stand-in for R's `nlminb`, and the printed numbers of 39 rma.ls texts differed
in the last digit(s). nlminb is now R's own algorithm (the PORT routine DRMNF, see `PROVENANCE-rma-uni.md`): 27 texts on
x86_64 Linux and 32 on arm64 macOS still need this rule, all through the standard errors of the scale coefficients (numerical
Hessian), and the three confint texts that failed before are exact now.
For texts whose id contains `ls_` (and `anova-Za-Z`) that fail the exact comparison, `runtests_print_rma.jl` compares token by token:
every non-numeric token must be identical, every numeric token must agree to relative 5e-3 (absolute floor 2e-4). The largest gap
measured over these texts is 1.6e-3. They are reported separately ("ls-tolerant") from the exact passes and never added to them.
A p-value that flips between `<.0001` and a number, or a star that changes, is NOT tolerated.

## Not matched

3 texts: `confint-ls_REML`, `confint-lv90-ls_REML`, `confint-d2-ls_REML`. The upper bound of alpha.1 is 2.3535 (Julia) against 2.3114 (R),
because the profile likelihood has several local optima and the two optimisers stop in different ones (PROVENANCE-rma-methods.md).
Result: 517 of 520 pass (478 exact, 39 ls-tolerant).

## Not covered

`print` methods of other groups (forest, funnel, escalc, rma.mv), `transf` functions given as R closures, `print` with `time`.
