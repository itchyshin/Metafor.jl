# PROVENANCE-escalc: escalc() core (src/port/escalc.jl)

Faithful translation of metafor 5.3-4 (pinned commit 0031b3e) `R/escalc.r`, `R/cmicalc.r`, `R/replmiss.r` and the helpers in
`R/misc.func.hidden.r` / `misc.func.hidden.escalc.r` (`.getx`, `.chksubset`, `.getsubset`, `.expand1`, `.chkdots`,
`.set.digits`, `.chkyisize`, `.Fcalc`, `.convp2t`, `.convp2f`, `.wmean`, `.make.unique`, `.trapezoid`). Copyright (C)
Wolfgang Viechtbauer; GPL-2.0-or-later. `.rtet` is in the pilot file `tetrachoric.jl` (unchanged).

Files: `src/port/escalc.jl` (rewritten, extends the pilot), `test/port/runtests_escalc.jl`, `EXPORTS-escalc.txt`.
The pilot tests `runtests_s1.jl` (288 pass, 1 broken as before) and `runtests_s5.jl` (18 pass) still pass, and so does the
escalc-methods test of the other group (296 pass, 1 broken).

## Coverage
All 90 measure codes of `escalc()` plus `GEN` (and `HR`/`HD`, which fail exactly as in R), every vtype code, `add`/`to`/
`drop00`/`correct`, `onlyo1`/`addyi`/`addvi`, `var_names`, `add_measure`, `append`, `replace`, `slab`, `subset`,
`include`, `flip`, `digits`, `cutoff`, `data` (data frame, NamedTuple, Dict, chained `escalc` object), vector inputs,
`GEN` with `yi`/`vi`/`sei`/`ni`, and the R errors. Pilot behaviour is preserved: `Escalc` keeps its fields and gains a
sixth field `frame` (the full R data frame, `EsFrame`) with `ni`/`slab`/`measure` column attributes, row names, `digits`,
`yi.names`, `vi.names`. Keyword names: `var.names` is `var_names`, `add.measure` is `add_measure`.

## Test run (final)
`julia --project=test/port test/port/runtests_escalc.jl`: all 2253 `escalc(...)` calls of the oracle are executed
(612 of them are recorded R errors). Result: 2195 pass, 58 known-broken, 0 fail.
* R errors: all 612 raise an error in this package and the message equals R's text (0 message differences).
* Warnings: R warned in 137 cases; this package warned in 135 of them (text is mostly R's). Missing: D-RTET-drop00 and
  D-RTET-drop00-to-all (R: "Could not estimate sampling variance of tetrachoric correlation coefficient"; see below).
  This package never warns where R does not.
* Cases that call methods on escalc objects (`[`, `$<-`, cbind, rbind, summary, aggregate, `attr`) are skipped (238
  cases); the 6 `kind = print` cases that call escalc() are run through the existing show().

## Unmatched cases (not weakened)
1. RTET and ZTET (56 cases: A-RTET, A-ZTET, A-data-RTET, A-data-ZTET, C-RTET-vtype-*, C-ZTET-vtype-*, D-RTET-*, D-ZTET-*).
   yi agrees. vi (via `.rtet`: pmvnorm, optimize, Nelder-Mead optim, optimHess with step 1e-3 of a near-round-off
   function) agrees to a measured maximum relative gap of 7.7e-10 (RTET/ZTET to=all/if0all add=1), 6.3e-10 (add=0.5),
   3.2e-10 (A-ZTET, default). Tolerance 1e-10 is not met, so these are `@test_broken` (the harness requires gap < 1e-8
   and no other issue). In the cases without added 0.5 for zero cells (A-RTET, C-RTET-*, D-RTET-to-none/add-0/drop00)
   row 4 has a flat likelihood: R's Hessian is singular (vi = NA, warning), this package's is positive definite (finite vi),
   so NA positions differ (this is why those two warnings are not emitted). ZTET with the same rows hides this because R
   returns a finite vi after the z transformation of the other rows; only the 3.2e-10 gap shows. The cause is in
   `tetrachoric.jl` (pilot, not owned by this task).
2. G-print-escalc-digits-attr-2 and G-print-escalc-digits-attr-list (2 cases). Cell values are identical. The oracle's
   console was wider than 80 characters, the existing `show(::Escalc)` wraps at 80 (R's default width) and repeats the row
   names for the second block of columns. Also `show()` takes `digits` as an argument, R's print.escalc takes it from the
   `digits` attribute; the test passes the attribute explicitly. `print_s5.jl` was not modified.

## Reproduced R behaviours that look suspicious (kept on purpose)
* `cutoff` given and exceeded: R fails with "object 'addtxt' not found" (`.chkyisize` defines `addtxt` only when no
  cutoff is supplied). Reproduced (E-cutoff-small, E-chkyisize-COR-vs-ZCOR, F-GEN-cutoff-ignored). A cutoff that is not
  exceeded is silent. The "unusually large" warning is cached per yi vector (R's `yichecks`).
* `measure` in HR, HD, or GEN without `yi`: R fails with `argument "vi" is missing, with no default` (no code path).
* CLESN/AUCN with only n1i, n2i, ri: fails with "Cannot find the object/variable ('qnorm(ai) * sqrt(2)') ...".
* OR/OR2D*/MPORM with vtype AV and addvi=FALSE uses the adjusted `n1i`, `n2i` (not the unadjusted sizes); MPORM with
  addvi=FALSE uses the adjusted `bi` in `deltai.u`.
* POMPMD: `mini`, `maxi` are not subsetted (they are used before subsetting).
* ROMC/CVRC vtype LS2 contain the extra terms of R's current formulas (not the "incorrect" commented variants).
* `vtype` NA or unknown anywhere is an error ("Unknown 'vtype' argument specified."); a vtype vector shorter than k
  fails with "missing value where TRUE/FALSE needed".
* NA versus NaN: R recodes the pair (yi, vi) to NA only for NaN (`is.nan`), never for NA, so `yi = NA` keeps a finite
  `vi` (e.g. MD, ABT, ZCOR, GEN). This package reproduces this with R's NA payload (NaN with low word 1954, `_ES_NA`) that
  survives arithmetic and `_log`/`_sqrt`/`_asin`/`_qnorm`; Inf in either is recoded with a warning.
* `ni` column attribute: for GEN without `ni` no `ni` attribute exists; with `include`/`replace = FALSE` it is updated
  only at the replaced rows (NA elsewhere). `slab` NA is an error; duplicates are made unique; a numeric `slab`
  stays numeric; `yi` columns carrying a `slab` attribute (GEN) supply it when `slab` is not given and its length fits.
* Extra arguments (`...`) only warn ("Extra argument ('x') disregarded."), `formula=`/`weights=` fail.
* `flip`: logical NA is FALSE; numeric flip multiplies yi and squares into vi.
* The `to="only0"` zero test ignores NA cells; `drop00` applies before adding.
* R2F/ZR2F evaluate 1e5 noncentral-F densities per row; `dnbeta` is translated from R's nmath (series, 1e-15) using
  Distributions' accurate `logpdf(Beta/Poisson)`; agreement with R is within 1e-10 on all oracle cases.
* UCOR and the SMCR UB/H0 variances need gsl's 2F1: `_Fcalc` sums the Gauss series for x up to 0.9 and uses the
  connection formulas to 1 - x above that (closed form at x = 1); all oracle cases agree to 1e-10. Limit: a sample size
  that is not a whole number and lies within 0.002 of an even number, with `abs(ri)` below 0.001, falls back to the
  Gauss series cut at 2e7 terms (error at most 2e-8, relative). Tests: `test/port/runtests_jlfix6.jl`.

## Test inputs the JSON oracle cannot carry (case-specific, in the harness)
JSON loses: the R class of an input (factor vs character: `E-data-factor-char-columns-kept` column `f` compares by value
only; integer vs double), data-frame row names and attributes, matrix dimnames, Inf/NaN (written as null) and attributes
of vectors. The harness restores: row names r1..r13 for `b4`; integer (non-automatic) row names for `b1`, `b2`; the
column names tpos/tneg/cpos/cneg of `mat`; `dat.bcg` (columns of `eb` without yi/vi); the attributes of the chained
escalc object `e1` (ni, measure, yi.names, vi.names, digits); the inputs Inf/NaN of F-GEN-Inf-yi
(yi = c(Inf, .2, .3, NaN), vi = c(.1, .2, Inf, .4)); the `slab` attribute of the yi vectors of F-GEN-slab-from-yi-
attribute (c("a","b","c")) and F-GEN-slab-attr-wrong-length (c("a","b")). These were inferred from the expected output.
Column storage types (integer vs double) of carried-along data columns cannot be checked.

## Not covered
Timing: the full test takes about 80 s (R2F/ZR2F dominate). `ICC`/`ZICC` are not valid `measure` values in 5.3-4's list
(they are unreachable code in R) and are not translated. The R deprecation message for the formula interface is reproduced
only for `formula=`/`weights=` keywords and for a `~` argument value (`_ES_Formula`).
