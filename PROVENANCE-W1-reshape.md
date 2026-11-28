# PROVENANCE: W1 reshape group (Julia)

Port of R metafor 5.3-4 `to.long`, `to.table`, `to.wide`, `rcalc`, `blsplit`, `bldiag` (R/to.long.r, to.table.r,
to.wide.r, rcalc.r, blsplit.r, bldiag.r) and the helpers they use (`.make.unique`, `.shorten`, `.psort`,
`.chksubset`, `.getsubset`, `.diag`, `isSymmetric` tolerance, `as.character(<double>)`). GPL-2.0-or-later;
author of the R code: Wolfgang Viechtbauer.

Files: `src/port/reshape.jl` (self-contained `module Reshape`), `test/port/runtests_w1_reshape.jl`,
`W1-EXPORTS-reshape.txt`.

## Result (final run)
978 / 978 oracle cases pass (176 expected R errors all raise; 0 error-message differences, one case
excepted below). Per function: to.long 389, to.table 364, to.wide 59, rcalc 87, blsplit 32, bldiag 47.
Tolerance: rtol 1e-10 (not loosened); integers, strings, NA positions, names, row names, column order,
factor levels, class (vcovmat, sparse) exact.

## Unmatched / adapted items (no numeric gap anywhere)
- Two R-internal error texts are not metafor's: `to.table-RR-bcg-append_unused` and `to.table-OR-len1-vlong`
  (R "unused argument (...)") surface as a Julia `MethodError`; the test only requires an error. 
  `to.wide-hass-missing-grpvars` (R "argument grpvars is missing") also compared only as "errors".
- `to.wide-dd-all-onearm`: R's list-matrix quirk (every study has one arm) is emulated as an `RList` with R's
  odd names vector; matches the oracle.
- Integer vs double storage is not distinguished (Julia columns are `Float64`); oracle `typeof` is only
  checked as numeric.
- Collation (`sort`, `order`, `factor` levels) is an approximation of en_US ICU/glibc ordering (case-insensitive
  first, lower before upper on ties, punctuation ignored); all oracle cases agree.
- R `substitute`/NSE is not available: `to_long`/`to_table`/`rcalc` take vectors (or a `Symbol` column name with
  `data=`); `bldiag(...; order, ordered)` needs `ordered=true` when `order` is itself `order(...)` (R detects
  this from the deparsed call). `fun` in `blsplit` may be a function or a name string.
- Test harness evaluates the oracle's R call text with a small R-expression interpreter (in the test file).

## Warnings
The port emits `@warn` wherever R warns (587 oracle cases carry warnings): checked as presence per case,
0 missed, 0 extra. Texts are close to R's but not compared. `rcalc` list branch warns "Extra argument
('upper')" per element when `upper=TRUE` to mirror R.

## Representation / dependency notes for the lead
- Data frames: `RFrame` (names, columns, rownames); factors `RFactor`; arrays `RArray` (dimnames, `vcovmat`
  flag, may hold sparse data); lists `RList`; formulas `RFormula`. These are local to `Reshape`; not the pilot's
  escalc types (the pilot has none for factors/arrays).
- Uses stdlib `SparseArrays` (rcalc `sparse=TRUE`, Matrix-class inputs) and `Printf`; no new package deps.
