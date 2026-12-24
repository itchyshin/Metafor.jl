# model_matrix, model_matrix_rma: rule R2 (R fault, not copied)

Covering records with failing cases: `model_matrix_fresh` (110 of 114; lane jl-update-simulate-allclasses-r2-j24; covers both names: model_matrix as owner record, model_matrix_rma as second record).
Other covering records without failures: `argsweep_model_matrix_fresh` 2/2 (model_matrix), `model_matrix_rma_fresh` 18/18 (model_matrix_rma).

## Failing cases (4), all R2

| name | record | case ids |
|---|---|---|
| model_matrix | model_matrix_fresh | model_matrix/MH_bcgna-default, model_matrix/PE_bcgna-default, model_matrix/MH_bcgna-na.omit, model_matrix/PE_bcgna-na.omit |
| model_matrix_rma | model_matrix_fresh | the same four |

## Live R reproduction (logs/01-r2-faults.log, section 5; R 4.6.0, metafor 5.3-4)

Data: dat.bcg with `ai[2] = NA` (the lane's bcgna data), `rma.mh(..., measure = "OR")` and `rma.peto(...)`.

- The R fit uses 12 studies (`x$k` = 12, `length(x$yi)` = 12, `length(residuals(x))` = 12, `sum(x$not.na)` = 12). `model.matrix(x)` under `na.omit` returns **13 rows** (13 x 1) for both rma.mh and rma.peto.
  For an `rma.uni` fit with missing values the same call returns k rows (11 x 2 in the log).
- Cause: `model.matrix.rma` returns `object$X` under `na.omit` and `object$X.f` under `na.exclude`/`na.pass`. `rma.mh` and `rma.peto` objects have **no `X` element**; they only have
  `X.f <- cbind(rep(1, k.f))` (source line 558 of `rma.mh`), built before the missing values are dropped (13 rows). `object$X` partial-matches `X.f` (log: fields starting with 'X': rma.mh `X.f`, rma.uni `X` and `X.f`;
  `identical(x$X, x$X.f)` is TRUE). So `na.omit` returns the unfiltered `X.f`. This is a code path that cannot be intended: `na.omit` is documented to return the rows of the fitted studies, and R's own `x$k`, `x$yi`, `residuals(x)` all say 12.
- Port (logs/02-port-demo.log section 5): `model_matrix(rma.mh / rma.peto; na_action = "na.omit")` gives 12 x 1, all ones; `na.exclude` gives 13 x 1, as R's `X.f` does; rma.uni gives 11 x 2 (na.omit) and 13 x 2 (na.exclude), as R does.
  Reference for "working behaviour": R's own `X.f[not.na, , drop = FALSE]` is 12 x 1 for both fits (logs/02-r-repaired.log), and R's na.exclude result is 13 x 1; port equals both (evidence/r2-port-vs-repaired-R.txt, section "model_matrix").
- The port's source says it returns `ones(k, 1)` for rma.mh/rma.peto (`_tr_X` in `src/port/tr_rma_model_object_utilities.jl`), and the record text states the port "returns the 12 rows that were fitted".

## Other reason these names read Partly (not a set-aside question)

`model_matrix_fresh` has no tolerance token in its R cases or Result text. Both names need a tolerance token wired as well before they can read Measured.
