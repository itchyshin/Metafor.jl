# formula, formula_rma: rule R2 (R fault, not copied)

Covering records with failing cases: `formula_allclasses_fresh` (78 of 79; lane jl-update-simulate-allclasses-r2-j24; covers both names). The other covering records
(`formula_fresh` 22/22, `formula_textutils_fresh` 87/87, `argsweep_formula_fresh` 2/2 for formula; `formula_rma_fresh` 23/23, `formula_rma_textutils_fresh` 87/87 for formula_rma)
have no failing case.

## Failing case (one)

| name | record | case id | rule |
|---|---|---|---|
| formula | formula_allclasses_fresh | formula/MH_bcg_OR-scale-error | R2 |
| formula_rma | formula_allclasses_fresh | formula/MH_bcg_OR-scale-error | R2 |

## Live R reproduction (logs/01-r2-faults.log, section 1; R 4.6.0, metafor 5.3-4)

Call: `formula(<rma.mh fit of dat.bcg, measure = "OR">, type = "scale")`.

- R stops with `missing value where TRUE/FALSE needed`, raised inside `if (type == "scale" && x$model != "rma.ls")` of `formula.rma`.
- Why this is a fault of R, not a behaviour to copy: `rma.mh` and `rma.peto` objects have no `model` field (`is.null(x$model)` is TRUE, `"model" %in% names(x)` is FALSE), so
  `x$model != "rma.ls"` is `logical(0)` and the `if` condition is not a TRUE/FALSE. The line was written to give the designed message
  `Can only use type='scale' for location-scale models.`; R gives exactly that message for an `rma.uni` fit (same log, line "formula(rma.uni, type='scale') [designed stop]").
  The same internal error appears for `rma.peto`. `formula(<rma.mh>, type = "mods")` works and returns NULL.
- Port (logs/02-port-demo.log, section 1, current worktree HEAD c728c1d): `formula(rma.mh fit; type="scale")` stops with the designed text
  `Can only use type='scale' for location-scale models.`; `type="mods"` returns `nothing` (R's NULL); same text for rma.peto and rma.uni. The port keeps the working behaviour
  (source: `formula_rma` in `src/port/tr_rma_model_object_utilities.jl`, `type == "scale" && !("rma.ls" in cls)` is tested before anything touches a missing field).
- The recorded difference is only the error text: R `missing value where TRUE/FALSE needed` against port `Can only use type='scale' for location-scale models.`

## Other reason these two names read Partly (not a set-aside question)

`formula_allclasses_fresh` has no tolerance token in its R cases or Result text (labels-summary.json, `reasons_not_measured`). The names will read Measured only after a tolerance
token is wired into that record, as well as the set-aside.
