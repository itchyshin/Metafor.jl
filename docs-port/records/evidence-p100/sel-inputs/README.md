# B1 pre-run (lane J4, 20 Dec 2026): do the two selection-model failures come from the inputs?

Measurement only. Nothing here is wired: no generator, check list, record, oracle, noise entry, tolerance or test was changed.
Port: Metafor.jl at `jl-merge-g2-20dec` 5fedd0e0. R 4.6.0, metafor 5.3-4 (Rlib-5.3-4). macOS arm64, one BLAS thread.

Cases: `S_negexppow/confint` (fits_selmodel) and `S_halfnorm/profile` (infer_profile, steps = 6). Fit chain as the oracle
(`make-jl-fits.R`): dat.bcg, `escalc("OR")`, `rma(yi, vi)` (REML), `selmodel(type)`, then `confint()` or `profile(steps = 6)`.

## 1. What each side was given (`inputs.R`, `roundtrip.R`, `roundtrip.jl`, `inputs-table.csv`)

- **R (oracle):** the doubles that `escalc()` returns, in memory.
- **Port (record):** the oracle JSON, written by `jsonlite::toJSON(digits = NA)`, i.e. 15 significant digits.
  Only 1 of 13 yi and 3 of 13 vi survive this unchanged; the largest relative change is 4.0e-15 (yi), 1.9e-15 (vi).
- A 17-digit decimal file is **not** a safe carrier for R: R's own reader returns a different double for one of the 13 yi
  (1 ulp). Julia's `parse` returns R's doubles exactly. The hex file (`sprintf("%a")`) is read exactly by both.

## 2. Same file to both sides (`run-R.R`, `run-port.jl`, `compare.py`, `equality-table.csv`)

83 numbers per run (fit estimates, confint tables, profile ll / beta / ci.lb / ci.ub for tau2 and delta).

| comparison | bit-equal | NA positions | worst relative gap | outside rel 1e-6 / abs 1e-8 |
|---|---|---|---|---|
| port vs R, both on R's exact doubles (hex) | 59 of 83 | agree (both NA, NA) | 2.2e-13 | 0 |
| port vs R, both on the 15-digit JSON values | 59 of 83 | agree (both 0.8775, 0.9367) | 2.2e-13 | 0 |
| port on 15 digits vs R on exact doubles (the published comparison) | 6 of 83 | 2 differ | 3.7e-2 | 8 |
| R on 15 digits vs R on exact doubles | 6 of 83 | 2 differ | 3.7e-2 | 8 |
| R on 17-digit text (1 yi 1 ulp off) vs R on exact doubles | 6 of 83 | 2 differ | 2.1e-2 | 8 |
| port on exact doubles vs port on 15 digits | 6 of 83 | 2 differ | 3.8e-2 | 8 |

So the failure is the inputs. Given the same numbers, the port reproduces R in every element, including R's NA upper limits
(R warns "Cannot obtain upper bound of profile likelihood CI due to convergence problems"). R itself moves by the same amount
between the two input sets: a change of at most 4e-15 in the data, or a single ulp in one yi, flips the negexppow limits
between NA and 0.877 / 0.937, and moves the halfnorm profile ci.lb / ci.ub at tau2 grid points 4 to 6 by up to 3.7e-2 (relative; finite elements only).

Note on the published page sentence ("matched with 15 digits, does not match with R's own 17-digit values"): the first half is
confirmed; the second half is **not reproduced** at 5fedd0e0. Julia parses the 17-digit file to R's exact doubles (13 of 13,
`roundtrip.jl`), i.e. the same input as the hex file, and on that input the port returns NA, NA as R does. How the 20 Dec run
reached its result is not on disk (only scratch scripts); a likely cause is that R, not the port, was fed the 17-digit text, which
R reads 1 ulp off in one yi (inferred, not shown).

## 3. Draft (not wired) new comparison

`oracle-sel-identical-inputs-DRAFT.json`: R's outputs for both cases, with the inputs embedded as hex (exact) and the sha256 of
the input file and of `run-R.R`. `record-sel-identical-inputs-DRAFT.json`: the port against it (S_negexppow/fit 7 of 7,
S_negexppow/confint 12 of 12, S_halfnorm/fit 4 of 4, S_halfnorm/profile 60 of 60; tolerance unchanged, rel 1e-6 / abs 1e-8,
NA positions exact). The old oracle and records are untouched. Wiring needs owner ruling B1.

Rerun: `Rscript inputs.R <oracle-jl-fits.json>`; `Rscript run-R.R <file> <out>`;
`julia --project=<clone> run-port.jl <clone> <file> <out>`; `python3 compare.py`; `python3 draft.py` (from this folder).
