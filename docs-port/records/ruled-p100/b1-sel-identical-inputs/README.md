# B1: the two selection-model cases compared with identical inputs (lane jl-p100-ruled, 20 Dec 2026)

Owner ruling B1 (20 Dec 2026, answered "Yes" in chat; `planning/w5/STATE-17dec.md`, section OWNER RULINGS): add a new comparison
for `S_negexppow/confint` and `S_halfnorm/profile` with identical exact inputs on both sides, as new files; the old oracle is not
touched; the page says so. It is not a set-aside, so the earlier ruling Q-E1 (No) stands.

## Why a new comparison

In the fits comparison (old oracle `planning/w5/jl-fits-j24/oracle-jl-fits.json`, record `selmodel_fresh` and `profile_fits_fresh`)
R ran on its own `escalc()` doubles, while the port read the oracle JSON, which holds 15 significant digits. 12 of 13 yi and 10 of 13 vi
differ by up to 4e-15 relative. Lane J4 (`records/evidence-p100/sel-inputs/README.md`) showed that for these two fits that alone
moves R: R on the 15-digit values returns 0.877 and 0.937 where R on its own doubles returns NA, NA, and its profile limits move by
up to 3.7e-2 relative. Given the same numbers, the port equals R.

## What was compared

- Input: `bcg-R-exact-hex.tsv` (copy of J4's file): R's own doubles of `escalc("OR", ...)` on dat.bcg, written with `sprintf("%a")`.
  R (`as.numeric`) and Julia (`parse`) both read hex exactly.
- Chain, as in the old oracle: `rma(yi, vi)` (REML) -> `selmodel(type = "negexppow")` -> `confint()`; and
  `selmodel(type = "halfnorm")` -> `profile(steps = 6)`.
- Elements: every element the two old cases compared (checked against the old oracle's case entries), plus the fit elements:
  the three `confint()` random-effects tables with `ci.null`, `lb.sign`, `ub.sign`; for both profile components the grid,
  `ll`, `beta`, `ci.lb`, `ci.ub`, `comps`, `ylim`, `vc`, `maxll`, `method`, and the top-level `comps`. 105 values (92 numbers or NA, 13 text).
  J4 compared 83 of these; this run extends J4's scripts to all elements of the old cases.
- Tolerance: unchanged from the old comparison (kind "opt": |port - R| <= 1e-8 or <= 1e-6 |R|; NA positions exact; text exact).

## Result (`record-sel-identical-inputs.json`, `equality-table.tsv`)

| case | values | bit-equal |
|---|---|---|
| S_negexppow/fit | 7 of 7 | 7 |
| S_negexppow/confint | 21 of 21 (both NA, NA for the two upper limits; R warns it cannot obtain the upper bound) | 21 |
| S_halfnorm/fit | 4 of 4 | 4 |
| S_halfnorm/profile | 73 of 73 | 49 |

Largest relative gap 2.2e-13. Negative control (in `make_record.py`): one R profile limit times 1.001 and one R bound sign changed fail
exactly the two cases. R's side reproduces J4's 83 values bit for bit.

Machine: macOS arm64, one BLAS thread, R 4.6.0, metafor 5.3-4 (`Rlib-5.3-4`), Julia 1.13.4, port at local commit 468436e0
(Julia source identical to `jl-merge-g2-20dec` 5fedd0e0).

## Files

- `run-R.R`, `run-port.jl`: the two sides (extend J4's `run-R.R`, `run-port.jl`).
- `R-out.txt`, `J-out.txt`: raw outputs. `make_record.py`: writes the four files below.
- `oracle-sel-identical-inputs.json` (new oracle: inputs as hex with sha256, R values, script sha256),
  `record-sel-identical-inputs.json` (per-value record), `equality-table.tsv`,
  `evidence-jl-sel-identical-inputs-ruled-20dec-fresh.jl` (the record in the format of `evidence.jl`; byte-identical copy in `docs-port/evidence_fresh/`).
- The old oracle and records are not edited. The replacement of the two old cases is declared in
  `docs-port/comparison_identical_inputs_ruled_b1_20dec.json` (read by the generator only once the integrator adds the reader; see the lane notes).

Rerun (from this folder, about 1 min): `R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript run-R.R bcg-R-exact-hex.tsv R-out.txt`;
`julia --project=<clone> run-port.jl <clone> bcg-R-exact-hex.tsv J-out.txt`; `python3 make_record.py`.

Not covered: other selection-model cases of the old comparison still read 15-digit inputs on the port's side (they match today);
other data sets; Linux.
