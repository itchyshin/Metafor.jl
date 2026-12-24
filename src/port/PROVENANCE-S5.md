<!-- SPDX-License-Identifier: GPL-2.0-only -->
# PROVENANCE, slice S5 (text output) and the S4 figure fixes

Derived from metafor 5.3-4 (pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL (>= 2) in the original; this port is distributed under GPL-2.0-only (NOTICE).

## R files ported (to `print_s5.jl`)

`print.rma.uni.r`, `print.summary.rma.r`, `print.escalc.r`, `print.list.rma.r` (predict, leave1out),
`print.confint.rma.r`, `print.anova.rma.r` (type `Wald.btt` only), `formatters.r` (`fmtx`, `fmtp`, `fmtt`),
`misc.func.hidden.r` (`.print.vector`, `.print.table`, `.format.btt`, `.space`, `.get.digits`).
Plain-text path only (no crayon styling). `show(io, MIME"text/plain"(), x)` writes what R's `print(x)` writes,
including the blank lines of `.space()`. R's `capture.output()` drops the last newline, so the expected text is
`oracle * "\n"`.

## Verification

`test/port/runtests_s5.jl` compares 11 outputs with real R text (`planning/p5/oracle-s5.json`, `dat.bcg`),
exactly: escalc print and head (including R's 80-column wrapping of data frames), rma (RE, mods, FE), summary
(fit-statistics block), predict (transf=exp; newmods), confint, anova (btt), leave1out. All 11 are equal
character for character; no unresolved text gap on this example.

## Deviations / not ported

- `Escalc` gained an optional `data` field (kwarg `data=` of `escalc`, a `NamedTuple` of columns) that is only
  carried along for printing; R's `escalc(data=)` also lets `ai=` etc. name columns (not ported). Without `data`
  only `yi` and `vi` are printed. `head(x::Escalc, n=6)` is new.
- `predict(::RmaUni)` and `leave1out(::RmaUni)` now return `PredictRma` / `Leave1outRma` (structs with the
  former NamedTuple field names; `keys`, `p[:pred]` work, `getfield` works) instead of a `NamedTuple`.
  `tau2` of `Leave1outRma` is `nothing` for FE/EE/CE models. `Confint` gained a `fixed_names` field.
- Data-frame number formatting (`_rformat_num`) emulates `format()` with 7 significant digits in fixed
  notation only (no scientific notation); used only for non-formatted data columns of `escalc` and the `df` column.
- Not printed: `robust.rma`, `rma.ls`, `rma.uni.selmodel`, trim-and-fill, the `cr.lb`/`cr.ub` elements, `vcov`/`addx`
  output of predict, anova types other than `Wald.btt` (a `NotImplementedInPort` is thrown), the message about an empty
  confidence set for tau^2. Digits are fixed to R's default (4, p-values at least 2); a `digits` keyword is available on
  `show(io, MIME, x; digits=...)` for escalc, list, confint and anova results.
- `summary(x::RmaUni)` extends `Base.summary` and returns a `SummaryRma` wrapper (field access forwarded).

## Other fixes in this round

- `uni_methods.jl`: `x.slab[x.ids]` was wrong when `subset` is used (`slab` is already subset, `ids` index the
  original data). Fixed in `predict`, `rstandard`, `rstudent`, `blup`, `ranef`, `leave1out`, `influence`; regression test
  in `runtests_s2.jl` ("slab with subset"), which failed before the fix. `forest`/`funnel` index a user-supplied
  `slab` (original length) with `ids`, which is correct.
- `forest.jl`: labels and annotations are measured after layout; if a label would reach the drawn intervals/polygons
  (or the annotation text would reach them on the right) the plot region is widened so that they sit outside. The
  returned layout (`xlim`, `areas`, ...) is unchanged (parity tests pass); only the drawn region differs.
- `funnel.jl`: shading rank is now by region width (levels in any order), default shades are distinct from the grey
  background, the shaded region extends to the bottom edge of the plot for `seinv`/`vinv`, polygons use `Float64`
  points and no stroke.
