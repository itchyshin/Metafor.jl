# PROVENANCE: group C (forest.rma options, forest.default, funnel.rma / funnel.default), Julia

Source: R metafor 5.3-4 (pinned 0031b3e): forest.rma.r, forest.default.r, funnel.rma.r, funnel.default.r,
misc.func.hidden.funnel.r (.funnel.legend). GPL-2.0-or-later. Test: `test/port/runtests_plots_forest_funnel.jl` against
`oracle-w3-c.json` (59 cases; call behind each case: make-w3-c.R). Rule: TRACE-SPEC (fn order, compared keys,
usr, return values); rtol 1e-10, REML-based cases 1e-8. Traces: trace files `julia-<case>.json`.

Files: `src/port/forest_default.jl` (forest.default), `src/port/funnel_extras.jl` (.funnel.legend, several-level shade ramp,
funnel.default); edits in `forest_trace.jl` (showweights, predstyle "shade"/"dist" inside forest(), `order_call`,
`predtail`, `efac` of length 2), `funnel_trace.jl` (legend, sample-size y-axes via `ni=`, several levels with the default
shade ramp, rma.mv objects, generic input for funnel.default), `plot_render.jl` (vector `rect`, scalar x with vector y in `text`,
legend plain labels). Run order of includes: see EXPORTS-plots.txt (round 3 block).

## Result: 58 of 59 cases pass, 1 fails (forest.mods2); 0 skipped labels

| group | cases | max abs gap |
|---|---|---|
| forest.rma (DL, FE, REML no-fit, pred line/shade/bar/dist, weights, header, atransf/transf, order, rows, annotate, digits, alim/olim, col/shade/lty, ilab, mlab/efac/plim, mods, OR, mh, peto, top/rowadj/textpos) | 30 of 31 | 5e-14 |
| forest.default (plain, ci, sei, subset+ilab) | 4/4 | 3.4e-14 |
| funnel.rma (yaxis sei/vi/seinv/vinv/wi, REML, FE, mods, addtau2 3 levels, back/shade/hlines/refline, atransf, limits, label all/3, legend pvals/cis, rstandard/rstudent, OR sqrtni, mh, peto, rma.mv) | 24/24 | 5.1e-13 |
| funnel.default (plain, ni/lni, sei two levels, subset) | 4/4 | 5e-14 |

The legend labels (R expressions) are rebuilt with a translation of R's deparse() line breaking and match R's text exactly.

## Unmatched

- forest.mods2 (DL, ~ ablat + year): polygon x differs from R by 3.7e-11 absolute (1.03e-10 relative, rtol 1e-10 + atol 1e-12
  rule) at the worst point. Cause (same as the Python version): the design is ill conditioned (year ~ 1950), R's own fit carries
  rounding error of about 5e-11 in tau2 and QE (the Python version's 60-digit check found this package's value the closer to the exact
  one). Not fixed and the tolerance is not weakened. Fit code belongs to the rma group.

## Private constructions in the test (fit classes lack fields; owners not edited)

- rma_mv: R's rma.mv(yi, vi, random=~1|trial) stops at sigma2 = 0.31324353332939392 (nlminb), not at the REML optimum
  0.31324325813648585 (a 9e-8 relative difference, giving a 2.5e-8 gap in xlim). The test builds this package's rma_mv with
  `sigma2=[0.31324353332939392]` held fixed and `measure="RR"` (then funnel.mv matches at 9e-15).
- rma_uni has no `ni`: funnel.OR.ni passes `ni=` (n1 + n2) to `funnel_trace`.
- forest.order.vec: R tests `grepl("^order\\(", deparse1(substitute(order)))`; inside the oracle harness this is the value,
  so R sorts by the vector as keys. This package does the same unless `order_call=true` (then the vector is the permutation).

## R behaviour that is reproduced

- `funnel(yaxis="wi")` of an rma.mh / rma.peto fit that has studies without an estimate (k.yi < k): funnel.rma() replaces
  `x$not.na` by `x$not.na.yivi` before it calls `weights(x)`, so `weights()` writes its k weights into k.yi places. R warns
  ("number of items to replace is not a multiple of replacement length") and draws the first k.yi weights against the k.yi
  studies, so from the first study without an estimate on a point carries the weight of an earlier row of the data. Same
  vectors and same warning here (`funnel_trace.jl`); `weights()` itself returns the k weights, as in R. Test:
  `test/port/runtests_jlfix6.jl` (12 fits, 18 cases).

## Not covered / known limits

- forest_trace: `preddist` not translated; predstyle "shade"/"dist" with `transf` only for exp and tanh; `predlim` with `transf` not
  translated; `showweights="rowsum"` (rma.mv only) not translated; rma.mv / rma.ls / rma.glmm / selmodel forests not translated.
- funnel_trace: trimfill / selmodel / rma.ls objects not translated; rma.mv with moderators not tested; legend for trimfill objects
  not translated. funnel_default: `ni` from `attr(yi, "ni")` is replaced by the `ni=` keyword.
- cex.adj (strheight of "O") is the approximation noted in PROVENANCE-plots-model; no 13-study case reaches the threshold.
- Rendering (CairoMakie, figenv): smoke-run for forest (predstyle dist and shade+weights, forest.default) and funnel (legend with
  three levels, funnel.default); the PNGs were looked at for two of them (forest dist, funnel legend), not compared with R.
