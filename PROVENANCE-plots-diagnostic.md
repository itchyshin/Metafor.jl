# PROVENANCE: diagnostic plots (Julia, round 1)

Translated from metafor 5.3-4 (R/radial.rma.r, labbe.rma.r, baujat.rma.r, llplot.r, qqnorm.rma.r, regplot.rma.r), GPL-2.0-or-later.
Oracle: oracle-w3-a.json (real R traces). Result: 46 of 47 cases pass (`runtests_plots_diagnostic.jl`); pilot `runtests_s4.jl` 57/57.

Files: src/port/plot_trace.jl, plot_render.jl, radial.jl, labbe.jl, baujat.jl, llplot.jl, qqnorm_plot.jl, regplot.jl.
Not edited: src/Metafor.jl (tests include the w3 files directly).

## Gap
- `llplot.OR` fails at rtol 1e-10: max abs gap 1.8e-11 on values near 0.147 (relative about 1.3e-10; earlier variant: max rel 4.4e-10, mean 7e-12).
  Cause: BiasedUrn::dFNCHypergeo (stocc, GPL) sums terms whose log(n!) is about 1e6, so results carry floating-point rounding of order 1e-11 that depends on exact operation order. This package follows the stocc algorithm (Cornfield-mean start, incremental log-factorial) but is not bit-identical. `llplot.OR.scale` and GEN pass.
## Not translated (raise NotImplementedInPort)
- qqnorm `envelope=TRUE` (default) and `label="out"` (R RNG-based bootstrap); only `envelope=false` is translated.
- labbe `pi=true` for MH/Peto; IRR/IRD/IRSD measures.
## Adaptations
- Julia fits keep no `outdat.f` or labels, so labbe/baujat (MH/Peto) take `tables=(ai,bi,ci,di)` and `slab`; radial/qqnorm (MH/Peto) take `slab`.
- Expression labels are compared as R's deparsed text; unreproducible expression/function labels are counted as skipped.
- Rendering (CairoMakie) is a simplified replay: `mtext` maps to axis label/title, `xpd` clipping not reproduced. Smoke-tested on radial only.
