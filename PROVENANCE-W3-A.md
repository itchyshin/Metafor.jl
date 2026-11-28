# PROVENANCE W3-A (Julia, round 1)

Ported from metafor 5.3-4 (R/radial.rma.r, labbe.rma.r, baujat.rma.r, llplot.r, qqnorm.rma.r, regplot.rma.r), GPL-2.0-or-later.
Oracle: planning/w3/oracle-w3-a.json (real R traces). Result: 46 of 47 cases pass (`runtests_w3_a.jl`); pilot `runtests_s4.jl` 57/57.

Files: src/port/w3_trace.jl, w3_render.jl, w3_radial.jl, w3_labbe.jl, w3_baujat.jl, w3_llplot.jl, w3_qqnorm.jl, w3_regplot.jl.
Not edited: MetaforPort.jl (tests include the w3 files directly).

## Gap
- `llplot.OR` fails at rtol 1e-10: max abs gap 1.8e-11 on values near 0.147 (relative about 1.3e-10; earlier variant: max rel 4.4e-10, mean 7e-12).
  Cause: BiasedUrn::dFNCHypergeo (stocc, GPL) sums terms whose log(n!) is about 1e6, so results carry floating-point rounding of order 1e-11 that depends on exact operation order. The port follows the stocc algorithm (Cornfield-mean start, incremental log-factorial) but is not bit-identical. `llplot.OR.scale` and GEN pass.
## Not ported (raise NotImplementedInPort)
- qqnorm `envelope=TRUE` (default) and `label="out"` (R RNG-based bootstrap); only `envelope=false` is ported.
- labbe `pi=true` for MH/Peto; IRR/IRD/IRSD measures.
## Adaptations
- Julia fits keep no `outdat.f` or labels, so labbe/baujat (MH/Peto) take `tables=(ai,bi,ci,di)` and `slab`; radial/qqnorm (MH/Peto) take `slab`.
- Expression labels are compared as R's deparsed text; unreproducible expression/function labels are counted as skipped.
- Rendering (CairoMakie) is a simplified replay: `mtext` maps to axis label/title, `xpd` clipping not reproduced. Smoke-tested on radial only.
