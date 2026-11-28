# PROVENANCE: W4 group "influence"

Files: `src/metafor_port/w4_influence.py` (Python), `src/port/w4_influence.jl` (Julia, submodule `W4Influence`),
tests `tests/port/test_w4_influence.py`, `test/port/runtests_w4_influence.jl`. Oracle
`planning/w4/oracle-w4-influence.json` from `planning/w4/make-w4-influence.R` (real R, metafor 5.3-4,
metadat datasets dat.bcg, dat.konstantopoulos2011, dat.berkey1998).

Ported line by line from the pinned R source (commit 0031b3e): leave1out.rma.{uni,mh,peto}.r,
cumul.rma.{uni,mh,peto}.r, hatvalues.rma.{uni,mv}.r, weights.rma.uni.r, rstandard.rma.{uni,mh,peto,mv}.r,
rstudent.rma.{uni,mh,peto,mv}.r, influence.rma.uni.r, cooks.distance.rma.{uni,mv}.r, dfbetas.rma.{uni,mv}.r,
and .rstudent.rma.mv / .cooks.distance.rma.mv / .dfbetas.rma.mv in misc.func.hidden.rma.mv.r.
Original R code Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.

## Tolerances (default rtol 1e-10, atol 1e-12)

atol 1e-12 only matters for values that are zero or nearly zero (R sets residuals below 100*eps to 0).

| cases | override | measured gap | reason |
|---|---|---|---|
| model `REML_mods` (mods = ablat + year), all quantities | rtol 1e-9, atol 1e-9 | abs 2.0e-10 (dffits 3e-3, rel 6.8e-8); rel <= 5.7e-10 elsewhere | `year` (about 1970) makes X'WX badly conditioned; the REML iterations stop at slightly different tau2 |
| model `kon_mods` (rma.mv, mods = year), all quantities | rtol 1e-9, atol 1e-9 | abs 4.7e-11 (rel 2.5e-8 on dfbetas 1.6e-3); rel <= 4.2e-10 elsewhere | same conditioning, with variance components fixed at R's values |
| rma.mv rstudent / cooks.distance / dfbetas with reestimate=TRUE | rtol 1e-4, atol 1e-6 | abs 1.3e-5 (rel 2.7e-5, berkey cooks.distance); abs 6.3e-7 (rel 1.0e-3 on a value of 6e-4, kon_mods dfbetas) | every refit is optimised; R uses nlminb (stops short of the optimum, see PROVENANCE section S3), the port BFGS + Newton. The same cases with reestimate=FALSE match to 1e-10 |

rma.mv cases without re-estimation (hatvalues, rstandard, reestimate=FALSE) are run on a model whose variance
components are fixed at R's estimates, so no optimiser is involved and the default tolerance applies.

## R quirks reproduced

* leave1out under na.fail: R neither expands to k.f nor sets `slab` (no branch for na.fail).
* rma.mh / rma.peto refits run under the caller's na.action: under na.fail every refit that includes a table with
  NA yi/vi stops in R, so leave1out / cumul give NA for those rows.
* `x$outdat` (used by leave1out.rma.mh) holds the cells after the `to[2]`/`add[2]` adjustment.
* leave1out / cumul with transf=TRUE on an RD model: no transformation, but `transf` is reported as TRUE.

## Not ported here

weights.rma.mv, cumul `data` element, robust.rma objects, rma.mh measures IRR/IRD (pilot does not port them),
parallel / progbar / time / code1 / code2 options, `.digits` / mfopt digit overrides.
