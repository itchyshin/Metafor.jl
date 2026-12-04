# Examples of R help page residuals.rma (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat)
### compute the studentized residuals
@rec "L18" rstudent(res)
### fit mixed-effects model with absolute latitude as moderator
res = rma(dat.yi, dat.vi; mods="~ ablat", data=dat)
### compute the studentized residuals
@rec "L24" rstudent(res)
