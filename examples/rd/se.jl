# Examples of R help page se (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
### fit mixed-effects model with absolute latitude and publication year as moderators
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)
@rec "L13" res
### extract the model coefficients
@rec "L16" coef(res)
### extract the standard errors
@rec "L19" se(res)
