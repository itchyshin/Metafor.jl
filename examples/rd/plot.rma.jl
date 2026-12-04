# Examples of R help page plot.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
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
### plot results
@step "L10a" plot(res; qqplot=true)
### fit mixed-effects model with absolute latitude and publication year as moderators
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)
### plot results
@step "L10b" plot(res; qqplot=true)
