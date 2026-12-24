# Examples of R help page qqnorm.rma (metafor 5.3-4), translated to Julia.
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
### draw QQ plot
@step "L13" qqnorm(res; grid=true)
### fit mixed-effects model with absolute latitude as moderator
res = rma(dat.yi, dat.vi; mods="~ ablat", data=dat)
### draw QQ plot
@step "L22" qqnorm(res; grid=true)
