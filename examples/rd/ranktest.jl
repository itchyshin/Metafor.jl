# Examples of R help page ranktest (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### calculate log risk ratios and corresponding sampling variances
### fit random-effects model
### carry out the rank correlation test

dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; data=dat)
@rec "L15" ranktest(res)
### pass the estimates and sampling variances directly
### can also pass the effect size estimates and corresponding sampling variances to the function
@rec "L18" ranktest(dat.yi; vi=dat.vi)
