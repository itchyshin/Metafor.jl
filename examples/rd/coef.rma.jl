# Examples of R help page coef.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat0 = load_dataset("dat.bcg")

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0)
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi

### fit mixed-effects model with absolute latitude and publication year as moderators
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)

### extract model coefficients
@rec "L16" coef(res)

### extract model coefficient table
# no coef(summary(res)) table accessor was found for rma.uni; the table columns are taken from the fit itself
@rec "L19" res estimate=res.beta
