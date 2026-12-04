# Examples of R help page plot.permutest.rma.uni (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### calculate log risk ratios and corresponding sampling variances
### random-effects model

dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

### only the model fit runs in R: permutest() and plot() are inside \dontrun{}, so they are not translated
res = rma(dat.yi, dat.vi; data=dat)
@rec "L13" res
