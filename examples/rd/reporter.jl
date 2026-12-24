# Examples of R help page reporter (metafor 5.3-4), translated to Julia.
# The only call to reporter() is inside \dontrun in R, so it is not translated; only the model fit is run.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy BCG vaccine data into 'dat'
dat_bcg = load_dataset("dat.bcg")
slab = [string(a, ", ", Int(y)) for (a, y) in zip(dat_bcg.author, dat_bcg.year)]
### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, slab=slab)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat)
# Julia: the reporter(res) call is in the not-run block below
