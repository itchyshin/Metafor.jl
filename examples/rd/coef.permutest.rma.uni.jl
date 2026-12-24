# Examples of R help page coef.permutest.rma.uni (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
# The permutest()/coef() lines of the R example are in \dontrun{} and are not translated; only the model fit runs.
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
### carry out permutation test
# (permutest()/coef() lines are in \dontrun{} in R and are not translated)
@rec "DONE" nothing   # R recorded no numbers; this only (re)creates the output file so that errors are visible
