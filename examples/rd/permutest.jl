# Examples of R help page permutest (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

### random-effects model
res = rma(dat.yi, dat.vi; data=dat)
@rec "L13" res

# Julia: the permutation tests with exact=TRUE and the plot are \dontrun in R and are not translated

### mixed-effects model with two moderators (absolute latitude and publication year)
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)
@rec "L24" res

### number of iterations required for an exact permutation test
@step "L27" @rec "L27" permutest(res; exact="i")

### mixed-effects model with a categorical and a quantitative moderator
res = rma(dat.yi, dat.vi; mods="~ ablat + alloc", data=dat)
@rec "L46" res

# Julia: the permutest() calls that follow are \dontrun in R and are not translated
