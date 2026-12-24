# Examples of R help page radial (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=load_dataset("dat.bcg"))
@rec "L10" es

### fit equal-effects model
res = rma(es.yi, es.vi; method="EE")
### draw radial plot
@step "L13" radial(res)
### abline(a=0, b=dat$yi[4], lty="dotted") adds a line to the R base-graphics device: no counterpart here
### the line from (0,0) with a slope equal to the log risk ratio from the 4th study
### points to the corresponding effect size estimate on the arc (i.e., -1.44)
@rec "L21" es.yi[4]

### random-effects model
### meta-analysis of the log risk ratios using a random-effects model
res = rma(es.yi, es.vi)
### draw radial plot
@step "L26" radial(res)
### center the values around the pooled estimate
@step "L28" radial(res; center=true)
### show risk ratio values on the y-axis arc
@step "L30" radial(res; transf=exp)
