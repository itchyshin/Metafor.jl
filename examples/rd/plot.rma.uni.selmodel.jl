# Examples of R help page plot.rma.uni.selmodel (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))


### copy data into 'dat' and examine data
dat = load_dataset("dat.hackshaw1998")
### fit random-effects model using the log odds ratios
res = rma(dat.yi, dat.vi; data=dat, method="ML")
@rec "L13" res

### fit step selection model
sel1 = selmodel(res; type="stepfun", steps=[0.05, 0.10, 0.50, 1.00])
### plot selection function
@step "L19" plot(sel1; scale=true, draw=false)   # Julia: draw=false computes the curve without a graphics package
### fit negative exponential selection model
sel2 = selmodel(res; type="negexp")
### add selection function to the existing plot
@step "L25" plot(sel2; add=true, col="blue", draw=false)
### plot selection function with CI
@step "L28" plot(sel1; ci="wald", draw=false)
### plot selection function with CI
@step "L31" plot(sel2; ci="wald", draw=false)
