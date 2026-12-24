# Examples of R help page blup (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat0 = load_dataset("dat.bcg")

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0)
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi

### meta-analysis of the log risk ratios using a random-effects model
res = rma(dat.yi, dat.vi; data=dat)

### BLUPs of the true risk ratios for each study
@rec "L15" blup(res; transf=exp)

### illustrate shrinkage of BLUPs towards the (estimated) population average
# L18-L27: the base-graphics shrinkage plot is not drawn (it is not a package function; R recorded no numbers for it).
blups = blup(res).pred
