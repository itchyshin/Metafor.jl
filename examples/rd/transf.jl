# Examples of R help page transf (metafor 5.3-4), translated to Julia.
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

### average risk ratio with 95% CI (but technically, this provides an
### estimate of the median risk ratio, not the mean risk ratio!)
@rec "L30" predict(res; transf=exp)

### average risk ratio with 95% CI using the integral transformation
@rec "L33" predict(res; transf=transf_exp_int, targs=(tau2=res.tau2, lower=-4, upper=4))
### this also works
@rec "L36" predict(res; transf=transf_exp_int, targs=(tau2=res.tau2,))
### this as well
@rec "L39" predict(res; transf=transf_exp_int)
