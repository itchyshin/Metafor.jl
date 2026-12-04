# Examples of R help page vcov.rma (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
### fit mixed-effects model with absolute latitude and publication year as moderators
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)
### var-cov matrix of the fixed effects (i.e., the model coefficients)
@rec "L16" vcov(res)
### marginal var-cov matrix of the observed log risk ratios
@rec "L19" round.(vcov(res; type="marginal"); digits=3)
### var-cov matrix of the fitted values
@rec "L22" round.(vcov(res; type="fitted"); digits=3)
### var-cov matrix of the residuals
@rec "L25" round.(vcov(res; type="resid"); digits=3)
