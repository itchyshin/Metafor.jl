# Examples of R help page fitstats (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
res1 = rma(dat.yi, dat.vi; data=dat, method="ML")
res2 = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat, method="ML")
### random-effects model
### mixed-effects model with absolute latitude and publication year as moderators
fs = fitstats(res1, res2)
### compare fit statistics
@step "L19" @rec "L19" (res1=fs[:, 1], res2=fs[:, 2])   # columns = models (R: colnames res1, res2)
### log-likelihoods
@step "L22" @rec "L22" logLik(res1)
@step "L23" @rec "L23" logLik(res2)
### deviances
@step "L26" @rec "L26" deviance(res1)
@step "L27" @rec "L27" deviance(res2)
### AIC, AICc, and BIC values
@step "L30" @rec "L30" AIC(res1, res2)
@step "L31" @rec "L31" AIC(res1, res2; correct=true)
@step "L32" @rec "L32" BIC(res1, res2)
