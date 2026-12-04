# Examples of R help page update.rma (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

### fit random-effects model (method="REML" is default); fit_call() registers the call for update_rma()
res = fit_call(rma_uni, dat.yi, dat.vi; data=dat, digits=3)
@rec "L13" res

### fit mixed-effects model with two moderators (absolute latitude and publication year)
res = update_rma(res, "~ ablat + year")   # Julia: R update() is update_rma()
@rec "L17" res

### remove 'year' moderator
res = update_rma(res, "~ . - year")
@rec "L21" res

### fit model with ML estimation
@rec "L24" update_rma(res; method="ML")

### example with rma.glmm()
@step "L27" (global res = fit_call(rma_glmm; measure="OR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg, digits=3))
@step "L28" (global res = update_rma(res; mods="~ ablat"))
@rec "L29" res

### fit conditional model with approximate likelihood
@step "L32" @rec "L32" update_rma(res; model="CM.AL")
