# Examples of R help page methods.confint.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### copy data into 'dat'
### calculate log risk ratios and corresponding sampling variances
### fit random-effects model
### get 95% CI for tau^2, tau, I^2, and H^2

dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; data=dat)

sav = confint(res)
@rec "L20" sav
### turn object into a regular data frame
@step "L23" @rec "L23" as_data_frame(sav)

### multivariate model (Berkey et al. 1998)
### copy data into 'dat'
b = load_dataset("dat.berkey1998")
### construct the block diagonal var-cov matrix of the estimates based on variables v1i and v2i
V = vcalc(1, b.author; rvars=[:v1i, :v2i], data=b)
### fit multivariate model
res = rma_mv(b.yi, V; mods="~ 0 + outcome", random="~ outcome | trial", struct_="UN", data=b)
### get 95% CI for variance components and correlation
sav = confint(res)
@step "L38" @rec "L38" sav
### turn object into a regular data frame
@step "L41" @rec "L41" as_data_frame(sav)
