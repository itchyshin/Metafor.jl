# Examples of R help page confint.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat0 = load_dataset("dat.bcg")

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi

### meta-analysis of the log risk ratios using a random-effects model
res = rma(dat.yi, dat.vi; data=dat, method="REML")

### confidence interval for the total amount of heterogeneity
@rec "L17" confint(res)

### mixed-effects model with absolute latitude in the model
res = rma(dat.yi, dat.vi; mods="~ ablat", data=dat)

### confidence interval for the residual amount of heterogeneity
@rec "L23" confint(res)

### multilevel random-effects model
dk = load_dataset("dat.konstantopoulos2011")
@step "L26" rma_mv(dk.yi, dk.vi; random="~ 1 | district/school", data=dk)

### profile plots and confidence intervals for the variance components
# (profile()/confint(res, sigma2=...) lines are in \dontrun{} in R and are not translated)

### multivariate parameterization of the model
@step "L42" rma_mv(dk.yi, dk.vi; random="~ school | district", data=dk)

### profile plots and confidence intervals for the variance component and correlation
# (profile()/confint(...) lines are in \dontrun{} in R and are not translated)
