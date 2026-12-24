# Examples of R help page profile.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log odds ratios and corresponding sampling variances
dat0 = load_dataset("dat.bcg")
es = escalc("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0)

### fit random-effects model using rma.uni()
res = rma(es.yi, es.vi)

### profile over tau^2
@step "L10a" profile(res; progbar=false)

### adjust xlim
@step "L10b" profile(res; progbar=false, xlim=[0, 1])

### specify tau^2 values at which to profile the likelihood
@step "L10c" profile(res; progbar=false, steps=vcat(collect(range(0, 0.2; length=20)), collect(0.3:0.1:1.0)))

### change data into long format
dl = to_long("OR"; ai=dat0.tpos, bi=dat0.tneg, ci=dat0.cpos, di=dat0.cneg, append=false)
col(d, nm) = d.columns[findfirst(==(nm), d.names)]
lab(c) = c isa RFactor ? Metafor.Reshape.labels(c) : c
study = lab(col(dl, "study"))

### set levels/labels for group ("con" = control/non-vaccinated, "exp" = experimental/vaccinated)
group = [string(g) == "2" ? "con" : "exp" for g in lab(col(dl, "group"))]   # R: factor(group, levels=c(2,1), labels=c("con","exp"))
out1 = Float64.(col(dl, "out1")); out2 = Float64.(col(dl, "out2"))

### calculate log odds and corresponding sampling variances
el = escalc("PLO"; xi=out1, mi=out2)
dat_long = (study=study, group=group, out1=out1, out2=out2, yi=el.yi, vi=el.vi)
@rec "L33" dat_long

### fit bivariate random-effects model using rma.mv()
fit(; kw...) = rma_mv(dat_long.yi, dat_long.vi; mods="~ group", random="~ group | study", struct_="UN", data=dat_long, kw...)
res = fit()
@rec "L37" res

### profile over tau^2_1, tau^2_2, and rho
### note: for rho, adjust region over which profiling is done ('zoom in' on area around estimate)
# Julia: the profile() calls for tau^2_1, tau^2_2 and rho are in R's not-run block; see the not-run block below

### an example where the peak of the likelihood profile is at 0
es = escalc("RD"; n1i=:n1i, n2i=:n2i, ai=:ai, ci=:ci, data=load_dataset("dat.hine1989"))
res = rma(es.yi, es.vi)
@step "L52" profile(res; progbar=false)
