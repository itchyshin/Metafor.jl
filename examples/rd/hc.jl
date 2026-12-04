# Examples of R help page hc (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### calculate log odds ratios and corresponding sampling variances
dat0 = load_dataset("dat.lee2004")
es = escalc("OR"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=dat0)
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi
@rec "L10" es
### meta-analysis based on log odds ratios
res = rma(dat.yi, dat.vi; data=dat)
@rec "L14" res
### funnel plot as in Henmi and Copas (2010)
@step "L17" funnel(res; yaxis="seinv", refline=0, xlim=(-3, 3), ylim=(0.5, 3.5), steps=7, digits=1, back="white", draw=false)
### use method by Henmi and Copas (2010) as a sensitivity analysis
@rec "L21" hc(res)
### back-transform results to odds ratio scale
@rec "L24" hc(res; transf=exp)
