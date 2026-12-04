# Examples of R help page trimfill (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

### meta-analysis of the log risk ratios using an equal-effects model
res = rma(dat.yi, dat.vi; data=dat, method="EE")
taf = trimfill(res)
@rec "L14" taf
@step "L15" funnel(taf; draw=false)        # R: funnel(taf, cex=1.2, legend=list(show="cis")); cex and legend are not accepted here for trim-and-fill results yet

### estimator "R0" also provides test of H0: no missing studies (on the chosen side)
taf = trimfill(res; estimator="R0")
@rec "L19" taf

### meta-analysis of the log risk ratios using a random-effects model
res = rma(dat.yi, dat.vi; data=dat)
taf = trimfill(res)
@rec "L24" taf
@step "L25" funnel(taf; draw=false)

### the examples above are equal-equal and random-random approaches

### illustration of an equal-random approach
res = rma(dat.yi, dat.vi; data=dat, method="EE")
taf = trimfill(res)
filled = (yi=taf.yi, vi=taf.vi, fill=taf.fill)
@rec "L33" filled
@rec "L34" rma(filled.yi, filled.vi; data=filled)
