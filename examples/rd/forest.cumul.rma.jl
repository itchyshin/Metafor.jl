# Examples of R help page forest.cumul.rma (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
# every plot call uses this package's trace recorder (nothing is drawn)
### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat_bcg.author, dat_bcg.year)]
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, slab=slab)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; data=dat, slab=slab)
### fit random-effects model
### draw cumulative forest plots
x = cumul(res; order=dat_bcg.year)
@step "L17" forest_cumul_trace(x)
@step "L18" forest_cumul_trace(x; xlim=[-4, 2.5], alim=[-2, 1], steps=7)
# the same call again, kept so the earlier step names stay valid
x3 = cumul(res; order=dat_bcg.year)
@step "L17_w3" forest_cumul_trace(x3)
@step "L18_w3" forest_cumul_trace(x3; xlim=[-4, 2.5], alim=[-2, 1], steps=7)
# Mantel-Haenszel
res = rma_mh(; measure="RR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg, slab=slab)
### meta-analysis of the (log) risk ratios using the Mantel-Haenszel method
### draw cumulative forest plot
x = cumul(res; order=dat_bcg.year)
@step "L26" forest_cumul_trace(x; xlim=[-4, 2.5], alim=[-2, 1], steps=7)
x3 = cumul(res; order=dat_bcg.year)
@step "L26_w3" forest_cumul_trace(x3; xlim=[-4, 2.5], alim=[-2, 1], steps=7)
