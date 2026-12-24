# Examples of R help page forest.default (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
# every plot call uses this package's trace recorder (nothing is drawn)
### calculate log risk ratios and corresponding sampling variances
dat0 = load_dataset("dat.bcg")
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat0.author, dat0.year)]
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0, slab=slab)
yi, vi = es.yi, es.vi
at5 = log.([0.05, 0.25, 1, 4, 20])
### default forest plot of the observed log risk ratios
@step "L13" forest_default_trace(yi; vi=vi, slab=slab)
sm = summary(es)
### directly specify the CI bounds
colv(e, nm) = e.frame.cols[findfirst(c -> c.name == nm, e.frame.cols)].v
@step "L17" forest_default_trace(yi; ci_lb=colv(sm, "ci.lb"), ci_ub=colv(sm, "ci.ub"), slab=slab)
### the with() function can be used to avoid having to retype dat$... over and over
@step "L20" forest_default_trace(yi; vi=vi, slab=slab)
### forest plot of the observed risk ratios (transform the estimates)
@step "L23" forest_default_trace(yi; vi=vi, slab=slab, transf=exp, alim=[0, 2], steps=5, xlim=[-2.5, 4], refline=1)
### forest plot of the observed risk ratios (transform the x-axis)
@step "L27" forest_default_trace(yi; vi=vi, slab=slab, atransf=exp, at=at5, xlim=[-10, 8])
### make all points the same size
@step "L31" forest_default_trace(yi; vi=vi, slab=slab, atransf=exp, at=at5, xlim=[-10, 8], psize=1)
### and remove the vertical lines at the end of the CI bounds
@step "L35" forest_default_trace(yi; vi=vi, slab=slab, atransf=exp, at=at5, xlim=[-10, 8], psize=1, efac=0)
### forest plot of the observed risk ratios with studies ordered by the RRs
@step "L39" forest_default_trace(yi; vi=vi, slab=slab, atransf=exp, at=at5, xlim=[-10, 8], order="est")
### forest plot of the observed risk ratios with studies ordered by absolute latitude
@step "L43" forest_default_trace(yi; vi=vi, slab=slab, atransf=exp, at=at5, xlim=[-10, 8], order=dat0.ablat)

### see also examples for the forest.rma function