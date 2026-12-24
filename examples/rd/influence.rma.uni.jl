# Examples of R help page influence.rma.uni (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat)
### fit mixed-effects model with absolute latitude and publication year as moderators
### compute the diagnostics
inf = influence(res)
@rec "L18" inf
### plot the values
@step "L21" plot_infl(inf)
### compute Cook's distances, DFBETAS values, and hat values
@rec "L24" cooks_distance(res)
@rec "L25" dfbetas(res)
@rec "L26" hatvalues(res)
