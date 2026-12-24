# Examples of R help page plot.infl.rma.uni (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat0 = load_dataset("dat.bcg")
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat0.author, dat0.year)]
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat0, slab=slab)
dat = copy(dat0)
dat.yi = es.yi
dat.vi = es.vi
### fit mixed-effects model with absolute latitude and publication year as moderators
res = rma(dat.yi, dat.vi; mods="~ ablat + year", data=dat, slab=slab)

### compute the diagnostics
inf = influence(res)

### plot the values
@step "L10a" plot_infl(inf)
### show the abbreviated study labels on the x-axis (R: par(mar=c(8,4,4,2)) before, par(op) after)
### show the abbreviated study labels on the x-axis
@step "L10b" plot_infl(inf; slab_style=3, las=3)
### select which plots to show
@step "L10c" plot_infl(inf; plotinf=1:4)
### plot the DFBETAS values
@step "L10d" plot_infl(inf; plotinf=false, plotdfbs=true)
