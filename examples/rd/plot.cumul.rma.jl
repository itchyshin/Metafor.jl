# Examples of R help page plot.cumul.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
### random-effects model
res = rma(dat.yi, dat.vi; data=dat)

### cumulative meta-analysis (in the order of publication year)
sav = cumul(res; order=dat.year)

### plot of the pooled estimates and tau^2 over time (this package returns the drawing recorder, no graphics device needed)
### plot of the pooled estimates and tau^2 over time
@step "L10a" plot_cumul(sav)

### illustrate some other plot options
@step "L10b" plot_cumul(sav; yaxis="I2", ylim=[0, 100], transf=exp, xlim=[0.25, 0.55], lwd=5, cex=1.5, cols=["green", "blue", "red"])
