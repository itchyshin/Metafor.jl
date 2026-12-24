# Examples of R help page labbe (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
# draw=false needs no graphics package
### meta-analysis of log odds ratios using a random-effects model
dat = load_dataset("dat.damico2009")
res = rma(; measure="OR", ai=dat.xt, n1i=dat.nt, ci=dat.xc, n2i=dat.nc, data=dat)
@rec "L11" res
### default plot with log odds on the x- and y-axis
@step "L14" labbe(res; draw=false)
### plot with odds values on the x- and y-axis and some customization
@step "L17" labbe(res; ci=true, pi=true, grid=true, legend=true, transf=exp, xlab="Odds (Control Group)", ylab="Odds (Treatment Group)", draw=false)
### plot with risk values on the x- and y-axis and some customization
@step "L21" labbe(res; ci=true, pi=true, grid=true, legend=true, transf=x -> 1 / (1 + exp(-x)), lim=(0, 1), xlab="Risk (Control Group)", ylab="Risk (Treatment Group)", draw=false)   # transf=plogis
