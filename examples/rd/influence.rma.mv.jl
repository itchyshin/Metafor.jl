# Examples of R help page influence.rma.mv (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### copy data from Konstantopoulos (2011) into 'dat'
dat = load_dataset("dat.konstantopoulos2011")
### multilevel random-effects model
res = rma_mv(dat.yi, dat.vi; random="~ 1 | district/school", data=dat)
@rec "L14" res
print(rtext_mv(res; digits=3))   # R: print(res, digits=3)
# Cook's distance for each estimate
### compute Cook's distance for each estimate
@step "L18" @rec "L18" cooks_distance(res)
# L19 plot(x, ...) is base-R plotting of a numeric vector: nothing to translate
# Cook's distance for each district
### compute Cook's distance for each district
@step "L23" @rec "L23" cooks_distance(res; cluster=dat.district)
### hat values
@step "L28" @rec "L28" hatvalues(res)
