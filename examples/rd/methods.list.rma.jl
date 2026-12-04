# Examples of R help page methods.list.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### copy data into 'dat' and examine data
### calculate log odds ratios and corresponding sampling variances
### fit mixed-effects meta-regression model
### get studentized residuals

d0 = load_dataset("dat.viechtbauer2021")
es = escalc("OR"; ai=:xTi, n1i=:nTi, ci=:xCi, n2i=:nCi, add=1/2, to="all", data=d0)
dat = copy(d0)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; mods="~ dose", data=dat)

sav = rstudent(res)
@rec "L20" sav
### studies with studentized residuals larger than +-1.96

sel = abs.(sav.z) .> 1.96
@step "L23" @rec "L23" subset_list_rma(sav, sel)
### 'z' is searched for within the object itself in R; this package takes a function of the object
### variables specified are automatically searched for within the object itself
@step "L26" @rec "L26" subset_list_rma(sav, x -> abs.(x.z) .> 1.96)
### note: this behavior is specific to 'rma.list' objects; this doesn't work for regular data frames
