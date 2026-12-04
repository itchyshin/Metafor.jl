# Examples of R help page methods.anova.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy data into 'dat'
dat_bcg = load_dataset("dat.bcg")

### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

### fit mixed-effects meta-regression model
res = rma(dat.yi, dat.vi; mods="~ alloc + ablat", data=dat)

### test the allocation factor
sav = anova(res; btt="alloc")
@rec "L20" sav

### turn object into a regular data frame
@step "L23" @rec "L23" as_data_frame(sav)   # Julia: as.data.frame() is as_data_frame() here

### test the contrast between levels random and systematic
sav = anova(res; X=[0, 1, -1, 0])
@rec "L27" sav

### turn object into a regular data frame
@step "L30" @rec "L30" as_data_frame(sav)

### fit random-effects model
res0 = rma(dat.yi, dat.vi; data=dat)

### LRT comparing the two models
sav = anova(res, res0; refit=true)
@rec "L37" sav

### turn object into a regular data frame
@step "L40" @rec "L40" as_data_frame(sav)
