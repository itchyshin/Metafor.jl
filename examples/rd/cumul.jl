# Examples of R help page cumul (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat_bcg.author, dat_bcg.year)]
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, slab=slab)
# Julia: escalc() returns a new object; its yi and vi are merged back into dat
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
year = dat_bcg.year

### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat, slab=slab, digits=3)

### cumulative meta-analysis (in the order of publication year)
@rec "L16" cumul(res; order=year)
@rec "L17" cumul(res; order=year, transf=exp)

### add studies with the same publication year simultaneously
@rec "L20" cumul(res; order=year, transf=exp, collapse=true)

### meta-analysis of the (log) risk ratios using the Mantel-Haenszel method
res = rma_mh(; measure="RR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg, slab=slab, digits=3)

### cumulative meta-analysis
@step "L27" @rec "L27" cumul(res; order=year)
@step "L28" @rec "L28" cumul(res; order=year, transf=exp)

### add studies with the same publication year simultaneously
@step "L31" @rec "L31" cumul(res; order=year, transf=exp, collapse=true)

### meta-analysis of the (log) odds ratios using Peto's method
res = rma_peto(; ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg, slab=slab, digits=3)

### cumulative meta-analysis
@step "L38" @rec "L38" cumul(res; order=year)
@step "L39" @rec "L39" cumul(res; order=year, transf=exp)

### add studies with the same publication year simultaneously
@step "L42" @rec "L42" cumul(res; order=year, transf=exp, collapse=true)

### make the first log risk ratio missing and fit the model without study 2;
### then the variable specified via 'order' should still be of the same length
### as the original dataset; subsetting and removal of studies with missing
### values is automatically done by the cumul() function
yi = Union{Missing,Float64}[es.yi...]; yi[1] = missing
dat.yi = yi

# Julia: R subset=-2 (drop study 2) is written as a logical mask
res = rma(dat.yi, dat.vi; data=dat, slab=slab, subset=[i != 2 for i in 1:13], digits=3)
@step "L50" @rec "L50" cumul(res; transf=exp, order=year)
