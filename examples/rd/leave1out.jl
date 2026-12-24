# Examples of R help page leave1out (metafor 5.3-4), translated to Julia.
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
### leave-one-out analysis
@rec "L16" leave1out(res)
@rec "L17" leave1out(res; transf=exp)
### leave-one-out analysis with a cluster variable
@step "L20" @rec "L20" leave1out(res; cluster=dat.alloc)
### meta-analysis of the (log) risk ratios using the Mantel-Haenszel method
res = rma_mh(; measure="RR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg)
### leave-one-out analysis
@step "L26" @rec "L26" leave1out(res)
@step "L27" @rec "L27" leave1out(res; transf=exp)
### meta-analysis of the (log) odds ratios using Peto's method
res = rma_peto(; ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg)
### leave-one-out analysis
@step "L33" @rec "L33" leave1out(res)
@step "L34" @rec "L34" leave1out(res; transf=exp)
