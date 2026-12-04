# Examples of R help page escalc (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
############################################################################
### data from the meta-analysis by Coliditz et al. (1994) on the efficacy of
### BCG vaccine in the prevention of tuberculosis dat.bcg
dat_bcg = load_dataset("dat.bcg")
### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
@rec "L16" es
# yi and vi known for some studies but 2x2 counts unknown; with replace=false they are not replaced
M(v) = Union{Missing,Float64}[Float64.(v)...]
d = copy(dat_bcg)
d.yi = M(es.yi)
d.vi = M(es.vi)
d.tpos = M(dat_bcg.tpos)
d.tneg = M(dat_bcg.tneg)
d.cpos = M(dat_bcg.cpos)
d.cneg = M(dat_bcg.cneg)
for i in 1:12; d.yi[i] = missing; d.vi[i] = missing; end                 # dat[1:12,10:11] <- NA
### suppose that for a particular study, yi and vi are known (i.e., have
### already been calculated) but the 2x2 table counts are not known; with
# replace=false, the yi and vi values for that study are not replaced
for c in (d.tpos, d.tneg, d.cpos, d.cneg); c[13] = missing; end          # dat[13,4:7] <- NA
@rec "L23" d
es2 = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=d, replace=false)
@rec "L25" es2
### illustrate difference between 'subset' and 'include' arguments
@step "L28" @rec "L28" escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, subset=1:6)
@step "L29" @rec "L29" escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, include=1:6)
e32 = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, var_names=["lnrr", "var"])
colv(e, nm) = e.frame.cols[findfirst(c -> c.name == nm, e.frame.cols)].v
### illustrate the 'var.names' argument
@step "L32" @rec "L32" (lnrr=colv(e32, "lnrr"), var=colv(e32, "var"))
slab = ["$(a), $(Int(y))" for (a, y) in zip(dat_bcg.author, dat_bcg.year)]
### illustrate the 'slab' argument
es3 = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, slab=slab)
@rec "L37" es3
### note: the output looks the same but the study labels are stored as an attribute with the
### effect size estimates (together with the total sample size of the studies and the chosen
### effect size measure)
@rec "L42" es3.yi
### this information can then be used by other functions; for example in a forest plot
@step "L45" forest_default_trace(es3.yi; vi=es3.vi)
d = (id=[100, 308, 1596, 2479, 9021, 9028, 161, 172, 537, 7049],
     yi=[-0.33, 0.32, 0.39, 0.31, 0.17, 0.64, -0.33, 0.15, -0.02, 0.00],
     vi=[0.084, 0.035, 0.017, 0.034, 0.072, 0.117, 0.102, 0.093, 0.012, 0.067],
     random=[0, 0, 0, 0, 0, 0, 1, 1, 1, 1], intensity=[7, 3, 7, 5, 7, 7, 4, 4, 5, 6])
############################################################################
### convert a regular data frame to an 'escalc' object
### dataset from Lipsey & Wilson (2001), Table 7.1, page 130
@rec "L56" d
@step "L58" @rec "L58" escalc("SMD"; yi=d.yi, vi=d.vi, data=d, slab=["Study ID: $i" for i in d.id], digits=3)

############################################################################