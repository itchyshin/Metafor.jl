# Examples of R help page methods.escalc (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### calculate log risk ratios and corresponding sampling variances
### select rows where variable 'alloc' is equal to 'random'
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi

es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
@step "L12" @rec "L12" es[dat_bcg.alloc .== "random", :]
### variables specified are automatically searched for within the object itself
@step "L15" @rec "L15" es[x -> x.alloc .== "random", :]
### note: this behavior is specific to 'escalc' objects; this doesn't work for regular data frames
