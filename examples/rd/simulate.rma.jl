# Examples of R help page simulate.rma (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy BCG vaccine data into 'dat'
dat_bcg = load_dataset("dat.bcg")
### calculate log risk ratios and corresponding sampling variances
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
@rec "L13" dat
### fit random-effects model
res = rma(dat.yi, dat.vi; data=dat)
@rec "L17" res

### simulate 5 sets of new estimates based on the fitted model (R-compatible RNG via seed=)
### simulate 5 sets of new estimates based on the fitted model
newdat = simulate_rma(res; nsim=5, seed=1234)
# this package returns a NamedTuple (values matrix, ...); columns sim_1..sim_5 are passed as a Dict (the @rec macro cannot take keyword overrides)
v = newdat.values
@rec "L21" Dict("sim_$i" => v[:, i] for i in 1:5)
