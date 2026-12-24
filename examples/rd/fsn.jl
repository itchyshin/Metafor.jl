# Examples of R help page fsn (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
### fit equal-effects model
@rec "L12" rma(dat.yi, dat.vi; data=dat, method="EE")
### fail-safe N computations
@rec "L15" fsn(dat.yi; vi=dat.vi)
@rec "L16" fsn(dat.yi; type="Orwin", target=log(0.95))  # target corresponds to a 5% risk reduction
@rec "L17" fsn(dat.yi; vi=dat.vi, type="Orwin", target=log(0.95))  # Orwin's method with 1/vi weights
@rec "L18" fsn(dat.yi; vi=dat.vi, type="General", target=log(0.95), method="EE")  # like Orwin's method
@rec "L19" fsn(dat.yi; vi=dat.vi, type="Rosenberg")
@rec "L20" fsn(dat.yi; vi=dat.vi, type="General", method="EE")  # like Rosenberg's method
@rec "L21" fsn(dat.yi; vi=dat.vi, type="General")  # based on a random-effects model
@rec "L22" fsn(dat.yi; vi=dat.vi, type="General", target=log(0.95))  # based on a random-effects model
### fit a random-effects model and use fsn() on the model object
res = rma(dat.yi, dat.vi; data=dat)
@rec "L26" fsn(res)
@rec "L27" fsn(res; target=log(0.95))
