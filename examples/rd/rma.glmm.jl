# Examples of R help page rma.glmm (metafor 5.3-4), translated to Julia.
# Everything except the first call is inside \dontrun in R (needs lme4), so only the rma.uni() call is run.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat_bcg = load_dataset("dat.bcg")
### random-effects model using rma.uni() (standard RE model analysis)
@rec "L11" rma(; measure="OR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg, method="ML")

### random-effects models using rma.glmm() (requires 'lme4' package)
### try some alternative measures
### meta-analysis of proportions
