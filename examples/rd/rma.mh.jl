# Examples of R help page rma.mh (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

dat_bcg = load_dataset("dat.bcg")
### meta-analysis of the (log) odds ratios using the Mantel-Haenszel method
@rec "L9" rma_mh(; measure="OR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg)
### meta-analysis of the (log) risk ratios using the Mantel-Haenszel method
@rec "L12" rma_mh(; measure="RR", ai=dat_bcg.tpos, bi=dat_bcg.tneg, ci=dat_bcg.cpos, di=dat_bcg.cneg, data=dat_bcg)
