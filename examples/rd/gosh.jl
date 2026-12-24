# Examples of R help page gosh (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
es = escalc("OR"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=load_dataset("dat.egger2001"))
res = rma(es.yi, es.vi; method="EE")
# gosh(res) over all 65535 subsets and plot(sav) are inside \dontrun{} in the R example: not translated

### calculate log odds ratios and corresponding sampling variances
### meta-analysis of all trials including ISIS-4 using an equal-effects model
### fit FE model to all possible subsets (65535 models)