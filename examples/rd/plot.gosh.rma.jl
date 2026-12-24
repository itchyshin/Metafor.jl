# Examples of R help page plot.gosh.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### only the model fit runs in R: gosh() and plot() are inside \dontrun{} (65535 models), so they are not translated
### calculate log odds ratios and corresponding sampling variances
dat0 = load_dataset("dat.egger2001")
es = escalc("OR"; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=dat0)
### meta-analysis of all trials including ISIS-4 using an equal-effects model
res = rma(es.yi, es.vi; method="EE")

### fit FE model to all possible subsets (65535 models)