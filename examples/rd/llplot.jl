# Examples of R help page llplot (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
# this package returns the likelihood matrix and a drawing recorder; draw=false needs no graphics package
### calculate log risk ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
### draw likelihood functions
@step "L12" llplot("GEN"; yi=es.yi, vi=es.vi, lwd=1, refline=NaN, xlim=(-3, 2), draw=false)
# L15 (llplot with measure="OR" on dat.collins1985a) fails in R itself (BiasedUrn package not installed): not translated

### create plot (Figure 2 in van Houwelingen, Zwinderman, & Stijnen, 1993)