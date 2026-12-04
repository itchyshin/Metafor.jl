# Examples of R help page rma.mv (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### calculate log odds ratios and corresponding sampling variances
dat_bcg = load_dataset("dat.bcg")

es = escalc("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
@rec "L11" dat

### fit random-effects model using rma.uni()
@rec "L14" rma(dat.yi, dat.vi; data=dat)

### fit random-effects model using rma.mv()
### note: sigma^2 in this model is the same as tau^2 from the previous model
@rec "L18" rma_mv(dat.yi, dat.vi; random="~ 1 | trial", data=dat)

### change data into long format
dl = to_long("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg, append=false)
@rec "L22" dl

asvec(c) = c isa RFactor ? Metafor.Reshape.labels(c) : collect(c)   # RFactor columns -> their labels
g = parse.(Float64, string.(asvec(dl["group"])))
### set levels/labels for group ("con" = control/non-vaccinated, "exp" = experimental/vaccinated)
dat_long = (study=string.(asvec(dl["study"])), group=[x == 2 ? "con" : "exp" for x in g],
            out1=Float64.(asvec(dl["out1"])), out2=Float64.(asvec(dl["out2"])))
@rec "L26" dat_long

### calculate log odds and corresponding sampling variances
es2 = escalc("PLO"; xi=:out1, mi=:out2, data=dat_long)
dat_long = merge(dat_long, (yi=es2.yi, vi=es2.vi))
@rec "L30" dat_long

### fit bivariate random-effects model using rma.mv()
res = rma_mv(dat_long.yi, dat_long.vi; mods="~ group", random="~ group | study", struct_="UN", data=dat_long)
@rec "L34" res
