# Examples of R help page methods.vif.rma (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
### copy data into 'dat'
### calculate log risk ratios and corresponding sampling variances
### fit mixed-effects meta-regression model
### get variance inflation factors for all individual coefficients

dat_bcg = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat_bcg)
dat = copy(dat_bcg)
dat.yi = es.yi
dat.vi = es.vi
res = rma(dat.yi, dat.vi; mods="~ ablat + year + alloc", data=dat)

# harness:begin
# For the comparison with R only: R names the entries of the result by coefficient; vif_named() rebuilds that layout.
vif_named(sav) = merge(Dict{String,Any}("vifs" => sav["vifs"], "bttspec" => sav["bttspec"]),
                       Dict{String,Any}("vif\$" * nm => d for (nm, d) in zip(sav["names"], sav["vif"])))
# harness:end

sav = vif(res)
@rec "L19" vif_named(sav)
### turn object into a regular data frame
@step "L22" @rec "L22" as_data_frame(sav)

### get VIFs for ablat and year and the generalized VIF for alloc
sav = vif(res; btt=["ablat", "alloc", "year"])
@rec "L26" vif_named(sav)
### turn object into a regular data frame
@step "L29" @rec "L29" as_data_frame(sav)
