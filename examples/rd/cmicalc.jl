# Examples of R help page cmicalc (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy dataset to dat
dat = load_dataset("dat.furukawa2003")

### calculate the bias correction factor for each study
mi = Float64.(dat.Ne) .+ Float64.(dat.Nc) .- 2
cmi = cmicalc(mi)
@rec "L15" (cmi=cmi,)
