# Examples of R help page mfopt (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

mf() = (g = getmfopt(); g === nothing ? Dict{String,Any}() : Dict{String,Any}(g))   # this package keeps the options as a vector of pairs
@rec "L8" mf()
@rec "L9" getmfopt("space")
setmfopt(space=false)
@rec "L11" mf()
setmfopt(space=true)
@rec "L13" mf()
