# Examples of R help page vec2mat (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

@rec "L8" vec2mat(1:6; corr=false)
@rec "L9" vec2mat(collect(0.2:0.1:0.7); corr=true)
@rec "L10" vec2mat(1:10; diag=true)
@rec "L11" vec2mat(1:6; corr=false, dimnames=["A", "B", "C", "D"])
