# Examples of R help page replmiss (metafor 5.3-4), translated to Julia.
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

x = [4, 2, 7, missing, 1, missing, 5]
x = replmiss(x, 0)
@rec "L10" x

x = [4, 2, 7, missing, 1, missing, 5]
y = [2, 3, 6, 5, 8, 1, 2]
x = replmiss(x, y)
@rec "L15" x
