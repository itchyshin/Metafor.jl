# SPDX-License-Identifier: GPL-2.0-only
# Lane jl-p100-a (J2): the Julia value of the row confint.rma.uni.selmodel::delta on the merged tree. Inputs: yi and vi of the argument sweep's data file
# (15 significant digits), the same calls as the sweep. usage: julia --project=<env> julia-confint-delta.jl <Metafor.jl src file> <data-jl-argsweep.json>
using JSON, Logging
include(ARGS[1]); using .Metafor; const MP = Metafor
O = JSON.parsefile(ARGS[2]); O = haskey(O, "data") ? O["data"] : O
num(n) = Float64[Float64(z) for z in O[n]["data"]]
yi = num("yi"); vi = num("vi")
ci = with_logger(NullLogger()) do
    MP.confint(MP.selmodel(MP.rma_uni(yi, vi; method="ML"); type="beta"); delta=1)
end
println("julia ", VERSION, " random (column order): ", join(repr.(vec(Matrix{Float64}(ci.random isa AbstractMatrix ? ci.random : hcat(ci.random...)))), " "))
