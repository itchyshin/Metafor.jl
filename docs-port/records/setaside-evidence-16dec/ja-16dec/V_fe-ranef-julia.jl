# The port: ranef() of the same rma_mv fit (method = "FE"; data: dat.konstantopoulos2011 as stored in the fits oracle).
# Run from the repository root: julia --project=<env with JSON> V_fe-ranef-julia.jl <path to oracle-jl-fits.json>
include(joinpath(pwd(), "src", "Metafor.jl"))
using .Metafor, JSON
O = JSON.parsefile(ARGS[1]); k = O["datasets"]["kon"]
col(v) = Union{Missing,Float64}[x === nothing ? missing : Float64(x) for x in v]
f = Metafor.rma_mv(col(k["yi"]), col(k["vi"]); method = "FE")
r = Metafor.ranef(f)
println("ranef(fit) === nothing: ", r === nothing)
