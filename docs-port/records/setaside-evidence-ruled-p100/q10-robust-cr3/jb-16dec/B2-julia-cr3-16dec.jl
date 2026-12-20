# JB 16 Dec 2026: the port on the M_assmod / CR3 case at seed 0 (oracle inputs): does robust() return, and the reciprocal condition number of every I - H_jj block as the port's own _solve_r sees it.
# Needs JSON: run with JULIA_LOAD_PATH="@:<clone>:<clone>/docs-port:@stdlib".
using Logging, JSON, LinearAlgebra
const SRC = "/private/tmp/claude-503/s/432053107523/scratchpad/jl-jb-1/clone"
include(joinpath(SRC, "src", "Metafor.jl")); using .Metafor
const MP = Metafor
DIR = "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-robust-profile-j24"
fv(v) = Float64[x === nothing ? NaN : Float64(x) for x in v]
O = JSON.parsefile(joinpath(DIR, "oracle-jl-robust.json")); a = O["inputs"]["assink"]; M = O["models"]["M_assmod"]
matR(m) = reshape(fv(m["data"]), m["nrow"], m["ncol"])     # R matrices are stored column-major (as common.jl of the record)
d = (yi=fv(a["yi"]), study=fv(a["study"]), esid=fv(a["esid"]), deltype=String.(a["deltype"]))
x = with_logger(NullLogger()) do; MP.rma_mv(d.yi, matR(a["V"]); random="~ 1 | study/esid", data=d, mods="~ deltype", sigma2=fv(M["sigma2"])); end
println("robust CR3 (port, seed 0): ", try; r = MP.robust(x, d.study; clubSandwich=true, vcov="CR3"); "RETURNED, se = " * string(r.robust.wrapfit["se"]); catch e; "STOPPED: " * first(sprint(showerror, e), 150); end)
