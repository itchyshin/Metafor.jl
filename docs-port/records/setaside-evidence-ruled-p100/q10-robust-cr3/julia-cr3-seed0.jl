# Q10 evidence, port side (lane jl-p100-ruled, 20 Dec 2026): the port on the M_assmod / CR3 case at seed 0 (the record's oracle inputs).
# Copy of julia-jb-16dec/evidence/robust/B2-julia-cr3.jl with the source path taken from ARGS. Usage: JULIA_LOAD_PATH="@:<clone>:<clone>/docs-port:@stdlib" julia --project=<clone> port-cr3-seed0.jl <clone> <oracle-jl-robust.json>
using Logging, JSON, LinearAlgebra
const SRC = ARGS[1]
include(joinpath(SRC, "src", "Metafor.jl")); using .Metafor
const MP = Metafor
fv(v) = Float64[x === nothing ? NaN : Float64(x) for x in v]
O = JSON.parsefile(ARGS[2]); a = O["inputs"]["assink"]; M = O["models"]["M_assmod"]
matR(m) = reshape(fv(m["data"]), m["nrow"], m["ncol"])     # R matrices are stored column-major (as common.jl of the record)
d = (yi=fv(a["yi"]), study=fv(a["study"]), esid=fv(a["esid"]), deltype=String.(a["deltype"]))
x = with_logger(NullLogger()) do; MP.rma_mv(d.yi, matR(a["V"]); random="~ 1 | study/esid", data=d, mods="~ deltype", sigma2=fv(M["sigma2"])); end
println("port ", readchomp(`git -C $SRC rev-parse --short HEAD`), "; robust CR3 (port, seed 0): ", try; r = MP.robust(x, d.study; clubSandwich=true, vcov="CR3"); "RETURNED, se = " * string(r.robust.wrapfit["se"]); catch e; "STOPPED: " * first(sprint(showerror, e), 150); end)
