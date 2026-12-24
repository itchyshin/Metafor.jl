# The port's printed text (print, summary, confint print) and numbers for matreg/cor-nearpd, after the fix of this lane.
using JSON, Logging
include("/Users/z3437171/metafor-work/Metafor.jl-m2/src/Metafor.jl"); using .Metafor
const M = Metafor
o = JSON.parsefile(joinpath(@__DIR__, "../oracle-jl-matreg.json"))["mats"]["Rbad"]
Rbad = reshape(Float64.(o["data"]), 4, 4)
r = with_logger(NullLogger()) do; M.matreg("y", ["x1", "x2", "x3"]; R=(mat=Rbad, names=["y","x1","x2","x3"]), n=100, nearpd=true); end
out = Dict("printtext" => split(sprint(M.matreg_print, r), '\n'), "summarytext" => split(sprint(M.matreg_print, M.matreg_summary(r)), '\n'),
           "confinttext" => split(sprint(M.matreg_print, M.matreg_confint(r)), '\n'))
open(joinpath(@__DIR__, "port-text.json"), "w") do io; JSON.print(io, out, 1); end
