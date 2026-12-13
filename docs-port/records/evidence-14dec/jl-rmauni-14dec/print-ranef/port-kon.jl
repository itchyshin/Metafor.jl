include("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-rmauni-14dec/export/src/Metafor.jl")
using .Metafor, JSON, Logging
O = JSON.parsefile("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-rmauni-14dec/mh-methods/oracle-jl-mh-methods.json")
d = O["datasets"]["kon"]
dd = NamedTuple{Tuple(Symbol.(collect(keys(d))))}(Tuple(Float64.(v) for v in values(d)))
out = Dict{String,Any}()
for (nm, kw) in (("V_kon", (;)), ("V_kon_mods", (; mods="~ year")))
    f = with_logger(NullLogger()) do
        rma_mv(dd.yi, dd.vi; random=["~ 1 | district/school"], data=dd, method="REML", kw...)
    end
    r = ranef(f)
    out[nm] = Dict("lines" => split(sprint(show, MIME("text/plain"), r), "\n"), "sigma2" => collect(f.sigma2))
end
open("port-kon.json", "w") do io; JSON.print(io, out); end
println(out["V_kon"]["sigma2"], out["V_kon_mods"]["sigma2"])
