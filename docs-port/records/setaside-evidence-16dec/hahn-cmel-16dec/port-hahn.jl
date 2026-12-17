using Metafor, JSON
O = JSON.parsefile(joinpath(ARGS[1], "test/port/oracle_jlfix14/oracle-jlfix14.json"))
D = O["data4"]["hahn"]; fl(x) = Float64[v === nothing ? NaN : Float64(v) for v in x]
four = (ai=fl(D["ai"]), n1i=fl(D["n1i"]), ci=fl(D["ci"]), n2i=fl(D["n2i"]))
r = rma_glmm(; measure="OR", four..., model="CM.EL")
println("PORT beta=", r.beta[1], " se=", r.se[1], " tau2=", r.tau2, " se.tau2=", r.se_tau2)
println("ORACLE ", get(O["cmel"]["hahn"], "se", nothing), " ", get(O["cmel"]["hahn"],"tau2",nothing))
