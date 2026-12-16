# The port: the same update(evaluate = FALSE) as fault2-R-update-evaluate-false.R. Run from the repository root with Logging available.
using Logging
include(joinpath(pwd(), "src", "Metafor.jl"))
using .Metafor; const MP = Metafor
b = MP.load_dataset("dat.bcg"); e = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
dat = (ablat=Float64.(b.ablat), year=Float64.(b.year))
uM = with_logger(NullLogger()) do; MP.rma_uni(e.yi, e.vi; mods="~ ablat + year", method="DL", data=dat); end
c = MP.update(uM, "~ . - year"; evaluate=false)
println(first(string(c), 200)); println(typeof(c))
