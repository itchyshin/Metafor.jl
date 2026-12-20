# J4: the port's side of the two B1 cases on one input file (same chain as run-R.R; base fit as run-jl-fits.jl builds U_REML).
# Usage: julia --project=<clone> run-port.jl <clone> <input.tsv> <out>. Julia's parse() is correctly rounded (roundtrip.jl).
using Logging, Printf
const CLONE = ARGS[1]
include(joinpath(CLONE, "src/Metafor.jl")); const MP = Main.Metafor
rows = [split(l, '\t') for l in readlines(ARGS[2])]
yi = parse.(Float64, first.(rows)); vi = parse.(Float64, last.(rows))
L = String[]
hx(x) = isnan(x) ? "NA" : @sprintf("%a", x)
put(case, el, x) = for (i, v) in enumerate(vec(collect(Float64, x isa Number ? [x] : x))); push!(L, join((case, el, i, hx(v), isnan(v) ? "NA" : @sprintf("%.17g", v)), '\t')); end
cv(x) = x === nothing ? [NaN] : replace(collect(x), nothing => NaN, missing => NaN)
d = (yi = yi, vi = vi)
with_logger(NullLogger()) do
    m = MP.rma_uni(yi, vi; data = d, method = "REML")
    s1 = MP.selmodel(m; type = "negexppow")
    put("S_negexppow/fit", "beta", s1.beta); put("S_negexppow/fit", "tau2", s1.tau2); put("S_negexppow/fit", "delta", s1.delta)
    put("S_negexppow/fit", "ll", s1.ll); put("S_negexppow/fit", "se.delta", s1.se_delta)
    ci = MP.confint(s1)
    for j in 1:3; put("S_negexppow/confint", "[[$j]]\$random", cv(ci[j].random)); end
    s2 = MP.selmodel(m; type = "halfnorm")
    put("S_halfnorm/fit", "beta", s2.beta); put("S_halfnorm/fit", "tau2", s2.tau2); put("S_halfnorm/fit", "delta", s2.delta); put("S_halfnorm/fit", "ll", s2.ll)
    p = MP.profile(s2; steps = 6)
    for j in 1:2, el in ("ll", "beta", "ci.lb", "ci.ub")
        o = p[j]; v = getproperty(o, Symbol(replace(el, "." => "_")))
        put("S_halfnorm/profile", "[[$j]]\$$el", cv(v isa AbstractDict ? first(values(v)) : v))
    end
    put("S_halfnorm/profile", "[[1]]\$tau2", p[1].tau2); put("S_halfnorm/profile", "[[2]]\$delta", p[2].delta)
end
open(ARGS[3], "w") do io
    println(io, "# input ", ARGS[2], "; Julia ", VERSION, "; port ", readchomp(`git -C $CLONE rev-parse --short HEAD`))
    foreach(l -> println(io, l), L)
end
