# B1 new comparison (lane jl-p100-ruled, 20 Dec 2026; owner ruling B1 of 20 Dec 2026), port side; same chain and elements as run-R.R here.
# Extends lane J4's run-port.jl (records/evidence-p100/sel-inputs/run-port.jl). Usage: julia --project=<clone> run-port.jl <clone> <input.tsv> <out>.
# Julia's parse() of a %a hex string is exact (records/evidence-p100/sel-inputs/roundtrip.jl).
using Logging, Printf
const CLONE = ARGS[1]
include(joinpath(CLONE, "src/Metafor.jl")); const MP = Main.Metafor
rows = [split(l, '\t') for l in readlines(ARGS[2])]
yi = parse.(Float64, first.(rows)); vi = parse.(Float64, last.(rows))
L = String[]
hx(x) = isnan(x) ? "NA" : @sprintf("%a", x)
put(case, el, x) = for (i, v) in enumerate(vec(collect(Float64, x isa Number ? [x] : x))); push!(L, join((case, el, i, hx(v), isnan(v) ? "NA" : @sprintf("%.17g", v)), '\t')); end
rstr(v::Bool) = v ? "TRUE" : "FALSE"; rstr(v) = string(v)
puts(case, el, x) = for (i, v) in enumerate(x isa AbstractVector ? x : [x]); push!(L, join((case, el, i, "s:" * rstr(v), rstr(v)), '\t')); end
cv(x) = x === nothing ? [NaN] : replace(collect(x), nothing => NaN, missing => NaN)
d = (yi = yi, vi = vi)
with_logger(NullLogger()) do
    m = MP.rma_uni(yi, vi; data = d, method = "REML")
    s1 = MP.selmodel(m; type = "negexppow")
    put("S_negexppow/fit", "beta", s1.beta); put("S_negexppow/fit", "tau2", s1.tau2); put("S_negexppow/fit", "delta", s1.delta)
    put("S_negexppow/fit", "ll", s1.ll); put("S_negexppow/fit", "se.delta", s1.se_delta)
    ci = MP.confint(s1)
    for j in 1:3
        put("S_negexppow/confint", "[[$j]]\$random", cv(ci[j].random))
        puts("S_negexppow/confint", "[[$j]]\$ci.null", ci[j].ci_null); puts("S_negexppow/confint", "[[$j]]\$lb.sign", ci[j].lb_sign); puts("S_negexppow/confint", "[[$j]]\$ub.sign", ci[j].ub_sign)
    end
    s2 = MP.selmodel(m; type = "halfnorm")
    put("S_halfnorm/fit", "beta", s2.beta); put("S_halfnorm/fit", "tau2", s2.tau2); put("S_halfnorm/fit", "delta", s2.delta); put("S_halfnorm/fit", "ll", s2.ll)
    p = MP.profile(s2; steps = 6)
    for j in 1:2
        o = p[j]
        for el in ("ll", "beta", "ci.lb", "ci.ub", "comps", "ylim", "vc", "maxll")
            v = getproperty(o, Symbol(replace(el, "." => "_")))
            put("S_halfnorm/profile", "[[$j]]\$$el", cv(v isa AbstractDict ? first(values(v)) : v))
        end
        puts("S_halfnorm/profile", "[[$j]]\$method", o.method)
    end
    put("S_halfnorm/profile", "[[1]]\$tau2", p[1].tau2); put("S_halfnorm/profile", "[[2]]\$delta", p[2].delta); put("S_halfnorm/profile", "comps", p.comps)
end
open(ARGS[3], "w") do io
    println(io, "# input ", basename(ARGS[2]), "; Julia ", VERSION, "; port ", readchomp(`git -C $CLONE rev-parse --short HEAD`))
    foreach(l -> println(io, l), L)
end
