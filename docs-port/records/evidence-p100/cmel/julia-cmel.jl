# J3: the port's values (ref 5fedd0e0) for GL_niel_cmel and GL_tzero_cmel with default control, as the records call the fit
# (rma.glmm(measure = "OR", model = "CM.EL", ai, bi, ci, di)). Counts: dat.nielweise2007 (ai, n1i - ai, ci, n2i - ci) and the tzero tables.
using Logging, Printf
const CLONE = ARGS[1]
include(joinpath(CLONE, "src/Metafor.jl")); const MP = Main.Metafor
niel = "0,116,3,114;1,43,3,32;2,206,9,186;0,130,7,129;5,146,6,151;1,97,4,135;1,173,3,174;1,73,2,37;1,96,19,84;1,112,2,120;0,66,7,57;0,70,1,57;3,185,5,170;6,181,11,169;0,118,0,105;0,252,1,261;1,344,3,359;4,60,1,68"
tab(s) = (m = [parse.(Float64, split(r, ",")) for r in split(s, ";")]; Tuple([getindex.(m, j) for j in 1:4]))
D = Dict("niel" => tab(niel), "tzero" => (Float64[0, 3, 0, 8, 5, 2], Float64[20, 17, 25, 12, 15, 18], Float64[0, 6, 2, 11, 9, 0], Float64[20, 14, 23, 9, 11, 20]))
F = ("beta", "se", "zval", "pval", "ci_lb", "ci_ub", "vb", "tau2", "se_tau2", "ci_lb_tau2", "ci_ub_tau2", "QE_Wld", "QEp_Wld", "QE_LRT", "QEp_LRT", "QM", "QMp")
open("port-cmel.tsv", "w") do io
    println(io, "# port ", readchomp(`git -C $CLONE rev-parse --short HEAD`), "; Julia ", VERSION)
    println(io, "data\telement\tvalue_17g\thex")
    for d in ("niel", "tzero")
        ai, bi, ci, di = D[d]
        f = with_logger(NullLogger()) do
            MP.rma_glmm(; ai = ai, bi = bi, ci = ci, di = di, measure = "OR", model = "CM.EL")
        end
        for el in F
            v = getproperty(f, Symbol(el)); v = v isa AbstractArray ? Float64(v[1]) : (v === missing ? NaN : Float64(v))
            @printf(io, "%s\t%s\t%.17g\t%a\n", d, replace(el, "_" => "."), v, v)
        end
        ll = MP.logLik(f); llv = Float64(ll isa Number ? ll : ll[1])
        @printf(io, "%s\tlogLik\t%.17g\t%a\n", d, llv, llv)
    end
end
print(read("port-cmel.tsv", String))
