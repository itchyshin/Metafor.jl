# The port on the same case (uD: bcg RR, DL; qqnorm(...; envelope = false, label = "out")): 100 unseeded runs and the 3 seeded runs of Q3-R-labelout.R.
using Logging, DelimitedFiles
using Metafor
const MP = Metafor
D = readdlm(joinpath(@__DIR__, "bcg-RR-from-R.tsv"), '\t', Any; header=true)[1]
yi = Float64.(D[:, 1]); vi = Float64.(D[:, 2])
uD = with_logger(NullLogger()) do; MP.rma_uni(yi, vi; method="DL", measure="RR"); end
poly(; kw...) = (q = with_logger(NullLogger()) do; MP.qqnorm(uD; envelope=false, label="out", draw=false, kw...); end;
                 p = [c for c in q.trace if c.fn == "polygon"][1]; Float64.(p.args["y"]))
open(joinpath(@__DIR__, "julia-labelout.tsv"), "w") do io
    println(io, "mode\trun\tidx\ty")
    for i in 1:100; y = poly(); for (j, v) in enumerate(y); println(io, "unseeded\t", i, '\t', j, '\t', repr(v)); end; end
    for s in (1234, 7, 99); y = poly(; seed=s); for (j, v) in enumerate(y); println(io, "seed", s, "\t1\t", j, '\t', repr(v)); end; end
end
println("done")
