# Julia value of cooks_distance for u_bcg_mod2-058 on the lane's own inputs (oracle bcg dataset, out/bcg-inputs.tsv), clone ref jl-l5-16dec.
# usage: julia --project=<clone> port-cooks-058.jl <clone> <inputs.tsv> <out.tsv>
using Logging, DelimitedFiles
include(ARGS[1] * "/src/Metafor.jl"); using .Metafor
M = readdlm(ARGS[2], '\t', Float64; skipstart = 1)
fit = with_logger(NullLogger()) do
    Metafor.rma_uni(M[:, 1], M[:, 2]; method = "REML", mods = (ablat = M[:, 3], year = M[:, 4]))
end
r = Metafor.cooks_distance(fit)
v = r isa NamedTuple ? first(values(r)) : r
open(ARGS[3], "w") do io
    println(io, "idx\tvalue"); for (i, x) in enumerate(Float64.(collect(v))); println(io, i, "\t", repr(x)); end
end
