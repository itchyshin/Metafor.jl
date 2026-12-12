# SPDX-License-Identifier: GPL-2.0-only
# J27 ls-scale-se: rma.ls scale-intercept se.alpha differs from R by 5.9e-4 (scale ~ ablat) and 6.1e-6 (scale ~ ablat + year).
# Finding: R noise, not a port bug. R's own se.alpha[1] moves ~1e-3 (resp. 2e-4) relative under a 1e-12 jitter of yi (numerical Hessian
# of a flat likelihood), and the port's value lies inside R's jitter envelope. This guard asserts exactly that (no tolerance loosened).
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j27_ls_scale_se.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
b = MP.load_dataset("dat.bcg"); e = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
dat = (ablat=Float64.(b.ablat), year=Float64.(b.year))
rows = [split(l, '\t') for l in readlines(joinpath(@__DIR__, "oracle_j27", "ls_scale_se.tsv"))[2:end]]
@testset "J27 rma.ls se.alpha[1] inside R's jitter envelope" begin
    for r in rows
        fm = replace(r[1], "~ablat+year" => "~ ablat + year", "~ablat" => "~ ablat")
        base, lo, hi = parse.(Float64, r[2:4])
        x = with_logger(NullLogger()) do; MP.rma_uni(e.yi, e.vi; scale=fm, data=dat); end
        se = MP.coef(MP.summary(x)).alpha.columns[2][1]
        @test lo <= se <= hi
        @test (hi - lo) / base > abs(se - base) / base   # R's own noise is larger than the port-R gap
    end
end
