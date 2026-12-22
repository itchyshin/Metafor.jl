# SPDX-License-Identifier: GPL-2.0-only
# addpoly() of a fit with an explicit `level`: the polygon is R's.
#
# R's addpoly.rma() passes `level` as given to predict() and to addpoly.default(), and each converts it once with
# .level(). The port converted an explicit level before passing it on, so it was converted twice: level = 0 gave the
# interval of level 1, level = 10 that of level 90, and so on for levels below 50.
#
# Reference: addpoly_level_r_22dec.tsv, R 4.6.0 with metafor 5.3-4 on macOS arm64: the smallest and largest x of the
# polygon that addpoly(f, level = L) draws, as hexadecimal doubles. Compared at 1e-12 relative.
using Test
using Metafor

@testset "addpoly(level = L): the polygon, against R" begin
    y = [0.3, 0.1, 0.5, -0.2, 0.4, 0.25]; v = [0.02, 0.04, 0.03, 0.05, 0.06, 0.02]
    f = rma(y, v; method="DL")
    n = 0
    for line in eachline(joinpath(@__DIR__, "addpoly_level_r_22dec.tsv"))
        startswith(line, "#") && continue
        fl = split(line, '\t'); L = parse(Float64, fl[1]); want = parse.(Float64, split(fl[2])); n += 1
        r = Metafor.Recorder(); Metafor.forest_trace(f; rec=r); n0 = length(r.calls)
        Metafor.addpoly_rma(f; level=L, rec=r)
        poly = [c for c in r.calls[(n0 + 1):end] if c.fn == "polygon"]
        @testset "level $L" begin
            @test !isempty(poly)
            xs = Float64.(poly[1].args["x"])
            @test isapprox(minimum(xs), want[1]; rtol=1e-12)
            @test isapprox(maximum(xs), want[2]; rtol=1e-12)
        end
    end
    @test n == 8
end
