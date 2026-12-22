# SPDX-License-Identifier: GPL-2.0-only
# The %in% operator in a formula: names, coefficients, standard errors and tau^2 as in R (formula_in22_r.R)
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
dat = Metafor.load_dataset("dat.bcg")
es = escalc("RR", ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg)
D = (yi=Float64.(es.yi), vi=Float64.(es.vi), alloc=String.(dat.alloc), ablat=Float64.(dat.ablat),
     g=String[["u", "v", "w"][mod1(i, 3)] for i in 1:length(es.yi)])
hex(s) = parse.(Float64, split(s))
@testset "%in% vs R 5.3-4" begin
    for ln in eachline(joinpath(@__DIR__, "formula_in22_r.txt"))
        form, nms, b, se, t2 = split(ln, "|")
        @testset "$form" begin
            f = with_logger(() -> rma(D.yi, D.vi; mods=String(form), data=D, method="DL"), NullLogger())
            @test String.(f.coefnames) == split(nms)
            @test isapprox(f.beta, hex(b); rtol=1e-10)
            @test isapprox(f.se, hex(se); rtol=1e-10)
            @test isapprox(f.tau2, only(hex(t2)); rtol=1e-10)
        end
    end
end
