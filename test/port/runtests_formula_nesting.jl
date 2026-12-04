# SPDX-License-Identifier: GPL-2.0-only
# Formula nesting operator and interaction-term order, tests first against metafor 5.3-4
# (oracle_formula_nesting/formula_nesting.json from make_formula_nesting.R; BCG data loaded from the package).
# Run: julia --project=. test/port/runtests_formula_nesting.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_formula_nesting", "formula_nesting.json"))
quiet(f) = with_logger(f, NullLogger())
dat = Metafor.load_dataset("dat.bcg")
es = escalc("RR", ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg)
D = (yi=Float64.(es.yi), vi=Float64.(es.vi), alloc=String.(dat.alloc), ablat=Float64.(dat.ablat),
     g=String[["u", "v", "w"][mod1(i, 3)] for i in 1:length(es.yi)], yc=Float64.(dat.year) .- 1950)

@testset "formula nesting and term order vs R 5.3-4" begin
    for (form, r) in O
        @testset "$form" begin
            m = quiet(() -> rma(D.yi, D.vi; mods=form, data=D, method="REML"))
            @test m.coefnames == String.(r["names"])
            @test m.beta ≈ Float64.(r["beta"]) atol=1e-6 rtol=1e-6
            @test m.fit_stats.REML[1] ≈ r["ll"] atol=1e-6 rtol=1e-6
        end
    end
end

@testset "unsupported formula terms give a clear message" begin
    for form in ("~ alloc^2", "~ alloc + I(alloc^2)", "~ log(alloc)", "~ alloc %in% g", "~ foo(ablat)", "~ ablat + .")
        e = try; quiet(() -> rma(D.yi, D.vi; mods=form, data=D)); nothing; catch err; err; end
        @test e !== nothing
        @test !(e isa MethodError)
        @test occursin("formula", lowercase(sprint(showerror, e))) || occursin("'", sprint(showerror, e))
    end
end
