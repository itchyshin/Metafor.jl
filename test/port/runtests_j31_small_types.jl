# SPDX-License-Identifier: GPL-2.0-only
# J31 small-types lane (13 December 2026): permutest() on an rma.ls fit with btt= or att= refits the model; R keeps the coefficient names
# (rownames of beta and alpha, columns of the permutation matrices), the port lost them (coefnames "" and alpha.names ".2").
# Expected values: oracle_j31_small_types/oracle-j31-small-types.json, made by make_j31_small_types.R with R 4.6.0 / metafor 5.3-4 (dat.bcg, OR).
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. test/port/runtests_j31_small_types.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_small_types", "oracle-j31-small-types.json"))
const D = O["meta"]["data"]
const d = (yi = Float64.(D["yi"]), vi = Float64.(D["vi"]), ablat = Float64.(D["ablat"]), year = Float64.(D["year"]))
const FITS = Dict(
    "m_ablat_s_ablat" => () -> MP.rma_uni(d.yi, d.vi; data = d, method = "REML", mods = "~ ablat", scale = "~ ablat"),
    "m_ablat_year_s_ablat" => () -> MP.rma_uni(d.yi, d.vi; data = d, method = "REML", mods = "~ ablat + year", scale = "~ ablat"),
    "int_s_ablat_year" => () -> MP.rma_uni(d.yi, d.vi; data = d, method = "REML", scale = "~ ablat + year"))
strs(v) = String[String(z) for z in v]
ints(v) = v isa AbstractVector ? Int[Int(z) for z in v] : Int[Int(v)]

@testset "J31 permutest.rma.ls keeps coefficient names when btt / att refit the model" begin
    for c in O["cases"]
        @testset "$(c["id"])" begin
            x = quiet(FITS[c["fit"]])
            kw = Dict{Symbol,Any}(Symbol(k) => (v isa AbstractVector ? Float64.(v) : v) for (k, v) in c["args"])
            MP.set_seed(1)
            r = quiet(() -> MP.permutest(x; iter = 20, kw...))
            @test strs(r["coefnames"]) == strs(c["beta_rownames"])
            @test strs(r["alpha.names"]) == strs(c["alpha_rownames"])
            @test size(r["beta.perm"], 2) == length(c["beta_perm_colnames"])
            @test size(r["alpha.perm"], 2) == length(c["alpha_perm_colnames"])
            @test ints(r["btt"]) == ints(c["btt"])
            @test ints(r["att"]) == ints(c["att"])
            @test (r["p"], r["q"], r["k"]) == (c["p"], c["q"], c["k"])
        end
    end
end
