# SPDX-License-Identifier: GPL-2.0-only
# R 5.0-1 cross-check: escalc container (new_escalc, copy_escalc, default_digits sections) against the golden
# oracle test/port/oracle_r50/escalc_container_helpers.json (R 4.6.0, metafor 5.0.1, seed 50, k = 6, measure RR).
# The oracle report listed no Julia-specific functions, so the Julia side is Metafor.escalc() and its frame.
# NOT covered here: escalc_info (subset / rbind / cbind / aggregate / summary names).
# Run: julia +1.12 --project=test/port test/port/runtests_r50_escalc_container_helpers.jl   (from the repository root)
# Tolerance: 1e-8 relative.

using Test
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const RTOL = 1e-8
const O = JSON.parsefile(joinpath(@__DIR__, "oracle_r50", "escalc_container_helpers" * get(ENV, "METAFOR_ORACLE_SUFFIX", "") * ".json"))
const D = O["inputs"]["data"]
const dat = (ai = Int.(D["ai"]), bi = Int.(D["bi"]), ci = Int.(D["ci"]), di = Int.(D["di"]),
             study = String.(D["study"]), cl = Int.(D["cl"]), n1 = Int.(D["n1"]), n2 = Int.(D["n2"]))

fv(x) = Float64[v === nothing ? NaN : Float64(v) for v in x]
adict(f) = Dict{String,Any}(f.attrs)

function check_frame(e, g, label)
    @testset "$label" begin
        f = e.frame
        @test String.(names(e)) == String.(g["names"])
        @test length(f.rownames) == g["nrow"]
        @test String.(f.rownames) == String.(g["row_names"])
        @test e.measure == g["measure"]
        @test isapprox(fv(e.yi), fv(g["yi"]); rtol = RTOL)
        @test isapprox(fv(e.vi), fv(g["vi"]); rtol = RTOL)
        ca = Metafor.colattrs(e, "yi")
        @test isapprox(fv(ca["ni"]), fv(g["ni"]); rtol = RTOL)
        @test ca["measure"] == g["measure"]
        gd = g["digits"]
        a = adict(f)
        ad = Dict{String,Any}(a["digits"])
        @test Set(keys(ad)) == Set(keys(gd))
        @test all(ad[k] == gd[k] for k in keys(gd))
        @test String.(a["yi.names"]) == [g["yi_names"]]
        @test String.(a["vi.names"]) == [g["vi_names"]]
    end
end

mk(; kw...) = escalc("RR"; ai = :ai, bi = :bi, ci = :ci, di = :di, data = dat, slab = :study, kw...)

@testset "R 5.0-1 escalc container helpers" begin
    N = O["outputs"]["new_escalc"]
    e4 = mk()
    e3 = mk(digits = 3)
    check_frame(e4, N["RR"], "new_escalc RR")
    check_frame(e3, N["RR_digits3"], "new_escalc RR digits=3")

    @testset "default_digits" begin
        ad = Dict{String,Any}(adict(e4.frame)["digits"])
        for (k, v) in O["outputs"]["default_digits"]
            @test ad[k] == v
        end
    end

    @testset "copy_escalc (copy-on-modify)" begin
        C = O["outputs"]["copy_escalc"]
        orig = mk()
        cp = deepcopy(orig)
        cp.yi[1] = 99.0
        @test isapprox(fv(orig.yi), fv(C["original_after_modify"]["yi"]); rtol = RTOL)
        @test isapprox(fv(cp.yi), fv(C["copy_modified"]["yi"]); rtol = RTOL)
        @test isapprox(fv(orig.vi), fv(C["copy_modified"]["vi"]); rtol = RTOL)
    end
end
