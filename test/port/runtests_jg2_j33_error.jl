# SPDX-License-Identifier: GPL-2.0-only
# Lane jl-jg2-16dec (17 Dec 2026), follow-up 3d of DECISIONS-OPEN-14dec.md: rma_glmm(model = "CM.EL", method = "ML", mods = ~ ablat) on dat.bcg.
# R 5.3-4 stops on this call, three times out of three, with both density routines: "Cannot fit ML model. Optimizer (nlminb) did not achieve convergence
# (convergence = 1)." (oracle_jg2_j33_error/oracle-jg2-j33-error.json, written live by make_jg2_j33_error.R). The existing runtests_j33_cmel_endpoint.jl only checks that
# the oracle holds an error text for this case (it never calls the port), so the note that "the port returns a fit" could not be tested there. This file calls the port
# and compares the stop and its text with R's. Tolerance: the error message must be equal after white-space collapse (as in the other error-text checks).
# Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jg2_j33_error.jl   (from the repository root; about 1 minute)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORA = JSON.parsefile(joinpath(@__DIR__, "oracle_jg2_j33_error", "oracle-jg2-j33-error.json"))
quiet(f) = with_logger(f, NullLogger())
norm_(s) = join(split(strip(String(s))), " ")
bcg = MP.load_dataset("dat.bcg")
bcgd = (tpos=Float64.(bcg.tpos), tneg=Float64.(bcg.tneg), cpos=Float64.(bcg.cpos), cneg=Float64.(bcg.cneg), ablat=Float64.(bcg.ablat))
bc(; kw...) = MP.rma_glmm(; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcgd, measure="OR", model="CM.EL", method="ML", mods="~ ablat", kw...)
function stop_text(f)
    try
        quiet(f); return nothing
    catch e
        return e isa ErrorException ? norm_(e.msg) : "NOT AN ErrorException: " * sprint(showerror, e)
    end
end
@testset "jg2 j33: bcg CM.EL ML mods = ~ ablat stops like R" begin
    want = unique(norm_.(vcat(ORA["default"], ORA["dnoncenhypergeom"])))
    @test length(want) == 1                      # R gives one text in all six calls
    @test startswith(want[1], "Cannot fit ML model. Optimizer (nlminb) did not achieve convergence")
    @testset "default density routine" begin
        @test stop_text(() -> bc()) == want[1]
    end
    @testset "dnchgcalc = dnoncenhypergeom" begin
        @test stop_text(() -> bc(control=Dict(:dnchgcalc => "dnoncenhypergeom"))) == want[1]
    end
end
