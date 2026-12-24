# SPDX-License-Identifier: GPL-2.0-only
# L5 (16 Dec 2026): the emmprep / emmprep_args cases of the text-and-formula comparison, read through an adapter for the EmmGrid.
# test/port/l5_emm_adapter/run-tfu-l5.jl is the frozen comparison runner (jl-w2-text-formula-utils-r2) with three additions: PORT_SRC (port source),
# ONLY (record filter) and emm_adapter.jl (an EmmGrid is handed to the compare code as the arguments emmprep() passes to emmeans::qdrg).
# Oracle: l5_emm_adapter/oracle-emm-subset.json = the 203 emmprep / emmprep_args cases of the oracle made live in R 4.6.0, metafor 5.3-4, emmeans 2.0.3
# on 16 Dec 2026 (make-jl-w2-text-formula-utils-r2.R, unedited). Tolerances are the runner's (kind A 1e-10 + 1e-12, kind B 1e-6 + 1e-8); none is changed.
# Run: OPENBLAS_NUM_THREADS=1 julia --project=<env with JSON> test/port/runtests_l5_emm_adapter.jl   (about 1.5 minutes; starts one julia process)
using Test, JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
const L5_GLMM_R_ORDER = Metafor.GlmmROrder.ON[]
const L5DIR = joinpath(@__DIR__, "l5_emm_adapter")
const L5OUT = tempname() * ".json"
withenv("PORT_SRC" => joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"), "ORACLE" => joinpath(L5DIR, "oracle-emm-subset.json"), "OUT" => L5OUT,
        "ONLY" => "emmprep,emmprep_args", "OPENBLAS_NUM_THREADS" => "1", "JULIA_NUM_THREADS" => "2") do
    run(pipeline(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(joinpath(L5DIR, "run-tfu-l5.jl"))`; stdout = devnull, stderr = devnull))
end
const L5R = JSON.parsefile(L5OUT)["cases"]
const L5BY = Dict(c["id"] => c for c in L5R)
# the cases that still differ from R, and why (each is a known, separate matter; none is a reading fault of the adapter)
const L5_EXPECTED_FAIL = Dict(
    "emmprep/u_pas/args" => "R2: R leaves misc\$tran NULL for PAS",
    "emmprep_args/u_pas" => "R2: same",
    "emmprep/mh_rr/args" => "R2-e (open ruling): R names the rma.mh coefficient NA",
    "emmprep_args/mh_rr" => "R2-e",
    "emmprep/peto/args" => "R2-e", "emmprep_args/peto" => "R2-e")
const L5_GLMM_FALLBACK_FAIL = Set(["emmprep/glmm_int/args", "emmprep_args/glmm_int"])
@testset "L5 emmprep through the EmmGrid adapter" begin
    @test length(L5R) == 203
    @test count(c -> c["record"] == "emmprep" && c["pass"], L5R) == (L5_GLMM_R_ORDER ? 131 : 130)
    @test count(c -> c["record"] == "emmprep_args" && c["pass"], L5R) == (L5_GLMM_R_ORDER ? 66 : 65)
    expected_failures = Set(keys(L5_EXPECTED_FAIL))
    # The R-order GLMM fit also reproduces the UM.FS endpoint.
    L5_GLMM_R_ORDER || union!(expected_failures, L5_GLMM_FALLBACK_FAIL)
    @test Set(c["id"] for c in L5R if !c["pass"]) == expected_failures
    # no case fails for the reason the adapter removes
    @test !any(c -> any(occursin("not a named tuple", i) for i in c["issues"]), L5R)
    @test all(c -> c["port_error"] === nothing || c["r_error"] !== nothing, L5R)
end
