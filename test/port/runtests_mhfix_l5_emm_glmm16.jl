# SPDX-License-Identifier: GPL-2.0-only
# Successor of runtests_mhfix_l5_emm.jl on the merged tree (merge C, 16 Dec 2026); the original file is untouched. By design (case now matches R): with lme4's order of
# arithmetic in rma_glmm (Metafor.GlmmROrder.ON[], default on macOS arm64) the rma.glmm UM.FS fit equals R's end point, so the two glmm_int cases (emmprep/glmm_int/args,
# emmprep_args/glmm_int; formerly "R4 evidence") now match R: the passing counts are 131 and 66 instead of 130 and 65 and the expected-failure set loses those two ids.
# Where the path is off the original expectations hold.
# SPDX-License-Identifier: GPL-2.0-only
# Successor of runtests_l5_emm_adapter.jl after emmprep() returns R's degenerate grid for rma.mh and rma.peto (16 Dec 2026): the two emmprep/*/data cases now match (130 and 65).
# L5 (16 Dec 2026): the emmprep / emmprep_args cases of the text-and-formula comparison, read through an adapter for the EmmGrid.
# test/port/l5_emm_adapter/run-tfu-l5.jl is the frozen comparison runner (jl-w2-text-formula-utils-r2) with three additions: PORT_SRC (port source),
# ONLY (record filter) and emm_adapter.jl (an EmmGrid is handed to the compare code as the arguments emmprep() passes to emmeans::qdrg).
# Oracle: l5_emm_adapter/oracle-emm-subset.json = the 203 emmprep / emmprep_args cases of the oracle made live in R 4.6.0, metafor 5.3-4, emmeans 2.0.3
# on 16 Dec 2026 (make-jl-w2-text-formula-utils-r2.R, unedited). Tolerances are the runner's (kind A 1e-10 + 1e-12, kind B 1e-6 + 1e-8); none is changed.
# Run: OPENBLAS_NUM_THREADS=1 julia --project=<env with JSON> test/port/runtests_l5_emm_adapter.jl   (about 1.5 minutes; starts one julia process)
using Test, JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
const GLMM_ON = Main.Metafor.GlmmROrder.ON[]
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
    "emmprep/glmm_int/args" => "rma.glmm UM.FS end point (R4 evidence, see the L5 notes)",
    "emmprep_args/glmm_int" => "same",
    "emmprep/mh_rr/args" => "R2-e (ruled: an R fault, not copied): R names the rma.mh coefficient NA",
    "emmprep_args/mh_rr" => "R2-e",
    "emmprep/peto/args" => "R2-e", "emmprep_args/peto" => "R2-e")
@testset "emmprep through the EmmGrid adapter, rma.mh and rma.peto grids included" begin
    @test length(L5R) == 203
    @test count(c -> c["record"] == "emmprep" && c["pass"], L5R) == (GLMM_ON ? 131 : 130)
    @test count(c -> c["record"] == "emmprep_args" && c["pass"], L5R) == (GLMM_ON ? 66 : 65)
    @test Set(c["id"] for c in L5R if !c["pass"]) == (GLMM_ON ? setdiff(Set(keys(L5_EXPECTED_FAIL)), Set(["emmprep/glmm_int/args", "emmprep_args/glmm_int"])) : Set(keys(L5_EXPECTED_FAIL)))
    # no case fails for the reason the adapter removes
    @test !any(c -> any(occursin("not a named tuple", i) for i in c["issues"]), L5R)
    @test all(c -> c["port_error"] === nothing || c["r_error"] !== nothing, L5R)
end
