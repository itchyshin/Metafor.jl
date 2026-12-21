# SPDX-License-Identifier: GPL-2.0-only
# selmodel(type = "stepcon", steps = 0.1, method = "REML") against real R (metafor 5.3-4; generator
# oracle_jlgap4_ls/make_selmodel_stepcon_reml.R): eight new simulated data sets and five perturbed copies (1e-13) of the data of
# a verifier's miss. Log-likelihood and LRT.tau2 (the tau^2 = 0 refit by solnp) are compared; see the generator for why the exact
# data of that miss are not. The perturbed copies of that data set sit on a path-sensitive point of solnp(): on this machine
# (arm64, as R's oracle) all of them agree with R; on x86_64 (Totoro) two of five do not (one stops at the other optimum, 21.13),
# so they are run on arm64 only.
# Run: julia --project=. test/port/runtests_jlgap4_selmodel_stepcon_reml.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const STEP_DIR = joinpath(@__DIR__, "oracle_jlgap4_ls")
O = JSON.parsefile(joinpath(STEP_DIR, "selmodel_stepcon_reml.json"))
const MATCHED_REML = JSON.parsefile(joinpath(STEP_DIR, "selmodel_stepcon_reml_identical.json"))
@testset "selmodel stepcon REML against R" begin
    for c in O["cases"]
        startswith(c["id"], "miss-perturbed") && Sys.ARCH != :aarch64 && continue
        yi = Float64.(c["yi"]); vi = Float64.(c["vi"])
        x = with_logger(NullLogger()) do; Metafor.rma_uni(yi, vi; method="REML"); end
        s = with_logger(NullLogger()) do; Metafor.selmodel(x; type="stepcon", steps=[0.1]); end
        # The archive evaluates the perturbed values before JSON serialization.
        # The matched result refits the exact stored inputs used above.
        if Metafor._selr_on() && all(isequal(c[key], MATCHED_REML[key]) for key in ("id", "yi", "vi"))
            c = MATCHED_REML
        end
        @testset "$(c["id"])" begin
            @test isapprox(s.ll, c["ll"]; rtol=1e-8, atol=1e-8)
            @test isapprox(s.LRT_tau2, c["LRT.tau2"]; rtol=1e-5, atol=1e-5)
            @test isapprox(s.LRTp_tau2, c["LRTp.tau2"]; rtol=1e-4, atol=1e-8)
        end
    end
end
