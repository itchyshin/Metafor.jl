# SPDX-License-Identifier: GPL-2.0-only
# j33 (lane jl-glmm-14dec): the maximum-likelihood end point of rma_glmm(model = "CM.EL") with R's DEFAULT density routine (BiasedUrn) is R's own:
# nlminb() on R's objective (integrate() with its tolerance 1.2e-4, so the objective is noisy) started at the CM.AL (glmer) estimates.
# Before: the default route minimised a stand-in with a tight integration tolerance and landed 2.3e-7 (beta) and 2.4e-6 (tau2) from R's end point on
# dat.nielweise2007 (above the records' kind B limit 1e-6). The covariance fields (Hessian) are NOT asserted here: R's r = 16 numDeriv Hessian of that noisy objective is
# rounding noise (see runtests_glmm_cmel_dnch.jl) and the port keeps its exact-density Hessian.
# Tolerance, fixed before the first run: beta, tau2 and the log-likelihood rtol 1e-7 plus atol 1e-9.
# Oracle: oracle_j33_cmel_endpoint/oracle-j33-cmel-endpoint.json (R 5.3-4, make_j33_cmel_endpoint.R).
# Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j33_cmel_endpoint.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORA = JSON.parsefile(joinpath(@__DIR__, "oracle_j33_cmel_endpoint", "oracle-j33-cmel-endpoint.json"))["cases"]
quiet(f) = with_logger(f, NullLogger())
bcg = MP.load_dataset("dat.bcg")
nw = MP.load_dataset("dat.nielweise2007")
bcgd = (tpos=Float64.(bcg.tpos), tneg=Float64.(bcg.tneg), cpos=Float64.(bcg.cpos), cneg=Float64.(bcg.cneg), ablat=Float64.(bcg.ablat), year=Float64.(bcg.year))
nwd = (ai=Float64.(nw.ai), bi=Float64.(nw.n1i .- nw.ai), ci=Float64.(nw.ci), di=Float64.(nw.n2i .- nw.ci), year=Float64.(nw.year))
bc(; kw...) = MP.rma_glmm(; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcgd, measure="OR", model="CM.EL", method="ML", kw...)
nwf(; kw...) = MP.rma_glmm(; ai=:ai, bi=:bi, ci=:ci, di=:di, data=nwd, measure="OR", model="CM.EL", method="ML", kw...)
const CASES = Pair{String,Function}["bcg.ML" => () -> bc(), "nw07.ML" => () -> nwf(), "bcg.mods-ablat" => () -> bc(mods="~ ablat"),
    "nw07.mods-year" => () -> nwf(mods="~ year"), "bcg.mods-ablat+year" => () -> bc(mods="~ ablat + year")]
close_(a, b) = all(abs.(Float64.(a) .- Float64.(b)) .<= 1e-9 .+ 1e-7 .* abs.(Float64.(b)))
vec1(x) = x isa AbstractVector ? Float64.(x) : [Float64(x)]
@testset "j33 CM.EL ML end point vs R (default density)" begin
    @test sort(first.(CASES)) == sort(collect(keys(ORA)))
    for (name, f) in CASES
        o = ORA[name]
        @testset "$name" begin
            if haskey(o, "error")          # R's nlminb stops on its noisy objective (bcg.mods-ablat); nothing to compare
                @test o["error"] isa AbstractString
            else
                r = quiet(f)
                @test close_(r.beta, vec1(o["beta"]))
                @test close_(r.tau2, vec1(o["tau2"]))
                @test close_(r.fit_stats.ML[1], vec1(o["ll"]))
            end
        end
    end
end
