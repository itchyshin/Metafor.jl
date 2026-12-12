# SPDX-License-Identifier: GPL-2.0-only
# j28: labbe() error texts. R metafor 5.3-4 (oracle_j28/labbe_errors.tsv from make_labbe_errors.R).
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j28_labbe_errors.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
emsg(f) = try with_logger(f, NullLogger()); "no error" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
const ORA = Dict(split(l, '\t'; limit=2) |> p -> p[1] => p[2] for l in readlines(joinpath(@__DIR__, "oracle_j28", "labbe_errors.tsv")))
const yi = [0.2, -0.1, 0.5, 0.0, 0.3, -0.2, 0.7, 0.1]; const vi = [0.05, 0.02, 0.07, 0.01, 0.03, 0.04, 0.08, 0.02]
@testset "j28 labbe error texts" begin
    @test emsg(() -> MP.labbe(MP.rma_uni(yi, vi; measure="OR"); draw=false)) == ORA["yivi_OR"]
    @test emsg(() -> MP.labbe(MP.rma_uni(yi, vi; measure="RR"); pi=true, draw=false)) == ORA["yivi_RR_pi"]
    mv = with_logger(() -> MP.rma_mv(yi, vi; random="~ 1 | g", data=Dict{Symbol,Any}(:yi=>yi, :vi=>vi, :g=>[1,1,2,2,3,3,4,4])), NullLogger())
    @test emsg(() -> MP.labbe(mv; draw=false)) == ORA["mv"]
end
