# SPDX-License-Identifier: GPL-2.0-only
# J28 plot_profile on an object that is not a profile: R stops with the chkclass text (oracle_j28/oracle-j28-plot-profile-class.txt).
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j28_plot_profile_class.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
rtxt = first(filter(!isempty, readlines(joinpath(@__DIR__, "oracle_j28", "oracle-j28-plot-profile-class.txt"))))
@testset "J28 plot_profile class check" begin
    for obj in (1, Dict("a" => 1), "x")
        e = try; MP.plot_profile(obj); nothing; catch err; err; end
        @test e !== nothing
        @test e !== nothing && sprint(showerror, e) |> s -> occursin(rtxt, s)
    end
    # a real profile still plots
    b = MP.load_dataset("dat.bcg"); es = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
    x = with_logger(NullLogger()) do; MP.rma_uni(es.yi, es.vi); end
    p = with_logger(NullLogger()) do; MP.profile_rma_uni(x; steps=6); end
    r = MP.plot_profile(p)
    @test !isempty(r.trace)
end
