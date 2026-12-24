# SPDX-License-Identifier: GPL-2.0-only
# The methods "qe", "bc" and "mln" of conv_fivenum() are in the optional add-on MetaforEstmeansd (GPL-3.0-or-later).
#   1. without the add-on they stop with a message that names the add-on and gives the Pkg.develop command;
#   2. "blue" and the default method work without it;
#   3. after the add-on is loaded the three methods return a result.
# Run: julia --project=. test/port/runtests_licsplit_estmeansd.jl   (from the repository root)
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

call(m) = conv_fivenum(min=[3.0], q1=[5.0], median=[9.0], q3=[14.0], max=[30.0], n=[40.0], method=m, seed=1)

@testset "licsplit: conv_fivenum without the add-on" begin
    addondir = normpath(joinpath(@__DIR__, "..", "..", "addons", "MetaforEstmeansd"))
    @test isdir(addondir)
    for m in ("qe", "bc", "mln")
        e = try; call(m); nothing; catch err; err; end
        @test e isa ArgumentError
        msg = e isa ArgumentError ? e.msg : ""
        @test occursin("MetaforEstmeansd", msg)
        @test occursin("Pkg.develop(path = \"$(addondir)\")", msg)
        @test occursin("using MetaforEstmeansd", msg)
    end
    @test call("blue") !== nothing
    @test call("default") !== nothing
end

@testset "licsplit: conv_fivenum with the add-on" begin
    include(joinpath(@__DIR__, "load_estmeansd_addon.jl"))
    for m in ("qe", "bc", "mln")
        r = call(m)
        i1 = findfirst(==("mean"), r.names); i2 = findfirst(==("sd"), r.names)
        @test i1 !== nothing && i2 !== nothing
        @test isfinite(Float64(r.cols[i1][1])) && Float64(r.cols[i2][1]) > 0
    end
end
