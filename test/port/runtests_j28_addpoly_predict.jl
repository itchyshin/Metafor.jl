# SPDX-License-Identifier: GPL-2.0-only
# addpoly_predict() on an object that is not a predict() result: R stops with
# "Argument 'x' must be an object of class \"predict.rma\"." (oracle made with R metafor 5.3-4).
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const OR = JSON.parsefile(joinpath(@__DIR__, "oracle_j28", "addpoly_predict_class.json"))
msg(f) = try; f(); "NO ERROR"; catch e; e isa ErrorException ? e.msg : (e isa ArgumentError ? e.msg : string(typeof(e))); end
@testset "addpoly_predict class check" begin
    @test msg(() -> MP.addpoly_predict(1; rows=1)) == OR["int"]
    @test msg(() -> MP.addpoly_predict("a"; rows=1)) == OR["str"]
    @test msg(() -> MP.addpoly_predict((pred=1,); rows=1)) == OR["list"]
    res = rma_uni([0.1, 0.3, 0.2], [0.02, 0.03, 0.025]; method="DL")
    @test MP.addpoly_predict(predict(res); rows=-2) !== nothing
end
