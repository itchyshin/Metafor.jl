# SPDX-License-Identifier: GPL-2.0-only
# J26 (11 December 2026): as.matrix() / as.data.frame() of predict() of an rma.mv fit with struct "UN": the tau2.level column
# makes as.matrix() a character matrix in R (numbers as.character()'d with 15 significant digits), a numeric matrix with an NA
# column when no level is given (newmods without tau2.levels).
# Oracle: oracle_j26/oracle-j26b.json (make_j26b.R, live R 4.6 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j26_predict_un_matrix.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j26", "oracle-j26b.json"))
fl(v) = Float64[x === nothing ? NaN : x for x in v]
V = quiet(() -> MP.vcalc(fl(O["v1i"]); cluster=String.(O["author"]), type=String.(O["outcome"]), rho=0.5))
x = quiet(() -> MP.rma_mv(fl(O["yi"]), V; mods="~0+outcome", random="~ outcome | trial", struct_="UN",
                          data=(outcome=String.(O["outcome"]), trial=fl(O["trial"]))))
P = Dict("default" => MP.predict(x), "newmods" => MP.predict(x; newmods=[1.0 0; 0 1]),
         "newmods_lev" => MP.predict(x; newmods=[1.0 0; 0 1], tau2_levels=["PD", "AL"]))
@testset "predict(rma.mv, UN): as_matrix / as_data_frame" begin
    for nm in ("default", "newmods", "newmods_lev")
        o = O["mat"][nm]; p = P[nm]
        m = MP.as_matrix(p)
        pm = parent(m)
        @test size(pm) == Tuple(Int.(o["dim"]))
        @test m.dimnames[1] == String.(o["rownames"]) && m.dimnames[2] == String.(o["colnames"])
        if o["chr"]
            @test eltype(pm) <: Union{Missing,AbstractString}
            # the numbers are text (as.character, 15 digits): the last digits follow the optimiser, so the text is parsed and
            # compared at rtol 1e-6 + atol 1e-8; the level labels (not numbers) are compared exactly
            gs = String.(vec(pm)); rs = String.(o["data"])
            @test length(gs) == length(rs)
            for (a, b) in zip(gs, rs)
                fa = tryparse(Float64, a); fb = tryparse(Float64, b)
                (fa === nothing || fb === nothing) ? (@test a == b) : (@test isapprox(fa, fb; rtol=1e-6, atol=1e-8))
            end
            # as.character() format itself: 15 significant digits, no trailing zeros
            @test MP._r_as_character(0.35342816996253) == "0.35342816996253" && MP._r_as_character(1e-5) == "1e-05" &&
                  MP._r_as_character(-0.5) == "-0.5" && MP._r_as_character(2.0) == "2" && MP._r_as_character(1/3) == "0.333333333333333"
        else
            @test eltype(pm) <: Real
            d = fl(o["data"]); v = Float64.(vec(pm))
            @test all((isnan(a) && isnan(b)) || isapprox(a, b; rtol=1e-6, atol=1e-8) for (a, b) in zip(v, d))
        end
        f = MP.as_data_frame(p)
        @test f.names == String.(O["df"][nm]["names"])
    end
end

# R: as.character(c(1e-5, -0.5, 2, 1/3, 0.35342816996253, 1e5, 123456, 1e15, 1.5e-10, 0.0001, 1234.5678))
@testset "as.character() of doubles" begin
    @test MP._r_as_character.([1e-5, -0.5, 2, 1/3, 0.35342816996253, 1e5, 123456, 1e15, 1.5e-10, 0.0001, 1234.5678]) ==
          ["1e-05", "-0.5", "2", "0.333333333333333", "0.35342816996253", "1e+05", "123456", "1e+15", "1.5e-10", "1e-04", "1234.5678"]
end
