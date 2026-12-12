# SPDX-License-Identifier: GPL-2.0-only
# J28: show() of matreg / summary(matreg) / confint(matreg) with IOContext(:digits => d), the port's form of print(x, digits = d).
# Oracle: oracle_j28/oracle-j28-matreg-digits.json (make_j28_matreg_digits.R, live R / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j28_matreg_digits.jl
using Test
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j28", "oracle-j28-matreg-digits.json"))
cmat = [1 0.4 0.3; 0.4 1 0.2; 0.3 0.2 1.0]
Vd = [0.02 0 0; 0 0.03 0; 0 0 0.025]
fits = Dict("n" => MP.matreg(1, 2:3; R=cmat, n=50), "V" => MP.matreg(1, 2:3; R=cmat, V=Vd))
txt(x, dg) = sprint((io, v) -> show(dg === nothing ? io : IOContext(io, :digits => dg), MIME("text/plain"), v), x)
# R's capture.output() drops the final newline; the port ends with the blank line R's print.* also writes
norm(s) = rstrip(s, ['\n'])
@testset "matreg print digits vs R" begin
    for (key, o) in sort(collect(O); by=first)
        nm, dgs = split(key, "_")
        dg = dgs == "default" ? nothing : parse(Int, dgs)
        mr = fits[nm]
        @testset "$key" begin
            @test norm(txt(mr, dg)) == norm(o["print"])
            @test norm(txt(MP.matreg_summary(mr), dg)) == norm(o["summary"])
            @test norm(txt(MP.matreg_confint(mr), dg)) == norm(o["confint"])
        end
    end
end
