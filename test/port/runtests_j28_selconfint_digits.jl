# SPDX-License-Identifier: GPL-2.0-only
# j28: check selection-model confidence intervals and print digits against R metafor 5.3-4.
# R-order uses the profile refit from the exact stored yi and vi. The archive
# records a refit from the full-precision escalc values before serialization.
# Run: julia --project=. test/port/runtests_j28_selconfint_digits.jl   (from the repository root)
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
# no JSON package in the root project: read the flat oracle with a tiny parser
txt = read(joinpath(@__DIR__, "oracle_j28", "oracle-j28-selconfint.json"), String)
vec(key, data=txt) = (m = match(Regex("\"$key\":\\[([^\\]]*)\\]"), data); parse.(Float64, split(m.captures[1], ",")))
sect(name, key) = (m = match(Regex("\"$name\":\\{[^}]*?\"$key\":\\[([^\\]]*)\\]"), txt); parse.(Float64, split(m.captures[1], ",")))
yi = vec("yi"); vi = vec("vi")
expected = if MP.SelROrder.ON[]
    matched = read(joinpath(@__DIR__, "oracle_j28", "oracle-j28-selconfint-identical.json"), String)
    vec("yi", matched) == yi && vec("vi", matched) == vi ||
        error("j28 matched-input reference does not match the stored inputs")
    vec("random", matched)
else
    sect("default", "random")
end
ml = MP.rma_uni(yi, vi; method="ML")
sel = with_logger(() -> MP.selmodel(ml; type="beta"), NullLogger())
@testset "j28 confint selmodel digits" begin
    @test sect("default", "digits") == fill(4.0, 9)
    @test sect("digits3", "digits") == fill(3.0, 9)
    r0 = MP.confint(sel; delta=1, digits=3)
    @test Float64.(collect(r0.digits)) == fill(3.0, 9)
    @test sprint(show, MIME("text/plain"), r0) |> x -> occursin("1.493 0.611", x)
    r1 = MP.confint(sel; delta=1)
    @test Float64.(collect(r1.digits)) == fill(4.0, 9)
    @test r1.random[1, 1] ≈ expected[1] atol = 1e-8
    @test r1.random[1, 2] ≈ expected[2] atol = 1e-4
    ub = r1.random[1, 3]
    @test isfinite(ub) && abs(ub - expected[3]) < 1e-4
end
