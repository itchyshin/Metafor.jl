# SPDX-License-Identifier: GPL-2.0-only
# j28: confint of a selection model. (1) the `digits` element is R's named vector of nine values (est, se, test, pval, ci, var, sevar,
# fit, het), also when no digits are given (R: 4 each) -- red before, green after. (2) the profile CI of delta.1 of a beta selection
# model against live R (metafor 5.3-4; oracle_j28/make_j28_selconfint.R). The upper bound is @test_broken: with R's own escalc()
# numbers the port's BFGS refit takes a different path from R's, hits an integrate() failure (R itself fails at that point) and the
# upper bound is NaN (see REPORT.md); the bound is not in this source file.
# Run: julia --project=. test/port/runtests_j28_selconfint_digits.jl   (from the repository root)
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
# no JSON package in the root project: read the flat oracle with a tiny parser
txt = read(joinpath(@__DIR__, "oracle_j28", "oracle-j28-selconfint.json"), String)
vec(key) = (m = match(Regex("\"$key\":\\[([^\\]]*)\\]"), txt); parse.(Float64, split(m.captures[1], ",")))
sect(name, key) = (m = match(Regex("\"$name\":\\{[^}]*?\"$key\":\\[([^\\]]*)\\]"), txt); parse.(Float64, split(m.captures[1], ",")))
yi = vec("yi"); vi = vec("vi")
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
    @test r1.random[1, 1] ≈ sect("default", "random")[1] atol = 1e-8
    @test r1.random[1, 2] ≈ sect("default", "random")[2] atol = 1e-4
    ub = r1.random[1, 3]
    @test isfinite(ub) && abs(ub - sect("default", "random")[3]) < 1e-4
end
