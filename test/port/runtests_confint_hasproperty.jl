# SPDX-License-Identifier: GPL-2.0-only
# Regression test (jl-confint-mv-trace-14dec): b8680ad made propertynames(::Confint) list R's element names only, so
# hasproperty(ci, :fixed_names) / hasproperty(ci, :random_names) became false although ci.fixed_names / ci.random_names still read.
# Code that guards the read with hasproperty (the comparison harness of lane jl-fit-prints-sel) then saw empty row names.
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. test/port/runtests_confint_hasproperty.jl   (from the repository root)
using Test, Logging
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const CH = Metafor
q(f) = with_logger(f, NullLogger())

yi = [0.2, 0.5, -0.1, 0.4, 0.3, 0.0, 0.6, 0.1, 0.35, 0.25]
vi = [0.04, 0.05, 0.03, 0.06, 0.04, 0.05, 0.03, 0.04, 0.05, 0.06]
D = Dict{Symbol,Any}(:yi => yi, :vi => vi, :trial => collect(1:10), :x => [1.0, 2, 3, 4, 5, 6, 7, 8, 9, 10] ./ 10)

@testset "hasproperty on Confint sees the row names (rma.uni)" begin
    res = q(() -> CH.rma_uni(yi, vi; mods="~ x", data=D))
    ci = q(() -> CH.confint(res; fixed=true))
    @test ci.fixed_names == ["intrcpt", "x"]
    @test ci.random_names == ["tau^2", "tau", "I^2(%)", "H^2"]
    @test hasproperty(ci, :fixed_names) && hasproperty(ci, :random_names)
    @test hasproperty(ci, :fixed) && hasproperty(ci, :random)
    # R's names(): the row-name fields stay out of the public list (j31_typerec)
    @test !(:fixed_names in propertynames(ci)) && !(:random_names in propertynames(ci))
end

@testset "hasproperty on Confint sees the row names (rma.mv, confint_rma_mv)" begin
    base = (; random="~ 1 | trial", mods="~ x")
    mv = q(() -> CH.rma_mv(yi, vi; data=D, base...))
    refit = (; sigma2=nothing, kw...) -> CH.rma_mv(yi, vi; data=D, base..., sigma2=sigma2)
    cw = q(() -> CH.confint_rma_mv(mv; refit=refit, fixed=true))
    @test hasproperty(cw, :fixed_names) && cw.fixed_names == ["intrcpt", "x"]
    cs = q(() -> CH.confint_rma_mv(mv; refit=refit, sigma2=1))
    @test hasproperty(cs, :random_names) && cs.random_names == ["sigma^2", "sigma"]
    pn = hasproperty(cs, :random_names) ? String.(getproperty(cs, :random_names)) : String[]
    @test pn == ["sigma^2", "sigma"]
end
