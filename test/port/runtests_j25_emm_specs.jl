# SPDX-License-Identifier: GPL-2.0-only
# J25 (11 December 2026): emmeans() specs that name a variable more than once. R 4.6.0 / metafor 5.3-4 / emmeans:
#   dat <- escalc(measure = "RR", ..., data = dat.bcg); dat$g <- factor(rep(c("a","b","c"), length.out = 13))
#   x <- rma(yi, vi, mods = ~ alloc + g, data = dat); em <- emmprep(x)
#   emmeans(em, ~ g:alloc + alloc) gives the columns g, alloc, emmean, SE, df, asymp.LCL, asymp.UCL (the union of the
#   variables, in order of first appearance); likewise ~ g + g, c("g", "g"), ~ g | g (column g only), ~ g | alloc + g (g, alloc),
#   ~ alloc:g + g (alloc, g). R never stops with a duplicate-variable error.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j25_emm_specs.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())

b = MP.load_dataset("dat.bcg"); e = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
dat = (alloc=String.(b.alloc), g=repeat(["a", "b", "c"], 5)[1:13])
x = quiet(() -> MP.rma_uni(e.yi, e.vi; mods="~ alloc + g", data=dat))
em = MP.emmprep(x)
cn(s) = String.(getfield(s, :names))

@testset "emmeans: variables named twice in specs are used once" begin
    s = quiet(() -> MP.emmeans(em, "~ g:alloc + alloc"))
    @test cn(s) == ["g", "alloc", "emmean", "SE", "df", "asymp.LCL", "asymp.UCL"]
    est = [-1.1445269, -0.4626998, -0.5703496, -1.3303148, -0.6484877, -0.7561375, -0.7281998, -0.0463727, -0.1540225]
    se = [0.5859998, 0.4847505, 0.4701257, 0.3497564, 0.3620653, 0.4086392, 0.3759578, 0.4265303, 0.5039217]
    @test all(isapprox.(Float64.(getfield(s, :columns)[3]), est; atol=1e-6))
    @test all(isapprox.(Float64.(getfield(s, :columns)[4]), se; atol=1e-6))
    for (sp, want) in (("~ g + g", ["g"]), ("~ g | g", ["g"]), ("~ g | alloc + g", ["g", "alloc"]), ("~ alloc:g + g", ["alloc", "g"]))
        @test cn(quiet(() -> MP.emmeans(em, sp)))[1:length(want)] == want
        @test cn(quiet(() -> MP.emmeans(em, sp)))[length(want)+1] == "emmean"
    end
    @test cn(quiet(() -> MP.emmeans(em, ["g", "g"])))[1:2] == ["g", "emmean"]
end
