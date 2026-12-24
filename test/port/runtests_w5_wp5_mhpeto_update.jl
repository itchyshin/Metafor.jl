# SPDX-License-Identifier: GPL-2.0-only
# update() on rma.mh and rma.peto fits (R: update.rma refits from x$call). Before 5 Dec 2026 these fits recorded no call, so update() stopped
# with "Need an object with call component." (planning/w5/jl-model-utils, cases update/Fmh-*, update/Fpeto-90). Expected values from R 4.6.0 /
# metafor 5.3-4:
#   d <- data.frame(ai=c(4,6,3,62,33), bi=c(119,300,228,13536,5036), ci=c(11,29,11,248,47), di=c(128,274,209,12619,5761))
#   m <- rma.mh(ai=ai, bi=bi, ci=ci, di=di, data=d); update(m, measure="RR"); update(m, ~ x, level=90)  (the formula is ignored for rma.mh)
#   update(rma.peto(ai=ai, bi=bi, ci=ci, di=di, data=d), level=90); update(rma.mh(ai=, n1i=, ci=, n2i=), measure="RD")
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 julia --project=<env with JSON> test/port/runtests_w5_wp5_mhpeto_update.jl
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MF = Metafor
d = Dict{Symbol,Any}(:ai => [4, 6, 3, 62, 33], :bi => [119, 300, 228, 13536, 5036], :ci => [11, 29, 11, 248, 47], :di => [128, 274, 209, 12619, 5761])
cl(a, b) = isapprox(a, b; rtol=1e-10)
@testset "update() on rma.mh and rma.peto fits" begin
    m = rma_mh(; ai=:ai, bi=:bi, ci=:ci, di=:di, data=d)
    u = update(m; measure="RR")
    @test u isa MF.RmaMh && cl(u.beta, -1.1678808394392775) && cl(u.se, 0.10866295877399552)
    u2 = update(m, "~ x"; level=90)
    @test cl(u2.beta, -1.1839792538290603) && cl(u2.ci_lb, -1.3654986365665567) && cl(u2.ci_ub, -1.002459871091564)
    @test MF.formula(u2) === nothing
    p = rma_peto(; ai=:ai, bi=:bi, ci=:ci, di=:di, data=d)
    u3 = update(p; level=90)
    @test u3 isa MF.RmaPeto && cl(u3.beta, -1.0795556541808069) && cl(u3.ci_lb, -1.2353329053007234) && cl(u3.ci_ub, -0.92377840306089043)
    m4 = rma_mh(; ai=d[:ai], n1i=d[:ai] .+ d[:bi], ci=d[:ci], n2i=d[:ci] .+ d[:di])
    u4 = update(m4; measure="RD")
    @test cl(u4.beta, -0.01247528165055835) && cl(u4.se, 0.0010993251133620558)
    c = update(m; evaluate=false, measure="RR")       # the recorded call, with the new argument
    @test c isa MF.RmaCall && c[:measure] == "RR" && c[:ai] === :ai
end
