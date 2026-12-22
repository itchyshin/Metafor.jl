# SPDX-License-Identifier: GPL-2.0-only
# j32 (lane jl-glmm-14dec): stage 1 of glmer() is minqa::bobyqa for every route of rma_glmm (before: for UM.FS only; the other routes used a
# one-dimensional search). Cases where R's end point depends on it:
#   - UM.FS on a table whose heterogeneity estimate is on the bound: R's theta is exactly 0 (tau2 = 0, "tau ... 0" in print); the old stage 1 left 5.7e-16.
#   - UM.RS on dat.bcg: beta, tau2, sigma2 and se agree with R to rtol 1e-6 (se was 2.2e-6 off); with cor = TRUE the beta was 1.6e-6 off.
# Oracle: oracle_j32_glmm_stage1/oracle-j32-glmm-stage1.json (metafor 5.3-4, made by make_j32_glmm_stage1.R).
# Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j32_glmm_stage1.jl   (from the repository root)
using Test
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORA = JSON.parsefile(joinpath(@__DIR__, "oracle_j32_glmm_stage1", "oracle-j32-glmm-stage1.json"))
function clean(lines)
    l = [rstrip(String(z)) for z in lines]
    while !isempty(l) && isempty(l[1]); popfirst!(l); end
    while !isempty(l) && isempty(l[end]); pop!(l); end
    l
end
shown(x) = clean(split(sprint(show, MIME("text/plain"), x), '\n'))
close_(a, b) = all(abs.(Float64.(a) .- Float64.(b)) .<= 1e-8 .+ 1e-6 .* abs.(Float64.(b)))   # kind B of the comparison records
asvec(x) = x isa AbstractVector ? Float64.(x) : x isa AbstractMatrix ? Float64.(Base.vec(x)) : [Float64(x)]

tz = (ai=[0.0, 3, 0, 8, 5, 2], bi=[20.0, 17, 25, 12, 15, 18], ci=[0.0, 6, 2, 11, 9, 0], di=[20.0, 14, 23, 9, 11, 20])
bcg = MP.load_dataset("dat.bcg")
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
# UM.RS on dat.bcg: glmer()'s end point depends on the last bit of a deviance. With cor = TRUE R 4.6.1 on x86-64 Linux gives
# beta 1.5e-6 from the arm64 macOS reference (tolerance 1e-6). Without cor R moves by 1.1e-7 in se; the port on x86-64 Linux
# with Julia 1.13 moves by more than 1e-6 there, with Julia 1.10 it does not.
const XF_J32 = xf_list(["umrs-se-vb", "umrs-cor-beta"], ["umrs-cor-beta"])
@testset "j32 UM.FS, heterogeneity on the bound" begin
    o = ORA["tzero"]
    r = MP.rma_glmm(; measure="OR", ai=tz.ai, bi=tz.bi, ci=tz.ci, di=tz.di, model="UM.FS")
    @test asvec(o["tau2"]) == [0.0]
    @test r.tau2 == 0.0
    @test close_(r.beta, asvec(o["beta"])) && close_(r.se, asvec(o["se"])) && close_(r.ci_lb, asvec(o["ci.lb"])) && close_(r.ci_ub, asvec(o["ci.ub"]))
    @test shown(r) == clean(o["print"])
    @test shown(MP.summary(r)) == clean(o["summary"])
end
@testset "j32 UM.RS on dat.bcg" begin
    o = ORA["umrs"]
    r = MP.rma_glmm(; measure="OR", ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, model="UM.RS")
    @test close_(r.beta, asvec(o["beta"])) && close_(r.tau2, asvec(o["tau2"])) && close_(r.sigma2, asvec(o["sigma2"]))
    xf_test(XF_J32, "umrs-se-vb", close_(r.se, asvec(o["se"])) && close_(asvec(r.vb), asvec(o["vb"])))
    oc = ORA["umrs_cor"]
    rc = MP.rma_glmm(; measure="OR", ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, model="UM.RS", cor=true)
    xf_test(XF_J32, "umrs-cor-beta", close_(rc.beta, asvec(oc["beta"])))
end
