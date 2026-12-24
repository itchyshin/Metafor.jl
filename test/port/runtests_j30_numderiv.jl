# SPDX-License-Identifier: GPL-2.0-only
# j30 (lane jl-numderiv-13dec): the line-for-line translation of numDeriv::genD / numDeriv::hessian (method "Richardson",
# src/port/numderiv.jl) and the older copies of the same scheme used by the fits (`_numderiv_hessian` in optim_s2.jl for
# rma.ls / rma.mv / selmodel, `_glmm_numderiv_hessian` in glmm_cmel.jl for rma.glmm CM.EL).
# Oracle: oracle_j30_nd/oracle-j30-numderiv.json (R 4.6.0, numDeriv 2016.8-1.1; made by oracle_j30_nd/make_j30_numderiv.R).
# The test functions use +, -, *, / only, so R and Julia evaluate them with the same IEEE operations: every Hessian and
# genD matrix must be R's bit for bit, and every evaluated point must be R's, in R's order.
# Part 4 (rma_glmm's hessianCtrl as R's method.args) needs the patch planning/w5/jl-numderiv-13dec/rma_glmm-numderiv.patch
# applied to src/port/rma_glmm.jl; without it those checks are recorded as broken.
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. test/port/runtests_j30_numderiv.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const NDM = Metafor

const ND_O = JSON.parsefile(joinpath(@__DIR__, "oracle_j30_nd", "oracle-j30-numderiv.json"))
nd_f(s) = parse(Float64, s)
nd_v(v) = v isa AbstractVector ? Float64[nd_f(z) for z in v] : Float64[nd_f(v)]
nd_margs(m) = Dict{String,Any}(String(k) => (v isa AbstractString && k != "show.details" ? nd_f(v) : v) for (k, v) in m)

const ND_FUN = Dict{String,Function}(
    "quad2" => x -> (x[1] - 1) * (x[1] - 1) + 3 * x[1] * x[2] + 0.5 * x[2] * x[2],
    "quart2" => x -> x[1] * x[1] * x[1] * x[1] / 7 + x[1] * x[2] * x[2] - 2 * x[2] + 0.25 * x[2] * x[2] * x[2] * x[2],
    "rat3" => x -> 1 / (1 + x[1] * x[1] + 2 * x[2] * x[2] + 0.5 * x[3] * x[3]) + x[1] * x[2] * x[3],
    "rosen4" => x -> (s = 0.0; for i in 1:3; a = 1 - x[i]; b = x[i + 1] - x[i] * x[i]; s = s + a * a + 100 * b * b; end; s),
    "one" => x -> (x[1] - 0.3) * (x[1] - 0.3) * (x[1] - 0.3) * (x[1] - 0.3) + 1 / (2 + x[1] * x[1]),
    "big" => x -> 1e8 * x[1] * x[1] + x[1] * x[2] / 3 + 1e-6 * x[2] * x[2] * x[2] * x[2],
    "vec2" => x -> [x[1] * x[2], x[1] * x[1] / 3 - x[2], 1 / (1 + x[2] * x[2])],
)
bitsame(a, b) = length(a) == length(b) && all(((p, q),) -> p === q, zip(a, b))

@testset "j30 numDeriv::hessian / genD (Richardson)" begin
    @testset "1. numderiv_hessian is R's, bit for bit, with R's evaluation sequence" begin
        for (id, c) in ND_O["hessian"]
            pts = Vector{Vector{Float64}}()
            f = ND_FUN[c["f"]]
            g = x -> (push!(pts, copy(x)); f(x))
            H = NDM.numderiv_hessian(g, nd_v(c["x"]); method_args=nd_margs(c["margs"]))
            ok = bitsame(vec(H), nd_v(c["H"]))
            ok || println("  $id: H port ", vec(H), " R ", nd_v(c["H"]))
            @test ok
            rp = [nd_v(p) for p in c["points"]]
            @test length(pts) == length(rp) && all(bitsame(p, q) for (p, q) in zip(pts, rp))
        end
    end
    @testset "2. numderiv_genD (vector-valued and scalar functions)" begin
        for (id, c) in ND_O["genD"]
            G = NDM.numderiv_genD(ND_FUN[c["f"]], nd_v(c["x"]); method_args=nd_margs(c["margs"]))
            @test size(G.D) == (c["nrow"], c["ncol"])
            @test bitsame(vec(G.D), nd_v(c["D"]))
            @test bitsame(G.f0, nd_v(c["f0"]))
            @test G.d === nd_f(c["d"])
        end
    end
    @testset "3. errors with R's texts" begin
        E = ND_O["errors"]
        msg(f) = try f(); "" catch e; e isa ErrorException ? e.msg : sprint(showerror, e) end
        q = ND_FUN["quad2"]
        @test msg(() -> NDM.numderiv_hessian(q, [1.0, 2.0]; method_args=Dict("v" => 3))) == E["v3"]
        @test msg(() -> NDM.numderiv_hessian(q, [1.0, 2.0]; method="simple")) == E["simple"]
        @test msg(() -> NDM.numderiv_hessian(ND_FUN["vec2"], [1.0, 2.0])) == E["vector"]
        @test msg(() -> NDM.numderiv_hessian(q, [1.0, 2.0]; method_args=Dict("r" => 1))) == E["r1"]
        @test msg(() -> NDM.numderiv_genD(q, [1.0, 2.0]; method="simple")) == E["genD_simple"]
        @test_throws NDM.NotImplementedInPort NDM.numderiv_hessian(q, [1.0, 2.0]; method="complex")
    end
    @testset "4. the fits' own copies agree with R's numDeriv (bitwise) where their arguments reach" begin
        for (id, c) in ND_O["hessian"]
            m = nd_margs(c["margs"])
            haskey(m, "zero.tol") && continue                       # the older copies take no zero.tol
            f = ND_FUN[c["f"]]; x = nd_v(c["x"]); want = nd_v(c["H"])
            r = Int(floor(get(m, "r", 4.0))); d = get(m, "d", 0.1); e = get(m, "eps", 1e-4)
            @test bitsame(vec(NDM._numderiv_hessian(f, x; r=r, d=d, eps_=e, v=2)), want)
            @test bitsame(vec(NDM._glmm_numderiv_hessian(f, x; r=r, d=d, eps_=e, v=2.0)), want)
        end
    end
end

# ------------------------------------------------------------------------------------------------------------------
# 5. rma_glmm(model = "CM.EL") passes control$hessianCtrl to numDeriv::hessian as method.args (R: r = 16 unless given).
# R's own step-for-step path (dnchgcalc = "dnoncenhypergeom") with hessianCtrl = list(r = 4, zero.tol = 1): R uses
# zero.tol (steps of eps = 1e-4 added for |x| < 1), which the port read only for d / eps / r / v before the patch.
# Expected: R 5.3-4 (oracle_j30_nd/make_j30_glmm_hessctrl.R). rtol 1e-6 on se (the Hessian is taken with 4 Richardson
# steps, where rounding noise is small; R's own se changes by 2e-3 relative between zero.tol = 1 and the default).
const ND_G = JSON.parsefile(joinpath(@__DIR__, "oracle_j30_nd", "oracle-j30-glmm-hessctrl.json"))
const ND_PATCHED = isdefined(NDM, :_GLMM_HESS_METHOD_ARGS)
@testset "j30 rma_glmm CM.EL hessianCtrl as numDeriv method.args (patch applied: $ND_PATCHED)" begin
    bcg = load_dataset("dat.bcg")
    d = (tpos=Float64.(bcg.tpos), tneg=Float64.(bcg.tneg), cpos=Float64.(bcg.cpos), cneg=Float64.(bcg.cneg))
    for (id, c) in ND_G["cases"]
        ctl = (dnchgcalc="dnoncenhypergeom", hessianCtrl=Dict{String,Any}(String(k) => nd_f(v) for (k, v) in c["hessianCtrl"]))
        res = with_logger(NullLogger()) do
            rma_glmm(; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=d, measure="OR", model="CM.EL", method=c["method"], control=ctl)
        end
        se_r = nd_v(c["se"]); gapv = maximum(abs.(res.se .- se_r) ./ abs.(se_r))
        println("  $id: se port ", res.se, " R ", se_r, " rel gap ", gapv)
        if c["needs_patch"] && !ND_PATCHED
            @test_broken gapv <= 1e-6
        else
            @test gapv <= 1e-6
        end
    end
end

# ------------------------------------------------------------------------------------------------------------------
# 6. control$hessianCtrl as numDeriv's method.args in rma.uni (location-scale, log and identity link), rma.mv (cvvc) and
# selmodel (R: con$hessianCtrl, r = 8 / 8 / 6 unless given). Before this lane the port read no hessianCtrl in the
# log-link location-scale fit, only r in the identity-link fit and in rma.mv's vb Hessian, no hessianCtrl in rma.mv's cvvc,
# and r / d / eps / v (no zero.tol) in selmodel. Expected: R 5.3-4 (oracle_j30_nd/make_j30_hessctrl_others.R).
# rtol 1e-6 (kind B); the location-scale rows only where numDeriv's steps are wide (see below). The rma.mv cvvc value moves by only 3e-9 relative in R between these settings, so that row is a
# regression check, not a discriminating one.
const ND_H = JSON.parsefile(joinpath(@__DIR__, "oracle_j30_nd", "oracle-j30-hessctrl-others.json"))
@testset "j30 hessianCtrl in rma.uni (location-scale), rma.mv (cvvc) and selmodel" begin
    yi = nd_v(ND_H["yi"]); vi = nd_v(ND_H["vi"]); ablat = nd_v(ND_H["ablat"]); trial = Int.(ND_H["trial"])
    rg(a, b) = maximum(abs.(a .- b) ./ abs.(b))
    for (id, c) in ND_H["cases"]
        hc = c["hessianCtrl"] === nothing ? nothing : Dict{String,Any}(String(k) => nd_f(v) for (k, v) in c["hessianCtrl"])
        ctl = hc === nothing ? nothing : (hessianCtrl=hc,)
        q(f) = with_logger(f, NullLogger())
        ls1 = q(() -> rma_uni(yi, vi; scale="~ ablat", data=Dict(:ablat => ablat), control=ctl))
        g1 = rg(ls1.se_alpha, nd_v(c["ls_log_se_alpha"]))
        ls2 = q(() -> rma_uni(yi, vi; scale="~ ablat", data=Dict(:ablat => ablat), link="identity", control=ctl))
        g2 = rg(ls2.se_alpha, nd_v(c["ls_identity_se_alpha"]))
        mv = q(() -> rma_mv(yi, vi; random="~ 1 | trial", data=Dict(:trial => trial), cvvc=true, control=ctl))
        g3 = rg(vec(mv.vvc), nd_v(c["mv_vvc"]))
        sel = q(() -> selmodel(rma_uni(yi, vi; method="ML"); type="beta", control=ctl === nothing ? nothing : Dict("hessianCtrl" => hc)))
        g4 = rg(vcat(sel.se, sel.se_delta, sel.se_tau2), vcat(nd_v(c["sel_se"]), nd_v(c["sel_se_delta"]), nd_v(c["sel_se_tau2"])))
        println("  $id: rel gaps  ls(log) ", g1, "  ls(identity) ", g2, "  mv vvc ", g3, "  selmodel ", g4)
        if id == "r4_eps_zt"
            @test g1 <= 1e-6
            @test g2 <= 1e-6
        else
            # the location-scale fit has alpha[2] = -2.2e-4, so with d = 0.1 numDeriv's steps for it are 2e-5 / 2^(r-1)
            # and R's se.alpha is rounding noise: a 1e-12 relative jitter of yi and vi moves it by up to 8e-4 relative
            # (5 seeds), R's own value changes by 3e-5 between r = 4 and r = 8 and by 6 percent at r = 12
            # (planning/w5/jl-numderiv-13dec/ls-r-sens.log). Printed above, not asserted.
            @test isfinite(g1) && isfinite(g2)
        end
        @test g3 <= 1e-6
        @test g4 <= 1e-6
    end
end
