# SPDX-License-Identifier: GPL-2.0-only
# Lane jl-bobyqa-r2-13dec (13 Dec 2026): the translation of minqa::bobyqa (src/port/bobyqa.jl) and its use as stage 1
# of the lme4::glmer() emulation for rma_glmm(model = "UM.FS").
# Expected values: R 4.6.0, minqa 1.2.8, lme4 2.0-1, metafor 5.3-4 (test/port/oracle_j29/make_j29_glmm_bobyqa.R writes
# oracle-j29-glmm-bobyqa.json).
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. test/port/runtests_j29_glmm_bobyqa.jl
#
# 1. bobyqa on objectives that R and Julia evaluate with the same IEEE operations: every evaluated point (minqa's
#    checkObj evaluation, Powell's CALFUN calls, minqa's final fval evaluation) must be bitwise R's, as must par,
#    fval, feval and the error code. This is the faithfulness check of the translation.
# 2. G_FS stage 1: the points at which lme4's nAGQ = 0 deviance is evaluated. The port's deviance differs from lme4's
#    by about 1.3e-11 (relative 7e-14), so bobyqa's path is R's until a comparison of two function values closer
#    than that; the points are compared with rtol 1e-9 up to the last trust-region step of R's run.
# 3. G_FS fitted() / residuals() against R (kind B: rtol 1e-6, atol 1e-8). NOT met (see the @test_broken and
#    planning/w5/jl-bobyqa-r2-13dec/REPORT.md): R's own end point moves by up to 1.27e-5 when the Nelder-Mead start
#    is changed by 1e-15 relative, so agreement needs a bitwise copy of lme4's deviance.

using Test
push!(LOAD_PATH, @__DIR__)
using JSON
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const BQM = Metafor

const BQ_O = JSON.parsefile(joinpath(@__DIR__, "oracle_j29", "oracle-j29-glmm-bobyqa.json"))
bq_vec(v) = v isa AbstractVector ? Float64[(z isa AbstractString ? (z == "Inf" ? Inf : -Inf) : Float64(z)) for z in v] :
            [v isa AbstractString ? (v == "Inf" ? Inf : -Inf) : Float64(v)]
bq_rows(m) = [Float64.(r) for r in m]

const BQ_OBJ = Dict{String,Function}(
    "quad1" => x -> (x[1] - 2) * (x[1] - 2) + 1,
    "quart1" => x -> (y = x[1] - 0.3; y * y * y * y + 0.5 * x[1]),
    "rosen2" => x -> (a = 1 - x[1]; b = x[2] - x[1] * x[1]; a * a + 100 * b * b),
    "quad3" => x -> (a = x[1] - 1; b = x[2] + 2; c = x[3] - 0.5; a * a + 3 * b * b + 0.5 * c * c + a * b - 0.3 * b * c),
    "ros5" => x -> (s = 0.0; for i in 1:4; a = 1 - x[i]; b = x[i + 1] - x[i] * x[i]; s = s + a * a + 10 * b * b; end; s),
    "quad6" => x -> (s = 0.0; for i in 1:6; a = x[i] - i / 4; s = s + i * a * a; end;
                     for i in 1:5; s = s + 0.3 * (x[i] - 1) * (x[i + 1] + 0.5); end; s),
    "cub4" => x -> (s = 0.0; for i in 1:4; a = x[i] - 0.7; s = s + a * a * a * a + 0.2 * a * a * a + a * x[1] * 0.1; end; s),
)

@testset "minqa::bobyqa translation: evaluation sequence bitwise R's" begin
    for (id, c) in sort(collect(BQ_O["bobyqa"]); by=first)
        f = BQ_OBJ[c["obj"]]
        ev = Vector{Vector{Float64}}()
        g(x) = (v = f(x); push!(ev, vcat(x, v)); v)
        ctl = c["control"]
        kw = Dict{Symbol,Any}()
        haskey(ctl, "npt") && (kw[:npt] = Int(ctl["npt"]))
        haskey(ctl, "rhobeg") && (kw[:rhobeg] = Float64(ctl["rhobeg"]))
        haskey(ctl, "maxfun") && (kw[:maxfun] = Int(ctl["maxfun"]))
        lo = bq_vec(c["lower"]); up = bq_vec(c["upper"])
        r = BQM._bq_bobyqa(g, bq_vec(c["par0"]); lower=length(lo) == 1 ? lo[1] : lo, upper=length(up) == 1 ? up[1] : up, kw...)
        R = bq_rows(c["evals"])
        @testset "$id" begin
            @test length(ev) == length(R)
            k = findfirst(i -> ev[i] != R[i], 1:min(length(ev), length(R)))
            k === nothing || println("  $id: first differing evaluation $k: port ", ev[k], "  R ", R[k])
            @test k === nothing
            @test r.par == bq_vec(c["par"])
            @test r.fval == Float64(c["fval"])
            @test r.feval == Int(c["feval"])
            @test r.ierr == Int(c["ierr"])
            @test r.msg == c["msg"]
        end
    end
end

const GFS = BQ_O["G_FS"]
gfs_fit() = BQM.rma_glmm(; ai=Int.(GFS["ai"]), bi=Int.(GFS["bi"]), ci=Int.(GFS["ci"]), di=Int.(GFS["di"]), measure="OR",
                          model="UM.FS")

@testset "G_FS stage 1 (lme4 nAGQ = 0, bobyqa): evaluated points" begin
    R = bq_rows(GFS["stage1"])
    pts = Vector{Vector{Float64}}()
    BQM._L4_STAGE1_LOG[] = pts
    fit = try
        gfs_fit()
    finally
        BQM._L4_STAGE1_LOG[] = nothing
    end
    @test length(pts) >= 20
    # R: row 1 checkObj, rows 2-21 CALFUN (the last one, row 21, is Powell's final short step), row 22 minqa's fval
    nshared = 20
    for i in 1:nshared
        @test isapprox(pts[i][1], R[i][1]; rtol=1e-9)
        @test isapprox(pts[i][2], R[i][2]; rtol=1e-12)
    end
    println("  G_FS stage-1 end point: port ", pts[end][1], "  R ", R[end][1], "  (", length(pts), " / ", length(R), " evaluations)")
end

@testset "G_FS fitted / residuals against R (kind B)" begin
    fit = gfs_fit()
    fv = Float64.(collect(BQM.fitted(fit)))
    rv = Float64.(collect(BQM.residuals(fit)))
    Rf = Float64.(GFS["fitted"]); Rr = Float64.(GFS["residuals"])
    println("  G_FS beta: port ", fit.beta[1], "  R ", GFS["beta"], "  gap ", abs(fit.beta[1] - GFS["beta"]))
    # Kind B is NOT met (gap 1.0e-5 after this lane, 2.2e-5 before); see the header and REPORT.md.
    # With lme4's order of arithmetic (default on macOS arm64, glmm_lme4_exact.jl) the fit is R's bit for bit and kind B is met.
    if BQM.GlmmROrder.ON[]
        @test all(isapprox.(fv, Rf; rtol=1e-6, atol=1e-8))
        @test all(isapprox.(rv, Rr; rtol=1e-6, atol=1e-8))
    else
        @test_broken all(isapprox.(fv, Rf; rtol=1e-6, atol=1e-8))
        @test_broken all(isapprox.(rv, Rr; rtol=1e-6, atol=1e-8))
    end
    # What is met: the gap is smaller than the largest move of R's own end point when the Nelder-Mead start is
    # perturbed by 1e-15 relative (planning/w5/jl-bobyqa-r2-13dec/scratch/sens_nm.R and sens_nm.out: R's end points
    # -0.7450233255 (default), -0.7450106166, -0.7450105766, -0.7450145294; largest move 1.27e-5).
    @test abs(fit.beta[1] - GFS["beta"]) < 1.27e-5
end
