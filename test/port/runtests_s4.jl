# SPDX-License-Identifier: GPL-2.0-only
# Slice S4 (funnel, forest): compare the plot DATA returned by Metafor against the golden oracle generated from
# R metafor 5.3-4 (planning/p5/oracle-s4s7.json; generator make-s4s7.R beside it). No pixels are compared.
# Run: julia --project=. test/port/runtests_s4.jl   (from the repository root)
#
# Figures: CairoMakie is an optional dependency (not in test/port/Project.toml). If it is resolvable (e.g. via
# `METAFOR_FIGENV=/path/to/env-with-CairoMakie`) the BCG forest and funnel figures are drawn and saved as PNGs to
# $METAFOR_FIGDIR (default: the out-s4-jl directory beside the oracle); otherwise the figure tests are skipped.

using Test, Logging
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
haskey(ENV, "METAFOR_FIGENV") && push!(LOAD_PATH, ENV["METAFOR_FIGENV"])
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/p5/oracle-s4s7.json")
const FIGDIR = get(ENV, "METAFOR_FIGDIR", (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/p5/out-s4-jl"))
oracle = JSON.parsefile(ORACLE)
const YI = Float64.(oracle["yi"]); const VI = Float64.(oracle["vi"]); const ABLAT = Float64.(oracle["ablat"])
const TRIAL = Int.(oracle["trial"])
const CTL = (threshold=1e-12, maxiter=1000)
const RTOL = 1e-8
v(x) = Float64.(x isa AbstractVector ? x : [x])
close_(a, b; rtol=RTOL, atol=1e-10) = length(v(a)) == length(v(b)) && isapprox(v(a), v(b); rtol=rtol, atol=atol)

res = rma_uni(YI, VI; method="REML", control=CTL)                       # BCG intercept-only (default slab 1:13)
resm = rma_uni(YI, VI; mods=ABLAT, method="REML", control=CTL)
pd = oracle["plotdata"]

@testset "S4 funnel data" begin
    for (ya, key) in (("sei", "funnel.sei"), ("vi", "funnel.vi"), ("seinv", "funnel.seinv"))
        f = funnel(res; yaxis=ya, draw=false)
        @test close_(f.x, pd[key]["x"])
        @test close_(f.y, pd[key]["y"])
        @test f.slab == string.(pd[key]["slab"])
    end
    # R: yi are the observed outcomes for intercept-only models, residuals for models with moderators
    fm = funnel(resm; draw=false)
    rs = rstandard(resm)
    @test close_(fm.x, rs.resid) && close_(fm.y, rs.se)
    @test close_(funnel(resm; type=:rstudent, draw=false).x, rstudent(resm).resid)
    # default axis limits (R: xlim = widest CI at the bottom and all yi, +- 10 percent)
    f = funnel(res; draw=false)
    @test f.ylim == [maximum(sqrt.(VI)), 0.0]
    lo = min(res.beta[1] - 1.959963984540054 * maximum(sqrt.(VI)), minimum(YI)); hi = max(res.beta[1] + 1.959963984540054 * maximum(sqrt.(VI)), maximum(YI))
    @test close_(f.xlim, [lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo)])
    @test f.refline == res.beta[1]
    @test pd["funnel.args"]["ci.lb"] ≈ res.beta[1] - 1.96 * sqrt(VI[1])          # oracle sanity check
    @test_throws ErrorException funnel(res; yaxis="ni", draw=false)      # R: "No sample size information stored in model object."
end

@testset "S4 forest layout" begin
    keymap = Dict("xlim" => :xlim, "alim" => :alim, "at" => :at, "ylim" => :ylim, "rows" => :rows, "cex" => :cex,
                  "cex.lab" => :cex_lab, "cex.axis" => :cex_axis, "textpos" => :textpos, "areas" => :areas)
    for (key, mdl, kw) in (("forest", res, (;)), ("forest.obs", res, (order="obs",)), ("forest.mods", resm, (;)))
        @testset "$key" begin
            f = forest(mdl; slab=TRIAL, draw=false, kw...)
            o = pd[key]
            for (rk, jk) in keymap
                @test close_(getproperty(f, jk), o[rk])
            end
            @test (f.ilab_xpos === nothing || isempty(f.ilab_xpos)) && isempty(o["ilab.xpos"])
            @test (f.ilab_pos === nothing || isempty(f.ilab_pos)) && isempty(o["ilab.pos"])
            @test length(f.annotext) == (mdl.int_only ? 14 : 13)       # one row per study (+ summary row)
        end
    end
    @testset "annotations and labels" begin
        f = forest(res; slab=TRIAL, draw=false)
        # slab / annotext are in plotting order, aligned with `rows` (row 1 = last study), as R draws them
        @test f.slab == string.(reverse(TRIAL)) && f.rows == collect(1:13)
        # first study: yi [lb, ub] with 2 digits, right-justified in columns of equal width
        lb = YI[1] - 1.959963984540054 * sqrt(VI[1]); ub = YI[1] + 1.959963984540054 * sqrt(VI[1])
        fmt(z) = replace(string(round(z; digits=2)), r"^(-?\d+\.\d)$" => s"\g<1>0")
        @test strip(f.annotext[13]) == strip(string(lpad(fmt(YI[1]), 5), " [", lpad(fmt(lb), 5), ", ", lpad(fmt(ub), 5), "]"))
        @test occursin("[-1.07, -0.36]", f.annotext[14])                   # summary row (RE model): estimate [CI] of the pooled effect
        # default labels when slab is not specified: "Study i"
        @test forest(res; draw=false).slab[end] == "Study 1"
        # ilab columns: areas change (5 per column) and ilab_xpos is computed
        fi = forest(res; slab=TRIAL, ilab=hcat(string.(TRIAL), string.(TRIAL .* 2)), draw=false)
        @test length(fi.ilab_xpos) == 2 && fi.areas[1] > 0.25 - 1e-12
        @test close_(sum(fi.areas), 1.0)
        # transformations: exp() on the axis labels, olim
        ft = forest(res; slab=TRIAL, atransf=exp, draw=false)
        @test close_(ft.at, pd["forest"]["at"])
        @test_throws ArgumentError forest(res; transf=exp, atransf=exp, draw=false)
    end
    @testset "R's pretty() / axTicks()" begin
        # expected values produced by R 4.x: pretty(c(-1.8, 1), n = 4) etc. and axTicks(1) after plot(NA, NA, xlim = ...)
        P = Metafor._r_pretty
        @test P(-1.8, 1.0; n=4) == [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0]
        @test P(0.0, 1.0; n=4) ≈ [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
        @test P(-3.2, 5.5; n=4) == [-4.0, -2.0, 0.0, 2.0, 4.0, 6.0]
        @test P(-1.83, 1.1; n=4) == [-2.0, -1.0, 0.0, 1.0, 2.0]
        @test P(0.0, 0.9; n=3) == [0.0, 0.5, 1.0]
        axt(xl) = (r = xl[2] - xl[1]; Metafor._axticks(xl[1] - 0.04r, xl[2] + 0.04r))
        @test axt([-1, 1]) ≈ [-1.0, -0.5, 0.0, 0.5, 1.0]
        @test axt([-1.97, 0.93]) ≈ [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0]
        @test axt([0.1, 3.3]) ≈ [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
        @test axt([-0.3, 0.7]) ≈ [-0.2, 0.0, 0.2, 0.4, 0.6]
        @test axt([-5.1, 5.1]) ≈ [-4.0, -2.0, 0.0, 2.0, 4.0]
    end
end

@testset "S4 figures (CairoMakie, optional)" begin
    if Base.identify_package("CairoMakie") === nothing
        @info "CairoMakie not resolvable: skipping the figure tests (set METAFOR_FIGENV)"
    else
        mkpath(FIGDIR)
        f1 = forest(res; slab=TRIAL, file=joinpath(FIGDIR, "bcg_forest.png"))
        f2 = forest(resm; slab=TRIAL, file=joinpath(FIGDIR, "bcg_forest_mods.png"), xlab="Log Risk Ratio")
        g1 = funnel(res; file=joinpath(FIGDIR, "bcg_funnel.png"), level=[90, 95, 99], shade=nothing, label="out", slab=string.(TRIAL))
        g2 = funnel(res; yaxis="seinv", file=joinpath(FIGDIR, "bcg_funnel_seinv.png"))
        f3 = forest(res; slab=TRIAL, atransf=exp, addpred=true, showweights=true, file=joinpath(FIGDIR, "bcg_forest_exp.png"))
        for f in (f1, f2, g1, g2, f3)
            @test f.fig !== nothing
        end
        @test all(isfile, joinpath.(FIGDIR, ["bcg_forest.png", "bcg_forest_mods.png", "bcg_funnel.png", "bcg_funnel_seinv.png", "bcg_forest_exp.png"]))
        @test all(filesize(joinpath(FIGDIR, n)) > 5_000 for n in ["bcg_forest.png", "bcg_funnel.png"])
    end
end
