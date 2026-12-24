# SPDX-License-Identifier: GPL-2.0-only
# User path of the plot functions: plot(), forest(), funnel(), qqnorm() and friends called by R's names on fits and on
# the results of cumul(), influence(), trimfill(), profile(), permutest(), gosh(). Checks that every name is exported,
# that each call runs, that the recorded graphics calls have R's shape, and (when CairoMakie can be loaded through
# METAFOR_FIGENV) that the figure is written as a PNG.
# Run: julia --project=. test/port/runtests_plots_user_path.jl   (from the Julia worktree root)

using Test, Logging
haskey(ENV, "METAFOR_FIGENV") && push!(LOAD_PATH, ENV["METAFOR_FIGENV"])
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

d = load_dataset("dat.bcg")
slab = ["T$i" for i in 1:13]
dat = escalc("RR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg)
res = rma(dat.yi, dat.vi; method="REML", slab=slab, measure="RR")
resm = rma(dat.yi, dat.vi; mods=reshape(Float64.(d.ablat), :, 1), method="REML", slab=slab, measure="RR")
resmh = rma_mh(; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg, measure="RR", slab=slab)
resmv = rma_mv(dat.yi, dat.vi; random=nothing)
quiet(f) = with_logger(NullLogger()) do; f(); end
calls(r) = [c.fn for c in r.trace]
const HAVE_MAKIE = Metafor._load_makie() !== nothing
outdir = mktempdir()

@testset "plot family is exported" begin
    for nm in (:plot, :forest, :funnel, :radial, :labbe, :baujat, :llplot, :qqnorm, :regplot, :gosh, :plot_rma, :plot_infl,
               :plot_gosh, :plot_cumul, :plot_profile, :plot_permutest, :plot_vif, :addpoly, :points_regplot,
               :forest_trace, :funnel_trace, :forest_cumul_trace)
        @test nm in names(Metafor)
    end
end

@testset "plot(fit) draws by default" begin
    r = quiet(() -> plot(res; file=joinpath(outdir, "plot_rma.png")))
    @test count(==("plot"), calls(r)) >= 4                      # forest, funnel, radial, residuals
    HAVE_MAKIE && @test isfile(joinpath(outdir, "plot_rma.png"))
    @test quiet(() -> plot(resmh; draw=false)) isa NamedTuple
    @test_throws ArgumentError plot(resmv)                      # R: no plot method for rma.mv
    @test_throws ArgumentError plot(rma_glmm(; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg, measure="OR", model="UM.FS"))
end

@testset "plot() on result objects" begin
    @test quiet(() -> plot(cumul(res); draw=false)).estim isa Vector
    @test quiet(() -> plot(MP.InfluenceFamily.influence(res); draw=false)).mfrow == (4, 2)
    @test quiet(() -> plot(gosh(res); draw=false)).trace isa Vector
    @test quiet(() -> plot(permutest(resm); draw=false)) !== nothing
    @test_throws ArgumentError plot(Dict{String,Any}("a" => 1))
end

@testset "forest() and funnel() by R's names" begin
    @test length(quiet(() -> forest(res; draw=false)).rows) == 13
    r = quiet(() -> forest(resmh; draw=false))
    @test :xlim in keys(r) && :trace in keys(r)
    @test quiet(() -> forest(cumul(res); draw=false)).trace isa Vector
    @test quiet(() -> forest(dat.yi, dat.vi; slab=slab, draw=false)).trace isa Vector
    @test quiet(() -> forest(dat; draw=false)).trace isa Vector
    @test_throws ErrorException forest(dat.yi)
    @test quiet(() -> funnel(resmh; draw=false)).trace isa Vector
    @test quiet(() -> funnel(dat.yi, dat.vi; draw=false)).trace isa Vector
    @test quiet(() -> funnel(dat; draw=false)).trace isa Vector
    @test quiet(() -> funnel(resmv; draw=false)).trace isa Vector
    tf = trimfill(res)
    ft = quiet(() -> funnel(tf; draw=false))
    @test length(ft.x) == tf["k.all"]
    pts = [c for c in ft.trace if c.fn == "points"]
    @test any(c -> any(==(21), c.args["pch"]), pts)             # filled-in studies are open circles
    f1 = joinpath(outdir, "forest.png"); f2 = joinpath(outdir, "funnel.png")
    quiet(() -> forest(res; file=f1)); quiet(() -> funnel(res; file=f2))
    HAVE_MAKIE && @test isfile(f1) && isfile(f2)
end

@testset "qqnorm() draws R's default envelope" begin
    r = quiet(() -> qqnorm(res; draw=false, seed=1))
    fn = calls(r)
    @test "polygon" in fn && count(==("lines"), fn) == 2          # envelope polygon and its two lines
    @test findfirst(==("polygon"), fn) < findfirst(==("abline"), fn)   # R draws the envelope before the reference line
    poly = first(c for c in r.trace if c.fn == "polygon")
    @test length(poly.args["x"]) == 2 * 13
    r2 = quiet(() -> qqnorm(res; draw=false, seed=1))
    @test r2.trace[findfirst(c -> c.fn == "polygon", r2.trace)].args["y"] == poly.args["y"]    # same seed, same envelope
    ne = quiet(() -> qqnorm(res; envelope=false, draw=false))
    @test !("polygon" in calls(ne))
    @test r.x == ne.x && r.y == ne.y
    # about 95% of normal residuals lie inside the envelope: the lower line is below, the upper above the reference line
    ln = [c.args for c in r.trace if c.fn == "lines"]
    @test all(ln[1]["y"] .<= ln[2]["y"])                        # lower line below upper line
end

@testset "R layout choices of the renderer" begin
    HAVE_MAKIE || return
    # several panels without layout(): the canvas grows (R's text shrinks with par(mfrow))
    fig = quiet(() -> plot(res; draw=true)).fig
    @test size(fig.scene)[1] >= 900
    # a left-over ', ...' of the recorded expression() call is not drawn in labels
    @test !occursin("...", string(Metafor._plot_label(Metafor._load_makie(), "expression(x[i] == 1/sqrt(v[i]), ...)")))
end
