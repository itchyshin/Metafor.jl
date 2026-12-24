# SPDX-License-Identifier: GPL-2.0-only
# User-path checks for the remaining generic-by-class smoke-matrix rows: forest()/funnel()/addpoly() on vectors with `vi`
# given by name, gosh() with random subsets (R's generator, so `seed` gives R's subsets), labbe() on an rma.mh fit
# without passing the tables again, plot() of a vif(sim=) result and points() of a regplot() result.
# R values come from metafor 5.3-4 in oracle_smoke_rows/smoke_rows.json (generator make_smoke_rows.R; simulated data).
# Run: julia --project=. test/port/runtests_smoke_rows.jl   (from the repository root; JSON is found through test/port)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_smoke_rows", "smoke_rows.json"))

const YI = [-0.42, 0.11, -0.65, 0.30, -0.21, -0.80, 0.05, -0.33, -0.12, -0.55, 0.22, -0.47, -0.05, -0.71, 0.14, -0.28, -0.39, 0.02, -0.60, -0.18]
const VI = [0.040, 0.025, 0.090, 0.060, 0.030, 0.110, 0.020, 0.050, 0.035, 0.080, 0.045, 0.070, 0.028, 0.100, 0.033, 0.055, 0.065, 0.024, 0.085, 0.042]
const XM = [1.2, 0.4, 2.1, 0.0, 1.0, 2.6, 0.3, 1.5, 0.9, 2.2, 0.1, 1.8, 0.7, 2.4, 0.2, 1.3, 1.6, 0.5, 2.0, 1.1]
const ZM = Float64[0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0, 0]
const AI = [12, 8, 15, 20, 5, 9, 14, 11, 7, 18] .* 1.0; const BI = [38, 42, 35, 30, 45, 41, 36, 39, 43, 32] .* 1.0
const CI = [18, 12, 20, 22, 9, 15, 16, 17, 10, 24] .* 1.0; const DI = [32, 38, 30, 28, 41, 35, 34, 33, 40, 26] .* 1.0
const DAT = (yi=YI, vi=VI, xm=XM, zm=ZM)

quiet(f) = with_logger(f, NullLogger())
num(v) = Float64[x === nothing ? NaN : float(x) for x in v]
close_na(a, b; atol=1e-8) = length(a) == length(b) && all(isnan(x) ? isnan(y) : isapprox(x, y; atol=atol, rtol=1e-8) for (x, y) in zip(a, b))
inclmat(v) = reduce(vcat, [permutedims(Bool.(r .== 1)) for r in v])
calls(t) = [(c.fn, c.args, c.usr) for c in t]
sametrace(a, b) = isequal(calls(a), calls(b))
# R's subsets for a seed depend on dbinom() bits, which follow the platform's C maths library; the oracle was made by R
# on macOS arm64, so the exact comparison runs there. It also runs on x86-64 Linux when R on that platform draws the
# same subsets for the four seeds used here (oracle_jlgap3_plot/platform-*.json, made with base R by make_platform.R:
# it does, although it draws other subsets for two seeds of runtests_jlgap3_plot.jl). On any other platform the size and
# shape of the result are checked.
const GOSH_KEYS = ("gosh_reml", "gosh_dl", "gosh_mods", "gosh_mh")
platform_subsets(tag) = (p = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap3_plot", "platform-" * tag * ".json"))["gosh"]; [p[k]["incl"] for k in GOSH_KEYS])
const EXACT_PLATFORM = (Sys.isapple() && Sys.ARCH === :aarch64) ||
                       (Sys.islinux() && Sys.ARCH === :x86_64 && platform_subsets("linux_x86_64") == platform_subsets("darwin_aarch64"))

function check_gosh(g, key)
    o = O[key]
    @test size(g.incl) == size(inclmat(o["incl"]))
    @test all(sum(g.incl; dims=2) .>= 1) && issorted(g.res.k)
    EXACT_PLATFORM || return
    @test g.incl == inclmat(o["incl"])
    for c in ("k", "QE", "I2", "H2", "tau2", "tau")
        @test close_na(g.res[Symbol(c)], num(o["res"][c]); atol=1e-6)
    end
    est = [c for c in keys(o["res"]) if !(c in ("k", "QE", "I2", "H2", "tau2", "tau"))]
    for c in est
        @test close_na(g.res[Symbol(c)], num(o["res"][c]); atol=1e-6)
    end
    @test g.fit == Bool.(o["fit"])
end

const U = quiet(() -> rma(YI, VI))
const UDL = quiet(() -> rma(YI, VI; method="DL"))
const M = quiet(() -> rma(YI, VI; mods="~ xm + zm", data=DAT))
const MH = quiet(() -> rma_mh(; ai=AI, bi=BI, ci=CI, di=DI))

@testset "remaining smoke-matrix rows (R 5.3-4)" begin
    @testset "forest/funnel/addpoly default with vi by name" begin
        f1 = forest(YI, VI; draw=false); f2 = forest(YI; vi=VI, draw=false)
        @test sametrace(f1.trace, f2.trace)
        @test_throws ErrorException forest(YI; draw=false)
        g1 = funnel(YI, VI; draw=false); g2 = funnel(YI; vi=VI, draw=false)
        @test sametrace(g1.trace, g2.trace)
        @test_throws ErrorException funnel(YI; draw=false)
        @test addpoly(-0.3; vi=0.01) !== nothing
    end
    @testset "gosh with random subsets (seed gives R's subsets)" begin
        db = Metafor._tr_dbinom
        @test db(9, 20, 0.5) != db(11, 20, 0.5) || !EXACT_PLATFORM   # R's values are not symmetric in the last bit
        @test isapprox(sum(db(j, 20, 0.5) for j in 0:20), 1.0; atol=1e-14)
        check_gosh(quiet(() -> gosh(U; subsets=50, seed=1, progbar=false)), "gosh_reml")
        check_gosh(quiet(() -> gosh(UDL; subsets=200, seed=7, progbar=false)), "gosh_dl")
        check_gosh(quiet(() -> gosh(M; subsets=30, seed=3, progbar=false)), "gosh_mods")
        check_gosh(quiet(() -> gosh(MH; subsets=40, seed=2, progbar=false)), "gosh_mh")
        g = quiet(() -> gosh(U; subsets=50, progbar=false))          # unseeded: random, still 50 subsets of size >= 1
        @test size(g.incl) == (50, 20) && all(sum(g.incl; dims=2) .>= 1)
        @test plot(quiet(() -> gosh(U; subsets=50, seed=1, progbar=false)); draw=false) !== nothing
    end
    @testset "labbe on rma.mh reads the tables from the fit" begin
        lb = labbe(MH; draw=false)
        o = O["labbe_mh"]
        for c in ("x", "y", "cex")
            @test close_na(lb[Symbol(c)], num(o[c]))
        end
        @test lb.ids == Int.(o["ids"])
        @test sametrace(labbe(MH; tables=(ai=AI, bi=BI, ci=CI, di=DI), draw=false).trace, lb.trace)
    end
    @testset "plot of vif(sim=)" begin
        v = vif(M; sim=20, seed=1)
        for j in 1:2
            @test close_na(v["sim"][:, j], num(O["vif_sim"][j]))
        end
        p = plot(v; draw=false)
        hs = [c for c in p.trace if c.fn == "hist" && get(c.args, "plot", true) !== false]
        @test length(hs) == 2
        for j in 1:2
            h = Metafor.r_hist(hs[j].args["x"]; breaks=Metafor._tr_breaks_value(hs[j].args["x"], "Scott"))
            @test h.breaks ≈ num(O["vif_hist"][j]["breaks"])
            @test h.counts == Int.(O["vif_hist"][j]["counts"])
        end
        @test_throws ArgumentError plot(vif(M); draw=false)       # R: only with sim=TRUE
    end
    @testset "points on a regplot result" begin
        rp = quiet(() -> regplot(M; mod="xm", draw=false))
        pt = points(rp)
        @test sametrace(pt.trace, points_regplot(rp).trace)
        @test pt.trace[1].fn == "points"
        @test pt.trace[1].args["x"] == rp.xi[rp.order]
    end
end
