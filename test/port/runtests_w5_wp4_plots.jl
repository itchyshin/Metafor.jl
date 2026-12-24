# SPDX-License-Identifier: GPL-2.0-only
# PARITY-PLAN.md WP4 (4 December 2026): the plot differences from R that the coverage tests had recorded as @test_broken
# (forest: refline = NA, NA study label, predstyle = "dist" with predtail, clim; funnel: type and legend position; labbe:
# legend), now fixed in src and tested as ordinary @test. Every expected value is real R output: metafor 5.3-4 (R 4.6.0,
# arm64), recorded by oracle_w5_wp4/make-jl-plots-wp4.R with the trace recorder oracle_w5_wp4/trace-lib.R (every graphics
# primitive R's own plot function calls, with its arguments, plus the returned list). Comparison rule: cov_trace_common.jl
# (rtol 1e-10 for closed-form fits, 1e-8 for REML fits, absolute floor 1e-12; text, colours, NA positions, lengths exact).
# R's NA is NaN (numbers) or missing (labels) on the Julia side.
# Run: julia --project=<environment with DataFrames, Distributions, JSON> test/port/runtests_w5_wp4_plots.jl   (worktree root)
using Test, Logging, Printf
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const OUTDIR = get(ENV, "PLOTS_OUT", mktempdir())
include(joinpath(@__DIR__, "cov_trace_common.jl"))
oracle = JSON.parse(read(`gunzip -c $(joinpath(@__DIR__, "oracle_w5_wp4", "oracle-jl-plots-wp4.json.gz"))`, String))
# R records the two non-drawing qqnorm(plot.it = FALSE) calls that qqnorm.rma.uni() makes for the envelope; they draw nothing
for (_, c) in oracle["cases"]
    haskey(c, "trace") && (c["trace"] = [t for t in c["trace"] if !(t["fn"] == "qqnorm" && get(t["args"], "plot.it", true) == false)])
end
const B = oracle["data"]["bcg"]
f64(v) = Float64.(v)
const YI = f64(B["yi"]); const VI = f64(B["vi"]); const ABLAT = f64(B["ablat"]); const SLAB = String.(B["slab"])
const TABS = (ai=f64(B["ai"]), bi=f64(B["bi"]), ci=f64(B["ci"]), di=f64(B["di"]))
quiet(f) = with_logger(f, NullLogger())
uD = quiet(() -> MP.rma_uni(YI, VI; method="DL", slab=SLAB, measure="RR"))
uR = quiet(() -> MP.rma_uni(YI, VI; method="REML", slab=SLAB, control=(threshold=1e-12, maxiter=1000), measure="RR"))
uM = quiet(() -> MP.rma_uni(YI, VI; method="DL", slab=SLAB, measure="RR", mods="~ablat", data=(ablat=ABLAT,)))
cRR = uD
const R10 = 1e-10; const R8 = 1e-8
F(x; kw...) = MP.forest_trace(x; kw...)
FD(yi; kw...) = MP.forest_default_trace(yi; kw...)
CF(x; kw...) = MP.forest_cumul_trace(MP.cumul_plot_data(x); kw...)
G(x; kw...) = MP.funnel_trace(x; kw...)
LB(x; kw...) = MP.labbe(x; tables=TABS, draw=false, kw...)
RG(x; kw...) = MP.regplot(x; draw=false, kw...)
QQ(x; kw...) = MP.qqnorm(x; draw=false, kw...)
SNA = vcat([missing], ["S $i" for i in 2:13]); YI3NA = copy(YI); YI3NA[3] = NaN

CASES = Pair{String,Tuple{Function,Float64}}[
    # R: forest(uD, refline = NA) etc.: is.numeric(NA) is FALSE, so no reference line is drawn
    "wp4.forest.refline.NA" => (() -> F(uD; refline=NaN), R10),
    "wp4.forest.default.refline.NA" => (() -> FD(YI; vi=VI, slab=SLAB, refline=NaN), R10),
    "wp4.cumf.refline.NA" => (() -> CF(uD; refline=NaN), R10),
    # R: slab = c(NA, paste("S", 2:13)): the NA label is drawn as "NA"
    "wp4.forest.slab.NA" => (() -> F(uD; slab=SNA), R10),
    "wp4.forest.default.slab.NA" => (() -> FD(YI; vi=VI, slab=SNA), R10),
    "wp4.funnel.slab.NA" => (() -> G(uD; slab=SNA, label="all"), R10),
    "wp4.funnel.default.slab.NA" => (() -> MP.funnel_default_trace(YI; vi=VI, slab=SNA, label="all"), R10),
    "wp4.regplot.slab.NA" => (() -> RG(uM; mod="ablat", slab=SNA, label="all"), R10),
    # R: forest.default(replace(yi, 3, NA), vi): the row is dropped (the port already did this; the old @test_broken case
    # def.NA.yi of runtests_cov_forest.jl passed two NAs, at 2 and 9, where R's call had one, at 3)
    "wp4.forest.default.NA.yi" => (() -> FD(YI3NA; vi=VI, slab=SLAB), R10),
    # R: predstyle = "dist" with predtail; "upper" / "lower" are not numbers, R's NA_real_ gives two all-NA tail polygons
    "wp4.forest.dist.tail.upper" => (() -> F(uR; addpred=true, predstyle="dist", predtail="upper"), R8),
    "wp4.forest.dist.tail.lower" => (() -> F(uR; addpred=true, predstyle="dist", predtail="lower"), R8),
    "wp4.forest.dist.tail.lt0" => (() -> F(uR; addpred=true, predstyle="dist", predtail="<0"), R8),
    "wp4.forest.dist.tail.gt" => (() -> F(uR; addpred=true, predstyle="dist", predtail=">-0.5"), R8),
    "wp4.forest.dist.tail.num" => (() -> F(uR; addpred=true, predstyle="dist", predtail=-1), R8),
    "wp4.forest.dist.tail.transf" => (() -> F(uR; addpred=true, predstyle="dist", predtail="upper", transf=exp), R8),
    # R: clim is the older name of olim and replaces it when both are given
    "wp4.forest.clim" => (() -> F(uD; clim=[-2, 1]), R10),
    "wp4.forest.clim.olim" => (() -> F(uD; clim=[-2, 1], olim=[-1, 0]), R10),
    "wp4.forest.default.clim" => (() -> FD(YI; vi=VI, slab=SLAB, clim=[-2, 1]), R10),
    "wp4.cumf.clim" => (() -> CF(uD; clim=[-1.2, -0.4]), R10),
    "wp4.forest.err.clim.len" => (() -> F(uD; clim=[1, 2, 3]), R10),
    "wp4.forest.err.clim.na" => (() -> F(uD; clim=[NaN, 1]), R10),
    # R: forest(cumul(uD), olim = c(1, 2, 3)) and olim = c(NA, 1) stop as forest.rma does
    "wp4.cumf.err.olim.len" => (() -> CF(uD; olim=[1, 2, 3]), R10),
    "wp4.cumf.err.olim.na" => (() -> CF(uD; olim=[NaN, 1]), R10),
    # R: funnel(type = "oops") and legend = "oops" stop (match.arg); a unique partial position ("topl") is accepted
    "wp4.funnel.err.type" => (() -> G(uM; type=:oops), R10),
    "wp4.funnel.err.legend" => (() -> G(uD; legend="oops"), R10),
    "wp4.funnel.legend.partial" => (() -> G(uD; legend="topl"), R10),
    "wp4.funnel.legend.top" => (() -> G(uD; legend="top"), R10),
    "wp4.labbe.pi.legend" => (() -> LB(cRR; pi=true, ci=true, legend=true), R10),
    "wp4.labbe.legend.partial" => (() -> LB(cRR; legend="bottomr"), R10),
    "wp4.labbe.err.legend" => (() -> LB(cRR; legend="oops"), R10),
    "wp4.regplot.err.legend" => (() -> RG(uM; mod="ablat", legend="oops"), R10),
    # R: qqnorm(uD, label = "out", seed = 1234) etc.: with the same seed the simulated envelope is R's
    "wp4.qqnorm.labelout.seed" => (() -> QQ(uD; label="out", seed=1234), R10),
    "wp4.qqnorm.envelope.seed" => (() -> QQ(uD; seed=42), R10),
    "wp4.qqnorm.envelope.mods.seed" => (() -> QQ(uM; seed=7, bonferroni=true, reps=500), R10),
]
@assert Set(first.(CASES)) == Set(keys(oracle["cases"]))
run_cases("w5 wp4 plots (R traces)", oracle, CASES, Set{String}(); only=Regex(get(ENV, "PLOTS_ONLY", ".")))

errtext(f) = try
    quiet(f); ""
catch e
    replace(e isa Union{ErrorException,ArgumentError} ? e.msg : sprint(showerror, e), r"\s+" => " ")
end

@testset "w5 wp4 plots: R's error texts" begin
    for (name, (thunk, _)) in CASES
        rc = oracle["cases"][name]
        haskey(rc, "error") || continue
        @test errtext(thunk) == replace(rc["error"], r"\s+" => " ")
    end
end

@testset "w5 wp4 plots: public entry points" begin
    # the user-facing functions reach the same checks as the trace functions
    @test errtext(() -> MP.funnel(uM; type=:oops, draw=false)) == "'arg' should be one of “rstandard”, “rstudent”"
    @test errtext(() -> MP.funnel(uD; legend="oops", draw=false)) == replace(oracle["cases"]["wp4.funnel.err.legend"]["error"], r"\s+" => " ")
    a = quiet(() -> MP.forest(uD; clim=[-2, 1], draw=false)); b = quiet(() -> MP.forest(uD; olim=[-2, 1], draw=false))
    @test isequal([c.args for c in a.trace], [c.args for c in b.trace])
    # legend!(): exact and uniquely partial positions pass, an ambiguous or empty one stops as in R's match.arg()
    r = MP.Recorder()
    @test (MP.legend!(r; x="top", legend=["a"]); MP.legend!(r; x="cen", legend=["a"]); MP.legend!(r; x=0.5, y=0.5, legend=["a"]); length(r.calls) == 3)
    @test r.calls[2].args["x"] == "cen"          # recorded as given, as R's legend() receives it
    @test_throws ArgumentError MP.legend!(r; x="to", legend=["a"])      # "top", "topleft", "topright": R: 'arg' should be one of ...
    @test_throws ArgumentError MP.legend!(r; x="", legend=["a"])
    @test_throws ArgumentError MP.legend!(r; x="bottom ", legend=["a"])
end

@testset "w5 wp4 plots: R fault not copied (labbe, lty of length 3)" begin
    # R: labbe(cRR, pi = TRUE, ci = TRUE, legend = TRUE, lty = c("solid", "dashed", "dotted")) hands legend() five entries; the
    # fifth is NA in legend, pch, lty and pt.bg (sel <- c(lty != "blank" & lty != 0, ci, pi) has length 5 for an lty of length 3,
    # and indexes vectors of length 4). The port draws the four real entries, equal to R's first four.
    rl = [t for t in oracle["rfault"]["labbe.lty3.legend"]["trace"] if t["fn"] == "legend"][1]["args"]
    @test length(rl["legend"]) == 5 && rl["legend"][5] == "NA" && rl["lty"][5] == "NA"
    p = quiet(() -> LB(cRR; pi=true, ci=true, legend=true, lty=["solid", "dashed", "dotted"]))
    pl = [c for c in p.trace if c.fn == "legend"][1].args
    @test pl["legend"] == String.(rl["legend"][1:4])
    @test pl["lty"] == rl["lty"][1:4]
    @test pl["pt.bg"][3:4] == rl["pt.bg"][3:4] && all(ismissing, pl["pt.bg"][1:2])
    @test pl["pch"][3:4] == [22.0, 22.0] && all(ismissing, pl["pch"][1:2])
end
