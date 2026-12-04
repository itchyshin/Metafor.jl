# SPDX-License-Identifier: GPL-2.0-only
# regplot and funnel (incl. trimfill) argument combinations against real-R traces: xlim/ylim/predlim/olim/at, vector pch/col/psize,
# psize = "seinv"/"vinv", label = number/"ciout", per-line lcol/lwd/lty, legend, fixed, transf/atransf, xvals; funnel of trimfill() fits,
# vector shade/level/pch, label = number/"piout", refline/lty/hlines, legend, type = "rstudent"; and the errors R raises.
# Oracle: oracle_cov_plots/oracle-cov-plots.json.gz (metafor 5.3-4, R 4.6.0; made by the Python lane's data/make_cov_plots_oracle.R).
# Run: julia --project=test/port test/port/runtests_cov_plots.jl   (from the Julia worktree root); PLOTS_ONLY=<regex> selects cases.
using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
for f in ("plot_trace.jl", "plot_r_helpers.jl", "plot_render.jl", "radial.jl", "forest_trace.jl", "forest_default.jl", "funnel_trace.jl", "funnel_extras.jl", "plot_rma.jl", "regplot.jl")
    isfile(joinpath(@__DIR__, "..", "..", "src", "port", f)) && Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", f))
end
const OUTDIR = get(ENV, "PLOTS_OUT", mktempdir())
include(joinpath(@__DIR__, "cov_trace_common.jl"))
oracle = JSON.parse(read(`gunzip -c $(joinpath(@__DIR__, "oracle_cov_plots", "oracle-cov-plots.json.gz"))`, String))
D = oracle["data"]
f64(v) = Float64[x isa AbstractString ? NaN : Float64(x) for x in v]
const YI = f64(D["yi"]); const VI = f64(D["vi"]); const ABLAT = f64(D["ablat"]); const YEAR = f64(D["year"]); const SLAB = String.(D["slab"])
resD = rma_uni(YI, VI; method="DL", slab=SLAB, measure="RR")
resF = rma_uni(YI, VI; method="FE", slab=SLAB, measure="RR")
resMD = rma_uni(YI, VI; mods="~ablat", data=(ablat=ABLAT,), method="DL", slab=SLAB, measure="RR")
resM2 = rma_uni(YI, VI; mods="~ablat+year", data=(ablat=ABLAT, year=YEAR), method="DL", slab=SLAB, measure="RR")
tfF = with_logger(NullLogger()) do; trimfill(resF); end
tfD = with_logger(NullLogger()) do; trimfill(resD); end
const R10 = 1e-10; const R8 = 1e-8
R(x; kw...) = MP.regplot(x; draw=false, kw...)
G(x; kw...) = MP.funnel_trace(x; kw...)
GT(tf; kw...) = MP.funnel_trace(tf["fit"]; fill=tf["fill"], k_all=tf["k.all"], slab=tf["slab"], kw...)    # funnel() of a trimfill() result
# ablat + year (uncentred) is so ill-conditioned that R's own fitted values carry an error of about 4e-11: absolute allowance 1e-9
ABS_CASE["reg.mod2"] = 1e-9; ABS_CASE["reg.mod2.num"] = 1e-9
SL = ["S $i" for i in 1:13]
# Differences from R found by this oracle (reported, not fixed: src is not touched here); @test_broken, so a fix turns the test red.
KNOWN_BROKEN = Set(["reg.at",            # regplot(at=, digits=1): R labels the axis "-1.0", "0.0"; the port prints "-1", "0"
                    "fun.err.type",      # funnel(type="oops"): R stops, the port accepts it
                    "fun.err.legend"])   # funnel(legend="oops"): R stops, the port accepts it
CASES = Pair{String,Tuple{Function,Float64}}[
    "reg.xlim" => (() -> R(resMD; mod="ablat", xlim=[0, 70], ylim=[-2, 1], xlab="Latitude", ylab="Log RR"), R10),
    "reg.predlim" => (() -> R(resMD; mod="ablat", predlim=[15, 45], olim=[-1.5, 0.5]), R10),
    "reg.at" => (() -> R(resMD; mod="ablat", at=[-1.5, -1, -0.5, 0, 0.5], digits=1), R10),
    "reg.pch.vec" => (() -> R(resMD; mod="ablat", pch=repeat([21, 22], 7)[1:13], col=repeat(["red", "blue"], 7)[1:13], bg="gray80"), R10),
    "reg.psize.seinv" => (() -> R(resMD; mod="ablat", psize="seinv", plim=(0.5, 2)), R10),
    "reg.psize.vinv" => (() -> R(resMD; mod="ablat", psize="vinv"), R10),
    "reg.psize.vec" => (() -> R(resMD; mod="ablat", psize=collect(range(0.5, 2, length=13))), R10),
    "reg.slab" => (() -> R(resMD; mod="ablat", slab=SL, label=3), R10),
    "reg.label.num" => (() -> R(resMD; mod="ablat", label=[2, 5], offset=(0.5, 0.5), labsize=0.8), R10),
    "reg.label.out" => (() -> R(resMD; mod="ablat", label="ciout"), R10),
    "reg.grid" => (() -> R(resMD; mod="ablat", grid=true, refline=-0.5, lcol=["red", "blue", "green", "orange"], lwd=[2, 1, 1, 1],
                            lty=["solid", "dashed", "dotted", "dotdash"]), R10),
    "reg.legend.full" => (() -> R(resMD; mod="ablat", pi=true, ci=true, legend=true, shade=["gray90", "gray80"]), R10),
    "reg.shade.F" => (() -> R(resMD; mod="ablat", pi=true, shade=false, level=99), R10),
    "reg.transf" => (() -> R(resMD; mod="ablat", transf=exp), R10),
    "reg.atransf.at" => (() -> R(resMD; mod="ablat", atransf=exp, at=log.([0.25, 0.5, 1, 2])), R10),
    "reg.mod2" => (() -> R(resM2; mod="year", pi=true), 1e-8),
    "reg.mod2.num" => (() -> R(resM2; mod=3), 1e-8),
    "reg.xvals.pi" => (() -> R(resMD; mod="ablat", xvals=[10, 30, 50], pi=true, shade=false), R10),
    "reg.noci.pi" => (() -> R(resMD; mod="ablat", ci=false, pi=true), R10),
    "reg.err.mod" => (() -> R(resMD; mod="oops"), R10),
    "reg.err.nomod" => (() -> R(resD), R10),
    "reg.err.psize" => (() -> R(resMD; mod="ablat", psize=[1, 2, 3]), R10),
    "reg.err.pch" => (() -> R(resMD; mod="ablat", pch=[1, 2, 3]), R10),
    "reg.err.slab" => (() -> R(resMD; mod="ablat", slab=[1, 2, 3]), R10),
    "fun.tf.F" => (() -> GT(tfF), R10),
    "fun.tf.D" => (() -> GT(tfD; yaxis="vi"), R10),
    "fun.tf.label" => (() -> GT(tfF; label="all", legend=true), R10),
    "fun.tf.shade" => (() -> GT(tfF; back="gray95", shade=["white", "gray85"], level=[90, 95], hlines=NaN, pch=[19, 1], col=["black", "gray50"], bg=["black", "white"]), R10),
    "fun.tf.atransf" => (() -> GT(tfD; atransf=exp, at=log.([0.25, 0.5, 1, 2]), digits=[2.0, 1.0]), R10),
    "fun.slab" => (() -> G(resD; slab=SL, label=2, offset=0.2), R10),
    "fun.label.out" => (() -> G(resD; label="piout", level=[80, 90, 95]), R10),
    "fun.refline" => (() -> G(resD; refline=-0.5, lty=["solid", "dashed"], hlines="gray"), R10),
    "fun.levels3" => (() -> G(resD; level=[90, 95, 99], shade=["white", "gray80", "gray95"], legend=true), R10),
    "fun.addtau2.legend" => (() -> G(resD; addtau2=true, level=[90, 95], legend=(show="cis",)), R10),
    "fun.yaxis.wi" => (() -> G(resMD; yaxis="wi", type=:rstudent), R10),
    "fun.xlim.ylim" => (() -> G(resD; xlim=[-3, 2], ylim=[0.8, 0.05], steps=3, at=[-2, -1, 0, 1]), R10),
    "fun.err.yaxis" => (() -> G(resD; yaxis="oops"), R10),
    "fun.err.pch" => (() -> G(resD; pch=[1, 2, 3]), R10),
    "fun.err.slab" => (() -> G(resD; slab=[1, 2, 3]), R10),
    "fun.err.type" => (() -> G(resMD; type=:oops), R10),
    "fun.err.legend" => (() -> G(resD; legend="oops"), R10),
]
run_cases("cov plots (regplot, funnel)", oracle, CASES, KNOWN_BROKEN; only=Regex(get(ENV, "PLOTS_ONLY", ".")))
