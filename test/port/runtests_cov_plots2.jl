# SPDX-License-Identifier: GPL-2.0-only
# radial, labbe, baujat, qqnorm, llplot, plot_cumul and plot_infl argument branches (axis limits, vector pch/psize/col, level/digits, add/to,
# flip, llim, symbol, label, yaxis options, plotinf/plotdfbs subsets, slab style) and the errors R raises, against real-R traces.
# Oracle: oracle_cov_plots/oracle-cov-plots2.json.gz (metafor 5.3-4, R 4.6.0; made by the Python lane's data/make_cov_plots2_oracle.R).
# Run: julia --project=test/port test/port/runtests_cov_plots2.jl   (from the Julia worktree root); PLOTS_ONLY=<regex> selects cases.
using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
for f in ("plot_trace.jl", "plot_render.jl", "radial.jl", "labbe.jl", "baujat.jl", "llplot.jl", "qqnorm_plot.jl", "regplot.jl", "plot_rma.jl")
    isfile(joinpath(@__DIR__, "..", "..", "src", "port", f)) && Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", f))
end
const OUTDIR = get(ENV, "PLOTS_OUT", mktempdir())
include(joinpath(@__DIR__, "cov_trace_common.jl"))
oracle = JSON.parse(read(`gunzip -c $(joinpath(@__DIR__, "oracle_cov_plots", "oracle-cov-plots2.json.gz"))`, String))
oracle_f = JSON.parse(read(`gunzip -c $(joinpath(@__DIR__, "oracle_cov_forest", "oracle-cov-forest.json.gz"))`, String))
D = oracle_f["data"]
f64(v) = Float64[x isa AbstractString ? NaN : Float64(x) for x in v]
const SLAB = String.(D["slab"]); const AI = f64(D["ai"]); const BI = f64(D["bi"]); const CI = f64(D["ci"]); const DI = f64(D["di"])
const ABLAT = f64(D["ablat"])
const DAT = escalc("RR"; ai=AI, bi=BI, ci=CI, di=DI)
const DATO = escalc("OR"; ai=AI, bi=BI, ci=CI, di=DI)
resD = rma_uni(DAT.yi, DAT.vi; method="DL", slab=SLAB, measure="RR")
resF = rma_uni(DAT.yi, DAT.vi; method="FE", slab=SLAB, measure="RR")
resMD = rma_uni(DAT.yi, DAT.vi; mods="~ablat", data=(ablat=ABLAT,), method="DL", slab=SLAB, measure="RR")
resOR = rma_uni(DATO.yi, DATO.vi; method="DL", slab=SLAB, measure="OR")
mhOR = rma_mh(ai=AI, bi=BI, ci=CI, di=DI, measure="OR", slab=SLAB)
peto = rma_peto(ai=AI, bi=BI, ci=CI, di=DI, slab=SLAB)
tabs = (ai=AI, bi=BI, ci=CI, di=DI)
cu = MP.cumul_plot_data(resD); cuM = MP.cumul_plot_data(mhOR)
infD = MP.influence(resD); infM = MP.influence(resMD)
const R10 = 1e-10
rad(x; kw...) = MP.radial(x; draw=false, kw...)
lab(x; kw...) = MP.labbe(x; tables=tabs, draw=false, kw...)
bau(x; kw...) = MP.baujat(x; tables=tabs, draw=false, kw...)
qq(x; kw...) = MP.qqnorm(x; envelope=false, draw=false, kw...)
ll(m; kw...) = MP.llplot(m; draw=false, kw...)
KNOWN_BROKEN = Set{String}([# ("rad.level", the InexactError for a non-integer level, matches R now: it was an "unexpected pass" after the arc_res fix of 9 December 2026)
                            "lab.pi.legend",   # R FAULT, not copied: with lty of length 3 R's legend gets a fifth, NA entry; the port draws the 4 real ones (runtests_w5_wp4_plots.jl)
                            "qq.label.out",     # two qqnorm calls missing
                            "qq.lty",           # xlim/ylim keys missing in the trace
                            # ("cum.tau", colour rounding, matches R now: it was an "unexpected pass" before the WP4 edits of 4 December 2026)
                            "cum.transf"])      # axis labels "0" where R has "0.00"
CASES = Pair{String,Tuple{Function,Float64}}[
    "rad.zlim" => (() -> rad(resD; xlim=[0, 30], zlim=[-4, 4], xlab="Precision", zlab="Std effect"), R10),
    "rad.atz" => (() -> rad(resD; atz=[-2, 0, 2], aty=[-1, -0.5, 0], steps=4), R10),
    "rad.level" => (() -> rad(resD; level=99, digits=2, arc_res=50), R10),
    "rad.center.atransf" => (() -> rad(resD; center=true, transf=exp), R10),
    "rad.FE.back" => (() -> rad(resF; back="lightgray", level=90), R10),
    "rad.mods.center" => (() -> rad(resMD; center=true), R10),
    "rad.err.pch" => (() -> rad(resD; pch=[1, 2, 3]), R10),
    "lab.xlim" => (() -> lab(resD; xlim=[0, 0.2], ylim=[0, 0.2], xlab="Control", ylab="Treatment"), R10),
    "lab.add" => (() -> lab(resD; add=0.5, to="all"), R10),
    "lab.add.only" => (() -> lab(resD; add=[0.5, 0], to="only0"), R10),
    "lab.pi.legend" => (() -> lab(resD; pi=true, ci=true, legend=true, lty=["solid", "dashed", "dotted"]), R10),
    "lab.psize" => (() -> lab(resD; psize=collect(range(0.5, 3, length=13)), pch=22, col="red", bg="yellow"), R10),
    "lab.plim" => (() -> lab(resD; plim=(0.8, 2.5), grid=true), R10),
    "lab.llim" => (() -> lab(resD; llim=[0, 0.8], lim=[0, 0.1]), R10),
    "lab.addyi.F" => (() -> lab(resD; addyi=false, addvi=false), R10),
    "lab.OR.flip.transf" => (() -> lab(resOR; flip=true, transf=x -> x * 10), R10),
    "lab.err.psize" => (() -> lab(resD; psize=[1, 2, 3]), R10),
    "lab.err.pch" => (() -> lab(resD; pch=[1, 2, 3]), R10),
    "lab.err.d" => (() -> MP.labbe(resD; draw=false), R10),
    "bau.xlim" => (() -> bau(resD; xlim=[0, 10], ylim=[0, 5], xlab="Q", ylab="Infl"), R10),
    "bau.cex.symbol" => (() -> bau(resD; symbol=19, cex=1.2), R10),
    "bau.symbol.slab" => (() -> bau(resMD; symbol="slab"), R10),
    "bau.peto.grid" => (() -> bau(peto; grid=false), R10),
    "bau.err.sym" => (() -> bau(resD; symbol="oops"), R10),
    "qq.stud" => (() -> qq(resD; type=:rstudent), R10),
    "qq.pch.vec" => (() -> qq(resD; pch=repeat([21, 22], 7)[1:13], col="red", bg="yellow", grid=true), R10),
    "qq.label.num" => (() -> qq(resD; label=3, offset=0.5), R10),
    "qq.label.out" => (() -> qq(resMD; label="out", pos=2), R10),
    "qq.lty" => (() -> qq(resD; lty=["dashed", "dotted"]), R10),
    "ll.OR.xvals" => (() -> ll("OR"; ai=AI, bi=BI, ci=CI, di=DI, xvals=50, lwd=2, col="blue"), 1e-9),
    "ll.GEN.sei" => (() -> ll("GEN"; yi=DAT.yi, sei=sqrt.(DAT.vi), drop00=false), R10),
    "ll.OR.ylim" => (() -> ll("OR"; ai=AI, bi=BI, ci=CI, di=DI, xlim=[-3, 1], ylim=[0, 1], xlab="log OR", ylab="Lik"), 1e-9),
    "ll.OR.n1i" => (() -> ll("OR"; ai=AI, n1i=AI .+ BI, ci=CI, n2i=CI .+ DI, scale=false), 1e-9),
    "ll.err.measure" => (() -> ll("OOPS"; yi=DAT.yi, vi=DAT.vi), R10),
    "ll.err.vi" => (() -> ll("GEN"; yi=DAT.yi), R10),
    "cum.tau2" => (() -> MP.plot_cumul(cu; yaxis="tau2"), R10),
    "cum.I2.xlim" => (() -> MP.plot_cumul(cu; yaxis="I2", xlim=[0, 10], ylim=[0, 100]), R10),
    "cum.H2" => (() -> MP.plot_cumul(cu; yaxis="H2", grid=false, lwd=2), R10),
    "cum.tau" => (() -> MP.plot_cumul(cu; yaxis="tau", cex=1.1, pch=19, cols=["red", "blue"]), R10),
    "cum.transf" => (() -> MP.plot_cumul(cu; transf=exp, at=log.([0.5, 0.7, 1]), digits=2), R10),
    "cum.atransf" => (() -> MP.plot_cumul(cu; atransf=exp, xlab="Trials", ylab="Cumulative RR"), R10),
    "cum.mh.plain" => (() -> MP.plot_cumul(cuM), R10),
    "cum.mh.transf" => (() -> MP.plot_cumul(cuM; atransf=exp, grid=false), R10),
    "cum.err.yaxis" => (() -> MP.plot_cumul(cu; yaxis="oops"), R10),
    "inf.which" => (() -> MP.plot_infl(infM; plotinf=[1, 3, 5]), R10),
    "inf.dfbs.which" => (() -> MP.plot_infl(infM; plotinf=false, plotdfbs=[1, 2]), R10),
    "inf.bg" => (() -> MP.plot_infl(infD; bg="gray", bg_infl="red", col_na="blue", pch=22), R10),
    "inf.slab2.las" => (() -> MP.plot_infl(infM; slab_style=2, las=2, logcov=false), R10),
    "inf.err.style" => (() -> MP.plot_infl(infD; slab_style=7), R10),
]
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
# cum.tau: R's colorRamp() interpolates with one fused multiply-add on arm64 macOS; R on x86-64 Linux gives another last
# colour channel in 7 of 184 ramps tried (#D70027 where the reference has #D70026). Recorded broken off macOS arm64.
XF_ARM64_MAC || push!(KNOWN_BROKEN, "cum.tau")
run_cases("cov plots2", oracle, CASES, KNOWN_BROKEN; only=Regex(get(ENV, "PLOTS_ONLY", ".")))
