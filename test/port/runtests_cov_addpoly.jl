# SPDX-License-Identifier: GPL-2.0-only
# addpoly.default / addpoly.rma / addpoly.predict.rma after a forest plot: alim and olim, every predstyle with and without arrows, efac forms,
# rowadj, annosym, textpos, lcol, lty, fonts, width, digits, NA rows, transformations, and the errors R raises.
# Oracle: oracle_cov_plots/oracle-cov-addpoly.json.gz (metafor 5.3-4, R 4.6.0; made by the Python lane's data/make_cov_addpoly_oracle.R).
# Run: julia --project=test/port test/port/runtests_cov_addpoly.jl   (from the Julia worktree root); PLOTS_ONLY=<regex> selects cases.
using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
for f in ("plot_trace.jl", "plot_r_helpers.jl", "plot_render.jl", "forest_trace.jl", "forest_default.jl", "plot_rma.jl")
    isfile(joinpath(@__DIR__, "..", "..", "src", "port", f)) && Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", f))
end
const OUTDIR = get(ENV, "PLOTS_OUT", mktempdir())
include(joinpath(@__DIR__, "cov_trace_common.jl"))
oracle = JSON.parse(read(`gunzip -c $(joinpath(@__DIR__, "oracle_cov_plots", "oracle-cov-addpoly.json.gz"))`, String))
oracle_f = JSON.parse(read(`gunzip -c $(joinpath(@__DIR__, "oracle_cov_forest", "oracle-cov-forest.json.gz"))`, String))
D = oracle_f["data"]     # the BCG data of the forest oracle (same data frame)
f64(v) = Float64[x isa AbstractString ? NaN : Float64(x) for x in v]
const SLAB = String.(D["slab"]); const AI = f64(D["ai"]); const BI = f64(D["bi"]); const CI = f64(D["ci"]); const DI = f64(D["di"])
const ABLAT = f64(D["ablat"])
const DAT = escalc("RR"; ai=AI, bi=BI, ci=CI, di=DI)
resD = rma_uni(DAT.yi, DAT.vi; method="DL", slab=SLAB, measure="RR")
resMD = rma_uni(DAT.yi, DAT.vi; mods="~ablat", data=(ablat=ABLAT,), method="DL", slab=SLAB, measure="RR")
pr = predict(resD); prs = predict(resMD; newmods=[20.0, 40.0])
const R10 = 1e-10
function FA(; kw...)
    r = MP.Recorder()
    MP.forest_trace(resD; rec=r, addfit=false, ylim=[-3.5, 16], rows=3:15, kw...)
    r
end
tr(r) = (trace=r.calls,)
AD(x; fkw=(;), kw...) = (r = FA(; fkw...); MP.addpoly_default(x; rec=r, kw...); tr(r))
ARm(x; fkw=(;), kw...) = (r = FA(; fkw...); MP.addpoly_rma(x; rec=r, kw...); tr(r))
APr(x; fkw=(;), kw...) = (r = FA(; fkw...); MP.addpoly_predict(x; rec=r, kw...); tr(r))
CI1 = (ci_lb=[-0.9], ci_ub=[-0.1]); CIP = (ci_lb=[-0.9], ci_ub=[-0.1], pi_lb=[-1.4], pi_ub=[0.5])
S2 = (sei=[0.1, 0.2], rows=[2, 1]); X = [-0.5, 0.1]
KNOWN_BROKEN = Set{String}(["ad.alim.err", "ad.alim.na",     # R stops for alim of length 3 / with NA; the port accepts them
                            "ad.efac2", "ad.efac3", "ad.efac2.poly", "ad.efac3.poly"])   # efac of length 2 or 3: the port raises a length error
CASES = Pair{String,Tuple{Function,Float64}}[
    "ad.alim" => (() -> AD([-0.5]; fkw=(alim=[-1, 1],), rows=[1], CI1...), R10),
    "ad.alim.arrow" => (() -> AD([-0.5]; fkw=(alim=[-0.8, 0.4],), rows=[1], pi_lb=[-1.4], pi_ub=[0.9], predstyle="line", CI1...), R10),
    "ad.alim.err" => (() -> AD([-0.5]; rows=[1], alim=[1, 2, 3], CI1...), R10),
    "ad.alim.na" => (() -> AD([-0.5]; rows=[1], alim=[NaN, 2], CI1...), R10),
    "ad.olim" => (() -> AD([-0.5]; rows=[1], pi_lb=[-1.4], pi_ub=[0.9], olim=[-1, 0.6], CI1...), R10),
    "ad.olim.err" => (() -> AD([-0.5]; rows=[1], olim=[1], CI1...), R10),
    "ad.ps.err" => (() -> AD([-0.5]; rows=[1], predstyle="zzz", CIP...), R10),
    "ad.efac2" => (() -> AD([-0.5]; rows=[1], efac=[1.5, 0.5], CIP...), R10),
    "ad.efac3" => (() -> AD([-0.5]; rows=[1], efac=[1.5, 0.5, 0.3], CIP...), R10),
    "ad.efac2.poly" => (() -> AD([-0.5]; rows=[1], predstyle="polygon", efac=[1.5, 0.5], CIP...), R10),
    "ad.efac3.poly" => (() -> AD([-0.5]; rows=[1], predstyle="bar", efac=[1.5, 0.5, 0.3], CIP...), R10),
    "ad.efac0" => (() -> AD([-0.5]; rows=[1], efac=0, CI1...), R10),
    "ad.rowadj" => (() -> AD([-0.5]; rows=[1], rowadj=[0.1, -0.1, 0.2], CI1...), R10),
    "ad.rowadj1" => (() -> AD([-0.5]; rows=[1], rowadj=0.2, CI1...), R10),
    "ad.annosym3" => (() -> AD([-0.5]; rows=[1], annosym=[" (", "; ", ")"], CI1...), R10),
    "ad.annosym4" => (() -> AD([-0.5]; rows=[1], annosym=[" <", " to ", ">", "~"], CI1...), R10),
    "ad.annosym.err" => (() -> AD([-0.5]; rows=[1], annosym=["a", "b"], CI1...), R10),
    "ad.textpos" => (() -> AD([-0.5]; rows=[1], textpos=[-3, 2.5], CI1...), R10),
    "ad.textpos.na" => (() -> AD([-0.5]; rows=[1], textpos=[NaN, 2.5], CI1...), R10),
    "ad.textpos.err" => (() -> AD([-0.5]; rows=[1], textpos=[1], CI1...), R10),
    "ad.lcol.lty" => (() -> AD([-0.5]; rows=[1], lcol="red", lty=["dashed", "dotted"], CIP...), R10),
    "ad.lty1" => (() -> AD([-0.5]; rows=[1], lty="dashed", CIP...), R10),
    "ad.fonts" => (() -> AD([-0.5]; rows=[1], fonts=["serif", "mono"], CI1...), R10),
    "ad.width" => (() -> AD([-0.5]; rows=[1], width=[6, 5, 5], CI1...), R10),
    "ad.width1" => (() -> AD([-0.5]; rows=[1], width=7, CI1...), R10),
    "ad.digits" => (() -> AD([-0.5]; rows=[1], digits=3, CI1...), R10),
    "ad.digits.v" => (() -> AD([-0.5]; rows=[1], digits=[1, 2, 3], CI1...), R10),
    "ad.annotate" => (() -> AD([-0.5]; rows=[1], annotate=false, CI1...), R10),
    "ad.level" => (() -> AD([-0.5]; vi=[0.04], rows=[1], level=90), R10),
    "ad.sei" => (() -> AD(X; mlab=["A", "B"], S2...), R10),
    "ad.mlab1" => (() -> AD(X; mlab="Sub", S2...), R10),
    "ad.mlab.err" => (() -> AD(X; mlab=["a", "b", "c"], S2...), R10),
    "ad.k2.col" => (() -> AD(X; col=["red", "blue"], border=["green", "black"], S2...), R10),
    "ad.k2.col1" => (() -> AD(X; col="gray", border="blue", S2...), R10),
    "ad.k1.col2" => (() -> AD([-0.5]; rows=[1], col=["red", "blue"], border="green", CIP...), R10),
    "ad.k1.col3" => (() -> AD([-0.5]; rows=[1], col=["red", "blue", "pink"], border=["black", "green"], CIP...), R10),
    "ad.na" => (() -> AD([-0.5, NaN, 0.1]; sei=[0.1, 0.1, 0.2], rows=[3, 2, 1], mlab=["A", "B", "C"]), R10),
    "ad.allna" => (() -> AD([NaN, NaN]; sei=[0.1, 0.1], rows=[2, 1]), R10),
    "ad.rows.null" => (() -> AD(X; sei=[0.1, 0.2]), R10),
    "ad.rows.1" => (() -> AD(X; sei=[0.1, 0.2], rows=2), R10),
    "ad.nobounds" => (() -> AD([-0.5]; rows=[1]), R10),
    "ad.len.ci" => (() -> AD([-0.5]; rows=[1], ci_lb=[-0.9, -1], ci_ub=[-0.1]), R10),
    "ad.len.ci2" => (() -> AD([-0.5]; rows=[1], ci_lb=[-0.9, -1], ci_ub=[-0.1, 0]), R10),
    "ad.len.pi" => (() -> AD([-0.5]; rows=[1], pi_lb=[-1, -2], pi_ub=[-0.1], CI1...), R10),
    "ad.len.pi2" => (() -> AD([-0.5]; rows=[1], pi_lb=[-1, -2], pi_ub=[1, 2], CI1...), R10),
    "ad.pi.nonline" => (() -> AD([-0.5]; rows=[1], predstyle="bar", CI1...), R10),
    "ad.len.vi" => (() -> AD(X; vi=[0.1, 0.2, 0.3], rows=[2, 1]), R10),
    "ad.transf.both" => (() -> AD([-0.5]; rows=[1], transf=exp, atransf=exp, CI1...), R10),
    "ad.unknown" => (() -> AD([-0.5]; rows=[1], zzz=1, CI1...), R10),
    "ad.transf.exp" => (() -> AD([-0.5]; fkw=(atransf=exp,), rows=[1], transf=exp, CI1...), R10),
    "ad.atransf.targs" => (() -> AD([-0.5]; rows=[1], atransf=(x, d) -> round(exp(x), digits=d), targs=(d=2,), CI1...), R10),
    "ad.cex" => (() -> AD([-0.5]; rows=[1], cex=0.7, CI1...), R10),
    "ad.constarea" => (() -> AD(X; constarea=true, S2...), R10),
    "ad.sub.forest.cex" => (() -> AD([-0.5]; fkw=(cex=0.9, textpos=[-3, 2], annosym=[" [", ", ", "]"], fonts=["mono", "sans"]), rows=[1], CI1...), R10),
    "ar.mod.err" => (() -> ARm(resMD; row=1), R10),
    "ar.pred" => (() -> ARm(resD; row=1, addpred=true, predstyle="bar"), R10),
    "ar.level" => (() -> ARm(resD; row=1, level=90, mlab="x", annotate=false), R10),
    "ap.k2" => (() -> APr(prs; rows=[2, 1], mlab=["a", "b"]), R10),
    "ap.k2.pred" => (() -> APr(prs; rows=[2, 1], mlab=["a", "b"], addpred=true, predstyle="polygon"), R10),
    "ap.transf" => (() -> APr(pr; fkw=(atransf=exp,), rows=[1], transf=exp), R10),
]
for ps in ("line2", "polygon", "diamond", "bar")
    push!(CASES, "ad.ps.$ps" => (() -> AD([-0.5]; rows=[1], predstyle=ps, CIP...), R10))
end
for ps in ("line", "bar", "diamond", "polygon")
    push!(CASES, "ad.ps.arrow.$ps" => (() -> AD([-0.5]; fkw=(alim=[-0.8, 0.4],), rows=[1], pi_lb=[-1.4], pi_ub=[0.9], predstyle=ps, CI1...), R10))
end
# cr.lb / cr.ub and addcred are R aliases of pi.lb / pi.ub and addpred, left out; the oracle cases ad.cr and ar.addcred have no port call
delete_unmapped = Set(["ad.cr", "ar.addcred"])
oracle["cases"] = Dict(k => v for (k, v) in oracle["cases"] if !(k in delete_unmapped))
run_cases("cov addpoly", oracle, CASES, KNOWN_BROKEN; only=Regex(get(ENV, "PLOTS_ONLY", ".")))
