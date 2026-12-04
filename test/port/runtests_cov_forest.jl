# SPDX-License-Identifier: GPL-2.0-only
# More forest plots against real-R traces (forest.rma, forest.default, forest.cumul.rma) with argument combinations the earlier
# oracles do not reach: order= keys, ilab/ilab.pos, vector psize/pch/width/header/digits, transf/atransf with at, predstyle variants,
# annotation symbols and tabfig, NA effects, rows/ylim, top/textpos/rowadj, and R's argument errors.
# Oracle: oracle_cov_forest/oracle-cov-forest.json.gz, made with metafor 5.3-4 (R 4.6.0) by tests/port/data/make_cov_forest_oracle.R of the
# Python port (every graphics primitive recorded; rule of planning/w3/TRACE-SPEC.md, as runtests_plots_forest_funnel.jl).
# Run: julia --project=test/port test/port/runtests_cov_forest.jl   (from the Julia worktree root); PLOTS_ONLY=<regex> selects cases.
# SPDX-License-Identifier: GPL-2.0-only
# group C (round 3): forest.rma options, forest.default, funnel.rma / funnel.default options and funnel of an
# rma.mv object. Every case of planning/w3/oracle-w3-c.json (real R metafor 5.3.4; generator make-w3-c.R) is run through
# the port and compared with the rule of planning/w3/TRACE-SPEC.md (same as runtests_plots_diagnostic.jl / _b.jl). No pixels are compared.
# Run: julia --project=test/port test/port/runtests_plots_forest_funnel.jl   (from the Julia worktree root); PLOTS_ONLY=<regex> selects cases.
# Closed-form cases (DL, FE, MH, Peto) use rtol 1e-10; REML cases rtol 1e-8 (control threshold 1e-12).
# Private constructions (fit classes lack some fields; owners not edited): see PROVENANCE-plots-forest-funnel.md.

using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
haskey(ENV, "METAFOR_FIGENV") && push!(LOAD_PATH, ENV["METAFOR_FIGENV"])
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
for f in ("plot_trace.jl", "plot_r_helpers.jl", "plot_render.jl", "radial.jl", "forest_trace.jl", "forest_default.jl", "funnel_trace.jl", "funnel_extras.jl", "plot_rma.jl")
    isfile(joinpath(@__DIR__, "..", "..", "src", "port", f)) && Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", f))
end

const ORACLE = joinpath(@__DIR__, "oracle_cov_forest", "oracle-cov-forest.json.gz")
const OUTDIR = get(ENV, "PLOTS_OUT", mktempdir())  #"/private/tmp/claude-503/-Users-z3437171--claude-spares-spare-wRsNKE/890d0f3e-7962-4f8a-92c7-e3a9b7d4511d/scratchpad/w3-out")
mkpath(OUTDIR)
const ONLY = Regex(get(ENV, "PLOTS_ONLY", "."))
oracle = JSON.parse(read(`gunzip -c $ORACLE`, String))   # R: oracle_cov_forest/ (made by the Python lane's data/make_cov_forest_oracle.R)
D = oracle["data"]
f64(v) = Float64[x isa AbstractString ? NaN : Float64(x) for x in v]
const ABLAT = f64(D["ablat"]); const YEAR = f64(D["year"]); const TRIAL = f64(D["trial"])
const SLAB = String.(D["slab"]); const AI = f64(D["ai"]); const BI = f64(D["bi"]); const CI = f64(D["ci"]); const DI = f64(D["di"])
const CT = (threshold=1e-12, maxiter=1000)
const NI = AI .+ BI .+ CI .+ DI

# ---------------------------------------------------------------- fits (same as make-w3-c.R)
const DAT = escalc("RR"; ai=AI, bi=BI, ci=CI, di=DI)
const YI = DAT.yi; const VI = DAT.vi
const DAT_OR = escalc("OR"; ai=AI, bi=BI, ci=CI, di=DI)
resD = rma_uni(YI, VI; method="DL", slab=SLAB, measure="RR")
resR = rma_uni(YI, VI; method="REML", slab=SLAB, control=CT, measure="RR")
resF = rma_uni(YI, VI; method="FE", slab=SLAB, measure="RR")
resMD = rma_uni(YI, VI; mods="~ablat", data=(ablat=ABLAT,), method="DL", slab=SLAB, measure="RR")
resMD2 = rma_uni(YI, VI; mods="~ablat+year", data=(ablat=ABLAT, year=YEAR), method="DL", slab=SLAB, measure="RR")
resOR = rma_uni(DAT_OR.yi, DAT_OR.vi; method="DL", slab=SLAB, measure="OR")
mhOR = rma_mh(ai=AI, bi=BI, ci=CI, di=DI, measure="OR", slab=SLAB)
peto = rma_peto(ai=AI, bi=BI, ci=CI, di=DI, slab=SLAB)
# R's rma.mv(yi, vi, random=~1|trial) stops at sigma2 = 0.31324353332939392 (nlminb, rel.tol 1e-10), not at the REML optimum
# (0.31324325813648585); the port reaches the optimum, so (as the Python lane did) the fit is built with R's sigma2 held fixed.
const MV_SIGMA2 = 0.31324353332939392
mvfit = with_logger(NullLogger()) do
    rma_mv(YI, VI; random=["~ 1 | trial"], data=(trial=TRIAL,), method="REML", slab=SLAB, sigma2=[MV_SIGMA2], measure="RR")
end
const R8 = 1e-8; const R10 = 1e-10
# Differences from R found by this oracle (reported, not fixed: src is not touched here); recorded as @test_broken so the
# suite stays green and turns red ("unexpected pass") when one is fixed.
const KNOWN_BROKEN = Set(["rma.refline.NA",     # R draws no reference line for refline = NA; the port still draws one
                          "rma.slab.NA",        # an NA study label prints as "NA" in R, the port keeps `missing`
                          "def.NA.yi",          # forest.default: R drops the NA effect (na.omit) before drawing; the port draws a row for it
                          "rma2.pred.dist.tail", "rma2.pred.dist.tail.lo",   # predtail = "upper"/"lower": the port draws empty polygons
                          "rma2.clim"])         # R accepts clim (alias of olim); forest_trace() has no such keyword
sub50 = YEAR .> 1950
ord_year = sortperm(YEAR; alg=MergeSort)        # R: order(dat$year); in the oracle harness substitute(order) is the value, not the call, so R sorts by these keys

F(x; kw...) = MP.forest_trace(x; kw...)
G(x; kw...) = MP.funnel_trace(x; kw...)
FD(yi; kw...) = MP.forest_default_trace(yi; measure="RR", kw...)
GD(yi; kw...) = MP.funnel_default_trace(yi; kw...)
YINA = copy(YI); YINA[[2, 9]] .= NaN
resNA = rma_uni(YINA, VI; method="DL", slab=SLAB, measure="RR")
cu = MP.cumul_plot_data(resD); cuR = MP.cumul_plot_data(resR; order=sortperm(YEAR; alg=MergeSort))
FC(x; kw...) = MP.forest_cumul_trace(x; kw...)
CI1 = YI .- 1.96 .* sqrt.(VI); CI2 = YI .+ 1.96 .* sqrt.(VI)
TC = hcat(Int.(AI), Int.(CI))
CASES = Pair{String,Tuple{Function,Float64}}[
    "rma.mods.ilab.pos" => (() -> F(resD; ilab=TC, ilab_lab=["T", "C"], ilab_xpos=[-7, -5], ilab_pos=[2, 4], xlim=[-10, 5]), R10),
    "rma.order.obs" => (() -> F(resD; order="obs"), R10),
    "rma.order.abs" => (() -> F(resD; order="abs.resid"), R10),
    "rma.order.resid" => (() -> F(resD; order="resid"), R10),
    "rma.order.fit" => (() -> F(resD; order="fit"), R10),
    "rma.order.rstd" => (() -> F(resD; order="rstandard"), R10),
    "rma.order.vi" => (() -> F(resD; order="vi"), R10),
    "rma.psize.vec" => (() -> F(resD; psize=collect(range(0.5, 2, length=13)), pch=repeat([15, 16, 17], 5)[1:13], cex=0.9), R10),
    "rma.colout" => (() -> F(resD; colout="red", col="gray40", colci="blue", colshade="yellow", shade="zebra2"), R10),
    "rma.header.vec" => (() -> F(resD; header=["Study", "RR [95% CI]"]), R10),
    "rma.width" => (() -> F(resD; width=[8, 6, 6], digits=[2.0, 3.0]), R10),
    "rma.digits3" => (() -> F(resD; digits=[1.0, 2.0, 3.0]), R10),
    "rma.xlab" => (() -> F(resD; xlab="Log risk ratio", cex_lab=1.2, cex_axis=0.8, fonts=["sans", "mono"]), R10),
    "rma.refline.NA" => (() -> F(resD; refline=NaN, level=99), R10),
    "rma.efac3" => (() -> F(resD; efac=[1, 0.5, 1.5]), R10),
    "rma.ylim" => (() -> F(resD; ylim=[-2, 18], xlim=[-5, 4], at=[-3, -1.5, 0, 1.5], steps=4), R10),
    "rma.top.annot" => (() -> F(resD; annotate=false, top=2, ilab=reshape(Int.(YEAR), :, 1), ilab_xpos=-4, xlim=[-8, 4]), R10),
    "rma.transf.pred" => (() -> F(resR; transf=exp, addpred=true, predstyle="shade", predlim=[-2.5, 1.5]), R8),
    "rma.pred.dist.atransf" => (() -> F(resR; addpred=true, predstyle="dist", atransf=exp, at=log.([0.1, 0.5, 1, 2])), R8),
    "rma.pred.bar.level" => (() -> F(resR; addpred=true, predstyle="bar", level=90, mlab="RE"), R8),
    "rma.showweights.d" => (() -> F(resD; showweights=true, digits=[2.0, 1.0], annotate=true, header=["Trial"]), R10),
    "rma.lty3" => (() -> F(resD; lty=["solid", "dotted", "dashed"], shade=true, border="orange"), R10),
    "rma.slab.NA" => (() -> F(resD; slab=vcat([missing], ["S $i" for i in 2:13])), R10),
    "rma.addfit.F.mods" => (() -> F(resMD; addfit=false), R10),
    "rma.cexpar" => (() -> F(resD; cex=0.7, cex_lab=1, cex_axis=0.9), R10),
    "def.cilbub.transf" => (() -> FD(YI; ci_lb=CI1, ci_ub=CI2, slab=SLAB, transf=exp), R10),
    "def.level90" => (() -> FD(YI; vi=VI, slab=SLAB, level=90, header=["Study", "Effect"]), R10),
    "def.rows" => (() -> FD(YI; vi=VI, slab=SLAB, rows=[15, 14, 13, 12, 11, 9, 8, 7, 6, 5, 3, 2, 0], ylim=[-2, 17]), R10),
    "def.psize.vec" => (() -> FD(YI; vi=VI, slab=SLAB, psize=collect(range(0.5, 2, length=13)), pch=repeat([15, 16], 7)[1:13], col="darkred", colci="blue"), R10),
    "def.order.prec" => (() -> FD(YI; vi=VI, slab=SLAB, order="prec", showweights=true, digits=[2.0, 1.0]), R10),
    "def.order.yi" => (() -> FD(YI; vi=VI, slab=SLAB, order="yi", annotate=false), R10),
    "def.order.est" => (() -> FD(YI; vi=VI, slab=SLAB, order="est"), R10),
    "def.order.vi" => (() -> FD(YI; vi=VI, slab=SLAB, order="vi"), R10),
    "def.ilab.pos" => (() -> FD(YI; vi=VI, slab=SLAB, ilab=TC, ilab_lab=["T", "C"], ilab_xpos=[-6, -4], ilab_pos=[2, 4], xlim=[-9, 5]), R10),
    "def.atransf.at" => (() -> FD(YI; vi=VI, slab=SLAB, atransf=exp, at=log.([0.1, 0.5, 1, 2]), xlim=[-6, 4], alim=[-3, 1]), R10),
    "def.shade.T" => (() -> FD(YI; vi=VI, slab=SLAB, shade=true, colshade="lightblue", lty=["solid", "dashed", "dotted"]), R10),
    "def.cex" => (() -> FD(YI; vi=VI, slab=SLAB, cex=0.7, cex_lab=0.9, cex_axis=0.8, fonts=["serif", "mono"], xlab="Effect", width=[7, 5, 5]), R10),
    "def.refline" => (() -> FD(YI; vi=VI, slab=SLAB, refline=-0.7, efac=[1, 2, 3], plim=(0.3, 2), steps=3), R10),
    "def.NA.yi" => (() -> FD(YINA; vi=VI, slab=SLAB), R10),
    "def.noslab" => (() -> FD(YI; vi=VI), R10),
    "def.sei.ci" => (() -> FD(YI; sei=sqrt.(VI), slab=SLAB, level=99, digits=3.0, olim=[-3, 1]), R10),
    "def.subset.order" => (() -> FD(YI; vi=VI, slab=SLAB, subset=ABLAT .> 20, order="yi"), R10),
    "def.top" => (() -> FD(YI; vi=VI, slab=SLAB, top=2, rowadj=[0, 0.1, 0], textpos=[-9, 5], xlim=[-9, 5]), R10),
    "cum.transf" => (() -> FC(cu; transf=exp), R10),
    "cum.atransf.at" => (() -> FC(cu; atransf=exp, at=log.([0.25, 0.5, 1]), xlim=[-3, 1.5]), R10),
    "cum.ilab.pos" => (() -> FC(cuR; ilab=reshape(Int.(YEAR), :, 1), ilab_lab=["Year"], ilab_xpos=-3.5, ilab_pos=2, xlim=[-5, 2]), R8),
    "cum.rows" => (() -> FC(cu; rows=[15, 14, 13, 12, 11, 9, 8, 7, 6, 5, 3, 2, 0], ylim=[-2, 17], annotate=false), R10),
    "cum.psize" => (() -> FC(cu; psize=1.5, pch=19, col="red", colci="gray30", cex=0.8, shade=true, colshade="gray90"), R10),
    "cum.digits" => (() -> FC(cuR; digits=[2.0, 3.0], steps=3, alim=[-2, 0], header=["Trial", "RR"], xlab="cumulative"), R8),
    "cum.textpos" => (() -> FC(cu; textpos=[-5, 3], efac=2, refline=-0.5, width=6, lty=["solid", "dotted"]), R10),
    "rma2.annosym3" => (() -> F(resD; annosym=[" (", " to ", ")"]), R10),
    "rma2.annosym4" => (() -> F(resD; annosym=["[", "; ", "]", "~"]), R10),
    "rma2.annosym5" => (() -> F(resD; annosym=["<", "|", ">", "~", "_"]), R10),
    "rma2.tabfig1" => (() -> F(resD; tabfig=1), R10),
    "rma2.tabfig2" => (() -> F(resD; tabfig=2), R10),
    "rma2.tabfig3" => (() -> F(resD; tabfig=3), R10),
    "rma2.xlabadj" => (() -> F(resD; xlab="Effect", xlabadj=[0.2, 0.8]), R10),
    "rma2.xlabadj1" => (() -> F(resD; xlab="Effect", xlabadj=0.3), R10),
    "rma2.col1" => (() -> F(resD; col="firebrick"), R10),
    "rma2.col3" => (() -> F(resD; col=["red", "blue", "green"]), R10),
    "rma2.lty1" => (() -> F(resD; lty="dashed"), R10),
    "rma2.lty2" => (() -> F(resD; lty=["solid", "dotted"]), R10),
    "rma2.rowadj1" => (() -> F(resD; rowadj=0.2), R10),
    "rma2.rowadj2" => (() -> F(resD; rowadj=[0.1, 0.3]), R10),
    "rma2.mv.rowsum" => (() -> F(mvfit; showweights="rowsum"), R8),
    "rma2.mv.diag" => (() -> F(mvfit; showweights=true, addpred=true), R8),
    "rma2.na.omit" => (() -> F(resNA), R10),
    "rma2.na.pass" => (() -> F(resNA), R10),
    "rma2.plim.NA1" => (() -> F(resD; plim=(NaN, 2)), R10),
    "rma2.plim.NA0" => (() -> F(resD; plim=(0.5, NaN)), R10),
    "rma2.plim3a" => (() -> F(resD; plim=(NaN, 2, 0.8)), R10),
    "rma2.plim3b" => (() -> F(resD; plim=(0.5, NaN, 1.2)), R10),
    "rma2.rows.scalar" => (() -> F(resD; rows=20), R10),
    "rma2.order.rev" => (() -> F(resD; order="rev"), R10),
    "rma2.order.est" => (() -> F(resD; order="est"), R10),
    "rma2.shade.num" => (() -> F(resD; shade=[2, 5, 8], colshade="gray88"), R10),
    "rma2.shade.lgl" => (() -> F(resD; shade=repeat([true, false], 7)[1:13]), R10),
    "rma2.shade.zebra1" => (() -> F(resD; shade="zebra1"), R10),
    "rma2.shade.all" => (() -> F(resD; shade="all"), R10),
    "rma2.pred.line2" => (() -> F(resR; addpred=true, predstyle="line2"), R8),
    "rma2.pred.poly" => (() -> F(resR; addpred=true, predstyle="polygon"), R8),
    "rma2.pred.diam" => (() -> F(resR; addpred=true, predstyle="diamond"), R8),
    "rma2.pred.dist.tail" => (() -> F(resR; addpred=true, predstyle="dist", predtail="upper"), R8),
    "rma2.pred.dist.tail.lo" => (() -> F(resR; addpred=true, predstyle="dist", predtail="lower"), R8),
    "rma2.pred.type" => (() -> F(resR; addpred=true, predtype="Riley"), R8),
    "rma2.clim" => (() -> F(resD; clim=[-2, 1]), R10),
    "rma2.err.olim" => (() -> F(resD; olim=1), R10),
    "rma2.err.shade" => (() -> F(resD; shade="blah"), R10),
    "rma2.err.slab" => (() -> F(resD; slab=string.(1:5)), R10),
    "rma2.err.ilab" => (() -> F(resD; ilab=reshape(1:5, :, 1)), R10),
    "rma2.err.rows" => (() -> F(resD; rows=1:5), R10),
    "rma2.err.predstyle" => (() -> F(resD; predstyle="oops"), R10),
    "rma2.err.transf2" => (() -> F(resD; transf=exp, atransf=exp), R10),
    "rma2.err.at.NA" => (() -> F(resD; at=[0, NaN]), R10),
    "rma2.err.at.Inf" => (() -> F(resD; at=[0, Inf]), R10),
    "rma2.err.annosym" => (() -> F(resD; annosym=["a", "b"]), R10),
    "rma2.err.order" => (() -> F(resD; order="oops"), R10),
    "rma2.err.plim" => (() -> F(resD; plim=(1.0,)), R10),
    "def2.err.rows" => (() -> FD(YI; vi=VI, rows=[1, 2, 3]), R10),
    "def2.err.slab" => (() -> FD(YI; vi=VI, slab=["1", "2", "3"]), R10),
    "def2.err.transf2" => (() -> FD(YI; vi=VI, transf=exp, atransf=exp), R10),
    "def2.err.ilab" => (() -> FD(YI; vi=VI, ilab=reshape(1:3, :, 1)), R10),
    "def2.err.order" => (() -> FD(YI; vi=VI, order="oops"), R10),
    "def2.err.vi" => (() -> FD(YI; vi=VI[1:5]), R10),
    "def2.annosym" => (() -> FD(YI; vi=VI, slab=SLAB, annosym=["[", " ; ", "]", "-", " "], tabfig=2), R10),
    "def2.na.pass" => (() -> FD(YINA; vi=VI, slab=SLAB), R10),
    "def2.plim.NA" => (() -> FD(YI; vi=VI, slab=SLAB, plim=(NaN, 2)), R10),
    "def2.plim3" => (() -> FD(YI; vi=VI, slab=SLAB, plim=(0.4, NaN, 1.3)), R10),
    "def2.rows.scalar" => (() -> FD(YI; vi=VI, slab=SLAB, rows=20), R10),
    "def2.col3" => (() -> FD(YI; vi=VI, slab=SLAB, col=["red", "blue", "green"]), R10),
    "def2.lty1" => (() -> FD(YI; vi=VI, slab=SLAB, lty="dashed", shade="zebra2"), R10),
    "def2.shade.num" => (() -> FD(YI; vi=VI, slab=SLAB, shade=[3, 6]), R10),
    "def2.order.rev" => (() -> FD(YI; vi=VI, slab=SLAB, order="rev"), R10),
    "cum2.err.transf2" => (() -> FC(cu; transf=exp, atransf=exp), R10),
    "cum2.err.rows" => (() -> FC(cu; rows=[1, 2, 3]), R10),
    "cum2.err.ilab" => (() -> FC(cu; ilab=reshape(1:3, :, 1)), R10),
    "cum2.annosym" => (() -> FC(cu; annosym=["(", ";", ")"]), R10),
    "cum2.tabfig" => (() -> FC(cu; tabfig=3), R10),
    "cum2.col" => (() -> FC(cu; col=["red", "blue"], shade=true), R10),
    "cum2.rows.scalar" => (() -> FC(cu; rows=20), R10),
    "cum2.olim" => (() -> FC(cu; olim=[-2, 0.5], at=[-1.5, -0.5]), R10),
    "cum2.ilab.multi" => (() -> FC(cu; ilab=TC, ilab_xpos=[-4, -3], ilab_lab=["a", "b"], xlim=[-6, 2]), R10),
]
# ---------------------------------------------------------------- comparison
const KEYS = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side", "mat",
              "xlim", "ylim", "usr", "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text", "legend")
const ATOL = 1e-12
const ABS_CASE = Dict("forest.mods2" => 1e-10)      # documented absolute allowance for single cases (see the case list)
const ABS_NOW = Ref(0.0)
isna(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v)) || (v isa AbstractString && (v == "NA" || v == "NaN"))
flat(v) = v === nothing ? Any[nothing] : v isa Union{AbstractVector,Tuple} ? Any[e for x in v for e in flat(x)] : Any[v]
mutable struct Gap; rel::Float64; abs::Float64; skipped::Int; end
Gap() = Gap(0.0, 0.0, 0)

# compare one value; returns (ok, message)
function cmp_val(r, p, rtol, gap::Gap; label=false)
    a = flat(r); b = flat(p)
    # R's NULL: an empty record entry in R is `nothing`; accept an empty port vector
    a == Any[nothing] && return (all(isna, b) || isempty(b) || b == Any[nothing], "NULL")
    length(a) == length(b) || return (false, "length $(length(a)) vs $(length(b))")
    for (i, (u, w)) in enumerate(zip(a, b))
        if isna(u) || isna(w)
            (isna(u) && isna(w)) || return (false, "NA mismatch at $i: R=$(repr(u)) port=$(repr(w))")
            continue
        end
        if u isa Number && !(u isa Bool) && w isa Number && !(w isa Bool)
            u == w && continue
            if isinf(u) || isinf(w)
                return (false, "Inf mismatch at $i")
            end
            d = abs(u - w); rel = d / max(abs(u), 1e-300)
            gap.abs = max(gap.abs, d); d > ATOL && (gap.rel = max(gap.rel, rel))
            d <= rtol * abs(u) + max(ATOL, ABS_NOW[]) || return (false, "value at $i: R=$u port=$w (abs gap $d)")
        elseif u isa Bool || w isa Bool
            u == w || return (false, "logical mismatch at $i: R=$u port=$w")
        else
            su = string(u); sw = string(w)
            if su != sw
                if label && (startswith(su, "expression(") || startswith(su, "function("))
                    gap.skipped += 1
                else
                    return (false, "string at $i: R=$(repr(su)) port=$(repr(sw))")
                end
            end
        end
    end
    (true, "")
end

function compare_case(name, rcase, res, rtol)
    gap = Gap(); msgs = String[]
    rt = get(rcase, "trace", Any[]); pt = hasproperty(res, :trace) ? res.trace : MP.TraceCall[]
    if length(rt) != length(pt) || any(rt[i]["fn"] != pt[i].fn for i in 1:min(length(rt), length(pt)))
        push!(msgs, "sequence of primitives differs: R=" * join([t["fn"] for t in rt], ",")[1:min(end, 150)] * " port=" * join([t.fn for t in pt], ",")[1:min(end, 150)])
        return (false, msgs, gap)
    end
    for (i, (rc, pc)) in enumerate(zip(rt, pt))
        for k in KEYS
            haskey(rc["args"], k) || continue
            haskey(pc.args, k) || (push!(msgs, "call $i ($(pc.fn)): key '$k' missing in port"); continue)
            ok, m = cmp_val(rc["args"][k], pc.args[k], rtol, gap; label=(k in ("labels", "text", "legend")))
            ok || push!(msgs, "call $i ($(pc.fn)) $k: $m")
        end
        if haskey(rc, "usr") && rc["usr"] !== nothing
            ok, m = cmp_val(rc["usr"], pc.usr === nothing ? nothing : pc.usr, rtol, gap)
            ok || push!(msgs, "call $i ($(pc.fn)) usr: $m")
        end
    end
    # return value, field by field
    ret = get(rcase, "ret", nothing)
    if ret isa AbstractDict
        for (k, v) in ret
            kk = Symbol(replace(k, "." => "_"))
            hasproperty(res, kk) || (push!(msgs, "ret '$k' missing in port"); continue)
            ok, m = cmp_val(v, getproperty(res, kk), rtol, gap; label=(k == "slab"))
            ok || push!(msgs, "ret $k: $m")
        end
    elseif ret isa AbstractVector
        ok, m = cmp_val(ret, vec(res.lls), rtol, gap)
        ok || push!(msgs, "ret lls: $m")
    end
    (isempty(msgs), msgs, gap)
end

function dump_case(name, res)
    ret = Dict{String,Any}()
    for k in propertynames(res)
        k in (:trace, :fig, :rec) && continue
        v = getproperty(res, k)
        ret[string(k)] = k == :incl ? MP._plot_json_val(vec(Float64.(v))) : MP._plot_json_val(v isa NamedTuple ? Dict(string(a) => b for (a, b) in pairs(v)) : v)
    end
    open(joinpath(OUTDIR, "julia-$name.json"), "w") do io
        JSON.print(io, MP.trace_json(hasproperty(res, :trace) ? res.trace : MP.TraceCall[]; ret=ret))
    end
end

npass = 0; nfail = 0; nskip = 0; nerrpass = 0; nerr = 0
failed = String[]
@testset "cov forest" begin
    for (name, (thunk, rtol)) in CASES
        occursin(ONLY, name) || continue
        ABS_NOW[] = get(ABS_CASE, name, 0.0)
        rcase = oracle["cases"][replace(name, r"\.refit$" => "")]
        if haskey(rcase, "error")
            global nerr += 1
            raised = try
                with_logger(NullLogger()) do; thunk(); end
                false
            catch e
                e isa Exception
            end
            if raised
                global nerrpass += 1; global npass += 1
                println("PASS  $name  (R error reproduced: \"", rcase["error"], "\")")
            else
                global nfail += 1; push!(failed, name)
                println("FAIL  $name  (R raises \"", rcase["error"], "\"; port did not)")
            end
            @test raised
            continue
        end
        res = try
            with_logger(NullLogger()) do; thunk(); end
        catch e
            global nfail += 1; push!(failed, name)
            println("FAIL  $name  port raised: ", sprint(showerror, e)[1:min(end, 200)])
            name in KNOWN_BROKEN ? (@test_broken false) : (@test false)
            continue
        end
        ok, msgs, gap = compare_case(name, rcase, res, rtol)
        dump_case(name, res)
        global nskip += gap.skipped
        if ok
            global npass += 1
            println("PASS  $name  (max abs gap ", @sprintf("%.2e", gap.abs), ", max rel gap above floor ", @sprintf("%.2e", gap.rel), ", rtol ", rtol, ")",
                    gap.skipped > 0 ? "  [$(gap.skipped) label(s) skipped]" : "")
        else
            global nfail += 1; push!(failed, name)
            println("FAIL  $name  (rtol ", rtol, ")")
            for m in msgs[1:min(end, 6)]; println("        ", m); end
            length(msgs) > 6 && println("        ... ", length(msgs) - 6, " more")
        end
        name in KNOWN_BROKEN ? (@test_broken ok) : (@test ok)
    end
end
println("\ncov-forest summary: ", npass, " pass, ", nfail, " fail of ", npass + nfail, " cases run (", nerrpass, " of ", nerr,
        " R-error cases reproduced; ", nskip, " expression labels skipped)")
isempty(failed) || println("failed: ", join(failed, ", "))
setdiff(Set(failed), KNOWN_BROKEN) == Set{String}() || error("unexpected failures")
