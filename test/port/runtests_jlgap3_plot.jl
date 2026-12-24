# SPDX-License-Identifier: GPL-2.0-only
# Plot family against fresh R 5.3-4 output: forest() / addpoly() with a predictive distribution (predstyle "dist" and
# "shade", preddist, predlim, predtail), `tabfig` and `fonts`, weights and orderings, funnel() of trim-and-fill fits, with
# a legend and with sample sizes read from the fit, labbe() for person-time measures and rma.mh / rma.peto fits,
# llplot("GEN"), gosh() with random subsets, plot() of gosh / influence / profile results, plot(qqplot = true) and
# qqnorm() with the simulated envelope.
# Oracles: oracle_jlgap3_plot/oracle-jlgap3-plot.json (make_jlgap3_plot.R) and oracle-jlgap3-plot2.json
# (make_jlgap3_plot2.R); both record every graphics call of R's plot functions. Data sets: dat.raudenbush1985,
# dat.egger2001, dat.mcdaniel1994 (rows 1 to 30), dat.hart1999, dat.konstantopoulos2011 (rows 1 to 40).
# Tolerance: rtol 1e-10 (atol 1e-12) for every number; colours, line types and labels as exact strings.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlgap3_plot.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const RNG = MP.RRngCore

const O1 = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap3_plot", "oracle-jlgap3-plot.json"))
const O2 = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap3_plot", "oracle-jlgap3-plot2.json"))
quiet(f) = with_logger(f, NullLogger())
fl(v) = Float64[float(z) for z in (v isa AbstractVector ? v : [v])]
const RTOL = 1e-10
const ATOL = 1e-12
# the two labbe() cases of the rma.glmm fit with model "CM.EL" inherit the gap of that fit to R (the estimate agrees to
# about 1e-8). ci = true / pi = true are not compared for this fit: the regions use the standard error, which R's CM.EL
# fit does not reproduce itself beyond about 1 percent (POSSIBLE-R-ISSUES.md); measured here: 1.4e-4 absolute on a scale of 14.
# The goldens were made by R on macOS arm64. Two of R's own results differ on x86-64 Linux, because dnorm(), qnorm() and
# dbinom() are compiled code whose last bit follows the platform: the colour at one end of the shaded prediction interval
# of case A.fd.shade, and the random subsets of gosh() for two of the five seeds below. The code here follows R on each
# of the two platforms, so on x86-64 Linux these are compared with what R gives there (platform-linux_x86_64.json, made
# with base R by make_platform.R; platform-darwin_aarch64.json is the same script on macOS arm64).
const LINUX_X86 = Sys.islinux() && Sys.ARCH === :x86_64
const PLAT_MAC = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap3_plot", "platform-darwin_aarch64.json"))
const PLAT = LINUX_X86 ? JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap3_plot", "platform-linux_x86_64.json")) : PLAT_MAC
const RT_CASE = Dict("L.glmm.cmel" => 1e-6, "L.glmm.cmel.opts" => 1e-6)

# ---------------------------------------------------------------- fits (as in the two R scripts)
rb = load_dataset("dat.raudenbush1985")
RSLAB = [string(a, " ", Int(y)) for (a, y) in zip(rb.author, rb.year)]
RYI = Float64.(rb.yi); RVI = Float64.(rb.vi); WEEKS = Float64.(rb.weeks)
rD = quiet(() -> rma_uni(RYI, RVI; method="DL", slab=RSLAB, measure="SMD"))
rK = quiet(() -> rma_uni(RYI, RVI; method="DL", test="knha", slab=RSLAB, measure="SMD"))
rM = quiet(() -> rma_uni(RYI, RVI; mods="~ weeks", data=(weeks=WEEKS,), method="DL", slab=RSLAB, measure="SMD"))
eg = load_dataset("dat.egger2001")
ESLAB = String.(eg.study)
ECNT = (ai=eg.ai, n1i=eg.n1i, ci=eg.ci, n2i=eg.n2i)
eO = quiet(() -> rma_uni(; ECNT..., measure="OR", method="DL", slab=ESLAB))
eMH = quiet(() -> rma_mh(; ECNT..., measure="OR", slab=ESLAB))
eRR = quiet(() -> rma_mh(; ECNT..., measure="RR", slab=ESLAB))
ePT = quiet(() -> rma_peto(; ECNT..., slab=ESLAB))
mcd = load_dataset("dat.mcdaniel1994")
mc = quiet(() -> escalc("ZCOR"; ri=mcd.ri[1:30], ni=mcd.ni[1:30]))
mZ = quiet(() -> rma_uni(:yi, :vi; data=mc, method="DL"))
ht = load_dataset("dat.hart1999")
hfit(m) = quiet(() -> rma_uni(; x1i=ht.x1i, t1i=ht.t1i, x2i=ht.x2i, t2i=ht.t2i, measure=m, method="DL"))
hIRR = hfit("IRR"); hIRD = hfit("IRD"); hIRSD = hfit("IRSD")
hMH = quiet(() -> rma_mh(; x1i=ht.x1i, t1i=ht.t1i, x2i=ht.x2i, t2i=ht.t2i, measure="IRR"))
nw7 = load_dataset("dat.nielweise2007")
gC = quiet(() -> rma_glmm(; ai=nw7.ai, n1i=nw7.n1i, ci=nw7.ci, n2i=nw7.n2i, measure="OR", model="CM.EL", control=(dnchgcalc="dnoncenhypergeom",)))
tf = quiet(() -> trimfill(eO)); tfR = quiet(() -> trimfill(rD; estimator="R0")); tfL = quiet(() -> trimfill(rD; side="left"))

@testset "fits agree with R" begin
    for (nm, g) in ("rD" => rD, "rM" => rM, "eO" => eO, "mZ" => mZ, "hIRR" => hIRR, "hIRD" => hIRD, "hIRSD" => hIRSD)
        @test g.beta ≈ fl(O1["est"][nm]["beta"]) rtol=1e-10
        @test g.tau2 ≈ O1["est"][nm]["tau2"] rtol=1e-10 atol=1e-14
        @test g.k == O1["est"][nm]["k"]
    end
    for (nm, g) in ("tf" => tf, "tfR" => tfR, "tfL" => tfL)
        @test g["k0"] == O1["est"][nm]["k0"]
        @test g["fit"].beta ≈ fl(O1["est"][nm]["beta"]) rtol=1e-10
    end
end

# ---------------------------------------------------------------- comparison, part 1 (rule of runtests_funnel_llplot_labbe.jl)
const KEYS1 = ("xlab", "ylab", "main", "x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v",
               "at", "side", "xlim", "ylim", "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text",
               "legend", "cex")
isna(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v)) || (v isa AbstractString && (v == "NA" || v == "NaN"))
flat(v) = v === nothing ? Any[nothing] : v isa Union{AbstractVector,Tuple} ? Any[e for x in v for e in flat(x)] : Any[v]

function cmp_val(r, p, rtol)
    if r isa AbstractDict && get(r, "thinned", false) == true      # the oracle kept 101 elements of a long vector
        b = flat(p)
        length(b) == r["n"] || return (false, "length $(r["n"]) vs $(length(b))")
        return cmp_val(r["v"], b[Int.(r["i"])], rtol)
    end
    a = flat(r); b = flat(p)
    a == Any[nothing] && return (all(isna, b) || isempty(b) || b == Any[nothing], "NULL")
    length(a) == length(b) || return (false, "length $(length(a)) vs $(length(b))")
    for (i, (u, w)) in enumerate(zip(a, b))
        if isna(u) || isna(w)
            (isna(u) && isna(w)) || return (false, "NA mismatch at $i: R=$(repr(u)) jl=$(repr(w))")
        elseif u isa Number && !(u isa Bool) && w isa Number && !(w isa Bool)
            (isinf(u) || isinf(w)) && (u == w || return (false, "Inf mismatch at $i"); continue)
            abs(u - w) <= rtol * abs(u) + ATOL || return (false, "value at $i: R=$u jl=$w")
        elseif u isa Bool || w isa Bool
            u == w || return (false, "logical mismatch at $i: R=$u jl=$w")
        else
            string(u) == string(w) || return (false, "string at $i: R=$(repr(string(u))) jl=$(repr(string(w)))")
        end
    end
    (true, "")
end

function compare_case(rcase, res, rtol)
    msgs = String[]
    rt = rcase["trace"]; pt_ = res.trace
    if length(rt) != length(pt_) || any(rt[i]["fn"] != pt_[i].fn for i in eachindex(rt))
        push!(msgs, "sequence of calls differs: R=" * join([t["fn"] for t in rt], ",") * " jl=" * join([t.fn for t in pt_], ","))
        return msgs
    end
    for (i, (rc, pc)) in enumerate(zip(rt, pt_))
        ra = rc["args"]; pa = pc.args
        n = haskey(ra, "x") ? length(flat(ra["x"])) : 0
        permr = permp = nothing
        if pc.fn == "points" && n > 1 && haskey(ra, "y")           # points of equal size may be drawn in another order
            fv(v) = Float64[e isa Number ? float(e) : Inf for e in flat(v)]
            permr = sortperm(collect(zip(fv(ra["x"]), fv(ra["y"]))))
            permp = sortperm(collect(zip(fv(pa["x"]), fv(pa["y"]))))
        end
        for k in KEYS1
            haskey(ra, k) || continue
            haskey(pa, k) || (push!(msgs, "call $i ($(pc.fn)): '$k' missing"); continue)
            rv = ra[k]; pv = pa[k]
            if permr !== nothing && length(flat(rv)) == n && length(flat(pv)) == n
                rv = flat(rv)[permr]; pv = flat(pv)[permp]
            end
            ok, m = cmp_val(rv, pv, rtol)
            ok || push!(msgs, "call $i ($(pc.fn)) $k: $m")
        end
    end
    msgs
end

F(res; kw...) = forest(res; draw=false, kw...)
fo(res; kw...) = (r = MP.Recorder(); MP.forest_trace(res; rec=r, addfit=false, ylim=[-4, res.k + 3], kw...); r)
fd() = (r = MP.Recorder(); MP.forest_default_trace(RYI; vi=RVI, measure="SMD", rec=r, ylim=[-4, 22]); r)
tr(r) = (trace=r.calls,)
FN(x; kw...) = funnel(x; draw=false, kw...)
LB(x; kw...) = labbe(x; draw=false, kw...)
XS = MP._plot_seq(-1.0, 1.0, 301)
YS = [MP._plot_dnorm_r(x, 0.1, 0.2) + 0.5 * MP._plot_dnorm_r(x, -0.3, 0.1) for x in XS]
ppoints(n) = [(i - 0.5) / n for i in 1:n]
DRAWS = [0.08 + 0.19 * MP._plot_qnorm(p) for p in ppoints(400)]
DRAWS2 = [-0.2 + 0.5 * MP._plot_qnorm(p) for p in ppoints(300)]
PO = quiet(() -> predict(eO))
RBD = (yi=RYI, vi=RVI, weeks=WEEKS, lt=repeat(["solid", "dashed"], 10)[1:19], cl=repeat(["black", "red", "blue"], 7)[1:19])

CASES1 = Pair{String,Function}[
    "F.dist" => () -> F(rD; predstyle="dist"),
    "F.dist.exp" => () -> F(eO; predstyle="dist", transf=exp),
    "F.dist.exp.predlim" => () -> F(eO; predstyle="dist", transf=exp, predlim=[0.1, 4]),
    "F.dist.atransf.predlim" => () -> F(eO; predstyle="dist", atransf=exp, predlim=[-2, 1.5]),
    "F.dist.ztor" => () -> F(mZ; predstyle="dist", transf=transf_ztor, predlim=[-0.3, 0.8]),
    "F.shade.tanh" => () -> F(mZ; predstyle="shade", transf=tanh),
    "F.dist.tail" => () -> F(rD; predstyle="dist", predtail="<0"),
    "F.dist.knha" => () -> F(rK; predstyle="dist", predlim=[-0.6, 0.8]),
    "F.preddist.list" => () -> F(rD; predstyle="dist", preddist=(XS, YS)),
    "F.preddist.list.pi" => () -> F(rD; predstyle="shade", preddist=(x=XS, y=YS, pi_lb=-0.5, pi_ub=0.6, level=90)),
    "F.preddist.draws" => () -> F(rD; predstyle="dist", preddist=DRAWS),
    "F.preddist.draws.exp" => () -> F(eO; predstyle="dist", preddist=DRAWS2, transf=exp),
    "F.weights" => () -> F(rD; showweights=true),
    "F.weights.diag" => () -> F(rM; showweights="diagonal", order="prec"),
    "F.weights.mh" => () -> F(eMH; showweights=true, order="obs"),
    "F.weights.rowsum.err" => () -> F(rD; showweights="rowsum"),
    "F.weights.num.err" => () -> F(rD; showweights=2),
    "F.order.absresid" => () -> F(rM; order="abs.resid", shade=[1.0, 4.0, 9.0]),
    "F.order.vi" => () -> F(rD; order="vi", shade="zebra2"),
    "F.order.rev" => () -> F(eO; order="rev", shade="all"),
    "F.tabfig1" => () -> F(rD; tabfig=1),
    "F.tabfig2" => () -> F(rM; tabfig=2, showweights=true),
    "F.tabfig3" => () -> F(eO; tabfig=3, atransf=exp, addpred=true),
    "F.fonts" => () -> F(rD; fonts=["sans", "mono"]),
    "F.fonts.named" => () -> F(rD; fonts=["serif" => 2, "mono" => 1, "sans" => 3], ilab=reshape(WEEKS, :, 1), ilab_xpos=-1.2),
    "F.plogis.err" => () -> F(rD; predstyle="dist", transf=x -> x^3),
    "FD.tabfig1" => () -> forest(RYI, RVI; draw=false, measure="SMD", tabfig=1),
    "FD.tabfig3.w" => () -> forest(RYI, RVI; draw=false, measure="SMD", tabfig=3, showweights=true, slab=RSLAB),
    "FC.tabfig2" => () -> forest(cumul(rD); draw=false, tabfig=2),
    "A.def.dist" => () -> (r = fo(rD); addpoly([0.1]; sei=[0.05], pi_lb=[-0.3], pi_ub=[0.5], pi_se=0.2, rows=-1, predstyle="dist", mlab="Custom", rec=r); tr(r)),
    "A.def.nose.err" => () -> (r = fo(rD); addpoly([0.1]; sei=[0.05], pi_lb=[-0.3], pi_ub=[0.5], rows=-1, predstyle="dist", rec=r); tr(r)),
    "A.def.shade.exp" => () -> (r = fo(eO; transf=exp); addpoly([PO.pred[1]]; sei=[PO.se[1]], pi_lb=[PO.pi_lb[1]], pi_ub=[PO.pi_ub[1]], pi_se=PO.pi_se[1], rows=-1, predstyle="shade", rec=r); tr(r)),
    "A.def.preddist" => () -> (r = fo(rD); addpoly([0.05]; ci_lb=[-0.1], ci_ub=[0.2], rows=-1, predstyle="dist", preddist=(XS, YS), rec=r); tr(r)),
    "A.def.preddist.draws" => () -> (r = fo(rD); addpoly([0.05]; ci_lb=[-0.1], ci_ub=[0.2], rows=-1, predstyle="shade", preddist=DRAWS, rec=r); tr(r)),
    "A.rma.dist" => () -> (r = fo(rD); addpoly(rD; row=-1, predstyle="dist", rec=r); tr(r)),
    "A.rma.shade.tanh" => () -> (r = fo(mZ; transf=tanh); addpoly(mZ; row=-1, predstyle="shade", rec=r); tr(r)),
    "A.rma.dist.ztor.predlim" => () -> (r = fo(mZ; transf=transf_ztor); addpoly(mZ; row=-1, predstyle="dist", predlim=[-0.2, 0.7], rec=r); tr(r)),
    "A.pred.dist" => () -> (r = fo(rD); addpoly(predict(rD); rows=-1, predstyle="dist", rec=r); tr(r)),
    "A.pred.shade.exp" => () -> (r = fo(eO; atransf=exp); addpoly(predict(eO); rows=-1, predstyle="shade", rec=r); tr(r)),
    "A.pred.dist.knha" => () -> (r = fo(rD); addpoly(predict(rK; level=90); rows=-1, predstyle="dist", rec=r); tr(r)),
    "A.fd.dist" => () -> (r = fd(); addpoly(rD; row=-1, predstyle="dist", rec=r); tr(r)),
    "A.fd.shade" => () -> (r = fd(); addpoly([0.1]; sei=[0.05], pi_lb=[-0.3], pi_ub=[0.5], pi_se=0.2, rows=-1, predstyle="shade", rec=r); tr(r)),
    "A.tabfig" => () -> (r = fo(rD; tabfig=1); addpoly(rD; row=-1, addpred=true, rec=r); tr(r)),
    "FU.tf" => () -> FN(tf),
    "FU.tf.legend" => () -> FN(tf; legend=true),
    "FU.tf.opts" => () -> FN(tf; pch=17, pch_fill=2, col=["blue", "red"], bg=["blue", "white"], legend="topleft", level=[90, 95], shade=["white", "gray70"]),
    "FU.tfL" => () -> FN(tfL; yaxis="vinv", legend=true),
    "FU.tfR" => () -> FN(tfR; yaxis="seinv"),
    "FU.legend" => () -> FN(rD; legend=true, label="out"),
    "FU.legend.mods" => () -> FN(rM; legend=(x="topright", cex=0.8), level=[90, 95, 99], shade=["white", "gray55", "gray75"]),
    "FU.ni.or" => () -> FN(eO; yaxis="ni"),
    "FU.sqrtninv.mh" => () -> FN(eMH; yaxis="sqrtninv", legend=true),
    "FU.lni.zcor" => () -> FN(mZ; yaxis="lni", atransf=transf_ztor),
    "L.irr" => () -> LB(hIRR; ci=true, pi=true, legend=true),
    "L.ird" => () -> LB(hIRD; pi=true, grid=true),
    "L.irsd" => () -> LB(hIRSD; ci=true, flip=true),
    "L.irr.exp" => () -> LB(hIRR; transf=exp, psize=1.2, lty=["solid", "dotted"]),
    "L.mh.irr" => () -> LB(hMH; ci=true),
    "L.mh.irr.pi" => () -> LB(hMH; pi=true),
    "L.mh.or.ci" => () -> LB(eMH; ci=true, legend=true),
    "L.mh.rr.pi" => () -> LB(eRR; pi=true),
    "L.peto" => () -> LB(ePT),
    "L.peto.pi" => () -> LB(ePT; pi=true),
    "L.or.all" => () -> LB(eO; ci=true, pi=true, grid=true, legend=true, add=0.5, to="all"),
    "L.glmm.cmel" => () -> LB(gC),
    "L.glmm.cmel.opts" => () -> LB(gC; legend=true, grid=true, flip=true, transf=exp),
    "FU.vec" => () -> FN(rD; pch=repeat([15, 17, 19], 7)[1:19], col=repeat(["red", "blue"], 10)[1:19], bg="white", back="white", hlines="gray80", label=3, legend=true),
    "FU.vec.mods" => () -> FN(rM; pch=repeat([21, 22], 10)[1:19], bg=repeat(["red", "blue", "green"], 7)[1:19], yaxis="vi", legend=true),
    "LL.gen" => () -> llplot("GEN"; yi=RYI, vi=RVI, draw=false),
    "LL.gen.opts" => () -> llplot("GEN"; yi=RYI, vi=RVI, xvals=200, scale=false, xlim=[-1, 1], refline=0.1, lwd=2, col="blue", draw=false),
    "LL.gen.data" => () -> llplot("GEN"; yi=:yi, vi=:vi, data=RBD, lty=:lt, col=:cl, xvals=150, draw=false),
    "LL.gen.sei" => () -> llplot("GEN"; yi=:yi, sei=sqrt.(RVI), data=RBD, lwd=collect(range(1, 3; length=19)), xvals=120, draw=false),
]

@testset "what funnel() returns and where the sample sizes come from" begin
    # R: funnel() of a trim-and-fill fit returns x, y, slab and fill; the labels are the fit's own plus "Filled 1", ...
    for (nm, t) in ("FU.tf" => tf, "FU.tfL" => tfL, "FU.tfR" => tfR)
        ret = O1["cases"][nm]["ret"]; g = quiet(() -> FN(t; yaxis=nm == "FU.tfL" ? "vinv" : nm == "FU.tfR" ? "seinv" : "sei"))
        @test g.x ≈ fl(ret["x"]) rtol=1e-10
        @test g.y ≈ fl(ret["y"]) rtol=1e-10
        @test g.slab == String.(ret["slab"])
        @test g.fill == Bool.(ret["fill"])
    end
    # R keeps attr(yi, "ni") of the escalc() call made by rma(measure=, ai=, ...): n1i + n2i here, ri's ni, t1i + t2i
    @test MP.fit_ni(eO) == Float64.(eg.n1i .+ eg.n2i)
    @test MP.fit_ni(mZ) == Float64.(mcd.ni[1:30])
    @test MP.fit_ni(tf["fit"])[1:eO.k] == Float64.(eg.n1i .+ eg.n2i)
    @test MP.fit_ni(rD) === nothing
    @test_throws ErrorException FN(rD; yaxis="ni")
    # the public funnel() of an rma.uni fit returns the recorded calls and the limits of the plot
    g = quiet(() -> FN(rD))
    @test g.trace isa Vector && g.refline == rD.beta[1] && g.ylim == [maximum(sqrt.(RVI)), 0.0]
    # the CM.EL fit behind the two labbe() cases
    @test gC.beta[1] ≈ O1["est"]["gC"]["beta"] rtol=1e-6
end

@testset "forest, addpoly, funnel, labbe, llplot vs R 5.3-4" begin
    @test Set(first.(CASES1)) == setdiff(Set(keys(O1["cases"])), ["LL.gen.subset.Rerror"])
    # llplot("GEN", subset = ...) stops in R 5.3-4 with "object 'id0' not found" (a slip in llplot.r, see
    # POSSIBLE-R-ISSUES.md); since JLGAP4 it stops with the same message here (it used to draw the subset)
    @test O1["cases"]["LL.gen.subset.Rerror"]["error"] == "object 'id0' not found"
    e_sub = try
        quiet(() -> llplot("GEN"; yi=:yi, vi=:vi, data=RBD, subset=1:10, xvals=50, xlim=[-1, 1], draw=false)); nothing
    catch e
        e
    end
    @test e_sub isa ErrorException && e_sub.msg == "object 'id0' not found"
    # the same call without subset, and the OR form with subset, still draw
    lall = quiet(() -> llplot("GEN"; yi=:yi, vi=:vi, data=RBD, xvals=50, xlim=[-1, 1], draw=false))
    @test size(lall.lls) == (length(lall.lls[:, 1]), 50)
    for (name, f) in CASES1
        rcase = O1["cases"][name]
        if name == "A.fd.shade" && Bool.(PLAT["shade"][name]["ends_min"]) == [true, true]
            # R on this platform: the density at both ends equals the smallest one, so the last of the 10000 rectangles
            # gets the lightest colour as well (on macOS arm64 only the first one does, as the golden has it)
            rcase = deepcopy(rcase)
            b = only(c for c in rcase["trace"] if c["fn"] == "rect" && get(c["args"], "border", nothing) isa AbstractVector && length(c["args"]["border"]) == 10000)["args"]["border"]
            b[end] = b[1]
        end
        @testset "$name" begin
            if haskey(rcase, "error")
                err = try
                    quiet(f); nothing
                catch e
                    e
                end
                err === nothing && println("  $name: no error, R: ", rcase["error"])
                @test err !== nothing && occursin(rcase["error"], sprint(showerror, err))
                continue
            end
            res = try
                quiet(f)
            catch e
                println("  $name: threw ", first(sprint(showerror, e), 300))
                nothing
            end
            @test res !== nothing
            res === nothing && continue
            msgs = compare_case(rcase, res, get(RT_CASE, name, RTOL))
            isempty(msgs) || foreach(m -> println("  $name: ", first(m, 400)), first(msgs, 6))
            @test isempty(msgs)
        end
    end
end

# ---------------------------------------------------------------- part 2 (rule of runtests_plot_rma_gosh_qq.jl)
const C2 = O2["cases"]
num(v) = (v === nothing || v == "NA" || v == "NaN") ? NaN : v == "Inf" ? Inf : v == "-Inf" ? -Inf : Float64(v)
nums(v) = Float64[num(e) for e in (v isa AbstractVector ? v : [v])]
function cmpv(r, p, what, errs; rtol=RTOL)
    rv = r isa AbstractVector ? r : [r]
    pv = p isa AbstractVector ? collect(p) : [p]
    length(rv) == length(pv) || (push!(errs, "$what: length $(length(rv)) vs $(length(pv))"); return)
    for (a, b) in zip(rv, pv)
        if a isa AbstractString && !(a in ("NA", "NaN", "Inf", "-Inf"))
            m = match(r"^expression\(\"([^\"]*)\"\)$", a)          # R: expression("text") is drawn as the text
            m === nothing || (a = m.captures[1])
            string(b) == a || push!(errs, "$what: R $(repr(a)) vs $(repr(b))")
        elseif a === nothing
            (b === nothing || b === missing || (b isa AbstractFloat && isnan(b))) || push!(errs, "$what: R NULL vs $b")
        else
            x = num(a isa Bool ? Float64(a) : a)
            y = b isa Bool ? Float64(b) : b isa Real ? float(b) : (b === missing || b === nothing) ? NaN : nothing
            y === nothing && (push!(errs, "$what: R $x vs $(repr(b))"); continue)
            (isnan(x) && isnan(y)) || x == y || abs(x - y) <= ATOL + rtol * abs(x) || push!(errs, "$what: R $x vs $y")
        end
    end
end
const KEYS2 = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side", "mat",
               "xlim", "ylim", "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text", "legend",
               "main", "xlab", "ylab")
function cmp_trace(rt, pt; fns=nothing)
    errs = String[]
    pfn = [c.fn for c in pt]
    if fns !== nothing
        pfn == fns || return ["all calls: R $(join(fns, ",")) vs $(join(pfn, ","))"]
        pt = pt[end-length(rt)+1:end]; pfn = [c.fn for c in pt]
    end
    rfn = [t["fn"] for t in rt]
    rfn == pfn || return ["calls: R $(join(rfn, ",")) vs $(join(pfn, ","))"]
    for (i, (rc, pc)) in enumerate(zip(rt, pt))
        w = "$i:$(rc["fn"])"
        for k in (rc["fn"] == "pairs" ? (KEYS2..., "cex") : KEYS2)
            haskey(rc["args"], k) || continue
            haskey(pc.args, k) || (push!(errs, "$w: '$k' missing"); continue)
            cmpv(flat(rc["args"][k]), flat(pc.args[k]), "$w.$k", errs)
        end
        if get(rc, "usr", nothing) !== nothing
            pc.usr === nothing ? push!(errs, "$w: usr missing") : cmpv(rc["usr"], pc.usr, "$w.usr", errs)
        end
    end
    errs
end

@testset "gosh, random subsets (R's generator)" begin
    # `refit`: the numbers of one subset (a row of `incl`), used where R draws other subsets on this platform
    function gcmp(name, g; refit=nothing)
        ref = O2["gosh"][name]; errs = String[]
        mac = Int.(PLAT_MAC["gosh"][name]["incl"]); here = Int.(PLAT["gosh"][name]["incl"])
        # the base R statements of make_platform.R give the subsets of metafor's gosh() on the platform of the golden
        mac == Int.(nums(ref["incl"])) || push!(errs, "make_platform.R does not give the subsets of the golden")
        if here != mac
            # R draws other subsets here (rand.rD and rand.par on x86-64 Linux): the subsets must be R's from this
            # platform, exactly; R's numbers for them are not stored, so each row is compared with `refit` of its subset
            vec(Int.(g.incl)) == here || push!(errs, "incl: not the subsets R draws on this platform")
            Float64.(g.res[:k]) == Float64.(vec(sum(g.incl; dims=2))) || push!(errs, "res.k is not the size of the subsets")
            all(g.fit) || push!(errs, "fit")
            for i in axes(g.incl, 1)
                f = refit(vec(g.incl[i, :]))
                for (col, v) in (:estimate => f.est, :tau2 => f.tau2, :QE => f.Q, :I2 => f.I2, :H2 => f.H2, :tau => sqrt(f.tau2))
                    isapprox(g.res[col][i], v; rtol=1e-12, atol=1e-14) || push!(errs, "res.$col row $i: $(g.res[col][i]) vs $v")
                end
            end
            isempty(errs) || println(name, ": ", join(errs[1:min(end, 6)], " | "))
            return isempty(errs)
        end
        pk = collect(keys(g.res))
        for col in collect(keys(ref["res"]))
            Symbol(col) in pk || (push!(errs, "column $col missing"); continue)
            cmpv(ref["res"][col], Float64.(g.res[Symbol(col)]), "res.$col", errs)
        end
        cmpv(nums(ref["incl"]), vec(Float64.(g.incl)), "incl", errs; rtol=0.0)
        cmpv(Float64.(ref["fit"]), Float64.(g.fit), "fit", errs; rtol=0.0)
        isempty(errs) || println(name, ": ", join(errs[1:min(end, 6)], " | "))
        isempty(errs)
    end
    # R's closed form for one subset of a DL fit without moderators (R/misc.func.hidden.profile.r, the branch gosh() uses)
    function refD(sel)
        yi = RYI[sel]; vi = RVI[sel]; k = length(yi); wi = 1 ./ vi; sumwi = sum(wi); est = sum(wi .* yi) / sumwi
        Q = 0.0; I2 = 0.0; H2 = 1.0; tau2 = 0.0
        if k > 1
            Q = sum(wi .* (yi .- est) .^ 2); I2 = max(0, 100 * (Q - (k - 1)) / Q); H2 = Q / (k - 1)
            tau2 = max(0, (Q - (k - 1)) / (sumwi - sum(wi .^ 2) / sumwi)); wi = 1 ./ (vi .+ tau2); est = sum(wi .* yi) / sum(wi)
        end
        (est=est, Q=Q, I2=I2, H2=H2, tau2=tau2)
    end
    @test gcmp("rand.rD", quiet(() -> gosh(rD; subsets=250, progbar=false, seed=2718)); refit=refD)
    @test gcmp("rand.rM", quiet(() -> gosh(rM; subsets=150, progbar=false, seed=31)))
    @test gcmp("rand.eMH", quiet(() -> gosh(eMH; subsets=120, progbar=false, seed=5)))
    @test gcmp("rand.ePT", quiet(() -> gosh(ePT; subsets=100, progbar=false, seed=6)))
    # parallel = "multicore" gives the same subsets and fits in R; here the closed-form fits run on Julia's threads
    # (this file is run with JULIA_NUM_THREADS=2) and give the same numbers, also for all 2^9 - 1 subsets
    @test gcmp("rand.par", quiet(() -> gosh(rD; subsets=60, progbar=false, seed=9, parallel="multicore", ncpus=2)); refit=refD)
    r9t = quiet(() -> rma_uni(RYI[1:9], RVI[1:9]; method="DL", measure="SMD"))
    ga = quiet(() -> gosh(r9t; progbar=false)); gb = quiet(() -> gosh(r9t; progbar=false, ncpus=2))
    @test isequal(ga.res, gb.res) && ga.incl == gb.incl
    @test_throws ArgumentError gosh(rD; progbar=false, parallel="multicore", ncpus=0)
end

r9 = quiet(() -> rma_uni(RYI[1:9], RVI[1:9]; mods="~ weeks", data=(weeks=WEEKS[1:9],), method="DL", measure="SMD"))
r9i = quiet(() -> rma_uni(RYI[1:9], RVI[1:9]; method="DL", measure="SMD"))
g9 = quiet(() -> gosh(r9; progbar=false)); g9i = quiet(() -> gosh(r9i; progbar=false))
infD = quiet(() -> influence(rD))
const PF = O2["profile"]
CASES2 = Pair{String,Function}[
    "PG.pairs" => () -> MP.plot_gosh(g9),
    "PG.pairs.out" => () -> MP.plot_gosh(g9; het="tau2", out=3, breaks=20.0),
    "PG.int" => () -> MP.plot_gosh(g9i; out=7, het="H2"),
    "PI.slab3" => () -> MP.plot_infl(infD; slab_style=3),
    "PI.slab3.min7" => () -> MP.plot_infl(infD; slab_style=3, minlength=7, plotinf=[1, 4], plotdfbs=true),
    "PP.multi" => () -> MP.plot_profile(PF),
    "PP.multi.opts" => () -> MP.plot_profile(PF; cline=true, pch=17, ylab="logLik", refline=false),
    "PR.qq" => () -> MP.plot_rma(rD; qqplot=true, qqnorm_kw=(seed=101,)),
    "PR.qq.mods" => () -> MP.plot_rma(rM; qqplot=true, qqnorm_kw=(seed=102,)),
    "PR.qq.mh" => () -> MP.plot_rma(eMH; qqplot=true),
    "PR.qq.peto" => () -> MP.plot_rma(ePT; qqplot=true),
    "Q.env" => () -> MP.qqnorm(rD; seed=77, draw=false),
    "Q.env.mods" => () -> MP.qqnorm(rM; seed=78, type=:rstudent, label="out", bonferroni=true, draw=false),
    "Q.env.raw" => () -> MP.qqnorm(eO; seed=79, smooth=false, reps=150, level=90, draw=false),
    "Q.mh.rstudent" => () -> MP.qqnorm(eMH; type=:rstudent, label=3, draw=false),
    "Q.peto.rstudent" => () -> MP.qqnorm(ePT; type=:rstudent, draw=false),
]

@testset "plot of gosh / influence / profile results, plot(qqplot), qqnorm vs R 5.3-4" begin
    @test Set(first.(CASES2)) == Set(keys(C2))
    for (name, f) in CASES2
        rc = C2[name]
        @testset "$name" begin
            res = try
                quiet(f)
            catch e
                println("  $name: threw ", first(sprint(showerror, e), 300))
                nothing
            end
            @test res !== nothing
            res === nothing && continue
            errs = cmp_trace(rc["trace"], res.trace; fns=haskey(rc, "fns") ? String.(rc["fns"]) : nothing)
            ret = get(rc, "ret", nothing)
            if ret isa AbstractDict
                cmpv(ret["x"], res.x, "ret.x", errs); cmpv(ret["y"], res.y, "ret.y", errs)
            end
            isempty(errs) || println("  $name: ", join(first.(errs[1:min(end, 6)], 300), " | "))
            @test isempty(errs)
        end
    end
end
