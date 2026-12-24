# SPDX-License-Identifier: GPL-2.0-only
# forest() and addpoly(): predstyle "dist" and "shade" (all transformations R supports), preddist, predlim with transf,
# predtail and the showweights variants, checked against R metafor 5.3-4.
# Oracle: oracle_forest_addpoly/oracle-forest-addpoly.json, made by oracle_forest_addpoly/make_forest_addpoly.R, which
# records every graphics call of R's forest.rma() and addpoly.*() (coordinates, labels, intervals, colours) on bundled
# datasets. Each Julia trace is compared call by call; long coordinate vectors are compared at the 101 positions the
# oracle keeps. Models are fitted with the DL estimator (closed form); rma.mv fits hold R's variance components fixed.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_forest_addpoly.jl

using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const OR = JSON.parsefile(joinpath(@__DIR__, "oracle_forest_addpoly", "oracle-forest-addpoly.json"))
const EST = OR["est"]; const INP = OR["inp"]
fl(v) = Float64[float(z) for z in v]

# ---------------------------------------------------------------- fits (as in make_forest_addpoly.R)
bcg = load_dataset("dat.bcg")
SLAB = ["T" * string(Int(t)) for t in bcg.trial]
dat = escalc("RR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg)
YI = dat.yi; VI = dat.vi
resD = rma_uni(YI, VI; method="DL", slab=SLAB, measure="RR")
resK = rma_uni(YI, VI; method="DL", test="knha", slab=SLAB, measure="RR")
res2 = rma_uni(YI[1:2], VI[1:2]; method="DL", test="knha", measure="RR")
rnd = String.(bcg.alloc) .== "random"
sub1 = rma_uni(YI[rnd], VI[rnd]; method="DL", measure="RR")
pr = predict(resD)
fit(s, m) = rma_uni(fl(INP["yi_$s"]), fl(INP["vi_$s"]); method="DL", measure=m)
resZ = fit("z", "ZCOR"); resP = fit("p", "PLO"); resA = fit("a", "PAS"); resH = fit("h", "AHW"); resT = fit("t", "ABT")
dk = load_dataset("dat.konstantopoulos2011")
dkd = (district=dk.district, school=dk.school, year=Float64.(dk.year))
mv1 = rma_mv(dk.yi, dk.vi; random=["~ 1 | district/school"], data=dkd, sigma2=fl(EST["mv1"]["sigma2"]), measure="SMD")
mv2 = rma_mv(dk.yi, dk.vi; mods="~ year", random=["~ 1 | district/school"], data=dkd, sigma2=fl(EST["mv2"]["sigma2"]), measure="SMD")
XS = MP._plot_seq(-2.0, 1.0, 401); YS = [exp(-0.5 * ((x + 0.7) / 0.35)^2) * (1 + 0.5 * x) for x in XS]; DRAWS = fl(INP["draws"])
pdl = (XS, YS)

const RT = 1e-10
fo(res; kw...) = (r = MP.Recorder(); MP.forest_trace(res; rec=r, slab=(res === resD || res === resK) ? SLAB : nothing,
                  addfit=false, ylim=[-3, res.k + 5], rows=3:(res.k + 2), labd(res)..., kw...); r)
tr(r) = (trace=r.calls,)
LAB = (xlab="Outcome", header=["Study", "Estimate [95% CI]"])
labd(res) = any(z -> z === res, (resZ, resP, resA, resH, resT)) ? LAB : (;)
F(res; kw...) = MP.forest_trace(res; slab=(res === resD || res === resK) ? SLAB : nothing, labd(res)..., kw...)
CASES = Pair{String,Function}[
    "F.dist" => () -> F(resD; predstyle="dist"),
    "F.dist.knha" => () -> F(resK; predstyle="dist"),
    "F.dist.exp" => () -> F(resD; predstyle="dist", transf=exp),
    "F.dist.predlim" => () -> F(resD; predstyle="dist", predlim=[-3, 2]),
    "F.dist.predlim.exp" => () -> F(resD; predstyle="dist", transf=exp, predlim=[0.05, 4]),
    "F.dist.predtail" => () -> F(resD; predstyle="dist", predtail="<-0.5"),
    "F.dist.predtail.num" => () -> F(resD; predstyle="dist", predtail=-0.3),
    "F.shade.predlim.exp" => () -> F(resD; predstyle="shade", transf=exp, predlim=[0.1, 4]),
    "F.shade.ztor" => () -> F(resZ; predstyle="shade", transf=transf_ztor),
    "F.dist.tanh" => () -> F(resZ; predstyle="dist", transf=tanh, predlim=[-0.3, 0.95]),
    "F.dist.ilogit" => () -> F(resP; predstyle="dist", transf=transf_ilogit),
    "F.shade.ilogit" => () -> F(resP; predstyle="shade", transf=transf_ilogit),
    "F.dist.ilogit.predlim" => () -> F(resP; predstyle="dist", transf=transf_ilogit, predlim=[0.05, 0.95]),
    "F.dist.iarcsin" => () -> F(resA; predstyle="dist", transf=transf_iarcsin),
    "F.shade.iarcsin" => () -> F(resA; predstyle="shade", transf=transf_iarcsin),
    "F.dist.iarcsin.predlim" => () -> F(resA; predstyle="dist", transf=transf_iarcsin, predlim=[0.1, 0.9]),
    "F.dist.iprobit" => () -> F(resP; predstyle="dist", transf=transf_iprobit, predlim=[0.2, 0.8]),
    "F.shade.iprobit" => () -> F(resP; predstyle="shade", transf=transf_iprobit),
    "F.dist.iahw" => () -> F(resH; predstyle="dist", transf=transf_iahw),
    "F.shade.iahw" => () -> F(resH; predstyle="shade", transf=transf_iahw),
    "F.dist.iahw.predlim" => () -> F(resH; predstyle="dist", transf=transf_iahw, predlim=[0.3, 0.95]),
    "F.dist.iabt" => () -> F(resT; predstyle="dist", transf=transf_iabt),
    "F.shade.iabt" => () -> F(resT; predstyle="shade", transf=transf_iabt),
    "F.dist.iabt.predlim" => () -> F(resT; predstyle="dist", transf=transf_iabt, predlim=[0.3, 0.95]),
    "F.err.badtransf" => () -> F(resD; predstyle="shade", transf=abs),
    "F.err.df1" => () -> F(res2; predstyle="dist"),
    "F.err.predlimlen" => () -> F(resD; predstyle="dist", predlim=[1]),
    "F.preddist.dist" => () -> F(resD; predstyle="dist", preddist=pdl),
    "F.preddist.shade" => () -> F(resD; predstyle="shade", preddist=pdl),
    "F.preddist.line" => () -> F(resD; addpred=true, preddist=pdl),
    "F.preddist.level" => () -> F(resD; predstyle="dist", preddist=(x=XS, y=YS, level=0.9)),
    "F.preddist.bounds" => () -> F(resD; predstyle="dist", preddist=(x=XS, y=YS, pi_lb=-1.5, pi_ub=0.1)),
    "F.preddist.predlim" => () -> F(resD; predstyle="dist", preddist=pdl, predlim=[-1.8, 0.4]),
    "F.preddist.exp" => () -> F(resD; predstyle="dist", preddist=pdl, transf=exp),
    "F.preddist.shade.exp" => () -> F(resD; predstyle="shade", preddist=pdl, transf=exp),
    "F.preddist.vec.dist" => () -> F(resD; predstyle="dist", preddist=DRAWS),
    "F.preddist.vec.shade" => () -> F(resD; predstyle="shade", preddist=DRAWS),
    "F.err.preddist.len" => () -> F(resD; predstyle="dist", preddist=([1.0, 2, 3], [1.0, 2, 3, 4])),
    "F.err.preddist.list1" => () -> F(resD; predstyle="dist", preddist=([1.0, 2, 3],)),
    "F.sw.diagonal" => () -> F(resD; showweights="diagonal"),
    "F.sw.diag" => () -> F(resD; showweights="diag"),
    "F.sw.rowsum.uni" => () -> F(resD; showweights="rowsum"),
    "F.sw.pred" => () -> F(resD; showweights=true, predstyle="polygon"),
    "F.sw.dist" => () -> F(resD; showweights=true, predstyle="dist"),
    "F.sw.rowsum.mv" => () -> MP.forest_trace(mv1; showweights="rowsum", cex=0.6),
    "F.sw.diagonal.mv" => () -> MP.forest_trace(mv1; showweights="diagonal", cex=0.6),
    "F.err.sw.rowsum.mods" => () -> MP.forest_trace(mv2; showweights="rowsum"),
    "F.err.sw.bad" => () -> F(resD; showweights="foo"),
    "F.err.sw.num" => () -> F(resD; showweights=1),
    "A.dist.predict" => () -> (r = fo(resD); MP.addpoly_predict(pr; rows=1, addpred=true, predstyle="dist", mlab="RE", rec=r); tr(r)),
    "A.dist.rma" => () -> (r = fo(resD); MP.addpoly_rma(sub1; row=1, predstyle="dist", rec=r); tr(r)),
    "A.dist.knha" => () -> (r = fo(resD); MP.addpoly_rma(resK; row=1, predstyle="dist", rec=r); tr(r)),
    "A.shade.knha" => () -> (r = fo(resD); MP.addpoly_rma(resK; row=1, predstyle="shade", rec=r); tr(r)),
    "A.dist.exp" => () -> (r = fo(resD; transf=exp); MP.addpoly_predict(pr; rows=1, predstyle="dist", rec=r); tr(r)),
    "A.shade.exp" => () -> (r = fo(resD; transf=exp); MP.addpoly_predict(pr; rows=1, predstyle="shade", rec=r); tr(r)),
    "A.dist.predlim" => () -> (r = fo(resD); MP.addpoly_rma(resD; row=1, predstyle="dist", predlim=[-3, 2], rec=r); tr(r)),
    "A.dist.predlim.exp" => () -> (r = fo(resD; transf=exp); MP.addpoly_rma(resD; row=1, predstyle="dist", predlim=[0.05, 4], rec=r); tr(r)),
    "A.dist.predtail" => () -> (r = fo(resD); MP.addpoly_rma(resD; row=1, predstyle="dist", predtail=">-0.4", rec=r); tr(r)),
    "A.shade.ztor" => () -> (r = fo(resZ; transf=transf_ztor); MP.addpoly_rma(resZ; row=1, predstyle="shade", rec=r); tr(r)),
    "A.dist.tanh" => () -> (r = fo(resZ; transf=tanh); MP.addpoly_rma(resZ; row=1, predstyle="dist", rec=r); tr(r)),
    "A.shade.ilogit" => () -> (r = fo(resP; transf=transf_ilogit); MP.addpoly_rma(resP; row=1, predstyle="shade", rec=r); tr(r)),
    "A.dist.ilogit.predlim" => () -> (r = fo(resP; transf=transf_ilogit); MP.addpoly_rma(resP; row=1, predstyle="dist", predlim=[0.05, 0.95], rec=r); tr(r)),
    "A.shade.iarcsin" => () -> (r = fo(resA; transf=transf_iarcsin); MP.addpoly_rma(resA; row=1, predstyle="shade", rec=r); tr(r)),
    "A.dist.iprobit" => () -> (r = fo(resP; transf=transf_iprobit); MP.addpoly_rma(resP; row=1, predstyle="dist", rec=r); tr(r)),
    "A.shade.iahw" => () -> (r = fo(resH; transf=transf_iahw); MP.addpoly_rma(resH; row=1, predstyle="shade", rec=r); tr(r)),
    "A.dist.iabt" => () -> (r = fo(resT; transf=transf_iabt); MP.addpoly_rma(resT; row=1, predstyle="dist", rec=r); tr(r)),
    "A.preddist.dist" => () -> (r = fo(resD); MP.addpoly_default([-0.7]; ci_lb=[-1.0], ci_ub=[-0.4], rows=1, predstyle="dist", preddist=pdl, mlab="RE", rec=r); tr(r)),
    "A.preddist.shade" => () -> (r = fo(resD); MP.addpoly_default([-0.7]; ci_lb=[-1.0], ci_ub=[-0.4], rows=1, predstyle="shade", preddist=pdl, mlab="RE", rec=r); tr(r)),
    "A.preddist.line" => () -> (r = fo(resD); MP.addpoly_default([-0.7]; ci_lb=[-1.0], ci_ub=[-0.4], rows=1, predstyle="line", preddist=pdl, mlab="RE", rec=r); tr(r)),
    "A.preddist.level" => () -> (r = fo(resD); MP.addpoly_default([-0.7]; ci_lb=[-1.0], ci_ub=[-0.4], rows=1, predstyle="dist", preddist=(x=XS, y=YS, level=0.9), mlab="RE", rec=r); tr(r)),
    "A.preddist.vec" => () -> (r = fo(resD); MP.addpoly_default([-0.7]; ci_lb=[-1.0], ci_ub=[-0.4], rows=1, predstyle="dist", preddist=DRAWS, mlab="RE", rec=r); tr(r)),
    "A.preddist.predlim" => () -> (r = fo(resD); MP.addpoly_default([-0.7]; ci_lb=[-1.0], ci_ub=[-0.4], rows=1, predstyle="dist", preddist=pdl, predlim=[-1.8, 0.4], rec=r); tr(r)),
    "A.preddist.exp" => () -> (r = fo(resD; transf=exp); MP.addpoly_default([-0.7]; ci_lb=[-1.0], ci_ub=[-0.4], rows=1, predstyle="dist", preddist=pdl, rec=r); tr(r)),
    "A.err.preddist.k2" => () -> (r = fo(resD); MP.addpoly_default([-0.7, -0.2]; sei=[0.1, 0.2], rows=[2, 1], preddist=pdl, rec=r); tr(r)),
    "A.err.badtransf" => () -> (r = fo(resD); MP.addpoly_rma(resD; row=1, predstyle="shade", transf=abs, rec=r); tr(r)),
    "A.after.default" => () -> (r = MP.Recorder(); MP.forest_default_trace(Float64.(YI); vi=Float64.(VI), slab=SLAB, measure="RR", ylim=[-3, 16], rows=3:15, rec=r);
                               MP.addpoly_rma(resD; row=1, predstyle="dist", rec=r); tr(r)),
]

# ---------------------------------------------------------------- comparison (rule of runtests_plots_mv_selmodel.jl)
const KEYS = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side",
              "xlim", "ylim", "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text", "legend", "cex")
const ATOL = 1e-12
isna(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v)) || (v isa AbstractString && (v == "NA" || v == "NaN"))
flat(v) = v === nothing ? Any[nothing] : v isa Union{AbstractVector,Tuple} ? Any[e for x in v for e in flat(x)] : Any[v]

function cmp_val(r, p, rtol)
    if r isa AbstractDict && get(r, "thinned", false) == true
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
    rt = rcase["trace"]; pt = res.trace
    if length(rt) != length(pt) || any(rt[i]["fn"] != pt[i].fn for i in eachindex(rt))
        push!(msgs, "sequence of calls differs: R=" * join([t["fn"] for t in rt], ",")[1:min(end, 200)] * " jl=" * join([t.fn for t in pt], ",")[1:min(end, 200)])
        return msgs
    end
    for (i, (rc, pc)) in enumerate(zip(rt, pt))
        ra = rc["args"]; pa = pc.args
        for k in KEYS
            haskey(ra, k) || continue
            haskey(pa, k) || (push!(msgs, "call $i ($(pc.fn)): '$k' missing"); continue)
            ok, m = cmp_val(ra[k], pa[k], rtol)
            ok || push!(msgs, "call $i ($(pc.fn)) $k: $m")
        end
    end
    msgs
end

@testset "forest and addpoly: dist, shade, preddist, predlim, showweights vs R 5.3-4" begin
    for (name, f) in CASES
        rcase = OR["cases"][name]
        @testset "$name" begin
            if haskey(rcase, "error")
                err = try
                    with_logger(NullLogger()) do; f(); end
                    nothing
                catch e
                    e
                end
                ok = err !== nothing && occursin(rcase["error"], sprint(showerror, err))
                ok || println("  $name: R error ", repr(rcase["error"]), " ; Julia ", err === nothing ? "no error" : sprint(showerror, err))
                @test ok
                continue
            end
            res = with_logger(NullLogger()) do
                f()
            end
            msgs = compare_case(rcase, res, RT)
            isempty(msgs) || foreach(m -> println("  $name: ", m), first(msgs, 8))
            @test isempty(msgs)
        end
    end
    # public entry point: forest() of an rma.uni fit accepts the same arguments and no longer stops for dist and shade
    @test forest(resD; predstyle="dist", draw=false).ylim[1] == -3.0
    @test forest(resD; predstyle="shade", preddist=pdl, showweights="diagonal", draw=false).ylim[1] == -3.0
end
