# SPDX-License-Identifier: GPL-2.0-only
# funnel() with sample-size y-axes, labbe() for the person-time measures (IRR, IRD, IRSD) and for rma.mh fits
# (also pi = TRUE, which is an error in R), and llplot("OR") against R 5.3-4.
# Oracle: oracle_funnel_llplot_labbe/oracle-flb.json, made by make_flb.R, records every graphics call of R's
# funnel.rma() and labbe.rma() (dat.bcg, dat.nielweise2008, dat.normand1999; no rows are stored).
# llplot("OR") needs the R package BiasedUrn, which is not installed here; its likelihood matrices on dat.bcg are in
# oracle-llplot-or.json, copied from the values returned by R's llplot() in planning/w3/oracle-w3-a.json (an earlier R
# run; not regenerated, see the header of src/port/llplot.jl).
# Tolerances: the plotting traces use rtol 1e-10 (1e-8 for REML and rma.mv cases); the "fits agree with R" block uses
# rtol 1e-7 (v1..v5 beta), 1e-9 (u2) and 1e-10 (u1); the fits agreed to about 1e-13 when measured. The GLMM funnel cases pass
# refline=0 because the Julia UM.FS fit differs from lme4's by about 3e-5 relative in the intercept (the fit, not funnel).
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_funnel_llplot_labbe.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const OR = JSON.parsefile(joinpath(@__DIR__, "oracle_funnel_llplot_labbe", "oracle-flb.json"))
const LL = JSON.parsefile(joinpath(@__DIR__, "oracle_funnel_llplot_labbe", "oracle-llplot-or.json"))
fl(v) = Float64[float(z) for z in v]
quiet(f) = with_logger(f, NullLogger())

# ---------------------------------------------------------------- fits (as in make_flb.R)
bcg = load_dataset("dat.bcg")
ni_b = Float64.(bcg.tpos .+ bcg.tneg .+ bcg.cpos .+ bcg.cneg)
dat = quiet(() -> escalc("RR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg))
yi = Float64.(dat.yi); vi = Float64.(dat.vi); ablat = Float64.(bcg.ablat)
u1 = quiet(() -> rma_uni(yi, vi; ni=ni_b, method="DL", measure="RR"))
u2 = quiet(() -> rma_uni(yi, vi; mods="~ablat", data=(ablat=ablat,), ni=ni_b, method="DL", measure="RR"))
ni_na = copy(ni_b); ni_na[4] = NaN
u3 = quiet(() -> rma_uni(yi, vi; ni=ni_na, method="DL", measure="RR"))
u4 = quiet(() -> rma_uni(yi, vi; method="DL", measure="RR"))
nm = load_dataset("dat.normand1999")
nme = quiet(() -> escalc("SMD"; m1i=nm.m1i, sd1i=nm.sd1i, n1i=nm.n1i, m2i=nm.m2i, sd2i=nm.sd2i, n2i=nm.n2i))
u5 = quiet(() -> rma_uni(:yi, :vi; data=nme, method="REML"))
mh = quiet(() -> rma_mh(ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, measure="OR"))
pt = quiet(() -> rma_peto(ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg))

nw = load_dataset("dat.nielweise2008")
fitir(m; meth, x1i=nw.x1i, x2i=nw.x2i, t1i=nw.t1i, t2i=nw.t2i) =
    quiet(() -> rma_uni(; x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, measure=m, method=meth))
v1 = fitir("IRR"; meth="DL"); v2 = fitir("IRD"; meth="DL"); v3 = fitir("IRSD"; meth="REML")
x1na = Union{Missing,Float64}[Float64.(nw.x1i)...]; x1na[2] = missing
v4 = fitir("IRR"; meth="DL", x1i=x1na)
x1z = Float64.(nw.x1i); x2z = Float64.(nw.x2i); x1z[3] = 0.0; x2z[3] = 0.0
v5 = fitir("IRR"; meth="FE", x1i=x1z, x2i=x2z)
m1 = quiet(() -> rma_mh(x1i=nw.x1i, x2i=nw.x2i, t1i=nw.t1i, t2i=nw.t2i, measure="IRR"))
m2 = quiet(() -> rma_mh(x1i=nw.x1i, x2i=nw.x2i, t1i=nw.t1i, t2i=nw.t2i, measure="IRD"))

bF = quiet(() -> rma_uni(ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, measure="OR", method="FE"))
vE = fitir("IRR"; meth="EE")
gl = quiet(() -> rma_glmm(ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg; measure="OR", model="UM.FS"))
# R: rma.mv(yi, vi, random=~1|trial) with sigma2 held at the value R's nlminb stops at (the optimum is 0.313243258...)
bcge = quiet(() -> escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcg))     # keeps the "ni" attribute of yi
mvf = quiet(() -> rma_mv(:yi, :vi; random=["~ 1 | trial"], data=bcge, method="REML", sigma2=[0.31324353332939392], measure="RR"))

bC = quiet(() -> rma_uni(ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, measure="OR", method="CE"))
vC = fitir("IRR"; meth="CE")
mvm = quiet(() -> rma_mv(:yi, :vi; mods="~ ablat", random=["~ 1 | trial"], data=bcge, method="ML", sigma2=[0.05], measure="RR"))
mvm2 = quiet(() -> rma_mv(:yi, :vi; mods="~ ablat + year", random=["~ 1 | alloc"], data=bcge, method="REML", sigma2=[0.02], measure="RR"))

const RT10 = 1e-10
const RT8 = 1e-8
G(x; kw...) = MP.funnel_trace(x; kw...)
CASES = Pair{String,Tuple{Function,Float64}}[
    "funnel.ni" => (() -> G(u1; yaxis="ni"), RT10),
    "funnel.ninv" => (() -> G(u1; yaxis="ninv"), RT10),
    "funnel.sqrtni" => (() -> G(u1; yaxis="sqrtni"), RT10),
    "funnel.sqrtninv" => (() -> G(u1; yaxis="sqrtninv", ylim=[0.1, 0.01]), RT10),
    "funnel.lni" => (() -> G(u1; yaxis="lni"), RT10),
    "funnel.ni.mods" => (() -> G(u2; yaxis="ni"), RT10),
    "funnel.ni.na" => (() -> G(u3; yaxis="lni"), RT10),
    "funnel.ni.none" => (() -> G(u4; yaxis="ni"), RT10),
    "funnel.ni.attr" => (() -> G(u5; yaxis="sqrtni"), RT8),
    "funnel.ni.mh" => (() -> G(mh; yaxis="ni"), RT10),
    "funnel.ni.peto" => (() -> G(pt; yaxis="lni"), RT10),
    "labbe.irr" => (() -> labbe(v1; draw=false), RT10),
    "labbe.irr.all" => (() -> labbe(v1; ci=true, pi=true, grid=true, legend=true, draw=false), RT10),
    "labbe.irr.flip" => (() -> labbe(v1; flip=true, transf=exp, draw=false), RT10),
    "labbe.ird" => (() -> labbe(v2; ci=true, draw=false), RT10),
    "labbe.ird.pi" => (() -> labbe(v2; pi=true, lim=[0, 1], draw=false), RT10),
    "labbe.irsd" => (() -> labbe(v3; pi=true, legend=true, draw=false), RT8),
    "labbe.irr.na" => (() -> labbe(v4; draw=false), RT10),
    "labbe.irr.00" => (() -> labbe(v5; draw=false), RT10),
    "labbe.mh.irr" => (() -> labbe(m1; ci=true, draw=false), RT10),
    "labbe.mh.ird" => (() -> labbe(m2; flip=true, draw=false), RT10),
    "labbe.mh.irr.pi" => (() -> labbe(m1; pi=true, legend=true, draw=false), RT10),
    "labbe.mh.or.pi" => (() -> labbe(mh; pi=true, ci=true, legend=true, draw=false), RT10),
    "labbe.fe.pi" => (() -> labbe(bF; pi=true, draw=false), RT10),
    "labbe.ee.pi" => (() -> labbe(vE; pi=true, draw=false), RT10),
    "labbe.fe.ci" => (() -> labbe(bF; ci=true, legend=true, draw=false), RT10),
    "labbe.ee.ci" => (() -> labbe(vE; ci=true, draw=false), RT10),
    "funnel.ni.glmm" => (() -> G(gl; yaxis="ni", refline=0), RT10),
    "funnel.lni.glmm" => (() -> G(gl; yaxis="lni", refline=0), RT10),
    "funnel.ni.mv" => (() -> G(mvf; yaxis="ni"), RT8),
    "funnel.sqrtninv.mv" => (() -> G(mvf; yaxis="sqrtninv", ylim=[0.1, 0.01]), RT8),
    "labbe.peto.pi" => (() -> labbe(pt; pi=true, draw=false), RT10),
    "labbe.ce.pi" => (() -> labbe(bC; pi=true, draw=false), RT10),
    "labbe.ce.pi.ci" => (() -> labbe(bC; pi=true, ci=true, draw=false), RT10),
    "labbe.ce.irr.pi" => (() -> labbe(vC; pi=true, draw=false), RT10),
    "labbe.ce.ci" => (() -> labbe(bC; ci=true, legend=true, draw=false), RT10),
    "funnel.mv.mods" => (() -> G(mvm), RT8),
    "funnel.mv.mods.vi" => (() -> G(mvm; yaxis="vi"), RT8),
    "funnel.mv.mods.seinv" => (() -> G(mvm; yaxis="seinv"), RT8),
    "funnel.mv.mods.ni" => (() -> G(mvm; yaxis="ni"), RT8),
    "funnel.mv.mods.rstudent" => (() -> G(mvm; type=:rstudent), RT8),
    "funnel.mv.mods2" => (() -> G(mvm2; level=[90, 95, 99], shade=["white", "gray55", "gray75"], refline=0, legend=true), RT8),
]

@testset "fits agree with R" begin
    @test u1.beta[1] ≈ OR["est"]["u1"]["beta"] rtol=1e-10
    @test u2.beta ≈ fl(OR["est"]["u2"]["beta"]) rtol=1e-9
    for (nm_, g) in ("v1" => v1, "v2" => v2, "v3" => v3, "v4" => v4, "v5" => v5)
        @test g.beta[1] ≈ OR["est"][nm_]["beta"] rtol=1e-7
        @test g.k == OR["est"][nm_]["k"] && g.k_all == OR["est"][nm_]["k.all"]
    end
end

# ---------------------------------------------------------------- comparison (rule of runtests_plots_glmm.jl)
const KEYS = ("xlab", "ylab", "main", "x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side",
              "xlim", "ylim", "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text", "legend", "cex")
const ATOL = 1e-12
isna(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v)) || (v isa AbstractString && (v == "NA" || v == "NaN"))
flat(v) = v === nothing ? Any[nothing] : v isa Union{AbstractVector,Tuple} ? Any[e for x in v for e in flat(x)] : Any[v]

function cmp_val(r, p, rtol)
    if r isa AbstractDict && get(r, "thinned", false) == true      # oracle kept 101 elements of a long vector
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
        # points are drawn in order of decreasing size; points of (numerically) equal size may come in another order
        n = haskey(ra, "x") ? length(flat(ra["x"])) : 0
        permr = permp = nothing
        if pc.fn == "points" && n > 1 && haskey(ra, "y")
            fv(v) = Float64[e isa Number ? float(e) : Inf for e in flat(v)]       # NA sorts last
            permr = sortperm(collect(zip(fv(ra["x"]), fv(ra["y"]))))
            permp = sortperm(collect(zip(fv(pa["x"]), fv(pa["y"]))))
        end
        for k in KEYS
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

function compare_ret(rcase, res, rtol)
    msgs = String[]
    ret = get(rcase, "ret", nothing)
    ret isa AbstractDict || return msgs
    for (k, v) in ret
        hasproperty(res, Symbol(k)) || continue
        ok, m = cmp_val(v, getproperty(res, Symbol(k)), rtol)
        ok || push!(msgs, "ret $k: $m")
    end
    msgs
end

@testset "funnel (sample-size y-axes) and labbe (person-time, rma.mh) vs R 5.3-4" begin
    for (name, (f, rtol)) in CASES
        rcase = OR["cases"][name]
        @testset "$name" begin
            if haskey(rcase, "error")
                err = try
                    quiet(f); nothing
                catch e
                    e
                end
                @test err !== nothing && occursin(rcase["error"], sprint(showerror, err))
                continue
            end
            res = quiet(f)
            msgs = vcat(compare_case(rcase, res, rtol), compare_ret(rcase, res, rtol))
            isempty(msgs) || foreach(m -> println("  $name: ", m), first(msgs, 8))
            @test isempty(msgs)
        end
    end
end

@testset "funnel() returns R's data for the sample-size axes" begin
    for (name, x, kw) in (("funnel.ni", u1, (yaxis="ni",)), ("funnel.lni", u1, (yaxis="lni",)),
                          ("funnel.ni.mods", u2, (yaxis="ni",)), ("funnel.ni.attr", u5, (yaxis="sqrtni",)))
        res = quiet(() -> funnel(x; kw..., draw=false))
        @test res.x ≈ fl(OR["cases"][name]["ret"]["x"]) rtol=1e-8
        @test res.y ≈ fl(OR["cases"][name]["ret"]["y"]) rtol=1e-8
    end
    @test_throws ErrorException funnel(u4; yaxis="ni", draw=false)
    @test_throws ErrorException funnel(u4; yaxis="lni", draw=false)
    @test Metafor.fit_ni(u1) == ni_b
    @test Metafor.fit_ni(u4) === nothing
    @test Metafor.fit_ni(mh) == ni_b
    @test isnan(Metafor.fit_ni(u3)[4])
    @test_logs (:warn, r"contains NAs") funnel(u3; yaxis="ni", draw=false)
    # the public funnel() of an rma.mv fit with moderators plots the residuals of rstandard.rma.mv / rstudent.rma.mv
    fm = quiet(() -> funnel(mvm; draw=false))
    rs = rstandard(mvm)
    @test fm.x ≈ rs["resid"] rtol=1e-12
    @test fm.y ≈ rs["se"] rtol=1e-12
    @test fm.x ≈ fl(OR["cases"]["funnel.mv.mods"]["ret"]["x"]) rtol=1e-8
    @test quiet(() -> funnel(mvm; type=:rstudent, draw=false)).x ≈ fl(OR["cases"]["funnel.mv.mods.rstudent"]["ret"]["x"]) rtol=1e-8
end

@testset "llplot (OR) vs R 5.3-4" begin
    res = quiet(() -> llplot("OR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, draw=false))
    ok, m = cmp_val(LL["OR"], vec(res.lls), RT10)
    ok || println("  llplot.OR: ", m)
    @test ok
    res2 = quiet(() -> llplot("OR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, scale=false, xvals=100, draw=false))
    ok2, m2 = cmp_val(LL["OR.scale"], vec(res2.lls), RT10)
    ok2 || println("  llplot.OR.scale: ", m2)
    @test ok2
    # the largest relative gap to the earlier R output is below 1e-11 (6.6e-13 measured)
    r = Float64[float(z) for z in LL["OR"] if !(z isa AbstractString)]
    j = filter(!isnan, vec(res.lls))
    @test maximum(abs.(j .- r) ./ abs.(r)) < 1e-11
end
