# SPDX-License-Identifier: GPL-2.0-only
# forest() and regplot() for rma.mv and selection-model fits, checked against R metafor 5.3-4.
# Oracle: oracle_mvsel_plots/oracle-mvsel-plots.json, made by oracle_mvsel_plots/make_mvsel_plots.R, which records every
# graphics call of R's forest.rma() and regplot.rma() (coordinates, labels, intervals, colours) on bundled datasets
# (dat.konstantopoulos2011, dat.berkey1998, dat.hackshaw1998). Each Julia trace is compared call by call. Long
# coordinate vectors are compared at the 101 positions the oracle keeps. The rma.mv fits are made with R's variance
# components held fixed, so the comparison does not depend on the optimiser; selection models are fitted in Julia.
# A smoke render writes each figure to a PNG when CairoMakie is on the load path (METAFOR_FIGENV).
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_plots_mv_selmodel.jl

using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)
haskey(ENV, "METAFOR_FIGENV") && push!(LOAD_PATH, ENV["METAFOR_FIGENV"])
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const HAVE_MAKIE = try
    @eval import CairoMakie
    true
catch
    false
end

const OR = JSON.parsefile(joinpath(@__DIR__, "oracle_mvsel_plots", "oracle-mvsel-plots.json"))
const EST = OR["est"]
fl(v) = Float64[float(z) for z in v]

# ---------------------------------------------------------------- fits (as in make_mvsel_plots.R)
dk = load_dataset("dat.konstantopoulos2011")
dkd = (district=dk.district, school=dk.school, year=Float64.(dk.year))
mv1 = rma_mv(dk.yi, dk.vi; random=["~ 1 | district/school"], data=dkd, sigma2=fl(EST["mv1"]["sigma2"]), measure="SMD")
mv2 = rma_mv(dk.yi, dk.vi; mods="~ year", random=["~ 1 | district/school"], data=dkd, sigma2=fl(EST["mv2"]["sigma2"]),
             measure="SMD")
db = load_dataset("dat.berkey1998")
Vb = zeros(length(db.yi), length(db.yi))
for t in unique(db.trial)
    ii = findall(==(t), db.trial)
    Vb[ii, ii] = hcat(db.v1i[ii], db.v2i[ii])
end
mvG = rma_mv(db.yi, Vb; random=["~ outcome | trial"], struct_="UN", data=(outcome=String.(db.outcome), trial=db.trial),
             tau2=fl(EST["mvG"]["tau2"]), rho=fl(EST["mvG"]["rho"]), measure="MD")
dh = load_dataset("dat.hackshaw1998")
sel1 = with_logger(NullLogger()) do
    selmodel(rma_uni(dh.yi, dh.vi; method="ML", measure="OR"); type="beta")
end
sel2 = with_logger(NullLogger()) do
    selmodel(rma_uni(dh.yi, dh.vi; mods="~ year", data=(year=Float64.(dh.year),), method="ML", measure="OR");
             type="stepfun", steps=[0.025])
end

const R8 = 1e-8; const RSEL = 1e-5
CASES = Pair{String,Tuple{Function,Float64}}[
    "forest.mv" => (() -> forest_trace(mv1; cex=0.6), R8),
    "forest.mv.pred" => (() -> forest_trace(mv1; addpred=true, header=true, cex=0.6), R8),
    "forest.mv.weights" => (() -> forest_trace(mv1; showweights=true, atransf=exp, cex=0.6), R8),
    "forest.mv.mods" => (() -> forest_trace(mv2; cex=0.6), R8),
    "forest.mv.mods.pred" => (() -> forest_trace(mv2; addpred=true, cex=0.6), R8),
    "forest.mvG.lev1" => (() -> forest_trace(mvG), R8),
    "forest.mvG.addpredT" => (() -> forest_trace(mvG; addpred=true), R8),
    "forest.mvG.lev2" => (() -> forest_trace(mvG; addpred=2), R8),
    "regplot.mv" => (() -> regplot(mv2; draw=false), R8),
    "regplot.mv.pi" => (() -> regplot(mv2; pi=true, label="piout", xlim=[1975, 2005], draw=false), R8),
    "forest.sel" => (() -> forest_trace(sel1; cex=0.9), RSEL),
    "forest.sel.pred" => (() -> forest_trace(sel1; addpred=true, atransf=exp, cex=0.9), RSEL),
    "forest.sel.weightsT" => (() -> forest_trace(sel1; showweights=true), RSEL),
    "forest.sel.mods" => (() -> forest_trace(sel2; cex=0.9), RSEL),
    "regplot.sel" => (() -> regplot(sel2; draw=false), RSEL),
    "regplot.sel.pi" => (() -> regplot(sel2; pi=true, psize="seinv", draw=false), RSEL),
]

# ---------------------------------------------------------------- comparison (rule of runtests_plots_forest_funnel.jl)
const KEYS = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side",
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
    rt = rcase["trace"]; pt = res.trace
    if length(rt) != length(pt) || any(rt[i]["fn"] != pt[i].fn for i in eachindex(rt))
        push!(msgs, "sequence of calls differs: R=" * join([t["fn"] for t in rt], ",") * " jl=" * join([t.fn for t in pt], ","))
        return msgs
    end
    for (i, (rc, pc)) in enumerate(zip(rt, pt))
        ra = rc["args"]; pa = pc.args
        # regplot draws the points in order of decreasing size; points of (numerically) equal size may come in another
        # order, so a points() call with several points is compared after sorting both sides by (x, y)
        n = haskey(ra, "x") ? length(flat(ra["x"])) : 0
        permr = permp = nothing
        if pc.fn == "points" && n > 1 && haskey(ra, "y")
            permr = sortperm(collect(zip(float.(flat(ra["x"])), float.(flat(ra["y"])))))
            permp = sortperm(collect(zip(float.(flat(pa["x"])), float.(flat(pa["y"])))))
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

# regplot.rma() returns a data frame (slab, ids, xi, yi, pch, psize, col, bg, label, order, pred); forest.rma() a list
function compare_ret(rcase, res, rtol)
    msgs = String[]
    ret = get(rcase, "ret", nothing)
    ret isa AbstractDict || return msgs
    for (k, v) in ret
        kk = Symbol(replace(k, "." => "_"))
        hasproperty(res, kk) || continue
        if k == "order"       # ties in point size: compare the sizes in drawing order, not the indices
            ok, m = cmp_val(flat(ret["psize"])[Int.(flat(v))], res.psize[res.order], rtol)
            ok || push!(msgs, "ret order (sizes in drawing order): $m")
            continue
        end
        ok, m = cmp_val(v, getproperty(res, kk), rtol)
        ok || push!(msgs, "ret $k: $m")
    end
    msgs
end

const SMOKE_DIR = mktempdir()
@info "smoke render with CairoMakie: $HAVE_MAKIE"
@testset "forest and regplot for rma.mv and selmodel fits vs R 5.3-4" begin
    for (name, (f, rtol)) in CASES
        rcase = OR["cases"][name]
        @testset "$name" begin
            if haskey(rcase, "error")
                err = try
                    f(); nothing
                catch e
                    e
                end
                @test err !== nothing && occursin(rcase["error"], sprint(showerror, err))
                continue
            end
            res = with_logger(NullLogger()) do
                f()
            end
            msgs = vcat(compare_case(rcase, res, rtol), compare_ret(rcase, res, rtol))
            isempty(msgs) || foreach(m -> println("  $name: ", m), first(msgs, 8))
            @test isempty(msgs)
            # smoke render: the recorded calls replay into a figure without error
            png = joinpath(SMOKE_DIR, name * ".png")
            fig = with_logger(NullLogger()) do
                MP.render_trace(res.trace; file=HAVE_MAKIE ? png : nothing, size=(900, 700))
            end
            if HAVE_MAKIE
                @test isfile(png) && filesize(png) > 0
            else
                @test fig === nothing
            end
        end
    end
    # public entry points: forest() draws through forest_trace(); class checks of R
    @test_throws ArgumentError regplot(mv1)
    @test forest(sel1; draw=false).trace isa Vector
    @test forest(mv1; draw=false).trace isa Vector
end
