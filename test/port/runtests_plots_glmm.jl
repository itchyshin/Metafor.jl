# SPDX-License-Identifier: GPL-2.0-only
# forest(), regplot() and labbe() for rma.glmm fits (and the "method not available" error of baujat()), checked against
# R metafor 5.3-4. Oracle: oracle_glmm_plots/oracle-glmm-plots.json, made by oracle_glmm_plots/make_glmm_plots.R, which
# records every graphics call of R's forest.rma(), regplot.rma() and labbe.rma() (coordinates, labels, intervals,
# colours) on dat.bcg (odds ratios; also with one double-zero study) and dat.nielweise2008 (incidence rate ratios). Each
# Julia trace is compared call by call. The GLMM fits agree with R to between 1e-6 and 1.2e-4 relative (R uses lme4/glm, Julia its
# own engine), so the comparison tolerance is 5e-4 relative (the largest fit difference, the CM.AL and double-zero fits, is 1.2e-4). A smoke render writes each figure to a PNG when CairoMakie
# is on the load path (METAFOR_FIGENV).
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_plots_glmm.jl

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

const OR = JSON.parsefile(joinpath(@__DIR__, "oracle_glmm_plots", "oracle-glmm-plots.json"))
const EST = OR["est"]
fl(v) = Float64[float(z) for z in v]
quiet(f) = with_logger(f, NullLogger())

# ---------------------------------------------------------------- fits (as in make_glmm_plots.R)
bcg = load_dataset("dat.bcg")
bz_tpos = copy(bcg.tpos); bz_cpos = copy(bcg.cpos); bz_tpos[3] = 0; bz_cpos[3] = 0
fitor(model; tpos=bcg.tpos, cpos=bcg.cpos, kw...) =
    quiet(() -> rma_glmm(ai=tpos, bi=bcg.tneg, ci=cpos, di=bcg.cneg; measure="OR", model=model, kw...))
g1 = fitor("UM.FS")
g2 = fitor("UM.FS"; mods=reshape(Float64.(bcg.ablat), :, 1))
g3 = fitor("CM.AL")
g4 = fitor("UM.FS"; tpos=bz_tpos, cpos=bz_cpos)
g4m = fitor("UM.FS"; tpos=bz_tpos, cpos=bz_cpos, mods=reshape(Float64.(bcg.ablat), :, 1))
nw = load_dataset("dat.nielweise2008")
g5 = quiet(() -> rma_glmm(x1i=nw.x1i, x2i=nw.x2i, t1i=nw.t1i, t2i=nw.t2i, measure="IRR", model="UM.FS"))

const RT = 5e-4
# the estimated-effect line and interval polygons have coordinates near zero, where the 1e-4 fit difference counts
# more in relative terms; the IRR fit of R differs from the Julia fit by 3e-4 relative in tau^2
const RT_CASE = Dict("forest.g5" => 3e-3, "labbe.g1.all" => 3e-3, "labbe.g4" => 3e-3)
CASES = Pair{String,Function}[
    "forest.g1" => () -> forest_trace(g1),
    "forest.g1.pred" => () -> forest_trace(g1; addpred=true, header=true, atransf=exp),
    "forest.g1.weightsT" => () -> forest_trace(g1; showweights=true),
    "forest.g2" => () -> forest_trace(g2),
    "forest.g2.pred" => () -> forest_trace(g2; addpred=true, atransf=exp),
    "forest.g3" => () -> forest_trace(g3; atransf=exp),
    "forest.g4" => () -> forest_trace(g4),
    "forest.g5" => () -> forest_trace(g5; atransf=exp),
    "regplot.g2" => () -> regplot(g2; draw=false),
    "regplot.g2.pi" => () -> regplot(g2; pi=true, label="piout", xlim=[0, 60], draw=false),
    "regplot.g2.ci" => () -> regplot(g2; psize="seinv", ci=true, draw=false),
    "regplot.g4" => () -> regplot(g4m; draw=false),
    "labbe.g1" => () -> labbe(g1; draw=false),
    "labbe.g1.all" => () -> labbe(g1; ci=true, pi=true, grid=true, legend=true, draw=false),
    "labbe.g1.flip" => () -> labbe(g1; flip=true, transf=exp, draw=false),
    "labbe.g3" => () -> labbe(g3; lim=[-9, -1], draw=false),
    "labbe.g4" => () -> labbe(g4; draw=false),
    "labbe.g5" => () -> labbe(g5; ci=true, legend=true, draw=false),
    "labbe.g5.flip" => () -> labbe(g5; flip=true, transf=exp, psize=1, draw=false),
    "labbe.g2" => () -> labbe(g2; draw=false),
    "baujat.g1" => () -> baujat(g1; draw=false),
]

@testset "fits agree with R" begin
    for (nm, g) in ("g1" => g1, "g2" => g2, "g3" => g3, "g4" => g4, "g5" => g5)
        @test g.beta ≈ fl(EST[nm]["beta"]) rtol=5e-4 atol=1e-6
        @test g.k == EST[nm]["k"] && g.k_f == EST[nm]["k.f"] && g.k_all == EST[nm]["k.all"]
    end
end

# ---------------------------------------------------------------- comparison (rule of runtests_plots_mv_selmodel.jl)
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
@testset "forest, regplot and labbe for rma.glmm fits vs R 5.3-4" begin
    for (name, f) in CASES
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
            res = quiet(f)
            rt = get(RT_CASE, name, RT)
            msgs = vcat(compare_case(rcase, res, rt), compare_ret(rcase, res, rt))
            isempty(msgs) || foreach(m -> println("  $name: ", m), first(msgs, 8))
            @test isempty(msgs)
            png = joinpath(SMOKE_DIR, name * ".png")
            fig = quiet(() -> MP.render_trace(res.trace; file=HAVE_MAKIE ? png : nothing, size=(900, 700)))
            if HAVE_MAKIE
                @test isfile(png) && filesize(png) > 0
            else
                @test fig === nothing
            end
        end
    end
    # R: regplot() of an intercept-only model, labbe() with moderators and the other class checks
    @test_throws ArgumentError regplot(g1)
    @test_throws ArgumentError labbe(g2)
    @test_throws ArgumentError forest(g1; showweights=true)
    @test_throws ArgumentError baujat(g1)
    # public entry point draws through forest_trace()
    @test forest(g1; draw=false).trace isa Vector
end
