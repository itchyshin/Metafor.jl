# SPDX-License-Identifier: GPL-2.0-only
# group A: radial, labbe, baujat, llplot, qqnorm, regplot. Every case of planning/w3/oracle-w3-a.json
# (real R metafor 5.3.4: recorded graphics calls + returned values; generator make-w3-a.R) is run through the port
# and compared with the rule of planning/w3/TRACE-SPEC.md. No pixels are compared.
# Run: julia --project=test/port test/port/runtests_plots_diagnostic.jl   (from the Julia worktree root)
#
# Comparison rule per case: same sequence of primitive names; for each call the keys x,y,x0,y0,x1,y1,xleft,ybottom,
# xright,ytop,a,b,h,v,at,side,mat,xlim,ylim,usr,col,border,bg,lty,pch,lwd,adj,pos,font,labels,text,legend (those
# present in R's record) must be equal (numbers: |a-b| <= rtol*|b| + 1e-12; NA positions and strings exactly; vector
# lengths exactly); the returned value field by field. REML fits and leave-one-out REML refits use rtol 1e-8 (as
# TRACE-SPEC.md says), closed-form cases (DL, FE, MH, Peto) rtol 1e-10. Cases with `error` in R must raise.
# The trace of each case is dumped (oracle schema) to $PLOTS_OUT (default: the scratchpad w3-out directory).

using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
haskey(ENV, "METAFOR_FIGENV") && push!(LOAD_PATH, ENV["METAFOR_FIGENV"])
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
for f in ("plot_trace.jl", "plot_render.jl", "radial.jl", "labbe.jl", "baujat.jl", "llplot.jl", "qqnorm_plot.jl", "regplot.jl")
    Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", f))
end

const ORACLE = "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w3/oracle-w3-a.json"
const OUTDIR = get(ENV, "PLOTS_OUT", "/private/tmp/claude-503/-Users-z3437171--claude-spares-spare-wRsNKE/890d0f3e-7962-4f8a-92c7-e3a9b7d4511d/scratchpad/w3-out")
mkpath(OUTDIR)
const ONLY = Regex(get(ENV, "PLOTS_ONLY", "."))
oracle = JSON.parsefile(ORACLE)
D = oracle["data"]
f64(v) = Float64[x isa AbstractString ? NaN : Float64(x) for x in v]
const YI = f64(D["yi"]); const VI = f64(D["vi"]); const ABLAT = f64(D["ablat"]); const ALLOC = String.(D["alloc"])
const SLAB = String.(D["slab"]); const AI = f64(D["ai"]); const BI = f64(D["bi"]); const CI = f64(D["ci"]); const DI = f64(D["di"])
const CT = (threshold=1e-12, maxiter=1000)

# ---------------------------------------------------------------- fits (same as make-w3-a.R)
const DAT_RR = escalc("RR"; ai=AI, bi=BI, ci=CI, di=DI)
const DAT_OR = escalc("OR"; ai=AI, bi=BI, ci=CI, di=DI)
resD = rma_uni(DAT_RR.yi, DAT_RR.vi; method="DL", slab=SLAB, measure="RR")
resR = rma_uni(DAT_RR.yi, DAT_RR.vi; method="REML", slab=SLAB, control=CT, measure="RR")
resF = rma_uni(DAT_RR.yi, DAT_RR.vi; method="FE", slab=SLAB, measure="RR")
resMD = rma_uni(DAT_RR.yi, DAT_RR.vi; mods="~ablat", data=(ablat=ABLAT,), method="DL", slab=SLAB, measure="RR")
resMR = rma_uni(DAT_RR.yi, DAT_RR.vi; mods="~ablat+alloc", data=(ablat=ABLAT, alloc=ALLOC), method="REML", slab=SLAB, control=CT, measure="RR")
resRR = rma_uni(DAT_RR.yi, DAT_RR.vi; method="DL", slab=SLAB, measure="RR")
resOR = rma_uni(DAT_OR.yi, DAT_OR.vi; method="DL", slab=SLAB, measure="OR")
mhOR = rma_mh(ai=AI, bi=BI, ci=CI, di=DI, measure="OR")
mhRR = rma_mh(ai=AI, bi=BI, ci=CI, di=DI, measure="RR")
peto = rma_peto(ai=AI, bi=BI, ci=CI, di=DI)
tabs = (ai=AI, bi=BI, ci=CI, di=DI)

# ---------------------------------------------------------------- cases: name => (thunk, rtol)
const R8 = 1e-8; const R10 = 1e-10
CASES = Pair{String,Tuple{Function,Float64}}[
    "radial.DL" => (() -> MP.radial(resD; draw=false), R10),
    "radial.REML" => (() -> MP.radial(resR; draw=false), R8),
    "radial.FE" => (() -> MP.radial(resF; draw=false), R10),
    "radial.DL.center" => (() -> MP.radial(resD; center=true, draw=false), R10),
    "radial.DL.back" => (() -> MP.radial(resD; back="darkgray", level=90, digits=3, draw=false), R10),
    "radial.DL.atransf" => (() -> MP.radial(resD; transf=exp, xlim=[-1, 20], draw=false), R10),
    "radial.mods" => (() -> MP.radial(resMD; draw=false), R10),
    "radial.mh" => (() -> MP.radial(mhOR; slab=SLAB, draw=false), R10),
    "radial.peto" => (() -> MP.radial(peto; slab=SLAB, draw=false), R10),
    "labbe.RR" => (() -> MP.labbe(resRR; tables=tabs, draw=false), R10),
    "labbe.OR" => (() -> MP.labbe(resOR; tables=tabs, draw=false), R10),
    "labbe.RR.noci" => (() -> MP.labbe(resRR; tables=tabs, ci=false, grid=false, legend=true, draw=false), R10),
    "labbe.RR.pi" => (() -> MP.labbe(resRR; tables=tabs, pi=true, draw=false), R10),
    "labbe.RR.flip" => (() -> MP.labbe(resRR; tables=tabs, flip=true, lim=[0, 0.1], draw=false), R10),
    "labbe.RR.transf" => (() -> MP.labbe(resRR; tables=tabs, transf=x -> x * 100, draw=false), R10),
    "labbe.mh" => (() -> MP.labbe(mhOR; tables=tabs, slab=SLAB, draw=false), R10),
    "baujat.DL" => (() -> MP.baujat(resD; draw=false), R10),
    "baujat.REML" => (() -> MP.baujat(resR; draw=false), R8),
    "baujat.FE" => (() -> MP.baujat(resF; draw=false), R10),
    "baujat.mods" => (() -> MP.baujat(resMD; draw=false), R10),
    "baujat.mh" => (() -> MP.baujat(mhOR; tables=tabs, slab=SLAB, draw=false), R10),
    "baujat.peto" => (() -> MP.baujat(peto; tables=tabs, slab=SLAB, draw=false), R10),
    "baujat.symbol" => (() -> MP.baujat(resD; symbol="slab", cex=0.8, grid=false, draw=false), R10),
    "baujat.symbolid" => (() -> MP.baujat(resD; symbol="ids", draw=false), R10),
    "llplot.OR" => (() -> MP.llplot("OR"; ai=AI, bi=BI, ci=CI, di=DI, draw=false), R10),
    "llplot.PETO" => (() -> MP.llplot("PETO"; ai=AI, bi=BI, ci=CI, di=DI, draw=false), R10),
    "llplot.RR" => (() -> MP.llplot("RR"; ai=AI, bi=BI, ci=CI, di=DI, draw=false), R10),
    "llplot.RD" => (() -> MP.llplot("RD"; ai=AI, bi=BI, ci=CI, di=DI, draw=false), R10),
    "llplot.GEN" => (() -> MP.llplot("GEN"; yi=DAT_RR.yi, vi=DAT_RR.vi, draw=false), R10),
    "llplot.GEN.scale" => (() -> MP.llplot("GEN"; yi=DAT_RR.yi, vi=DAT_RR.vi, scale=false, level=90, refline=0.2, xlim=[-3, 1], draw=false), R10),
    "llplot.OR.scale" => (() -> MP.llplot("OR"; ai=AI, bi=BI, ci=CI, di=DI, scale=false, xvals=100, draw=false), R10),
    "qqnorm.DL" => (() -> MP.qqnorm(resD; envelope=false, draw=false), R10),
    "qqnorm.REML" => (() -> MP.qqnorm(resR; envelope=false, grid=false, draw=false), R8),
    "qqnorm.FE" => (() -> MP.qqnorm(resF; envelope=false, draw=false), R10),
    "qqnorm.mods" => (() -> MP.qqnorm(resMR; envelope=false, draw=false), R8),
    "qqnorm.stand" => (() -> MP.qqnorm(resD; type=:rstandard, envelope=false, draw=false), R10),
    "qqnorm.label" => (() -> MP.qqnorm(resD; envelope=false, label="all", draw=false), R10),
    "qqnorm.mh" => (() -> MP.qqnorm(mhOR; slab=SLAB, draw=false), R10),
    "qqnorm.peto" => (() -> MP.qqnorm(peto; slab=SLAB, draw=false), R10),
    "regplot.basic" => (() -> MP.regplot(resMD; mod="ablat", draw=false), R10),
    "regplot.REML" => (() -> MP.regplot(resMR; mod="ablat", draw=false), R8),
    "regplot.pi" => (() -> MP.regplot(resMD; mod="ablat", pi=true, shade=false, draw=false), R10),
    "regplot.noci" => (() -> MP.regplot(resMD; mod="ablat", ci=false, pred=false, grid=true, draw=false), R10),
    "regplot.label" => (() -> MP.regplot(resMD; mod="ablat", label="all", offset=[1, 1], draw=false), R10),
    "regplot.xvals" => (() -> MP.regplot(resMD; mod="ablat", xvals=[10, 30, 50], level=90, draw=false), R10),
    "regplot.transf" => (() -> MP.regplot(resMD; mod="ablat", atransf=exp, transf=nothing, draw=false), R10),
    "regplot.legend" => (() -> MP.regplot(resMD; mod="ablat", pi=true, legend=true, psize=1.2, draw=false), R10),
]

# ---------------------------------------------------------------- comparison
const KEYS = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side", "mat",
              "xlim", "ylim", "usr", "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text", "legend")
const ATOL = 1e-12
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
            d <= rtol * abs(u) + ATOL || return (false, "value at $i: R=$u port=$w (abs gap $d)")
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
    rt = rcase["trace"]; pt = res.trace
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
    ret = rcase["ret"]
    if ret isa AbstractDict
        for (k, v) in ret
            hasproperty(res, Symbol(k)) || (push!(msgs, "ret '$k' missing in port"); continue)
            ok, m = cmp_val(v, getproperty(res, Symbol(k)), rtol, gap)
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
        k in (:trace, :fig) && continue
        ret[string(k)] = MP._plot_json_val(k == :lls ? vec(getproperty(res, k)) : getproperty(res, k))
    end
    open(joinpath(OUTDIR, "julia-$name.json"), "w") do io
        JSON.print(io, MP.trace_json(res.trace; ret=ret))
    end
end

npass = 0; nfail = 0; nskip = 0; nerrpass = 0; nerr = 0
failed = String[]
@testset "group A (radial, labbe, baujat, llplot, qqnorm, regplot)" begin
    for (name, (thunk, rtol)) in CASES
        occursin(ONLY, name) || continue
        rcase = oracle["cases"][name]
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
            @test false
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
        @test ok
    end
end
println("\nplots-diagnostic summary: ", npass, " pass, ", nfail, " fail of ", npass + nfail, " cases run (", nerrpass, " of ", nerr,
        " R-error cases reproduced; ", nskip, " expression labels skipped)")
isempty(failed) || println("failed: ", join(failed, ", "))
