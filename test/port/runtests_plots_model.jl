# SPDX-License-Identifier: GPL-2.0-only
# group B (round 2): addpoly, plot.rma.*, plot.infl.rma.uni, gosh + plot.gosh.rma, cumul + plot/forest.cumul.rma,
# plot.profile.rma. Every case of planning/w3/oracle-w3-b.json (real R metafor 5.3.4; generator make-w3-b.R) is run through
# the port and compared with the rule of planning/w3/TRACE-SPEC.md (same as runtests_plots_diagnostic.jl). No pixels are compared.
# Run: julia --project=test/port test/port/runtests_plots_model.jl   (from the Julia worktree root); PLOTS_ONLY=<regex> selects cases.
# Closed-form cases (DL, FE, MH, Peto, gosh, cumul DL/MH/Peto) use rtol 1e-10; REML cases rtol 1e-8 (control threshold 1e-12).
# plot.profile is verified for the PLOT half only (the profile object is built from the oracle `profile.obj`); the profile
# likelihood computation itself is not ported/compared here.

using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
haskey(ENV, "METAFOR_FIGENV") && push!(LOAD_PATH, ENV["METAFOR_FIGENV"])
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
for f in ("plot_trace.jl", "plot_r_helpers.jl", "plot_render.jl", "radial.jl", "forest_trace.jl", "funnel_trace.jl", "funnel_extras.jl", "plot_rma.jl")
    isfile(joinpath(@__DIR__, "..", "..", "src", "port", f)) && Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", f))
end

const ORACLE = "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w3/oracle-w3-b.json"
const OUTDIR = get(ENV, "PLOTS_OUT", "/private/tmp/claude-503/-Users-z3437171--claude-spares-spare-wRsNKE/890d0f3e-7962-4f8a-92c7-e3a9b7d4511d/scratchpad/w3-out")
mkpath(OUTDIR)
const ONLY = Regex(get(ENV, "PLOTS_ONLY", "."))
oracle = JSON.parsefile(ORACLE)
D = oracle["data"]
f64(v) = Float64[x isa AbstractString ? NaN : Float64(x) for x in v]
const ABLAT = f64(D["ablat"]); const ALLOC = String.(D["alloc"]); const YEAR = f64(D["year"])
const SLAB = String.(D["slab"]); const AI = f64(D["ai"]); const BI = f64(D["bi"]); const CI = f64(D["ci"]); const DI = f64(D["di"])
const CT = (threshold=1e-12, maxiter=1000)

# ---------------------------------------------------------------- fits (same as make-w3-b.R)
const DAT = escalc("RR"; ai=AI, bi=BI, ci=CI, di=DI)
const YI = DAT.yi; const VI = DAT.vi
resD = rma_uni(YI, VI; method="DL", slab=SLAB, measure="RR")
resR = rma_uni(YI, VI; method="REML", slab=SLAB, control=CT, measure="RR")
resF = rma_uni(YI, VI; method="FE", slab=SLAB, measure="RR")
resMD = rma_uni(YI, VI; mods="~ablat", data=(ablat=ABLAT,), method="DL", slab=SLAB, measure="RR")
resMR = rma_uni(YI, VI; mods="~ablat+alloc", data=(ablat=ABLAT, alloc=ALLOC), method="REML", slab=SLAB, control=CT, measure="RR")
mhOR = rma_mh(ai=AI, bi=BI, ci=CI, di=DI, measure="OR", slab=SLAB)
peto = rma_peto(ai=AI, bi=BI, ci=CI, di=DI, slab=SLAB)
const R8 = 1e-8; const R10 = 1e-10
rnd = ALLOC .== "random"
sub1 = rma_uni(YI[rnd], VI[rnd]; method="DL", measure="RR")
sub2 = rma_uni(YI[.!rnd], VI[.!rnd]; method="DL", measure="RR")
pr = predict(resD)
infD = influence(resD); infM = influence(resMD)
r9 = rma_uni(YI[1:9], VI[1:9]; method="DL", slab=SLAB[1:9], measure="RR")
r9F = rma_uni(YI[1:9], VI[1:9]; method="FE", slab=SLAB[1:9], measure="RR")
g9 = MP.gosh_data(r9); g9F = MP.gosh_data(r9F)
# R: cumul(resR, order=order(dat$year)): the permutation itself is used as the sort key
cu = MP.cumul_plot_data(resD); cuR = MP.cumul_plot_data(resR; order=sortperm(YEAR; alg=MergeSort)); cuM = MP.cumul_plot_data(mhOR); cuP = MP.cumul_plot_data(peto)
pfo = oracle["cases"]["profile.obj"]["ret"]
pf = (tau2=f64(pfo["tau2"]), ll=f64(pfo["ll"]), comps=pfo["comps"], xlim=f64(pfo["xlim"]), ylim=f64(pfo["ylim"]),
      method=pfo["method"], vc=float(pfo["vc"]), maxll=float(pfo["maxll"]))

# addpoly cases: a forest plot is drawn first (as in make-w3-b.R), then the polygons are added to the same recorder
function fp(; kw...)
    r = MP.Recorder()
    MP.forest_trace(resD; rec=r, slab=SLAB, addfit=false, kw...)
    r
end
tr(r) = (trace=r.calls,)
CASES = Pair{String,Tuple{Function,Float64}}[
    "addpoly.rma" => (() -> (r = fp(ylim=[-1, 19], rows=3:15); MP.addpoly_rma(sub1; row=2, mlab="Random", rec=r);
                            MP.addpoly_rma(sub2; row=1, mlab="Other", addpred=true, predstyle="line", col="red", border="blue", rec=r); tr(r)), R10),
    "addpoly.predict" => (() -> (r = fp(ylim=[-1, 16], rows=3:15); MP.addpoly_predict(pr; rows=1, addpred=true, mlab="RE model", annotate=true, digits=3.0, rec=r); tr(r)), R10),
    "addpoly.default" => (() -> (r = fp(ylim=[-2, 16], rows=3:15); MP.addpoly_default([0.1, -0.2]; sei=[0.2, 0.3], rows=[2, 1], mlab=["A", "B"], efac=1.5, cex=0.9, col="gray", rec=r); tr(r)), R10),
    "addpoly.default.ci" => (() -> (r = fp(ylim=[-2, 16], rows=3:15); MP.addpoly_default([-0.5]; ci_lb=[-0.9], ci_ub=[-0.1], pi_lb=[-1.2], pi_ub=[0.3], rows=1, predstyle="line", mlab="X", rec=r); tr(r)), R10),
    "addpoly.default.shade" => (() -> (r = fp(ylim=[-2, 16], rows=3:15); MP.addpoly_predict(pr; rows=1, addpred=true, predstyle="shade", mlab="RE", rec=r); tr(r)), R10),
    "addpoly.default.transf" => (() -> (r = fp(ylim=[-2, 16], rows=3:15, atransf=exp); MP.addpoly_default([-0.5]; ci_lb=[-0.9], ci_ub=[-0.1], rows=1, atransf=exp, mlab="X", level=90, constarea=false, rec=r); tr(r)), R10),
    "plot.rma.uni.DL" => (() -> MP.plot_rma(resD), R10),
    "plot.rma.uni.mods" => (() -> MP.plot_rma(resMR), R8),
    "plot.rma.uni.FE" => (() -> MP.plot_rma(resF), R10),
    "plot.rma.uni.noqq" => (() -> MP.plot_rma(resD; qqplot=false), R10),
    "plot.rma.mh" => (() -> MP.plot_rma(mhOR), R10),
    "plot.rma.peto" => (() -> MP.plot_rma(peto), R10),
    "plot.infl.DL" => (() -> MP.plot_infl(infD), R10),
    "plot.infl.mods" => (() -> MP.plot_infl(infM), R10),
    "plot.infl.dfbs" => (() -> MP.plot_infl(infM; plotdfbs=true, plotinf=false), R10),
    "plot.infl.both" => (() -> MP.plot_infl(infM; plotdfbs=true, dfbsnew=true), R10),
    "plot.infl.which" => (() -> MP.plot_infl(infD; plotinf=1:3, logcov=false, slab_style=2), R10),
    "plot.infl.slab3" => (() -> MP.plot_infl(infD; slab_style=3, las=1, pch=19), R10),
    "plot.gosh.I2" => (() -> MP.plot_gosh(g9), R10),
    "plot.gosh.tau2" => (() -> MP.plot_gosh(g9; het="tau2", out=1, xhist=false), R10),
    "plot.gosh.QE" => (() -> MP.plot_gosh(g9; het="QE", breaks=10.0, yhist=false), R10),
    "plot.gosh.H2" => (() -> MP.plot_gosh(g9; het="H2", adjust=1.5, out=2, hh=[0.2, 0.2]), R10),
    "plot.gosh.FE" => (() -> MP.plot_gosh(g9F; het="I2"), R10),
    "gosh.DL" => (() -> g9, R10),
    "gosh.FE" => (() -> g9F, R10),
    "gosh.DL.refit" => (() -> MP.gosh_data(r9; refit=true), R10),     # every subset refitted with the port's rma_uni
    "gosh.FE.refit" => (() -> MP.gosh_data(r9F; refit=true), R10),
    "cumul.DL" => (() -> cu, R10),
    "cumul.REML.year" => (() -> cuR, R8),
    "cumul.mh" => (() -> cuM, R10),
    "cumul.peto" => (() -> cuP, R10),
    "plot.cumul.DL" => (() -> MP.plot_cumul(cu), R10),
    "plot.cumul.REML" => (() -> MP.plot_cumul(cuR; yaxis="tau2", grid=false), R8),
    "plot.cumul.mh" => (() -> MP.plot_cumul(cuM), R10),
    "plot.cumul.peto" => (() -> MP.plot_cumul(cuP; atransf=exp), R10),
    "forest.cumul.DL" => (() -> MP.forest_cumul_trace(cu), R10),
    "forest.cumul.REML" => (() -> MP.forest_cumul_trace(cuR; xlim=[-3, 2], digits=3.0, shade="zebra"), R8),
    "forest.cumul.mh" => (() -> MP.forest_cumul_trace(cuM; atransf=exp), R10),
    "forest.cumul.peto" => (() -> MP.forest_cumul_trace(cuP; header=true, ilab=reshape(Int.(YEAR), :, 1), ilab_xpos=[-4.0]), R10),
    "plot.profile" => (() -> MP.plot_profile(pf), R10),
    "plot.profile.nocline" => (() -> MP.plot_profile(pf; cline=true, refline=false, xlab="tau^2"), R10),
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
    # gosh: data frame `res` column by column, and the `incl` matrix (R: unname(as.matrix(incl))*1, column-major)
    if haskey(rcase, "res") && haskey(rcase, "incl")
        for (k, v) in rcase["res"]
            hasproperty(res.res, Symbol(k)) || (push!(msgs, "res column '$k' missing in port"); continue)
            ok, m = cmp_val(v, getproperty(res.res, Symbol(k)), rtol, gap)
            ok || push!(msgs, "res $k: $m")
        end
        ok, m = cmp_val(rcase["incl"], vec(Float64.(res.incl)), rtol, gap)
        ok || push!(msgs, "incl: $m")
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
@testset "group B" begin
    for (name, (thunk, rtol)) in CASES
        occursin(ONLY, name) || continue
        rcase = oracle["cases"][replace(name, r"\.refit$" => "")]
        if name == "gosh.DL.refit"
            # R's DL shortcut (.profile.rma.uni, model 2) reports H2 = Q/(k-1); a refit with rma.uni reports H2 = tau2/vt + 1
            # (= 1 when tau2 = 0). That difference is R's own, so H2 is left out of this refit cross-check (all other columns and incl are compared).
            rcase = Dict{String,Any}(k => v for (k, v) in rcase if k != "res")
            rcase["res"] = Dict{String,Any}(k => v for (k, v) in oracle["cases"]["gosh.DL"]["res"] if k != "H2")
        end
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
println("\nplots-model summary: ", npass, " pass, ", nfail, " fail of ", npass + nfail, " cases run (", nerrpass, " of ", nerr,
        " R-error cases reproduced; ", nskip, " expression labels skipped)")
isempty(failed) || println("failed: ", join(failed, ", "))
