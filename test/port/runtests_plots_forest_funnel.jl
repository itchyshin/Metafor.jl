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

const ORACLE = "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w3/oracle-w3-c.json"
const OUTDIR = get(ENV, "PLOTS_OUT", "/private/tmp/claude-503/-Users-z3437171--claude-spares-spare-wRsNKE/890d0f3e-7962-4f8a-92c7-e3a9b7d4511d/scratchpad/w3-out")
mkpath(OUTDIR)
const ONLY = Regex(get(ENV, "PLOTS_ONLY", "."))
oracle = JSON.parsefile(ORACLE)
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
sub50 = YEAR .> 1950
ord_year = sortperm(YEAR; alg=MergeSort)        # R: order(dat$year); in the oracle harness substitute(order) is the value, not the call, so R sorts by these keys

F(x; kw...) = MP.forest_trace(x; kw...)
G(x; kw...) = MP.funnel_trace(x; kw...)
FD(yi; kw...) = MP.forest_default_trace(yi; measure="RR", kw...)
GD(yi; kw...) = MP.funnel_default_trace(yi; kw...)
CASES = Pair{String,Tuple{Function,Float64}}[
    "forest.DL" => (() -> F(resD), R10),
    "forest.R.nofit" => (() -> F(resR; addfit=false), R8),
    "forest.pred.line" => (() -> F(resR; addpred=true), R8),
    "forest.pred.shade" => (() -> F(resR; addpred=true, predstyle="shade"), R8),
    "forest.pred.bar" => (() -> F(resR; addpred=true, predstyle="bar"), R8),
    "forest.pred.dist" => (() -> F(resR; addpred=true, predstyle="dist"), R8),
    "forest.weights" => (() -> F(resD; showweights=true), R10),
    "forest.header" => (() -> F(resD; header=["Trial and year"]), R10),
    "forest.header.F" => (() -> F(resD; header=false), R10),
    "forest.atransf" => (() -> F(resD; atransf=exp, at=log.([0.05, 0.25, 1, 4]), xlim=[-8, 6]), R10),
    "forest.transf" => (() -> F(resD; transf=exp), R10),
    "forest.order.prec" => (() -> F(resD; order="prec"), R10),
    "forest.order.yi" => (() -> F(resD; order="yi"), R10),
    "forest.order.vec" => (() -> F(resD; order=ord_year), R10),
    "forest.rows" => (() -> F(resD; rows=vcat(20:-1:16, 14:-1:10, 8:-1:6), ylim=[-1, 22]), R10),
    "forest.annotate.F" => (() -> F(resD; annotate=false), R10),
    "forest.digits" => (() -> F(resD; digits=[3.0, 1.0], level=90, refline=-0.5), R10),
    "forest.alim" => (() -> F(resD; alim=[-3, 1], steps=3, xlim=[-6, 4], olim=[-2.5, 0.8]), R10),
    "forest.col" => (() -> F(resD; col=["red", "blue"], colci="darkgreen", border="purple", shade="zebra", cex=0.8, pch=19, psize=1), R10),
    "forest.shade" => (() -> F(resD; shade=true, colshade="pink", lty=["solid", "dashed", "dotted"]), R10),
    "forest.ilab" => (() -> F(resD; ilab=hcat(Int.(AI), Int.(BI)), ilab_lab=["TB+", "TB-"], ilab_xpos=[-9.5, -8], xlim=[-12, 6]), R10),
    "forest.mlab" => (() -> F(resD; mlab="Pooled", slab=["Study $i" for i in 1:13], efac=[1, 2], plim=(0.8, 2)), R10),
    "forest.mods" => (() -> F(resMD), R10),
    # ablat + year (not centred): kappa(X'WX) = 2.2e11, and R disagrees with itself at this level: the same model with
    # year - 1966 (algebraically identical) moves R's fitted values by 4.3e-11 and the interval bounds by up to 5.5e-11
    # in absolute terms (3.1e-10 relative; measured with R 5.3-4). The gap to R here is at most 3.7e-11 absolute, so this
    # case alone gets an absolute allowance of 1e-10 (ABS_CASE) on top of rtol 1e-10.
    "forest.mods2" => (() -> F(resMD2; addfit=true), R10),
    "forest.OR" => (() -> F(resOR; atransf=exp), R10),
    "forest.mh" => (() -> F(mhOR), R10),
    "forest.peto" => (() -> F(peto; atransf=exp), R10),
    "forest.FE" => (() -> F(resF), R10),
    "forest.top" => (() -> F(resD; top=3, rowadj=0.1, textpos=[-9, 5]), R10),
    "forest.default" => (() -> FD(YI; vi=VI, slab=SLAB), R10),
    "forest.default.ci" => (() -> FD(YI; ci_lb=YI .- 1.96 .* sqrt.(VI), ci_ub=YI .+ 1.96 .* sqrt.(VI), slab=SLAB, showweights=true, order="obs"), R10),
    "forest.default.sei" => (() -> FD(YI; sei=sqrt.(VI), slab=SLAB, header=true, shade="zebra", atransf=exp), R10),
    "forest.default.subset" => (() -> FD(YI; vi=VI, slab=SLAB, subset=sub50, ilab=reshape(Int.(YEAR), :, 1), ilab_xpos=-4, xlim=[-8, 5]), R10),
    "funnel.sei" => (() -> G(resD; yaxis="sei"), R10),
    "funnel.vi" => (() -> G(resD; yaxis="vi"), R10),
    "funnel.seinv" => (() -> G(resD; yaxis="seinv"), R10),
    "funnel.vinv" => (() -> G(resD; yaxis="vinv"), R10),
    "funnel.wi" => (() -> G(resD; yaxis="wi"), R10),
    "funnel.REML" => (() -> G(resR), R8),
    "funnel.FE" => (() -> G(resF), R10),
    "funnel.mods" => (() -> G(resMD), R10),
    "funnel.addtau2" => (() -> G(resR; addtau2=true, level=[90, 95, 99], shade=["white", "gray55", "gray75"], hlines="darkgray"), R8),
    "funnel.back" => (() -> G(resD; back="lightblue", shade="gray85", hlines=NaN, refline=-0.5, lty=["dashed", "dotted"], pch=21, col="blue", bg="orange"), R10),
    "funnel.atransf" => (() -> G(resD; atransf=exp, at=log.([0.25, 0.5, 1, 2]), digits=[1.0, 2.0], steps=4), R10),
    "funnel.limits" => (() -> G(resD; xlim=[-3, 2], ylim=[0.6, 0], xlab="Effect", ylab="SE"), R10),
    "funnel.label" => (() -> G(resD; label="all", offset=0.5), R10),
    "funnel.labelout" => (() -> G(resD; label=3), R10),
    "funnel.legend" => (() -> G(resD; legend=true), R10),
    "funnel.legend.tau2" => (() -> G(resR; addtau2=true, legend=Dict("show" => "cis", "pos" => "topright")), R8),
    "funnel.type.rstandard" => (() -> G(resMD; type=:rstandard), R10),
    "funnel.type.rstudent" => (() -> G(resMD; type=:rstudent), R10),
    "funnel.OR.ni" => (() -> G(resOR; yaxis="sqrtni", ni=NI), R10),
    "funnel.mh" => (() -> G(mhOR), R10),
    "funnel.peto" => (() -> G(peto), R10),
    "funnel.mv" => (() -> G(mvfit), R8),
    "funnel.default" => (() -> GD(YI; vi=VI, yi_measure="RR"), R10),
    "funnel.default.ni" => (() -> GD(YI; vi=VI, ni=NI, yaxis="lni", yi_measure="RR"), R10),
    "funnel.default.sei" => (() -> GD(YI; sei=sqrt.(VI), yaxis="seinv", level=[95, 99], yi_measure="RR"), R10),
    "funnel.default.subset" => (() -> GD(YI; vi=VI, subset=sub50, yi_measure="RR"), R10),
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
@testset "group C" begin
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
println("\nplots-forest-funnel summary: ", npass, " pass, ", nfail, " fail of ", npass + nfail, " cases run (", nerrpass, " of ", nerr,
        " R-error cases reproduced; ", nskip, " expression labels skipped)")
isempty(failed) || println("failed: ", join(failed, ", "))
