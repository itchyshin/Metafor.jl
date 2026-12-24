# SPDX-License-Identifier: GPL-2.0-only
# Plots, round 5 (22 December 2026): seven differences from R's graphics calls, each checked against R metafor 5.3-4.
#   1. forest() of an rma.mh / rma.peto fit reads 'level' through predict(), as R does
#   2. addpoly() of a FE / EE / CE (or rma.mh / rma.peto) fit with addpred = TRUE: R warns and has no interval to draw
#      (predstyle "line"), or stops for any other predstyle
#   3. funnel() of a fit has no 'ni' argument in R (it reads x$ni); only funnel.default() takes sample sizes
#   4. forest() / forest.default() / forest.cumul() / addpoly(): formatC(width) pads to at least the longest string
#   5. qqnorm() takes xlim, ylim, xlab, ylab and main, labbe() takes lwd and main (R passes them on through '...')
#   6. a numeric lty of length 1 (2 for forest.rma) turns into a hex line type string in R and segments() stops
#   7. forest(addpred = TRUE) of a FE fit with moderators stops in R ("'from' must be of length 1")
# Oracle: oracle_plots_u3_round5/oracle_r.jsonl, made by make_oracle.R from cases.json (R's graphics calls, recorded by
# trace_lib.R; numbers as hexadecimal text; vectors longer than 300 are thinned the same way on both sides). Each case
# is run here with the port and the recorded calls are compared call by call: same functions in the same order, the same
# strings, numbers within a relative 1e-7 (the port and R agree to about 1e-10; the tolerance leaves room for other
# platforms). A case where R stops must stop here with the same message.
# Run: OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_plots_u3_round5.jl

using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const ODIR = joinpath(@__DIR__, "oracle_plots_u3_round5")
const CASES = JSON.parsefile(joinpath(ODIR, "cases.json"))
const ORACLE = Dict(String(r["id"]) => r for r in (JSON.parse(l) for l in eachline(joinpath(ODIR, "oracle_r.jsonl"))))
const RTOL = 1e-7

# ---------------------------------------------------------------- the fits (as in make_oracle.R)
const D = CASES["data"]
f64(k) = Float64.(D[k])
slab = String.(D["slab"]); yi = f64("yi"); vi = f64("vi"); ablat = f64("ablat"); year = f64("year")
AI, BI, CI, DI = f64("ai"), f64("bi"), f64("ci"), f64("di")
tabs = (ai=AI, bi=BI, ci=CI, di=DI)
M = Dict{String,Any}()
with_logger(NullLogger()) do
    M["D"] = rma_uni(yi, vi; method="DL", slab=slab, measure="RR")
    M["F"] = rma_uni(yi, vi; method="FE", slab=slab, measure="RR")
    M["R"] = rma_uni(yi, vi; method="REML", slab=slab, measure="RR")
    M["M"] = rma_uni(yi, vi; mods="~ablat", data=(ablat=ablat,), method="DL", slab=slab, measure="RR")
    M["MF"] = rma_uni(yi, vi; mods="~ablat", data=(ablat=ablat,), method="FE", slab=slab, measure="RR")
    M["M2"] = rma_uni(yi, vi; mods="~ablat+year", data=(ablat=ablat, year=year), method="DL", slab=slab, measure="RR")
    M["T"] = rma_uni(; measure="RR", ai=AI, bi=BI, ci=CI, di=DI, method="DL", slab=slab)
    M["H"] = rma_mh(ai=AI, bi=BI, ci=CI, di=DI, measure="OR", slab=slab)
    M["TFD"] = trimfill(M["D"]); M["TFF"] = trimfill(M["F"])
end

# ---------------------------------------------------------------- encoding of a recorded call (as in make_oracle.R)
hx(x) = isnan(x) ? "NA" : isinf(x) ? (x > 0 ? "Inf" : "-Inf") : "h:" * @sprintf("%a", Float64(x))
flat(v) = v === nothing ? Any["NULL"] : v === missing ? Any["NA"] :
    v isa Bool ? Any[hx(v ? 1.0 : 0.0)] : v isa Real ? Any[hx(v)] :
    v isa AbstractString ? (v in ("NA", "NaN") ? Any["NA"] : v in ("Inf", "-Inf") ? Any[String(v)] : Any["s:" * String(v)]) :
    v isa Symbol ? Any["s:" * String(v)] :
    v isa AbstractMatrix ? Any[e for x in vec(v) for e in flat(x)] :
    (v isa AbstractVector || v isa Tuple || v isa AbstractRange) ? Any[e for x in v for e in flat(x)] :
    Any["s:" * repr(v)]
const KEYS = Set(["x","y","x0","y0","x1","y1","xleft","ybottom","xright","ytop","a","b","h","v","at","side","mat","xlim","ylim","usr","col","border","bg","lty","pch","lwd","adj","pos","font","labels","text","legend"])
thin(t) = length(t) > 300 ? vcat(Any["LEN:$(length(t))"], t[1:211:end], t[end-2:end]) : t
function enc(calls)
    [Dict{String,Any}("fn" => c.fn, "a" => Dict{String,Any}(k => thin(flat(v)) for (k, v) in c.args if k in KEYS),
                      "usr" => c.usr === nothing ? nothing : thin(flat(c.usr))) for c in calls]
end

function conv(v)
    if v isa AbstractDict
        haskey(v, "@f") && return v["@f"] == "exp" ? exp : (x -> 2x)
    end
    if v isa AbstractVector
        all(x -> x isa Real && !(x isa Bool), v) && return Float64.(v)
        all(x -> x isa AbstractString, v) && return String.(v)
        return collect(v)
    end
    v
end
const INTKEYS = Set(["steps", "ci_res", "xvals", "arc_res", "seed", "reps", "pos"])
conv2(k, v) = (v isa Integer && !(v isa Bool) && !(k in INTKEYS)) ? Float64(v) : conv(v)
kwargs(d) = (; (Symbol(k) => conv2(k, v) for (k, v) in d)...)
calls_of(r) = r isa MP.Recorder ? r.calls : r.trace

function run_case(cs)
    fn = cs["fn"]; m = cs["model"]; a = cs["args"]
    if fn == "addpoly"
        r = MP.Recorder(); MP.forest_trace(M[m]; rec=r, kwargs(a["forest"])...)
        MP.addpoly_rma(M[a["polymodel"]]; rec=r, kwargs(a["poly"])...); return r.calls
    end
    kw = kwargs(a); x = get(M, m, nothing)
    fn == "forest" && return calls_of(MP.forest_trace(x; kw...))
    fn == "forest_default" && return calls_of(MP.forest_default_trace(yi; vi=vi, kw...))
    fn == "forest_cumul" && return calls_of(MP.forest_cumul_trace(MP.cumul_plot_data(x); kw...))
    if fn == "funnel"
        x isa AbstractDict && return calls_of(MP.funnel_trace(x["fit"]; fill=x["fill"], k_all=x["k.all"], slab=x["slab"], kw...))
        return calls_of(MP.funnel_trace(x; kw...))
    end
    fn == "labbe" && return calls_of(x isa MP.RmaUni ? MP.labbe(x; tables=tabs, draw=false, kw...) : MP.labbe(x; draw=false, kw...))
    fn == "qqnorm" && return calls_of(MP.qqnorm(x; draw=false, kw...))
    error("unknown fn $fn")
end

# ---------------------------------------------------------------- comparison
numtok(t) = startswith(t, "h:") ? parse(Float64, t[3:end]) : t == "Inf" ? Inf : t == "-Inf" ? -Inf : nothing
function same_tokens(a, b)
    a isa AbstractString && (a = [a]); b isa AbstractString && (b = [b])    # R writes a vector of length 1 as a string
    a == ["NULL"] && (a = []); b == ["NULL"] && (b = [])
    length(a) == length(b) || return false
    for (x, y) in zip(a, b)
        nx, ny = numtok(x), numtok(y)
        if nx !== nothing && ny !== nothing
            nx == ny && continue
            (isinf(nx) || isinf(ny)) && return false
            abs(nx - ny) <= RTOL * max(abs(nx), 1e-8) || return false
        else
            x == y || return false
        end
    end
    true
end
function compare(rt, pt)
    [c["fn"] for c in rt] == [c["fn"] for c in pt] || return "sequence of calls"
    for (i, (a, b)) in enumerate(zip(rt, pt))
        keys = collect(keys_of(a))
        for k in keys
            tb = get(b["a"], k, nothing)
            tb === nothing && return "call $i $(a["fn"]): key $k missing"
            same_tokens(a["a"][k], tb) || return "call $i $(a["fn"]): $k differs"
        end
        if get(a, "usr", nothing) !== nothing
            (b["usr"] !== nothing && same_tokens(a["usr"], b["usr"])) || return "call $i $(a["fn"]): usr differs"
        end
    end
    ""
end
keys_of(a) = keys(a["a"])

# R's message is matched on its first words (Julia says "ErrorException: ..." in front, ArgumentError for some)
@testset "plots, round 5: R's graphics calls" begin
    for cs in CASES["cases"]
        id = String(cs["id"]); o = ORACLE[id]
        @testset "$id" begin
            res = try
                local calls
                redirect_stdout(devnull) do
                    with_logger(NullLogger()) do
                        calls = run_case(cs)
                    end
                end
                (ok=true, trace=enc(calls))
            catch e
                (ok=false, err=sprint(showerror, e))
            end
            if o["ok"]
                @test res.ok
                res.ok && @test compare(o["trace"], res.trace) == ""
            else
                @test !res.ok
                res.ok || @test occursin(String(o["err"])[1:min(40, end)], res.err)
            end
        end
    end
end

# ---------------------------------------------------------------- the same fixes without R (messages and counts)
@testset "plots, round 5: direct checks" begin
    # 2. a warning for the missing prediction interval, an error for any predstyle but "line"
    f = M["F"]; r = MP.Recorder(); MP.forest_trace(f; rec=r)
    @test_logs (:warn, "Could not extract prediction interval bounds.") MP.addpoly_rma(f; rec=r, addpred=true)
    r = MP.Recorder(); MP.forest_trace(f; rec=r)
    @test_throws ErrorException("Cannot add prediction interval if 'pi.lb' and 'pi.ub' are unspecified.") MP.addpoly_rma(f; rec=r, predstyle="shade")
    # 3. the sample sizes of a fit are the ones stored in it; 'ni' is ignored
    @test_throws ErrorException("No sample size information stored in model object.") MP.funnel_trace(M["M"]; yaxis="ni", ni=fill(100.0, length(yi)))
    # 6. numeric lty of length 1 stops
    @test_throws ErrorException("invalid line type: must be length 2, 4, 6 or 8") MP.forest_trace(M["D"]; lty=2.0)
    @test MP.forest_trace(M["D"]; lty=[1.0, 2.0, 3.0]).trace isa Vector
    # 7. FE with moderators and addpred
    @test_throws ErrorException("'from' must be of length 1") MP.forest_trace(M["MF"]; addpred=true)
end
