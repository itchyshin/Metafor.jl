# SPDX-License-Identifier: GPL-2.0-only
# group "influence": compare Metafor.InfluenceFamily (src/port/influence.jl) with real R (metafor 5.3-4).
# Oracle planning/w4/oracle-w4-influence.json (generator make-w4-influence.R beside it); one test per oracle case.
# Default tolerance rtol 1e-10, atol 1e-12; rma.mv cases with reestimate=TRUE use the documented optimiser
# override (PROVENANCE-influence.md).  Writes planning/w4/jl-w4-influence.json for the Python-vs-Julia check.
# Run: julia --project=test/port test/port/runtests_influence.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
include(joinpath(@__DIR__, "..", "..", "src", "port", "influence.jl"))
const SubMod = InfluenceFamily

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/oracle-w4-influence.json")
const JLOUT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/jl-w4-influence.json")
O = JSON.parsefile(ORACLE)
const CASES = O["cases"]; const INP = O["inputs"]; const MODELS = O["models"]
const RTOL = 1e-10; const ATOL = 1e-12
const MV_REEST_TOL = (1e-4, 1e-6)   # measured gaps in PROVENANCE-influence.md

fv(v) = Float64[z === nothing ? NaN : float(z) for z in v]
const B = INP["bcg"]
const BCG = Dict{String,Any}(k => (k == "alloc" ? String.(v) : fv(v)) for (k, v) in B)
const VI = BCG["vi"]
matR(m) = reshape(fv(m["data"]), m["nrow"], m["ncol"])

function uni_model(mid)
    s = MODELS[mid]
    yi = BCG[s["yi"]]
    mods = s["mods"] === nothing ? nothing : (m = s["mods"] isa AbstractVector ? s["mods"] : [s["mods"]];
                                              NamedTuple{Tuple(Symbol.(m))}(Tuple(BCG[c] for c in m)))
    kw = Dict{Symbol,Any}(:method => s["method"], :measure => "RR")
    get(s, "test", nothing) === nothing || (kw[:test] = s["test"])
    get(s, "weights", nothing) == "invvi" && (kw[:weights] = 1 ./ VI)
    get(s, "weighted", true) == false && (kw[:weighted] = false)
    with_logger(NullLogger()) do
        rma_uni(yi, VI; mods=mods, kw...)
    end
end

function mh_model(mid)
    s = MODELS[mid]
    ai, bi, ci, di = copy(BCG["tpos"]), copy(BCG["tneg"]), copy(BCG["cpos"]), copy(BCG["cneg"])
    s["tab"] == "NA" && (ai = fv(INP["tabNA"]["tpos"]))
    s["tab"] == "zero" && (ai = fv(INP["tab0"]["tpos"]); ci = fv(INP["tab0"]["cpos"]))
    s["class"] == "rma.peto" ? SubMod.rma_peto_with_data(; ai=ai, bi=bi, ci=ci, di=di) :
        SubMod.rma_mh_with_data(; ai=ai, bi=bi, ci=ci, di=di, measure=s["measure"])
end

const KON = Dict{String,Vector{Float64}}(k => fv(v) for (k, v) in INP["kon"])
const BER = (yi=fv(INP["berkey"]["yi"]), trial=fv(INP["berkey"]["trial"]), outcome=String.(INP["berkey"]["outcome"]))
const BER_V = matR(INP["berkey"]["V"])

function mv_model(mid, fixed)
    s = MODELS[mid]
    kw = Dict{Symbol,Any}()
    if fixed
        if s["data"] == "kon"
            kw[:sigma2] = fv(s["sigma2"])
        else
            kw[:tau2] = fv(s["tau2"]); kw[:rho] = [float(s["rho"])]
        end
    end
    if s["data"] == "kon"
        d = (yi=KON[s["yi"]], vi=KON["vi"], district=KON["district"], school=KON["school"], year=KON["year"])
        mods = get(s, "mods", nothing) == "year" ? "~ year" : nothing
        return SubMod.rma_mv_with_data(d.yi, d.vi; mods=mods, random="~ 1 | district/school", data=d, kw...)
    end
    SubMod.rma_mv_with_data(BER.yi, BER_V; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=BER, kw...)
end

const CACHE = Dict{Any,Any}()
function model(mid, fixed=false)
    get!(CACHE, (mid, fixed)) do
        cl = MODELS[mid]["class"]
        cl == "rma.uni" ? uni_model(mid) : cl in ("rma.mh", "rma.peto") ? mh_model(mid) : mv_model(mid, fixed)
    end
end

function run_case(c)
    a = c["args"] isa AbstractDict ? c["args"] : Dict{String,Any}(); cl = MODELS[c["model"]]["class"]; fn = c["fn"]; na = c["na"]
    fixed = cl == "rma.mv" && (fn in ("hatvalues", "rstandard") || get(a, "reestimate", true) == false)
    x = model(c["model"], fixed)
    tr = get(a, "transf", nothing) == "exp" ? exp : (get(a, "transf", nothing) === true ? true : nothing)
    if cl == "rma.mv"
        clv = haskey(a, "cluster") ? (a["cluster"] == "district" ? KON["district"] : BER.trial) : nothing
        re = get(a, "reestimate", true)
        fn == "hatvalues" && return SubMod.hatvalues(x; type=a["type"], na_action=na)
        fn == "rstandard" && return SubMod.rstandard(x; cluster=clv, na_action=na)
        fn == "rstudent" && return SubMod.rstudent(x; cluster=clv, reestimate=re, na_action=na)
        fn == "cooks.distance" && return SubMod.cooks_distance(x; cluster=clv, reestimate=re, btt=get(a, "btt", nothing), na_action=na)
        fn == "dfbetas" && return SubMod.dfbetas(x; cluster=clv, reestimate=re, na_action=na)
    end
    fn == "hatvalues" && return SubMod.hatvalues(x; type=a["type"], na_action=na)
    fn == "weights" && return SubMod.weights(x; type=a["type"], na_action=na)
    fn == "rstandard" && return (x isa SubMod.MhPetoRefit ? SubMod.rstandard(x; na_action=na) : SubMod.rstandard(x; type=get(a, "type", "marginal"), na_action=na))
    fn == "rstudent" && return SubMod.rstudent(x; na_action=na)
    fn == "influence" && return SubMod.influence(x; btt=get(a, "btt", nothing), na_action=na)
    fn == "cooks.distance" && return SubMod.cooks_distance(x; na_action=na)
    fn == "dfbetas" && return SubMod.dfbetas(x; na_action=na)
    fn == "leave1out" && return SubMod.leave1out(x; cluster=get(a, "cluster", nothing) == "alloc" ? BCG["alloc"] : nothing,
                                             transf=tr, na_action=na)
    if fn == "cumul"
        order = haskey(a, "order") ? BCG[a["order"]] : nothing
        return SubMod.cumul(x; order=order, transf=tr, collapse=get(a, "collapse", false), decreasing=get(a, "decreasing", false),
                        digits=get(a, "digits", nothing), na_action=na)
    end
    error("unknown fn $fn")
end

# normalise to the JSON shape of the oracle
norm(v::AbstractDict) = Dict{String,Any}(string(k) => norm(z) for (k, z) in v)
norm(v::AbstractMatrix) = Dict{String,Any}("nrow" => size(v, 1), "ncol" => size(v, 2), "data" => [isnan(z) ? nothing : z for z in vec(float.(v))])
norm(v::AbstractVector{<:AbstractString}) = String.(v)
norm(v::AbstractVector{Bool}) = Float64.(v)
norm(v::AbstractVector) = Any[z isa AbstractString ? z : (z === missing || isnan(float(z)) ? nothing : float(z)) for z in v]   # missing = R's NA
norm(v::Bool) = float(v)
norm(v::Number) = isnan(float(v)) ? nothing : float(v)
norm(v::AbstractString) = v
norm(::Nothing) = nothing

strs(v) = [z isa Number && isinteger(z) ? string(Int(z)) : string(z) for z in v]

function compare(exp, got, path, tol, probs)
    if exp isa AbstractDict && haskey(exp, "nrow") && haskey(exp, "data")
        (got isa AbstractDict && get(got, "nrow", -1) == exp["nrow"] && get(got, "ncol", -1) == exp["ncol"]) ||
            (push!(probs, "$path: matrix shape"); return)
        return compare(exp["data"], got["data"], path, tol, probs)
    end
    if exp isa AbstractDict
        got isa AbstractDict || (push!(probs, "$path: expected list"); return)
        for (k, ev) in exp
            k == "data" && continue
            haskey(got, k) || (push!(probs, "$path.$k: missing in port"); continue)
            compare(ev, got[k], "$path.$k", tol, probs)
        end
        return
    end
    ev = exp isa AbstractVector ? exp : [exp]
    gv = got isa AbstractVector ? got : [got]
    length(ev) == length(gv) || (push!(probs, "$path: length $(length(ev)) vs $(length(gv))"); return)
    if any(z -> z isa AbstractString, ev) || any(z -> z isa AbstractString, gv)
        strs(ev) == strs(gv) || push!(probs, "$path: $(strs(ev)[1:min(end,5)]) vs $(strs(gv)[1:min(end,5)])")
        return
    end
    e = fv(ev); g = fv(gv)
    isnan.(e) == isnan.(g) || (push!(probs, "$path: NA pattern differs"); return)
    rt, at = tol
    for i in eachindex(e)
        isnan(e[i]) && continue
        if abs(g[i] - e[i]) > at + rt * abs(e[i])
            push!(probs, "$path[$i]: $(g[i]) vs $(e[i]) (gap $(abs(g[i]-e[i])))"); return
        end
    end
end

tolfor(c) = (MODELS[c["model"]]["class"] == "rma.mv" && (c["args"] isa AbstractDict ? get(c["args"], "reestimate", true) : true) &&
             c["fn"] in ("rstudent", "cooks.distance", "dfbetas")) ? MV_REEST_TOL :
            (startswith(c["id"], "REML_mods/") || startswith(c["id"], "kon_mods/")) ? (1e-9, 1e-9) : (RTOL, ATOL)

results = Dict{String,Any}()
nfail = 0
@testset "influence vs R" begin
    for c in CASES
        id = c["id"]
        if c["error"] !== nothing
            ok = try
                run_case(c); false
            catch e
                msg = e isa ArgumentError ? e.msg : sprint(showerror, e)
                occursin(msg, c["error"]) || (println("ERRMSG ", id, ": ", msg, " | R: ", c["error"]); false)
                occursin(msg, c["error"])
            end
            ok || (global nfail += 1; println("FAIL ", id, ": R raised ", c["error"]))
            @test ok
            continue
        end
        got = try
            norm(run_case(c))
        catch e
            global nfail += 1
            println("FAIL ", id, ": ", first(sprint(showerror, e), 300)); @test false; continue
        end
        results[id] = got
        exp = c["result"]
        exp isa AbstractDict || (exp = Dict("value" => exp); got = Dict("value" => got))
        probs = String[]
        compare(exp, got, id, tolfor(c), probs)
        isempty(probs) || (global nfail += 1; println("FAIL ", join(probs[1:min(end, 4)], " ; ")))
        @test isempty(probs)
    end
    open(JLOUT, "w") do io
        JSON.print(io, results)
    end
    println("julia wrapfit influence: ", length(CASES) - nfail, " passed, ", nfail, " failed of ", length(CASES))
end
