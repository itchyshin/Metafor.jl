# SPDX-License-Identifier: GPL-2.0-only
# group "selmodel": compare Metafor selmodel (src/port/selmodel.jl) with real R (metafor 5.3-4).
# Oracle planning/w4/oracle-w4-selmodel.json (generator make-w4-selmodel.R beside it). The port fits each model
# itself. Default tolerance rtol 1e-10, atol 1e-12, with the documented per-quantity overrides of
# planning/w4/selmodel-tol.json (shared with the Python test; measured gaps in PROVENANCE-selmodel.md).
# Also checks the port's log-likelihood AT R's estimates (rtol 1e-10).
# Writes planning/w4/jl-w4-selmodel.json for the Python-vs-Julia check.  SEL_ONLY=<substring> runs a subset.
# Run: julia --project=test/port test/port/runtests_selmodel.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const SM = Metafor

const ROOT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/")
O = JSON.parsefile(ROOT * "oracle-w4-selmodel.json")
isnul(v) = v === nothing || (v isa AbstractDict && isempty(v))
const ONLY = get(ENV, "SEL_ONLY", "")
const CASES = [c for c in O["cases"] if isempty(ONLY) || occursin(ONLY, c["id"])]
const INP = O["inputs"]; const MODELS = O["models"]
const MATCHED_CASES = if SM._selr_on()
    path = joinpath(@__DIR__, "oracle_selmodel_identical", "selmodel-identical.json")
    reference = JSON.parsefile(path)
    if isequal(reference["spec"], MODELS["hack_ML"]) &&
       all(isequal(INP["hack"][key], values) for (key, values) in reference["inputs"])
        Dict(case["id"] => case for case in reference["cases"])
    else
        Dict()
    end
else
    Dict()
end
const RTOL = 1e-10; const ATOL = 1e-12
const TOLO = isfile(ROOT * "selmodel-tol.json") ? JSON.parsefile(ROOT * "selmodel-tol.json") : Dict{String,Any}()
const CASEO = isfile(ROOT * "selmodel-case-tol.json") ? JSON.parsefile(ROOT * "selmodel-case-tol.json") : Dict{String,Any}()
tolfor(cid, nm) = haskey(CASEO, cid) && haskey(CASEO[cid], nm) ? Tuple(Float64.(CASEO[cid][nm])) :
                  haskey(TOLO, nm) ? Tuple(Float64.(TOLO[nm])) : (RTOL, ATOL)

numz(z) = (isnul(z) || z == "NA") ? NaN : (z isa AbstractString ? parse(Float64, z) : float(z))
fv(v) = v isa AbstractVector ? Float64[numz(z) for z in v] : Float64[numz(v)]
const CTL = Dict("threshold" => 1e-12, "maxiter" => 1000)

struct Collect <: AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::Collect) = Logging.Warn
Logging.shouldlog(::Collect, args...) = true
Logging.handle_message(l::Collect, level, message, args...; kw...) = push!(l.msgs, string(message))
Logging.catch_exceptions(::Collect) = false

FITS = Dict{String,Any}()
function fit(mid)
    get!(FITS, mid) do
        s = Dict(k => (isnul(v) ? nothing : v) for (k, v) in MODELS[mid])
        d = Dict(k => fv(v) for (k, v) in INP[s["data"]])
        kw = Dict{Symbol,Any}(:method => s["method"], :control => CTL, :level => float(s["level"]), :weighted => s["weighted"])
        if s["mods"] !== nothing
            mods = s["mods"] isa AbstractVector ? String.(s["mods"]) : [String(s["mods"])]
            kw[:mods] = NamedTuple{Tuple(Symbol.(mods))}(Tuple(d[m] for m in mods))
        end
        s["tau2"] === nothing || (kw[:tau2] = float(s["tau2"]))
        s["weights"] === nothing || (kw[:weights] = d[s["weights"]])
        x = with_logger(NullLogger()) do
            rma_uni(d["yi"], d["vi"]; kw...)
        end
        ni = s["data"] == "bcg" ? d["ni"] : (s["ni"] === nothing ? nothing : d[s["ni"]])
        (x, ni)
    end
end

function kwfor(case)
    a = case["args"] isa AbstractDict ? case["args"] : Dict{String,Any}()
    kw = Dict{Symbol,Any}()
    for (k, v) in a
        if k in ("delta", "steps", "beta", "pval")
            kw[Symbol(k)] = fv(v)
        elseif k == "subset"
            kw[:subset] = fv(v) .!= 0
        elseif k == "control"
            c = Dict{String,Any}()
            for (ck, cv) in v
                c[ck] = cv isa AbstractVector ? fv(cv) : (cv isa AbstractDict ? Dict{String,Any}(cv) : (cv isa AbstractString && cv in ("Inf", "-Inf") ? parse(Float64, cv) : cv))
            end
            kw[:control] = c
        elseif k == "tau2"
            kw[:tau2] = float(v)
        else
            kw[Symbol(k)] = v
        end
    end
    kw
end

function getq(r, nm)
    nm == "fit.stats" && return r.fit_stats.ML
    nm == "precis" && return nothing
    nm == "pgrp" && return r.pgrp === nothing ? nothing : [g == 0 ? NaN : float(g) for g in r.pgrp]
    nm == "hest" && return Float64.(r.hest)
    nm in ("vb", "vd", "hessian") && return vec(getfield(r, Symbol(nm)))
    s = Symbol(replace(nm, "." => "_"))
    hasfield(typeof(r), s) || return nothing
    v = getfield(r, s)
    v isa Number ? [float(v)] : Float64.(v)
end

const QUANT = ["beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "tau2", "se.tau2", "ci.lb.tau2", "ci.ub.tau2",
    "delta", "se.delta", "zval.delta", "pval.delta", "ci.lb.delta", "ci.ub.delta", "vd", "ll", "ll0", "LRT",
    "LRTdf", "LRTp", "LRT.tau2", "LRTp.tau2", "QM", "QMp", "parms", "fit.stats", "pvals", "steps", "pgrp",
    "k0", "k1", "pval.min", "delta.min", "delta.max", "hessian", "hest"]

function close_!(fails, cid, nm, got, exp, tol)
    g = vec(Float64.(got)); e = vec(exp)
    length(g) == length(e) || (push!(fails, "$cid/$nm length $(length(g)) vs $(length(e))"); return)
    for i in eachindex(e)
        (isnan(e[i]) && isnan(g[i])) && continue
        (isnan(e[i]) != isnan(g[i])) && (push!(fails, "$cid/$nm[$i] NA pattern $(g[i]) vs $(e[i])"); continue)
        isinf(e[i]) && (g[i] == e[i] || push!(fails, "$cid/$nm[$i] Inf"); continue)
        isapprox(g[i], e[i]; rtol=tol[1], atol=tol[2]) || push!(fails, "$cid/$nm[$i]: $(g[i]) vs $(e[i]) (rel $(abs(g[i]-e[i])/abs(e[i])))")
    end
end

JL = Dict{String,Any}()
record(r) = Dict(nm => (v = getq(r, nm); v === nothing ? nothing : [isfinite(z) ? z : nothing for z in v]) for nm in QUANT)

function run_case(case)
    cid = case["id"]; fails = String[]
    x, ni = fit(case["model"])
    kw = kwfor(case)
    log = Collect(String[])
    r = try
        with_logger(log) do
            SM.selmodel(x; ni=ni, kw...)
        end
    catch e
        msg = e isa SM.NotImplementedInPort ? "NotImplementedInPort" : (hasfield(typeof(e), :msg) ? e.msg : sprint(showerror, e))
        JL[cid] = Dict("error" => msg)
        msg == "NotImplementedInPort" && return ["$cid: not ported; R: $(isnul(case["error"]) ? "fitted" : case["error"])"]
        isnul(case["error"]) && return ["$cid: port raised $(repr(msg)), R fitted"]
        msg == case["error"] || push!(fails, "$cid: error $(repr(msg)) vs R $(repr(case["error"]))")
        return fails
    end
    isnul(case["error"]) || return ["$cid: R raised $(repr(case["error"])), port did not"]
    E = case["result"]
    if haskey(E, "raw")
        close_!(fails, cid, "ptable", Float64[last(p) for p in r], fv(E["raw"]), (RTOL, ATOL))
        JL[cid] = Dict("ptable" => Float64[last(p) for p in r])
        return fails
    end
    JL[cid] = record(r)
    matched = get(MATCHED_CASES, cid, nothing)
    if matched !== nothing && all(isequal(matched[key], case[key]) for key in ("args", "model"))
        # The W4 oracle fitted the pre-serialization inputs. Use R's numeric
        # reference on the stored inputs where the matching R-order path runs.
        E = merge(E, Dict(key => value for (key, value) in matched["numeric"] if key in QUANT))
    end
    for nm in QUANT
        (haskey(E, nm) && !isnul(E[nm])) || continue
        g = getq(r, nm); g === nothing && continue
        t = tolfor(cid, nm)
        if nm == "hessian"      # entries compared relative to the largest entry of R's matrix
            e = fv(E[nm]); fin = filter(isfinite, e)
            t = (0.0, max(t[2], isempty(fin) ? 0.0 : t[1] * maximum(abs.(fin))))
        end
        close_!(fails, cid, nm, g, fv(E[nm]), t)
    end
    if !isnul(get(E, "ptable", nothing))
        first.(r.ptable) == String.(E["ptable"]["labels"]) || push!(fails, "$cid/ptable labels $(first.(r.ptable))")
        Float64.(last.(r.ptable)) == fv(E["ptable"]["k"]) || push!(fails, "$cid/ptable k")
    end
    r.type == E["type"] || push!(fails, "$cid/type")
    sort(unique(log.msgs)) == sort(String.(case["warnings"])) || push!(fails, "$cid: warnings $(sort(unique(log.msgs))) vs R $(case["warnings"])")
    fails
end

function ll_at_r(case)
    x, ni = fit(case["model"]); E = case["result"]
    kw = kwfor(case)
    for k in (:control, :skiphes, :skiphet, :delta, :tau2, :beta); delete!(kw, k); end
    ctl = Dict{String,Any}()
    c0 = get(kwfor(case), :control, Dict{String,Any}())
    for k in ("pval.min", "intCtrl", "delta.min", "delta.max", "tau2.max")
        haskey(c0, k) && (ctl[k] = c0[k])
    end
    isempty(ctl) || (kw[:control] = ctl)
    d_r = fv(E["delta"])
    a0 = kwfor(case)
    if haskey(a0, :delta) && length(a0[:delta]) == length(d_r)     # keep the user's fixed values
        d_r = [isnan(a0[:delta][j]) ? d_r[j] : a0[:delta][j] for j in eachindex(d_r)]
    end
    (E["type"] == "stepfun" && E["decreasing"] == true) && (d_r[1] = 1.0)
    kw[:beta] = fv(E["beta"]); kw[:delta] = d_r
    kw[:skiphes] = true; kw[:skiphet] = true; kw[:skipintcheck] = true
    (E["method"] in ("FE", "EE", "CE")) || (kw[:tau2] = fv(E["tau2"])[1])
    r = with_logger(NullLogger()) do
        SM.selmodel(x; ni=ni, kw...)
    end
    r.ll
end

npass = Ref(0); nfail = Ref(0)
let
    for case in CASES
        f = run_case(case)
        isempty(f) ? (npass[] += 1) : (nfail[] += 1; println("FAIL ", first(join(f, " || "), 600)))
    end
end
println("selmodel cases: $(npass[]) passed, $(nfail[]) failed")

nll = Ref(0); bad = String[]
let
    for case in CASES
        (isnul(case["error"]) && !isnul(case["result"]) && !haskey(case["result"], "raw") && case["result"]["type"] != "stepcon") || continue
        nll[] += 1
        ll = try ll_at_r(case) catch e; push!(bad, "$(case["id"]): $(sprint(showerror, e))"); continue end
        e = fv(case["result"]["ll"])[1]
        ok = abs(ll - e) <= ATOL + RTOL * abs(e)
        ok || push!(bad, "$(case["id"]): $ll vs $e")
    end
end
println("ll at R estimates: $(nll[]) cases, $(length(bad)) problems"); foreach(println, bad)
isempty(ONLY) && open(ROOT * "jl-w4-selmodel.json", "w") do io; JSON.print(io, JL); end
@testset "selmodel" begin
    @test nfail[] == 0
    @test isempty(bad)
end
