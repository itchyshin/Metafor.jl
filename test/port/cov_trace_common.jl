# SPDX-License-Identifier: GPL-2.0-or-later
# Shared helpers of the runtests_cov_*.jl trace tests: compare a port trace with a recorded R trace (rule of planning/w3/TRACE-SPEC.md)
# and run a table of cases.  Needs MP (the Metafor module), JSON, Test, Logging, Printf and OUTDIR in Main before it is included.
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


"""run_cases(label, oracle, CASES, KNOWN_BROKEN; only=r".") runs each (name => (thunk, rtol)) against oracle["cases"][name]."""
function run_cases(label, oracle, CASES, KNOWN_BROKEN; only=r".")
    npass = 0; nfail = 0; failed = String[]
    @testset "$label" begin
        for (name, (thunk, rtol)) in CASES
            occursin(only, name) || continue
            ABS_NOW[] = get(ABS_CASE, name, 0.0)
            rcase = oracle["cases"][name]
            if haskey(rcase, "error")
                raised = try
                    with_logger(NullLogger()) do; thunk(); end
                    false
                catch e
                    e isa Exception
                end
                raised ? (npass += 1) : (nfail += 1; push!(failed, name); println("FAIL  $name  (R raises \"", rcase["error"], "\"; port did not)"))
                name in KNOWN_BROKEN ? (@test_broken raised) : (@test raised)
                continue
            end
            res = try
                with_logger(NullLogger()) do; thunk(); end
            catch e
                nfail += 1; push!(failed, name)
                println("FAIL  $name  port raised: ", sprint(showerror, e)[1:min(end, 240)])
                name in KNOWN_BROKEN ? (@test_broken false) : (@test false)
                continue
            end
            ok, msgs, gap = compare_case(name, rcase, res, rtol)
            if ok
                npass += 1
            else
                nfail += 1; push!(failed, name)
                println("FAIL  $name  (rtol ", rtol, ")")
                for m in msgs[1:min(end, 5)]; println("        ", m); end
            end
            name in KNOWN_BROKEN ? (@test_broken ok) : (@test ok)
        end
    end
    println("\n", label, " summary: ", npass, " pass, ", nfail, " fail")
    isempty(failed) || println("failed: ", join(failed, ", "))
    setdiff(Set(failed), KNOWN_BROKEN) == Set{String}() || error("unexpected failures: " * join(setdiff(Set(failed), KNOWN_BROKEN), ", "))
end
