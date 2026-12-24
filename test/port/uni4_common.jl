# SPDX-License-Identifier: GPL-2.0-only
# Helper for the runtests_uni4_*.jl suites: runs the cases of uni4_cases.json through rma_uni(), predict(), anova(),
# fitstats() and confint() and returns the same flat result as make_uni4.R (hexadecimal strings), and compares the two.
using Test, Logging, Printf, JSON
using Metafor
const MP = isdefined(Metafor, :MetaforPort) ? Metafor.MetaforPort : Metafor
ishex(s) = s isa AbstractString && (startswith(s, "0x") || startswith(s, "-0x"))
dec(v) = Union{Missing,Float64}[x === nothing ? missing : parse(Float64, x) for x in v]
decn(v) = Float64[x === nothing ? NaN : parse(Float64, x) for x in v]
function dcol(v)
    nn = [x for x in v if x !== nothing]
    (!isempty(nn) && !ishex(nn[1])) ? Union{Missing,String}[x === nothing ? missing : String(x) for x in v] : dec(v)
end
rows2m(r) = reduce(vcat, [permutedims(decn(x)) for x in r])
h1(z::Real) = (f = Float64(z); isnan(f) ? nothing : isinf(f) ? (f > 0 ? "Inf" : "-Inf") : @sprintf("%a", f))
h1(::Missing) = nothing
h1(::Nothing) = nothing
h1(z) = "__str__"
function hexv(v)
    v === nothing && return nothing
    v isa Missing && return Any[nothing]
    v isa AbstractString && return "__str__"
    v isa Real && return Any[h1(v)]
    v isa AbstractMatrix && return Any[h1(v[i, j]) for i in 1:size(v, 1) for j in 1:size(v, 2)]
    v isa AbstractArray && return Any[h1(x) for x in v]
    v isa Tuple && return Any[h1(x) for x in v]
    v isa AbstractDict && return hexv(collect(values(v)))
    return "__str__" * string(typeof(v))
end
function getf(o, n)
    s = Symbol(replace(n, "." => "_"))
    try; hasproperty(o, s) && return getproperty(o, s); catch; end
    try; return o[n]; catch; end
    return nothing
end
function pick(o, f)
    r = Dict{String,Any}()
    for n in f
        v = getf(o, n); v === nothing && continue
        r[n] = hexv(v)
    end
    return r
end
struct WLog <: AbstractLogger; msgs::Vector{String}; end
Logging.min_enabled_level(::WLog) = Logging.Warn
Logging.shouldlog(::WLog, a...) = true
Logging.handle_message(l::WLog, level, message, a...; kw...) = (push!(l.msgs, first(string(message), 200)); nothing)
const OUT = Dict{String,Any}()
function tojson(io, x)
    if x === nothing; print(io, "null")
    elseif x isa AbstractString; print(io, '"', replace(replace(x, "\\" => "\\\\"), "\"" => "\\\""), '"')
    elseif x isa Real; print(io, x)
    elseif x isa AbstractDict; print(io, "{"); first = true; for (k, v) in x; first || print(io, ","); first = false; tojson(io, string(k)); print(io, ":"); tojson(io, v); end; print(io, "}")
    else print(io, "["); first = true; for v in x; first || print(io, ","); first = false; tojson(io, v); end; print(io, "]"); end
end
function run(id, thunk)
    lg = WLog(String[])
    r = try
        with_logger(lg) do; redirect_stdout(thunk, devnull); end
    catch e
        haskey(ENV, "UNI4_ST") && (showerror(stderr, e, catch_backtrace()); println(stderr))
        Dict{String,Any}("__error__" => string(nameof(typeof(e))) * ": " * first(sprint(showerror, e), 300))
    end
    isempty(lg.msgs) || (r["__warnings__"] = unique(lg.msgs))
    OUT[id] = r; return r
end
const FIT = ["beta","se","zval","pval","ci.lb","ci.ub","tau2","se.tau2","QE","QEp","QM","QMp","I2","H2","R2","vb","k","p","dfs","ddf"]
const LS = ["alpha","se.alpha","zval.alpha","pval.alpha","ci.lb.alpha","ci.ub.alpha","va","QS","QSp"]
function uni4_run(C)
    empty!(OUT)
    for (ci, c) in enumerate(C)
        id = c["id"]
        data = NamedTuple{Tuple(Symbol.(keys(c["data"])))}(Tuple(dcol(v) for v in values(c["data"])))
        function spec(s)
            s === nothing && return nothing
            haskey(s, "formula") && return s["formula"]
            return reduce(hcat, [Float64.(coalesce.(data[Symbol(n)], NaN)) for n in s["cols"]])
        end
        o = Dict{Symbol,Any}()
        for (n, v) in c["opt"]
            o[Symbol(n)] = n == "weights" ? decn(v) : (ishex(v) ? parse(Float64, v) : (v isa AbstractVector ? Int[x for x in v] : v))
        end
        box = Any[nothing]
        run(id, () -> begin
            kw = copy(o)
            if c["mods"] !== nothing; kw[:mods] = spec(c["mods"]); kw[:data] = data; end
            if c["scale"] !== nothing; kw[:scale] = spec(c["scale"]); kw[:data] = data; end
            fit = rma_uni(decn(c["yi"]), decn(c["vi"]); kw...); box[1] = fit
            r = pick(fit, fit isa Metafor.RmaLs ? vcat(FIT, LS) : FIT)
            r["logLik"] = hexv(Float64(logLik(fit)[1])); r
        end)
        for (j, op) in enumerate(c["ops"])
            oid = "$(id)#$(j):$(op["op"])"
            if box[1] === nothing; OUT[oid] = Dict{String,Any}("__nofit__" => true); continue; end
            fit = box[1]; ao = Dict{Symbol,Any}()
            for (n, v) in op["opt"]
                ao[Symbol(n)] = n in ("newmods", "newscale", "X") ? rows2m(v) : n == "transf" ? (x -> exp.(x)) : v isa AbstractVector ? Int[x for x in v] : v
            end
            run(oid, () -> begin
                if op["op"] == "predict"
                    p = predict(fit; ao...); r = pick(p, ["pred","se","ci.lb","ci.ub","pi.lb","pi.ub"])
                    get(ao, :addx, false) && (r["X"] = hexv(getf(p, "X"))); r
                elseif op["op"] == "fitstats"
                    Dict{String,Any}("fs" => hexv(fitstats(fit).m))
                elseif op["op"] == "confint"
                    cc = confint(fit; ao...); r = Dict{String,Any}("random" => hexv(getf(cc, "random")))
                    fx = getf(cc, "fixed"); fx === nothing || (r["fixed"] = hexv(fx)); r
                else
                    pick(anova(fit; ao...), ["QM","QMdf","QMp","QS","QSdf","QSp","zval","pval","Xb","se"])
                end
            end)
        end
    end
    OUT
end

uni4_cases(ids) = filter(c -> c["id"] in ids, JSON.parsefile(joinpath(@__DIR__, "uni4_cases.json")))
uni4_oracle() = JSON.parsefile(joinpath(@__DIR__, "oracle_uni4.json"))
_h2f(x) = x === nothing ? NaN : x == "Inf" ? Inf : x == "-Inf" ? -Inf : parse(Float64, x)

"R's value r (list of hex strings, null = NA/NaN) against Julia's j, element by element."
function uni4_same(r, j; rtol=1e-9)
    j isa AbstractVector || return false
    length(r) == length(j) || return false
    all(zip(r, j)) do (a, b)
        x = _h2f(a); y = _h2f(b)
        (isnan(x) && isnan(y)) || x == y || abs(x - y) <= rtol * max(abs(x), abs(y), 1e-300) + 1e-14 * (isinf(x) ? 0 : 1)
    end
end

include("xfail_off_arm64_mac.jl")

# `xf`: the values ("case|name") that are strict expected failures off macOS arm64 (measured on x86-64 Linux, 22 December 2026)
"Test one case: every value R returned (or R's error message / warnings) against the port's."
function uni4_check(id; rtol=1e-9, xf=String[])
    cs = uni4_cases([id]); O = uni4_oracle(); Rr = Dict(k => v for (k, v) in O if k == id || startswith(k, id * "#"))
    J = uni4_run(cs)
    for (k, r) in Rr
        j = J[k]
        if haskey(r, "__error__")
            @test haskey(j, "__error__")
            # the text up to R's own typo in "do not the match dimensions" (the port says "do not match the dimensions")
            haskey(j, "__error__") && @test occursin(first(split(first(split(r["__error__"], "\n")), " do not")), j["__error__"])
            continue
        end
        if haskey(r, "__nofit__")
            @test haskey(j, "__nofit__")
            continue
        end
        @test !haskey(j, "__error__")
        haskey(j, "__error__") && (println(stderr, k, ": ", j["__error__"]); continue)
        for (n, v) in r
            n == "__warnings__" && (@test sort(v) == sort(get(j, n, String[])); continue)
            xf_test(xf, k * "|" * n, uni4_same(v, get(j, n, nothing); rtol=rtol))
        end
    end
    J
end
