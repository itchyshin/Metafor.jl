# SPDX-License-Identifier: GPL-2.0-only
# Port run and comparison of lane jl-w2-text-formula-utils-r2 (6 Dec 2026; the runner of lane jl-w2-text-formula-utils with ONE change: the software-sentence marker): emmprep, emmprep_args, reporter, setmfopt, reset_mfopt, set_mfopt_raw,
# formula, formula_rma, deparse_formula, update_formula, r_abbreviate, rtext, rtext_infl, rtext_ranktest, rtext_tes, rclass, rwidth, colattrs,
# setattr!, attr, fit_call, set_seed, rnorm_r of the Julia port against R metafor 5.3-4.
# Oracle: oracle-jl-w2-text-formula-utils.json (make-jl-w2-text-formula-utils.R). Rules: TOLERANCE.md, SPEC.md (written before any run).
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 ~/.juliaup/bin/julia --project=env-scratch run-jl-w2-text-formula-utils.jl
# ORACLE=<file> OUT=<file> change input / output. SMOKE=1: harness smoke test (prints only exceptions and where they were thrown, no pass / fail).
# SELFTEST=1: the port is not called; the decoded R value is compared with the R value (tests the decode and compare code only).
# This subprocess starts with the package project and needs the test-only JSON dependency.
let test_project = dirname(@__DIR__)
    test_project in LOAD_PATH || push!(LOAD_PATH, test_project)
end
using Logging, JSON, LinearAlgebra
include(get(ENV, "PORT_SRC", "/Users/z3437171/metafor-work/Metafor.jl-m2/src/Metafor.jl"))   # L5: port source given by PORT_SRC
const MP = Metafor
include(joinpath(@__DIR__, "emm_adapter.jl"))   # L5: the adapter (only addition besides the case filter and the portval wrapper)
const INITIAL_MFOPT = deepcopy(MP.getmfopt())          # option state at package load, read before anything else
const HERE = @__DIR__
const LANE = "jl-w2-text-formula-utils-r2"
const O = JSON.parsefile(get(ENV, "ORACLE", joinpath(HERE, "oracle-$LANE.json")))
const OUTFILE = get(ENV, "OUT", joinpath(HERE, "results-$LANE.json"))
const SMOKE = get(ENV, "SMOKE", "") == "1"
const SELFTEST = get(ENV, "SELFTEST", "") == "1"
const TOL_A = (rtol=1e-10, atol=1e-12); const TOL_B = (rtol=1e-6, atol=1e-8)
quiet(f) = with_logger(f, NullLogger())
normws(s) = join(split(String(s)), " ")
nob(s) = replace(String(s), r"\s" => "")
short(x, n=300) = (s = x isa AbstractString ? String(x) : repr(x); length(s) <= n ? s : first(s, n) * "...")
errtext(e) = e isa ArgumentError ? e.msg : e isa ErrorException ? e.msg : sprint(showerror, e)

# ------------------------------------------------------------------ data
const CHRCOLS = ("alloc", "author", "slab_auth", "slab_long", "slab_utf")
const INTCOLS = ("trial", "year", "tpos", "tneg", "cpos", "cneg", "district", "school")
numz(z) = z === nothing ? missing : z == "NA" ? missing : z == "Inf" ? Inf : z == "-Inf" ? -Inf : parse(Float64, z)
function mkcol(k, v)
    k in CHRCOLS && return String[String(z) for z in v]
    x = [numz(z) for z in v]
    k in INTCOLS && return Int[Int(z) for z in x]
    any(ismissing, x) ? Union{Missing,Float64}[z for z in x] : Float64[z for z in x]
end
mkdata(d) = (ks = collect(keys(d)); NamedTuple{Tuple(Symbol.(ks))}(Tuple(mkcol(k, d[k]) for k in ks)))
const DATA = Dict{String,Any}(String(k) => mkdata(v) for (k, v) in O["data"])
rowsof(r) = r isa AbstractVector ? Int[Int(z) for z in r] : Int[Int(r)]
subrows(d, rows) = NamedTuple{keys(d)}(Tuple(c[rows] for c in values(d)))
cols(d, names) = NamedTuple{Tuple(Symbol.(names))}(Tuple(getfield(d, Symbol(n)) for n in names))
getds(name, rows) = (d = DATA[name]; rows === nothing ? d : subrows(d, rowsof(rows)))

# ------------------------------------------------------------------ fits (the same spec as mkfit() in the oracle script; arguments in R's order)
struct FitFail; e::Any; end
function fitparts(s)
    d = getds(s["ds"], get(s, "rows", nothing)); cl = s["cls"]
    tab = Pair{Symbol,Any}[:ai => :tpos, :bi => :tneg, :ci => :cpos, :di => :cneg, :data => d]
    cl == "mh" && return (MP.rma_mh, (), vcat(tab, Pair{Symbol,Any}[:measure => s["measure"]]))
    cl == "peto" && return (MP.rma_peto, (), tab)
    if cl == "glmm"
        haskey(s, "mods") && push!(tab, :mods => s["mods"])
        push!(tab, :measure => "OR"); push!(tab, :model => "UM.FS")
        return (MP.rma_glmm, (), tab)
    end
    kw = Pair{Symbol,Any}[:data => d]
    haskey(s, "mods") && push!(kw, :mods => (s["mods"] == "cbind:ablat" ? :ablat : s["mods"]))
    for k in ("method", "test", "level", "measure", "weighted"); haskey(s, k) && push!(kw, Symbol(k) => s[k]); end
    haskey(s, "slab") && push!(kw, :slab => Symbol(s["slab"]))
    if cl == "mv"
        push!(kw, :random => s["random"])
        return (MP.rma_mv, (:yi, :vi), kw)
    end
    haskey(s, "scale") && push!(kw, :scale => s["scale"])
    get(s, "weights", false) === true && push!(kw, :weights => :w)
    pos = haskey(s, "yiform") ? (s["yiform"], :vi) : (:yi, :vi)
    return (MP.rma_uni, pos, kw)
end
function buildfit(s; via::Bool=false)
    fn, pos, kw = fitparts(s)
    sel = s["cls"] == "sel"
    base = (via && !sel) ? MP.fit_call(fn, pos...; kw...) : fn(pos...; kw...)
    sel || return base
    return via ? MP.fit_call(MP.selmodel, base; type=s["seltype"]) : MP.selmodel(base; type=s["seltype"])
end
const FITCACHE = Dict{String,Any}()
function getfit(k; via::Bool=false)
    key = via ? k * "#via" : k
    f = get!(FITCACHE, key) do
        try quiet(() -> buildfit(O["fits"][k]; via=via)) catch e; FitFail(e) end
    end
    f isa FitFail && throw(f)
    f
end
Base.showerror(io::IO, f::FitFail) = print(io, "fit failed in the port: ", first(sprint(showerror, f.e), 300))

# ------------------------------------------------------------------ decode an encoded R value into a Julia argument
ival(z) = ismissing(z) ? missing : (isfinite(z) && isinteger(z) && abs(z) < 2.0^53) ? Int(z) : z
function dec(e)
    t = e["t"]
    t == "null" && return nothing
    if t == "text"; return join(e["lines"], "\n"); end
    if t == "chr"
        v = Any[x === nothing ? missing : String(x) for x in e["v"]]
        return length(v) == 1 ? v[1] : any(ismissing, v) ? Union{Missing,String}[x for x in v] : String[x for x in v]
    elseif t == "lgl"
        v = Any[x === nothing ? missing : x for x in e["v"]]
        return length(v) == 1 ? v[1] : any(ismissing, v) ? Union{Missing,Bool}[x for x in v] : Bool[x for x in v]
    elseif t == "num"
        x = Any[numz(s) for s in e["v"]]
        allint = all(z -> ismissing(z) || (isfinite(z) && isinteger(z)), x)
        vals = allint ? Any[ival(z) for z in x] : x
        nm = get(e, "names", nothing); dm = get(e, "dim", nothing)
        nm !== nothing && return NamedTuple{Tuple(Symbol.(nm))}(Tuple(vals))
        dm !== nothing && return reshape(Float64[ismissing(z) ? NaN : z for z in x], Int.(dm)...)
        return length(vals) == 1 ? vals[1] : [z for z in vals]
    elseif t == "list"
        nm = get(e, "names", nothing); items = Any[dec(i) for i in e["items"]]
        return nm === nothing ? items : NamedTuple{Tuple(Symbol.(nm))}(Tuple(items))
    end
    error("dec: unknown type $t")
end
# a raw option state: an R list is the port's own list type (a vector of name => value pairs)
decraw(e) = e["t"] == "list" ? Pair{String,Any}[String(n) => dec(i) for (n, i) in zip(something(get(e, "names", nothing), String[]), e["items"])] : dec(e)
kwof(x) = x === nothing ? Pair{Symbol,Any}[] : x isa AbstractDict ? Pair{Symbol,Any}[Symbol(replace(String(k), "." => "_")) => (v == "Inf" ? Inf : v) for (k, v) in x] :
          isempty(x) ? Pair{Symbol,Any}[] : error("kwof: unexpected argument list")

# ------------------------------------------------------------------ compare
mutable struct St; tol; issues::Vector{String}; maxrel::Float64; failgap::Float64; nnum::Int; end
St(tol) = St(tol, String[], 0.0, 0.0, 0)
iss!(S, m) = (push!(S.issues, first(String(m), 500)); nothing)
normlines(ls) = (v = String[rstrip(String(l)) for l in ls]; while !isempty(v) && v[1] == ""; popfirst!(v); end; while !isempty(v) && v[end] == ""; pop!(v); end; v)
function cmptext!(S, rlines, p, lab)
    pl = p isa AbstractString ? split(p, "\n") : (p isa AbstractVector && all(x -> x isa AbstractString, p)) ? p : nothing
    pl === nothing && return iss!(S, "$lab: port value is not text ($(typeof(p)))")
    a = normlines(rlines); b = normlines(pl)
    a == b && return nothing
    i = findfirst(j -> j > length(a) || j > length(b) || a[j] != b[j], 1:max(length(a), length(b)))
    iss!(S, "$lab: text differs at line $i of $(length(a)) (port has $(length(b)) lines): R \"$(i <= length(a) ? a[i] : "<no line>")\" port \"$(i <= length(b) ? b[i] : "<no line>")\"")
end
isnumel(z) = (z isa Real && !(z isa Bool)) || z === missing || z === nothing
function pnames(p)
    p isa NamedTuple && return (String[String(k) for k in keys(p)], true)
    p isa MP.NamedVec && return (String[String(k) for k in p.names], true)
    (p isa AbstractVector && !isempty(p) && all(x -> x isa Pair, p)) && return (String[String(x.first) for x in p], true)
    p isa AbstractDict && return (sort!(String[String(k) for k in keys(p)]), false)
    return (nothing, true)
end
function pitems(p, names)      # the items of a named port container in the order `names`
    p isa NamedTuple && return Any[getfield(p, Symbol(n)) for n in names]
    p isa MP.NamedVec && return Any[p.values[findfirst(==(n), p.names)] for n in names]
    p isa AbstractDict && return Any[first(v for (k, v) in p if String(k) == n) for n in names]
    return Any[first(x.second for x in p if String(x.first) == n) for n in names]
end
function chknames!(S, rn, p, lab)   # returns the port items in R's name order, or nothing when the names do not agree
    pn, ordered = pnames(p)
    if rn === nothing
        pn === nothing || return (iss!(S, "$lab: port value has names $(short(pn, 120)), R has none"); nothing)
        return p
    end
    rn = String[n === nothing ? "NA" : String(n) for n in rn]
    pn === nothing && return (iss!(S, "$lab: R names $(short(rn, 120)), port value has no names ($(typeof(p)))"); nothing)
    ok = ordered ? pn == rn : sort(pn) == sort(rn)
    ok || return (iss!(S, "$lab: names differ: R $(short(rn, 200)) port $(short(pn, 200))"); nothing)
    return pitems(p, rn)
end
function cmpnum!(S, rvals, pv, lab)
    w = Float64[(z = numz(s); ismissing(z) ? NaN : z) for s in rvals]
    g = Float64[(z === missing || z === nothing) ? NaN : Float64(z) for z in pv]
    S.nnum += 1
    length(g) == length(w) || return iss!(S, "$lab: length $(length(g)) vs R $(length(w))")
    for i in eachindex(w)
        if isnan(w[i]) || isnan(g[i])
            (isnan(w[i]) && isnan(g[i])) || iss!(S, "$lab[$i]: port $(g[i]), R $(w[i]) (NA position)")
        elseif isinf(w[i]) || isinf(g[i])
            w[i] == g[i] || iss!(S, "$lab[$i]: port $(g[i]), R $(w[i])")
        else
            d = abs(g[i] - w[i]); rel = w[i] == 0 ? d : d / abs(w[i])
            if d <= S.tol.atol + S.tol.rtol * abs(w[i])
                S.maxrel = max(S.maxrel, rel)
            else
                S.failgap = max(S.failgap, rel)
                iss!(S, "$lab[$i]: port $(repr(g[i])), R $(repr(w[i])) (abs gap $(d), rel $(rel))")
            end
        end
    end
    nothing
end
function cmpval!(S, rv, p, lab)
    t = rv["t"]
    if t == "null"
        ok = p === nothing || ((p isa Union{AbstractArray,AbstractDict,NamedTuple,Tuple}) && isempty(p))
        ok || iss!(S, "$lab: R NULL, port $(short(p, 200))")
    elseif t == "text"
        cmptext!(S, rv["lines"], p, lab)
    elseif t == "chr" || t == "lgl" || t == "num"
        rn = get(rv, "names", nothing); dm = get(rv, "dim", nothing)
        q = p
        if rn !== nothing || pnames(p)[1] !== nothing
            q = chknames!(S, rn, p, lab); q === nothing && return nothing
        end
        if dm !== nothing
            (q isa AbstractArray && collect(size(q)) == Int.(dm)) || return iss!(S, "$lab: R dim $(Int.(dm)), port $(q isa AbstractArray ? collect(size(q)) : typeof(q))")
        elseif q isa AbstractArray && ndims(q) > 1
            return iss!(S, "$lab: R has no dim, port is an array of size $(size(q))")
        end
        v = q isa AbstractArray ? vec(collect(q)) : q isa Tuple ? collect(q) : Any[q]
        if t == "chr"
            all(x -> x isa AbstractString || x === missing || x === nothing, v) || return iss!(S, "$lab: R character, port $(short(p, 200)) ($(typeof(p)))")
            a = Any[x === nothing ? nothing : String(x) for x in rv["v"]]; b = Any[(x === missing || x === nothing) ? nothing : String(x) for x in v]
            a == b || iss!(S, "$lab: R $(short(a, 220)) port $(short(b, 220))")
        elseif t == "lgl"
            all(x -> x isa Bool || x === missing || x === nothing, v) || return iss!(S, "$lab: R logical, port $(short(p, 200)) ($(typeof(p)))")
            a = Any[x for x in rv["v"]]; b = Any[(x === missing || x === nothing) ? nothing : x for x in v]
            a == b || iss!(S, "$lab: R $(short(a, 220)) port $(short(b, 220))")
        else
            all(isnumel, v) || return iss!(S, "$lab: R numeric, port $(short(p, 200)) ($(typeof(p)))")
            cmpnum!(S, rv["v"], v, lab)
        end
    elseif t == "list"
        rn = get(rv, "names", nothing); ritems = rv["items"]
        if isempty(ritems)
            ok = p === nothing || ((p isa Union{AbstractArray,AbstractDict,NamedTuple,Tuple}) && isempty(p))
            return ok ? nothing : iss!(S, "$lab: R empty list, port $(short(p, 200))")
        end
        if rn === nothing
            (p isa AbstractVector || p isa Tuple) && length(p) == length(ritems) || return iss!(S, "$lab: R unnamed list of $(length(ritems)), port $(short(p, 200))")
            for (i, ri) in enumerate(ritems); cmpval!(S, ri, p[i], "$lab[[$i]]"); end
        else
            q = chknames!(S, rn, p, lab); q === nothing && return nothing
            for (i, ri) in enumerate(ritems); cmpval!(S, ri, q[i], "$lab\$$(rn[i])"); end
        end
    else
        iss!(S, "$lab: unknown oracle type $t")
    end
    nothing
end
function rget(rv, name)
    i = findfirst(==(name), rv["names"])
    i === nothing ? nothing : rv["items"][i]
end
const RNULL = Dict{String,Any}("t" => "null")

# ------------------------------------------------------------------ helpers of the families
function capture_stdout(f)
    path, io = mktemp()
    try
        redirect_stdout(io) do
            f()
        end
        flush(io)
    finally
        close(io)
    end
    s = read(path, String); rm(path; force=true); s
end
function fragments(text)
    L = String[String(l) for l in split(String(text), "\n")]
    miss = Dict(f => ["<report structure not found>"] for f in ("header", "setup", "methods", "software", "results", "notes", "references"))
    i1 = findfirst(==("---"), L); i1 === nothing && return miss
    h2 = findnext(==("---"), L, i1 + 1); h2 === nothing && return miss
    im = findfirst(l -> startswith(l, "## Methods"), L); ir = findfirst(l -> startswith(l, "## Results"), L)
    inn = findfirst(l -> startswith(l, "## Notes"), L); irf = findfirst(l -> startswith(l, "## References"), L)
    (im === nothing || ir === nothing || inn === nothing || irf === nothing || !(h2 < im < ir < inn < irf)) && return miss
    M = join(L[im:ir-1], "\n")
    k = findfirst(r"The analysis was carried out using (R|Julia) \(version", M)   # -r2: the marker of TOLERANCE.md rule 4 (the first lane cut at the shorter text: harness fault 2)
    soft = k === nothing ? "" : M[first(k):end]
    meth = k === nothing ? M : M[1:prevind(M, first(k))]
    Dict("header" => L[1:h2], "setup" => L[h2+1:im-1], "methods" => split(meth, "\n"), "software" => split(soft, "\n"),
         "results" => L[ir:inn-1], "notes" => L[inn:irf-1], "references" => L[irf:end])
end
const REPCACHE = Dict{String,Any}()
function reprun(a, callstr)
    get!(REPCACHE, a["rep"]) do
        try
            fit = getfit(a["fit"]); dir = mktempdir()
            kw = Pair{Symbol,Any}[:dir => dir, :open => false, :verbose => false]
            get(a, "noname", false) === true || push!(kw, :name => "res")
            push!(kw, :call => callstr)
            append!(kw, kwof(get(a, "kw", nothing)))
            p = quiet(() -> MP.reporter(fit; kw...))
            replace(read(p, String), dir => "<DIR>")
        catch e
            e
        end
    end
end
escdata(ds, names) = cols(DATA[ds], names)
const TAB = (ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg)
const ESC = Dict{String,Function}(
    "EB" => () -> MP.escalc("RR"; TAB..., data=escdata("D", ["trial", "author", "year", "tpos", "tneg", "cpos", "cneg", "ablat", "alloc"])),
    "EBs" => () -> MP.escalc("RR"; TAB..., slab=:slab_auth, data=escdata("D", ["trial", "year", "tpos", "tneg", "cpos", "cneg", "ablat", "alloc", "slab_auth"])),
    "EO" => () -> MP.escalc("OR"; TAB..., data=escdata("D", ["trial", "tpos", "tneg", "cpos", "cneg"])),
    "EZ" => () -> MP.escalc("OR"; TAB..., data=escdata("DZC", ["trial", "tpos", "tneg", "cpos", "cneg"])),
    "EBv" => () -> MP.escalc("RR"; TAB..., data=escdata("D", ["trial", "tpos", "tneg", "cpos", "cneg"]), var_names=["lnrr", "v"]))
ESC["EB3"] = () -> ESC["EB"]()[1:3, :]
ESC["EB1"] = () -> ESC["EB"]()[1:1, :]
const RC = Dict{String,Function}(
    "escalc" => () -> ESC["EB"](), "escalc-head3" => () -> ESC["EB3"](), "escalc-k1" => () -> ESC["EB1"](), "escalc-slab" => () -> ESC["EBs"](),
    "numvec" => () -> [1.5, 2.0], "intvec" => () -> [1, 2, 3], "chrvec" => () -> ["a", "b"], "lglvec" => () -> [true, false],
    "numna" => () -> Union{Missing,Float64}[1.0, missing], "num0" => () -> Float64[], "matrix" => () -> reshape(collect(1:6) ./ 2, 2, 3),
    "mat11" => () -> ones(1, 1), "array3" => () -> reshape(collect(1:24) ./ 2, 2, 3, 4),
    "rarray" => () -> MP.RArray([1.0 0.5; 0.5 2.0]; dimnames=(["a", "b"], ["a", "b"])),
    "namedvec" => () -> MP.NamedVec(["a", "b"], [1.0, 2.0]), "namedchr" => () -> MP.NamedVec(["a", "b"], ["x", "y"]),
    "factor" => () -> MP.RFactor(["a", "b"], Union{Missing,Int}[2, 1, 2]), "list" => () -> MP.RList(Any[1.0, "a"]),
    "namedlist" => () -> MP.RList(Any[1.0, "c"], Union{Missing,String}["a", "b"]), "chrmat" => () -> ["a" "c"; "b" "d"])
function resobj(a, fn)        # ranktest / tes object of a case
    kw = kwof(get(a, "a", nothing))
    if get(a, "fit", nothing) !== nothing
        return fn(getfit(a["fit"]); kw...)
    end
    d = getds(a["ds"], get(a, "rows", nothing))
    return fn(d.yi; vi=d.vi, kw...)
end
const RESFN = Dict{String,Function}("predict" => MP.predict, "confint" => MP.confint, "leave1out" => MP.leave1out, "blup" => MP.blup, "ranef" => MP.ranef, "anova" => MP.anova)
nrowof(x) = x isa NamedTuple ? length(first(values(x))) : x isa AbstractDict ? length(first(values(x))) : x isa AbstractArray ? size(x, 1) : MP.nrow(x)
function mfrun(ops)
    MP.reset_mfopt(); val = nothing
    for op in ops
        o = op["op"]
        if o == "reset"; MP.reset_mfopt()
        elseif o == "raw"; MP.set_mfopt_raw(decraw(op["value"]))
        elseif o == "set"
            a = op["args"]; nm = op["argnames"]
            kw = Pair{Symbol,Any}[Symbol(n) => dec(a[n]) for n in nm]
            MP.setmfopt(; kw...)
        elseif o == "get"
            name = get(op, "name", nothing)
            val = name === nothing ? MP.getmfopt() : op["has_default"] === true ? MP.getmfopt(name; default=dec(op["default"])) : MP.getmfopt(name)
        end
    end
    val
end
restore_state!() = (MP.set_mfopt_raw(deepcopy(INITIAL_MFOPT)); MP.rwidth(80); nothing)

# ------------------------------------------------------------------ the port side of a case: returns the value to compare
portval(c) = emm_adapt(portval_orig(c))   # L5: an EmmGrid is read through its qdrg arguments
function portval_orig(c)
    fn = c["fn"]; a = c["args"]; g(k) = a isa AbstractDict ? get(a, k, nothing) : nothing
    if fn == "emmprep"
        comp = g("comp")
        comp == "nonrma" && return MP.emmprep(1:3)
        fit = getfit(g("fit")); kw = kwof(g("kw"))
        comp == "verbose" && return capture_stdout(() -> MP.emmprep(fit; verbose=true, kw...))
        return MP.emmprep(fit; kw...)
    elseif fn == "emmprep_args"
        g("fit") === nothing && return MP.emmprep_args(1:3)
        return MP.emmprep_args(getfit(g("fit")); kwof(g("kw"))...)
    elseif fn == "reporter"
        rep = g("rep")
        if startswith(c["id"], "reporter/err-")
            rep == "nonrma" && return MP.reporter([1, 2, 3]; open=false, verbose=false)
            fit = getfit(g("fit")); dv = g("dirval")
            dir = dv === nothing ? mktempdir() : dv == "num" ? 5 : joinpath(mktempdir(), "no", "such", "dir")
            return MP.reporter(fit; dir=dir, open=false, verbose=false, name="res", kwof(g("kw"))...)
        end
        callstr = c["status"] == "ok" ? rget(c["value"], "call")["v"][1] : "rma.uni(yi = yi, vi = vi, data = d)"
        r = reprun(a, callstr)
        r isa Exception && throw(r)
        return r
    elseif fn in ("setmfopt", "reset_mfopt", "set_mfopt_raw")
        g("ops") == "INITIAL" && return deepcopy(INITIAL_MFOPT)
        try
            return mfrun(g("ops"))
        finally
            restore_state!()
        end
    elseif fn == "formula" || fn == "formula_rma"
        f = fn == "formula" ? MP.formula : MP.formula_rma
        x = g("fit") === nothing ? 1 : getfit(g("fit"))
        return g("type") === nothing ? f(x) : f(x; type=g("type"))
    elseif fn == "update_formula"
        return MP.update_formula(g("old"), g("new"))
    elseif fn == "deparse_formula"
        return MP.deparse_formula(g("f"))
    elseif fn == "r_abbreviate"
        return MP.r_abbreviate(String[String(s) for s in g("x")]; kwof(g("opts"))...)
    elseif fn == "rtext_infl"
        return MP.rtext_infl(MP.influence(getfit(g("fit"))); kwof(g("p"))...)
    elseif fn == "rtext_ranktest"
        return MP.rtext_ranktest(resobj(a, MP.ranktest); kwof(g("p"))...)
    elseif fn == "rtext_tes"
        return MP.rtext_tes(resobj(a, MP.tes); kwof(g("p"))...)
    elseif fn == "rtext"
        w = g("what")
        w == "num" && return MP.rtext(1)
        w == "chr" && return MP.rtext("a")
        w == "null" && return MP.rtext(nothing)
        fit = getfit(g("fit")); p = kwof(g("p"))
        w == "print" && return MP.rtext(fit; p...)
        w == "summary" && return MP.rtext(MP.summary(fit); p...)
        return MP.rtext(RESFN[w](fit))
    elseif fn == "rclass"
        return MP.rclass(RC[g("obj")]())
    elseif fn == "rwidth"
        try
            MP.rwidth(80)
            if g("ret") === true
                return MP.rwidth(Int(g("set")[1]))
            end
            for w in g("set"); w === nothing || MP.rwidth(Int(w)); end
            t = g("text")
            t === nothing && return MP.rwidth()
            fit = getfit(g("fit"))
            return t == "infl" ? MP.rtext_infl(MP.influence(fit)) : MP.rtext(fit)
        finally
            restore_state!()
        end
    elseif fn == "attr"
        return MP.attr(ESC[g("obj")](), g("name"))
    elseif fn == "setattr!"
        o = ESC[g("obj")]()
        MP.setattr!(o, g("name"), dec(g("value")))
        return MP.attr(o, something(g("read"), g("name")))
    elseif fn == "colattrs"
        return MP.colattrs(ESC[g("obj")](), g("col"))
    elseif fn == "fit_call"
        return getfit(g("fit"); via=(g("via") == "fit_call"))
    elseif fn == "set_seed"
        s = dec(g("seed"))
        MP.set_seed(s)
        if g("twice") === true
            MP.RRngCore.runif(3); MP.set_seed(s)
        end
        return MP.RRngCore.runif(5)
    elseif fn == "rnorm_r"
        MP.set_seed(Int(g("seed")))
        g("runif_first") === nothing || MP.RRngCore.runif(Int(g("runif_first")))
        z = Float64[]
        for n in g("n"); z = MP.rnorm_r(Int(n)); end
        return g("extremes") === true ? [minimum(z), maximum(z), z[1], z[end], sum(z)] : z
    end
    error("runner: no adapter for $fn")
end
# the R side decoded, for SELFTEST (families with the generic compare only)
const GENERIC = ("setmfopt", "reset_mfopt", "set_mfopt_raw", "formula", "update_formula", "deparse_formula", "r_abbreviate", "rtext_infl", "rtext_ranktest", "rtext_tes",
                 "rtext", "rclass", "rwidth", "attr", "setattr!", "colattrs", "set_seed", "rnorm_r")

# ------------------------------------------------------------------ compare one case (R returned a value)
function emmcmp!(S, rv, pv; formula::Bool)
    pv isa NamedTuple || return iss!(S, "result is not a named tuple ($(typeof(pv)))")
    if formula
        rf = rget(rv, "formula")["v"][1]
        pf = hasproperty(pv, :formula) ? pv.formula : nothing
        (pf isa AbstractString && nob(pf) == nob(rf)) || iss!(S, "formula: R \"$rf\" port $(short(pf, 120))")
    end
    hasproperty(pv, :names) ? cmpval!(S, rget(rv, "names"), pv.names, "names") : iss!(S, "no names element")
    if hasproperty(pv, :bhat)
        b = pv.bhat; cmpval!(S, rget(rv, "coef"), b isa Number ? [b] : vec(collect(b)), "coef")
    else iss!(S, "no bhat element") end
    hasproperty(pv, :V) ? cmpval!(S, rget(rv, "vcov"), pv.V, "vcov") : iss!(S, "no V element")
    hasproperty(pv, :df) ? cmpval!(S, rget(rv, "df"), pv.df, "df") : iss!(S, "no df element")
    hasproperty(pv, :sigma) ? cmpval!(S, rget(rv, "sigma"), pv.sigma, "sigma") : iss!(S, "no sigma element")
    if rget(rv, "tran_status")["v"][1] == "ok"
        rt = rget(rv, "tran")
        hasproperty(pv, :tran) ? cmpval!(S, rt === nothing ? RNULL : rt, pv.tran, "tran") : iss!(S, "no tran element")
    end
    nothing
end
function compare!(S, c, pv)
    fn = c["fn"]; a = c["args"]; rv = c["value"]; g(k) = a isa AbstractDict ? get(a, k, nothing) : nothing
    if fn == "emmprep"
        comp = g("comp")
        if comp == "args"; emmcmp!(S, rv, pv; formula=true)
        elseif comp == "data"
            d = (pv isa NamedTuple && hasproperty(pv, :data)) ? pv.data : nothing
            d === nothing ? iss!(S, "no data element (R hands nrow = $(rget(rv, "data_nrow")["v"][1]) rows of data to qdrg)") : cmpval!(S, rget(rv, "data_nrow"), nrowof(d), "nrow(data)")
        else cmpval!(S, rv, pv, "text") end
    elseif fn == "emmprep_args"
        emmcmp!(S, rv, pv; formula=false)
    elseif fn == "reporter"
        fr = g("frag")
        rf = fragments(rget(rv, "text")["v"][1])[fr]; pf = fragments(pv)[fr]
        cmptext!(S, rf, pf, fr)
    elseif fn == "formula_rma"
        if rv["t"] == "null"; pv === nothing || iss!(S, "R NULL, port $(short(pv, 120))")
        else (pv isa AbstractString && nob(pv) == nob(rv["v"][1])) || iss!(S, "R \"$(rv["v"][1])\" port $(short(pv, 120)) (compared without blanks)") end
    elseif fn == "fit_call"
        cl = MP.rcall(pv)
        if cl === nothing
            iss!(S, "no recorded call (rcall(fit) is nothing)")
        else
            rfn = rget(rv, "fn")["v"][1]; pfn = String(nameof(cl.fn))
            replace(rfn, "." => "_") == pfn || iss!(S, "function of the call: R $rfn port $pfn")
            ra = sort(String[String(x) for x in rget(rv, "argnames")["v"]]); pa = sort(String[String(p.first) for p in cl.args if !(p.first in (:data, :slab))])
            ra == pa || iss!(S, "argument names of the call: R $(ra) port $(pa)")
        end
        b = pv.beta; cmpval!(S, rget(rv, "beta"), b isa Number ? [b] : vec(collect(b)), "beta")
    else
        cmpval!(S, rv, pv, "value")
    end
    nothing
end

# ------------------------------------------------------------------ run
function origin(bt)       # where an exception was thrown: "runner", "port" or "other" (innermost frame in one of the two files' trees)
    for fr in stacktrace(bt)
        f = String(fr.file)
        occursin("run-$LANE", f) && return "runner:$(fr.line)"
        occursin("/src/port/", f) && return "port:$(basename(f)):$(fr.line)"
    end
    "other"
end
function runcase(c)
    kind = c["kind"]; rerr = c["status"] == "error"
    S = St(kind == "B" ? TOL_B : TOL_A)
    res = Dict{String,Any}("id" => c["id"], "record" => c["fn"], "kind" => kind, "r_error" => rerr ? c["message"] : nothing, "port_error" => nothing,
                           "port_error_type" => nothing, "port_error_origin" => nothing, "msg_same" => nothing, "fit_failed" => false, "port_value" => nothing)
    pv = nothing; perr = nothing; org = nothing
    if SELFTEST
        (rerr || !(c["fn"] in GENERIC)) && return nothing
        pv = c["value"]["t"] == "list" && c["fn"] in ("setmfopt", "reset_mfopt", "set_mfopt_raw") ? decraw(c["value"]) : dec(c["value"])
    else
        try
            pv = quiet(() -> portval(c))
        catch e
            perr = e; org = origin(catch_backtrace())
        end
    end
    if perr !== nothing
        res["port_error"] = first(perr isa FitFail ? sprint(showerror, perr) : errtext(perr), 600); res["port_error_type"] = string(typeof(perr isa FitFail ? perr.e : perr))
        res["port_error_origin"] = org; res["fit_failed"] = perr isa FitFail
    end
    if perr isa FitFail
        iss!(S, sprint(showerror, perr))
    elseif rerr
        if perr === nothing
            iss!(S, "port did not stop where R stops (R: $(short(c["message"], 200))); port returned $(short(pv, 200))")
        else
            res["msg_same"] = normws(c["message"]) == normws(errtext(perr))
        end
    elseif perr !== nothing
        iss!(S, "port raised where R returns: $(res["port_error_type"]): $(short(res["port_error"], 300))")
    else
        try
            compare!(S, c, pv)
        catch e
            iss!(S, "HARNESS: compare raised $(typeof(e)): $(short(sprint(showerror, e), 300)) at $(origin(catch_backtrace()))")
        end
    end
    res["pass"] = isempty(S.issues); res["issues"] = S.issues[1:min(end, 8)]; res["n_issues"] = length(S.issues)
    res["max_rel_gap"] = S.maxrel; res["max_fail_gap"] = S.failgap; res["n_num"] = S.nnum
    res["pass"] || perr !== nothing || (res["port_value"] = short(pv isa AbstractString ? pv : repr(pv), 6000))
    res
end

t0 = time(); results = Any[]
const ONLY = split(get(ENV, "ONLY", ""), ",")   # L5: ONLY=emmprep,emmprep_args runs those records only; unset runs all
for c in O["cases"]
    isempty(ONLY[1]) || c["fn"] in ONLY || continue
    r = try
        runcase(c)
    finally
        restore_state!()
    end
    r === nothing && continue
    push!(results, r)
    if SMOKE
        r["port_error"] === nothing || println("EXC ", r["id"], " [R ", c["status"], "] ", r["port_error_type"], " @ ", r["port_error_origin"], " :: ", short(r["port_error"], 160))
        any(startswith(i, "HARNESS") for i in r["issues"]) && println("HARNESS ", r["id"], " :: ", r["issues"])
    elseif !r["pass"]
        println("FAIL ", r["id"], " [", r["kind"], "] ", short(join(r["issues"], " ; "), 400))
    end
end
bysum = Dict{String,Vector{Int}}()
for r in results
    v = get!(bysum, r["record"], [0, 0]); v[1] += 1; v[2] += r["pass"] ? 1 : 0
end
if !SMOKE
    println("\nrecord\tr_cases\tmatched")
    for k in sort(collect(keys(bysum))); println(k, "\t", bysum[k][1], "\t", bysum[k][2]); end
    println("TOTAL\t", length(results), "\t", count(r -> r["pass"], results))
end
println("cases run: ", length(results), "; seconds: ", round(time() - t0; digits=1))
out = Dict("lane" => LANE, "oracle_made" => O["made"], "julia" => string(VERSION), "threads" => Threads.nthreads(), "selftest" => SELFTEST, "smoke" => SMOKE,
           "n_cases" => length(results), "n_pass" => count(r -> r["pass"], results), "cases" => results)
open(OUTFILE, "w") do io; JSON.print(io, out); end
println("wrote ", OUTFILE)
