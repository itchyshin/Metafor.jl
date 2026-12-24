# SPDX-License-Identifier: GPL-2.0-only
# Live signatures of the Julia functions, read when the site is built: for every method, the argument names and their
# default values are taken from the method's own source definition (file and line from `methods`), so the Usage
# lines and the Default column always show what the code says. A method that collects other keywords with
# `kwargs...` and passes them on to another function (for example rma_uni -> _rma_uni_fit) is followed, so the
# keywords of that function are listed too (with `via` set). Standard library only.
module LiveSig

export LiveArg, live_defs, usage_line

struct LiveArg
    name::String
    default::Union{Nothing,String}   # nothing = no default (required); for a splat: nothing
    kind::Symbol                     # :pos, :kw, :varargs (positional x...), :kwsplat (kwargs...)
    via::String                      # "" for the method's own arguments; otherwise the function it is passed on to
end

struct LiveDef
    fname::String
    pos::Vector{String}              # positional arguments as written (x::RmaUni, yi=nothing)
    args::Vector{LiveArg}            # own arguments, then forwarded keywords
    forwards::Vector{String}         # functions that receive the kwargs splat
    file::String
    line::Int
    parsed::Bool
    opensplat::Bool                  # a kwargs splat that still collects keywords no listed function names
    kwkeys::Vector{String}           # keyword names the method looks up in its splat by name (e.g. `k in (:ai, :bi)`)
    unknown::Symbol                  # what happens to a keyword nobody names: :warn (disregarded with a warning), :error, :ignore; :none = no splat
    stub::Bool                       # the body only raises an error (a "no method" stub): not a usable method
end

# a default that names a private constant of the package (e.g. `_DIAG_EPS ^ 0.25`, `_RWIDTH[]`) is shown as its value
const CUR_MOD = Ref{Union{Module,Nothing}}(nothing)
privsym(x) = x isa Symbol ? (startswith(String(x), "_") && !(String(x) in ("_",))) : (x isa Expr && any(privsym, x.args))
function dstr(x)
    if privsym(x) && CUR_MOD[] !== nothing
        v = try Core.eval(CUR_MOD[], x) catch; missing end
        (v isa Number || v isa AbstractString || v isa Bool || v === nothing) && return v isa AbstractString ? repr(String(v)) : string(v)
        return "(internal default)"
    end
    x isa AbstractString ? repr(String(x)) : x isa Symbol ? String(x) : x isa QuoteNode ? repr(x.value) : string(x)
end

function argname(a)
    a isa Symbol && return String(a)
    a isa Expr || return nothing
    a.head === :(::) && return length(a.args) == 2 ? argname(a.args[1]) : nothing
    a.head in (:kw, :(=)) && return argname(a.args[1])
    a.head === :... && return argname(a.args[1])
    a.head === :meta && return nothing
    a.head === :macrocall && return argname(a.args[end])
    nothing
end

const SRC = Dict{String,Vector{String}}()
srclines(f) = get!(() -> isfile(f) ? readlines(f) : String[], SRC, f)

# the definition expression that starts at (file, line)
function def_expr(file, line)
    ls = srclines(file); (line < 1 || line > length(ls)) && return nothing
    txt = join(ls[line:end], "\n")
    ex = try Meta.parse(txt, 1; greedy = true, raise = false)[1] catch; nothing end
    (ex isa Expr && ex.head in (:incomplete, :error)) ? nothing : ex
end
# strip macros (@inline function ...), docstrings and `where`/return types down to the call of the signature
function sig_call(ex)
    while ex isa Expr && ex.head === :macrocall
        ex = ex.args[end]
    end
    ex isa Expr || return (nothing, nothing)
    if ex.head in (:function, :(=)) && length(ex.args) >= 1
        s = ex.args[1]; body = length(ex.args) >= 2 ? ex.args[2] : nothing
        while s isa Expr && s.head in (:where, :(::))
            s = s.args[1]
        end
        (s isa Expr && s.head === :call) && return (s, body)
    end
    (nothing, nothing)
end
fname_of(c) = c isa Symbol ? String(c) : (c isa Expr && c.head === :. ) ? fname_of(c.args[end]) : c isa QuoteNode ? String(c.value) : string(c)

# calls in a body that pass the method's own keyword splat on, unchanged: f(...; kw...) or f(...; a=1, kw...)
# (a call that splats some other collection, e.g. a filtered `optkw...`, does not pass the caller's keywords on)
function forward_calls(body, splat, out = Any[])
    body isa Expr || return out
    if body.head === :call && length(body.args) >= 2
        for a in body.args[2:end]
            if a isa Expr && a.head === :parameters && any(p -> p isa Expr && p.head === :... && p.args[1] in splat, a.args)
                push!(out, body.args[1])
            end
        end
    end
    for a in body.args; forward_calls(a, splat, out); end
    out
end
# the keyword names a method looks for among its splatted keywords: the symbols of a tuple that a `k in X` test uses
# (X a tuple literal, a local variable assigned one, or a module constant)
symtuple(x) = (x isa Expr && x.head in (:tuple, :vect) && !isempty(x.args) && all(a -> a isa QuoteNode && a.value isa Symbol, x.args)) ? [String(a.value) for a in x.args] :
    (x isa Tuple || x isa AbstractVector) && !isempty(x) && all(a -> a isa Symbol, x) ? [String(a) for a in x] : nothing
function local_tuples(body, out = Dict{Symbol,Vector{String}}())
    body isa Expr || return out
    if body.head === :(=) && body.args[1] isa Symbol
        v = symtuple(body.args[2]); v === nothing || (out[body.args[1]] = v)
    end
    for a in body.args; local_tuples(a, out); end
    out
end
function quoted_keys(body, mod, loc = local_tuples(body), out = String[])
    body isa Expr || return out
    if body.head === :call && length(body.args) == 3 && body.args[1] in (:in, :∈)
        x = body.args[3]
        v = symtuple(x)
        v === nothing && x isa Symbol && (v = get(loc, x, nothing))
        v === nothing && x isa Symbol && isdefined(mod, x) && (v = symtuple(getfield(mod, x)))
        v === nothing || append!(out, v)
    end
    for a in body.args; quoted_keys(a, mod, loc, out); end
    out
end
# variables that carry the splat on: the splat itself, and a variable assigned from an expression that uses it
# (e.g. `yi, vi, kw, cols = _fit_resolve(yi, vi, data, kwargs)`), unless that expression filters it in a generator
function splat_aliases(body, splat)
    al = Set{Symbol}([splat])
    walk(e) = e isa Expr && (begin
        if e.head === :(=) && any(v -> mentions(e.args[2], v), al) && !(e.args[2] isa Expr && e.args[2].head in (:generator, :comprehension))
            lhs = e.args[1]
            for v in (lhs isa Symbol ? [lhs] : lhs isa Expr && lhs.head === :tuple ? [x for x in lhs.args if x isa Symbol] : Symbol[])
                occursin(r"kw|arg"i, String(v)) && push!(al, v)
            end
        end
        foreach(walk, e.args)
    end)
    walk(body); al
end
has_string(body, rx) = body isa AbstractString ? occursin(rx, body) : body isa Expr ? any(a -> has_string(a, rx), body.args) : false
mentions(body, s::Symbol) = body === s || (body isa Expr && any(a -> mentions(a, s), body.args))
# a body that does nothing but raise an error: `_x_err()`, `throw(...)`, `error(...)` (a begin block of one such call too)
function is_stub(body)
    b = body
    while b isa Expr && b.head === :block
        xs = [a for a in b.args if !(a isa LineNumberNode)]
        length(xs) == 1 || return false
        b = xs[1]
    end
    b isa Expr && b.head === :call || return false
    f = b.args[1]; n = f isa Symbol ? String(f) : ""
    n in ("throw", "error") || (startswith(n, "_") && occursin(r"err|noapplicable|nomethod|notimpl|unsupported"i, n))
end

function own_args(call)
    pos = String[]; args = LiveArg[]
    params = [a for a in call.args[2:end] if a isa Expr && a.head === :parameters]
    for a in call.args[2:end]
        (a isa Expr && a.head === :parameters) && continue
        n = argname(a); push!(pos, a isa Expr && a.head === :kw ? string(a.args[1]) * "=" * dstr(a.args[2]) : string(a))
        n === nothing && continue
        if a isa Expr && a.head === :kw
            push!(args, LiveArg(n, dstr(a.args[2]), :pos, ""))
        elseif a isa Expr && a.head === :...
            push!(args, LiveArg(n, nothing, :varargs, ""))
        else
            push!(args, LiveArg(n, nothing, :pos, ""))
        end
    end
    for p in params, a in p.args
        n = argname(a); n === nothing && continue
        startswith(n, "_") && continue   # a private keyword of the package is not part of the documented interface
        if a isa Expr && a.head === :kw
            push!(args, LiveArg(n, dstr(a.args[2]), :kw, ""))
        elseif a isa Expr && a.head === :...
            push!(args, LiveArg(n, nothing, :kwsplat, ""))
        else
            push!(args, LiveArg(n, nothing, :kw, ""))
        end
    end
    pos, args
end

const DEFS = Dict{Tuple{String,Int},LiveDef}()
function def_of(m::Method, depth = 0, seen = Set{Tuple{String,Int}}())
    key = (String(m.file) * "\0" * String(m.name), Int(m.line))   # the name is part of the key: an @eval loop makes several functions at one line
    haskey(DEFS, key) && return DEFS[key]
    CUR_MOD[] = m.module
    ex = def_expr(String(m.file), Int(m.line))
    call, body = sig_call(ex)
    if call === nothing
        # fallback: names from the compiled method (defaults are not known)
        an = String.(Base.method_argnames(m))[2:end]
        kws = String.(Base.kwarg_decl(m))
        args = vcat([LiveArg(a, nothing, :pos, "") for a in an if !isempty(a)],
                    [endswith(k, "...") ? LiveArg(k[1:end-3], nothing, :kwsplat, "") : LiveArg(k, "(default not read from the source)", :kw, "") for k in kws])
        sp = any(a -> a.kind === :kwsplat, args)
        return DEFS[key] = LiveDef(String(m.name), an, args, String[], String(m.file), key[2], false, sp, String[], sp ? :ignore : :none, false)
    end
    pos, args = own_args(call)
    fwd = String[]; open = any(a -> a.kind === :kwsplat, args)
    sp = [a for a in args if a.kind === :kwsplat]
    kwkeys = String[]; unknown = isempty(sp) ? :none : :ignore
    if !isempty(sp)
        splat = Symbol(sp[1].name)
        has_string(body, r"disregarded") && (unknown = :warn)
        mentions(body, splat) && append!(kwkeys, quoted_keys(body, m.module))
        als = splat_aliases(body, splat)
        targets = Symbol[]
        if depth < 4
            push!(seen, key)
            have = Set(a.name for a in args)
            for c in unique(forward_calls(body, als))
                # a method made with @eval that forwards to `$f(...)`: the same generic function
                c isa Expr && c.head === :$ && (c = m.name)
                f = try Core.eval(m.module, c) catch; nothing end
                f isa Function || continue
                fn = fname_of(c); push!(fwd, fn); open = false
                # The first target that names a keyword fixes its position and default in the list. `methods(f)` comes in the order of
                # the method table, which is not the same in every Julia process (rstudent of an rma_mv fit listed `parallel=(internal
                # default)` in one build and `parallel="no"` in the next). So where the targets disagree about a keyword (one gives only
                # the placeholder "(internal default)", a private constant such as `_NOARG`, and another a real default) or each has
                # keywords the other lacks (rstandard: `type` against `cluster`), they are merged in the order of their definition in
                # the source, the one defined last first (the rma_mv refit methods come after the rma_uni ones in influence.jl).
                # Other groups of targets keep the table order.
                found = Tuple{Method,LiveDef}[]
                for m2 in methods(f)
                    k2 = (String(m2.file) * "\0" * String(m2.name), Int(m2.line)); k2 in seen && continue
                    d2 = def_of(m2, depth + 1, seen)
                    d2.stub && continue
                    d2.opensplat && (open = true)
                    append!(kwkeys, d2.kwkeys); push!(targets, d2.unknown)
                    push!(found, (m2, d2))
                end
                kwset(d) = Set(a.name for a in d.args if a.kind === :kw)
                ph = Set(a.name for (_, d) in found for a in d.args if a.kind === :kw && a.default == "(internal default)")
                disagree = any(((_, d),) -> any(a -> a.kind === :kw && a.name in ph && a.default != "(internal default)", d.args), found)
                incomparable = any(i -> any(j -> !issubset(kwset(found[i][2]), kwset(found[j][2])) && !issubset(kwset(found[j][2]), kwset(found[i][2])), i+1:length(found)), 1:length(found))
                refits = any(((m, _),) -> (ps = Base.unwrap_unionall(m.sig).parameters; length(ps) >= 2 && occursin("Refit", string(nameof(Base.unwrap_unionall(ps[2]) isa DataType ? Base.unwrap_unionall(ps[2]) : Any)))), found)
                ordered = (disagree || (refits && incomparable)) ? [d for (_, d) in sort(found; by = x -> Int(x[1].primary_world), rev = true, alg = MergeSort)] : [d for (_, d) in found]
                for d2 in ordered
                    for a in d2.args
                        (a.kind === :kw && !(a.name in have)) || continue
                        push!(have, a.name); push!(args, LiveArg(a.name, a.default, :kw, isempty(a.via) ? fn : a.via))
                    end
                end
            end
        end
        if unknown !== :warn && !isempty(targets)
            unknown = :warn in targets ? :warn : all(==(:none), targets) ? :error : :ignore in targets ? :ignore : :error
        end
    end
    DEFS[key] = LiveDef(fname_of(call.args[1]), pos, args, unique(fwd), String(m.file), key[2], true, open, unique(kwkeys), unknown, is_stub(body))
end

# a method a reader cannot call as written: one of its argument types is a type of the package that is not exported
# (e.g. Metafor.InfluenceFamily.MhPetoRefit), or every positional argument is ::Missing (the pass-through for missing values)
function sig_types(T)
    T isa UnionAll && return sig_types(Base.unwrap_unionall(T))
    T isa Union && return vcat(sig_types(T.a), sig_types(T.b))
    T isa DataType ? Any[T] : Any[]
end
function internal_sig(m::Method, mod)
    ps = Base.unwrap_unionall(m.sig).parameters[2:end]
    isempty(ps) && return false
    all(p -> p === Missing, ps) && return true
    pub = Set(names(mod))
    for p in ps, T in sig_types(p)
        pm = parentmodule(T)
        (pm === mod || parentmodule(pm) === mod || occursin(string(nameof(mod)), string(pm))) || continue
        nameof(T) in pub || return true
    end
    false
end

# the distinct source definitions of the methods of f that live in module `mod` (one per file and line)
function live_defs(f, mod)
    out = LiveDef[]; seen = Set{Tuple{String,Int}}()
    for m in methods(f)
        occursin(string(nameof(mod)), string(parentmodule(m))) || continue
        internal_sig(m, mod) && continue
        k = (String(m.file), Int(m.line)); k in seen && continue
        push!(seen, k)
        d = def_of(m)
        d.stub && continue
        # kwsorter stubs "f(; ...)" of a definition with default positionals share the definition: skip duplicates
        push!(out, d)
    end
    sort!(out; by = d -> (d.file, d.line))
end

# one Usage line for a definition: own positionals, then keywords (own, then forwarded), wrapped at about 76 columns
# (the signature box holds about 85 monospace characters at a 1280 px window; longer lines were soft-wrapped mid-argument)
function usage_line(name, d::LiveDef)
    kws = String[]
    for a in d.args
        a.kind === :kw && push!(kws, a.default === nothing ? a.name : a.name * "=" * a.default)
    end
    splat = [a for a in d.args if a.kind === :kwsplat]
    # a splat whose keywords are all listed above is not repeated; one that still collects further keywords is kept
    (!isempty(splat) && d.opensplat) && push!(kws, splat[1].name * "...")
    head = name * "(" * join(d.pos, ", ")
    isempty(kws) && return head * ")"
    parts = String[]; line = head * "; "
    for (i, k) in enumerate(kws)
        piece = k * (i < length(kws) ? ", " : ")")
        if length(line) + length(piece) > 76 && length(line) > 8
            push!(parts, rstrip(line)); line = "    "
        end
        line *= piece
    end
    push!(parts, line)
    join(parts, "\n")
end

end # module
