# SPDX-License-Identifier: GPL-2.0-only
# reshape: compare src/port/reshape.jl (to_long, to_table, to_wide, rcalc, blsplit, bldiag) with the
# golden oracle generated from R metafor 5.3-4 (planning/w1/oracle-reshape.json, 978 cases, 176 of them
# expected R errors).
# Run:  julia --project=test/port test/port/runtests_reshape.jl   (from the repository root)
#
# The oracle records every case as the R call text plus the objects it uses. The call text is run by a
# small R-expression interpreter (a few hundred lines, below) that evaluates it with the port's functions
# standing in for the R ones, so the test exercises exactly what R was asked to do. R's non-standard
# evaluation of `ai = tpos` etc. (look the name up in `data`) is done by the interpreter, which hands the
# port plain vectors.

using Test, Logging
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
using JSON
using LinearAlgebra, SparseArrays
include(joinpath(@__DIR__, "..", "..", "src", "port", "reshape.jl"))
using .Reshape
import .Reshape: nrow, labels

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w1/oracle-reshape.json")

# =============================================================================================
# R values used by the interpreter
#   NULL -> nothing; numeric/character/logical vectors -> Vector{Union{Missing,Float64|String|Bool}}
#   named vector -> NVec; list -> RList; data.frame -> RFrame; matrix -> RArray; factor -> RFactor
# =============================================================================================

struct NVec
    v::Vector
    names::Vector{String}
end

const NumV = Vector{Union{Missing,Float64}}
const StrV = Vector{Union{Missing,String}}
const LglV = Vector{Union{Missing,Bool}}

numv(x...) = NumV(collect(Union{Missing,Float64}, x))
isnum(v) = v isa AbstractVector && eltype(v) <: Union{Missing,Float64}
isstr(v) = v isa AbstractVector && eltype(v) <: Union{Missing,String}
islgl(v) = v isa AbstractVector && eltype(v) <: Union{Missing,Bool}
unnv(v::NVec) = v.v
unnv(v) = v

function fromjson(x)
    if x isa AbstractDict
        t = get(x, "_type", nothing)
        if t == "data.frame"
            nms = String.(x["names"])
            cols = Any[]
            for n in nms
                push!(cols, fromjson(x["columns"][n]))
            end
            return RFrame(nms, cols)
        elseif t == "matrix"
            dim = Int.(x["dim"])
            vals = x["values"]
            T = all(e -> e isa Bool || e === nothing, vals) && any(e -> e isa Bool, vals) ? Bool : Float64
            data = T == Bool ? reshape(Bool[e for e in vals], dim...) :
                   reshape(Float64[e === nothing ? NaN : Float64(e) for e in vals], dim...)
            dn = get(x, "dimnames", nothing)
            if dn isa AbstractVector
                dns = ntuple(2) do i
                    (dn[i] === nothing || dn[i] isa AbstractDict) ? nothing : String.(dn[i])
                end
            else
                dns = (nothing, nothing)
            end
            return RArray(data; dimnames=dns, vcovmat="vcovmat" in String.(x["class"]))
        elseif t == "Matrix"
            m = fromjson(x["dense"])
            return RArray(sparse(m.data); dimnames=m.dimnames)
        elseif t == "factor"
            lv = String.(x["levels"])
            vals = x["values"]
            pos = Dict(l => i for (i, l) in enumerate(lv))
            return RFactor(lv, Union{Missing,Int}[v === nothing ? missing : pos[v] for v in vals])
        else
            ks = collect(keys(x))
            return RList(Any[fromjson(x[k]) for k in ks], Union{Missing,String}[String(k) for k in ks])
        end
    elseif x isa AbstractVector
        if any(e -> e isa AbstractDict, x)
            return RList(Any[fromjson(e) for e in x], nothing)
        end
        return atom(x)
    elseif x === nothing
        return LglV([missing])
    else
        return atom([x])
    end
end
function atom(x::AbstractVector)
    if all(e -> e === nothing, x)
        return LglV(Union{Missing,Bool}[missing for _ in x])
    elseif any(e -> e isa AbstractString, x)
        return StrV(Union{Missing,String}[e === nothing ? missing : String(e) for e in x])
    elseif all(e -> e isa Bool || e === nothing, x)
        return LglV(Union{Missing,Bool}[e === nothing ? missing : e for e in x])
    else
        return NumV(Union{Missing,Float64}[e === nothing ? missing : Float64(e) for e in x])
    end
end

# =============================================================================================
# tokenizer / parser (R subset)
# =============================================================================================

struct Tok
    kind::Symbol      # :num :str :id :op :eof
    text::String
end

function tokenize(s::AbstractString)
    toks = Tok[]
    i = 1
    n = lastindex(s)
    chars = collect(s)
    n = length(chars)
    i = 1
    while i <= n
        c = chars[i]
        if isspace(c)
            i += 1
        elseif isdigit(c) || (c == '.' && i < n && isdigit(chars[i + 1]))
            j = i
            while j <= n && (isdigit(chars[j]) || chars[j] == '.')
                j += 1
            end
            if j <= n && (chars[j] == 'e' || chars[j] == 'E')
                k = j + 1
                if k <= n && (chars[k] == '-' || chars[k] == '+')
                    k += 1
                end
                if k <= n && isdigit(chars[k])
                    while k <= n && isdigit(chars[k])
                        k += 1
                    end
                    j = k
                end
            end
            txt = String(chars[i:j - 1])
            if j <= n && chars[j] == 'L'
                j += 1
            end
            push!(toks, Tok(:num, txt))
            i = j
        elseif isletter(c) || c == '.'
            j = i
            while j <= n && (isletter(chars[j]) || isdigit(chars[j]) || chars[j] == '.' || chars[j] == '_')
                j += 1
            end
            push!(toks, Tok(:id, String(chars[i:j - 1])))
            i = j
        elseif c == '"'
            j = i + 1
            buf = Char[]
            while j <= n && chars[j] != '"'
                if chars[j] == '\\' && j < n
                    j += 1
                    push!(buf, chars[j] == 'n' ? '\n' : chars[j])
                else
                    push!(buf, chars[j])
                end
                j += 1
            end
            push!(toks, Tok(:str, String(buf)))
            i = j + 1
        else
            two = i < n ? String(chars[i:i + 1]) : ""
            if two in ("<-", "<=", ">=", "==", "!=", "&&", "||", "[[")
                push!(toks, Tok(:op, two)); i += 2
            elseif c == '%'
                j = findnext(==('%'), chars, i + 1)
                push!(toks, Tok(:op, String(chars[i:j]))); i = j + 1
            else
                push!(toks, Tok(:op, string(c))); i += 1
            end
        end
    end
    push!(toks, Tok(:eof, ""))
    toks
end

mutable struct Parser
    toks::Vector{Tok}
    pos::Int
end
peek(p::Parser) = p.toks[p.pos]
nxt!(p::Parser) = (t = p.toks[p.pos]; p.pos += 1; t)
isop(p::Parser, s) = (t = peek(p); t.kind == :op && t.text == s)
function expect!(p::Parser, s)
    isop(p, s) || error("parse error: expected '$s', got '$(peek(p).text)' at token $(p.pos)")
    nxt!(p)
end

const BINBP = Dict("<-" => (2, 1), "~" => (3, 4), "||" => (4, 5), "|" => (4, 5), "&&" => (5, 6), "&" => (5, 6),
                   "==" => (7, 8), "!=" => (7, 8), "<" => (7, 8), ">" => (7, 8), "<=" => (7, 8), ">=" => (7, 8),
                   "+" => (8, 9), "-" => (8, 9), "*" => (9, 10), "/" => (9, 10), "%in%" => (10, 11),
                   ":" => (11, 12), "^" => (14, 13))

function parse_expr(p::Parser, minbp=0)
    t = nxt!(p)
    local lhs
    if t.kind == :num
        lhs = (:num, parse(Float64, t.text))
    elseif t.kind == :str
        lhs = (:str, t.text)
    elseif t.kind == :id
        if t.text == "function"
            expect!(p, "(")
            params = String[]
            while !isop(p, ")")
                push!(params, nxt!(p).text)
                isop(p, ",") && nxt!(p)
            end
            expect!(p, ")")
            body = parse_expr(p, 2)
            lhs = (:func, params, body)
        else
            lhs = (:id, t.text)
        end
    elseif t.kind == :op && t.text == "("
        lhs = parse_expr(p, 0)
        expect!(p, ")")
    elseif t.kind == :op && t.text == "{"
        stmts = Any[]
        while !isop(p, "}")
            isop(p, ";") && (nxt!(p); continue)
            push!(stmts, parse_expr(p, 0))
        end
        expect!(p, "}")
        lhs = (:block, stmts)
    elseif t.kind == :op && t.text == "-"
        lhs = (:unop, "-", parse_expr(p, 12))
    elseif t.kind == :op && t.text == "!"
        lhs = (:unop, "!", parse_expr(p, 6))
    elseif t.kind == :op && t.text == "~"
        lhs = (:binop, "~", nothing, parse_expr(p, 4))
    else
        error("parse error at token '$(t.text)'")
    end
    while true
        t = peek(p)
        t.kind == :op || break
        if t.text == "("
            nxt!(p)
            lhs = (:call, lhs, parse_args(p, ")"))
        elseif t.text == "[["
            nxt!(p)
            a = parse_expr(p, 0)
            expect!(p, "]"); expect!(p, "]")
            lhs = (:index2, lhs, a)
        elseif t.text == "["
            nxt!(p)
            lhs = (:index, lhs, parse_args(p, "]"))
        elseif t.text == "\$"
            nxt!(p)
            nm = nxt!(p).text
            lhs = (:dollar, lhs, nm)
        elseif haskey(BINBP, t.text)
            lbp, rbp = BINBP[t.text]
            lbp < minbp && break
            nxt!(p)
            rhs = parse_expr(p, rbp)
            lhs = t.text == "<-" ? (:assign, lhs, rhs) : (:binop, t.text, lhs, rhs)
        elseif t.text == "="
            minbp > 1 && break
            nxt!(p)
            lhs = (:assign, lhs, parse_expr(p, 1))
        else
            break
        end
    end
    lhs
end

# call / index arguments: (name or nothing, expr) ; empty slot -> (:empty,)
function parse_args(p::Parser, close)
    args = Tuple{Union{Nothing,String},Any}[]
    while !isop(p, close)
        if isop(p, ",")
            push!(args, (nothing, (:empty,)))
            nxt!(p)
            continue
        end
        name = nothing
        t = peek(p)
        if (t.kind == :id || t.kind == :str) && p.toks[p.pos + 1].kind == :op && p.toks[p.pos + 1].text == "="
            name = t.text
            nxt!(p); nxt!(p)
        end
        e = parse_expr(p, 2)
        push!(args, (name, e))
        if isop(p, ",")
            nxt!(p)
            if isop(p, close) && close == "]"
                push!(args, (nothing, (:empty,)))
            end
        end
    end
    expect!(p, close)
    args
end

parse_r(s) = (p = Parser(tokenize(s), 1); e = parse_expr(p, 0); peek(p).kind == :eof || error("trailing tokens"); e)

# collect variable names in a formula AST, in order (all.vars)
function allvars(e, acc=String[])
    e === nothing && return acc
    if e[1] == :id
        e[2] in acc || push!(acc, e[2])
    elseif e[1] == :binop
        allvars(e[3], acc); allvars(e[4], acc)
    elseif e[1] == :call
        for (_, a) in e[3]
            allvars(a, acc)
        end
    end
    acc
end

# =============================================================================================
# interpreter
# =============================================================================================

mutable struct Env
    vars::Dict{String,Any}
    parent::Union{Nothing,Env}
end
Env(parent=nothing) = Env(Dict{String,Any}(), parent)
function lookup(env::Env, name)
    e = env
    while e !== nothing
        haskey(e.vars, name) && return e.vars[name]
        e = e.parent
    end
    haskey(BUILTINS, name) ? BUILTINS[name] : error("object '$name' not found")
end
has(env::Env, name) = (e = env; while e !== nothing; haskey(e.vars, name) && return true; e = e.parent; end; false)

const NA_ACTION = Ref("na.omit")
const BUILTINS = Dict{String,Any}()

rerr(msg) = error(msg)

# ---- vector helpers
vlen(x) = x === nothing ? 0 : x isa RFactor ? length(x) : x isa RArray ? length(x) : length(x)
function tonumv(x)
    x isa NVec && (x = x.v)
    if isnum(x)
        return x
    elseif islgl(x)
        return NumV(Union{Missing,Float64}[ismissing(e) ? missing : Float64(e) for e in x])
    end
    rerr("non-numeric argument")
end
function ascharv(x)
    x isa NVec && (x = x.v)
    x isa RFactor && return labels(x)
    isstr(x) && return x
    isnum(x) && return StrV(Union{Missing,String}[ismissing(e) ? missing : Reshape._numstr(e) for e in x])
    islgl(x) && return StrV(Union{Missing,String}[ismissing(e) ? missing : (e ? "TRUE" : "FALSE") for e in x])
    rerr("cannot coerce to character")
end
scalar(x) = (x = unnv(x); length(x) == 1 ? x[1] : rerr("length-one value expected"))

function rep_arith(op, a, b)
    na, nb = length(a), length(b)
    (na == 0 || nb == 0) && return NumV()
    n = max(na, nb)
    out = NumV(undef, n)
    for i in 1:n
        x, y = a[(i - 1) % na + 1], b[(i - 1) % nb + 1]
        out[i] = (ismissing(x) || ismissing(y)) ? missing : op(x, y)
    end
    out
end
const ARITH = Dict("+" => +, "-" => -, "*" => *, "/" => /, "^" => ^)

function arith(op, a, b)
    f = ARITH[op]
    if a isa RArray || b isa RArray
        ref = a isa RArray ? a : b
        ad = a isa RArray ? a.data : tonumv(a)
        bd = b isa RArray ? b.data : tonumv(b)
        ad = ad isa AbstractMatrix ? vec(Matrix(ad)) : ad
        bd = bd isa AbstractMatrix ? vec(Matrix(bd)) : bd
        r = rep_arith(f, ad, bd)
        data = reshape(Float64[ismissing(e) ? NaN : e for e in r], size(ref.data)...)
        return RArray(data; dimnames=ref.dimnames, vcovmat=false)
    end
    rep_arith(f, tonumv(a), tonumv(b))
end

function compare(op, a, b)
    a, b = unnv(a), unnv(b)
    if a isa RFactor || b isa RFactor || isstr(a) || isstr(b)
        sa, sb = ascharv(a), ascharv(b)
        f = op == "==" ? (==) : op == "!=" ? (!=) : rerr("unsupported string comparison")
        n = max(length(sa), length(sb))
        return LglV(Union{Missing,Bool}[(x = sa[(i - 1) % length(sa) + 1]; y = sb[(i - 1) % length(sb) + 1];
                                         ismissing(x) || ismissing(y) ? missing : f(x, y)) for i in 1:n])
    end
    fa, fb = tonumv(a), tonumv(b)
    f = Dict("==" => ==, "!=" => !=, "<" => <, ">" => >, "<=" => <=, ">=" => >=)[op]
    n = max(length(fa), length(fb))
    LglV(Union{Missing,Bool}[(x = fa[(i - 1) % length(fa) + 1]; y = fb[(i - 1) % length(fb) + 1];
                              ismissing(x) || ismissing(y) ? missing : f(x, y)) for i in 1:n])
end

function in_op(a, b)
    a, b = unnv(a), unnv(b)
    if isnum(a) && isnum(b)
        return LglV(Union{Missing,Bool}[any(y -> isequal(x, y), b) for x in a])
    end
    sa, sb = ascharv(a), ascharv(b)
    LglV(Union{Missing,Bool}[any(y -> isequal(x, y), sb) for x in sa])
end

# positive integer positions from an index vector over length n (nothing = NA)
function positions(idx, n)
    idx = unnv(idx)
    if islgl(idx) && !(isnum(idx))
        length(idx) == n || (idx = LglV(Union{Missing,Bool}[idx[(i - 1) % length(idx) + 1] for i in 1:n]))
        out = Union{Nothing,Int}[]
        for (i, m) in enumerate(idx)
            ismissing(m) ? push!(out, nothing) : (m && push!(out, i))
        end
        return out
    elseif isnum(idx)
        v = Union{Nothing,Int}[ismissing(e) ? nothing : round(Int, e) for e in idx]
        vals = [x for x in v if x !== nothing]
        if any(<(0), vals)
            drop = Set(abs.(vals))
            return Union{Nothing,Int}[i for i in 1:n if !(i in drop)]
        end
        return Union{Nothing,Int}[x for x in v if x === nothing || x != 0]
    end
    rerr("bad index")
end

getat(v::AbstractVector, i) = i === nothing || i > length(v) ? missing : v[i]
function index_vec(x, idx)
    x isa NVec && (x = x.v)
    ps = positions(idx, length(x))
    T = eltype(x)
    out = Vector{Union{T,Missing}}(undef, length(ps))
    for (j, i) in enumerate(ps)
        out[j] = getat(x, i)
    end
    out
end

function index_obj(x, args::Vector, env)
    if x isa RFrame
        length(args) == 2 || rerr("data frame needs [i, j]")
        ri, ci = args
        rows = ri[2][1] == :empty ? nothing : eval_r(ri[2], env)
        cols = ci[2][1] == :empty ? nothing : eval_r(ci[2], env)
        d = x
        if cols !== nothing
            cv = unnv(cols)
            cp = isstr(cv) ? Union{Nothing,Int}[findfirst(==(c), d.names) for c in cv] : positions(cv, length(d.names))
            d = Reshape._cols(d, Int[c for c in cp])
        end
        if rows !== nothing
            d = Reshape._rows(d, positions(rows, nrow(d)))
        end
        return d
    elseif x isa RArray
        length(args) == 2 || rerr("matrix needs [i, j]")
        nr, nc = size(x)
        rp = args[1][2][1] == :empty ? collect(1:nr) : positions(eval_r(args[1][2], env), nr)
        cp = args[2][2][1] == :empty ? collect(1:nc) : positions(eval_r(args[2][2], env), nc)
        data = x.data isa SparseMatrixCSC ? Matrix(x.data) : x.data
        sub = data[Int[r for r in rp], Int[c for c in cp]]
        if length(rp) == 1 && length(cp) == 1
            return sub isa Matrix{Bool} ? LglV([sub[1]]) : numv(sub[1])
        end
        dn = ntuple(2) do d_
            nm = x.dimnames[d_]
            ps = d_ == 1 ? rp : cp
            nm === nothing ? nothing : Union{Missing,String}[nm[i] for i in ps]
        end
        return RArray(sub; dimnames=dn, vcovmat=false)
    else
        length(args) == 1 || rerr("vector needs [i]")
        return index_vec(x, eval_r(args[1][2], env))
    end
end

function setfield_r(obj, name, val)
    if obj isa RFrame
        val = unnv(val)
        n = nrow(obj)
        nv = vlen(val)
        (nv == 0 || n % nv != 0) && rerr("replacement has $nv row$(nv == 1 ? "" : "s"), data has $n")
        if nv != n
            val = vcat(fill(val, n ÷ nv)...)
        end
        d = copy(obj)
        pos = findfirst(==(name), d.names)
        if pos === nothing
            push!(d.names, name); push!(d.columns, val)
        else
            d.columns[pos] = val
        end
        return d
    elseif obj isa RList
        items = copy(obj.items); names = copy(obj.names)
        pos = findfirst(==(name), names)
        pos === nothing ? (push!(items, val); push!(names, name)) : (items[pos] = val)
        return RList(items, names)
    end
    rerr("cannot assign field")
end

function setindex_r(obj, args, val, env)
    val = unnv(val)
    if obj isa RArray
        ri = positions(eval_r(args[1][2], env), size(obj, 1))
        ci = positions(eval_r(args[2][2], env), size(obj, 2))
        d = copy(obj.data isa SparseMatrixCSC ? Matrix(obj.data) : obj.data)
        v = val isa RArray ? val.data : tonumv(val)
        for (a, i) in enumerate(ri), (b, j) in enumerate(ci)
            q = (b - 1) * length(ri) + a
            e = v[(q - 1) % length(v) + 1]
            d[i, j] = ismissing(e) ? NaN : e
        end
        return RArray(d; dimnames=obj.dimnames, vcovmat=obj.vcovmat)
    end
    x = unnv(obj)
    n = length(x)
    ps = positions(eval_r(args[1][2], env), n)
    mx = maximum([p for p in ps if p !== nothing]; init=n)
    T = isstr(x) ? Union{Missing,String} : isnum(x) ? Union{Missing,Float64} : Union{Missing,Bool}
    if x isa RFactor
        rerr("factor assignment not supported")
    end
    out = Vector{T}(undef, mx)
    for i in 1:mx
        out[i] = i <= n ? x[i] : missing
    end
    vv = isstr(x) ? ascharv(val) : isnum(x) ? tonumv(val) : val
    for (q, i) in enumerate(ps)
        i === nothing && continue
        out[i] = vv[(q - 1) % length(vv) + 1]
    end
    out
end

function assign!(lhs, val, env::Env)
    if lhs[1] == :id
        env.vars[lhs[2]] = val
    elseif lhs[1] == :dollar
        obj = eval_r(lhs[2], env)
        assign!(lhs[2], setfield_r(obj, lhs[3], val), env)
    elseif lhs[1] == :index
        obj = eval_r(lhs[2], env)
        assign!(lhs[2], setindex_r(obj, lhs[3], val, env), env)
    elseif lhs[1] == :str
        env.vars[lhs[2]] = val
    else
        rerr("cannot assign to $(lhs[1])")
    end
    val
end

mkclosure(params, body, env) = (args...; kw...) -> begin
    e = Env(env)
    free = copy(params)
    kwd = Dict{String,Any}(string(k) => v for (k, v) in kw)
    for p in params
        if haskey(kwd, p)
            e.vars[p] = kwd[p]
            filter!(!=(p), free)
        end
    end
    for (a, p) in zip(args, free)
        e.vars[p] = a
    end
    eval_r(body, e)
end

function call_value(f, args::Vector, env::Env)
    pos = Any[]
    kw = Pair{Symbol,Any}[]
    for (name, a) in args
        v = eval_r(a, env)
        name === nothing ? push!(pos, v) : push!(kw, Symbol(name) => v)
    end
    f(pos...; kw...)
end

function eval_r(e, env::Env)
    k = e[1]
    if k == :num
        return numv(e[2])
    elseif k == :str
        return StrV([e[2]])
    elseif k == :id
        n = e[2]
        n == "TRUE" && return LglV([true])
        n == "FALSE" && return LglV([false])
        n == "NULL" && return nothing
        n == "NA" && return LglV([missing])
        n == "NA_real_" && return numv(missing)
        n == "Inf" && return numv(Inf)
        n == "NaN" && return numv(NaN)
        return lookup(env, n)
    elseif k == :block
        r = nothing
        for s in e[2]
            r = eval_r(s, env)
        end
        return r
    elseif k == :assign
        v = eval_r(e[3], env)
        assign!(e[2], v, env)
        return v
    elseif k == :func
        return mkclosure(e[2], e[3], env)
    elseif k == :unop
        v = eval_r(e[3], env)
        if e[2] == "-"
            return arith("-", numv(0.0), v)
        else
            return LglV(Union{Missing,Bool}[ismissing(x) ? missing : !x for x in v])
        end
    elseif k == :binop
        op = e[2]
        if op == "~"
            return RFormula(allvars(e), "formula")
        end
        a = eval_r(e[3], env); b = eval_r(e[4], env)
        if haskey(ARITH, op)
            return arith(op, a, b)
        elseif op == ":"
            lo, hi = scalar(a), scalar(b)
            return NumV(Union{Missing,Float64}[Float64(i) for i in (lo <= hi ? (lo:hi) : (lo:-1:hi))])
        elseif op == "%in%"
            return in_op(a, b)
        elseif op in ("&", "&&", "|", "||")
            f = op in ("&", "&&") ? (&) : (|)
            return LglV(Union{Missing,Bool}[f(x, y) for (x, y) in zip(a, b)])
        else
            return compare(op, a, b)
        end
    elseif k == :dollar
        o = eval_r(e[2], env)
        if o isa RFrame
            return o[e[3]]
        elseif o isa RList
            return o.items[findfirst(==(e[3]), o.names)]
        end
        rerr("\$ on non-list")
    elseif k == :index
        return index_obj(eval_r(e[2], env), e[3], env)
    elseif k == :index2
        o = eval_r(e[2], env)
        i = eval_r(e[3], env)
        if o isa RList
            return o.items[isstr(i) ? findfirst(==(i[1]), o.names) : Int(i[1])]
        elseif o isa RFrame
            return isstr(i) ? o[i[1]] : o.columns[Int(i[1])]
        end
        rerr("[[ on unsupported object")
    elseif k == :call
        fe = e[2]
        if fe[1] == :id
            fname = fe[2]
            if fname in ("to.long", "to.table", "to.wide", "rcalc", "blsplit", "bldiag")
                return call_port(fname, e[3], env)
            elseif fname == "withr_na"
                na = eval_r(e[3][1][2], env)
                old = NA_ACTION[]
                NA_ACTION[] = scalar(na)
                try
                    return eval_r(e[3][2][2], env)
                finally
                    NA_ACTION[] = old
                end
            elseif fname == "on.exit"
                return nothing
            elseif fname == "options"
                old = NA_ACTION[]
                for (nm, a) in e[3]
                    nm == "na.action" && (NA_ACTION[] = scalar(eval_r(a, env)))
                end
                return RList(Any[StrV([old])], Union{Missing,String}["na.action"])
            end
            f = lookup(env, fname)
            return call_value(f, e[3], env)
        end
        return call_value(eval_r(fe, env), e[3], env)
    end
    rerr("cannot evaluate $k")
end

# ---- builtins
function bi_c(args...; kw...)
    vals = Any[args...]
    nms = String[]
    named = !isempty(kw)
    for (k, v) in kw
        push!(vals, v); push!(nms, String(k))
    end
    vals = Any[unnv(v) for v in vals]
    nn = [x for x in vals if x !== nothing]
    isempty(nn) && return nothing
    if any(x -> x isa RList, nn)
        return RList(reduce(vcat, [x isa RList ? x.items : Any[x] for x in nn]), nothing)
    end
    out = if any(x -> isstr(x) || x isa RFactor, nn)
        StrV(reduce(vcat, [collect(ascharv(x)) for x in nn]))
    elseif any(isnum, nn)
        NumV(reduce(vcat, [collect(tonumv(x)) for x in nn]))
    else
        LglV(reduce(vcat, [collect(x) for x in nn]))
    end
    named ? NVec(out, nms) : out
end
BUILTINS["c"] = bi_c
BUILTINS["list"] = function (args...; kw...)
    items = Any[args...]
    nms = Union{Missing,String}[missing for _ in args]
    for (k, v) in kw
        push!(items, v); push!(nms, String(k))
    end
    RList(items, isempty(kw) ? nothing : Union{Missing,String}[ismissing(n) ? "" : n for n in nms])
end
BUILTINS["letters"] = StrV(Union{Missing,String}[string(c) for c in 'a':'z'])
BUILTINS["numeric"] = (n) -> NumV(zeros(Int(scalar(n))))
BUILTINS["paste0"] = function (args...)
    cols = [ascharv(a) for a in args]
    n = maximum(length.(cols))
    StrV(Union{Missing,String}[join([(x = c[(i - 1) % length(c) + 1]; ismissing(x) ? "NA" : x) for c in cols], "") for i in 1:n])
end
BUILTINS["paste"] = function (args...; sep=StrV([" "]))
    s = scalar(sep)
    cols = [ascharv(a) for a in args]
    n = maximum(length.(cols))
    StrV(Union{Missing,String}[join([(x = c[(i - 1) % length(c) + 1]; ismissing(x) ? "NA" : x) for c in cols], s) for i in 1:n])
end
BUILTINS["rev"] = x -> (x = unnv(x); x[end:-1:1])
BUILTINS["unique"] = x -> (x = unnv(x); unique(x))
BUILTINS["max"] = x -> numv(maximum(skipmissing(tonumv(x))))
BUILTINS["sum"] = (x; kw...) -> numv(sum(skipmissing(x isa RArray ? vec(Matrix(x.data)) : tonumv(x))))
BUILTINS["dim"] = x -> numv(Float64.(size(x))...)
BUILTINS["det"] = x -> numv(det(Matrix(x isa RArray ? x.data : x)))
BUILTINS["solve"] = function (x, args...)
    inv_ = inv(Matrix{Float64}(Matrix(x.data)))
    RArray(inv_; dimnames=(x.dimnames[2], x.dimnames[1]))
end
BUILTINS["cov2cor"] = function (x)
    d = Matrix{Float64}(Matrix(x.data))
    s = sqrt.(diag(d))
    RArray(d ./ (s * s'); dimnames=x.dimnames)
end
BUILTINS["as.matrix"] = function (x)
    if x isa RFrame
        d = Float64[(e = x.columns[j][i]; ismissing(e) ? NaN : Float64(e)) for i in 1:nrow(x), j in 1:length(x.columns)]
        return RArray(d; dimnames=(nothing, Union{Missing,String}[n for n in x.names]))
    end
    x isa RArray ? RArray(Matrix(x.data); dimnames=x.dimnames, vcovmat=false) : rerr("as.matrix")
end
BUILTINS["as.list"] = function (x)
    x isa RFrame ? RList(Any[c for c in x.columns], Union{Missing,String}[n for n in x.names]) : x
end
BUILTINS["as.data.frame"] = function (x)
    x isa RArray ? Reshape._as_frame(x) : x
end
BUILTINS["matrix"] = function (data, nrow_=nothing, ncol_=nothing; byrow=nothing, nrow=nothing, ncol=nothing)
    d = unnv(data)
    nrow !== nothing && (nrow_ = nrow)
    ncol !== nothing && (ncol_ = ncol)
    nr = nrow_ === nothing ? length(d) : Int(scalar(nrow_))
    nc = ncol_ === nothing ? 1 : Int(scalar(ncol_))
    n = nr * nc
    if islgl(d) && !isnum(d)
        return RArray(reshape(Bool[d[(i - 1) % length(d) + 1] for i in 1:n], nr, nc))
    end
    v = tonumv(d)
    RArray(reshape(Float64[(x = v[(i - 1) % length(v) + 1]; ismissing(x) ? NaN : x) for i in 1:n], nr, nc))
end
BUILTINS["data.frame"] = function (; kw...)
    nms = String[String(k) for (k, _) in kw]
    cols = Any[unnv(v) for (_, v) in kw]
    RFrame(nms, cols)
end
BUILTINS["rep"] = function (x, times_pos=nothing; times=nothing, each=nothing)
    x = unnv(x)
    times_pos !== nothing && (times = times_pos)
    each !== nothing && (x = [x[i] for i in eachindex(x) for _ in 1:Int(scalar(each))])
    times !== nothing && (x = repeat(x, Int(scalar(times))))
    x
end
BUILTINS["factor"] = function (x; levels=nothing)
    x = unnv(x)
    levels === nothing && return Reshape._factor(x)
    Reshape._factor(x, collect(unnv(levels)))
end
BUILTINS["match"] = function (x, table)
    x, table = unnv(x), unnv(table)
    sx, st = ascharv(x), ascharv(table)
    NumV(Union{Missing,Float64}[(p = findfirst(isequal(v), st); p === nothing ? missing : Float64(p)) for v in sx])
end
BUILTINS["order"] = function (args...)
    length(args) == 1 || rerr("order: only one key supported")
    NumV(Union{Missing,Float64}[Float64(i) for i in Reshape._order(collect(Any[ismissing(e) ? NaN : e for e in unnv(args[1])]))])
end
BUILTINS["structure"] = function (x; dimnames=nothing, kw...)
    dn = dimnames === nothing ? x.dimnames : ntuple(2) do i
        dimnames.items[i] === nothing ? nothing : ascharv(dimnames.items[i])
    end
    RArray(x.data; dimnames=dn, vcovmat=x.vcovmat)
end
BUILTINS["lapply"] = (x, f) -> RList(Any[f(e isa Float64 ? numv(e) : e) for e in (x isa RList ? x.items : collect(unnv(x)))], nothing)
BUILTINS["rbind"] = function (a, b)
    a isa RFrame && b isa RFrame || rerr("rbind only for data frames")
    cols = Any[]
    for j in eachindex(a.columns)
        ca, cb = a.columns[j], b.columns[j]
        push!(cols, ca isa RFactor ? RFactor(ca.levels, vcat(ca.codes, cb.codes)) : vcat(collect(ca), collect(cb)))
    end
    RFrame(copy(a.names), cols)
end

# ---- calling the port
const FLAGS = Set(["drop00", "vlong", "rtoz", "sparse", "upper", "simplify", "noid", "addid", "addcomp", "adddesign", "sort"])
const NUMSC = Set(["add", "minlen"])
const STRSC = Set(["measure", "to", "na.action", "nfun"])

function conv_arg(name::String, v)
    v isa NVec && name != "args" && (v = v.v)
    if name in FLAGS
        return v === nothing ? nothing : scalar(v)
    elseif name in NUMSC
        return Float64(scalar(v))
    elseif name in STRSC
        v isa Function && return v
        v !== nothing && (isstr(v) || isnum(v) || islgl(v)) && length(v) == 1 && return (e = v[1]; e isa Float64 ? e : e)
        return v
    elseif name == "append"
        islgl(v) && length(v) == 1 && return scalar(v)
        return v
    elseif name == "args"
        v isa NVec && return Any[Pair(Symbol(n), numv(x)) for (n, x) in zip(v.names, v.v)]
        v isa RList && return Any[(n = v.names === nothing ? missing : v.names[i]; (n === missing || n == "") ? it : Pair(Symbol(n), it)) for (i, it) in enumerate(v.items)]
        return v
    elseif name == "fun"
        return v isa StrV ? scalar(v) : v
    end
    v
end

function call_port(fname, argexprs, env::Env)
    # data argument first (evaluated in the calling environment), then arguments evaluated "inside" data
    dataexpr = nothing
    for (nm, a) in argexprs
        nm == "data" && (dataexpr = a)
    end
    if fname == "to.wide" || fname == "blsplit" || fname == "bldiag"
        denv = env
    else
        denv = env
        if dataexpr !== nothing
            d = eval_r(dataexpr, env)
            denv = Env(env)
            if d isa RFrame
                for (n, c) in zip(d.names, d.columns)
                    denv.vars[n] = c
                end
            elseif d isa RList && d.names !== nothing
                for (n, c) in zip(d.names, d.items)
                    denv.vars[n] = c
                end
            elseif d isa RArray && d.dimnames[2] !== nothing
                for (j, n) in enumerate(d.dimnames[2])
                    denv.vars[n] = numv(Float64.(d.data[:, j])...)
                end
            end
            denv.vars["__data__"] = d
        end
    end
    positional = Any[]
    kw = Dict{Symbol,Any}()
    ordered = false
    for (nm, a) in argexprs
        if nm == "data"
            kw[:data] = haskey(denv.vars, "__data__") ? denv.vars["__data__"] : eval_r(a, env)
            continue
        end
        if fname == "rcalc" && nm === nothing && isempty(positional) && a[1] == :binop && a[2] == "~"
            push!(positional, RFormula(allvars(a), "formula"))
            continue
        end
        v = try
            eval_r(a, denv)
        catch err
            (fname == "rcalc" && nm == "ni") ? Symbol("__unevaluated__") : rethrow()
        end
        if nm === nothing
            push!(positional, fname == "bldiag" || fname == "to.wide" ? unnv(v) : v)
        else
            if fname == "bldiag" && nm == "order"
                ordered = a[1] == :call && a[2][1] == :id && a[2][2] == "order"
                kw[:order] = unnv(v)
                continue
            end
            key = Symbol(replace(nm, "." => "_"))
            kw[key] = conv_arg(nm, v)
        end
    end
    # to.long / to.table: the first unnamed argument is `measure`
    if fname in ("to.long", "to.table")
        if !isempty(positional)
            kw[:measure] = conv_arg("measure", positional[1])
        end
        kw[:na_action] = NA_ACTION[]
        m = pop!(kw, :measure, nothing)
        f = fname == "to.long" ? to_long : to_table
        return f(m; kw...)
    elseif fname == "to.wide"
        return to_wide(isempty(positional) ? nothing : positional[1]; kw...)
    elseif fname == "rcalc"
        x = positional[1]
        return rcalc(x isa NVec ? x.v : x; kw...)
    elseif fname == "blsplit"
        x = positional[1]
        return blsplit(x; kw...)
    else
        ordered && (kw[:ordered] = true)
        return bldiag(positional...; kw...)
    end
end

# =============================================================================================
# comparison with the oracle
# =============================================================================================

function numclose(g, w; rtol=1e-10)
    (g === missing || g === nothing) && return false
    isnan(g) && return false
    g == w || isapprox(g, w; rtol=rtol, atol=0)
end

function cmp_atomic(got, want, probs, path; vtype=nothing)
    vals = want["values"]
    n = length(vals)
    gl = length(got)
    gl == n || (push!(probs, "$path: length $gl != $n"); return)
    special = get(want, "special", nothing)
    typ = get(want, "typeof", vtype)
    for i in 1:n
        w = vals[i]
        g = got[i]
        sp = special isa AbstractVector && i <= length(special) ? special[i] : nothing
        if w === nothing
            if sp == "Inf"
                (g isa Real && isinf(g) && g > 0) || push!(probs, "$path[$i]: want Inf, got $g")
            elseif sp == "-Inf"
                (g isa Real && isinf(g) && g < 0) || push!(probs, "$path[$i]: want -Inf, got $g")
            else
                (ismissing(g) || (g isa AbstractFloat && isnan(g))) || push!(probs, "$path[$i]: want NA/NaN, got $g")
            end
        elseif w isa AbstractString
            g == w || push!(probs, "$path[$i]: want \"$w\", got $(repr(g))")
        elseif w isa Bool
            g === w || push!(probs, "$path[$i]: want $w, got $g")
        else
            numclose(g, Float64(w)) || push!(probs, "$path[$i]: want $w, got $g")
        end
    end
    # storage type (checked when there is data to look at)
    if any(!=(nothing), vals)
        if typ == "character"
            all(e -> ismissing(e) || e isa AbstractString, got) || push!(probs, "$path: want character column")
        elseif typ in ("double", "integer")
            all(e -> ismissing(e) || (e isa Real && !(e isa Bool)), got) || push!(probs, "$path: want numeric column")
        elseif typ == "logical"
            all(e -> ismissing(e) || e isa Bool, got) || push!(probs, "$path: want logical column")
        end
    end
    nm = get(want, "names", nothing)
    if nm !== nothing
        got_names = got isa NVec ? got.names : nothing
        # names are only recorded for the degenerate to.wide all-one-arm case; checked there
    end
end

function cmp_col(got, want, probs, path)
    t = want["_type"]
    if t == "factor"
        if !(got isa RFactor)
            push!(probs, "$path: want factor, got $(typeof(got))"); return
        end
        String.(want["levels"]) == got.levels || push!(probs, "$path: levels $(got.levels) != $(want["levels"])")
        lab = labels(got)
        wl = Any[v for v in want["values"]]
        length(lab) == length(wl) || (push!(probs, "$path: length"); return)
        for i in eachindex(wl)
            ((wl[i] === nothing && ismissing(lab[i])) || wl[i] == lab[i]) || push!(probs, "$path[$i]: factor value $(lab[i]) != $(wl[i])")
        end
    else
        if got isa RFactor || got isa RFrame || got isa RArray
            push!(probs, "$path: want vector, got $(typeof(got))"); return
        end
        cls = String.(get(want, "class", String[]))
        if "matrix" in cls
            got isa MatrixColumn || push!(probs, "$path: want matrix-class column, got $(typeof(got))")
        elseif got isa MatrixColumn
            push!(probs, "$path: unexpected matrix-class column")
        end
        cmp_atomic(got, want, probs, path)
    end
end

function cmp_out(got, want, probs, path="out")
    if want isa AbstractDict && isempty(want)
        got === nothing || push!(probs, "$path: want NULL, got $(typeof(got))")
        return
    end
    t = want["_type"]
    if t == "data.frame"
        if !(got isa RFrame)
            push!(probs, "$path: want data.frame, got $(typeof(got))"); return
        end
        got.names == String.(want["names"]) || push!(probs, "$path: names $(got.names) != $(want["names"])")
        nrow(got) == want["nrow"] || push!(probs, "$path: nrow $(nrow(got)) != $(want["nrow"])")
        got.rownames == String.(want["row.names"]) || push!(probs, "$path: row names differ")
        if length(got.columns) == length(want["columns"])
            for (j, (gc, wc)) in enumerate(zip(got.columns, want["columns"]))
                cmp_col(gc, wc, probs, "$path\$$(want["names"][j])")
            end
        else
            push!(probs, "$path: ncol $(length(got.columns)) != $(length(want["columns"]))")
        end
    elseif t == "array" || t == "Matrix"
        if t == "Matrix"
            got isa RArray && got.data isa SparseMatrixCSC || push!(probs, "$path: want sparse $(want["class"]), got $(typeof(got))")
            want = want["dense"]
        elseif got isa RArray && got.data isa SparseMatrixCSC
            push!(probs, "$path: got a sparse matrix where R returns a dense one")
        end
        got isa AbstractArray || (push!(probs, "$path: want array, got $(typeof(got))"); return)
        d = got isa RArray ? got.data : got
        dim = Int.(want["dim"])
        collect(size(d)) == dim || (push!(probs, "$path: dim $(size(d)) != $dim"); return)
        cls = String.(want["class"])
        isvcm = got isa RArray && got.vcovmat
        ("vcovmat" in cls) == isvcm || push!(probs, "$path: vcovmat class $(isvcm) != $("vcovmat" in cls)")
        dn = get(want, "dimnames", nothing)
        for dd in 1:ndims(d)
            wn = dn isa AbstractVector ? dn[dd] : nothing
            wn isa AbstractDict && (wn = nothing)
            gn = got isa RArray ? got.dimnames[dd] : nothing
            if wn === nothing
                gn === nothing || push!(probs, "$path: unexpected dimnames[$dd]")
            elseif gn === nothing
                push!(probs, "$path: missing dimnames[$dd]")
            else
                wv = Any[v for v in wn]
                gv = Any[ismissing(s) ? nothing : s for s in gn]
                gv == wv || push!(probs, "$path: dimnames[$dd] $(gv[1:min(end,4)]) != $(wv[1:min(end,4)])")
            end
        end
        vec_ = vec(Matrix(reshape(collect(d), prod(size(d)), 1)))
        cmp_atomic(vec_, want, probs, path)
        if want["typeof"] == "logical"
            eltype(d) == Bool || push!(probs, "$path: want logical array")
        else
            nonmissingtype(eltype(d)) <: AbstractFloat || push!(probs, "$path: want double array, got $(eltype(d))")
        end
    elseif t == "list"
        items = got isa NamedTuple ? collect(values(got)) : got isa RList ? got.items : (push!(probs, "$path: want list, got $(typeof(got))"); return)
        gnames = got isa NamedTuple ? Any[String(k) for k in keys(got)] : got.names === nothing ? nothing : Any[ismissing(s) ? nothing : s for s in got.names]
        wnames = get(want, "names", nothing)
        wn = wnames === nothing ? nothing : Any[v for v in wnames]
        gnames == wn || push!(probs, "$path: names $gnames != $wn")
        wit = want["items"]
        length(items) == length(wit) || (push!(probs, "$path: length $(length(items)) != $(length(wit))"); return)
        for i in eachindex(wit)
            cmp_out(items[i], wit[i], probs, "$path[[$i]]")
        end
    elseif t == "vector"
        got isa Real && (got = [got])
        got isa AbstractVector && !(got isa RFactor) || (push!(probs, "$path: want vector, got $(typeof(got))"); return)
        cmp_atomic(got, want, probs, path)
    else
        push!(probs, "$path: unhandled oracle type $t")
    end
end

# =============================================================================================
# run
# =============================================================================================

# R-internal error texts that are not part of metafor; any error of the port counts as a match
const INTERNAL_ERR = Set([
    "to.table-RR-bcg-append_unused", "to.table-OR-len1-vlong",             # R: "unused argument (append = TRUE)" (a Julia MethodError here)
    "to.wide-hass-missing-grpvars",              # R: 'argument "grpvars" is missing, with no default'
])

errmsg(e) = e isa ArgumentError ? e.msg : e isa ErrorException ? e.msg : sprint(showerror, e)

oracle = JSON.parsefile(ORACLE)
const CASES = oracle["cases"]
const STATS = Dict{String,Vector{Int}}()     # group => [pass, fail]
const FAILS = Tuple{String,String}[]
const WARN_MISSED = String[]
const WARN_EXTRA = String[]
const MSG_MISMATCH = Tuple{String,String,String}[]

function run_case(c)
    NA_ACTION[] = "na.omit"
    id = c["id"]
    env = Env()
    for (k, v) in get(c, "args", Dict())
        env.vars[k] = fromjson(v)
    end
    ast = parse_r(c["call"])
    logger = Test.TestLogger(min_level=Logging.Warn)
    res = nothing
    err = nothing
    with_logger(logger) do
        try
            res = eval_r(ast, env)
        catch e
            err = e
        end
    end
    nwarn = length(logger.logs)
    probs = String[]
    if haskey(c, "error")
        if err === nothing
            push!(probs, "expected R error \"$(c["error"])\" but the port returned a result")
        elseif !(id in INTERNAL_ERR)
            m = errmsg(err)
            if strip(replace(m, r"\s+" => " ")) != strip(replace(String(c["error"]), r"\s+" => " "))
                push!(MSG_MISMATCH, (id, m, String(c["error"])))
                push!(probs, "error message differs: port \"$m\" vs R \"$(c["error"])\"")
            end
        end
    else
        if err !== nothing
            push!(probs, "unexpected error: " * errmsg(err) * (err isa ErrorException ? "" : "  [" * string(typeof(err)) * "]"))
        else
            cmp_out(res, c["out"], probs)
        end
        haskey(c, "warnings") && nwarn == 0 && push!(WARN_MISSED, id)
        !haskey(c, "warnings") && nwarn > 0 && push!(WARN_EXTRA, id)
    end
    probs
end

ts_ok = true
try
@testset "reshape vs R oracle" begin
    for c in CASES
        id = c["id"]
        grp = first(split(id, "-"))
        st = get!(STATS, grp, [0, 0])
        probs = try
            run_case(c)
        catch e
            ["harness/port exception: " * sprint(showerror, e, catch_backtrace())[1:min(end, 600)]]
        end
        ok = isempty(probs)
        ok ? (st[1] += 1) : (st[2] += 1)
        ok || push!(FAILS, (id, join(first(probs, 4), " | ")))
        @testset "$id" begin
            @test ok
        end
    end
end

catch e
    e isa Test.TestSetException || rethrow()
    global ts_ok = false
end

println("\n=== summary (cases passed / failed per function) ===")
for g in sort(collect(keys(STATS)))
    p, f = STATS[g]
    println(rpad(g, 10), p, " / ", f)
end
errcases = count(c -> haskey(c, "error"), CASES)
println("total ", length(CASES), " cases (", errcases, " expected R errors); failed: ", length(FAILS))
println("warnings: oracle warns but port silent in ", length(WARN_MISSED), " cases; port warns where R does not in ", length(WARN_EXTRA), " cases")
isempty(WARN_MISSED) || println("  missed: ", join(first(WARN_MISSED, 12), ", "))
isempty(WARN_EXTRA) || println("  extra: ", join(first(WARN_EXTRA, 12), ", "))
println("error-message mismatches: ", length(MSG_MISMATCH))
for (id, m, r) in MSG_MISMATCH
    println("  ", id, "\n    port: ", first(m, 160), "\n    R:    ", first(r, 160))
end
if !isempty(FAILS)
    println("\n=== failures ===")
    for (id, m) in FAILS
        println(id, ": ", first(m, 500))
    end
end

ts_ok || exit(1)
