# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of formula.rma(), model.matrix.rma(), update.rma() and simulate.rma() from the R package metafor 5.3-4
# (R/formula.rma.r, model.matrix.rma.r, update.rma.r, simulate.rma.r, and the helpers .mvrnorm() / .applyolim()),
# plus the parts of R's stats::update.formula() / terms.formula(simplify = TRUE) and of rnorm() (Mersenne-Twister,
# Inversion) that these need. Original R code Copyright (C) Wolfgang Viechtbauer; GPL-2.0-or-later. R is GPL-2 | GPL-3.
# Included INSIDE the Metafor module (after rma_uni.jl, rma_mv.jl, rma_mh_peto.jl, selmodel.jl, rma_glmm.jl,
# r_rng.jl). Not yet included by src/Metafor.jl.
#
# Conventions:
# * R's options(na.action) is the keyword `na_action` ("na.omit", "na.exclude", "na.pass", "na.fail").
# * The Julia fit structs are immutable and keep no call; `fit_call(fn, args...; kw...)` fits and registers the call
#   (R: res$call) for `update_rma()` and `formula_rma()`.
# * Formulas are strings in R syntax. `update_formula()` reproduces update.formula() incl. term simplification and R's
#   deparsed text ("~x1 + x2 - 1"); `deparse_formula()` gives R's spacing of a formula as written.
# * `simulate_rma()` draws normals with R's rnorm() on the R-compatible stream of RRngCore, so `seed=s` reproduces
#   R's simulate(x, seed = s).

using LinearAlgebra: Symmetric, eigen
using Distributions: Normal, quantile

const _TR_NA_ACTIONS = ("na.omit", "na.exclude", "na.fail", "na.pass")

# ---------------------------------------------------------------- the recorded call (R: res$call)

"""
    RmaCall(fn, npos, args)

An unevaluated call (R: the value of `update(..., evaluate = FALSE)`): function `fn` and its arguments as an ordered
vector of `name => value` pairs; the first `npos` are passed positionally.
"""
mutable struct RmaCall
    fn::Any
    npos::Int
    args::Vector{Pair{Symbol,Any}}
end

_rcall_copy(c::RmaCall) = RmaCall(c.fn, c.npos, copy(c.args))
function Base.getindex(c::RmaCall, k::Symbol)
    i = findfirst(p -> p.first === k, c.args)
    i === nothing ? nothing : c.args[i].second
end
_rcall_has(c::RmaCall, k::Symbol) = any(p -> p.first === k, c.args)
function Base.setindex!(c::RmaCall, v, k::Symbol)
    i = findfirst(p -> p.first === k, c.args)
    i === nothing ? push!(c.args, k => v) : (c.args[i] = k => v)
    return c
end
(c::RmaCall)() = c.fn([p.second for p in c.args[1:c.npos]]...; (p.first => p.second for p in c.args[c.npos+1:end])...)
Base.show(io::IO, c::RmaCall) = print(io, nameof(c.fn), "(", join(["$(p.first) = $(repr(p.second))" for p in c.args], ", "), ")")

"""
    selmodel_rma_uni(x::RmaUni; kwargs...)

R's S3 method `selmodel.rma.uni()`, which [`selmodel`](@ref) dispatches to. R's `match.call()` inside it records
`selmodel.rma.uni(x = ..., type = ...)` as `x\$call` of the fit, so the port records this function (dots to underscores)
and `update()` refits through it.
"""
selmodel_rma_uni(x::RmaUni; kwargs...) = selmodel(x; kwargs...)

# names of the positional arguments of the model functions (R: match.call() names them)
_tr_posnames(fn) = fn === rma_uni ? (:yi, :vi) : fn === rma_mv ? (:yi, :V) : (fn === selmodel || fn === selmodel_rma_uni) ? (:x,) : ()

# order of the formal arguments of R's functions: match.call() stores the call's arguments in this order
const _TR_FORMALS = Dict{Any,Vector{Symbol}}()
function _tr_formals(fn)
    isempty(_TR_FORMALS) && merge!(_TR_FORMALS, Dict{Any,Vector{Symbol}}(
        rma_uni => Symbol.(split("yi vi sei weights ai bi ci di n1i n2i x1i x2i t1i t2i m1i m2i sd1i sd2i xi mi ri ti fi pi sdi r2i mini maxi ni mods scale measure data slab subset add to drop00 intercept method weighted test level btt att tau2 verbose digits control")),
        rma_mv => Symbol.(split("yi V W mods data slab subset random struct intercept method test dfs level btt R Rscale sigma2 tau2 rho gamma2 phi cvvc sparse verbose digits control")),
        rma_mh => Symbol.(split("ai bi ci di n1i n2i x1i x2i t1i t2i measure data slab subset add to drop00 correct level verbose digits")),
        rma_peto => Symbol.(split("ai bi ci di n1i n2i data slab subset add to drop00 level verbose digits")),
        rma_glmm => Symbol.(split("ai bi ci di n1i n2i x1i x2i t1i t2i xi mi ti ni mods measure data slab subset add to drop00 intercept model method coding cor test level btt nAGQ verbose digits control")),
        selmodel => Symbol.(split("x type alternative prec subset delta steps decreasing verbose digits control")),
        selmodel_rma_uni => Symbol.(split("x type alternative prec subset delta steps decreasing verbose digits control"))))
    return get(_TR_FORMALS, fn, Symbol[])
end

# put the keyword arguments of a call in the order of R's formals (R: match.call()); unknown names keep their place at the end
function _tr_order_args!(c::RmaCall)
    f = _tr_formals(c.fn)
    isempty(f) && return c
    rank(p) = (i = findfirst(==(Symbol(rstrip(string(p.first), '_'))), f); i === nothing ? length(f) + 1 : i)
    kw = c.args[c.npos+1:end]
    c.args = vcat(c.args[1:c.npos], kw[sortperm(rank.(kw); alg=MergeSort)])
    return c
end

const _TR_CALLS = IdDict{Any,RmaCall}()

"""
    fit_call(fn, args...; kwargs...)

Fit `fn(args...; kwargs...)` and register the call for [`update_rma`](@ref) / [`formula_rma`](@ref).
"""
function fit_call(fn, args...; kwargs...)
    fn === selmodel && (fn = selmodel_rma_uni)       # R: the call records the S3 method selmodel.rma.uni (match.call() inside it)
    names = _tr_posnames(fn)
    length(args) <= length(names) || throw(ArgumentError("fit_call(): too many positional arguments for $(nameof(fn))."))
    c = RmaCall(fn, length(args), Pair{Symbol,Any}[names[i] => args[i] for i in eachindex(args)])
    for (k, v) in kwargs
        push!(c.args, k => v)
    end
    _tr_order_args!(c)
    res = c()
    _TR_CALLS[res] = c
    return res
end

# calls recorded by the fitters themselves (R: every fit keeps x$call); keyed weakly by the identity of the fit's
# coefficient array, so a fit that is no longer referenced is not kept alive by its call
const _FIT_CALLS = _IdWeakStore{RmaCall}()

"""
    _record_fit_call!(res, fn, pos, kw) -> res

Record the call `fn(pos...; kw...)` that produced `res` (R: `res\$call`), so that `update()` and `formula()` work on
any fit. Trailing positional arguments that are `nothing` are dropped.
"""
function _record_fit_call!(res, fn, pos::Tuple, kw)
    fn === selmodel && (fn = selmodel_rma_uni)       # R: x$call of a selection model names the S3 method selmodel.rma.uni
    key = try
        getproperty(res, :beta)
    catch
        nothing
    end
    key isa AbstractArray || return res
    names = _tr_posnames(fn)
    np = length(pos)
    while np > 0 && pos[np] === nothing
        np -= 1
    end
    np <= length(names) || return res
    c = RmaCall(fn, np, Pair{Symbol,Any}[names[i] => pos[i] for i in 1:np])
    for (k, v) in pairs(kw)
        push!(c.args, k => v)
    end
    _FIT_CALLS[key] = _tr_order_args!(c)
    return res
end

function rcall(x)
    c = get(_TR_CALLS, x, nothing)
    c !== nothing && return c
    key = try
        getproperty(x, :beta)
    catch
        nothing
    end
    key isa AbstractArray && return get(_FIT_CALLS, key, nothing)
    return x isa Union{RmaMh,RmaPeto} ? get(_MHPETO_CALLS, x.vb, nothing) : nothing
end

# ---------------------------------------------------------------- class vector and .chkclass()

function _rmou_rclass(x)
    x isa RmaUniSelmodel && return ["rma.uni.selmodel", "rma.uni", "rma"]
    x isa RmaLs && return ["rma.ls", "rma.uni", "rma"]
    x isa RmaUni && return ["rma.uni", "rma"]
    x isa RmaMv && return (x.robust === nothing ? ["rma.mv", "rma"] : ["robust.rma", "rma.mv", "rma"])
    x isa RmaPeto && return ["rma.peto", "rma"]
    x isa RmaMh && return ["rma.mh", "rma"]
    x isa RmaGlmm && return ["rma.glmm", "rma"]
    return String[]
end

function _tr_chkclass(cls, obj; must=nothing, notav=())
    must !== nothing && !(must in cls) &&
        throw(ArgumentError("Argument '$obj' must be an object of class \"$must\"."))
    any(n -> n in cls, notav) && throw(ArgumentError("Method not available for objects of class \"$(cls[1])\"."))
end

_tr_chkna(a) = a in _TR_NA_ACTIONS || throw(ArgumentError("Unknown 'na.action' specified under options()."))

_tr_isformula(v) = v isa AbstractString && occursin('~', v)

# ---------------------------------------------------------------- formula.rma

"""
    formula_rma(x; type="mods")

R: `formula(x, type = c("mods", "yi", "scale"))`; the formula string, or `nothing` (R: NULL). The Julia fits do not
store formulas, so they are taken from the call registered by [`fit_call`](@ref) (as R stores `formula.mods` /
`formula.yi` / `formula.scale` from the arguments).
"""
function formula_rma(x; type="mods")
    cls = _rmou_rclass(x)
    _tr_chkclass(cls, "x"; must="rma")
    m = [t for t in ("mods", "yi", "scale") if type isa AbstractString && !isempty(type) && startswith(t, type)]
    length(m) == 1 || throw(ArgumentError("'arg' should be one of “mods”, “yi”, “scale”"))
    type = m[1]
    type == "scale" && !("rma.ls" in cls) && throw(ArgumentError("Can only use type='scale' for location-scale models."))
    (("rma.mh" in cls) || ("rma.peto" in cls)) && return nothing          # R: always NULL
    # R: a selection model is built as `res <- x`, so x$formula.mods / x$formula.yi are those of the input model
    if "rma.uni.selmodel" in cls
        uni = getfield(x, :uni)
        return uni === nothing ? nothing : formula_rma(uni; type=type)
    end
    if x isa RmaGlmm && type == "mods"
        return x.formula_mods
    end
    c = rcall(x)
    c === nothing && throw(NotImplementedInPort("formula(): the fit keeps no formula; fit it via fit_call()."))
    yi = c[:yi]
    if type == "yi"
        return _tr_isformula(yi) ? yi : nothing
    elseif type == "scale"
        s = c[:scale]
        return _tr_isformula(s) ? s : nothing
    end
    _tr_isformula(yi) && return "~" * strip(split(yi, '~'; limit=2)[2])    # R: formula.mods = rhs of the yi formula
    mods = c[:mods]
    return _tr_isformula(mods) ? mods : nothing
end

# ---------------------------------------------------------------- model.matrix.rma

_tr_field(x, s::Symbol, default) = hasproperty(x, s) ? getproperty(x, s) : default

function _tr_X(x, f::Bool)
    if x isa RmaMh                                     # R: X = matrix(1, k, 1) for rma.mh / rma.peto
        return ones(f ? x.k_f : x.k, 1)
    end
    f ? _tr_field(x, :X_f, x.X) : x.X
end

"""
    model_matrix_rma(x; asdf=false, na_action="na.omit")

R: `model.matrix(x, asdf = FALSE)` with `options(na.action = na_action)`. Returns the model matrix ("na.omit": X;
"na.exclude"/"na.pass": X.f with rows of missing values kept); with `asdf=true` a `(names, columns)` NamedTuple.
Location-scale fits give `(location = ..., scale = ...)`.

R quirk kept: with "na.fail" and no missing values R never assigns its result and fails with "object 'out' not found".
"""
function model_matrix_rma(x; asdf::Bool=false, na_action="na.omit")
    cls = _rmou_rclass(x)
    _tr_chkclass(cls, "object"; must="rma")
    _tr_chkna(na_action)
    not_na = _tr_field(x, :not_na, trues(size(x isa RmaMh ? ones(x.k, 1) : x.X, 1)))
    if na_action == "na.fail"
        any(.!not_na) && throw(ArgumentError("Missing values in results."))
        error("object 'out' not found")                # R's own text for this internal stop
    end
    f = na_action != "na.omit"
    out = Matrix{Float64}(_tr_X(x, f))
    names = _ismhp(x) ? nothing : _tr_field(x, :coefnames, nothing)    # R: X of rma.mh / rma.peto has no column names ("V1")
    asdf && (out = _tr_asdf(out, names))
    if "rma.ls" in cls
        Z = Matrix{Float64}(f ? x.Z_f : x.Z)
        asdf && (Z = _tr_asdf(Z, x.alphanames))
        return (location = out, scale = Z)
    end
    return out
end

function _tr_asdf(M, names)
    nm = (names === nothing || length(names) != size(M, 2)) ? ["V$j" for j in 1:size(M, 2)] : collect(String.(names))
    return (names = nm, columns = [M[:, j] for j in 1:size(M, 2)])
end

# ---------------------------------------------------------------- update.formula (C_updateform + terms(simplify=TRUE))

const _TR_TOKEN = r"\G\s*(?:(?<num>\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+)|(?<str>\"(?:[^\"\\]|\\.)*\"|'(?:[^'\\]|\\.)*')|(?<name>[\p{L}.][\p{L}\p{N}._]*|`[^`]*`)|(?<op>%[^%]*%|==|!=|<=|>=|&&|\|\||[-+*/^:~(),=<>!&|\[\]$@]))"

function _tr_tokens(s::AbstractString)
    s = strip(s)
    out = Tuple{Symbol,String}[]
    pos = 1
    while pos <= ncodeunits(s)
        m = match(_TR_TOKEN, s, pos)
        (m === nothing || m.match == "") && throw(ArgumentError("Cannot parse formula \"$s\"."))
        kind = m[:num] !== nothing ? :num : m[:str] !== nothing ? :str : m[:name] !== nothing ? :name : :op
        txt = String(m[kind])
        if kind === :str && txt[1] == '\''                 # R deparses a string with double quotes
            txt = "\"" * replace(txt[2:end-1], "\\'" => "'", "\"" => "\\\"") * "\""
        end
        push!(out, (kind, txt))
        pos += ncodeunits(m.match)
    end
    return out
end

# R's deparse() of a numeric constant: 15 significant digits, fixed notation unless scientific is shorter ("1e3" -> "1000", "1e5" -> "1e+05")
function _tr_deparse_number(t::AbstractString)
    v = parse(Float64, t)
    isfinite(v) || return t
    v == 0 && return "0"
    for d in 1:15
        s = Base.Ryu.writeexp(v, d - 1)
        parse(Float64, s) == round(v; sigdigits=15) && return _tr_rfmt(v, d)
    end
    return _tr_rfmt(v, 15)
end
function _tr_rfmt(v::Float64, d::Int)
    e = floor(Int, log10(abs(v)))
    mant = Base.Ryu.writeexp(v, d - 1)
    mant = replace(mant, r"e[+-]?\d+$" => "")
    sci = mant * "e" * (e < 0 ? "-" : "+") * lpad(string(abs(e)), 2, '0')
    nd = max(0, d - 1 - e)
    fixed = nd == 0 ? string(Int128(round(v))) : rstrip(rstrip(Base.Ryu.writefixed(v, nd), '0'), '.')
    return length(fixed) <= length(sci) ? fixed : sci
end

const _TR_SPACED = ("+", "-", "*", "=", "==", "!=", "<", ">", "<=", ">=", "&", "&&", "|", "||", "~")

function _tr_deparse_tokens(toks)
    io = IOBuffer()
    prev = nothing
    for (kind, t) in toks
        unary = t in ("+", "-") && kind === :op && (prev === nothing || (prev[1] === :op && !(prev[2] in (")", "]"))))
        if kind === :op && t == "%%"                       # R deparses `x %% 2` as `x%%2`
            print(io, t)
        elseif kind === :op && ((t in _TR_SPACED && !unary) || startswith(t, "%"))
            print(io, " ", t, " ")
        elseif kind === :num
            print(io, _tr_deparse_number(t))
        elseif kind === :op && t == ","
            print(io, ", ")
        else
            print(io, t)
        end
        prev = (kind, t)
    end
    return String(strip(String(take!(io))))
end

# R's parse() stops on unbalanced brackets and on an expression that ends in an operator
function _tr_chkparse(toks)
    depth = 0
    for (_, t) in toks
        t in ("(", "[") && (depth += 1)
        t in (")", "]") && (depth -= 1)
        depth < 0 && throw(ArgumentError("unexpected ')'"))
    end
    depth == 0 || throw(ArgumentError("unexpected end of input"))
    isempty(toks) || (toks[end][1] === :op && !(toks[end][2] in (")", "]"))) && throw(ArgumentError("unexpected end of input"))
    return nothing
end

function _tr_split_tilde(s)
    toks = _tr_tokens(s)
    depth = 0
    for (i, (k, t)) in enumerate(toks)
        if t in ("(", "[")
            depth += 1
        elseif t in (")", "]")
            depth -= 1
        elseif t == "~" && depth == 0
            return (i == 1 ? nothing : toks[1:i-1]), toks[i+1:end]
        end
    end
    throw(ArgumentError("A formula must contain '~'."))
end

function _tr_subst_dot(toks, repl; paren::Bool=true)
    out = Tuple{Symbol,String}[]
    for (k, t) in toks
        if k === :name && t == "."
            paren && push!(out, (:op, "("))
            append!(out, repl)
            paren && push!(out, (:op, ")"))
        else
            push!(out, (k, t))
        end
    end
    return out
end

# recursive-descent parser into R's term structure (TermCode, model.c): terms are sets of variables
mutable struct _TrParser
    toks::Vector{Tuple{Symbol,String}}
    i::Int
    vars::Vector{String}
    intercept::Bool
end

_trp_peek(p) = p.i <= length(p.toks) ? p.toks[p.i] : (:none, "")
_trp_take!(p) = (p.i += 1; p.toks[p.i-1])

function _trp_add(a, b)
    out = copy(a)
    for t in b
        t in out || push!(out, t)
    end
    return out
end

function _trp_cross(a, b)
    out = Set{String}[]
    for s in a, t in b
        u = union(s, t)
        u in out || push!(out, u)
    end
    return out
end

function _trp_intercept!(p)
    k, t = _trp_peek(p)
    if k === :num && t in ("0", "1")
        nxt = p.i + 1 <= length(p.toks) ? p.toks[p.i+1][2] : ""
        if nxt in ("", "+", "-", ")")
            _trp_take!(p)
            return parse(Int, t)
        end
    end
    return nothing
end

function _trp_sum!(p)
    terms = Set{String}[]
    sign = "+"
    _trp_peek(p)[2] in ("+", "-") && (sign = _trp_take!(p)[2])
    while true
        inter = _trp_intercept!(p)
        if inter !== nothing
            p.intercept = sign == "+" ? inter == 1 : inter == 0
        else
            t = _trp_prod!(p)
            terms = sign == "+" ? _trp_add(terms, t) : [u for u in terms if !(u in t)]
        end
        if _trp_peek(p)[2] in ("+", "-")
            sign = _trp_take!(p)[2]
        else
            return terms
        end
    end
end

function _trp_prod!(p)
    left = _trp_inter!(p)
    while _trp_peek(p)[2] in ("*", "/")
        op = _trp_take!(p)[2]
        right = _trp_inter!(p)
        if op == "*"
            left = _trp_add(_trp_add(left, right), _trp_cross(left, right))
        else
            allv = isempty(left) ? Set{String}[] : [union(left...)]
            left = _trp_add(left, _trp_cross(allv, right))
        end
    end
    return left
end

function _trp_inter!(p)
    left = _trp_power!(p)
    while _trp_peek(p)[2] in (":", "%in%")
        _trp_take!(p)
        left = _trp_cross(left, _trp_power!(p))
    end
    return left
end

function _trp_power!(p)
    base = _trp_primary!(p)
    if _trp_peek(p)[2] == "^"
        _trp_take!(p)
        k, n = _trp_take!(p)
        k === :num || throw(ArgumentError("Invalid power in formula."))
        out = base
        for _ in 1:(floor(Int, parse(Float64, n)) - 1)
            out = _trp_add(_trp_add(out, base), _trp_cross(out, base))
        end
        return out
    end
    return base
end

# does the parenthesis at p.i hold an operator that is not a formula operator (`|`, `&`, comparisons) at its top level?
function _trp_opaque_paren(p)
    depth = 0
    for j in p.i:length(p.toks)
        t = p.toks[j][2]
        if t in ("(", "[")
            depth += 1
        elseif t in (")", "]")
            depth -= 1
            depth == 0 && return false
        elseif depth == 1 && p.toks[j][1] === :op && t in ("|", "||", "&", "&&", "==", "!=", "<", ">", "<=", ">=", "%%")
            return true
        end
    end
    return false
end

function _trp_primary!(p)
    k, t = _trp_peek(p)
    if t == "(" && _trp_opaque_paren(p)                   # `(a | g)`: R keeps it as one variable
        start = p.i
        depth = 0
        while true
            _, u = _trp_take!(p)
            u == "(" && (depth += 1)
            u == ")" && (depth -= 1)
            depth == 0 && break
        end
        label = _tr_deparse_tokens(p.toks[start:p.i-1])
        label in p.vars || push!(p.vars, label)
        return [Set([label])]
    end
    if t == "("
        _trp_take!(p)
        save = p.intercept
        terms = _trp_sum!(p)
        p.intercept = p.intercept ? save : false
        _trp_take!(p)[2] == ")" || throw(ArgumentError("Unbalanced parentheses in formula."))
        return terms
    end
    if k in (:name, :num, :str)
        start = p.i
        _trp_take!(p)
        if _trp_peek(p)[2] in ("(", "[")                    # a call such as I(x^2) or poly(x, 2)
            close = _trp_peek(p)[2] == "(" ? ")" : "]"
            depth = 0
            while true
                _, u = _trp_take!(p)
                if u in ("(", "[")
                    depth += 1
                elseif u in (")", "]")
                    depth -= 1
                    depth == 0 && u == close && break
                end
            end
        end
        label = _tr_deparse_tokens(p.toks[start:p.i-1])
        label in p.vars || push!(p.vars, label)
        return [Set([label])]
    end
    throw(ArgumentError("Invalid formula term '$t'."))
end

"""
    update_formula(old, new)

R: `update.formula(old, new)`, returned as R deparses the simplified formula (e.g. `"~x1 + x2 - 1"`).
"""
function update_formula(old::AbstractString, new::AbstractString)
    old_lhs, old_rhs = _tr_split_tilde(old)
    new_lhs, new_rhs = _tr_split_tilde(new)
    rhs = _tr_subst_dot(new_rhs, old_rhs)
    lhs = new_lhs === nothing ? old_lhs : (old_lhs === nothing ? new_lhs : _tr_subst_dot(new_lhs, old_lhs; paren=false))
    vars = String[]
    lhs_txt = nothing
    if lhs !== nothing
        lhs_txt = _tr_deparse_tokens(lhs)
        push!(vars, lhs_txt)
    end
    p = _TrParser(rhs, 1, vars, true)
    terms = _trp_sum!(p)
    p.i == length(p.toks) + 1 || throw(ArgumentError("Cannot parse formula."))
    terms = terms[sortperm(length.(terms); alg=MergeSort)]   # R: ordered by degree, stable
    order = Dict(v => i for (i, v) in enumerate(p.vars))
    labels = [join(sort(collect(t); by=v -> order[v]), ":") for t in terms]
    rhs_txt = isempty(labels) ? "1" : join(labels, " + ")
    p.intercept || (rhs_txt *= " - 1")
    return lhs_txt === nothing ? "~" * rhs_txt : "$lhs_txt ~ $rhs_txt"
end

"""
    deparse_formula(f)

R's `deparse()` of a formula given as text (spacing only, no simplification): `"~ x1*g"` -> `"~x1 * g"`.
"""
function deparse_formula(f::AbstractString)
    lhs, rhs = _tr_split_tilde(f)
    _tr_chkparse(rhs)
    lhs === nothing || _tr_chkparse(lhs)
    lhs === nothing ? "~" * _tr_deparse_tokens(rhs) : "$(_tr_deparse_tokens(lhs)) ~ $(_tr_deparse_tokens(rhs))"
end

# ---------------------------------------------------------------- update.rma

# calls of rma.mh / rma.peto fits (their beta is a number, so they are keyed by vb), read through rcall()
const _MHPETO_CALLS = _IdWeakStore{RmaCall}()
function _record_mhpeto_call!(res, fn, kw)
    _MHPETO_CALLS[res.vb] = _tr_order_args!(RmaCall(fn, 0, Pair{Symbol,Any}[k => v for (k, v) in pairs(kw) if v !== nothing]))
    return res
end

function _tr_getcall(x)
    c = rcall(x)
    c !== nothing && return _rcall_copy(c)
    return nothing
end

"""
    update_rma(x, formula_=nothing; evaluate=true, kwargs...)

R: `update(object, formula., ..., evaluate = TRUE)`. `formula_` updates the 'yi' formula (when the model was fitted
with one) or the 'mods' formula of rma.uni / rma.ls / rma.mv fits; it is ignored for rma.mh / rma.peto, as in R.
Keyword arguments replace or add arguments of the call. The fit must come from [`fit_call`](@ref). With
`evaluate=false` the updated [`RmaCall`](@ref) is returned.
"""
function update_rma(x, formula_=nothing; evaluate::Bool=true, kwargs...)
    cls = _rmou_rclass(x)
    _tr_chkclass(cls, "object"; must="rma", notav=("robust.rma",))
    c = _tr_getcall(x)
    c === nothing && throw(ArgumentError("Need an object with call component."))
    if formula_ !== nothing
        if "rma.uni" in cls || "rma.mv" in cls
            yi = c[:yi]
            if _tr_isformula(yi)
                c[:yi] = update_formula(yi, formula_)
            else
                mods = c[:mods]
                if mods === nothing
                    c[:mods] = update_formula("~1", formula_)
                elseif !_tr_isformula(mods)
                    throw(ArgumentError("The 'mods' argument in 'object' must be a formula for updating to work."))
                else
                    c[:mods] = update_formula(mods, formula_)
                end
            end
        end
        if "rma.glmm" in cls
            mods = c[:mods]
            # R: update.formula(object$call$mods, formula.) is called without a check; with no 'mods' in the call stats' C code stops
            # with "formula expected" (metafor handles a missing mods formula for rma.uni / rma.mv only)
            mods === nothing && throw(ArgumentError("formula expected"))
            _tr_isformula(mods) || throw(ArgumentError("'old' must be a formula"))
            c[:mods] = update_formula(mods, formula_)
        end
    end
    for (k, v) in kwargs
        c[k] = v
    end
    evaluate || return c
    res = c()
    _TR_CALLS[res] = c
    return res
end

# ---------------------------------------------------------------- simulate.rma

const _TR_BIG = 134217728.0

"""
    rnorm_r(n)

R: `rnorm(n)` with `normal.kind = "Inversion"` on the Mersenne-Twister stream of `RRngCore`.
"""
function rnorm_r(n::Integer)
    n < 0 && throw(ArgumentError("invalid arguments"))       # R: rnorm(-1)
    out = Vector{Float64}(undef, n)
    for i in 1:n
        u = RRngCore.unif_rand()
        u = floor(_TR_BIG * u) + RRngCore.unif_rand()
        out[i] = quantile(Normal(), u / _TR_BIG)
    end
    return out
end

# R: metafor:::.mvrnorm()
function _tr_mvrnorm(n::Integer, mu::AbstractVector, Sigma::AbstractMatrix)
    p = size(Sigma, 1)
    e = eigen(Symmetric(Matrix{Float64}(Sigma)))
    evals, evec = reverse(e.values), e.vectors[:, end:-1:1]             # R: decreasing eigenvalues
    Z = permutedims(reshape(rnorm_r(p * n), p, n))                      # matrix(rnorm(p*n), nrow = n, byrow = TRUE)
    Y = Z * permutedims(evec * (permutedims(evec) .* sqrt.(max.(evals, 0))))
    return Y .+ permutedims(mu)
end

_tr_applyolim(x, olim) = clamp.(x, olim[1], olim[2])

"""
    simulate_rma(x; nsim=1, seed=nothing, olim=nothing, na_action="na.omit", withvb=false)

R: `simulate(object, nsim = 1, seed = NULL, olim, ...)` for rma.uni / rma.ls / rma.mv fits. Returns a NamedTuple
`(values, rownames, colnames, seed)`; `values` is the k x nsim matrix (`NaN` rows for missing studies under
"na.exclude"/"na.pass"). With `seed` the generator state is restored afterwards, as in R.
"""
function simulate_rma(x; nsim=1, seed=nothing, olim=nothing, na_action="na.omit", withvb=false, kwargs...)
    cls = _rmou_rclass(x)
    _tr_chkclass(cls, "object"; must="rma", notav=("rma.gen", "rma.glmm", "rma.mh", "rma.peto", "rma.uni.selmodel"))
    _tr_field(x, :X, nothing) === nothing &&
        throw(ArgumentError("Information needed to simulate values is not available in the model object."))
    _tr_chkna(na_action)
    S = RRngCore.S
    S.seeded || RRngCore.runif(1)                       # R: runif(1) if .Random.seed does not exist yet
    saved = nothing
    if seed === nothing
        rngstate = (mt = copy(S.mt), mti = S.mti)
    else
        saved = (copy(S.mt), S.mti, S.seeded)
        RRngCore.set_seed(seed)
        rngstate = seed
    end
    local val
    try
        nsim = round(nsim)                            # Julia's round: half to even, as R
        nsim <= 0 && throw(ArgumentError("Argument 'nsim' must be >= 1."))
        nsim = Int(nsim)
        X = Matrix{Float64}(x.X)
        pred = X * vec(x.beta)
        vcovpred = withvb === true ? (V = X * x.vb * X'; (V + V') / 2) : zeros(size(X, 1), size(X, 1))
        val = permutedims(_tr_mvrnorm(nsim, pred, vcovpred + x.M))
        if olim !== nothing
            length(olim) == 2 || throw(ArgumentError("Argument 'olim' must be of length 2."))
            val = _tr_applyolim(val, sort(float.(collect(olim))))
        end
    finally
        if saved !== nothing
            S.mt .= saved[1]; S.mti = saved[2]; S.seeded = saved[3]
        end
    end
    not_na = Vector{Bool}(x.not_na)
    res = fill(NaN, x.k_f, nsim)
    res[not_na, :] = val
    rows = string.(_slabs(x))
    if na_action == "na.omit"
        res = res[not_na, :]
        rows = rows[not_na]
    end
    return (values = res, rownames = rows, colnames = ["sim_$j" for j in 1:nsim], seed = rngstate)
end

# ---------------------------------------------------------------- the R generics
# R users call formula(), model.matrix(), update(), simulate() and plot() on a fit; these route to the functions above
# (rma.glmm fits keep their own methods in glmm_methods.jl). `plot()` dispatches on the class as R's plot() does.

"""
    formula(x; type="mods"), model_matrix(x; asdf=false), update(x, formula_; kwargs...), simulate(x; nsim=1, seed)

R's `formula()`, `model.matrix()`, `update()` and `simulate()` generics for metafor fits (see [`formula_rma`](@ref),
[`model_matrix_rma`](@ref), [`update_rma`](@ref), [`simulate_rma`](@ref)).
"""
function formula(x::Rma; type="mods")
    f = formula_rma(x; type=type)
    return f === nothing ? nothing : deparse_formula(f)    # R returns the formula deparsed: "~xm + zm"
end
model_matrix(x::Rma; kwargs...) = model_matrix_rma(x; kwargs...)
update(x::Rma, formula_=nothing; kwargs...) = update_rma(x, formula_; kwargs...)
simulate(x::Rma; kwargs...) = simulate_rma(x; kwargs...)

"""
    plot(x; ...)

R's `plot()` generic for model fits: `plot_rma` for rma.uni / rma.mh / rma.peto fits, `plot_rma_mv` for rma.mv,
`plot_selmodel` for selection models (rma.glmm and rma.ls fits have no plot method in R).
"""
plot(x::Union{RmaUni,RmaMh,RmaPeto}, args...; kwargs...) = plot_rma(x, args...; kwargs...)
plot(x::RmaMv, args...; kwargs...) = plot_rma_mv(x, args...; kwargs...)
plot(x::RmaUniSelmodel, args...; kwargs...) = plot_selmodel(x, args...; kwargs...)
