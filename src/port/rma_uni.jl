# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S2: rma_uni() (= rma()), the univariate / meta-regression / location-scale model.
# Translated from metafor R/rma.uni.r (5.3-4), Copyright (C) Wolfgang Viechtbauer.
# NA is carried as NaN in vectors/matrices; scalar summary statistics use `missing` for NA.

using Logging: with_logger, NullLogger, @logmsg
import Logging
using Statistics: var, std
using Distributions: Normal, logpdf

"""
    Rma

Abstract supertype of all fitted meta-analysis models in Metafor.jl (`RmaUni`, `RmaLs`, `RmaMh`,
`RmaPeto`, `RmaMv`, `RmaGlmm`). Use it to write methods that accept any fitted model, for example
`f(x::Rma)`. Adapted from the R class `rma` and its subclasses (see the R help page `rma.uni`).

# Example
```julia
using Metafor
yi = [0.1, 0.4, -0.2, 0.3, 0.5]     # made-up effect sizes
vi = [0.04, 0.05, 0.03, 0.06, 0.04]
res = rma_uni(yi, vi)
res isa Rma    # true
```
"""
abstract type Rma end

"""
    RmaUni

Result of [`rma_uni`](@ref) for models without a scale part. Field names follow R's `rma.uni`
object (`.` replaced by `_`): `beta`, `se`, `zval`, `pval`, `ci_lb`, `ci_ub`, `vb`, `tau2`,
`se_tau2`, `QE`, `QEp`, `I2`, `H2`, `R2` (`nothing` for intercept-only models), `QM`, `QMp`,
`QMdf`, `dfs`, `test`, `method`, `k`, `p`, `fit_stats` (`(ML=..., REML=...)`, each
`[ll, dev, AIC, BIC, AICc]`). NA in vector fields is `NaN`; scalar statistics use `missing`.
"""
struct RmaUni <: Rma
    beta::Vector{Float64}
    se::Vector{Float64}
    zval::Vector{Float64}
    pval::Vector{Float64}
    ci_lb::Vector{Float64}
    ci_ub::Vector{Float64}
    vb::Matrix{Float64}
    tau2::Union{Float64,Vector{Float64}}
    se_tau2::Union{Missing,Float64}
    tau2_fix::Bool
    I2::Union{Missing,Float64,Vector{Float64}}
    H2::Union{Missing,Float64,Vector{Float64}}
    R2::Union{Nothing,Missing,Float64}
    vt::Union{Missing,Float64}
    QE::Union{Missing,Float64}
    QEp::Union{Missing,Float64}
    QM::Union{Missing,Float64}
    QMdf::Tuple{Int,Union{Missing,Int}}
    QMp::Union{Missing,Float64}
    k::Int
    k_f::Int
    k_all::Int
    p::Int
    parms::Int
    int_only::Bool
    int_incl::Bool
    intercept::Bool
    allvipos::Bool
    coef_na::Vector{Bool}
    yi::Vector{Float64}
    vi::Vector{Float64}
    X::Matrix{Float64}
    weights::Union{Nothing,Vector{Float64}}
    yi_f::Vector{Float64}
    vi_f::Vector{Float64}
    X_f::Matrix{Float64}
    weights_f::Union{Nothing,Vector{Float64}}
    tau2_f::Union{Float64,Vector{Float64}}
    M::Matrix{Float64}
    not_na::Vector{Bool}
    ids::Vector{Int}
    slab::Union{Vector{String},Vector{Int}}   # R: the integer ids when no slab was given (or an integer slab), else the labels
    measure::String
    method::String
    model::String
    weighted::Bool
    test::String
    dfs::Union{Missing,Int}
    s2w::Float64
    btt::Vector{Int}
    m::Int
    level::Float64
    control::Dict{Symbol,Any}
    user_control::Dict{Symbol,Any}
    fit_stats::NamedTuple{(:ML, :REML),Tuple{Vector{Float64},Vector{Float64}}}
    coefnames::Vector{String}
    slab_null::Bool
    # not an R element: the trimfill() or robust() result this fit stands for (its class goes on top of "rma.uni"), or nothing;
    # see uni_classes.jl
    rx::Any
end

# R fields that are aliases of stored ones: k.eff = k, p.eff = p, ddf = dfs
function Base.getproperty(x::RmaUni, s::Symbol)
    s === :k_eff && return getfield(x, :k)
    s === :p_eff && return getfield(x, :p)
    # robust(clubSandwich = TRUE): degrees of freedom that are not whole numbers, one per coefficient (uni_classes.jl)
    (s === :ddf || s === :dfs || s === :QMdf) && getfield(x, :rx) !== nothing && return _rx_df(x, s)
    s === :ddf && return getfield(x, :dfs)
    # R: x$control is the list the user passed (list() when there was none); the full control list the fit used stays in
    # the field, and `_fullcontrol(x)` reads it
    s === :control && return getfield(x, :user_control)
    return getfield(x, s)
end
# the study labels as text (the port's own use); `x.slab` is R's value
_slabs(x::RmaUni) = (v = getfield(x, :slab); v isa Vector{String} ? v : String[string(i) for i in v])
_slabs(x::NamedTuple) = x.slab
function _slabs(x)
    v = x.slab
    return (v isa AbstractVector{<:Integer} && hasproperty(x, :slab_null)) ? String[string(i) for i in v] : v
end
# the control list a fit used (user entries over the defaults), for refits
_fullcontrol(x::RmaUni) = getfield(x, :control)
_fullcontrol(x) = x.control
Base.propertynames(x::RmaUni, private::Bool=false) = (fieldnames(RmaUni)[1:end-1]..., :k_eff, :p_eff, :ddf)   # without rx

"""
    RmaLs

Result of [`rma_uni`](@ref) with a `scale=` argument (location-scale model). Holds all fields of
[`RmaUni`](@ref) (forwarded) plus `alpha`, `va`, `se_alpha`, `zval_alpha`, `pval_alpha`,
`ci_lb_alpha`, `ci_ub_alpha`, `QS`, `QSdf`, `QSp`, `q`, `Z`, `link`, `alphanames`, `H`.
`tau2`, `I2`, `H2` are vectors (one value per study).
"""
struct RmaLs <: Rma
    uni::RmaUni
    alpha::Vector{Float64}
    va::Matrix{Float64}
    se_alpha::Vector{Float64}
    zval_alpha::Vector{Float64}
    pval_alpha::Vector{Float64}
    ci_lb_alpha::Vector{Float64}
    ci_ub_alpha::Vector{Float64}
    QS::Union{Missing,Float64}
    QSdf::Tuple{Int,Union{Missing,Int}}
    QSp::Union{Missing,Float64}
    q::Int
    att::Vector{Int}
    m_alpha::Int
    ddf_alpha::Union{Missing,Int}
    Z::Matrix{Float64}
    Z_f::Matrix{Float64}
    Z_int_incl::Bool
    link::String
    alphanames::Vector{String}
    H::Matrix{Float64}
    alpha_fix::Vector{Bool}      # which alpha were fixed by the user (R: x$alpha.fix)
    optbeta::Bool                # R: x$optbeta (beta estimated together with alpha)
    randhet::Bool                # R: x$randhet (random residual heteroscedasticity, omega^2)
    omega2::Float64              # R: x$omega2 (NaN unless randhet)
    se_omega2::Float64
    ci_lb_omega2::Float64
    ci_ub_omega2::Float64
    beta_fix::Vector{Bool}       # R: x$beta.fix (optbeta only; empty otherwise)
    vcovmat::Matrix{Float64}     # R: x$vcovmat (optbeta only; empty otherwise)
end

function Base.getproperty(x::RmaLs, s::Symbol)
    s in fieldnames(RmaLs) ? getfield(x, s) : getproperty(getfield(x, :uni), s)
end
Base.propertynames(x::RmaLs, private::Bool=false) = (fieldnames(RmaLs)..., propertynames(getfield(x, :uni), private)...)
_fullcontrol(x::RmaLs) = _fullcontrol(getfield(x, :uni))

function Base.show(io::IO, x::RmaUni)
    print(io, "RmaUni(method=", x.method, ", k=", x.k, ", p=", x.p, ", tau2=", x.tau2 isa Number ? round(x.tau2; digits=4) : "vector",
          ", beta=", round.(x.beta; digits=4), ")")
end
Base.show(io::IO, x::RmaLs) = print(io, "RmaLs(method=", x.method, ", k=", x.k, ", beta=", round.(x.beta; digits=4),
                                   ", alpha=", round.(x.alpha; digits=4), ")")

_na(x::Real) = isnan(x) ? missing : float(x)
_na(x::Missing) = missing

const _METHODS = ("FE", "EE", "CE", "HS", "HSk", "HE", "CO", "VC", "DL", "DLIT", "GENQ", "GENQM", "SJ", "SJIT", "PM", "MP", "PMM", "ML", "REML", "EB")
_isFE(m) = m in ("FE", "EE", "CE")

# ---------------------------------------------------------------- model matrices (mods / scale)

# numeric column with `missing` -> NaN
_numcol(v) = Float64[ismissing(x) ? NaN : float(x) for x in v]

# ---- R formula engine (right-hand side only): + - * : ^ ( ) I() log() exp() sqrt() abs() poly() factor() as.factor()
const _FTok = Union{Float64,String,Tuple}

function _f_tokenize(s::AbstractString)
    toks = Any[]
    i = 1; n = lastindex(s)
    while i <= n
        c = s[i]
        if isspace(c)
            i = nextind(s, i)
        elseif c == '0' && i < n && s[nextind(s, i)] in "xX" && (m = match(r"^0[xX](?:[0-9a-fA-F]+\.?[0-9a-fA-F]*|\.[0-9a-fA-F]+)(?:[pP][+-]?\d+)?L?", SubString(s, i))) !== nothing
            # R: a hexadecimal constant, 0x2 or 0x1p3; a trailing L marks an integer
            txt = rstrip(m.match, 'L'); occursin(r"[pP]", txt) || (txt *= "p0")
            push!(toks, parse(Float64, txt)); i += length(m.match)
        elseif isdigit(c) || (c == '.' && i < n && isdigit(s[nextind(s, i)]))
            m = match(r"^(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?L?", SubString(s, i))      # R: 2L is the integer 2
            push!(toks, parse(Float64, rstrip(m.match, 'L'))); i += length(m.match)
        elseif isletter(c) || c == '.' || c == '_'
            j = i
            while j <= n && (isletter(s[j]) || isdigit(s[j]) || s[j] in "._")
                j = nextind(s, j)
            end
            push!(toks, String(s[i:prevind(s, j)])); i = j
        elseif c == '<' && i < n && s[nextind(s, i)] == '-'
            throw(NotImplementedInPort("The assignment '<-' in a formula is not supported."))        # R reads x<-2 as an assignment
        elseif c in "<>=!" && i < n && s[nextind(s, i)] == '=' && c != '='
            push!(toks, string(c, '=')); i += 2
        elseif c == '=' && i < n && s[nextind(s, i)] == '='
            push!(toks, "=="); i += 2
        elseif c in "<>!"
            push!(toks, string(c)); i = nextind(s, i)
        elseif c == '%'                              # R: %in% (nesting); any other %op% is a function of the user's
            startswith(SubString(s, i), "%in%") || throw(NotImplementedInPort("Formula character '%' is not supported."))
            push!(toks, "%in%"); i += 4
        elseif c in "+-*/^:(),=~"
            push!(toks, string(c)); i = nextind(s, i)
        elseif c == '"' || c == '\''                 # a string constant, e.g. in factor(x, levels = c("b", "a"))
            j = nextind(s, i); buf = IOBuffer()
            while j <= n && s[j] != c
                s[j] == '\\' && throw(NotImplementedInPort("An escape sequence in a string constant of a formula is not supported."))
                print(buf, s[j]); j = nextind(s, j)
            end
            j <= n || throw(ArgumentError("Invalid formula: unterminated string constant."))
            push!(toks, (:str, String(take!(buf)))); i = nextind(s, j)
        else
            throw(NotImplementedInPort("Formula character '$c' is not supported."))
        end
    end
    return toks
end

# R: binary operators from the loosest: comparisons (1), + - (2), * / (3), %in% (4), : (5), ^ (6); a sign binds tighter than `:`
const _F_CMP = ("<", ">", "<=", ">=", "==", "!=")
const _F_PREC = Dict("<" => 1, ">" => 1, "<=" => 1, ">=" => 1, "==" => 1, "!=" => 1, "+" => 2, "-" => 2, "*" => 3, "/" => 3, "%in%" => 4, ":" => 5, "^" => 6)

mutable struct _FParser
    t::Vector{Any}
    i::Int
end
_fpeek(p::_FParser) = p.i <= length(p.t) ? p.t[p.i] : nothing

function _f_atom(p::_FParser)
    t = _fpeek(p); p.i += 1
    if t isa Float64 || (t isa Tuple && t[1] === :str)
        return t
    elseif t == "("
        e = _f_expr(p, 0)
        _fpeek(p) == ")" || throw(ArgumentError("Invalid formula: missing ')'."))
        p.i += 1
        return (:paren, e)
    elseif t == "!"                                        # R: `!` is looser than every other operator here, !x > 2 is !(x > 2)
        return (:un, t, _f_expr(p, 0))
    elseif t == "-" || t == "+"
        return (:un, t, _f_expr(p, 5))                  # R: ^ binds more tightly than a unary sign, -z^2 is -(z^2)
    elseif t isa String && !(t in ("+", "-", "*", "/", "^", ":", "%in%", ")", ",", "=", "~", "<", ">", "<=", ">=", "==", "!="))
        if _fpeek(p) == "("
            p.i += 1
            args = Any[]
            if _fpeek(p) != ")"
                while true
                    a = _f_expr(p, 0)
                    if _fpeek(p) == "="           # named argument, e.g. raw = TRUE
                        p.i += 1
                        v = _f_expr(p, 0)
                        a = (:named, a, v)
                    end
                    push!(args, a)
                    _fpeek(p) == "," ? (p.i += 1) : break
                end
            end
            _fpeek(p) == ")" || throw(ArgumentError("Invalid formula: missing ')'."))
            p.i += 1
            return (:call, t, args)
        end
        return t
    end
    throw(ArgumentError("Invalid formula."))
end

function _f_expr(p::_FParser, minprec::Int)
    lhs = _f_atom(p)
    while true
        op = _fpeek(p)
        (op isa String && haskey(_F_PREC, op)) || break
        pr = _F_PREC[op]
        pr > minprec || break
        # R: the comparisons do not chain, x < 2 < 3 is a syntax error
        op in _F_CMP && lhs isa Tuple && lhs[1] === :bin && lhs[2] in _F_CMP && throw(ArgumentError("Invalid formula."))
        p.i += 1
        rhs = _f_expr(p, op == "^" ? pr - 1 : pr)      # ^ is right-associative
        lhs = (:bin, op, lhs, rhs)
    end
    return lhs
end

# R-style deparse of the parse tree
function _f_deparse(n)
    if n isa Float64
        return _hrnum(n)                                # R: 15 significant digits, 100000 is written 1e+05
    elseif n isa String
        return n
    elseif n[1] === :str
        return "\"" * n[2] * "\""
    elseif n[1] === :paren
        return "(" * _f_deparse(n[2]) * ")"
    elseif n[1] === :un
        return n[2] * _f_deparse(n[3])
    elseif n[1] === :named
        return _f_deparse(n[2]) * " = " * _f_deparse(n[3])
    elseif n[1] === :call
        return n[2] * "(" * join((_f_deparse(a) for a in n[3]), ", ") * ")"
    else
        op = n[2]
        sp = op in ("+", "-", "*", "%in%", "<", ">", "<=", ">=", "==", "!=") ? " " : ""
        return _f_deparse(n[3]) * sp * op * sp * _f_deparse(n[4])
    end
end

# formula tree -> (terms (each a Vector of atom nodes), intercept flag or nothing)
# a number that stands as a term: R takes 0 and 1 (the intercept) and stops for any other
_f_const01(v) = v == 0 || v == 1 ? v == 1 : throw(ArgumentError("invalid model formula: the number $(_f_deparse(v)) cannot be a term (only 0 and 1 can)."))
_f_unparen(n) = n isa Tuple && n[1] === :paren ? _f_unparen(n[2]) : n
function _f_terms(n)
    if n isa Float64
        return Vector{Any}[], _f_const01(n)
    elseif n isa Tuple && n[1] === :paren
        return _f_terms(n[2])
    elseif n isa Tuple && n[1] === :un                 # R: `~ -1 + x` removes the intercept, `~ -x` removes a term
        n[2] == "+" && return _f_terms(n[3])
        n[2] == "!" && return Vector{Any}[Any[n]], nothing        # a variable of its own, which _f_var refuses
        # R: a minus deletes whatever follows from nothing (it has no terms, `--x` has none either), the operand is still
        # checked (`-(g)^x` stops), and the intercept marker of the operand flips: `-1` no intercept, `-(-1)` and `-0` one
        _, iu = _f_terms(n[3])
        return Vector{Any}[], (iu === nothing ? nothing : !iu)
    elseif n isa Tuple && n[1] === :bin && n[2] == "+"
        tl, il = _f_terms(n[3]); tr, ir = _f_terms(n[4])
        return _f_uniq(vcat(tl, tr)), (ir !== nothing ? ir : il)
    elseif n isa Tuple && n[1] === :bin && n[2] == "-"
        tl, il = _f_terms(n[3])
        if _f_unparen(n[4]) isa Float64                # `- 1`, `- (1)` remove the intercept, `- 0` puts it back
            return tl, !_f_const01(_f_unparen(n[4]))
        end
        tr, ir = _f_terms(n[4])
        keys_r = Set(_f_tkey.(tr))
        return [t for t in tl if !(_f_tkey(t) in keys_r)], (ir !== nothing ? !ir : il)      # R: the marker of the right operand flips, `- (z + 1)` removes the intercept, `- (z - 1)` puts it back
    # R: an intercept removed or put back inside an operand (`~ z*(x - 1)`, `~ (z - 1)/x`) holds for the whole formula
    elseif n isa Tuple && n[1] === :bin && n[2] == "*"
        tl, il = _f_terms(n[3]); tr, ir = _f_terms(n[4])
        isempty(tl) && return tl, (ir !== nothing ? ir : il)        # R: with no term on the left `*` gives no term at all, `(z - z)*x`, `(0:x)*z`
        return _f_uniq(vcat(tl, tr, [_f_merge(a, b) for a in tl for b in tr])), (ir !== nothing ? ir : il)
    elseif n isa Tuple && n[1] === :bin && n[2] == ":"
        tl, il = _f_terms(n[3]); tr, ir = _f_terms(n[4])
        return _f_uniq([_f_merge(a, b) for a in tl for b in tr]), (ir !== nothing ? ir : il)
    elseif n isa Tuple && n[1] === :bin && n[2] == "%in%"
        # R (InTerms): every term on the left is joined with all the variables of the right together, `x %in% (a + b)` is x:a:b
        tl, il = _f_terms(n[3]); tr, ir = _f_terms(n[4])
        allr = Any[]
        for t in tr; allr = _f_merge(allr, t); end
        return _f_uniq([_f_merge(a, allr) for a in tl]), (ir !== nothing ? ir : il)
    elseif n isa Tuple && n[1] === :bin && n[2] == "/"
        # nesting: a/b = a + a:b, where the second term crosses every variable of `a` with each term of `b`
        tl, il = _f_terms(n[3]); tr, ir = _f_terms(n[4])
        isempty(tl) && return tl, (ir !== nothing ? ir : il)        # R: the same for `/`
        allv = Any[]
        for t in tl; allv = _f_merge(allv, t); end
        return _f_uniq(vcat(tl, [_f_merge(allv, b) for b in tr])), (ir !== nothing ? ir : il)
    elseif n isa Tuple && n[1] === :bin && n[2] == "^"
        # R: the power of terms must be a number of at least 2 (cut to a whole number): `x^2` is x, `(x + z)^2` is x*z, `x^1` stops
        (n[4] isa Float64 && n[4] >= 2) || throw(ErrorException("invalid power in formula"))
        tl, il = _f_terms(n[3]); out = tl
        for _ in 2:Int(trunc(min(n[4], 1e6)))
            new = _f_uniq(vcat(out, [_f_merge(a, b) for a in out for b in tl]))
            length(new) == length(out) && break
            out = new
        end
        return out, il
    else
        return Vector{Any}[Any[n]], nothing
    end
end
# the atoms of a formula tree in order of first appearance, removed terms included (R's variable list)
function _f_atoms!(out, n)
    if n isa Float64
        return out
    elseif n isa Tuple && n[1] === :paren
        _f_atoms!(out, n[2])
    elseif n isa Tuple && n[1] === :un
        _f_atoms!(out, n[3])
    elseif n isa Tuple && n[1] === :bin && n[2] == "^" && n[4] isa Float64
        _f_atoms!(out, n[3])
    elseif n isa Tuple && n[1] === :bin
        _f_atoms!(out, n[3]); _f_atoms!(out, n[4])
    else
        d = _f_deparse(n); d in out || push!(out, d)
    end
    return out
end
# the same atoms as parse-tree nodes
function _f_atomnodes!(out, n)
    if n isa Float64
        return out
    elseif n isa Tuple && (n[1] === :paren || n[1] === :un)
        _f_atomnodes!(out, n[n[1] === :paren ? 2 : 3])
    elseif n isa Tuple && n[1] === :bin && n[2] == "^" && n[4] isa Float64
        _f_atomnodes!(out, n[3])
    elseif n isa Tuple && n[1] === :bin
        _f_atomnodes!(out, n[3]); _f_atomnodes!(out, n[4])
    else
        any(m -> _f_deparse(m) == _f_deparse(n), out) || push!(out, n)
    end
    return out
end
_f_tkey(t) = join(sort(_f_deparse.(t)), ":")
_f_merge(a, b) = (out = copy(a); for x in b; any(y -> _f_deparse(y) == _f_deparse(x), out) || push!(out, x); end; out)
function _f_uniq(ts)
    seen = Set{String}(); out = Vector{Any}[]
    for t in ts
        k = _f_tkey(t)
        k in seen && continue
        push!(seen, k); push!(out, t)
    end
    return out
end

# R: offset(object) is the identity function; its argument may be named `object` (partial names too). In a formula a term
# that contains an offset is dropped from the model matrix, but the offset is still evaluated.
_f_isoffset(a) = a isa Tuple && a[1] === :call && a[2] == "offset"
function _f_offset_arg(n)
    args = n[3]
    isempty(args) && throw(ErrorException("argument \"object\" is missing, with no default"))
    length(args) > 1 && throw(ErrorException("unused argument ($(_f_deparse(args[2])))"))
    a = args[1]
    if a isa Tuple && a[1] === :named
        (a[2] isa String && !isempty(a[2]) && startswith("object", a[2])) || throw(ErrorException("unused argument ($(_f_deparse(a)))"))
        a = a[3]
    end
    return a
end
# evaluates the argument of offset() as R's model.frame() would, and stops where R stops
function _f_offset_check(n, data, k)
    a = _f_unparen(_f_offset_arg(n))
    if a isa Tuple && (a[1] === :bin || a[1] === :un)
        _f_eval(a, data, k)
    else
        _f_var(a, data, k)
    end
    return nothing
end

# R: as.numeric(x) and as.integer(x) of a number, a logical, a factor (its codes) or text that is a number; as.integer cuts
# toward zero and gives NA outside the range of an integer. Any other text stays a refusal (R: NA with a warning).
function _f_asnum(n, data, k)
    f = n[2]
    (length(n[3]) == 1 && !(n[3][1] isa Tuple && n[3][1][1] === :named)) ||
        throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: in a formula $f() takes one argument."))
    a = _f_unparen(n[3][1])
    v = nothing
    if a isa String && _f_hascol(data, a)
        col = _f_rawcol(a, data)
        if _f_islgl(col) || all(x -> ismissing(x) || x isa Real, col)
            v = _numcol(col)
        elseif _f_levels(col) !== nothing
            lv = _f_levels(col)[1]
            v = Float64[_f_isna(x) ? NaN : Float64(something(findfirst(==(string(x)), lv), 0)) for x in col]
        elseif all(x -> ismissing(x) || x isa AbstractString, col)
            rx = r"^\s*[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?\s*$"
            all(x -> ismissing(x) || occursin(rx, x), col) ||
                throw(NotImplementedInPort("$f() of the text variable '$a' is not supported: it holds values that are not plain numbers."))
            v = Float64[ismissing(x) ? NaN : parse(Float64, strip(x)) for x in col]
        end
    elseif a isa Tuple && a[1] === :call && a[2] in ("factor", "as.factor", "relevel", "droplevels")
        lc = _f_facnode(a, data, k; fn=a[2])
        v = Float64[ismissing(x) ? NaN : Float64(findfirst(==(x), lc.levels)) for x in lc.vals]
    end
    v === nothing && (v = _f_eval(a, data, k))
    f == "as.integer" && (v = Float64[(isnan(x) || abs(x) >= 2147483648) ? NaN : trunc(x) + 0.0 for x in v])
    return v
end
# R: a logical vector from a comparison or `!` (NA stays NA); TRUE/FALSE are the logical constants
_f_islglnode(n) = (n = _f_unparen(n); n isa Tuple && ((n[1] === :bin && n[2] in _F_CMP) || (n[1] === :un && n[2] == "!")))
_f_lgl2num(v) = Float64[ismissing(x) ? NaN : x ? 1.0 : 0.0 for x in v]
# an operand of a comparison: (:num, Float64 with NaN for NA) | (:lgl, Bool or missing) | (:str, String or missing)
function _f_operand(n, data, k)
    n = _f_unparen(n)
    if n isa String
        n in ("TRUE", "FALSE") && return :lgl, Union{Missing,Bool}[n == "TRUE" for _ in 1:k]
        if _f_hascol(data, n)
            col = _f_rawcol(n, data)
            _f_islgl(col) && return :lgl, Union{Missing,Bool}[ismissing(x) ? missing : x for x in col]
            all(x -> ismissing(x) || x isa Real, col) && return :num, _numcol(col)
            lv = _f_levels(col)
            (lv !== nothing || all(x -> ismissing(x) || x isa AbstractString, col)) &&
                return :str, Union{Missing,String}[_f_isna(x) ? missing : string(x) for x in col]
            throw(NotImplementedInPort("Variable '$n' cannot be used in a comparison in a formula."))
        end
        return :num, _f_eval(n, data, k)
    elseif n isa Tuple && n[1] === :str
        return :str, Union{Missing,String}[n[2] for _ in 1:k]
    elseif _f_islglnode(n)
        return :lgl, _f_lglvec(n, data, k)
    end
    return :num, _f_eval(n, data, k)
end
function _f_lglvec(n, data, k)
    n = _f_unparen(n)
    if n[1] === :un                                         # `!`
        kd, v = _f_operand(n[3], data, k)
        kd === :str && throw(ErrorException("invalid argument type"))
        kd === :num && return Union{Missing,Bool}[isnan(x) ? missing : x == 0 for x in v]
        return Union{Missing,Bool}[ismissing(x) ? missing : !x for x in v]
    end
    op = n[2]
    ka, va = _f_operand(n[3], data, k); kb, vb = _f_operand(n[4], data, k)
    if ka === :str || kb === :str
        # character comparison with an ordering depends on the locale, and a number against text is compared as text
        (ka === :str && kb === :str && op in ("==", "!=")) ||
            throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: only == and != compare text, and only with text."))
        return Union{Missing,Bool}[(ismissing(x) || ismissing(y)) ? missing : (op == "==" ? x == y : x != y) for (x, y) in zip(va, vb)]
    end
    num(kd, v) = kd === :lgl ? Float64[ismissing(x) ? NaN : x ? 1.0 : 0.0 for x in v] : v
    a = num(ka, va); b = num(kb, vb)
    length(a) == length(b) || throw(ErrorException("variable lengths differ (found for '$(_f_deparse(n[4]))')"))
    f = op == "<" ? (<) : op == ">" ? (>) : op == "<=" ? (<=) : op == ">=" ? (>=) : op == "==" ? (==) : (!=)
    return Union{Missing,Bool}[(isnan(x) || isnan(y)) ? missing : f(x, y) for (x, y) in zip(a, b)]
end
# is there a column of this name in the data
function _f_hascol(data, v)
    data === nothing && return false
    return try; data[Symbol(v)]; true; catch; false; end
end

# numeric evaluation of an expression tree (columns of `data`); NA = NaN
function _f_eval(n, data, k)
    if n isa Float64
        return fill(n, k)
    elseif n isa String
        n == "pi" && !_f_hascol(data, "pi") && return fill(Float64(pi), k)       # R: pi, unless the data have a column named pi
        return _f_col(n, data)
    elseif n[1] === :str || n[1] === :named
        throw(NotImplementedInPort("'$(_f_deparse(n))' cannot be used as a term or inside an expression of a formula."))
    elseif n[1] === :paren
        return _f_eval(n[2], data, k)
    elseif n[1] === :un
        n[2] == "!" && return _f_lgl2num(_f_lglvec(n, data, k))
        v = _f_eval(n[3], data, k); return n[2] == "-" ? -v : v
    elseif n[1] === :call
        f = n[2]
        f == "I" && length(n[3]) == 1 && !(n[3][1] isa Tuple && n[3][1][1] === :named) && return _f_eval(n[3][1], data, k)     # I() inside an expression
        f == "offset" && return _f_eval(_f_offset_arg(n), data, k)                                                     # offset() inside an expression
        f in ("as.numeric", "as.integer") && return _f_asnum(n, data, k)
        f in _F_FUNS || throw(NotImplementedInPort("Function '$f' in a formula is not supported."))
        if f == "log"                                   # log(x, base = exp(1))
            xa, ba = _f_log_args(n[3])
            xv = _f_eval(xa, data, k)
            ba === nothing && return Float64[x < 0 ? NaN : log(x) for x in xv]
            bv = _f_eval(ba, data, k)
            length(bv) == length(xv) || throw(ErrorException("variable lengths differ (found for '$(_f_deparse(ba))')"))
            return Float64[_f_logbase(x, b) for (x, b) in zip(xv, bv)]
        end
        if f == "round"                                 # R: round(x, digits = 0)
            isempty(n[3]) && throw(ErrorException("argument \"x\" is missing, with no default"))
            if length(n[3]) > 2
                un = [_f_deparse(a) for a in n[3][3:end]]
                throw(ErrorException("unused argument$(length(un) > 1 ? "s" : "") ($(join(un, ", ")))"))
            end
            length(n[3]) == 2 && throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: in a formula round() takes one argument."))
        end
        length(n[3]) == 1 || throw(ErrorException("$(length(n[3])) arguments passed to '$f' which requires 1"))
        (length(n[3]) == 1 && !(n[3][1] isa Tuple && n[3][1][1] === :named)) ||
            throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: in a formula $f() takes one argument."))
        fn = Dict("log" => log, "exp" => exp, "sqrt" => sqrt, "abs" => abs, "log10" => log10, "log2" => log2, "log1p" => log1p, "sin" => sin,
                  "cos" => cos, "tanh" => _ctanh, "floor" => floor, "ceiling" => ceil, "round" => round)[f]
        # (tanh() is the C library's, as in R: Julia's own tanh differs from it in the last bit for about 1 argument in 5, which
        # moves the end point of a location-scale fit by up to 1e-7 in a standard error)
        # R: NaN outside the domain, where Julia throws (sin(Inf) is NaN); round() is half to even, as in Julia
        return Float64[(x < 0 && f in ("log", "sqrt", "log10", "log2")) || (f == "log1p" && x < -1) || (f in ("sin", "cos") && isinf(x)) ? NaN : fn(x) for x in _f_eval(n[3][1], data, k)]
    elseif n[2] in _F_CMP
        return _f_lgl2num(_f_lglvec(n, data, k))
    else
        a = _f_eval(n[3], data, k); b = _f_eval(n[4], data, k); op = n[2]
        return op == "+" ? a .+ b : op == "-" ? a .- b : op == "*" ? a .* b : op == "/" ? a ./ b :
               op == "^" ? _f_pow.(a, b) : throw(NotImplementedInPort("Operator '$op' inside I() is not supported."))
    end
end

# an expression made of numbers and functions only, without a variable
const _F_FUNS = ("log", "exp", "sqrt", "abs", "log10", "log2", "log1p", "sin", "cos", "tanh", "floor", "ceiling", "round", "as.numeric", "as.integer")
# (`pi` is the constant, unless the data have a column of that name)
_f_novar(n, data=nothing) = n isa Float64 || (n isa String && n == "pi" && !_f_hascol(data, "pi")) ||
    (n isa Tuple && (n[1] === :paren ? _f_novar(n[2], data) : n[1] === :un ? _f_novar(n[3], data) : n[1] === :bin ? _f_novar(n[3], data) && _f_novar(n[4], data) :
                     n[1] === :call ? (n[2] == "I" || n[2] == "offset" || n[2] in _F_FUNS) && !isempty(n[3]) && all(a -> _f_novar(a, data), n[3]) : false))

# R: log(x, base) is log(x)/log(base), computed by log10() or log2() for the bases 10 and 2; NaN stays NaN
_f_rlog(x) = isnan(x) ? NaN : x > 0 ? log(x) : x == 0 ? -Inf : NaN
function _f_logbase(x, b)
    (isnan(x) || isnan(b)) && return NaN
    b == 10 && return x > 0 ? log10(x) : x < 0 ? NaN : -Inf
    b == 2 && return x > 0 ? log2(x) : x < 0 ? NaN : -Inf
    return _f_rlog(x) / _f_rlog(b)
end
# the arguments of log(x, base) matched as R does (exact names, then partial names, then position) -> (x, base or nothing)
function _f_log_args(args)
    formals = ["x", "base"]
    slot = Any[nothing, nothing]; used = falses(length(args))
    isnamed(a) = a isa Tuple && a[1] === :named
    for (i, a) in enumerate(args)
        isnamed(a) || continue
        j = findfirst(==(a[2]), formals)
        j === nothing && continue
        slot[j] === nothing || throw(ErrorException("formal argument \"$(formals[j])\" matched by multiple actual arguments"))
        slot[j] = a[3]; used[i] = true
    end
    exact = [slot[j] !== nothing for j in 1:2]
    partial = falses(2)
    for (i, a) in enumerate(args)
        (isnamed(a) && !used[i] && a[2] isa String) || continue
        j = findfirst(f -> startswith(f, a[2]), formals)
        (j === nothing || exact[j]) && continue
        partial[j] && throw(ErrorException("formal argument \"$(formals[j])\" matched by multiple actual arguments"))
        slot[j] = a[3]; used[i] = true; partial[j] = true
    end
    for (i, a) in enumerate(args)
        (isnamed(a) || used[i]) && continue
        j = findfirst(isnothing, slot)
        j === nothing && continue
        slot[j] = a; used[i] = true
    end
    if !all(used)
        un = [_f_deparse(a) for (i, a) in enumerate(args) if !used[i]]
        throw(ErrorException("unused argument$(length(un) > 1 ? "s" : "") ($(join(un, ", ")))"))
    end
    slot[1] === nothing && throw(ErrorException("argument \"x\" is missing, with no default"))
    return slot[1], slot[2]
end

_f_pow(a, b) = a < 0 && !isinteger(b) ? NaN : a^b        # R: (-8)^0.5 is NaN

# the column `v` of `data`, as it is
function _f_rawcol(v::String, data)
    data === nothing && throw(ArgumentError("A formula was specified but no 'data' were supplied."))
    return try
        data[Symbol(v)]
    catch
        throw(ArgumentError("Variable '$v' not found in 'data'."))
    end
end
# R: a logical vector
_f_islgl(col) = Base.nonmissingtype(eltype(col)) === Bool || (any(!ismissing, col) && all(x -> ismissing(x) || x isa Bool, col))

function _f_col(v::String, data)
    data === nothing && throw(ArgumentError("A formula was specified but no 'data' were supplied."))
    col = try
        data[Symbol(v)]
    catch
        throw(ArgumentError("Variable '$v' not found in 'data'."))
    end
    all(x -> ismissing(x) || x isa Real, col) ||
        throw(NotImplementedInPort("Variable '$v' is not numeric, so it cannot be used inside a function or operator in a formula; a categorical variable can only appear as a plain term, in factor(), or in an interaction."))
    return _numcol(col)
end

# an atom -> (columns, names, isfactor); factor columns are the treatment-coded dummies (full coding if `full`)
function _f_var(n, data, k; full=false)
    if n isa String
        col = try
            data === nothing ? throw(ArgumentError("A formula was specified but no 'data' were supplied.")) : data[Symbol(n)]
        catch e
            e isa ArgumentError && throw(e)
            throw(ArgumentError("Variable '$n' not found in 'data'."))
        end
        nonmiss = [x for x in col if !ismissing(x)]
        if _f_islgl(col)                              # R: a logical is a factor with the levels FALSE and TRUE
            return _f_factor(col, n, full; lgl=true)
        elseif all(x -> x isa Real, nonmiss)
            return [_numcol(col)], [n], false
        else
            return _f_factor(col, n, full)
        end
    elseif n isa Tuple && n[1] === :call && n[2] in ("factor", "as.factor")
        isempty(n[3]) && throw(ArgumentError("$(n[2])() needs a variable."))
        a = n[3][1]
        (a isa String || _f_islglnode(a)) || throw(NotImplementedInPort("factor() of an expression is not supported."))
        col = a isa String ? _f_rawcol(a, data) : _f_lglvec(a, data, k)
        n[2] == "as.factor" && length(n[3]) > 1 && throw(ArgumentError("unused argument ($(_f_deparse(n[3][2]))) in '$(_f_deparse(n))'"))
        # R: factor() drops the unused levels of a factor, as.factor() keeps them
        return _f_factor(col, _f_deparse(n), full; asnum=true, drop=(n[2] == "factor"), _f_factor_opts(n)...)
    elseif n isa Tuple && n[1] === :call && n[2] in ("relevel", "droplevels")
        return _f_factor(_f_facnode(n, data, k), _f_deparse(n), full; drop=false)
    elseif n isa Tuple && n[1] === :call && n[2] == "poly"
        x = _f_eval(n[3][1], data, k)
        # R: poly(x, 2), poly(x, degree = 2), poly(x) (degree 1); the named form may stand anywhere after x
        dnum(v) = v isa Real ? Int(v) : v isa AbstractString && tryparse(Float64, v) !== nothing ? Int(parse(Float64, v)) : nothing
        deg = nothing
        for a in n[3][2:end]
            a isa Tuple && a[1] === :named && a[2] == "degree" && (deg = dnum(a[3]))
        end
        deg === nothing && length(n[3]) >= 2 && !(n[3][2] isa Tuple && n[3][2][1] === :named) && (deg = dnum(n[3][2]))
        deg === nothing && !any(a -> a isa Tuple && a[1] === :named && a[2] == "degree", n[3][2:end]) && length(n[3]) >= 1 &&
            all(a -> a isa Tuple && a[1] === :named, n[3][2:end]) && (deg = 1)
        deg === nothing && throw(NotImplementedInPort("poly() needs a numeric degree."))
        for a in n[3][2:end]
            a isa Tuple && a[1] === :named && !(a[2] in ("degree", "raw", "simple")) &&
                throw(NotImplementedInPort("Argument '$(_f_deparse(a[2]))' of poly() is not supported in a formula."))
        end
        count(a -> !(a isa Tuple && a[1] === :named), n[3]) > 2 && throw(NotImplementedInPort("poly() of more than one variable is not supported."))
        raw = any(a -> a isa Tuple && a[1] === :named && a[2] == "raw" && a[3] in ("TRUE", "T"), n[3])
        # R's model.matrix() names the columns of a matrix term by the term and the column name, except when the
        # matrix has one column: poly(x, 1) gives the column "poly(x, 1)", poly(x, 2) gives "poly(x, 2)1", "poly(x, 2)2"
        nm = _f_deparse(n)
        cn = deg == 1 ? [nm] : [nm * string(j) for j in 1:deg]
        if raw
            return [x .^ j for j in 1:deg], cn, false
        end
        any(isnan, x) && throw(ErrorException("missing values are not allowed in 'poly'"))      # R stops (orthogonal polynomials)
        return _r_poly_orth(Float64.(x), deg), cn, false
    else
        # I(expr) or a function call such as log(x)
        if n isa Tuple && (n[1] === :bin || n[1] === :un)
            throw(NotImplementedInPort("Formula term '$(_f_deparse(n))' is not supported. Wrap arithmetic in I(), for example I(x^2); the operators + - * / : and ^ with parentheses are supported between terms."))
        end
        isI = n isa Tuple && n[1] === :call && n[2] == "I"
        isI && length(n[3]) != 1 && throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: I() takes one expression."))
        inner = isI ? n[3][1] : n
        if isI && _f_islglnode(inner)                                       # R: I(x > 2) is a logical, a factor with the levels FALSE and TRUE
            return _f_factor(_f_lglvec(inner, data, k), _f_deparse(n), full; lgl=true)
        end
        if isI && inner isa String && _f_islgl(_f_rawcol(inner, data))     # R: I(<logical>) stays a logical
            return _f_factor(_f_rawcol(inner, data), _f_deparse(n), full; lgl=true)
        end
        return [_f_eval(inner, data, k)], [_f_deparse(n)], false
    end
end

# the factor that an expression stands for (a factor column, factor(), as.factor(), relevel(), droplevels()), as a column
# with its levels and its "ordered" class; `fn` names the calling function for R's error
# R's stats::poly(x, degree) (orthogonal polynomials) in R's order of arithmetic: outer(x - mean(x), 0:degree, "^"), LINPACK qr()
# (dqrdc2), qr.qy(QR, diag(diag(QR$qr))) (dqrsl job 10000), then each column divided by the root of its sum of squares.
# R stops when degree >= the number of unique points or when the rank of the powers is below degree.
function _r_poly_orth(x::Vector{Float64}, deg::Int)
    deg < 1 && throw(ErrorException("'degree' must be at least 1"))
    deg >= length(unique(x)) && throw(ErrorException("'degree' must be less than number of unique points"))
    n = length(x)
    xc = x .- _r_mean(x)
    X = Matrix{Float64}(undef, n, deg + 1)
    for j in 0:deg, i in 1:n
        X[i, j + 1] = j == 0 ? 1.0 : j == 2 ? xc[i] * xc[i] : xc[i]^Float64(j)      # R_POW: y == 2 is x * x, else pow()
    end
    q = _lsr_amat(X)
    qraux, _, rank = _lsr_dqrdc2!(q)
    rank < deg && throw(ErrorException("'degree' must be less than number of unique points"))
    z = zeros(n, deg + 1)
    for j in 1:deg + 1
        z[j, j] = q[j, j]
    end
    Z = _lsr_amat(z)
    ju = min(rank, n - 1)
    for c in 1:deg + 1
        qy = view(Z, :, c)
        for j in ju:-1:1
            qraux[j] == 0 && continue
            temp = q[j, j]; q[j, j] = qraux[j]
            t = -_lsr_ddot(view(q, j:n, j), view(qy, j:n)) / q[j, j]
            for i in j:n
                qy[i] = fma(t, q[i, j], qy[i])
            end
            q[j, j] = temp
        end
    end
    cols = Vector{Vector{Float64}}()
    for c in 2:deg + 1
        ss = 0.0
        for i in 1:n
            ss += Z[i, c] * Z[i, c]
        end
        push!(cols, Z[:, c] ./ sqrt(ss))
    end
    return cols
end

function _f_facnode(n, data, k; fn="relevel")
    n = _f_unparen(n)
    if n isa String
        col = _f_rawcol(n, data)
        lv = _f_levels(col)
        if lv === nothing
            nz = [x for x in col if !_f_isna(x)]
            cls = all(x -> x isa Bool, nz) ? "logical" : all(x -> x isa Real, nz) ? "numeric" : "character"
            fn == "relevel" && throw(ErrorException("'relevel' only for (unordered) factors"))
            throw(ErrorException("no applicable method for 'droplevels' applied to an object of class \"$cls\""))
        end
        return _LevelCol(Union{Missing,String}[_f_isna(x) ? missing : string(x) for x in col], String[l for l in lv[1]], lv[2])
    elseif n isa Tuple && n[1] === :call && n[2] in ("factor", "as.factor")
        isempty(n[3]) && throw(ArgumentError("$(n[2])() needs a variable."))
        a = n[3][1]
        label = _f_deparse(n)
        cs, ns, _ = _f_var(n, data, k; full=true)          # the full set of dummies carries the levels and the membership
        lv = String[nm[length(label)+1:end] for nm in ns]
        vals = Union{Missing,String}[]
        for i in 1:k
            j = findfirst(c -> c[i] == 1.0, cs)
            push!(vals, j === nothing ? missing : lv[j])
        end
        ord = false
        if a isa String
            opt = _f_factor_opts(n).ordered
            decl = _f_levels(_f_rawcol(a, data))
            ord = opt !== nothing ? opt : (decl !== nothing && decl[2])
        end
        return _LevelCol(vals, lv, ord)
    elseif n isa Tuple && n[1] === :call && n[2] in ("relevel", "droplevels")
        return _f_relevel_node(n, data, k)
    end
    throw(NotImplementedInPort("'$(_f_deparse(n))' as the argument of $fn() is not supported in a formula."))
end
# relevel(x, ref, ...) and droplevels(x, exclude, ...) of a factor, as R does. The arguments are matched as R matches them
# (exact names, then partial names, then position); what is left over falls into '...', which both methods ignore (R never
# evaluates it, so it is not looked at here either).
function _f_match_formals(args, formals)
    slot = Any[nothing for _ in formals]; rest = Any[]; used = falses(length(args))
    for (i, a) in enumerate(args)      # exact names
        a isa Tuple && a[1] === :named && a[2] isa String || continue
        j = findfirst(==(a[2]), formals)
        j === nothing && continue
        slot[j] === nothing || throw(ErrorException("formal argument \"$(formals[j])\" matched by multiple actual arguments"))
        slot[j] = a[3]; used[i] = true
    end
    for (i, a) in enumerate(args)      # partial names (a prefix of exactly one unused formal)
        (used[i] || !(a isa Tuple && a[1] === :named && a[2] isa String && !isempty(a[2]))) && continue
        js = [j for j in eachindex(formals) if slot[j] === nothing && startswith(formals[j], a[2])]
        length(js) == 1 || continue
        slot[js[1]] = a[3]; used[i] = true
    end
    for (i, a) in enumerate(args)      # positions
        used[i] && continue
        (a isa Tuple && a[1] === :named) && continue
        j = findfirst(isnothing, slot)
        j === nothing && continue
        slot[j] = a; used[i] = true
    end
    return slot
end
function _f_relevel_node(n, data, k)
    args = n[3]
    if n[2] == "droplevels"
        slot = _f_match_formals(args, ["x", "exclude"])
        slot[1] === nothing && throw(ErrorException("argument \"x\" is missing, with no default"))
        f = _f_facnode(slot[1], data, k; fn="droplevels")
        present = Set(skipmissing(f.vals))
        keep = String[l for l in f.levels if l in present]
        if slot[2] !== nothing
            # R: factor(x, exclude = exclude) drops the levels that match() finds in `exclude` (compared as text when the levels
            # are text, as they are for a factor); the default, NA, drops nothing but the NA level
            ex = _f_exclude_values(slot[2], data)
            exs = Set(string(e) for e in _f_exclude_text(ex) if !ismissing(e))
            keep = String[l for l in keep if !(l in exs)]
            # R: when `exclude` has no NA, the missing values of the factor become a level of their own, last and called "NA"
            # (and are no longer missing); a level that is already called "NA" cannot be told apart here
            if any(ismissing, f.vals) && !any(ismissing, ex)
                "NA" in keep && throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: a level called \"NA\" next to missing values."))
                push!(keep, "NA")
                return _LevelCol(Union{Missing,String}[ismissing(v) ? "NA" : (v in keep ? v : missing) for v in f.vals], keep, f.ordered)
            end
        end
        return _LevelCol(Union{Missing,String}[ismissing(v) || !(v in keep) ? missing : v for v in f.vals], keep, f.ordered)
    end
    slot = _f_match_formals(args, ["x", "ref"])
    slot[1] === nothing && throw(ErrorException("argument \"x\" is missing, with no default"))
    f = _f_facnode(slot[1], data, k; fn="relevel")
    f.ordered && throw(ErrorException("'relevel' only for unordered factors"))
    slot[2] === nothing && throw(ErrorException("argument \"ref\" is missing, with no default"))
    r = _f_lit(slot[2])
    length(r) == 1 || throw(ErrorException("'ref' must be of length one"))
    r = r[1]
    nl = length(f.levels)
    if r isa AbstractString
        ref = findfirst(==(r), f.levels)
        ref === nothing && throw(ErrorException("'ref' must be an existing level"))
    elseif ismissing(r)
        throw(ErrorException("'ref' must be an existing level"))
    elseif r isa Real && !isnan(r)
        # R: ref < 1 || ref > nlev stops; lev[c(ref, seq_along(lev)[-ref])] truncates a number such as 2.5 to 2 and TRUE is 1
        rv = r isa Bool ? (r ? 1.0 : 0.0) : float(r)
        if rv < 1 || rv > nl
            isinteger(rv) || throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: 'ref' must be a level or a number in 1:$nl."))
            throw(ErrorException("ref = $(Int(rv)) must be in 1L:$nl"))
        end
        ref = Int(trunc(rv))
    else
        throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: 'ref' must be a level or a whole number."))
    end
    return _LevelCol(f.vals, String[f.levels[ref]; f.levels[[i for i in 1:nl if i != ref]]], false)
end
# the values of the `exclude` argument of droplevels(): a constant (number, string, TRUE, FALSE, NA, NULL, c(...)) or a column of the data
function _f_exclude_values(a, data)
    a = _f_unparen(a)
    if a isa String && !(a in ("TRUE", "T", "FALSE", "F", "NA", "NULL"))
        return Any[_f_isna(x) ? missing : x for x in _f_rawcol(a, data)]
    end
    return _f_lit(a)
end
# R: match(levels, exclude) compares as the later type of logical < number < text
function _f_exclude_text(ex)
    any(x -> x isa AbstractString, ex) && return Any[ismissing(x) ? missing : x isa Bool ? (x ? "TRUE" : "FALSE") : x isa AbstractString ? x : _r_as_character(x) for x in ex]
    any(x -> x isa Real && !(x isa Bool), ex) && return Any[ismissing(x) ? missing : _r_as_character(x isa Bool ? (x ? 1.0 : 0.0) : x) for x in ex]
    return Any[ismissing(x) ? missing : (x ? "TRUE" : "FALSE") for x in ex]
end

# a factor with declared levels and R's "ordered" class (used for the reference grid of emmprep())
struct _LevelCol <: AbstractVector{Union{Missing,String}}
    vals::Vector{Union{Missing,String}}
    levels::Vector{String}
    ordered::Bool
end
Base.size(c::_LevelCol) = size(c.vals)
Base.getindex(c::_LevelCol, i::Int) = c.vals[i]
Base.copy(c::_LevelCol) = _LevelCol(copy(c.vals), copy(c.levels), c.ordered)

# (levels in their declared order, ordered) of a factor column, or nothing for any other column. CategoricalArrays is
# not a dependency, so its values are recognised by the name of their type.
function _f_levels(col)
    col isa _LevelCol && return col.levels, col.ordered
    col isa Union{EsFactor,EscalcMethods.EFactor} && return col.levels, col.ordered
    i = findfirst(!ismissing, col)
    i === nothing && return nothing
    v = col[i]
    nameof(typeof(v)) === :CategoricalValue || return nothing
    return String[string(l) for l in v.pool.levels], v.pool.ordered
end
# collect() that keeps the levels of a factor
_fcollect(v) = v isa Union{EsFactor,EscalcMethods.EFactor} ? v : collect(v)

# R: contr.poly(n): orthogonal polynomials of 1:n, each with a positive leading coefficient
function _contr_poly(n)
    F = qr(Float64[(i - (n + 1) / 2)^j for i in 1:n, j in 0:n-1])
    return (Matrix(F.Q) .* sign.(diag(F.R))')[:, 2:end]
end

# R: as.character() of a study label: a whole number of a numeric column is "1948", not "1948.0"
_slabtext(z) = z isa AbstractFloat ? _r_as_character(z) : string(z)
# R: as.character() of a value that becomes a factor level (a whole number of an integer column as it is, a double with
# up to 15 significant digits)
_rnum_lv(x) = x isa Integer ? string(x) : _hrnum(x)
_f_isna(x) = ismissing(x) || (x isa AbstractFloat && isnan(x))      # NaN stands for NA throughout the port
_f_chr(x, asnum) = x isa Bool ? (x ? "TRUE" : "FALSE") : asnum && x isa Real ? _rnum_lv(x) : string(x)

# the constants of an argument of factor(): numbers, strings, TRUE/FALSE, NA, NULL, c(...), a:b
function _f_lit(n)
    n isa Float64 && return Any[n]
    n isa Tuple && n[1] === :str && return Any[n[2]]
    n isa String && n in ("TRUE", "T") && return Any[true]
    n isa String && n in ("FALSE", "F") && return Any[false]
    n == "NA" && return Any[missing]
    n == "NULL" && return Any[]
    n isa Tuple && n[1] === :paren && return _f_lit(n[2])
    n isa Tuple && n[1] === :un && n[3] isa Float64 && return Any[n[2] == "-" ? -n[3] : n[3]]
    if n isa Tuple && n[1] === :call && n[2] == "c" && !any(a -> a isa Tuple && a[1] === :named, n[3])
        v = Any[]
        for a in n[3]; append!(v, _f_lit(a)); end
        # R: c() of logicals and numbers is numeric, c() with a string is character
        any(x -> x isa Real && !(x isa Bool), v) && (v = Any[x isa Bool ? Float64(x) : x for x in v])
        return v
    end
    if n isa Tuple && n[1] === :bin && n[2] == ":"
        a = _f_lit(n[3]); b = _f_lit(n[4])
        if length(a) == 1 && length(b) == 1 && a[1] isa Float64 && b[1] isa Float64 && isinteger(a[1]) && isinteger(b[1])
            return Any[i for i in (a[1] <= b[1] ? (Int(a[1]):Int(b[1])) : (Int(a[1]):-1:Int(b[1])))]
        end
    end
    throw(NotImplementedInPort("In factor(), '$(_f_deparse(n))' is not supported: an argument other than the variable must be made of constants (numbers, strings, TRUE, FALSE, NA, NULL, c(...), a:b)."))
end

# the arguments of factor(x, levels, labels, exclude, ordered) after `x`, matched as R does (by name, then by position)
function _f_factor_opts(n)
    formals = ["levels", "labels", "exclude", "ordered"]
    d = Dict{String,Any}()
    rest = n[3][2:end]
    for a in rest
        a isa Tuple && a[1] === :named || continue
        (a[2] isa String && a[2] in formals) ||
            throw(NotImplementedInPort("Argument '$(_f_deparse(a[2]))' of factor() is not supported in a formula (supported: levels, labels, exclude, ordered)."))
        haskey(d, a[2]) && throw(ArgumentError("formal argument \"$(a[2])\" matched by multiple actual arguments"))
        d[a[2]] = a[3]
    end
    free = [f for f in formals if !haskey(d, f)]
    i = 0
    for a in rest
        a isa Tuple && a[1] === :named && continue
        i += 1
        i > length(free) && throw(NotImplementedInPort("'$(_f_deparse(n))' is not supported: too many arguments of factor()."))
        d[free[i]] = a
    end
    chr(v) = Union{Missing,String}[ismissing(x) ? missing : x isa AbstractString ? String(x) : _f_chr(x, true) for x in v]
    ord = nothing
    if haskey(d, "ordered")
        o = _f_lit(d["ordered"])
        (length(o) == 1 && o[1] isa Bool) || throw(NotImplementedInPort("In factor(), 'ordered' must be TRUE or FALSE."))
        ord = o[1]
    end
    return (levels=haskey(d, "levels") ? chr(_f_lit(d["levels"])) : nothing, labels=haskey(d, "labels") ? chr(_f_lit(d["labels"])) : nothing,
            exclude=haskey(d, "exclude") ? chr(_f_lit(d["exclude"])) : nothing, ordered=ord)
end

# R's factor() followed by the coding of model.matrix(): `asnum` for factor()/as.factor() of a column (numbers become
# levels), `drop` to drop unused declared levels, `lgl` for a logical (levels FALSE, TRUE); levels, labels, exclude and
# ordered as in R's factor()
function _f_factor(col, label, full; asnum=false, drop=asnum, levels=nothing, labels=nothing, exclude=nothing, ordered=nothing, lgl=false)
    xs = Union{Missing,String}[_f_isna(x) ? missing : _f_chr(x, asnum) for x in col]
    decl = _f_levels(col)
    ord = decl !== nothing && decl[2]
    if lgl
        lv = Union{Missing,String}["FALSE", "TRUE"]
    elseif levels !== nothing
        lv = levels
    elseif decl !== nothing
        lv = decl[1]
        if drop                                     # R: factor() drops the unused levels
            present = Set(skipmissing(xs))
            lv = filter(in(present), lv)
        end
    else
        nonmiss = [x for x in col if !_f_isna(x)]
        lv = asnum && all(x -> x isa Real, nonmiss) ? unique(String[_f_chr(x, true) for x in sort(unique(nonmiss))]) :
             sort(unique(String[x for x in xs if !ismissing(x)]); lt=_rcoll_lt)
    end
    if exclude === nothing                          # R: exclude = NA
        lv = [l for l in lv if !ismissing(l)]
    else
        exna = any(ismissing, exclude)
        lv = [l for l in lv if !(ismissing(l) ? exna : any(e -> !ismissing(e) && e == l, exclude))]
        # R: without NA in 'exclude' a missing value is a level of its own
        (any(ismissing, lv) || (levels === nothing && !lgl && !exna && any(ismissing, xs))) &&
            throw(NotImplementedInPort("factor() with a missing value as a level ('exclude' without NA) is not supported."))
    end
    idx = Int[ismissing(x) ? 0 : something(findfirst(==(x), lv), 0) for x in xs]
    if labels !== nothing
        any(ismissing, labels) && throw(NotImplementedInPort("factor() with NA in 'labels' is not supported."))
        if length(labels) == length(lv)             # R: equal labels merge levels
            nl = unique(labels)
            map = Int[findfirst(==(l), nl) for l in labels]
            idx = Int[i == 0 ? 0 : map[i] for i in idx]; lv = nl
        elseif length(labels) == 1
            lv = [labels[1] * string(i) for i in eachindex(lv)]
        else
            throw(ErrorException("invalid 'labels'; length $(length(labels)) should be 1 or $(length(lv))"))
        end
    elseif !allunique(lv)
        throw(ErrorException("factor level [$(findfirst(i -> lv[i] in lv[1:i-1], eachindex(lv)))] is duplicated"))
    end
    ordered === nothing || (ord = ordered)
    length(lv) < 2 && throw(ErrorException("contrasts can be applied only to factors with 2 or more levels"))
    if ord && !full                                 # R: contr.poly for ordered factors
        C = _contr_poly(length(lv))
        sfx = [j == 1 ? ".L" : j == 2 ? ".Q" : j == 3 ? ".C" : "^$j" for j in 1:length(lv)-1]
        return [Float64[i == 0 ? NaN : C[i, j] for i in idx] for j in 1:length(lv)-1], [label * s for s in sfx], true
    end
    use = full ? (1:length(lv)) : (2:length(lv))
    return [Float64[i == 0 ? NaN : (i == j ? 1.0 : 0.0) for i in idx] for j in use], [label * lv[j] for j in use], true
end

"""
    _formula_matrix(f, data) -> (M, names, has_intercept)

model.matrix() of a one-sided formula: `+`, `-`, `*`, `:`, `(`, `0`/`1`/`-1` for the intercept, `I()`, `log()`, `exp()`,
`sqrt()`, `abs()`, `poly(x, n[, raw = TRUE])`, `factor()`. Treatment-coded categoricals (declared factor levels, else
sorted; first = reference; ordered factors get polynomial contrasts), `Bool` columns as R's logicals (a factor with the
levels FALSE and TRUE). `factor(x, levels, labels, exclude, ordered)` takes constants. `.` raises `NotImplementedInPort`.
"""
function _formula_matrix(f::AbstractString, data)
    data === nothing && throw(ArgumentError("A formula was specified but no 'data' were supplied."))
    s = String(f)
    occursin(r"(^|[^\w.])\.($|[^\w.])", s) && throw(NotImplementedInPort("'.' in formulas is not supported."))
    startswith(strip(s), "~") || throw(ArgumentError("Formula must start with '~'."))
    toks = _f_tokenize(String(strip(s)[2:end]))
    p = _FParser(toks, 1)
    tree = _f_expr(p, 0)
    p.i > length(toks) || throw(ArgumentError("Invalid formula."))
    terms, ic = _f_terms(tree)
    terms = [t for t in terms if !any(_f_isoffset, t)]          # R: a term with an offset is not in the model matrix
    intercept = ic === nothing ? true : ic
    # the sign of an explicit 0 / -1 is handled in _f_terms; a bare "+ 0" gives ic == false
    # R orders the variables of an interaction by their first appearance in the formula (`~ x + f:x` names the
    # columns `x:fb`, `x:fc`), and the terms by interaction degree
    # (the order is that of the whole formula, so a variable of a removed term still comes first: `a*b - a`)
    vorder = _f_atoms!(String[], tree)
    terms = [sort(t; by=a -> findfirst(==(_f_deparse(a)), vorder)) for t in terms]
    sort!(terms; by=length, alg=MergeSort)
    k = length(_first_col(data))
    # R: an expression without a variable, `I(1)` or `log(2)`, has length 1. Next to a variable of the data model.frame()
    # stops; alone it gives a model matrix of one row, which the fitter then refuses.
    anodes = _f_atomnodes!(Any[], tree)
    # R (measured, 5.3-4): a model with no term but an intercept does not check its variables at all (`~ -tanh(1)`,
    # `~ 1 + -droplevels(b):tanh(0)` give the intercept-only fit); with a term, or without the intercept, every variable is checked.
    every = !isempty(terms) || !intercept
    len1 = every ? Bool[_f_novar(a, data) for a in anodes] : Bool[]
    if any(len1)
        all(len1) || throw(ErrorException("variable lengths differ (found for '$(_f_deparse(anodes[findfirst(!=(len1[1]), len1)]))')"))
        k = 1
    end
    cols = Vector{Vector{Float64}}(); names = String[]
    # R (model.frame, model.matrix): every variable of the formula is checked, also one of a removed term, so a
    # factor with fewer than two levels stops the call
    used = Set(_f_deparse(a) for t in terms for a in t)
    for a in anodes
        _f_deparse(a) in used && continue
        _f_isoffset(a) && (_f_offset_check(a, data, k); continue)       # R: the offset is evaluated, and an error in it stops
        every || continue
        _f_var(a, data, k)                                              # an error in a variable of a deleted term stops, as in R
    end
    isfac = Dict{String,Bool}()
    for t in terms, a in t
        d = _f_deparse(a)
        haskey(isfac, d) || (isfac[d] = _f_var(a, data, k)[3])
    end
    # R (terms.formula, TermCode): a factor of a term is coded by contrasts when the term without it is empty or is
    # contained in an earlier term, and by a full set of dummies otherwise. `outcome:yearc` without the margin `yearc`
    # therefore gets one slope per level.
    tsets = [Set(_f_deparse.(t)) for t in terms]
    fullcode = Vector{Bool}[]
    for ti in eachindex(terms)
        push!(fullcode, map(terms[ti]) do a
            rest = setdiff(tsets[ti], [_f_deparse(a)])
            !isempty(rest) && !any(tj -> issubset(rest, tsets[tj]), 1:ti-1)
        end)
    end
    # R (model.matrix): without an intercept the first factor of the first term that has one gets a full set of dummies
    if !intercept
        for ti in eachindex(terms)
            j = findfirst(a -> isfac[_f_deparse(a)], terms[ti])
            j === nothing && continue
            fullcode[ti][j] = true
            break
        end
    end
    for (ti, t) in enumerate(terms)
        vars = []
        for (j, a) in enumerate(t)
            cs, ns, _ = _f_var(a, data, k; full=fullcode[ti][j])
            push!(vars, (cs, ns))
        end
        # columns: first variable varies fastest
        cc = vars[1][1]; nn = vars[1][2]
        for v in vars[2:end]
            ncc = Vector{Vector{Float64}}(); nnn = String[]
            for (c2, n2) in zip(v[1], v[2]), (c1, n1) in zip(cc, nn)
                push!(ncc, c1 .* c2); push!(nnn, n1 * ":" * n2)
            end
            cc = ncc; nn = nnn
        end
        append!(cols, cc); append!(names, nn)
    end
    if intercept
        pushfirst!(cols, ones(k)); pushfirst!(names, "intrcpt")
    end
    isempty(cols) && return zeros(k, 0), names, intercept       # R: `~ 0` gives a model matrix without columns
    return reduce(hcat, cols), names, intercept
end
_first_col(data) = data isa NamedTuple ? first(values(data)) : first(values(data))

# -> (matrix or nothing, names, is_formula, formula_has_intercept)
function _design(spec, data, k)
    spec === nothing && return nothing, String[], false, false
    if spec isa AbstractString
        if replace(spec, r"\s+" => "") == "~1"
            return ones(k, 1), ["intrcpt"], true, true
        end
        M, nm, ic = _formula_matrix(spec, data)
        return M, nm, true, ic
    end
    # a plain (named) list is not a valid model matrix in R: as.matrix() gives a list-matrix and rma.uni() stops
    spec isa AbstractDict && throw(ErrorException("missing value where TRUE/FALSE needed"))
    if spec isa NamedTuple
        ks = collect(keys(spec))
        cols = Vector{Vector{Float64}}(); nm = String[]
        for key in ks
            v = spec[key]
            if any(x -> x isa AbstractString || x isa Symbol, v)
                throw(ArgumentError("The model matrix contains character variables."))
            end
            push!(cols, _numcol(v)); push!(nm, string(key))
        end
        return reduce(hcat, cols), nm, false, false
    end
    # column names (Symbols) looked up in `data`: the coefficients are named after the columns, as in R when
    # `mods = cbind(ablat, year)` or `mods = ~ ablat + year` is given
    if spec isa Symbol || (spec isa Union{AbstractVector,Tuple} && !isempty(spec) && all(x -> x isa Symbol, spec))
        syms = spec isa Symbol ? [spec] : collect(spec)
        cols = Vector{Vector{Float64}}(); nm = String[]
        for sy in syms
            col = try
                data === nothing ? throw(ArgumentError("A column name was specified but no 'data' were supplied.")) : data[sy]
            catch e
                e isa ArgumentError && throw(e)
                throw(ArgumentError("Variable '$sy' not found in 'data'."))
            end
            any(x -> x isa AbstractString || x isa Symbol, col) && throw(ArgumentError("The model matrix contains character variables."))
            push!(cols, _numcol(col)); push!(nm, String(sy))
        end
        return reduce(hcat, cols), nm, false, false
    end
    # a row table (a vector of NamedTuples, R's data frame) is a table of moderators, not a numeric vector
    if spec isa AbstractVector && !isempty(spec) && all(x -> x isa NamedTuple, spec) && Tables.istable(spec)
        return _design(Tables.columntable(spec), data, k)
    end
    if spec isa AbstractVector
        any(x -> x isa AbstractString || x isa Symbol, spec) && throw(ArgumentError("The model matrix contains character variables."))
        return reshape(_numcol(spec), :, 1), ["mods"], false, false
    end
    if spec isa AbstractMatrix
        any(x -> x isa AbstractString || x isa Symbol, spec) && throw(ArgumentError("The model matrix contains character variables."))
        M = Float64[ismissing(x) ? NaN : float(x) for x in spec]
        # R: a matrix without column names has empty names; with an intercept .make.unique() turns them into ".1", ".2", ... (a lone
        # one stays ""), without an intercept the model matrix stays unnamed (done by the callers, which make the names unique)
        return M, fill("", size(M, 2)), false, false
    end
    # a DataFrame (or any other Tables.jl table) of moderators: the columns, named as in the table
    if !(spec isa AbstractArray) && Tables.istable(spec)
        return _design(Tables.columntable(spec), data, k)
    end
    throw(ArgumentError("Unsupported specification for 'mods'/'scale'."))
end

_dotnames(n) = length(n) > 1 && all(isempty, n) ? [".$j" for j in eachindex(n)] : n   # unnamed matrix columns as .make.unique() names them
# R: the regular expression of grep(btt, Xnames). R stops with "invalid regular expression '<p>', reason '<why>'"; the PCRE messages
# with a clear counterpart in R's engine (TRE) are given R's text, any other PCRE message is passed on unchanged
const _RREGEX_REASONS = ("missing terminating ]" => "Missing ']'", "missing closing parenthesis" => "Missing ')'",
                         "\\ at end of pattern" => "Trailing backslash", "unknown POSIX class name" => "Unknown character class name",
                         "reference to non-existent subpattern" => "Invalid back reference",
                         "range out of order in character class" => "Invalid character range",
                         "numbers out of order in {} quantifier" => "Invalid contents of {}")
function _rregex(pattern::AbstractString)
    try
        return Regex(pattern)
    catch err
        msg = sprint(showerror, err)
        for (pcre, why) in _RREGEX_REASONS
            occursin(pcre, msg) && throw(ArgumentError("invalid regular expression '$pattern', reason '$why'"))
        end
        rethrow()
    end
end

function _set_btt(btt, p, int_incl, Xnames)
    if btt === nothing
        return p > 1 ? (int_incl ? collect(2:p) : collect(1:p)) : [1]
    end
    if btt isa AbstractString
        rx = _rregex(btt); r = findall(n -> occursin(rx, n), Xnames)          # R: grep(btt, Xnames), a regular expression
        isempty(r) && throw(ArgumentError("Cannot identify coefficient(s) corresponding to the specified 'btt' string."))
        return r
    end
    b = sort(unique(round.(Int, collect(btt))))
    (any(<(0), b) && any(>(0), b)) && throw(ArgumentError("Cannot mix positive and negative 'btt' values."))
    sel = any(<(0), b) ? [i for i in 1:p if !(-i in b)] : [i for i in b if 1 <= i <= p]
    isempty(sel) && throw(ArgumentError("Non-existent coefficient(s) specified via 'btt'."))
    return sel
end

# subset helper: Bool mask or integer indices (negative = exclusion)
# a Float64 column from the test harness / user (NaN = NA) -> escalc() argument (missing = NA)
_esc_na(v) = v isa AbstractVector{<:AbstractFloat} ? Union{Missing,Float64}[isnan(x) ? missing : x for x in v] : v

# R: .chksubset() (misc.func.hidden.r). A logical subset (Bool, with `missing` for NA) must have length k and NA counts
# as FALSE; a numeric subset has its NAs and zeros removed, is rounded, must not mix signs or go beyond k, and selects
# rows as a mask (so the rows come in data order and a repeated index selects its row once).
# Logical or numeric: a vector whose element type is numeric (`Union{Missing,Float64}[missing, missing]`, R's
# `c(NA_real_, NA_real_)`) is numeric even when every value is missing; otherwise the values decide (`[missing]` and
# `Any[missing, true]` are logical, as R's `NA` and `c(NA, TRUE)`).
# An infinite value: R's as.integer() turns it into NA, and the next `if (any(x > 0L) && any(x < 0L))` then stops with
# "missing value where TRUE/FALSE needed" unless both signs are present among the other values. Same here. A finite
# value beyond R's integer range (1e10) does the same in R; here it keeps the message "includes values larger than k".
function _subset_idx(subset, k)
    x = subset isa Union{Number,Missing} ? Any[subset] : vec(collect(subset))
    isempty(x) && throw(ArgumentError("Argument 'subset' is of length 0."))
    any(v -> v isa Union{AbstractString,AbstractChar,Symbol}, x) &&
        throw(ArgumentError("Argument 'subset' is not a logical or numeric vector."))
    T = nonmissingtype(eltype(x))
    na_numeric = T !== Union{} && T <: Number && !(T <: Bool) && all(ismissing, x)
    if !na_numeric && all(v -> v isa Union{Missing,Bool}, x)
        length(x) == k || throw(ArgumentError("Length of the 'subset' argument ($(length(x))) is not of length k = $k."))
        ix = findall(v -> v === true, x)
    else
        r = Float64[round(Float64(v)) for v in x if !(ismissing(v) || (v isa AbstractFloat && isnan(v)))]
        filter!(!=(0), r)
        mixed = any(v -> isfinite(v) && v > 0, r) && any(v -> isfinite(v) && v < 0, r)
        mixed && throw(ArgumentError("Cannot mix positive and negative values in 'subset' argument."))
        any(isinf, r) && throw(ErrorException("missing value where TRUE/FALSE needed"))
        any(v -> abs(v) > k, r) && throw(ArgumentError("Argument 'subset' includes values larger than k = $k."))
        s = Int.(r)
        ix = all(>(0), s) ? [i for i in 1:k if i in s] : [i for i in 1:k if !(-i in s)]
    end
    isempty(ix) && throw(ArgumentError("Stopped because k = 0 after subsetting."))
    return ix
end

# R: stXWX %*% crossprod(X, W) %*% Y, evaluated from the left. With an infinite outcome and p > 1 the order matters:
# R multiplies the p x k matrix by Y, so each coefficient is +-Inf by the sign of its entry for that study (NaN only
# when two infinite outcomes pull in opposite directions); X' * (w .* Y) first would give Inf - Inf = NaN for all.
# The order is changed for infinite outcomes only, so that finite fits keep their last digit.
_wls_beta(S, X, w, Y) = any(isinf, Y) ? (S * (X' .* w')) * Y : S * (X' * (w .* Y))

_ctrl_dict(c) = c === nothing ? Dict{Symbol,Any}() :
    Dict{Symbol,Any}(Symbol(replace(String(k), "." => "_")) => v for (k, v) in pairs(c))

# R: con.pos <- pmatch(names(control), names(con)): exact names first, then unique partial names ("tau2.ma" ->
# "tau2.max"); names are compared with `.` read as `_`. Returns (matched, unmatched) dictionaries. R drops unmatched
# names silently; with `warn = true` they are reported (see planning/overnight/POSSIBLE-R-ISSUES.md).
function _match_control(user::AbstractDict, known; warn::Bool=false, what::AbstractString="control")
    kn = String.(collect(known))
    matched = Dict{Symbol,Any}(); unmatched = Dict{Symbol,Any}()
    used = falses(length(kn))
    for (k, v) in user
        s = String(k)
        j = findfirst(==(s), kn)
        if j === nothing
            cand = findall(n -> startswith(n, s), kn)
            j = length(cand) == 1 && !used[cand[1]] ? cand[1] : nothing
        end
        if j === nothing
            unmatched[Symbol(s)] = v
            msg = "Unknown $what argument ('$(replace(s, "_" => "."))') disregarded."
            warn && @warn msg _id=Symbol(msg) maxlog=1
        else
            used[j] = true
            matched[Symbol(kn[j])] = v
        end
    end
    return matched, unmatched
end

# ---------------------------------------------------------------- data= column lookup (R: evaluation inside `data`)
#
# R evaluates `yi`, `vi`, `sei`, `weights`, `slab`, `subset`, `mods`, ... inside `data` (`rma(yi, vi, data = dat)`). In
# Julia a column is named with a Symbol (`rma(:yi, :vi; data = dat)`); a String also names a column when `data` is
# given and the string is not a formula. `data` may be a NamedTuple, a Dict, an `Escalc` (escalc() output), an
# `EsFrame`, an `RFrame`, or a table with `propertynames`/`getproperty` columns (e.g. a DataFrame).

# `data` -> NamedTuple of columns (or nothing)
function _fit_data(data)
    data === nothing && return nothing
    data isa NamedTuple && return data
    if data isa Union{Escalc,EsFrame,HelperFrame,Reshape.RFrame}
        f = es_frame(data)
        cols = unique(c -> c.name, f.cols)     # R finds the first of two columns with the same name
        return NamedTuple{Tuple(Symbol(c.name) for c in cols)}(Tuple(c.v for c in cols))
    end
    data isa AbstractDict && return NamedTuple{Tuple(Symbol.(collect(keys(data))))}(Tuple(collect(values(data))))
    # a DataFrame or any other Tables.jl table
    (!(data isa AbstractArray) && Tables.istable(data)) && return _table_columns(data)
    if applicable(names, data) && !(data isa AbstractArray)
        nms = String.(collect(names(data)))
        if !isempty(nms) && applicable(getindex, data, nms[1])
            return NamedTuple{Tuple(Symbol.(nms))}(Tuple(data[n] for n in nms))
        end
    end
    pn = try
        collect(propertynames(data))
    catch
        Symbol[]
    end
    if !isempty(pn) && all(p -> getproperty(data, p) isa AbstractVector, pn)
        return NamedTuple{Tuple(pn)}(Tuple(getproperty(data, p) for p in pn))
    end
    throw(ArgumentError("Unsupported 'data' argument (use a NamedTuple, a Dict, an escalc() result or a table of columns)."))
end

# attributes of column `name` of an escalc() result (measure, slab, ni), or nothing
function _fit_colattrs(data, name::AbstractString)
    data isa Union{Escalc,EsFrame,HelperFrame} || return nothing
    f = es_frame(data)
    i = findfirst(c -> c.name == name, f.cols)
    i === nothing && return nothing
    return Dict{String,Any}(p.first => p.second for p in f.cols[i].attrs)
end

# attributes of the 'yi' column `name`; an escalc() column placed in a DataFrame keeps them
function _fit_yattr(data, cols, name::AbstractString)
    a = _fit_colattrs(data, name)
    a === nothing && cols !== nothing && haskey(cols, Symbol(name)) || return a
    c = cols[Symbol(name)]
    return c isa EscalcMethods.ECol ? EscalcMethods.attributes(c) : nothing
end

# R .getx(): a column name (Symbol, or a String naming a column of `data`) -> that column; any other value unchanged
function _fit_getx(x, cols, argname::AbstractString)
    isname = x isa Symbol || (x isa AbstractString && cols !== nothing && haskey(cols, Symbol(x)))
    isname || return x
    (cols !== nothing && haskey(cols, Symbol(x))) ||
        throw(ArgumentError("Cannot find the object/variable ('$(x)') specified for the '$argname' argument."))
    return collect(cols[Symbol(x)])
end

const _FIT_IDENT = r"^[A-Za-z_.][A-Za-z0-9_.]*$"

# split "y ~ x1 + x2" -> (:y, "~ x1 + x2"); nothing when `f` is not a two-sided formula string
function _fit_split_formula(f)
    f isa AbstractString && occursin('~', f) || return nothing
    lhs, rhs = strip.(split(f, '~'; limit=2))
    isempty(lhs) && return nothing
    occursin(_FIT_IDENT, lhs) ||
        throw(NotImplementedInPort("Only a variable name is supported on the left-hand side of the 'yi' formula (got '$lhs')."))
    return Symbol(lhs), "~ " * rhs
end

# R: `subset = alloc == "random"` is evaluated inside `data`; Julia needs the vector itself
function _fit_chk_subset(subset)
    subset isa AbstractString &&
        throw(ArgumentError("Argument 'subset' must be a logical or numeric vector. R's 'subset = alloc == \"random\"' " *
                            "is written 'subset = dat.alloc .== \"random\"' (or a Symbol naming a logical column of 'data')."))
    return subset
end

# the shared front end of the fitters: resolve yi / vi / column arguments against `data`.
# Returns (yi, vi, kw, cols) where `cols` is the NamedTuple form of `data`.
function _fit_resolve(yi, vi, data, kw; colargs=(:sei, :weights, :slab, :subset, :ni), modargs=(:mods, :scale))
    kw = Dict{Symbol,Any}(kw)
    yi isa HelperFrame && (yi = _hf_escalc(yi))
    # R: if (inherits(yi, "escalc")) data <- yi; yi and vi are then the 'yi.names' / 'vi.names' columns
    if yi isa Escalc
        em = yi.measure
        data === nothing && (data = yi)
        f = es_frame(yi)
        yn = something(eattr(f, "yi.names"), ["yi"]); vn = something(eattr(f, "vi.names"), ["vi"])
        vi === nothing && (vi = Symbol(first(vn)))
        yi = Symbol(first(yn))
        (haskey(kw, :measure) && kw[:measure] != "GEN") || (kw[:measure] = em)
    end
    cols = _fit_data(data)
    # R: rma(yi ~ x, vi, data = dat): the response from the left-hand side, the moderators from the right-hand side
    sp = _fit_split_formula(yi)
    if sp !== nothing
        yi = sp[1]; kw[:mods] = sp[2]
    end
    yattr = nothing
    if yi isa Symbol || (yi isa AbstractString && cols !== nothing)
        yattr = _fit_yattr(data, cols, String(yi))
        yi = _fit_getx(yi, cols, "yi")
    elseif yi isa EscalcMethods.ECol            # rma(x.yi, x.vi): R reads attr(yi, "measure") and attr(yi, "slab")
        yattr = EscalcMethods.attributes(yi)
    end
    vi = _fit_getx(vi, cols, "vi")
    haskey(kw, :subset) && (kw[:subset] = _fit_chk_subset(kw[:subset]))
    for a in colargs
        haskey(kw, a) && (kw[a] = _fit_getx(kw[a], cols, String(a)))
    end
    for a in modargs                  # a String here is a formula; only a Symbol names a column
        haskey(kw, a) && kw[a] isa Symbol && (kw[a] = _fit_getx(kw[a], cols, String(a)))
    end
    for a in _ESC_COLARGS_FIT        # raw data for escalc() (rma(measure = "RR", ai = :tpos, ...))
        haskey(kw, a) && kw[a] isa Symbol && (kw[a] = _fit_getx(kw[a], cols, String(a)))
    end
    if yattr !== nothing
        m = get(yattr, "measure", nothing)
        m isa AbstractVector && (m = isempty(m) ? nothing : first(m))
        (m !== nothing && get(kw, :measure, "GEN") == "GEN") && (kw[:measure] = String(m))
        sl = get(yattr, "slab", nothing)      # R: if (is.null(slab)) slab <- attr(yi, "slab")
        (sl !== nothing && get(kw, :slab, nothing) === nothing && yi isa AbstractVector && length(sl) == length(yi)) &&
            (kw[:slab] = collect(sl))
    end
    return yi, vi, kw, cols
end
const _ESC_COLARGS_FIT = (:ai, :bi, :ci, :di, :n1i, :n2i, :x1i, :x2i, :t1i, :t2i, :m1i, :m2i, :sd1i, :sd2i, :xi, :mi,
                          :ri, :ti, :fi, :pi, :sdi, :r2i, :mini, :maxi)

# ---------------------------------------------------------------- GENQM helpers

# Translation of CompQuadForm::farebrother() (CompQuadForm 1.4.4, P. Lafaye de Micheaux, GPL-2+) and of its C routine
# ruben(), i.e. Farebrother's (1984) Algorithm AS 204 (Appl. Statist. 33, 332-339): Ruben's series for the
# distribution of Q = sum_i lambda_i * chisq(h_i, delta_i), all lambda_i > 0. Statement-by-statement translation of
# AS 204 (same variable names, branches and fault codes). The R wrapper returns list(dnsty, ifault, Qq = 1 - res).
function _ruben(lambda, mult, delta, n, c, mode, maxit, eps)
    tol = -200.0
    if n < 1 || c <= 0 || maxit < 1 || eps <= 0.0
        return (res=-2.0, dnsty=0.0, ifault=2)
    end
    # preliminaries
    sum_ = lambda[1]
    bbeta = sum_
    for i in 1:n
        hold = lambda[i]
        if hold <= 0.0 || mult[i] < 1 || delta[i] < 0.0
            return (res=-7.0, dnsty=0.0, ifault=-i)
        end
        bbeta > hold && (bbeta = hold)               # min(lambda)
        sum_ < hold && (sum_ = hold)                 # max(lambda)
    end
    bbeta = mode > 0.0 ? mode * bbeta : 2.0 / (1.0 / bbeta + 1.0 / sum_)
    k = 0
    sum_ = 1.0
    sum1 = 0.0
    gamma = Vector{Float64}(undef, n); theta = Vector{Float64}(undef, n)
    for i in 1:n
        hold = bbeta / lambda[i]
        gamma[i] = 1.0 - hold
        sum_ = sum_ * hold^mult[i]
        sum1 = sum1 + delta[i]
        k = k + mult[i]
        theta[i] = 1.0
    end
    ao = exp(0.5 * (log(sum_) - sum1))
    ao <= 0.0 && return (res=0.0, dnsty=0.0, ifault=1)
    z = c / bbeta
    # probability and density of chi-squared on k degrees of freedom
    if k % 2 == 0
        i = 2
        lans = -0.5 * z
        dans = exp(lans)
        pans = 1.0 - dans
    else
        i = 1
        lans = -0.5 * (z + log(z)) - log(sqrt(pi / 2))
        dans = exp(lans)
        pans = cdf(Normal(), sqrt(z)) - cdf(Normal(), -sqrt(z))
    end
    k = k - 2
    for j in i:2:k
        if lans < tol
            lans = lans + log(z / j)
            dans = exp(lans)
        else
            dans = dans * z / j
        end
        pans = pans - dans
    end
    # successive terms of the expansion
    prbty = pans
    dnsty = dans
    eps2 = eps / ao
    aoinv = 1.0 / ao
    sum_ = aoinv - 1.0
    a = Vector{Float64}(undef, maxit); b = Vector{Float64}(undef, maxit)
    ifault = 4
    for m in 1:maxit
        sum1 = 0.0
        for i in 1:n
            hold = theta[i]
            hold2 = hold * gamma[i]
            theta[i] = hold2
            sum1 = sum1 + hold2 * mult[i] + m * delta[i] * (hold - hold2)
        end
        sum1 = 0.5 * sum1
        b[m] = sum1
        for i in (m - 1):-1:1
            sum1 = sum1 + b[i] * a[m - i]
        end
        a[m] = sum1 / m
        sum1 = a[m]
        k = k + 2
        if lans < tol
            lans = lans + log(z / k)
            dans = exp(lans)
        else
            dans = dans * z / k
        end
        pans = pans - dans
        sum_ = sum_ - sum1
        dnsty = dnsty + dans * sum1
        sum1 = pans * sum1
        prbty = prbty + sum1
        prbty < -aoinv && return (res=-3.0, dnsty=dnsty, ifault=3)
        if abs(pans * sum_) < eps2 && abs(sum1) < eps2
            ifault = 0
            break
        end
    end
    dnsty = ao * dnsty / (bbeta + bbeta)
    prbty = ao * prbty
    if prbty < 0.0 || prbty > 1.0
        ifault = ifault + 5
    elseif dnsty < 0.0
        ifault = ifault + 6
    end
    return (res=prbty, dnsty=dnsty, ifault=ifault)
end

# CompQuadForm::farebrother(q, lambda, h, delta, maxit = 100000, eps = 10^(-10), mode = 1)
function _farebrother(q, lambda; h=fill(1, length(lambda)), delta=zeros(length(lambda)), maxit=100000,
                      eps=10.0^(-10), mode=1)
    r = length(lambda)
    any(<(0), delta) && throw(ErrorException("All non centrality parameters in 'delta' should be positive!"))
    length(h) != r && throw(ErrorException("lambda and h should have the same length!"))
    length(delta) != r && throw(ErrorException("lambda and delta should have the same length!"))
    out = _ruben(Float64.(lambda), trunc.(Int, h), Float64.(delta), r, float(q), float(mode), Int(maxit), float(eps))
    return (dnsty=out.dnsty, ifault=out.ifault, Qq=1 - out.res)
end

# R: `if (any(tau2 + vi < 0))`: TRUE wins; NA without any TRUE is R's `if` error, which Julia's `NaN < 0 == false`
# would otherwise skip silently. This fires when tau2 itself is NaN (e.g. yi = Inf with ML / REML / EB, where the
# iterations turn tau2 into NaN). For the closed-form estimators (DL, HE, HS, HSk, SJ) a NaN tau2 never reaches this
# check: R stops in .invcalc() instead, see `_invcalc`.
function _negmarg(tau2, vi)
    m = tau2 .+ vi
    any(<(0), m) && return true
    any(isnan, m) && throw(ErrorException("missing value where TRUE/FALSE needed"))
    return false
end

# R: .GENQ.func(): objective for the median-unbiased generalised Q estimator (and for confint with method = "GENQ")
function _genq_func(tau2val, P, vi, Q, level, k, p, getlower)
    _negmarg(tau2val, vi) && throw(ErrorException("Some marginal variances are negative."))
    S = Diagonal(sqrt.(vi .+ tau2val))
    lam = reverse(eigvals(Symmetric(S * P * S)))     # decreasing, as R's eigen(); R keeps the k - p largest
    Qq = _farebrother(Q, lam[1:(k-p)]).Qq
    return getlower ? Qq - level : (1 - Qq) - level
end

# ---------------------------------------------------------------- rma_uni

"""
    rma_uni(yi, vi; sei, weights, mods, scale, data, slab, subset, method="REML", weighted=true,
            test="z", level=95, btt, att, tau2, intercept=true, control, knha, dfs, skipr2=false,
            i2def="1", r2def="1", link="log") -> RmaUni | RmaLs

Translation of R's `rma.uni()`. `rma` is an alias. `yi`/`vi` may contain `missing`; `yi` may also be an
[`Escalc`](@ref). `mods`/`scale` may be a vector, a matrix, a `NamedTuple` of numeric columns,
or a formula string such as `"~ ablat + alloc"` (with `data=` a `NamedTuple`). Without a formula,
`intercept=true` adds an intercept column. `control` is a `NamedTuple` or `Dict` with R's names
(`threshold`, `maxiter`, `tol`, `tau2_init`, `tau2_min`, `tau2_max`, `stepadj`, `evtol`, `REMLf`,
`ll0check`; for location-scale models also `alpha_init`, `alpha_min`, `alpha_max`, `scaleZ`; `.` and `_` are
interchangeable).

Columns of `data` are named with Symbols, as R evaluates names inside `data`: `rma(:yi, :vi; mods="~ x", data=dat)`.
`data` may be a `NamedTuple`, a `Dict`, an [`Escalc`](@ref) (escalc() result; its measure and study labels are
used) or a table of columns. `yi` may be a two-sided formula string (`rma("yi ~ x", :vi; data=dat)`), and
`rma(dat)` fits the `yi`/`vi` columns of an escalc() result. `method` may list several estimators
(`["REML", "DL"]`): when one fails to converge the next is used, as in R. Control names are matched
partially, as in R (`tau2_ma` is `tau2_max`); unknown names are reported. `na_action` ("na.omit",
"na.exclude", "na.pass", "na.fail") stands for R's `options(na.action)`. `verbose=true` prints R's iteration
trace for the iterative estimators. A symmetric `vi` matrix gives its diagonal (with R's warning).

Methods: FE/EE/CE, HS, HSk, HE (CO, VC), DL, DLIT, GENQ, GENQM, SJ, SJIT, PM (MP), PMM,
ML, REML, EB; GENQ and GENQM need `weights` (GENQM uses a translation of `CompQuadForm::farebrother`).

Location-scale fits (`scale=`): `control` may set `optimizer` to "nlminb" (the default; the routine behind R's nlminb()), to "optim" with
`optmethod` "Nelder-Mead", "BFGS", "CG" or "L-BFGS-B" (R's own algorithms with R's numerical gradient; the method names also
work as `optimizer`), and, with `link="identity"`, to "constrOptim" (the default there) or "solnp" (a translation of
`Rsolnp::solnp()`). Where R needs a package that is not installed on the machine that made the oracles (dfoptim, lbfgsb3c, BB,
optimx), the same error is raised. The other optimizers ("uobyqa", "newuoa", "bobyqa", "nloptr", "nlm", "ucminf", "subplex",
"optimParallel", "SANN", "Brent") are replaced by BFGS with a warning; "nloptr", "constrOptim.nl" and "auglag" with
`link="identity"` raise [`NotImplementedInPort`](@ref).
"""
function rma_uni(yi=nothing, vi=nothing; data=nothing, kwargs...)
    res = _rma_uni_entry(yi, vi; data=data, kwargs...)
    _set_fit_digits!(res, get(kwargs, :digits, nothing))     # R: x$digits
    # R: x$call, for update() and formula()
    _record_fit_call!(res, rma_uni, (yi, vi), (; (data === nothing ? () : (:data => data,))..., kwargs...))
    return res
end

function _rma_uni_entry(yi=nothing, vi=nothing; method="REML", data=nothing, kwargs...)
    yi, vi, kw, cols = _fit_resolve(yi, vi, data, kwargs)
    ms = method isa AbstractVector ? collect(method) : [method]
    isempty(ms) && throw(ArgumentError("Unknown 'method' specified."))
    (length(ms) == 1 || get(kw, :scale, nothing) !== nothing) &&
        return _rma_uni_fit(yi, vi; method=ms[1], data=cols, kw...)
    # R: method = c("REML", "DL"): when the tau^2 estimator fails to converge, the next method in the list is used
    # (R: `method <- method[-1]`; the failure is reported as a warning only with verbose = TRUE)
    for (i, m) in enumerate(ms)
        i == length(ms) && return _rma_uni_fit(yi, vi; method=m, data=cols, kw...)
        lg = _CollectLogger(Tuple{Logging.LogLevel,String}[])
        res = try
            with_logger(lg) do
                _rma_uni_fit(yi, vi; method=m, data=cols, kw...)
            end
        catch e
            (e isa ErrorException && e.msg in _FALLBACK_ERRS) || rethrow()
            _verbose_level(get(kw, :verbose, false)) > 0 && @warn e.msg
            nothing
        end
        if res !== nothing          # replay the warnings of the fit that is kept
            for (lv, msg) in lg.recs
                @logmsg lv msg
            end
            return res
        end
    end
end

# a logger that keeps the records, so that only the warnings of the fit that is kept are shown
struct _CollectLogger <: Logging.AbstractLogger
    recs::Vector{Tuple{Logging.LogLevel,String}}
end
Logging.min_enabled_level(::_CollectLogger) = Logging.Info
Logging.shouldlog(::_CollectLogger, args...) = true
Logging.catch_exceptions(::_CollectLogger) = false
Logging.handle_message(l::_CollectLogger, level, message, args...; kwargs...) = (push!(l.recs, (level, string(message))); nothing)
# R: a 'vi' matrix with one row or column is a vector; a symmetric square matrix gives its diagonal (with a warning
# when it has non-zero off-diagonal elements); any other matrix is an error
function _vi_from_matrix(vi)
    vi isa AbstractMatrix || return vi
    (size(vi, 1) == 1 || size(vi, 2) == 1) && return vec(vi)
    M = Float64[ismissing(x) ? NaN : float(x) for x in vi]
    # R: isSymmetric() (all.equal with tolerance 100 * .Machine$double.eps)
    if size(M, 1) == size(M, 2) && !any(isnan, M) &&
       maximum(abs.(M .- permutedims(M))) <= 100 * eps(Float64) * max(1.0, maximum(abs, M))
        any(M[i, j] != 0 for i in axes(M, 1), j in axes(M, 2) if i != j) &&
            @warn "Using only the diagonal elements from the 'vi' argument as the sampling variances."
        return diag(M)
    end
    throw(ArgumentError("The object/variable specified for the 'vi' argument is a matrix with multiple rows/columns."))
end

# R: verbose = TRUE / 1, 2, 3 (control(verbose = ) too)
_verbose_level(v) = v === true ? 1 : (v === false || v === nothing) ? 0 : Int(v)
# R: message(): stage messages go to stderr
_verbose_msg(m) = println(stderr, m)
# R: cat(paste("Iteration", formatC(iter, width = 5, flag = "-", format = "f", digits = 0), "tau^2 =", fmtx(tau2, digits), "\n"))
_verbose_iter(iter, tau2, d) = print(stdout, "Iteration ", rpad(string(iter), 5), " tau^2 = ", _fixed(tau2, d), " \n")

const _FALLBACK_ERRS = ("Iterative DL estimator did not converge.",
                        "Value of 'tau2.max' too low. Try increasing 'tau2.max' or switch to another 'method'.",
                        "Error in iterative search for tau^2 using uniroot().",
                        "Iterative SJ estimator did not converge.",
                        "Fisher scoring algorithm did not converge. See 'help(rma)' for possible remedies.")

# R: match.arg(arg, choices) for a single string: the exact name, else the one choice it abbreviates, else R's error
const _LS_OPTIMIZERS = ("optim", "nlminb", "uobyqa", "newuoa", "bobyqa", "nloptr", "nlm", "hjk", "nmk", "mads", "ucminf",
                        "lbfgsb3c", "subplex", "BBoptim", "optimParallel", "constrOptim", "solnp", "alabama",
                        "constrOptim.nl", "auglag", "Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent", "Rcgmin", "Rvmmin")
function _ls_match_arg(arg, choices)
    if arg isa Union{AbstractString,Symbol}
        a = String(arg)
        a in choices && return a
        hits = [c for c in choices if startswith(c, a)]
        length(hits) == 1 && return hits[1]
    end
    throw(ArgumentError("'arg' should be one of " * join(["\u201c$c\u201d" for c in choices], ", ")))
end

function _rma_uni_fit(yi=nothing, vi=nothing; sei=nothing, weights=nothing, mods=nothing, scale=nothing, data=nothing,
                 slab=nothing, subset=nothing, method="REML", weighted::Bool=true, test="z", level=95,
                 btt=nothing, att=nothing, tau2=nothing, intercept::Bool=true, control=nothing,
                 verbose=false, knha=nothing, dfs=nothing, skipr2::Bool=false, i2def="1", r2def="1",
                 link="log", measure="GEN", optbeta::Bool=false, randhet::Bool=false, alpha=nothing,
                 skiphes::Bool=false, digits=nothing, _alpha_at=nothing, na_action="na.omit", kwargs...)
    # R: getOption("na.action"); here the 'na_action' argument
    na_action = String(na_action)
    na_action in ("na.omit", "na.exclude", "na.fail", "na.pass") ||
        throw(ArgumentError("Unknown 'na.action' specified under options()."))
    vlev = _verbose_level(verbose)
    vlev > 0 && print(stdout, "\n")            # R: if (verbose) .space()
    vlev > 1 && _verbose_msg("Extracting/computing the yi/vi values ...")
    # R: .chkdots(): arguments that rma.uni() does not know are disregarded with a warning
    _ESC_ARGS = (:ai, :bi, :ci, :di, :n1i, :n2i, :x1i, :x2i, :t1i, :t2i, :m1i, :m2i, :sd1i, :sd2i, :xi, :mi, :ri, :ti,
                 :fi, :pi, :sdi, :r2i, :mini, :maxi, :ni, :add, :to, :drop00, :vtype, :correct, :cutoff, :onlyo1, :addyi, :addvi)
    esc_kw = Dict{Symbol,Any}(k => v for (k, v) in kwargs if k in _ESC_ARGS)
    for (k, _) in kwargs
        (k in _ESC_ARGS || k in (:beta, :abbrev, :time, :outlist, :retopt, :omega2, :pleasedonotreportI2thankyouverymuch)) ||
            @warn "Extra argument ('$k') disregarded."
    end
    method isa AbstractVector && (method = method[1])      # a list of methods is handled by rma_uni()
    method = String(method)
    test = lowercase(String(test))
    knha === false && (test = "z")
    knha === true && (test = "knha")
    test == "hksj" && (test = "knha")
    test in ("z", "t", "knha", "adhoc") || throw(ArgumentError("Unknown option specified for the 'test' argument."))
    method in _METHODS || throw(ArgumentError("Unknown 'method' specified."))
    (measure isa AbstractString && (measure == "GEN" || measure in _MEASURES_R)) || throw(ArgumentError("Unknown 'measure' specified."))
    # R: 'beta' (fixed location coefficients) is only used together with optbeta = TRUE, which is not translated; otherwise ignored
    link = _ls_match_arg(link, ("log", "identity"))      # R: match.arg(ddd$link, c("log", "identity"))
    model = scale === nothing ? "rma.uni" : "rma.ls"
    isls = model == "rma.ls"
    # R: both arguments only matter for location-scale models and are ignored (with a warning) otherwise
    if !isls && optbeta
        @warn "Argument 'optbeta' only relevant for location-scale models and hence ignored."
        optbeta = false
    end
    optbeta && !weighted && throw(ArgumentError("Must use 'weighted=TRUE' when 'optbeta=TRUE'."))
    # R: fixed location coefficients ('beta') and a fixed omega^2 ('omega2'); NA = estimate
    beta_user = get(kwargs, :beta, nothing)
    omega2_user = get(kwargs, :omega2, nothing)
    if isls
        randhet && link == "identity" && throw(ArgumentError("Cannot use identity link when allowing for residual heteroscedasticity."))
        if randhet                       # R: randhet implies ML estimation and optimisation over beta
            method = "ML"
            optbeta = true
        end
    elseif randhet
        # R 5.3-4 warns here and then stops with "object 'opt.res' not found" (POSSIBLE-R-ISSUES.md, JLFIX12);
        # here the argument is ignored as the warning says
        @warn "Argument 'randhet' only relevant for location-scale models and hence ignored."
        randhet = false
    end
    optbeta && weights !== nothing && throw(ArgumentError("Cannot use custom weights when 'optbeta=TRUE'."))
    # R: if (model == "rma.uni" && !missing(att)) warning(...)
    !isls && att !== nothing && @warn "Argument 'att' only relevant for location-scale models and hence ignored."
    if isls && !(method in ("ML", "REML"))
        throw(ArgumentError("Location-scale models can only be fitted with ML or REML estimation."))
    end
    tau2fix_arg = (tau2 !== nothing && !(tau2 isa Number && isnan(tau2))) ? float(tau2) : nothing
    # R: a fixed tau2 = Inf makes the weight matrix non-finite and rma.uni() stops inside matrix()
    (tau2fix_arg !== nothing && isinf(tau2fix_arg) && !_isFE(method)) && throw(ErrorException("invalid 'nrow' value (too large or NA)"))
    isls && tau2fix_arg !== nothing && (@warn("Argument 'tau2' ignored for location-scale models."); tau2fix_arg = nothing)
    user_control = _ctrl_dict(control)

    # ----- yi missing: compute the outcomes with escalc() from the supplied raw data (R: rma.uni(ai=, bi=, ...))
    esc_presubset = false
    computed = yi === nothing
    if yi === nothing && vi === nothing && sei === nothing
        measure == "GEN" && throw(ArgumentError("Specify the desired outcome measure via the 'measure' argument."))
        eargs = Dict{Symbol,Any}()
        for (k, v) in esc_kw
            k in (:add, :to, :drop00, :vtype, :correct, :cutoff, :onlyo1, :addyi, :addvi) && continue
            eargs[k] = _esc_na(v)
        end
        for k in (:add, :to, :drop00, :vtype, :correct, :cutoff, :onlyo1, :addyi, :addvi)
            haskey(esc_kw, k) && (eargs[k] = esc_kw[k])
        end
        if haskey(eargs, :add)                  # R: only the first value of add / to is used by rma.uni()
            a = eargs[:add]; a isa AbstractVector && length(a) > 1 && (eargs[:add] = a[1])
        end
        if haskey(eargs, :to)
            a = eargs[:to]; a isa AbstractVector && length(a) > 1 && (eargs[:to] = a[1])
        end
        kall = length(first(v for (kk, v) in eargs if kk in _ESC_ARGS && kk ∉ (:add, :to, :drop00, :vtype, :correct, :cutoff, :onlyo1, :addyi, :addvi)))
        sub = subset === nothing ? nothing : _subset_idx(subset, kall)
        sub === nothing || (eargs[:subset] = sub)
        yi = escalc(measure; eargs...)
        esc_presubset = subset !== nothing
        k_before = kall
    end

    # ----- extract yi / vi
    # R: rma(vi = vi) without yi: the missing 'vi' of the internal call is what stops (R's own wording)
    yi === nothing && vi !== nothing && throw(ErrorException("argument \"vi\" is missing, with no default"))
    if yi isa Escalc
        measure == "GEN" && (measure = yi.measure)
        vi === nothing && (vi = yi.vi)
        yi = yi.yi
    end
    yi = _tovec(yi)
    # R: .chkyisize(as.vector(yi), measure, cutoff): one warning per vector of outcomes (escalc() did this for computed ones)
    computed || _es_chkyisize(yi, measure, get(esc_kw, :cutoff, nothing))
    k_all = esc_presubset ? k_before : length(yi)
    length(yi) == k_all || esc_presubset || throw(ArgumentError("Length of 'yi' and 'vi' (or 'sei') are not the same."))
    if vi === nothing
        sei === nothing && throw(ArgumentError("Must specify 'vi' or 'sei' argument."))
        vi = _tovec(sei) .^ 2
    else
        vi = _tovec(_vi_from_matrix(vi))
    end
    length(vi) == 1 && (vi = fill(vi[1], length(yi)))
    length(vi) == length(yi) || throw(ArgumentError("Length of 'yi' and 'vi' (or 'sei') are not the same."))
    vi0 = all(x -> isnan(x) || x == 0, vi)
    wts = weights === nothing ? nothing : _tovec(weights)
    if wts !== nothing
        length(wts) == 1 && (wts = fill(wts[1], k_all))
        length(wts) == k_all || throw(ArgumentError("Length of 'yi' and 'weights' are not the same."))
        any(x -> x < 0, filter(!isnan, wts)) && throw(ArgumentError("Negative weights are not allowed."))
        any(isinf, wts) && throw(ArgumentError("Infinite weights are not allowed."))
    end

    # ----- moderators and scale model
    vlev > 1 && _verbose_msg("Creating the model matrix ...")
    modsM, modnames, mods_formula, _ = _design(mods, data, k_all)
    if modsM !== nothing && size(modsM, 1) != k_all
        throw(ArgumentError("Number of rows in the model matrix ($(size(modsM, 1))) does not match the length of the outcome vector ($k_all)."))
    end
    mods_formula && (intercept = false)
    Zm, znames, _, _ = _design(scale, data, k_all)
    znames = _dotnames(znames)
    if isls
        Zm === nothing && throw(ArgumentError("Empty scale model."))
        size(Zm, 2) == 0 && throw(ErrorException("0 x 0 matrix"))         # R: a scale model without columns (`~ 0`, `~ -1`, `~ x:0`) stops
        size(Zm, 1) == k_all || throw(ArgumentError("Number of rows in the model matrix specified via the 'scale' argument ($(size(Zm, 1))) does not match the length of the outcome vector ($k_all)."))
    end
    if slab !== nothing
        any(ismissing, slab) && throw(ArgumentError("NAs in study labels."))
        length(slab) == k_all || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the dataset ($k_all)."))
    end
    slabv = slab === nothing ? collect(1:k_all) : slab isa AbstractVector{<:Integer} ? Int[Int(z) for z in slab] : _slabtext.(slab)

    # ----- subset
    ids = collect(1:k_all)
    if subset !== nothing
        ix = _subset_idx(subset, k_all)
        esc_presubset || (yi = yi[ix]; vi = vi[ix])
        ids = ids[ix]; slabv = slabv[ix]
        wts === nothing || (wts = wts[ix])
        modsM === nothing || (modsM = modsM[ix, :])
        Zm === nothing || (Zm = Zm[ix, :])
    end
    allunique(slabv) || (slabv = _make_unique(string.(slabv)))   # R: make.unique(as.character(slab))
    k = length(yi)

    # ----- NAs
    yi_f = copy(yi); vi_f = copy(vi); wts_f = wts === nothing ? nothing : copy(wts)
    mods_f = modsM; Z_f = Zm
    k_f = k
    has_na = isnan.(yi) .| isnan.(vi)
    modsM === nothing || (has_na .|= vec(any(isnan.(modsM); dims=2)))
    Zm === nothing || (has_na .|= vec(any(isnan.(Zm); dims=2)))
    wts === nothing || (has_na .|= isnan.(wts))
    not_na = .!has_na
    if any(has_na)
        n = sum(has_na)
        yi = yi[not_na]; vi = vi[not_na]
        wts === nothing || (wts = wts[not_na])
        modsM === nothing || (modsM = modsM[not_na, :])
        Zm === nothing || (Zm = Zm[not_na, :])
        k = length(yi)
        na_action == "na.fail" && throw(ArgumentError("Missing values in data."))
        @warn "$n $(n > 1 ? "studies" : "study") with NAs omitted from model fitting."
    end
    k < 1 && throw(ArgumentError("Processing terminated since k = 0."))

    # ----- non-positive sampling variances
    if any(<=(0), vi)
        allvipos = false
        vi0 || @warn "There are outcomes with non-positive sampling variances."
        if any(<(0), vi)
            vi = max.(vi, 0.0)   # negative -> 0
            @warn "Negative sampling variances constrained to 0."
        end
    else
        allvipos = true
    end
    if k == 1 && test != "z"
        @warn "Setting argument test=\"z\" since k=1."
        test = "z"
    end

    # ----- model matrix
    if modsM === nothing && !intercept
        @warn "Must either include an intercept and/or moderators in the model.\nCoerced an intercept into the model."
        intercept = true
    end
    if modsM !== nothing && size(modsM, 2) == 0
        @warn "Cannot fit model with an empty model matrix. Coerced an intercept into the model."
        intercept = true
    end
    if intercept
        X = modsM === nothing ? ones(k, 1) : hcat(ones(k), modsM)
        X_f = mods_f === nothing ? ones(k_f, 1) : hcat(ones(k_f), mods_f)
        xnames = vcat(["intrcpt"], modnames)
    else
        X = copy(modsM); X_f = copy(mods_f); xnames = copy(modnames)
    end
    coef_na = _redundant(X)
    if any(coef_na)
        @warn "Redundant predictors dropped from the model."
        X = X[:, .!coef_na]; X_f = X_f[:, .!coef_na]; xnames = xnames[.!coef_na]
    end
    is_int = [_is_intercept(X[:, j]) for j in 1:size(X, 2)]
    if any(is_int)
        int_incl = true
        keep = .!is_int
        X = hcat(ones(k), X[:, keep]); X_f = hcat(ones(k_f), X_f[:, keep])
        xnames = vcat(["intrcpt"], xnames[keep])
        intercept = true
    else
        int_incl = false
    end
    p = size(X, 2)
    all(isempty, xnames) || (xnames = _make_unique(xnames))   # R: a model matrix without column names (no intercept) is left unnamed
    int_only = p == 1 && _is_intercept(X[:, 1])
    if !(int_only && k == 1)
        if _isFE(method)
            p > k && throw(ArgumentError("Number of parameters to be estimated is larger than the number of observations."))
        elseif tau2fix_arg !== nothing
            p > k && throw(ArgumentError("Number of parameters to be estimated is larger than the number of observations."))
        else
            (p + 1) > k && throw(ArgumentError("Number of parameters to be estimated is larger than the number of observations."))
        end
    end
    btt = _set_btt(btt, p, int_incl, xnames)
    m = length(btt)

    # ----- control
    con = Dict{Symbol,Any}(:verbose => false, :evtol => 1e-7, :REMLf => true)
    if !isls
        merge!(con, Dict{Symbol,Any}(:tau2_init => nothing, :tau2_min => 0.0, :tau2_max => 100.0,
                                     :threshold => 1e-5, :tol => eps(Float64)^0.25, :ll0check => true,
                                     :maxiter => 100, :stepadj => 1.0))
        con[:tau2_max] = max(con[:tau2_max], 10 * _mad(yi)^2)
    else
        # R: the rma.ls control list (tau2.max = Inf, bounds on the scale coefficients, optimizer settings)
        merge!(con, Dict{Symbol,Any}(:beta_init => nothing, :hesspack => "numDeriv", :optimizer => "nlminb",
                                     :optmethod => "BFGS", :parallel => nothing, :cl => nothing, :ncpus => 1,
                                     :tau2_min => 0.0, :tau2_max => Inf, :alpha_init => nothing, :alpha_min => -Inf,
                                     :alpha_max => Inf, :omega2_init => nothing, :hessianCtrl => nothing,
                                     :htransf => false, :hes_beta_fix => false, :hes_alpha_fix => false,
                                     :hes_omega2_fix => false, :omega2tol => 1e-5, :scaleZ => true, :mfmaxit => 10^5))
    end
    # R: pmatch() of the control names; rma.uni() drops unknown names, rma.ls() hands them to the optimizer
    ucon, optcontrol = _match_control(user_control, keys(con))      # R 5.3-4 drops an unknown name silently
    merge!(con, ucon)
    # R: if (verbose) con$verbose <- verbose; verbose <- con$verbose
    verbose in (false, 0) || (con[:verbose] = verbose)
    vlev = _verbose_level(con[:verbose])
    dvar = digits isa Integer ? Int(digits) : 4
    if !isls
        if con[:tau2_min] < 0 && con[:tau2_min] < -minimum(vi)
            con[:tau2_min] = -minimum(vi)
            @warn "Value of 'tau2.min' constrained to -min(vi) = $(_rfmtx(-minimum(vi), dvar))."
        end
    else
        haskey(ucon, :tau2_min) && con[:tau2_min] < 0 && (con[:tau2_min] = 0.0)
        # R: optimizer="alabama" is a shortcut for "constrOptim.nl"; with link="identity" nlminb becomes constrOptim and
        # optimizers that cannot handle the inequality constraint are reset to constrOptim (with a warning); with
        # link="log" the constrained optimizers are refused
        # R: match.arg() on both names (an exact name, or a unique abbreviation; anything else is an error)
        con[:optimizer] = _ls_match_arg(con[:optimizer], _LS_OPTIMIZERS)
        con[:optmethod] = _ls_match_arg(con[:optmethod], ("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent"))
        String(con[:optimizer]) == "alabama" && (con[:optimizer] = "constrOptim.nl")
        # R: optimizer = "Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN" or "Brent" is a shortcut for optim() with that method
        if String(con[:optimizer]) in ("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent")
            con[:optmethod] = String(con[:optimizer]); con[:optimizer] = "optim"
        end
        if link == "identity"
            if String(con[:optimizer]) == "nlminb"
                con[:optimizer] = "constrOptim"
            elseif !(String(con[:optimizer]) in ("constrOptim", "solnp", "nloptr", "constrOptim.nl", "auglag"))
                con[:optimizer] = "constrOptim"
                @warn "Can only use optimizers 'constrOptim', 'solnp', 'nloptr', 'constrOptim.nl', or 'auglag' when link='identity' (resetting to 'constrOptim')."
            end
            String(con[:optimizer]) in ("constrOptim", "solnp") ||
                throw(NotImplementedInPort("Optimizer '$(con[:optimizer])' is not available for link='identity'; use the default 'constrOptim' or 'solnp'."))
        elseif String(con[:optimizer]) in ("constrOptim", "constrOptim.nl", "auglag")
            throw(ArgumentError("Cannot use '$(con[:optimizer])' optimizer when using a log link."))
        end
        # the scale model is fitted by nlminb as in R (PORT routine DRMNF, with the optimizer controls); any other
        # optimizer is replaced by a BFGS stand-in: say what cannot be honoured
        # (no stand-in warning when R's optim() stops on a NULL control, below)
        if !(String(con[:optimizer]) in ("nlminb", "constrOptim", "solnp", "hjk", "nmk", "mads", "lbfgsb3c", "BBoptim", "Rcgmin", "Rvmmin")) &&
           !(String(con[:optimizer]) in _OPTIM_FAMILY && _optim_null_ctrl(optcontrol)) &&
           !(link == "log" && String(con[:optimizer]) == "optim" && String(con[:optmethod]) in _OPTIM_TRANSLATED)
            @warn "Optimizer '$(con[:optimizer])' is not available; a BFGS stand-in is used (see the provenance notes)."
            isempty(optcontrol) ||
                @warn "Optimizer control argument(s) ignored by the stand-in optimizer: $(join(sort([replace(String(k), "_" => ".") for k in keys(optcontrol)]), ", "))."
        end
    end
    _chkpd(X' * X; tol=con[:evtol]) || throw(ArgumentError("Model matrix not of full rank. Cannot fit model."))
    vimaxmin = maximum(vi) / minimum(vi)
    isfinite(vimaxmin) && vimaxmin >= 1 / con[:evtol] &&
        @warn "Ratio of largest to smallest sampling variance extremely large. May not be able to obtain stable results."

    se_tau2 = NaN; I2 = NaN; H2 = NaN; QE = NaN; QEp = NaN; s2w = 1.0
    alpha_level = _level(level)
    Y = yi
    ymci = yi .- _r_colmean(Float64.(vec(yi)))  # R: scale(yi, scale=FALSE) uses colMeans (no second pass)
    Ymc = ymci

    (vlev > 1 && !isls && tau2fix_arg === nothing && !_isFE(method)) && _verbose_msg("Estimating the tau^2 value ...\n")
    # ----- heterogeneity estimation (rma.uni)
    tau2v = NaN           # scalar (rma.uni) -- vector for rma.ls is handled below
    tau2_fix = tau2fix_arg !== nothing && !_isFE(method)
    tau2_arg = tau2_fix ? tau2fix_arg : NaN
    wi = ones(k); P = zeros(k, k); PV = zeros(k, k); trP = NaN; trPV = NaN; tau2_0 = NaN
    if !isls
        meth = method
        tau2e = NaN
        if k == 1
            meth = "k1"
            tau2e = tau2_fix ? tau2_arg : 0.0     # R: k == 1: tau2 <- 0 unless fixed (a fixed value is used by the later steps)
        end
        kp = k - p
        if meth in ("HS", "HSk")
            allvipos || throw(ArgumentError("$meth estimator cannot be used when there are non-positive sampling variances in the data."))
            wi = 1 ./ vi
            W = Diagonal(wi) |> Matrix
            stXWX = _invcalc(X, wi)
            P = W - W * X * stXWX * X' * W
            RSS = Ymc' * P * Ymc
            tau2e = tau2_fix ? tau2_arg : (meth == "HS" ? (RSS - k) / sum(wi) : (k / kp * RSS - k) / sum(wi))
        end
        if meth in ("HE", "CO", "VC", "ML", "REML", "EB")
            stXX = _invcalc(X, ones(k))
            P = Matrix(I, k, k) - X * (stXX * X')
            RSS = Ymc' * P * Ymc
            V = Diagonal(vi) |> Matrix
            PV = P * V
            trPV = _tr(PV)
            tau2e = tau2_fix ? tau2_arg : (RSS - trPV) / kp
        end
        if meth == "DL"
            allvipos || throw(ArgumentError("DL estimator cannot be used when there are non-positive sampling variances in the data."))
            wi = 1 ./ vi
            W = Matrix(Diagonal(wi))
            stXWX = _invcalc(X, wi)
            P = W - W * X * stXWX * X' * W
            RSS = Ymc' * P * Ymc
            trP = _tr(P)
            tau2e = tau2_fix ? tau2_arg : (RSS - kp) / trP
        end
        if meth == "DLIT"
            tau2e = con[:tau2_init] === nothing ? 0.0 : float(con[:tau2_init])
            change = con[:threshold] + 1; iter = 0; conv = true
            while change > con[:threshold]
                vlev > 0 && _verbose_iter(iter, tau2e, dvar)
                iter += 1
                old2 = tau2e
                wi = 1 ./ (vi .+ tau2e)
                _negmarg(tau2e, vi) && throw(ArgumentError("Some marginal variances are negative."))
                any(isinf, wi) && throw(ArgumentError("Division by zero when computing the inverse variance weights."))
                W = Matrix(Diagonal(wi))
                stXWX = _invcalc(X, wi)
                P = W - W * X * stXWX * X' * W
                V = Matrix(Diagonal(vi))
                trP = _tr(P); trPV = _tr(P * V)
                RSS = Ymc' * P * Ymc
                tau2e = tau2_fix ? tau2_arg : (RSS - trPV) / trP
                tau2e < con[:tau2_min] && (tau2e = con[:tau2_min])
                change = abs(old2 - tau2e)
                isnan(change) && throw(ErrorException("missing value where TRUE/FALSE needed"))   # R: while (NA > threshold)
                if iter > con[:maxiter]
                    conv = false; break
                end
            end
            conv || throw(ErrorException("Iterative DL estimator did not converge."))
        end
        if meth == "GENQ"
            wts === nothing && throw(ArgumentError("Must specify the 'weights' argument when method='GENQ'."))
            A = Matrix(Diagonal(wts))
            stXAX = _invcalc(X, wts)
            P = A - A * X * stXAX * X' * A
            V = Matrix(Diagonal(vi))
            PV = P * V
            trP = _tr(P); trPV = _tr(PV)
            RSS = Ymc' * P * Ymc
            tau2e = tau2_fix ? tau2_arg : (RSS - trPV) / trP
        end
        if meth == "GENQM"
            wts === nothing && throw(ArgumentError("Must specify the 'weights' argument when method='GENQM'."))
            A = Matrix(Diagonal(wts))
            stXAX = _invcalc(X, wts)
            P = A - A * X * stXAX * X' * A
            V = Matrix(Diagonal(vi))
            PV = P * V
            trP = _tr(P); trPV = _tr(PV)
            if !tau2_fix
                RSS = Ymc' * P * Ymc
                if _genq_func(con[:tau2_min], P, vi, RSS, 0.0, k, p, true) > 0.5
                    tau2e = con[:tau2_min]
                elseif _genq_func(con[:tau2_max], P, vi, RSS, 0.0, k, p, true) < 0.5
                    throw(ErrorException("Value of 'tau2.max' too low. Try increasing 'tau2.max' or switch to another 'method'."))
                else
                    tau2e = try
                        _uniroot(t -> _genq_func(t, P, vi, RSS, 0.5, k, p, false), con[:tau2_min], con[:tau2_max];
                                 tol=con[:tol], maxiter=con[:maxiter])
                    catch
                        throw(ErrorException("Error in iterative search for tau^2 using uniroot()."))
                    end
                end
            else
                tau2e = tau2_arg
            end
        end
        if meth == "SJ"
            tau2_0 = con[:tau2_init] === nothing ? _r_var(Float64.(vec(ymci))) * (k - 1) / k : float(con[:tau2_init])
            wi = 1 ./ (vi .+ tau2_0)
            W = Matrix(Diagonal(wi))
            stXWX = _invcalc(X, wi)
            P = W - W * X * stXWX * X' * W
            RSS = Ymc' * P * Ymc
            V = Matrix(Diagonal(vi))
            PV = P * V
            tau2e = tau2_fix ? tau2_arg : tau2_0 * RSS / kp
        end
        if meth == "SJIT"
            tau2e = con[:tau2_init] === nothing ? _r_var(Float64.(vec(ymci))) * (k - 1) / k : float(con[:tau2_init])
            tau2_0 = tau2e
            change = con[:threshold] + 1; iter = 0; conv = true
            while change > con[:threshold]
                vlev > 0 && _verbose_iter(iter, tau2e, dvar)
                iter += 1
                old2 = tau2e
                wi = 1 ./ (vi .+ tau2e)
                W = Matrix(Diagonal(wi))
                stXWX = _invcalc(X, wi)
                P = W - W * X * stXWX * X' * W
                RSS = Ymc' * P * Ymc
                PV = P * Matrix(Diagonal(vi))
                tau2e = tau2_fix ? tau2_arg : tau2e * RSS / kp
                change = abs(old2 - tau2e)
                if iter > con[:maxiter]
                    conv = false; break
                end
            end
            conv || throw(ErrorException("Iterative SJ estimator did not converge."))
        end
        if meth in ("PM", "MP", "PMM")
            allvipos || throw(ArgumentError("$meth estimator cannot be used when there are non-positive sampling variances in the data."))
            target = meth == "PMM" ? _qchisq_r(0.5, kp) : float(kp)
            if !tau2_fix
                qe_min = _QE_func(con[:tau2_min], Ymc, vi, X, k)
                isnan(qe_min) && throw(ErrorException("missing value where TRUE/FALSE needed"))   # R: if (NA < crit)
                if qe_min < target
                    tau2e = con[:tau2_min]
                elseif _QE_func(con[:tau2_max], Ymc, vi, X, k) > target
                    throw(ErrorException("Value of 'tau2.max' too low. Try increasing 'tau2.max' or switch to another 'method'."))
                else
                    tau2e = try
                        _uniroot(t -> _QE_func(t, Ymc, vi, X, k) - target, con[:tau2_min], con[:tau2_max];
                                 tol=con[:tol], maxiter=con[:maxiter])
                    catch
                        throw(ErrorException("Error in iterative search for tau^2 using uniroot()."))
                    end
                end
            else
                tau2e = tau2_arg
            end
        end
        if meth in ("ML", "REML", "EB")
            tau2e = con[:tau2_init] === nothing ? max(0.0, tau2e, con[:tau2_min]) : float(con[:tau2_init])
            change = con[:threshold] + 1; iter = 0; conv = true
            while change > con[:threshold]
                vlev > 0 && _verbose_iter(iter, tau2e, dvar)
                iter += 1
                old2 = tau2e
                wi = 1 ./ (vi .+ tau2e)
                _negmarg(tau2e, vi) && throw(ArgumentError("Some marginal variances are negative."))
                any(isinf, wi) && throw(ArgumentError("Division by zero when computing the inverse variance weights."))
                W = Matrix(Diagonal(wi))
                stXWX = _invcalc(X, wi)
                P = W - W * X * stXWX * X' * W
                adj = if meth == "ML"
                    PP = P * P
                    (Ymc' * PP * Ymc - sum(wi)) / sum(wi .^ 2)
                elseif meth == "REML"
                    PP = P * P
                    (Ymc' * PP * Ymc - _tr(P)) / _tr(PP)
                else
                    (Ymc' * P * Ymc * k / kp - k) / sum(wi)
                end
                adj = adj * con[:stepadj]
                isnan(adj) && (adj = 0.0)
                # R halves adj until tau2 + adj reaches tau2.min, and then discards it when tau2 is fixed; with k = p the EB step
                # is -Inf (RSS <= 0 over 0) and halving -Inf never ends, so the step is skipped for a fixed tau2
                while !tau2_fix && tau2e + adj < con[:tau2_min]
                    adj /= 2
                end
                tau2e = tau2_fix ? tau2_arg : tau2e + adj
                change = abs(old2 - tau2e)
                if iter > con[:maxiter]
                    conv = false; break
                end
            end
            conv || throw(ErrorException("Fisher scoring algorithm did not converge. See 'help(rma)' for possible remedies."))
            if vlev > 0
                _verbose_iter(iter, tau2e, dvar)
                print(stdout, "Fisher scoring algorithm converged after ", iter, " iterations.\n")
            end
            if meth in ("ML", "REML") && con[:ll0check] && allvipos && !tau2_fix
                wi0 = 1 ./ vi
                stXWX0 = _invcalc(X, wi0)
                beta0 = stXWX0 * (X' * (wi0 .* Ymc))
                RSS0 = sum(wi0 .* (ymci .- X * beta0) .^ 2)
                ld0 = logdet(Symmetric(X' * Diagonal(wi0) * X))
                ll0 = meth == "ML" ? -k / 2 * log(2π) - sum(log.(vi)) / 2 - RSS0 / 2 :
                      -(k - p) / 2 * log(2π) - sum(log.(vi)) / 2 - ld0 / 2 - RSS0 / 2
                wi1 = 1 ./ (vi .+ tau2e)
                stXWX1 = _invcalc(X, wi1)
                beta1 = stXWX1 * (X' * (wi1 .* Ymc))
                RSS1 = sum(wi1 .* (ymci .- X * beta1) .^ 2)
                ld1 = logdet(Symmetric(X' * Diagonal(wi1) * X))
                ll1 = meth == "ML" ? -k / 2 * log(2π) - sum(log.(vi .+ tau2e)) / 2 - RSS1 / 2 :
                      -(k - p) / 2 * log(2π) - sum(log.(vi .+ tau2e)) / 2 - ld1 / 2 - RSS1 / 2
                if ll0 - ll1 > con[:tol] && tau2e > con[:threshold]
                    @warn "Fisher scoring algorithm may have gotten stuck at a local maximum.\nSetting tau^2 = 0. Check the profile likelihood plot with profile()."
                    tau2e = 0.0
                end
            end
            wi = 1 ./ (vi .+ tau2e)
            _negmarg(tau2e, vi) && throw(ArgumentError("Some marginal variances are negative."))
            any(isinf, wi) && throw(ArgumentError("Division by zero when computing the inverse variance weights."))
            W = Matrix(Diagonal(wi))
            stXWX = _invcalc(X, wi)
            P = W - W * X * stXWX * X' * W
        end

        tau2e = max(con[:tau2_min], tau2e)
        !isnan(tau2e) && any(tau2e .+ vi .< 0) && throw(ArgumentError("Some marginal variances are negative."))

        mt = max(tau2e, 0.0)
        if meth == "HS"
            se_tau2 = _sqrt1w(1 / sum(wi)^2 * (2 * kp + 4 * mt * _tr(P) + 2 * mt^2 * sum(P .* P)))
        elseif meth == "HSk"
            se_tau2 = k / kp * _sqrt1w(1 / sum(wi)^2 * (2 * kp + 4 * mt * _tr(P) + 2 * mt^2 * sum(P .* P)))
        elseif meth in ("HE", "CO", "VC")
            se_tau2 = _sqrt1w(1 / kp^2 * (2 * sum(PV .* PV') + 4 * mt * trPV + 2 * mt^2 * kp))
        elseif meth == "DL"
            se_tau2 = _sqrt1w(1 / trP^2 * (2 * kp + 4 * mt * trP + 2 * mt^2 * sum(P .* P)))
        elseif meth in ("GENQ", "GENQM")
            se_tau2 = _sqrt1w(1 / trP^2 * (2 * sum(PV .* PV') + 4 * mt * sum(PV .* P) + 2 * mt^2 * sum(P .* P)))
        elseif meth == "SJ"
            se_tau2 = _sqrt1w(tau2_0^2 / kp^2 * (2 * sum(PV .* PV') + 4 * mt * sum(PV .* P) + 2 * mt^2 * sum(P .* P)))
        elseif meth == "ML"
            se_tau2 = _sqrt1w(2 / sum(wi .^ 2))
        elseif meth == "REML"
            se_tau2 = _sqrt1w(2 / sum(P .* P))
        elseif meth in ("EB", "PM", "MP", "PMM", "DLIT", "SJIT")
            wi = 1 ./ (vi .+ tau2e)
            se_tau2 = _sqrt1w(2 * k^2 / kp / sum(wi)^2)
        end
        tau2v = tau2e
    end

    # ----- location-scale model: estimate alpha
    local alpha_hat, va, se_alpha, QS, QSdf, QSp, att_idx, m_alpha, ddf_alpha, Zfull, Z_incl, q, Hmat, znames_u, Zfull_f
    q_est = 0
    ls_extra = nothing
    alpha_fix_v = Bool[]
    tau2 = tau2v
    ro_ls = false
    if isls
        ro_ls = _lsr_on() && !optbeta && link == "log"     # rma.ls default fit (log link, beta from the weighted fit) in R's order of arithmetic (ls_rorder.jl)
        Zm_ = Zm
        coef_na_Z = _redundant(Zm_)
        Z_f_ = Z_f
        if any(coef_na_Z)
            @warn "Redundant predictors dropped from the scale model."
            Zm_ = Zm_[:, .!coef_na_Z]; Z_f_ = Z_f_[:, .!coef_na_Z]; znames = znames[.!coef_na_Z]
        end
        zint = [_is_intercept(Zm_[:, j]) for j in 1:size(Zm_, 2)]
        if any(zint)
            Z_incl = true
            keepz = .!zint
            Zm_ = hcat(ones(k), Zm_[:, keepz]); Z_f_ = hcat(ones(k_f), Z_f_[:, keepz])
            znames = vcat(["intrcpt"], znames[keepz])
        else
            Z_incl = false
        end
        q = size(Zm_, 2)
        _chkpd(Zm_' * Zm_; tol=con[:evtol]) || throw(ArgumentError("Model matrix for scale part of the model not of full rank. Cannot fit model."))
        Z_int_only = q == 1 && _is_intercept(Zm_[:, 1])
        Zfull = copy(Zm_); Zfull_f = Z_f_
        Zopt = copy(Zm_)
        mZ = nothing
        # R: alpha.min / alpha.max (recycled to q values; both bounds or neither)
        amin = _mv_expand1(con[:alpha_min] isa AbstractVector ? con[:alpha_min] : [con[:alpha_min]], q)
        amax = _mv_expand1(con[:alpha_max] isa AbstractVector ? con[:alpha_max] : [con[:alpha_max]], q)
        length(amin) == q || throw(ArgumentError("Length of the 'alpha.min' argument ($(length(amin))) does not match the actual number of parameters ($q)."))
        length(amax) == q || throw(ArgumentError("Length of the 'alpha.max' argument ($(length(amax))) does not match the actual number of parameters ($q)."))
        any(xor.(isinf.(amin), isinf.(amax))) &&
            throw(ArgumentError("Constraints on the scale coefficients must be placed on both the lower and upper bound."))
        unbounded = all(isinf, amin) && all(isinf, amax)
        if !Z_int_only && Z_incl && con[:scaleZ] == true && unbounded && !optbeta
            meanZ = [_r_colmean(Zm_[:, j]) for j in 2:q]
            sdZ = [_r_sd(Zm_[:, j]) for j in 2:q]
            is_d = [_is_dummy(Zm_[:, j]) for j in 1:q]
            mZ = zeros(q, q)
            mZ[1, 1] = 1.0
            for j in 2:q
                mZ[1, j] = -1.0 * (is_d[j] ? 0.0 : meanZ[j - 1] / sdZ[j - 1])
                mZ[j, j] = is_d[j] ? 1.0 : 1 / sdZ[j - 1]
            end
            for j in 2:q
                is_d[j] || (Zopt[:, j] = ro_ls ? _lsr_scale(Zm_[:, j]) : (Zm_[:, j] .- meanZ[j - 1]) ./ sdZ[j - 1])
            end
        end
        # fixed alpha values (R: 'alpha' argument; NA = estimate); given on the original scale, rescaled with diag(inv(mZ))
        afix = fill(NaN, q)
        if alpha !== nothing && !all(isnan, _tovec(alpha))
            av = _tovec(alpha)
            any(isinf, av) && throw(ArgumentError("Infinite values in 'alpha' argument not allowed."))
            length(av) == 1 && (av = fill(av[1], q))
            length(av) == q || throw(ArgumentError("Length of the 'alpha' argument ($(length(av))) does not match the actual number of parameters ($q)."))
            afix = av
        end
        if mZ !== nothing && !isnan(afix[1]) 
            mZ = nothing; Zopt = copy(Zm_)       # R: the Z matrix is only rescaled when alpha[1] is not fixed
        end
        if mZ !== nothing && any(!isnan, afix)
            afix = (ro_ls ? diag(_lsr_imZ(mZ)) : diag(inv(mZ))) .* afix     # R: imZ <- solve(mZ) (LAPACK dgesv); alpha <- diag(imZ) * alpha
        end
        if optbeta || link == "identity"
            a_hat, vcov_a, H, ls_extra = _rma_ls_fit_general(yi, vi, X, Zm_, Zopt, mZ, afix, amin, amax, unbounded, con,
                optcontrol, method, link, optbeta, randhet, beta_user, omega2_user, p, q, k, xnames, znames, skiphes, _alpha_at, alpha_level)
            free = findall(isnan, afix)
        else
        # starting values
        # R: if (k == 1L && Z.int.only) con$alpha.init <- -10000 (log link) / 1e-05 (identity link); the HE fit and the
        # regression of the log squared residuals are then skipped
        alpha_init_eff = (k == 1 && Z_int_only) ? -10000.0 : con[:alpha_init]
        a0 = Float64[]
        if alpha_init_eff === nothing && ro_ls
            a0 = _lsr_alpha_init(yi, vi, Matrix{Float64}(X), Matrix{Float64}(Zopt))
        elseif alpha_init_eff === nothing
            fit0 = with_logger(NullLogger()) do
                rma_uni(yi, vi; mods=X, intercept=false, method="HE", skipr2=true)
            end
            rs = invoke(rstandard, Tuple{Rma}, fit0)
            init = with_logger(NullLogger()) do
                rma_uni(log.(rs.resid .^ 2), 4 ./ rs.resid .^ 2 .* rs.se .^ 2; mods=Zopt, intercept=false, method="FE")
            end
            a0 = copy(init.beta)
        end
        if alpha_init_eff !== nothing                   # R: control alpha.init (on the original scale)
            a0 = Float64.(collect(alpha_init_eff isa Number ? [alpha_init_eff] : alpha_init_eff))
            mZ === nothing || (a0 = ro_ls ? vec(MvROrder.mm(_lsr_imZ(mZ), _lsr_col(a0))) : mZ \ a0)   # R: c(imZ %*% cbind(alpha.init))
        end
        length(a0) == q || throw(ArgumentError("Length of the 'alpha.init' argument ($(length(a0))) does not match the actual number of parameters ($q)."))
        any(isnan, a0) && throw(ArgumentError("No missing values allowed in 'alpha.init'."))
        # R: .mapfun.alpha / .mapinvfun.alpha: a bounded coefficient is optimised on the logit scale of (lb, ub)
        a0 = min.(max.(a0, amin), amax)
        mapf(u, lb, ub) = (isinf(lb) || isinf(ub)) ? u : lb + (ub - lb) / (1 + exp(-u))
        mapinv(a, lb, ub) = (isinf(lb) || isinf(ub)) ? a : log((a - lb) / (ub - a))
        dmap(u, lb, ub) = (isinf(lb) || isinf(ub)) ? 1.0 : (ub - lb) * exp(-u) / (1 + exp(-u))^2
        reml = method == "REML"
        negll(a) = _ll_rma_ls_sel(a, yi, vi, X, Zopt, reml, con[:REMLf], con[:tau2_min], con[:tau2_max])
        grad(a) = _ll_rma_ls_grad(a, yi, vi, X, Zopt, reml)
        free = findall(isnan, afix)
        expand(af) = (a = copy(afix); a[free] = af; a)
        fixa(a) = (b = copy(a); for j in 1:q; isnan(afix[j]) || (b[j] = afix[j]); end; b)
        res_nl = nothing
        if _alpha_at === nothing && !isempty(free) && String(con[:optimizer]) == "nlminb"
            # R: nlminb(start = alpha.init, .ll.rma.ls, control = optcontrol) over all q coefficients (a bounded one on
            # its logit scale); a fixed coefficient stays in the parameter vector and is overwritten inside the objective.
            # Then .chkconv(): an error unless the convergence code is 0 (permutest and profile drop such a refit, as R does).
            res_nl = _lsr_with_nlminb() do     # R-order path: nlminb's ddot / dnrm2 from vecLib (scoped to this call)
                _nlminb_fit(u -> negll(fixa(mapf.(u, amin, amax))), mapinv.(a0, amin, amax), optcontrol; verbose=vlev > 0, help="rma")
            end
        end
        # R: optim(par = alpha.init, .ll.rma.ls, method = optmethod, control = optcontrol) with the default numerical
        # gradient, over all q coefficients (a bounded one on its logit scale), then .chkconv(): an error unless the
        # convergence code is 0. Nelder-Mead, BFGS, CG and L-BFGS-B are translated (optim.c, lbfgsb.c); SANN and Brent keep the stand-in.
        res_opt = nothing
        _alpha_at === nothing && !isempty(free) && _chk_optimizer_pkgs(String(con[:optimizer]))
        if _alpha_at === nothing && !isempty(free) && res_nl === nothing && link == "log" &&
           String(con[:optimizer]) == "optim" && String(con[:optmethod]) in _OPTIM_TRANSLATED && !_optim_null_ctrl(optcontrol)
            fobj(u) = negll(fixa(mapf.(u, amin, amax)))
            u0 = mapinv.(a0, amin, amax)
            ux, fx, fail = _optim_run(fobj, u0, String(con[:optmethod]), optcontrol)
            fail == 0 || throw(ErrorException("Optimizer (optim) did not achieve convergence (convergence = $fail)."))
            res_opt = (par=ux, value=fx)
        end
        # R: optim() stops for control 'trace' or 'maxit' set to NULL (here `nothing`), and rma() gives its own message
        if _alpha_at === nothing && !isempty(free) && res_nl === nothing && String(con[:optimizer]) in _OPTIM_FAMILY &&
           _optim_null_ctrl(optcontrol)
            throw(ErrorException("Error during the optimization. Use verbose=TRUE and see\n       help(rma) for more details on the optimization routines."))
        end
        # `_alpha_at` (internal, for validation): skip the optimiser and evaluate everything at given alpha values
        a_hat = if _alpha_at !== nothing
            mZ === nothing ? float.(_alpha_at) : mZ \ float.(_alpha_at)
        elseif isempty(free)
            copy(afix)
        elseif res_nl !== nothing
            fixa(mapf.(res_nl.par, amin, amax))
        elseif res_opt !== nothing
            fixa(mapf.(res_opt.par, amin, amax))
        elseif unbounded
            expand(_minimize_bfgs(af -> negll(expand(af)), af -> grad(expand(af))[free], a0[free]))
        else
            lbf = amin[free]; ubf = amax[free]
            tomap(u) = mapf.(u, lbf, ubf)
            u0 = mapinv.(a0[free], lbf, ubf)
            u_hat = _minimize_bfgs(u -> negll(expand(tomap(u))), u -> grad(expand(tomap(u)))[free] .* dmap.(u, lbf, ubf), u0)
            expand(tomap(u_hat))
        end
        # Hessian (numDeriv, r = 8) of -ll at the rescaled estimates (free parameters only)
        vcov_a = fill(NaN, q, q)
        H = fill(NaN, q, q)
        if !skiphes && !isempty(free)
            # R: method.args = con$hessianCtrl (r = 8 unless given), numderiv.jl
            Hf = numderiv_hessian(af -> negll(expand(af)), a_hat[free]; method_args=numderiv_ctrl(con[:hessianCtrl], 8))
            H[free, free] = Hf
            iH = ro_ls ? _lsr_chol2inv(Hf) : _chol2inv(Hf)
            if iH === nothing || any(!isfinite, iH)
                @warn "Error when trying to invert the Hessian."
            else
                vcov_a[free, free] = Matrix(iH)
            end
        end
        ls_extra = nothing
        end
        alpha_hat = copy(a_hat)
        va = vcov_a
        if mZ !== nothing
            _ro = ro_ls
            alpha_hat = _ro ? vec(MvROrder.mm(Matrix{Float64}(mZ), _lsr_col(a_hat))) : mZ * a_hat
            fixd = isnan.(afix) .== false
            if any(fixd)
                va = copy(va); va[fixd, :] .= 0.0; va[:, fixd] .= 0.0
                va = _ro ? MvROrder.mm(MvROrder.mm(Matrix{Float64}(mZ), va), Matrix{Float64}(transpose(mZ))) : mZ * va * mZ'
                va[fixd, :] .= NaN; va[:, fixd] .= NaN
            else
                va = _ro ? MvROrder.mm(MvROrder.mm(Matrix{Float64}(mZ), va), Matrix{Float64}(transpose(mZ))) : mZ * va * mZ'
            end
        end
        # R: warn when an estimate sits at one of its bounds
        if any(alpha_hat .<= amin .+ 10 * eps(Float64)^0.25) || any(alpha_hat .>= amax .- 10 * eps(Float64)^0.25)
            @warn "One or more 'alpha' estimates are (almost) equal to their lower or upper bound.\nTreat results with caution (or consider adjusting 'alpha.min' and/or 'alpha.max')."
        end
        Hmat = H
        q_est = length(free) + (randhet && ls_extra !== nothing && isnan(ls_extra.omega2_arg) ? 1 : 0)
        alpha_fix_v = .!isnan.(afix)
        att_idx = _set_btt(att, q, Z_incl, znames)
        m_alpha = length(att_idx)
        ddf_alpha = test in ("knha", "adhoc", "t") ? k - q : missing
        QS = any(isnan, va[att_idx, att_idx]) ? NaN : (ro_ls ? _lsr_wald(alpha_hat[att_idx], va[att_idx, att_idx]) : _wald_form(alpha_hat[att_idx], va[att_idx, att_idx]))
        se_alpha = sqrt.(diag(va))
        zval_alpha = alpha_hat ./ se_alpha
        if test in ("knha", "adhoc", "t")
            QS /= m_alpha
            QSdf = (m_alpha, ddf_alpha)
            QSp = (k - q) > 0 ? _pf_upper(QS, m_alpha, k - q) : NaN
            pval_alpha = (k - q) > 0 ? [_pt_two_sided(z, k - q) for z in zval_alpha] : fill(NaN, q)
            crit_alpha = (k - q) > 0 ? _qt_upper(alpha_level / 2, k - q) : NaN
        else
            QSdf = (m_alpha, missing)
            QSp = _pchisq_upper(QS, m_alpha)
            pval_alpha = [_pnorm_two_sided(z) for z in zval_alpha]
            crit_alpha = _qnorm_upper(alpha_level / 2)
        end
        ci_lb_alpha = alpha_hat .- crit_alpha .* se_alpha
        ci_ub_alpha = alpha_hat .+ crit_alpha .* se_alpha
        tau2 = link == "log" ? (ro_ls ? MvROrder.lexp.(vec(MvROrder.mm(Matrix{Float64}(Zfull), _lsr_col(alpha_hat)))) : exp.(Zfull * alpha_hat)) : Zfull * alpha_hat
        znames_u = znames
    end
    _isFE(method) && (tau2 = 0.0)

    # ----- model fitting, tests, CIs
    tauk = tau2 isa Number ? fill(float(tau2), k) : tau2
    wi = 1 ./ (vi .+ tauk)
    W = Matrix(Diagonal(wi))
    Mmat = Matrix(Diagonal(vi .+ tauk))
    local beta, vb, RSS_f, RSS_knha
    RSS_f = NaN; RSS_knha = NaN
    if weighted
        if wts === nothing || test in ("knha", "adhoc")
            any(isinf, wi) && throw(ArgumentError("Division by zero when computing the inverse variance weights."))
            if ls_extra !== nothing && optbeta
                # R: beta and vb are not recomputed when optbeta=TRUE (estimated together with alpha)
                beta = ls_extra.beta
                vb = ls_extra.vb
            else
            # rma.ls in R's order (ls_rorder.jl): R's .invcalc() (LINPACK qr, which stops with "singular matrix 'a' in solve" when the
            # weighted model matrix is rank deficient, as happens when tau2 is huge for all but one study) and R's products for beta
            stXWX = ro_ls ? _lsr_invcalc(X, wi) : _invcalc(X, wi)
            # wi .* Y, not W * Y: the zeros off the diagonal of W times an infinite outcome would give NaN, where R's
            # crossprod(X, W) %*% Y gives +-Inf
            beta = ro_ls ? _lsr_beta(stXWX, X, wi, Y) : _wls_beta(stXWX, X, wi, Y)
            vb = stXWX
            end
            RSS_f = ro_ls ? _lsr_rss(yi, X, beta, wi) : sum(wi .* (yi .- X * beta) .^ 2)
            RSS_knha = RSS_f
        end
        if wts !== nothing
            A = Matrix(Diagonal(wts))
            stXAX = _invcalc(X, wts)
            beta = _wls_beta(stXAX, X, wts, Y)
            vb = stXAX * X' * A * Mmat * A * X * stXAX
            RSS_f = sum(wi .* (yi .- X * beta) .^ 2)
        end
        if test in ("knha", "adhoc")
            isnan(RSS_knha) && throw(ErrorException("missing value where TRUE/FALSE needed"))   # R: if (NA <= eps)
            s2w = RSS_knha <= eps(Float64) ? 0.0 : RSS_knha / (k - p)
        end
    else
        stXX = _invcalc(X, ones(k))
        beta = stXX * (X' * Y)
        vb = (stXX * X') * Mmat * X * stXX
        RSS_f = sum(wi .* (yi .- X * beta) .^ 2)
        if test in ("knha", "adhoc")
            any(isinf, wi) && throw(ArgumentError("Division by zero when computing the inverse variance weights."))
            stXWX = _invcalc(X, wi)
            beta_knha = stXWX * (X' * (wi .* Y))
            RSS_knha = sum(wi .* (yi .- X * beta_knha) .^ 2)
            isnan(RSS_knha) && throw(ErrorException("missing value where TRUE/FALSE needed"))   # R: if (NA <= eps)
            s2w = RSS_knha <= eps(Float64) ? 0.0 : RSS_knha / (k - p)
        end
    end
    test == "adhoc" && (s2w = max(s2w, 1.0))
    vb = s2w .* vb
    beta = vec(beta)

    ddf = test in ("knha", "adhoc", "t") ? (dfs === nothing ? k - p : Int(dfs)) : missing
    QM = any(isnan, vb[btt, btt]) ? NaN : (ro_ls ? _lsr_wald(beta[btt], vb[btt, btt]) : _wald_form(beta[btt], vb[btt, btt]))
    se = sqrt.(diag(vb))
    zval = beta ./ se
    if test in ("knha", "adhoc", "t")
        QM = QM / m
        QMdf = (m, ddf)
        QMp = ddf > 0 ? _pf_upper(QM, m, ddf) : NaN
        pval = ddf > 0 ? [_pt_two_sided(z, ddf) for z in zval] : fill(NaN, p)
        crit = ddf > 0 ? _qt_upper(alpha_level / 2, ddf) : NaN
    else
        QMdf = (m, missing)
        QMp = _pchisq_upper(QM, m)
        pval = [_pnorm_two_sided(z) for z in zval]
        crit = _qnorm_upper(alpha_level / 2)
    end
    ci_lb = beta .- crit .* se
    ci_ub = beta .+ crit .* se

    # ----- heterogeneity test
    vt = NaN
    if allvipos
        if k > p
            wf = 1 ./ vi
            Wfe = Matrix(Diagonal(wf))
            stXWX = _invcalc(X, wf)
            Pq = Wfe - Wfe * X * stXWX * X' * Wfe
            QE = max(0.0, Ymc' * Pq * Ymc)
            QEp = _pchisq_upper(QE, k - p)
            i2def in ("1", "2") || throw(ErrorException("object 'vt' not found"))
            vt = i2def == "1" ? (k - p) / _tr(Pq) : 1 / _r_mean(Float64.(vec(wf)))
            if _isFE(method)
                I2 = max(0.0, 100 * (QE - (k - p)) / QE)
                H2 = QE / (k - p)
            else
                I2 = 100 .* tau2 ./ (vt .+ tau2)
                H2 = tau2 ./ vt .+ 1
            end
        else
            QE = 0.0; QEp = 1.0; I2 = 0.0; H2 = 1.0; vt = 0.0
        end
    else
        vi0 || @warn "Cannot compute $(int_only ? "Q" : "QE")-test, I^2, or H^2 when there are non-positive sampling variances in the data."
    end

    # ----- fit statistics
    parms = if isls
        (ls_extra !== nothing && optbeta ? count(isnan, ls_extra.beta_arg) : p) + q_est
    else
        p + (_isFE(method) || tau2_fix ? 0 : 1)
    end
    ll_ML = -k / 2 * log(2π) - sum(log.(vi .+ tauk)) / 2 - RSS_f / 2
    ll_REML = -(k - p) / 2 * log(2π) + (con[:REMLf] ? logdet(Symmetric(X' * X)) / 2 : 0.0) -
              sum(log.(vi .+ tauk)) / 2 - logdet(Symmetric(X' * W * X)) / 2 - RSS_f / 2
    if ro_ls && weighted && wts === nothing && !(ls_extra !== nothing && optbeta)
        ll_ML, ll_REML = _lsr_fit_ll(vi, X, tauk, wi, RSS_f, con[:REMLf])   # R's order, as in the objective
    end
    if randhet && ls_extra !== nothing      # R: ll.ML <- -opt.res$value; ll.REML <- NA
        ll_ML = -ls_extra.value
        ll_REML = NaN
    end
    dev_ML = k > p ? (allvipos ? -2 * (ll_ML - sum(logpdf.(Normal.(yi, sqrt.(vi)), yi))) : -2 * ll_ML) : 0.0
    AIC_ML = -2 * ll_ML + 2 * parms
    BIC_ML = -2 * ll_ML + parms * log(k)
    AICc_ML = -2 * ll_ML + 2 * parms * max(k, parms + 2) / (max(k, parms + 2) - parms - 1)
    dev_REML = -2 * (ll_REML - 0)
    AIC_REML = -2 * ll_REML + 2 * parms
    BIC_REML = -2 * ll_REML + parms * log(k - p)
    AICc_REML = -2 * ll_REML + 2 * parms * max(k - p, parms + 2) / (max(k - p, parms + 2) - parms - 1)
    fit_stats = (ML=[ll_ML, dev_ML, AIC_ML, BIC_ML, AICc_ML], REML=[ll_REML, dev_REML, AIC_REML, BIC_REML, AICc_REML])

    # ----- pseudo R^2
    R2 = nothing
    nested_in_int = rank(hcat(X, ones(k))) == max(rank(X), 1)
    if !isls && !int_only && nested_in_int && !skipr2
        if _isFE(method)
            if var(yi) == 0
                R2 = 0.0
            else
                # R: summary(lm(yi ~ X, weights=...)); lm stops for an infinite outcome (a NaN one is a missing study)
                any(!isfinite, yi) && throw(ErrorException("error in evaluating the argument 'object' in selecting a method for function 'summary': NA/NaN/Inf in 'y'"))
                wl = weighted ? (wts === nothing ? 1 ./ vi : wts) : ones(k)
                R2 = max(0.0, 100 * _adj_r2(yi, X, wl))
            end
        else
            r2def in ("1", "1v", "3", "3v", "5", "6", "7", "8", "2", "2v", "4", "4w") || throw(ErrorException("object 'R2' not found"))
            Xb = X * beta
            vXb = _r_var(Float64.(vec(Xb)))
            vbar = 1 / _r_mean(Float64.(vec(1 ./ vi)))
            R2raw = NaN
            if r2def in ("1", "1v", "3", "3v", "5", "6", "7", "8")
                res0 = try
                    with_logger(NullLogger()) do
                        rma_uni(yi, vi; weights=wts, method=method, weighted=weighted, test=test, control=con, skipr2=true,
                                verbose=vlev > 0)
                    end
                catch
                    nothing
                end
                if res0 !== nothing
                    tau2_RE = res0.tau2
                    if tau2_RE == 0 && r2def in ("1", "3")
                        R2raw = 0.0
                    else
                        ml = method == "ML"
                        ll0 = ml ? res0.fit_stats.ML[1] : res0.fit_stats.REML[1]
                        ll1 = ml ? ll_ML : ll_REML
                        lls = ((ml ? dev_ML : dev_REML) + 2 * ll1) / 2
                        R2raw = r2def == "1" ? (tau2_RE - tau2) / tau2_RE :
                                r2def == "1v" ? (tau2_RE - tau2) / (tau2_RE + vbar) :
                                r2def == "3" ? vXb / tau2_RE :
                                r2def == "3v" ? vXb / (tau2_RE + vbar) :
                                r2def == "5" ? 1 - ll1 / ll0 :
                                r2def == "6" ? 1 - (exp(ll0) / exp(ll1))^(2 / k) :
                                r2def == "7" ? (1 - (exp(ll0) / exp(ll1))^(2 / k)) / (1 - exp(ll0)^(2 / k)) :
                                (ll1 - ll0) / (lls - ll0)
                    end
                end
            elseif r2def == "2"
                R2raw = vXb / (vXb + tau2)
            elseif r2def == "2v"
                R2raw = vXb / (vXb + tau2 + vbar)
            elseif r2def == "4"
                R2raw = (sum((yi .- mean(yi)) .* (Xb .- mean(Xb))))^2 / (sum((yi .- mean(yi)) .^ 2) * sum((Xb .- mean(Xb)) .^ 2))
            else  # "4w": squared weighted correlation
                w = wts === nothing ? 1 ./ (vi .+ tau2) : wts
                mw = sum(w .* yi) / sum(w); mx = sum(w .* Xb) / sum(w)
                R2raw = (sum(w .* (yi .- mw) .* (Xb .- mx)))^2 / (sum(w .* (yi .- mw) .^ 2) * sum(w .* (Xb .- mx) .^ 2))
            end
            R2 = isnan(R2raw) ? missing : max(0.0, 100 * R2raw)
        end
    end

    scalar_or_vec(x) = x isa Number ? _na(x) : x
    uni = RmaUni(beta, se, zval, pval, ci_lb, ci_ub, vb,
                 tau2 isa Number ? float(tau2) : tau2, _na(se_tau2), tau2_fix,
                 scalar_or_vec(I2), scalar_or_vec(H2), R2, _na(vt),
                 _na(QE), _na(QEp), _na(QM), QMdf, _na(QMp),
                 k, k_f, k_all, p, parms, int_only, int_incl, intercept, allvipos, collect(Bool, coef_na),
                 yi, vi, X, wts, yi_f, vi_f, X_f, wts_f,
                 tau2 isa Number ? float(tau2) : (let t = fill(NaN, k_f); t[not_na] = tau2; t end),
                 Mmat, collect(Bool, not_na), ids, slabv, measure, method, model, weighted, test, ddf, s2w, btt, m,
                 alpha_level, con, user_control, fit_stats, xnames, slab === nothing, nothing)
    vlev > 1 && _verbose_msg("Preparing the output ...")
    vlev > 0 && print(stdout, "\n")            # R: if (verbose) cat("\n")
    if isls
        return RmaLs(uni, alpha_hat, va, se_alpha, zval_alpha, pval_alpha, ci_lb_alpha, ci_ub_alpha, _na(QS), QSdf, _na(QSp),
                     q, att_idx, m_alpha, ddf_alpha, Zfull, Zfull_f, Z_incl, link, znames_u, Hmat, alpha_fix_v,
                     ls_extra === nothing ? false : optbeta, ls_extra === nothing ? false : randhet,
                     ls_extra === nothing ? NaN : ls_extra.omega2, ls_extra === nothing ? NaN : ls_extra.se_omega2,
                     ls_extra === nothing ? NaN : ls_extra.ci_lb_omega2, ls_extra === nothing ? NaN : ls_extra.ci_ub_omega2,
                     ls_extra === nothing ? Bool[] : .!isnan.(ls_extra.beta_arg),
                     ls_extra === nothing ? Matrix{Float64}(undef, 0, 0) : ls_extra.vcovmat)
    end
    return uni
end

"R's `rma` is `rma.uni`."
const rma = rma_uni

# ---------------------------------------------------------------- helpers used above

# .QE.func(): RSS of the (centred) outcomes under tau^2 = tau2val
function _QE_func(tau2val, Y, vi, X, k)
    _negmarg(tau2val, vi) && throw(ArgumentError("Some marginal variances are negative."))
    w = 1 ./ (vi .+ tau2val)
    W = Matrix(Diagonal(w))
    stXWX = _invcalc(X, w)
    P = W - W * X * stXWX * X' * W
    return Y' * P * Y
end

# -1 x log-likelihood of the location-scale model (log link, optbeta = FALSE)
function _ll_rma_ls(alpha, yi, vi, X, Z, reml, REMLf, tau2_min, tau2_max)
    k, p = size(X)
    tau2 = exp.(Z * alpha)
    if any(isnan, tau2) || any(<(tau2_min), tau2) || any(>(tau2_max), tau2)
        return Inf
    end
    wi = 1 ./ (vi .+ tau2)
    stXWX = try
        _invcalc(X, wi)
    catch
        return Inf
    end
    beta = stXWX * (X' * (wi .* yi))
    RSS = sum(wi .* (yi .- X * beta) .^ 2)
    if !reml
        ll = -k / 2 * log(2π) - sum(log.(vi .+ tau2)) / 2 - RSS / 2
    else
        ll = -(k - p) / 2 * log(2π) + (REMLf ? logdet(Symmetric(X' * X)) / 2 : 0.0) -
             sum(log.(vi .+ tau2)) / 2 - logdet(Symmetric(X' * Diagonal(wi) * X)) / 2 - RSS / 2
    end
    return -ll
end

# analytic gradient of -ll with respect to alpha
function _ll_rma_ls_grad(alpha, yi, vi, X, Z, reml)
    tau2 = exp.(Z * alpha)
    wi = 1 ./ (vi .+ tau2)
    W = Diagonal(wi)
    stXWX = _invcalc(X, wi)
    if reml
        P = Matrix(W) - W * X * stXWX * X' * W
        Py = P * yi
        dll_dtau2 = -0.5 .* (diag(P) .- Py .^ 2)
    else
        beta = stXWX * (X' * (wi .* yi))
        r = wi .* (yi .- X * beta)
        dll_dtau2 = -0.5 .* (wi .- r .^ 2)
    end
    return -(Z' * (dll_dtau2 .* tau2))
end

# summary(lm(yi ~ X, weights = w))$adj.r.squared
function _adj_r2(y, X, w)
    A = hcat(ones(length(y)), X)
    A = A[:, .!_redundant(A)]
    n = length(y)
    sw = sqrt.(w)
    coef = (sw .* A) \ (sw .* y)
    fit = A * coef
    res = y .- fit
    rss = sum(w .* res .^ 2)
    fm = sum(w .* fit) / sum(w)
    mss = sum(w .* (fit .- fm) .^ 2)
    r2 = mss / (mss + rss)
    rdf = n - size(A, 2)
    return 1 - (1 - r2) * ((n - 1) / rdf)
end

