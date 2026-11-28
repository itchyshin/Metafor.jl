# SPDX-License-Identifier: GPL-2.0-or-later
#
# Slice S2: rma_uni() (= rma()), the univariate / meta-regression / location-scale model.
# Ported from metafor R/rma.uni.r (5.3-4), Copyright (C) Wolfgang Viechtbauer.
# NA is carried as NaN in vectors/matrices; scalar summary statistics use `missing` for NA.

using Logging: with_logger, NullLogger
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
    slab::Vector{String}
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
end

# R fields that are aliases of stored ones (W2): k.eff = k, p.eff = p, ddf = dfs
function Base.getproperty(x::RmaUni, s::Symbol)
    s === :k_eff && return getfield(x, :k)
    s === :p_eff && return getfield(x, :p)
    s === :ddf && return getfield(x, :dfs)
    return getfield(x, s)
end
Base.propertynames(x::RmaUni, private::Bool=false) = (fieldnames(RmaUni)..., :k_eff, :p_eff, :ddf)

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
    alpha_fix::Vector{Bool}      # W2: which alpha were fixed by the user (R: x$alpha.fix)
end

function Base.getproperty(x::RmaLs, s::Symbol)
    s in fieldnames(RmaLs) ? getfield(x, s) : getproperty(getfield(x, :uni), s)
end
Base.propertynames(x::RmaLs, private::Bool=false) = (fieldnames(RmaLs)..., propertynames(getfield(x, :uni), private)...)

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
        elseif isdigit(c) || (c == '.' && i < n && isdigit(s[nextind(s, i)]))
            m = match(r"^(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", SubString(s, i))
            push!(toks, parse(Float64, m.match)); i += length(m.match)
        elseif isletter(c) || c == '.' || c == '_'
            j = i
            while j <= n && (isletter(s[j]) || isdigit(s[j]) || s[j] in "._")
                j = nextind(s, j)
            end
            push!(toks, String(s[i:prevind(s, j)])); i = j
        elseif c in "+-*/^:(),=~"
            push!(toks, string(c)); i = nextind(s, i)
        else
            throw(NotImplementedInPort("Formula character '$c' is not supported."))
        end
    end
    return toks
end

const _F_PREC = Dict("+" => 1, "-" => 1, "*" => 2, "/" => 2, ":" => 3, "^" => 4)

mutable struct _FParser
    t::Vector{Any}
    i::Int
end
_fpeek(p::_FParser) = p.i <= length(p.t) ? p.t[p.i] : nothing

function _f_atom(p::_FParser)
    t = _fpeek(p); p.i += 1
    if t isa Float64
        return t
    elseif t == "("
        e = _f_expr(p, 0)
        _fpeek(p) == ")" || throw(ArgumentError("Invalid formula: missing ')'."))
        p.i += 1
        return (:paren, e)
    elseif t == "-" || t == "+"
        return (:un, t, _f_expr(p, 4))
    elseif t isa String && !(t in ("+", "-", "*", "/", "^", ":", ")", ",", "=", "~"))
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
        p.i += 1
        rhs = _f_expr(p, op == "^" ? pr - 1 : pr)      # ^ is right-associative
        lhs = (:bin, op, lhs, rhs)
    end
    return lhs
end

# R-style deparse of the parse tree
function _f_deparse(n)
    if n isa Float64
        return isinteger(n) && abs(n) < 1e15 ? string(Int(n)) : string(n)
    elseif n isa String
        return n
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
        sp = op in ("+", "-", "*") ? " " : ""
        return _f_deparse(n[3]) * sp * op * sp * _f_deparse(n[4])
    end
end

# formula tree -> (terms (each a Vector of atom nodes), intercept flag or nothing)
function _f_terms(n)
    if n isa Float64
        return Vector{Any}[], n != 0
    elseif n isa Tuple && n[1] === :paren
        return _f_terms(n[2])
    elseif n isa Tuple && n[1] === :bin && n[2] == "+"
        tl, il = _f_terms(n[3]); tr, ir = _f_terms(n[4])
        return _f_uniq(vcat(tl, tr)), (ir !== nothing ? ir : il)
    elseif n isa Tuple && n[1] === :bin && n[2] == "-"
        tl, il = _f_terms(n[3])
        if n[4] isa Float64
            return tl, n[4] == 1 ? false : (n[4] == 0 ? true : il)
        end
        tr, _ = _f_terms(n[4])
        keys_r = Set(_f_tkey.(tr))
        return [t for t in tl if !(_f_tkey(t) in keys_r)], il
    elseif n isa Tuple && n[1] === :bin && n[2] == "*"
        tl, _ = _f_terms(n[3]); tr, _ = _f_terms(n[4])
        return _f_uniq(vcat(tl, tr, [_f_merge(a, b) for a in tl for b in tr])), nothing
    elseif n isa Tuple && n[1] === :bin && n[2] == ":"
        tl, _ = _f_terms(n[3]); tr, _ = _f_terms(n[4])
        return _f_uniq([_f_merge(a, b) for a in tl for b in tr]), nothing
    elseif n isa Tuple && n[1] === :bin && n[2] == "^" && n[3] isa Tuple && n[3][1] === :paren && n[4] isa Float64
        tl, _ = _f_terms(n[3]); out = tl
        for _ in 2:Int(n[4]); out = _f_uniq(vcat(out, [_f_merge(a, b) for a in out for b in tl])); end
        return out, nothing
    else
        return Vector{Any}[Any[n]], nothing
    end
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

# numeric evaluation of an expression tree (columns of `data`); NA = NaN
function _f_eval(n, data, k)
    if n isa Float64
        return fill(n, k)
    elseif n isa String
        return _f_col(n, data)
    elseif n[1] === :paren
        return _f_eval(n[2], data, k)
    elseif n[1] === :un
        v = _f_eval(n[3], data, k); return n[2] == "-" ? -v : v
    elseif n[1] === :call
        f = n[2]
        f in ("log", "exp", "sqrt", "abs", "log10", "log2") || throw(NotImplementedInPort("Function '$f' in a formula is not supported."))
        fn = Dict("log" => log, "exp" => exp, "sqrt" => sqrt, "abs" => abs, "log10" => log10, "log2" => log2)[f]
        return Float64[x < 0 && f in ("log", "sqrt", "log10", "log2") ? NaN : fn(x) for x in _f_eval(n[3][1], data, k)]
    else
        a = _f_eval(n[3], data, k); b = _f_eval(n[4], data, k); op = n[2]
        return op == "+" ? a .+ b : op == "-" ? a .- b : op == "*" ? a .* b : op == "/" ? a ./ b :
               op == "^" ? a .^ b : throw(NotImplementedInPort("Operator '$op' inside I() is not supported."))
    end
end

function _f_col(v::String, data)
    data === nothing && throw(ArgumentError("A formula was specified but no 'data' were supplied."))
    col = try
        data[Symbol(v)]
    catch
        throw(ArgumentError("Variable '$v' not found in 'data'."))
    end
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
        if !isempty(nonmiss) && all(x -> x isa Bool, nonmiss)
            return [_numcol(col)], [n * "TRUE"], false
        elseif all(x -> x isa Real, nonmiss)
            return [_numcol(col)], [n], false
        else
            return _f_factor(col, n, full)
        end
    elseif n isa Tuple && n[1] === :call && n[2] in ("factor", "as.factor")
        a = n[3][1]
        a isa String || throw(NotImplementedInPort("factor() of an expression is not supported."))
        col = data[Symbol(a)]
        return _f_factor(col, n[2] * "(" * a * ")", full; asnum=true)
    elseif n isa Tuple && n[1] === :call && n[2] == "poly"
        x = _f_eval(n[3][1], data, k)
        deg = n[3][2] isa Float64 ? Int(n[3][2]) : throw(NotImplementedInPort("poly() needs a numeric degree."))
        raw = any(a -> a isa Tuple && a[1] === :named && a[2] == "raw" && a[3] in ("TRUE", "T"), n[3])
        nm = _f_deparse(n)
        if raw
            return [x .^ j for j in 1:deg], [nm * string(j) for j in 1:deg], false
        end
        any(isnan, x) && return [fill(NaN, k) for _ in 1:deg], [nm * string(j) for j in 1:deg], false
        xc = x .- mean(x)
        B = hcat([xc .^ j for j in 0:deg]...)
        Q = Matrix{Float64}(undef, k, deg + 1)
        for j in 1:deg+1
            v = copy(B[:, j])
            for l in 1:j-1
                v .-= dot(Q[:, l], v) .* Q[:, l]
            end
            for l in 1:j-1                           # second pass for numerical safety
                v .-= dot(Q[:, l], v) .* Q[:, l]
            end
            Q[:, j] = v ./ norm(v)
        end
        return [Q[:, j+1] for j in 1:deg], [nm * string(j) for j in 1:deg], false
    else
        # I(expr) or a function call such as log(x)
        inner = n isa Tuple && n[1] === :call && n[2] == "I" ? n[3][1] : n
        return [_f_eval(inner, data, k)], [_f_deparse(n)], false
    end
end

function _f_factor(col, label, full; asnum=false)
    nonmiss = [x for x in col if !ismissing(x)]
    lv = asnum && all(x -> x isa Real, nonmiss) ? [_rnum_lv(x) for x in sort(unique(Float64.(nonmiss)))] : sort(unique(string.(nonmiss)))
    keyf(x) = asnum && x isa Real ? _rnum_lv(Float64(x)) : string(x)
    use = full ? lv : lv[2:end]
    return [Float64[ismissing(x) ? NaN : (keyf(x) == l ? 1.0 : 0.0) for x in col] for l in use], [label * l for l in use], true
end
_rnum_lv(x) = isinteger(x) ? string(Int(x)) : string(x)

"""
    _formula_matrix(f, data) -> (M, names, has_intercept)

model.matrix() of a one-sided formula: `+`, `-`, `*`, `:`, `(`, `0`/`1`/`-1` for the intercept, `I()`, `log()`, `exp()`,
`sqrt()`, `abs()`, `poly(x, n[, raw = TRUE])`, `factor()`. Treatment-coded categoricals (levels sorted alphabetically,
first = reference), `Bool` columns coded 0/1 (name `<var>TRUE`). `.` raises `NotImplementedInPort`.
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
    intercept = ic === nothing ? true : ic
    # the sign of an explicit 0 / -1 is handled in _f_terms; a bare "+ 0" gives ic == false
    sort!(terms; by=length, alg=MergeSort)             # R orders terms by interaction degree
    k = length(_first_col(data))
    cols = Vector{Vector{Float64}}(); names = String[]
    first_factor_done = false
    for t in terms
        vars = []
        for a in t
            isfac_main = length(t) == 1 && !intercept && !first_factor_done
            cs, ns, isf = _f_var(a, data, k; full=isfac_main)
            isf && length(t) == 1 && (first_factor_done = true)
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
    isempty(cols) && throw(ArgumentError("Empty model matrix."))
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
    if spec isa AbstractVector
        any(x -> x isa AbstractString || x isa Symbol, spec) && throw(ArgumentError("The model matrix contains character variables."))
        return reshape(_numcol(spec), :, 1), ["mods"], false, false
    end
    if spec isa AbstractMatrix
        any(x -> x isa AbstractString || x isa Symbol, spec) && throw(ArgumentError("The model matrix contains character variables."))
        M = Float64[ismissing(x) ? NaN : float(x) for x in spec]
        return M, ["X$j" for j in 1:size(M, 2)], false, false
    end
    throw(ArgumentError("Unsupported specification for 'mods'/'scale'."))
end

function _set_btt(btt, p, int_incl, Xnames)
    if btt === nothing
        return p > 1 ? (int_incl ? collect(2:p) : collect(1:p)) : [1]
    end
    if btt isa AbstractString
        r = findall(n -> occursin(btt, n), Xnames)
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

function _subset_idx(subset, k)
    if eltype(subset) <: Bool
        length(subset) == k || throw(ArgumentError("Length of 'subset' does not match the data."))
        return findall(subset)
    end
    s = collect(Int, subset)
    any(<(0), s) ? [i for i in 1:k if !(-i in s)] : s
end

_ctrl_dict(c) = c === nothing ? Dict{Symbol,Any}() :
    Dict{Symbol,Any}(Symbol(replace(String(k), "." => "_")) => v for (k, v) in pairs(c))

# ---------------------------------------------------------------- GENQM helpers

# CompQuadForm::farebrother(q, lambda): P(sum(lambda_i * chisq_1) > q) by Ruben's series with beta = min(lambda)
# (Farebrother 1984, mode = 1, eps = 1e-16, maxit = 100000); all lambda must be positive.
function _farebrother(q, lambda)
    m = length(lambda)
    beta = minimum(lambda)
    a = [prod(sqrt(beta / l) for l in lambda)]       # a_0
    gam = 1 .- beta ./ lambda
    g = Float64[]                                    # g_r = sum (1 - beta/lambda)^r
    total = a[1]
    surv = a[1] * _pchisq_upper(q / beta, m)
    j = 0
    while 1 - total > 1e-16 && j < 100000
        j += 1
        aprev = length(a) > 1 ? a[end] : 1.0
        push!(g, sum(gam .^ j))
        aj = sum(g[j-r] * a[r+1] for r in 0:j-1) / (2j)
        push!(a, aj)
        total += aj
        surv += aj * _pchisq_upper(q / beta, m + 2j)
        (aj < 1e-18 && j > 5 * m) && break      # terms have decayed: the remaining sum is below double precision
    end
    return surv
end

# R: .GENQ.func(): objective for the median-unbiased generalised Q estimator (and for confint with method = "GENQ")
function _genq_func(tau2val, P, vi, Q, level, k, p, getlower)
    any(tau2val .+ vi .< 0) && throw(ErrorException("Some marginal variances are negative."))
    S = Diagonal(sqrt.(vi .+ tau2val))
    lam = eigvals(Symmetric(S * P * S))              # ascending; R keeps the k - p largest
    Qq = _farebrother(Q, lam[end-(k-p)+1:end])
    return getlower ? Qq - level : (1 - Qq) - level
end

# ---------------------------------------------------------------- rma_uni

"""
    rma_uni(yi, vi; sei, weights, mods, scale, data, slab, subset, method="REML", weighted=true,
            test="z", level=95, btt, att, tau2, intercept=true, control, knha, dfs, skipr2=false,
            i2def="1", r2def="1", link="log") -> RmaUni | RmaLs

Port of R's `rma.uni()`. `rma` is an alias. `yi`/`vi` may contain `missing`; `yi` may also be an
[`Escalc`](@ref). `mods`/`scale` may be a vector, a matrix, a `NamedTuple` of numeric columns,
or a formula string such as `"~ ablat + alloc"` (with `data=` a `NamedTuple`). Without a formula,
`intercept=true` adds an intercept column. `control` is a `NamedTuple` or `Dict` with R's names
(`threshold`, `maxiter`, `tol`, `tau2_init`, `tau2_min`, `tau2_max`, `stepadj`, `evtol`, `REMLf`,
`ll0check`; `.` and `_` are interchangeable; no partial matching).

Methods: FE/EE/CE, HS, HSk, HE (CO, VC), DL, DLIT, GENQ (needs `weights`), SJ, SJIT, PM (MP), PMM,
ML, REML, EB. `GENQM` and options `optbeta`, `randhet`, fixed `alpha`, infinite `tau2` raise
[`NotImplementedInPort`](@ref).
"""
function rma_uni(yi=nothing, vi=nothing; sei=nothing, weights=nothing, mods=nothing, scale=nothing, data=nothing,
                 slab=nothing, subset=nothing, method="REML", weighted::Bool=true, test="z", level=95,
                 btt=nothing, att=nothing, tau2=nothing, intercept::Bool=true, control=nothing,
                 verbose=false, knha=nothing, dfs=nothing, skipr2::Bool=false, i2def="1", r2def="1",
                 link="log", measure="GEN", optbeta::Bool=false, randhet::Bool=false, alpha=nothing,
                 skiphes::Bool=false, digits=nothing, _alpha_at=nothing, kwargs...)
    # R: .chkdots(): arguments that rma.uni() does not know are disregarded with a warning
    _ESC_ARGS = (:ai, :bi, :ci, :di, :n1i, :n2i, :x1i, :x2i, :t1i, :t2i, :m1i, :m2i, :sd1i, :sd2i, :xi, :mi, :ri, :ti,
                 :fi, :pi, :sdi, :r2i, :mini, :maxi, :ni, :add, :to, :drop00, :vtype, :correct, :cutoff, :onlyo1, :addyi, :addvi)
    esc_kw = Dict{Symbol,Any}(k => v for (k, v) in kwargs if k in _ESC_ARGS)
    for (k, _) in kwargs
        (k in _ESC_ARGS || k in (:beta, :abbrev, :time, :outlist, :retopt, :omega2, :pleasedonotreportI2thankyouverymuch)) ||
            @warn "Extra argument ('$k') disregarded."
    end
    method isa AbstractVector && (method = method[1])      # R: only method[1] is used
    method = String(method)
    test = lowercase(String(test))
    knha === false && (test = "z")
    knha === true && (test = "knha")
    test == "hksj" && (test = "knha")
    test in ("z", "t", "knha", "adhoc") || throw(ArgumentError("Unknown option specified for the 'test' argument."))
    method in _METHODS || throw(ArgumentError("Unknown 'method' specified."))
    (measure isa AbstractString && (measure == "GEN" || measure in _MEASURES_R)) || throw(ArgumentError("Unknown 'measure' specified."))
    (optbeta || randhet) && throw(NotImplementedInPort("optbeta/randhet are not ported."))
    # R: 'beta' (fixed location coefficients) is only used together with optbeta = TRUE, which is not ported; otherwise ignored
    link in ("log", "identity") || throw(ArgumentError("Unknown 'link' specified."))
    link == "identity" && throw(NotImplementedInPort("link='identity' (needs constrained optimisation) is not ported."))
    model = scale === nothing ? "rma.uni" : "rma.ls"
    isls = model == "rma.ls"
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
    if yi isa Escalc
        measure == "GEN" && (measure = yi.measure)
        vi === nothing && (vi = yi.vi)
        yi = yi.yi
    end
    yi = _tovec(yi)
    k_all = esc_presubset ? k_before : length(yi)
    length(yi) == k_all || esc_presubset || throw(ArgumentError("Length of 'yi' and 'vi' (or 'sei') is not the same."))
    if vi === nothing
        sei === nothing && throw(ArgumentError("Must specify 'vi' or 'sei' argument."))
        vi = _tovec(sei) .^ 2
    else
        vi = _tovec(vi)
    end
    length(vi) == 1 && (vi = fill(vi[1], length(yi)))
    length(vi) == length(yi) || throw(ArgumentError("Length of 'yi' and 'vi' (or 'sei') is not the same."))
    vi0 = all(x -> isnan(x) || x == 0, vi)
    wts = weights === nothing ? nothing : _tovec(weights)
    if wts !== nothing
        length(wts) == 1 && (wts = fill(wts[1], k_all))
        length(wts) == k_all || throw(ArgumentError("Length of 'yi' and 'weights' are not the same."))
        any(x -> x < 0, filter(!isnan, wts)) && throw(ArgumentError("Negative weights are not allowed."))
        any(isinf, wts) && throw(ArgumentError("Infinite weights are not allowed."))
    end

    # ----- moderators and scale model
    modsM, modnames, mods_formula, _ = _design(mods, data, k_all)
    if modsM !== nothing && size(modsM, 1) != k_all
        throw(ArgumentError("Number of rows in the model matrix ($(size(modsM, 1))) does not match the length of the outcome vector ($k_all)."))
    end
    mods_formula && (intercept = false)
    Zm, znames, _, _ = _design(scale, data, k_all)
    if isls
        Zm === nothing && throw(ArgumentError("Empty scale model."))
        size(Zm, 1) == k_all || throw(ArgumentError("Number of rows in the model matrix specified via the 'scale' argument ($(size(Zm, 1))) does not match the length of the outcome vector ($k_all)."))
    end
    if slab !== nothing
        any(ismissing, slab) && throw(ArgumentError("NAs in study labels."))
        length(slab) == k_all || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the dataset ($k_all)."))
    end
    slabv = slab === nothing ? string.(1:k_all) : string.(slab)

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
    allunique(slabv) || (slabv = _make_unique(slabv))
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
    xnames = _make_unique(xnames)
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
    con = Dict{Symbol,Any}(:verbose => false, :evtol => 1e-7, :REMLf => true,
                           :tau2_init => nothing, :tau2_min => 0.0, :tau2_max => 100.0,
                           :threshold => 1e-5, :tol => eps(Float64)^0.25, :ll0check => true,
                           :maxiter => 100, :stepadj => 1.0)
    con[:tau2_max] = max(con[:tau2_max], 10 * _mad(yi)^2)
    for (kk, vv) in user_control
        haskey(con, kk) && (con[kk] = vv)
    end
    if con[:tau2_min] < 0 && con[:tau2_min] < -minimum(vi)
        con[:tau2_min] = -minimum(vi)
        @warn "Value of 'tau2.min' constrained to -min(vi) = $(-minimum(vi))."
    end
    _chkpd(X' * X; tol=con[:evtol]) || throw(ArgumentError("Model matrix not of full rank. Cannot fit model."))
    vimaxmin = maximum(vi) / minimum(vi)
    isfinite(vimaxmin) && vimaxmin >= 1 / con[:evtol] &&
        @warn "Ratio of largest to smallest sampling variance extremely large. May not be able to obtain stable results."

    se_tau2 = NaN; I2 = NaN; H2 = NaN; QE = NaN; QEp = NaN; s2w = 1.0
    alpha_level = _level(level)
    Y = yi
    ymci = yi .- mean(yi)
    Ymc = ymci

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
            tau2_fix || (tau2e = 0.0)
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
                iter += 1
                old2 = tau2e
                wi = 1 ./ (vi .+ tau2e)
                any(tau2e .+ vi .< 0) && throw(ArgumentError("Some marginal variances are negative."))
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
            tau2_0 = con[:tau2_init] === nothing ? var(ymci; corrected=false) : float(con[:tau2_init])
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
            tau2e = con[:tau2_init] === nothing ? var(ymci; corrected=false) : float(con[:tau2_init])
            tau2_0 = tau2e
            change = con[:threshold] + 1; iter = 0; conv = true
            while change > con[:threshold]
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
            target = meth == "PMM" ? quantile(Chisq(kp), 0.5) : float(kp)
            if !tau2_fix
                if _QE_func(con[:tau2_min], Ymc, vi, X, k) < target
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
                iter += 1
                old2 = tau2e
                wi = 1 ./ (vi .+ tau2e)
                any(tau2e .+ vi .< 0) && throw(ArgumentError("Some marginal variances are negative."))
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
                while tau2e + adj < con[:tau2_min]
                    adj /= 2
                end
                tau2e = tau2_fix ? tau2_arg : tau2e + adj
                change = abs(old2 - tau2e)
                if iter > con[:maxiter]
                    conv = false; break
                end
            end
            conv || throw(ErrorException("Fisher scoring algorithm did not converge. See 'help(rma)' for possible remedies."))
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
            any(tau2e .+ vi .< 0) && throw(ArgumentError("Some marginal variances are negative."))
            any(isinf, wi) && throw(ArgumentError("Division by zero when computing the inverse variance weights."))
            W = Matrix(Diagonal(wi))
            stXWX = _invcalc(X, wi)
            P = W - W * X * stXWX * X' * W
        end

        tau2e = max(con[:tau2_min], tau2e)
        !isnan(tau2e) && any(tau2e .+ vi .< 0) && throw(ArgumentError("Some marginal variances are negative."))

        mt = max(tau2e, 0.0)
        if meth == "HS"
            se_tau2 = sqrt(1 / sum(wi)^2 * (2 * kp + 4 * mt * _tr(P) + 2 * mt^2 * sum(P .* P)))
        elseif meth == "HSk"
            se_tau2 = k / kp * sqrt(1 / sum(wi)^2 * (2 * kp + 4 * mt * _tr(P) + 2 * mt^2 * sum(P .* P)))
        elseif meth in ("HE", "CO", "VC")
            se_tau2 = sqrt(1 / kp^2 * (2 * sum(PV .* PV') + 4 * mt * trPV + 2 * mt^2 * kp))
        elseif meth == "DL"
            se_tau2 = sqrt(1 / trP^2 * (2 * kp + 4 * mt * trP + 2 * mt^2 * sum(P .* P)))
        elseif meth in ("GENQ", "GENQM")
            se_tau2 = sqrt(1 / trP^2 * (2 * sum(PV .* PV') + 4 * mt * sum(PV .* P) + 2 * mt^2 * sum(P .* P)))
        elseif meth == "SJ"
            se_tau2 = sqrt(tau2_0^2 / kp^2 * (2 * sum(PV .* PV') + 4 * mt * sum(PV .* P) + 2 * mt^2 * sum(P .* P)))
        elseif meth == "ML"
            se_tau2 = sqrt(2 / sum(wi .^ 2))
        elseif meth == "REML"
            se_tau2 = sqrt(2 / sum(P .* P))
        elseif meth in ("EB", "PM", "MP", "PMM", "DLIT", "SJIT")
            wi = 1 ./ (vi .+ tau2e)
            se_tau2 = sqrt(2 * k^2 / kp / sum(wi)^2)
        end
        tau2v = tau2e
    end

    # ----- location-scale model: estimate alpha
    local alpha_hat, va, se_alpha, QS, QSdf, QSp, att_idx, m_alpha, ddf_alpha, Zfull, Z_incl, q, Hmat, znames_u, Zfull_f
    q_est = 0
    alpha_fix_v = Bool[]
    tau2 = tau2v
    if isls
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
        if !Z_int_only && Z_incl
            meanZ = vec(mean(Zm_[:, 2:q]; dims=1))
            sdZ = vec(std(Zm_[:, 2:q]; dims=1))
            is_d = [_is_dummy(Zm_[:, j]) for j in 1:q]
            mZ = zeros(q, q)
            mZ[1, 1] = 1.0
            for j in 2:q
                mZ[1, j] = -1.0 * (is_d[j] ? 0.0 : meanZ[j - 1] / sdZ[j - 1])
                mZ[j, j] = is_d[j] ? 1.0 : 1 / sdZ[j - 1]
            end
            for j in 2:q
                is_d[j] || (Zopt[:, j] = (Zm_[:, j] .- meanZ[j - 1]) ./ sdZ[j - 1])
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
            afix = diag(inv(mZ)) .* afix
        end
        # starting values
        fit0 = with_logger(NullLogger()) do
            rma_uni(yi, vi; mods=X, intercept=false, method="HE", skipr2=true)
        end
        rs = invoke(rstandard, Tuple{Rma}, fit0)
        init = with_logger(NullLogger()) do
            rma_uni(log.(rs.resid .^ 2), 4 ./ rs.resid .^ 2 .* rs.se .^ 2; mods=Zopt, intercept=false, method="FE")
        end
        a0 = copy(init.beta)
        reml = method == "REML"
        negll(a) = _ll_rma_ls(a, yi, vi, X, Zopt, reml, con[:REMLf], con[:tau2_min], con[:tau2_max])
        grad(a) = _ll_rma_ls_grad(a, yi, vi, X, Zopt, reml)
        free = findall(isnan, afix)
        expand(af) = (a = copy(afix); a[free] = af; a)
        # `_alpha_at` (internal, for validation): skip the optimiser and evaluate everything at given alpha values
        a_hat = if _alpha_at !== nothing
            mZ === nothing ? float.(_alpha_at) : mZ \ float.(_alpha_at)
        elseif isempty(free)
            copy(afix)
        else
            expand(_minimize_bfgs(af -> negll(expand(af)), af -> grad(expand(af))[free], a0[free]))
        end
        # Hessian (numDeriv, r = 8) of -ll at the rescaled estimates (free parameters only)
        vcov_a = fill(NaN, q, q)
        H = fill(NaN, q, q)
        if !skiphes && !isempty(free)
            Hf = _numderiv_hessian(af -> negll(expand(af)), a_hat[free]; r=8)
            H[free, free] = Hf
            iH = _chol2inv(Hf)
            if iH === nothing || any(!isfinite, iH)
                @warn "Error when trying to invert the Hessian."
            else
                vcov_a[free, free] = Matrix(iH)
            end
        end
        alpha_hat = copy(a_hat)
        va = vcov_a
        if mZ !== nothing
            alpha_hat = mZ * a_hat
            fixd = isnan.(afix) .== false
            if any(fixd)
                va = copy(va); va[fixd, :] .= 0.0; va[:, fixd] .= 0.0
                va = mZ * va * mZ'
                va[fixd, :] .= NaN; va[:, fixd] .= NaN
            else
                va = mZ * va * mZ'
            end
        end
        Hmat = H
        q_est = length(free)
        alpha_fix_v = .!isnan.(afix)
        att_idx = _set_btt(att, q, Z_incl, znames)
        m_alpha = length(att_idx)
        ddf_alpha = test in ("knha", "adhoc", "t") ? k - q : missing
        QS = any(isnan, va[att_idx, att_idx]) ? NaN : _wald_form(alpha_hat[att_idx], va[att_idx, att_idx])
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
        tau2 = exp.(Zfull * alpha_hat)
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
            stXWX = _invcalc(X, wi)
            beta = stXWX * (X' * (W * Y))
            vb = stXWX
            RSS_f = sum(wi .* (yi .- X * beta) .^ 2)
            RSS_knha = RSS_f
        end
        if wts !== nothing
            A = Matrix(Diagonal(wts))
            stXAX = _invcalc(X, wts)
            beta = stXAX * (X' * (A * Y))
            vb = stXAX * X' * A * Mmat * A * X * stXAX
            RSS_f = sum(wi .* (yi .- X * beta) .^ 2)
        end
        if test in ("knha", "adhoc")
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
            beta_knha = stXWX * (X' * (W * Y))
            RSS_knha = sum(wi .* (yi .- X * beta_knha) .^ 2)
            s2w = RSS_knha <= eps(Float64) ? 0.0 : RSS_knha / (k - p)
        end
    end
    test == "adhoc" && (s2w = max(s2w, 1.0))
    vb = s2w .* vb
    beta = vec(beta)

    ddf = test in ("knha", "adhoc", "t") ? (dfs === nothing ? k - p : Int(dfs)) : missing
    QM = _wald_form(beta[btt], vb[btt, btt])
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
            vt = i2def == "1" ? (k - p) / _tr(Pq) : 1 / mean(wf)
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
        p + q_est
    else
        p + (_isFE(method) || tau2_fix ? 0 : 1)
    end
    ll_ML = -k / 2 * log(2π) - sum(log.(vi .+ tauk)) / 2 - RSS_f / 2
    ll_REML = -(k - p) / 2 * log(2π) + (con[:REMLf] ? logdet(Symmetric(X' * X)) / 2 : 0.0) -
              sum(log.(vi .+ tauk)) / 2 - logdet(Symmetric(X' * W * X)) / 2 - RSS_f / 2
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
                wl = weighted ? (wts === nothing ? 1 ./ vi : wts) : ones(k)
                R2 = max(0.0, 100 * _adj_r2(yi, X, wl))
            end
        else
            r2def in ("1", "1v", "3", "3v", "5", "6", "7", "8", "2", "2v", "4", "4w") || throw(ErrorException("object 'R2' not found"))
            Xb = X * beta
            vXb = var(Xb)
            vbar = 1 / mean(1 ./ vi)
            R2raw = NaN
            if r2def in ("1", "1v", "3", "3v", "5", "6", "7", "8")
                res0 = try
                    with_logger(NullLogger()) do
                        rma_uni(yi, vi; weights=wts, method=method, weighted=weighted, test=test, control=con, skipr2=true)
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
                 alpha_level, con, user_control, fit_stats, xnames, slab === nothing)
    if isls
        return RmaLs(uni, alpha_hat, va, se_alpha, zval_alpha, pval_alpha, ci_lb_alpha, ci_ub_alpha, _na(QS), QSdf, _na(QSp),
                     q, att_idx, m_alpha, ddf_alpha, Zfull, Zfull_f, Z_incl, link, znames_u, Hmat, alpha_fix_v)
    end
    return uni
end

"R's `rma` is `rma.uni`."
const rma = rma_uni

# ---------------------------------------------------------------- helpers used above

# .QE.func(): RSS of the (centred) outcomes under tau^2 = tau2val
function _QE_func(tau2val, Y, vi, X, k)
    any(tau2val .+ vi .< 0) && throw(ArgumentError("Some marginal variances are negative."))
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

