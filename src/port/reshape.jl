# SPDX-License-Identifier: GPL-2.0-only
#
# Reshape: translation of to.long, to.table, to.wide, rcalc, blsplit and bldiag from R metafor
# 5.3-4 (pinned commit 0031b3e), R/to.long.r, to.table.r, to.wide.r, rcalc.r, blsplit.r, bldiag.r
# and the internal helpers they use (.make.unique, .shorten, .psort, .chksubset, .getsubset,
# .diag, .getx, replmiss ...). Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# See PROVENANCE-reshape.md for what follows R closely and what was adapted.
#
# The file is a self-contained submodule so that its small R-like data types (RFrame, RFactor, RArray,
# RList) cannot clash with names defined by other slices. Include it, then `using .Reshape`.

module Reshape

using LinearAlgebra
using SparseArrays
using Printf
import Tables

export to_long, to_table, to_wide, rcalc, blsplit, bldiag,
       RFrame, RFactor, RArray, RList, RFormula, MatrixColumn

_stop(msg) = throw(ArgumentError(msg))

# =============================================================================================
# R-like containers
# =============================================================================================

"""
    RFactor(levels, codes)

R factor: `levels` (strings) and `codes` (1-based, `missing` for NA).
"""
struct RFactor
    levels::Vector{String}
    codes::Vector{Union{Missing,Int}}
end
Base.length(f::RFactor) = length(f.codes)
labels(f::RFactor) = Union{Missing,String}[ismissing(c) ? missing : f.levels[c] for c in f.codes]

"""
    MatrixColumn(v)

A data-frame column that R would hold as a one-column character matrix (class `c("matrix","array")`).
This arises in `to_wide` when `sapply()` simplifies the comp/design variables to a matrix (all studies
have the same number (>= 3) of arms). Behaves as the plain vector `v`.
"""
struct MatrixColumn{T} <: AbstractVector{T}
    v::Vector{T}
end
# a vector of another type is stored as a Vector (Julia 1.10: `vec` of a Matrix{Union{Missing,String}} gives a
# Base.ReshapedArray). `Vector(v)` is a Vector, which the struct's own constructor takes, so this cannot call itself.
MatrixColumn(v::AbstractVector) = MatrixColumn(Vector(v))
Base.size(m::MatrixColumn) = size(m.v)
Base.getindex(m::MatrixColumn, i::Int) = m.v[i]
Base.copy(m::MatrixColumn) = MatrixColumn(copy(m.v))

"""
    RFrame(names, columns[, rownames])

Minimal R `data.frame`: column names, columns (numeric `Vector{Union{Missing,Float64}}` or integer vectors,
`Vector{Union{Missing,String}}`, `Vector{Union{Missing,Bool}}`, [`RFactor`](@ref), [`MatrixColumn`](@ref)),
and row names (strings).
"""
mutable struct RFrame
    names::Vector{String}
    columns::Vector{Any}
    rownames::Vector{String}
end
function RFrame(names::AbstractVector, columns::AbstractVector)
    n = isempty(columns) ? 0 : _len(columns[1])
    RFrame(String.(names), Any[c for c in columns], string.(1:n))
end
RFrame(pairs::Pair...) = RFrame(String[string(p.first) for p in pairs], Any[p.second for p in pairs])

_len(c::RFactor) = length(c.codes)
_len(c) = length(c)
nrow(d::RFrame) = isempty(d.columns) ? length(d.rownames) : _len(d.columns[1])
ncol(d::RFrame) = length(d.columns)
Base.size(d::RFrame) = (nrow(d), ncol(d))
Base.names(d::RFrame) = copy(d.names)
Base.getindex(d::RFrame, name::AbstractString) = d.columns[findfirst(==(String(name)), d.names)]
Base.getindex(d::RFrame, name::Symbol) = d[String(name)]
Base.haskey(d::RFrame, name) = String(name) in d.names
Base.copy(d::RFrame) = RFrame(copy(d.names), copy(d.columns), copy(d.rownames))

_take(c::RFactor, idx) = RFactor(copy(c.levels), Union{Missing,Int}[i === nothing ? missing : c.codes[i] for i in idx])
_take(c::MatrixColumn, idx) = MatrixColumn(eltype(c)[c.v[i] for i in idx])
function _take(c::AbstractVector, idx)
    out = Vector{Union{eltype(c),Missing}}(undef, length(idx))
    for (j, i) in enumerate(idx)
        out[j] = i === nothing ? missing : c[i]
    end
    out
end

"rows of a data frame; `idx` holds integer positions (`nothing` = NA row)."
function _rows(d::RFrame, idx::AbstractVector)
    rn = String[i === nothing ? "NA" : d.rownames[i] for i in idx]
    RFrame(copy(d.names), Any[_take(c, idx) for c in d.columns], rn)
end
_rows(d::RFrame, mask::AbstractVector{Bool}) = _rows(d, findall(mask))
_cols(d::RFrame, idx::AbstractVector{<:Integer}) = RFrame(d.names[idx], Any[d.columns[i] for i in idx], copy(d.rownames))

"cbind.data.frame (names kept as they are, duplicates allowed)"
_cbind(a::RFrame, b::RFrame) = RFrame(vcat(a.names, b.names), vcat(a.columns, b.columns), nrow(a) > 0 || isempty(b.columns) ? copy(a.rownames) : copy(b.rownames))

"""
    RArray(data; dimnames, vcovmat=false)

An array with R-style dimnames and the optional `vcovmat` class flag. `dimnames` is a tuple holding, for
every dimension, `nothing` or a vector of strings (`missing` = NA). `data` may be sparse.
"""
struct RArray{T,N,A<:AbstractArray{T,N}} <: AbstractArray{T,N}
    data::A
    dimnames::NTuple{N,Union{Nothing,Vector{Union{Missing,String}}}}
    vcovmat::Bool
end
function RArray(data::A; dimnames=ntuple(_ -> nothing, ndims(data)), vcovmat::Bool=false) where {T,N,A<:AbstractArray{T,N}}
    dn = ntuple(N) do i
        d = dimnames[i]
        d === nothing ? nothing : Union{Missing,String}[ismissing(s) ? missing : String(s) for s in d]
    end
    RArray{T,N,A}(data, dn, vcovmat)
end
Base.size(a::RArray) = size(a.data)
Base.getindex(a::RArray, I::Vararg{Int}) = a.data[I...]
Base.setindex!(a::RArray, v, I::Vararg{Int}) = (a.data[I...] = v)
Base.IndexStyle(::Type{<:RArray}) = IndexCartesian()
Base.parent(a::RArray) = a.data
Base.similar(a::RArray, ::Type{S}, dims::Dims) where {S} = similar(a.data, S, dims)

"""
    RList(items[, names])

R list (`names` may hold `missing`).
"""
struct RList
    items::Vector{Any}
    names::Union{Nothing,Vector{Union{Missing,String}}}
end
RList(items) = RList(Any[items...], nothing)
Base.length(l::RList) = length(l.items)
Base.getindex(l::RList, i::Int) = l.items[i]
Base.iterate(l::RList, s...) = iterate(l.items, s...)

"""
    RFormula(vars, text)

The variables of an R formula in `all.vars()` order. `RFormula("ri ~ var1 + var2 | study")` parses them.
"""
struct RFormula
    vars::Vector{String}
    text::String
end
function RFormula(text::AbstractString)
    vars = String[]
    for m in eachmatch(r"[A-Za-z.][A-Za-z0-9._]*", text)
        s = String(m.match)
        s in vars || push!(vars, s)
    end
    RFormula(vars, String(text))
end

# =============================================================================================
# small R helpers
# =============================================================================================

_isna(x) = ismissing(x) || (x isa AbstractFloat && isnan(x))
const _NA_F = NaN

"as.character() of a double (15 significant digits, R's fixed/scientific rule)"
function _numstr(x::Real)
    x isa Integer && return string(x)
    x = Float64(x)
    isnan(x) && return "NaN"
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    x == 0 && return "0"
    t = parse(Float64, Printf.format(Printf.Format("%.14e"), x))
    d = 15
    for dd in 1:15
        if parse(Float64, Printf.format(Printf.Format("%.$(dd - 1)e"), x)) == t
            d = dd
            break
        end
    end
    s = Printf.format(Printf.Format("%.$(d - 1)e"), x)
    mant, ex = split(s, 'e')
    e10 = parse(Int, ex)
    sci = mant * "e" * (e10 < 0 ? "-" : "+") * lpad(string(abs(e10)), 2, '0')
    dec = e10 >= 0 ? max(0, d - 1 - e10) : d - 1 - e10
    fixed = Printf.format(Printf.Format("%.$(dec)f"), x)
    length(fixed) <= length(sci) ? fixed : sci
end

_str(x::AbstractString) = String(x)
_str(x::Real) = _numstr(x)
_str(x::Bool) = x ? "TRUE" : "FALSE"

"character version of a vector (missing stays missing)"
_aschar(v::AbstractVector) = Union{Missing,String}[_isna(x) && !(x isa AbstractString) ? missing : _str(x) for x in v]
_aschar(f::RFactor) = labels(f)

# ---- collation: R's sort() of character values in a UTF-8 locale with ICU (R's default on macOS and on most Linux
# builds). This is the ICU root collation (CLDR; R's collator for English and most other locales) at its default
# strength, with punctuation not ignored: three levels compared one after the other over the whole string
# (primary: the letter; secondary: accents and letter variants such as ø, ł, ß; tertiary: case and forms such as ª, ²).
# The weights of each character come from ICU itself (src/port/collation_root.jl, made by
# test/port/make_collation_root.R; the Japanese blocks in src/port/collation_root_ja.jl, test/port/make_collation_ja.R; further scripts in src/port/collation_root_more.jl, test/port/make_collation_more.R): Latin (with ligatures and letters such as æ, œ, ß, ø, đ, ł, þ, ŋ), Greek, Cyrillic,
# punctuation, symbols and digits, and kana, Japanese punctuation and half-width and full-width forms. A precomposed letter is compared through its canonical decomposition (as ICU does).
# Characters outside the table come after all of these, by code point. Equal at all three levels: code point order.
# Checked against R 4.6.0 in en_AU.UTF-8 (ICU 78.1): test/port/runtests_jlfix10.jl, test/port/runtests_jlfix11.jl.
# R in the C locale (LC_COLLATE=C) sorts by byte instead ("Banana" before "apple"); that is not followed.
include("collation_root.jl")
include("collation_root_ja.jl")   # kana, Japanese punctuation, half-width and full-width forms (lane JH)
include("collation_root_more.jl") # Armenian, Hebrew, Arabic, Devanagari, Georgian, Hangul, Greek extended (lane JH)
const _COLL_ROOT = Ref{Dict{Char,NTuple{3,Vector{UInt8}}}}()
function _coll_root()
    isassigned(_COLL_ROOT) && return _COLL_ROOT[]
    d = Dict{Char,NTuple{3,Vector{UInt8}}}()
    _hexbytes(s) = UInt8[parse(UInt8, s[i:i+1]; base=16) for i in 1:2:length(s)]
    for data in (_COLL_ROOT_DATA, _COLL_ROOT_DATA_JA, _COLL_ROOT_DATA_MORE), ln in eachline(IOBuffer(data))
        isempty(ln) && continue
        f = split(ln, '|')
        d[Char(parse(UInt32, f[1]; base=16))] = (_hexbytes(f[2]), _hexbytes(f[3]), _hexbytes(f[4]))
    end
    _COLL_ROOT[] = d
end
function _coll_levels(s::AbstractString)
    tab = _coll_root()
    p = UInt8[]; sec = UInt8[]; ter = UInt8[]
    cs = collect(Base.Unicode.normalize(String(s); decompose=true))
    i = 0
    while i < length(cs)
        i += 1
        c = cs[i]
        # ICU root contraction (CLDR): 'l' or 'L' followed by U+00B7 (middle dot; also U+0387, whose NFD is U+00B7)
        # weighs as the single letter U+0140 / U+013F (Catalan "l·l"). Checked against R 4.6.0 (ICU 78.1): "l·" and
        # "ŀ", "L·" and "Ŀ", "l·l" and "ŀl" compare equal (test/port/runtests_jlfix13.jl).
        if (c == 'l' || c == 'L') && i < length(cs) && cs[i + 1] == '\u00b7'
            c = c == 'l' ? '\u0140' : '\u013f'
            i += 1
        end
        w = get(tab, c, nothing)
        if w === nothing
            u = UInt32(c)
            append!(p, (0xfe, UInt8(u >> 16), UInt8((u >> 8) & 0xff), UInt8(u & 0xff)))
            push!(sec, 0x05); push!(ter, 0x05)
        else
            append!(p, w[1]); append!(sec, w[2]); append!(ter, w[3])
        end
    end
    (p, sec, ter)
end
function _collate_cmp(a::AbstractString, b::AbstractString)
    la = _coll_levels(a); lb = _coll_levels(b)
    for lev in 1:3
        la[lev] == lb[lev] && continue
        return isless(la[lev], lb[lev]) ? -1 : 1
    end
    a == b ? 0 : (isless(a, b) ? -1 : 1)
end
_collate_lt(a, b) = _collate_cmp(a, b) < 0

_lt(a::AbstractString, b::AbstractString) = _collate_lt(a, b)
_lt(a::Real, b::Real) = a < b

"sort(unique(x)) without NA"
function _sort_unique(v)
    u = unique(filter(x -> !_isna(x), collect(v)))
    sort(u; lt=_lt)
end

"stable permutation sorting `v` (R order(); NA last)"
function _order(v::AbstractVector)
    idx = collect(1:length(v))
    sort(idx; alg=MergeSort, lt=(i, j) -> begin
        a, b = v[i], v[j]
        na, nb = _isna(a), _isna(b)
        na && return false
        nb && return true
        _lt(a, b)
    end)
end

"factor(x): levels = sort(unique(x))"
function _factor(v::AbstractVector)
    lv = _sort_unique(v)
    labs = String[_str(l) for l in lv]
    pos = Dict{Any,Int}(l => i for (i, l) in enumerate(lv))
    RFactor(labs, Union{Missing,Int}[_isna(x) ? missing : pos[x] for x in v])
end
_factor(f::RFactor) = f
"factor(x, levels = lv)"
function _factor(v::AbstractVector, lv::AbstractVector)
    labs = String[_str(l) for l in lv]
    pos = Dict{String,Int}(l => i for (i, l) in enumerate(labs))
    RFactor(labs, Union{Missing,Int}[_isna(x) ? missing : get(pos, _str(x), missing) for x in v])
end

_make_unique(x::AbstractVector) = _make_unique(String.(x))
"make.unique(): duplicates get .1, .2, ... (the first occurrence is kept)"
function _make_unique(x::Vector{String})
    out = copy(x)
    taken = Set(x)
    seen = Set{String}()
    cnt = Dict{String,Int}()
    for i in eachindex(x)
        s = x[i]
        if s in seen
            c = get(cnt, s, 0)
            while true
                c += 1
                cand = string(s, ".", c)
                if !(cand in taken)
                    out[i] = cand
                    push!(taken, cand)
                    break
                end
            end
            cnt[s] = c
        else
            push!(seen, s)
        end
    end
    out
end

"internal .make.unique(): like make.unique() but numbers every instance of a repeated element from .1"
function _make_unique_slab(x)
    x = String.(_aschar(x))
    ux = unique(x)
    out = copy(x)
    for u in ux
        idx = findall(==(u), x)
        length(idx) == 1 && continue
        for (j, i) in enumerate(idx)
            out[i] = string(u, ".", j)
        end
    end
    out
end

const _RESERVED = Set(["if", "else", "repeat", "while", "function", "for", "next", "break", "TRUE", "FALSE",
                       "NULL", "Inf", "NaN", "NA", "NA_integer_", "NA_real_", "NA_character_", "in"])
function _make_names1(s::AbstractString)
    isempty(s) && return "X"
    out = replace(String(s), r"[^A-Za-z0-9._]" => ".")
    c1 = out[1]
    if !(isletter(c1) || c1 == '.') || (c1 == '.' && length(out) > 1 && isdigit(out[2]))
        out = "X" * out
    end
    out in _RESERVED && (out *= ".")
    out
end
"make.names(x, unique = TRUE)"
function _make_names(x::AbstractVector; unique=true)
    v = String[_make_names1(s) for s in x]
    unique || return v
    # R: o <- order(names != names0); names[o] <- make.unique(names[o]), so names that make.names left unchanged keep their form
    o = sortperm(v .!= String[_str(s) for s in x])   # sortperm is stable, as order() is
    out = copy(v)
    out[o] = _make_unique(v[o])
    out
end

"charmatch(): index, `0` when ambiguous, `nothing` when no match"
function _charmatch(x::AbstractString, table::AbstractVector)
    tb = String[_str(t) for t in table]
    ex = findall(==(String(x)), tb)
    length(ex) == 1 && return ex[1]
    length(ex) > 1 && return 0
    pm = findall(t -> startswith(t, x), tb)
    isempty(pm) && return nothing
    length(pm) == 1 ? pm[1] : 0
end

"pmatch() with duplicates.ok = FALSE: exact matches first, then unique partial matches; `nothing` = NA"
function _pmatch(x::AbstractVector, table::AbstractVector)
    tb = String[_str(t) for t in table]
    res = Vector{Union{Nothing,Int}}(nothing, length(x))
    used = falses(length(tb))
    for (i, xi) in enumerate(x)
        isempty(xi) && continue
        for j in eachindex(tb)
            if !used[j] && tb[j] == xi
                res[i] = j
                used[j] = true
                break
            end
        end
    end
    for (i, xi) in enumerate(x)
        (res[i] !== nothing || isempty(xi)) && continue
        cand = [j for j in eachindex(tb) if !used[j] && startswith(tb[j], xi)]
        if length(cand) == 1
            res[i] = cand[1]
            used[cand[1]] = true
        end
    end
    res
end

# numeric coercion used for the *i arguments: Vector{Float64} with NaN for NA
_numchk(x, name) = _stop("The object/variable specified for the '$name' argument is not numeric.")
function _tonum(x, name::AbstractString)
    x === nothing && return nothing
    v = x isa AbstractVector ? x : [x]
    if !all(_isna, v)
        all(e -> (e isa Real && !(e isa Bool)) || ismissing(e), v) || _numchk(x, name)
    end
    Float64[_isna(e) ? NaN : Float64(e) for e in v]
end

_tocol(v::AbstractVector{Float64}) = Union{Missing,Float64}[isnan(x) ? missing : x for x in v]

"R's .chksubset(): logical or numeric subset -> logical vector of length k"
function _chksubset(x, k::Int; stoponk0=true)
    x === nothing && return nothing
    v = x isa AbstractVector ? collect(x) : [x]
    isempty(v) && _stop("Argument 'subset' is of length 0.")
    any(e -> e isa AbstractString, v) && _stop("Argument 'subset' is not a logical or numeric vector.")
    local out::Vector{Bool}
    if all(e -> e isa Bool || ismissing(e), v) && any(e -> e isa Bool, v)
        length(v) != k && _stop("Length of the 'subset' argument ($(length(v))) is not of length k = $k.")
        out = Bool[ismissing(e) ? false : e for e in v]
    else
        w = Int[round(Int, e) for e in v if !_isna(e)]
        w = filter(!=(0), w)
        any(>(0), w) && any(<(0), w) && _stop("Cannot mix positive and negative values in 'subset' argument.")
        if all(>(0), w)
            any(>(k), w) && _stop("Argument 'subset' includes values larger than k = $k.")
            out = Bool[i in w for i in 1:k]
        else
            any(<(-k), w) && _stop("Argument 'subset' includes values larger than k = $k.")
            out = Bool[!(i in abs.(w)) for i in 1:k]
        end
    end
    stoponk0 && !any(out) && _stop("Stopped because k = 0 after subsetting.")
    out
end

function _getsubset(x::AbstractVector, subset)
    subset === nothing && return x
    length(x) != length(subset) && _stop("Element 'x' is not of length $(length(subset)).")
    x[subset]
end

"coerce the `data` argument to an RFrame (R: data.frame(data))"
_as_frame(d::RFrame) = d
function _as_frame(d::NamedTuple)
    RFrame(String[string(k) for k in keys(d)], Any[_normcol(v) for v in values(d)])
end
# a DataFrame or any other Tables.jl table (load_dataset() returns a DataFrame): via its columns
function _as_frame(d)
    (!(d isa AbstractArray) && Tables.istable(d)) || throw(MethodError(_as_frame, (d,)))
    return _as_frame(Tables.columntable(d))
end
function _as_frame(d::AbstractDict)
    RFrame(String[string(k) for k in keys(d)], Any[_normcol(v) for v in values(d)])
end
function _as_frame(d::RList)
    nms = d.names === nothing ? ["V$i" for i in eachindex(d.items)] : String.(d.names)
    RFrame(nms, Any[_normcol(v) for v in d.items])
end
function _as_frame(m::AbstractMatrix)
    nr, nc = size(m)
    cn = m isa RArray && m.dimnames[2] !== nothing ? String.(m.dimnames[2]) : ["X$j" for j in 1:nc]
    cols = Any[_normcol(Any[m[i, j] for i in 1:nr]) for j in 1:nc]
    rn = m isa RArray && m.dimnames[1] !== nothing ? String.(m.dimnames[1]) : string.(1:nr)
    RFrame(cn, cols, rn)
end
_normcol(c::Union{RFactor,MatrixColumn}) = c
function _normcol(v::AbstractVector)
    if all(e -> ismissing(e) || e isa AbstractString, v) && any(e -> e isa AbstractString, v)
        return Union{Missing,String}[ismissing(e) ? missing : String(e) for e in v]
    elseif all(e -> ismissing(e) || (e isa Integer && !(e isa Bool)), v) && any(e -> e isa Integer && !(e isa Bool), v)
        return Union{Missing,Int}[ismissing(e) ? missing : Int(e) for e in v]     # R: an integer column stays integer
    elseif all(e -> ismissing(e) || (e isa Real && !(e isa Bool)), v) && any(e -> e isa Real && !(e isa Bool), v)
        return Union{Missing,Float64}[ismissing(e) ? missing : Float64(e) for e in v]
    elseif all(e -> ismissing(e) || e isa Bool, v) && any(e -> e isa Bool, v)
        return Union{Missing,Bool}[ismissing(e) ? missing : e for e in v]
    elseif all(ismissing, v)
        return Union{Missing,Bool}[missing for _ in v]
    end
    v
end
_normcol(v) = _normcol([v])

# =============================================================================================
# to_long / to_table
# =============================================================================================

const _M2X2 = ["RR", "OR", "RD", "AS", "PETO", "PHI", "YUQ", "YUY", "RTET", "PBIT", "OR2D", "OR2DN", "OR2DL",
               "MPRD", "MPRR", "MPOR", "MPORC", "MPPETO", "MPORM"]
const _MIR2 = ["IRR", "IRD", "IRSD"]
const _MMD = ["MD", "SMD", "SMDH", "ROM", "RPB", "RBIS", "D2OR", "D2ORN", "D2ORL"]
const _MCOR = ["COR", "UCOR", "ZCOR"]
const _MPR = ["PR", "PLN", "PLO", "PRZ", "PAS", "PFT"]
const _MIR1 = ["IR", "IRLN", "IRS", "IRFT"]
const _MMN = ["MN", "SMN", "MNLN"]
const _MMC = ["MC", "SMCC", "SMCR", "SMCRH", "ROMC", "CVRC"]
const _MAL = ["ARAW", "AHW", "ABT"]
const _ALLMEAS = vcat(_M2X2, _MIR2, _MMD, ["VR", "CVR"], _MCOR, ["PCOR", "ZPCOR", "SPCOR"],
                      ["R2", "ZR2", "R2F", "ZR2F"], _MPR, _MIR1, _MMN, ["SDLN", "CVLN"],
                      _MMC, ["VRC"], _MAL)
const _NOTAVAIL = ["VR", "CVR", "PCOR", "ZPCOR", "SPCOR", "ICC", "ZICC", "R2", "ZR2", "R2F", "ZR2F", "SDLN",
                   "CVLN", "VRC", "POMPMD", "POMPMN", "POMPMC"]

# three-valued comparison with 0 (NA -> missing)
_is0(x::Float64) = isnan(x) ? missing : x == 0
_nafalse(x) = ismissing(x) ? false : x

# to = "all" / "only0" / "if0all" for the cell vectors `vs` (modified in place)
function _addcells!(vs::Vector{Vector{Float64}}, to::String, add::Float64)
    if to == "all"
        for v in vs
            v .+= add
        end
    elseif to == "only0" || to == "if0all"
        k = length(vs[1])
        id0 = [any(v -> !isnan(v[i]) && v[i] == 0, vs) for i in 1:k]
        if to == "only0"
            for v in vs
                v[id0] .+= add
            end
        elseif any(id0)
            for v in vs
                v .+= add
            end
        end
    end
    nothing
end

"""
Shared first half of `to.long()` and `to.table()`: argument checks, data extraction, subsetting,
drop00/add/to handling, study labels, NA handling. Returns the processed cell vectors, `k`, the labels
and (for `to_long`) the data frame.
"""
function _tl_prep(fname::String, measure, a::Dict{Symbol,Any}, data, slab, subset, add, to, drop00, na_action,
                  keepdata::Bool)
    measure === nothing && _stop("Must specify an effect size or outcome measure via the 'measure' argument.")
    measure isa AbstractString || _stop("The 'measure' argument must be a character string.")
    measure = String(measure)
    measure in _ALLMEAS || _stop("Unknown 'measure' specified.")
    measure in _NOTAVAIL && _stop("Function not available for this outcome measure.")
    na_action in ("na.omit", "na.exclude", "na.fail", "na.pass") ||
        _stop("Unknown 'na.action' specified under options().")
    (to isa AbstractString && to in ("all", "only0", "if0all", "none")) || _stop("Unknown 'to' argument specified.")
    to = String(to)
    add = Float64(add)

    hasdata = data !== nothing
    df = hasdata ? _as_frame(data) : nothing

    # Symbols name columns of `data`
    resolve(name, v) = begin
        v isa Symbol || return v
        (df !== nothing && haskey(df, v)) ||
            _stop("Cannot find the object/variable ('$(v)') specified for the '$name' argument.")
        c = df[v]
        c isa RFactor ? _aschar(c) : collect(c)
    end
    getx(name) = _tonum(resolve(String(name), get(a, name, nothing)), String(name))

    slab = slab === nothing ? nothing : resolve("slab", slab)
    subset = subset === nothing ? nothing : resolve("subset", subset)

    V = Dict{Symbol,Vector{Float64}}()
    local k::Int
    sub = nothing
    nz(x) = x === nothing ? 0 : length(x)
    equal_length(xs...) = (ks = [length(x) for x in xs if x !== nothing && length(x) > 0]; isempty(ks) || all(==(ks[1]), ks))
    all_spec(xs...) = all(x -> x !== nothing && length(x) > 0, xs)
    chk_subset!(k, names...) = begin
        subset === nothing && return
        sub = _chksubset(subset, k)
        for nm in names
            V[nm] = V[nm][sub]
        end
    end
    replmiss(x, y) = begin   # replmiss(x, y): x may be absent; y may be absent
        (y === nothing || length(y) == 0) && return x
        x === nothing || length(x) == 0 ? copy(y) :
            (length(x) != length(y) ? _stop("Length of 'x' and 'y' are not the same.") :
             Float64[isnan(x[i]) ? y[i] : x[i] for i in eachindex(x)])
    end
    anyd(f, xs...) = any(x -> any(f, x), xs)

    if measure in _M2X2
        ai, bi, ci, di = getx(:ai), getx(:bi), getx(:ci), getx(:di)
        n1i, n2i = getx(:n1i), getx(:n2i)
        equal_length(ai, bi, ci, di, n1i, n2i) || _stop("Supplied data vectors are not all of the same length.")
        inc(n, x, y) = (n === nothing || x === nothing || y === nothing) ? false :
                       any(i -> !isnan(n[i]) && !isnan(x[i] + y[i]) && n[i] != x[i] + y[i], eachindex(n))
        inc(n1i, ai, bi) && _stop("One or more 'n1i' values are not equal to 'ai + bi'.")
        inc(n2i, ci, di) && _stop("One or more 'n2i' values are not equal to 'ci + di'.")
        bi = replmiss(bi, n1i === nothing || ai === nothing ? nothing : n1i .- ai)
        di = replmiss(di, n2i === nothing || ci === nothing ? nothing : n2i .- ci)
        all_spec(ai, bi, ci, di) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., ai, bi, ci, di or ai, n1i, ci, n2i).")
        k = length(ai)
        V[:ai], V[:bi], V[:ci], V[:di] = ai, bi, ci, di
        chk_subset!(k, :ai, :bi, :ci, :di)
        ai, bi, ci, di = V[:ai], V[:bi], V[:ci], V[:di]
        n1 = ai .+ bi
        n2 = ci .+ di
        any(i -> (!isnan(ai[i]) && !isnan(n1[i]) && ai[i] > n1[i]) || (!isnan(ci[i]) && !isnan(n2[i]) && ci[i] > n2[i]), eachindex(ai)) &&
            _stop("One or more event counts are larger than the corresponding group sizes.")
        anyd(x -> !isnan(x) && x < 0, ai, bi, ci, di) && _stop("One or more counts are negative.")
        anyd(x -> !isnan(x) && x < 0, n1, n2) && _stop("One or more group sizes are negative.")
        if drop00
            for i in eachindex(ai)
                id00 = (_is0(ai[i]) & _is0(ci[i])) | (_is0(bi[i]) & _is0(di[i]))
                if _nafalse(id00)
                    ai[i] = bi[i] = ci[i] = di[i] = NaN
                end
            end
        end
        _addcells!([ai, ci, bi, di], to, add)
    elseif measure in _MIR2
        x1i, x2i, t1i, t2i = getx(:x1i), getx(:x2i), getx(:t1i), getx(:t2i)
        all_spec(x1i, x2i, t1i, t2i) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., x1i, x2i, t1i, t2i).")
        equal_length(x1i, x2i, t1i, t2i) || _stop("Supplied data vectors are not all of the same length.")
        k = length(x1i)
        V[:x1i], V[:x2i], V[:t1i], V[:t2i] = x1i, x2i, t1i, t2i
        chk_subset!(k, :x1i, :x2i, :t1i, :t2i)
        x1i, x2i, t1i, t2i = V[:x1i], V[:x2i], V[:t1i], V[:t2i]
        anyd(x -> !isnan(x) && x < 0, x1i, x2i) && _stop("One or more counts are negative.")
        anyd(x -> !isnan(x) && x <= 0, t1i, t2i) && _stop("One or more person-times are <= 0.")
        if drop00
            for i in eachindex(x1i)
                if _nafalse(_is0(x1i[i]) & _is0(x2i[i]))
                    x1i[i] = x2i[i] = NaN
                end
            end
        end
        _addcells!([x1i, x2i], to, add)
    elseif measure in _MMD
        m1i, m2i, sd1i, sd2i, n1i, n2i = getx(:m1i), getx(:m2i), getx(:sd1i), getx(:sd2i), getx(:n1i), getx(:n2i)
        all_spec(m1i, m2i, sd1i, sd2i, n1i, n2i) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., m1i, m2i, sd1i, sd2i, n1i, n2i).")
        equal_length(m1i, m2i, sd1i, sd2i, n1i, n2i) || _stop("Supplied data vectors are not all of the same length.")
        k = length(n1i)
        V[:m1i], V[:m2i], V[:sd1i], V[:sd2i], V[:n1i], V[:n2i] = m1i, m2i, sd1i, sd2i, n1i, n2i
        chk_subset!(k, :m1i, :m2i, :sd1i, :sd2i, :n1i, :n2i)
        anyd(x -> !isnan(x) && x < 0, V[:sd1i], V[:sd2i]) && _stop("One or more standard deviations are negative.")
        anyd(x -> !isnan(x) && x <= 0, V[:n1i], V[:n2i]) && _stop("One or more group sizes are <= 0.")
    elseif measure in _MCOR
        ri, ni, ti = getx(:ri), getx(:ni), getx(:ti)
        equal_length(ri, ni, ti) || _stop("Supplied data vectors are not all of the same length.")
        if ti !== nothing && ni !== nothing
            ri = replmiss(ri, ti ./ sqrt.(ni .- 2 .+ ti .^ 2))
        end
        all_spec(ri, ni) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., ri, ni).")
        k = length(ri)
        V[:ri], V[:ni] = ri, ni
        chk_subset!(k, :ri, :ni)
        anyd(x -> !isnan(x) && abs(x) > 1, V[:ri]) && _stop("One or more correlations are > 1 or < -1.")
        anyd(x -> !isnan(x) && x <= 0, V[:ni]) && _stop("One or more sample sizes are <= 0.")
    elseif measure in _MPR
        xi, mi, ni = getx(:xi), getx(:mi), getx(:ni)
        equal_length(xi, mi, ni) || _stop("Supplied data vectors are not all of the same length.")
        if ni !== nothing && xi !== nothing && mi !== nothing &&
           any(i -> !isnan(ni[i]) && !isnan(xi[i] + mi[i]) && ni[i] != xi[i] + mi[i], eachindex(ni))
            _stop("One or more 'ni' values are not equal to 'xi + mi'.")
        end
        mi = replmiss(mi, ni === nothing || xi === nothing ? nothing : ni .- xi)
        all_spec(xi, mi) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., xi, mi or xi, ni).")
        k = length(xi)
        V[:xi], V[:mi] = xi, mi
        chk_subset!(k, :xi, :mi)
        xi, mi = V[:xi], V[:mi]
        nn = xi .+ mi
        any(i -> !isnan(xi[i]) && !isnan(nn[i]) && xi[i] > nn[i], eachindex(xi)) &&
            _stop("One or more event counts are larger than the corresponding group sizes.")
        anyd(x -> !isnan(x) && x < 0, xi, mi) && _stop("One or more counts are negative.")
        anyd(x -> !isnan(x) && x <= 0, nn) && _stop("One or more group sizes are <= 0.")
        _addcells!([xi, mi], to, add)
    elseif measure in _MIR1
        xi, ti = getx(:xi), getx(:ti)
        all_spec(xi, ti) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., xi, ti).")
        equal_length(xi, ti) || _stop("Supplied data vectors are not all of the same length.")
        k = length(xi)
        V[:xi], V[:ti] = xi, ti
        chk_subset!(k, :xi, :ti)
        xi, ti = V[:xi], V[:ti]
        anyd(x -> !isnan(x) && x < 0, xi) && _stop("One or more counts are negative.")
        anyd(x -> !isnan(x) && x <= 0, ti) && _stop("One or more person-times are <= 0.")
        _addcells!([xi], to, add)
    elseif measure in _MMN
        mi, sdi, ni = getx(:mi), getx(:sdi), getx(:ni)
        all_spec(mi, sdi, ni) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., mi, sdi, ni).")
        equal_length(mi, sdi, ni) || _stop("Supplied data vectors are not all of the same length.")
        k = length(ni)
        V[:mi], V[:sdi], V[:ni] = mi, sdi, ni
        chk_subset!(k, :mi, :sdi, :ni)
        anyd(x -> !isnan(x) && x < 0, V[:sdi]) && _stop("One or more standard deviations are negative.")
        anyd(x -> !isnan(x) && x <= 0, V[:ni]) && _stop("One or more sample sizes are <= 0.")
        measure in ("MNLN", "CVLN") && anyd(x -> !isnan(x) && x < 0, V[:mi]) && _stop("One or more means are negative.")
    elseif measure in _MMC
        m1i, m2i, sd1i, sd2i, ri, ni = getx(:m1i), getx(:m2i), getx(:sd1i), getx(:sd2i), getx(:ri), getx(:ni)
        k = nz(m1i)
        full = measure in ("MC", "SMCC", "SMCRH", "ROMC", "CVRC")
        if full
            all_spec(m1i, m2i, sd1i, sd2i, ni, ri) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., m1i, m2i, sd1i, sd2i, ni, ri).")
            equal_length(m1i, m2i, sd1i, sd2i, ni, ri) || _stop("Supplied data vectors are not all of the same length.")
        else
            all_spec(m1i, m2i, sd1i, ni, ri) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., m1i, m2i, sd1i, ni, ri).")
            equal_length(m1i, m2i, sd1i, ni, ri) || _stop("Supplied data vectors are not all of the same length.")
        end
        V[:m1i], V[:m2i], V[:sd1i], V[:ni], V[:ri] = m1i, m2i, sd1i, ni, ri
        full && (V[:sd2i] = sd2i)
        chk_subset!(k, keys(V)...)
        if full
            anyd(x -> !isnan(x) && x < 0, V[:sd1i], V[:sd2i]) && _stop("One or more standard deviations are negative.")
        else
            anyd(x -> !isnan(x) && x < 0, V[:sd1i]) && _stop("One or more standard deviations are negative.")
        end
        anyd(x -> !isnan(x) && abs(x) > 1, V[:ri]) && _stop("One or more correlations are > 1 or < -1.")
        anyd(x -> !isnan(x) && x <= 0, V[:ni]) && _stop("One or more sample sizes are <= 0.")
    else # alpha
        ai, mi, ni = getx(:ai), getx(:mi), getx(:ni)
        all_spec(ai, mi, ni) || _stop("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., ai, mi, ni).")
        equal_length(ai, mi, ni) || _stop("Supplied data vectors are not all of the same length.")
        k = length(ai)
        V[:ai], V[:mi], V[:ni] = ai, mi, ni
        chk_subset!(k, :ai, :mi, :ni)
        anyd(x -> !isnan(x) && x > 1, V[:ai]) && _stop("One or more alpha values are > 1.")
        anyd(x -> !isnan(x) && x < 2, V[:mi]) && _stop("One or more mi values are < 2.")
        anyd(x -> !isnan(x) && x <= 0, V[:ni]) && _stop("One or more sample sizes are <= 0.")
    end

    # ---- study labels
    local labs::Union{Vector{Float64},Vector{String}}
    if slab === nothing
        labs = Float64.(1:k)
    else
        sv = slab isa RFactor ? _aschar(slab) : (slab isa AbstractVector ? collect(slab) : [slab])
        any(_isna, sv) && _stop("NAs in study labels.")
        length(sv) != k && _stop("Length of the 'slab' argument ($(length(sv))) does not correspond to the size of the dataset ($k).")
        labs = all(e -> e isa Real && !(e isa Bool), sv) ? Float64.(sv) : String[_str(e) for e in sv]
    end
    if sub !== nothing
        labs = labs[sub]
        if keepdata && hasdata
            nrow(df) != length(sub) && _stop("Element 'data' is not of length $(length(sub)).")
            df = _rows(df, sub)
        end
    end
    if length(unique(labs)) < length(labs)
        labs = _make_unique_slab(labs)
    end

    # ---- NA handling (the cell vectors that define "has NA" differ by measure)
    nakeys = measure in _M2X2 ? [:ai, :bi, :ci, :di] :
             measure in _MIR2 ? [:x1i, :x2i, :t1i, :t2i] :
             measure in _MMD ? [:m1i, :m2i, :sd1i, :sd2i, :n1i, :n2i] :
             measure in _MCOR ? [:ri, :ni] :
             measure in _MPR ? [:xi, :mi] :
             measure in _MIR1 ? [:xi, :ti] :
             measure in _MMN ? [:mi, :sdi, :ni] :
             measure in _MMC ? (measure in ("MC", "SMCC", "SMCRH", "ROMC", "CVRC") ? [:m1i, :m2i, :sd1i, :sd2i, :ni, :ri] : [:m1i, :m2i, :sd1i, :ni, :ri]) :
             [:ai, :mi, :ni]
    kk = length(V[nakeys[1]])
    hasna = [any(key -> isnan(V[key][i]), nakeys) for i in 1:kk]
    if any(hasna)
        notna = .!hasna
        if na_action == "na.omit"
            for key in nakeys
                V[key] = V[key][notna]
            end
            labs = labs[notna]
            if keepdata && hasdata
                df = _rows(df, notna)
            end
            nn = sum(hasna)
            @warn "$nn $(nn > 1 ? "tables" : "table") with NAs omitted."
        end
        na_action == "na.fail" && _stop("Missing values in tables.")
    end
    k = length(V[nakeys[1]])
    k < 1 && _stop("Processing terminated since k = 0.")
    (measure = measure, V = V, k = k, labs = labs, data = df, hasdata = hasdata)
end

_rep_each(x, n) = [x[i] for i in eachindex(x) for _ in 1:n]
_rep_times(x, n) = repeat(x, n)
_interleave(vs...) = Float64[v[i] for i in eachindex(vs[1]) for v in vs]   # c(rbind(a, b, ...))

function _studyfactor(labs)
    _factor(labs isa Vector{String} ? labs : labs)
end

_grp21(v) = RFactor(["2", "1"], Union{Missing,Int}[x == 1 ? 2 : 1 for x in v])   # factor(v, levels = c(2, 1)) for v in {1,2}

# parse the `append` argument (R: logical, numeric or character) into column positions or nothing
function _append_vars(append, df::Union{Nothing,RFrame})
    df === nothing && return nothing
    if append isa Bool
        return append ? collect(1:ncol(df)) : nothing
    elseif append isa AbstractVector && !isempty(append) && all(e -> e isa Real && !(e isa Bool), append)
        v = unique(Int[round(Int, x) for x in append if !_isna(x)])
        return filter(i -> 1 <= i <= ncol(df), v)
    elseif append isa AbstractVector && all(e -> e isa AbstractString, append)
        pm = _pmatch(unique(String.(append)), df.names)
        return Int[i for i in pm if i !== nothing]
    elseif append isa Real && !(append isa Bool)
        return filter(i -> 1 <= i <= ncol(df), [round(Int, append)])
    elseif append isa AbstractString
        pm = _pmatch([String(append)], df.names)
        return Int[i for i in pm if i !== nothing]
    end
    nothing
end

function _setnames(defaults::Vector{String}, var_names)
    var_names === nothing && return defaults
    length(var_names) != length(defaults) && _stop("Variable names not of length $(length(defaults)).")
    [v isa AbstractString ? String(v) : _str(v) for v in var_names]    # R: names(dat) <- var.names coerces numbers to character
end

"""
    to_long(measure; ai, bi, ci, di, ..., data=nothing, slab=nothing, subset=nothing, add=0.5, to="none",
            drop00=false, vlong=false, append=true, var_names=nothing, na_action="na.omit")

Translation of R `to.long()`. Arguments are vectors (or `Symbol`s naming columns of `data`); R's non-standard
evaluation is replaced by the caller evaluating expressions. `na_action` replaces `getOption("na.action")`.
Returns an [`RFrame`](@ref).
"""
function to_long(measure=nothing; ai=nothing, bi=nothing, ci=nothing, di=nothing, n1i=nothing, n2i=nothing,
                 x1i=nothing, x2i=nothing, t1i=nothing, t2i=nothing, m1i=nothing, m2i=nothing, sd1i=nothing,
                 sd2i=nothing, xi=nothing, mi=nothing, ri=nothing, ti=nothing, sdi=nothing, ni=nothing,
                 data=nothing, slab=nothing, subset=nothing, add=0.5, to="none", drop00=false, vlong=false,
                 append=true, var_names=nothing, na_action="na.omit")
    a = Dict{Symbol,Any}(:ai => ai, :bi => bi, :ci => ci, :di => di, :n1i => n1i, :n2i => n2i, :x1i => x1i,
                         :x2i => x2i, :t1i => t1i, :t2i => t2i, :m1i => m1i, :m2i => m2i, :sd1i => sd1i,
                         :sd2i => sd2i, :xi => xi, :mi => mi, :ri => ri, :ti => ti, :sdi => sdi, :ni => ni)
    p = _tl_prep("to.long", measure, a, data, slab, subset, add, to, drop00, na_action, true)
    ms, V, k, labs, df = p.measure, p.V, p.k, p.labs, p.data
    avars = p.hasdata ? _append_vars(append, df) : nothing
    doappend = avars !== nothing
    study(each) = _factor(each == 1 ? labs : _rep_each(labs, each))

    cols = nothing
    defaults = nothing
    each = 2
    useDF = false          # data.frame(data, dat) (check.names) instead of cbind()
    if ms in _M2X2
        ai, bi, ci, di = V[:ai], V[:bi], V[:ci], V[:di]
        if ms in ("MPRD", "MPRR", "MPOR")
            if vlong
                cols = Any[study(4), _grp21(_rep_times([1, 1, 2, 2], k)), _grp21(_rep_times([1, 2, 1, 2], k)),
                           _tocol(_interleave(ai .+ bi, ci .+ di, ai .+ ci, bi .+ di))]
                defaults = ["study", "time", "outcome", "freq"]; each = 4; useDF = true
            else
                cols = Any[study(2), _grp21(_rep_times([1, 2], k)), _tocol(_interleave(ai .+ bi, ai .+ ci)),
                           _tocol(_interleave(ci .+ di, bi .+ di))]
                defaults = ["study", "time", "out1", "out2"]
            end
        elseif ms in ("MPORC", "MPPETO")
            if vlong
                cols = Any[study(4), _grp21(_rep_times([1, 1, 2, 2], k)), _grp21(_rep_times([1, 2, 1, 2], k)),
                           _tocol(_interleave(ai, bi, ci, di))]
                defaults = ["study", "out.time1", "out.time2", "freq"]; each = 4
            else
                cols = Any[study(2), _grp21(_rep_times([1, 2], k)), _tocol(_interleave(ai, ci)), _tocol(_interleave(bi, di))]
                defaults = ["study", "out.time1", "out1.time2", "out2.time2"]
            end
        else
            if vlong
                cols = Any[study(4), _grp21(_rep_times([1, 1, 2, 2], k)), _grp21(_rep_times([1, 2, 1, 2], k)),
                           _tocol(_interleave(ai, bi, ci, di))]
                defaults = ["study", "group", "outcome", "freq"]; each = 4
            else
                cols = Any[study(2), _grp21(_rep_times([1, 2], k)), _tocol(_interleave(ai, ci)), _tocol(_interleave(bi, di))]
                defaults = ["study", "group", "out1", "out2"]
            end
        end
    elseif ms in _MIR2
        cols = Any[study(2), _grp21(_rep_times([1, 2], k)), _tocol(_interleave(V[:x1i], V[:x2i])), _tocol(_interleave(V[:t1i], V[:t2i]))]
        defaults = ["study", "group", "events", "ptime"]
    elseif ms in _MMD
        cols = Any[study(2), _grp21(_rep_times([1, 2], k)), _tocol(_interleave(V[:m1i], V[:m2i])),
                   _tocol(_interleave(V[:sd1i], V[:sd2i])), _tocol(_interleave(V[:n1i], V[:n2i]))]
        defaults = ["study", "group", "mean", "sd", "n"]
    elseif ms in _MCOR
        cols = Any[study(1), _tocol(V[:ri]), _tocol(V[:ni])]
        defaults = ["study", "r", "n"]; each = 1
    elseif ms in _MPR
        if vlong
            cols = Any[study(2), _grp21(_rep_times([1, 2], k)), _tocol(_interleave(V[:xi], V[:mi]))]
            defaults = ["study", "outcome", "freq"]
        else
            cols = Any[study(1), _tocol(V[:xi]), _tocol(V[:mi])]
            defaults = ["study", "out1", "out2"]; each = 1
        end
    elseif ms in _MIR1
        cols = Any[study(1), _tocol(V[:xi]), _tocol(V[:ti])]
        defaults = ["study", "events", "ptime"]; each = 1
    elseif ms in _MMN
        cols = Any[study(1), _tocol(V[:mi]), _tocol(V[:sdi]), _tocol(V[:ni])]
        defaults = ["study", "mean", "sd", "n"]; each = 1
    elseif ms in _MMC
        if ms in ("MC", "SMCC", "SMCRH", "ROMC", "CVRC")
            cols = Any[study(1), _tocol(V[:m1i]), _tocol(V[:m2i]), _tocol(V[:sd1i]), _tocol(V[:sd2i]), _tocol(V[:ni]), _tocol(V[:ri])]
            defaults = ["study", "mean1", "mean2", "sd1", "sd2", "n", "r"]
        else
            cols = Any[study(1), _tocol(V[:m1i]), _tocol(V[:m2i]), _tocol(V[:sd1i]), _tocol(V[:ni]), _tocol(V[:ri])]
            defaults = ["study", "mean1", "mean2", "sd1", "n", "r"]
        end
        each = 1
    else
        cols = Any[study(1), _tocol(V[:ai]), _tocol(V[:mi]), _tocol(V[:ni])]
        defaults = ["study", "alpha", "m", "n"]; each = 1; useDF = true
    end
    # R: counts and sizes that were supplied as integers stay integer (unless something was added to them)
    if to == "none"
        for (j, nm) in enumerate(defaults)
            cols[j] isa AbstractVector{Union{Missing,Float64}} || continue
            given = [v for v in (a[s] isa Symbol ? df[a[s]] : a[s] for s in _tl_sources(nm) if a[s] !== nothing)]
            (!isempty(given) && all(v -> eltype(v) <: Union{Missing,Integer} && !(eltype(v) <: Union{Missing,Bool}), given)) || continue
            all(z -> ismissing(z) || isinteger(z), cols[j]) && (cols[j] = Union{Missing,Int}[ismissing(z) ? missing : Int(z) for z in cols[j]])
        end
    end
    dat = RFrame(_setnames(defaults, var_names), cols)
    if doappend
        idx = each == 1 ? collect(1:k) : _rep_each(1:k, each)
        pre = _rows(_cols(df, avars), idx)
        dat = _cbind(pre, dat)
        useDF && (dat.names = _make_names(dat.names; unique=true))
    end
    dat.rownames = string.(1:nrow(dat))
    dat
end

# the arguments that a column of to_long() is made from
_tl_sources(nm) = startswith(nm, "out") || nm == "freq" ? (:ai, :bi, :ci, :di, :n1i, :n2i, :xi, :mi, :ni) :
    nm == "events" ? (:x1i, :x2i, :xi) : nm == "ptime" ? (:t1i, :t2i, :ti) : nm == "mean" ? (:m1i, :m2i, :mi) :
    nm == "mean1" ? (:m1i,) : nm == "mean2" ? (:m2i,) : nm == "sd" ? (:sd1i, :sd2i, :sdi) : nm == "sd1" ? (:sd1i,) :
    nm == "sd2" ? (:sd2i,) : nm == "n" ? (:n1i, :n2i, :ni) : nm == "r" ? (:ri,) : nm == "alpha" ? (:ai,) :
    nm == "m" ? (:mi,) : ()

"""
    to_table(measure; ai, bi, ci, di, ..., data=nothing, slab=nothing, subset=nothing, add=0.5, to="none",
             drop00=false, rows=nothing, cols=nothing, na_action="na.omit")

Translation of R `to.table()`. Returns an [`RArray`](@ref) of dimension (rows, cols, studies) with dimnames.
"""
function to_table(measure=nothing; ai=nothing, bi=nothing, ci=nothing, di=nothing, n1i=nothing, n2i=nothing,
                  x1i=nothing, x2i=nothing, t1i=nothing, t2i=nothing, m1i=nothing, m2i=nothing, sd1i=nothing,
                  sd2i=nothing, xi=nothing, mi=nothing, ri=nothing, ti=nothing, sdi=nothing, ni=nothing,
                  data=nothing, slab=nothing, subset=nothing, add=0.5, to="none", drop00=false,
                  rows=nothing, cols=nothing, na_action="na.omit")
    a = Dict{Symbol,Any}(:ai => ai, :bi => bi, :ci => ci, :di => di, :n1i => n1i, :n2i => n2i, :x1i => x1i,
                         :x2i => x2i, :t1i => t1i, :t2i => t2i, :m1i => m1i, :m2i => m2i, :sd1i => sd1i,
                         :sd2i => sd2i, :xi => xi, :mi => mi, :ri => ri, :ti => ti, :sdi => sdi, :ni => ni)
    p = _tl_prep("to.table", measure, a, data, slab, subset, add, to, drop00, na_action, false)
    ms, V, k, labs = p.measure, p.V, p.k, p.labs
    # each table: (row-wise) matrix entries; rows/cols defaults and lengths
    if ms in _M2X2
        ai, bi, ci, di = V[:ai], V[:bi], V[:ci], V[:di]
        if ms in ("MPRD", "MPRR", "MPOR")
            r0, c0 = ["Time1", "Time2"], ["Out1", "Out2"]
            cell = i -> [ai[i] + bi[i] ci[i] + di[i]; ai[i] + ci[i] bi[i] + di[i]]
        elseif ms in ("MPORC", "MPPETO")
            r0, c0 = ["Time1.Out1", "Time1.Out2"], ["Time2.Out1", "Time2.Out2"]
            cell = i -> [ai[i] bi[i]; ci[i] di[i]]
        else
            r0, c0 = ["Grp1", "Grp2"], ["Out1", "Out2"]
            cell = i -> [ai[i] bi[i]; ci[i] di[i]]
        end
        nr, nc = 2, 2
    elseif ms in _MIR2
        r0, c0 = ["Grp1", "Grp2"], ["Events", "Person-Time"]
        cell = i -> [V[:x1i][i] V[:t1i][i]; V[:x2i][i] V[:t2i][i]]
        nr, nc = 2, 2
    elseif ms in _MMD
        r0, c0 = ["Grp1", "Grp2"], ["Mean", "SD", "n"]
        cell = i -> [V[:m1i][i] V[:sd1i][i] V[:n1i][i]; V[:m2i][i] V[:sd2i][i] V[:n2i][i]]
        nr, nc = 2, 3
    elseif ms in _MCOR
        r0, c0 = ["Grp"], ["r", "n"]
        cell = i -> reshape([V[:ri][i], V[:ni][i]], 1, 2)
        nr, nc = 1, 2
    elseif ms in _MPR
        r0, c0 = ["Grp"], ["Out1", "Out2"]
        cell = i -> reshape([V[:xi][i], V[:mi][i]], 1, 2)
        nr, nc = 1, 2
    elseif ms in _MIR1
        r0, c0 = ["Grp"], ["Events", "Person-Time"]
        cell = i -> reshape([V[:xi][i], V[:ti][i]], 1, 2)
        nr, nc = 1, 2
    elseif ms in _MMN
        r0, c0 = ["Grp"], ["Mean", "SD", "n"]
        cell = i -> reshape([V[:mi][i], V[:sdi][i], V[:ni][i]], 1, 3)
        nr, nc = 1, 3
    elseif ms in _MMC
        r0 = ["Grp"]
        if ms in ("MC", "SMCC", "SMCRH", "ROMC", "CVRC")
            c0 = ["Mean1", "Mean2", "SD1", "SD2", "n", "r"]
            cell = i -> reshape([V[:m1i][i], V[:m2i][i], V[:sd1i][i], V[:sd2i][i], V[:ni][i], V[:ri][i]], 1, 6)
            nc = 6
        else
            c0 = ["Mean1", "Mean2", "SD1", "n", "r"]
            cell = i -> reshape([V[:m1i][i], V[:m2i][i], V[:sd1i][i], V[:ni][i], V[:ri][i]], 1, 5)
            nc = 5
        end
        nr = 1
    else
        r0, c0 = ["Grp"], ["alpha", "m", "n"]
        cell = i -> reshape([V[:ai][i], V[:mi][i], V[:ni][i]], 1, 3)
        nr, nc = 1, 3
    end
    # rows / cols (missing() in R -> `nothing` here); error texts as in R
    if rows === nothing
        rows = r0
    elseif length(rows) != nr
        _stop(nr == 2 ? "Group names not of length 2." : "Group names not of length 1.")
    end
    if cols === nothing
        cols = c0
    elseif length(cols) != nc
        _stop("Outcome names not of length $nc.")
    end
    dat = fill(NaN, nr, nc, k)
    for i in 1:k
        dat[:, :, i] = cell(i)
    end
    RArray(dat; dimnames=(String.(rows), String.(cols), String.(_aschar(labs))))
end

# =============================================================================================
# to_wide
# =============================================================================================

"R's .shorten(): shortest prefix length keeping the (sorted) levels distinguishable"
function _shorten(x::Vector{String}, minlen)
    ux = sort(unique(x); lt=_collate_lt)
    n = length(ux)
    maxlen = maximum(length.(ux))
    l = maxlen
    for ll in 1:maxlen
        l = ll
        up = sort(unique([first(s, ll) for s in x]); lt=_collate_lt)
        if length(up) == n && all(i -> first(ux[i], ll) == up[i], 1:n)
            break
        end
    end
    if minlen !== nothing && l < minlen
        minlen = Int(minlen)
        minlen > maxlen && (minlen = maxlen)
        l = minlen
    end
    String[first(s, l) for s in x]
end

"""
    to_wide(data; study, grp, ref=nothing, grpvars, postfix=[".1",".2"], addid=true, addcomp=true,
            adddesign=true, minlen=2, var_names=["id","comp","design"])

Translation of R `to.wide()`. `study`/`grp` are a column name (partial matching as `charmatch`) or a position;
`grpvars` names or positions. Returns an [`RFrame`](@ref) (or, as R does when every study has a single
arm, an [`RList`](@ref)).
"""
function to_wide(data=nothing; study=nothing, grp=nothing, ref=nothing, grpvars=nothing, postfix=[".1", ".2"],
                 addid=true, addcomp=true, adddesign=true, minlen=2, var_names=["id", "comp", "design"])
    data === nothing && _stop("Argument 'data' must be specified.")
    df = _as_frame(data)
    varnames = df.names
    nvars = length(varnames)

    length(var_names) != 3 && _stop("Argument 'var.names' must of length 3.")
    var_names isa AbstractVector && all(e -> e isa AbstractString, var_names) ||
        _stop("Argument 'var.names' must of vector with character strings.")
    vn = String.(var_names)
    mk = _make_names(vn; unique=true)
    if any(vn .!= mk)
        vn = mk
        @warn "Argument 'var.names' does not contain syntactically valid variable names.\nVariable names adjusted to: var.names = c('$(vn[1])','$(vn[2])','$(vn[3])')."
    end

    function varpos(x, what)
        x === nothing && _stop("Argument '$what' must be specified.")
        (x isa AbstractVector ? length(x) : 1) != 1 && _stop("Argument '$what' must of length 1.")
        x isa AbstractVector && (x = x[1])
        (x isa AbstractString || (x isa Real && !(x isa Bool))) ||
            _stop("Argument '$what' must either be a character string or a scalar.")
        if x isa AbstractString
            p = _charmatch(x, varnames)
            (p === nothing || p == 0) && _stop("Could not find or uniquely identify variable specified via the '$what' argument.")
            return p
        end
        p = round(Int, x)
        (p < 1 || p > nvars) && _stop("Specified position of '$what' variable does not exist in the data frame.")
        p
    end

    study_pos = varpos(study, "study")
    studyv = df.columns[study_pos]
    any(_isna, studyv isa RFactor ? studyv.codes : studyv) && _stop("Variable specified via 'study' argument should not contain missing values.")
    grp_pos = varpos(grp, "grp")
    grpv = df.columns[grp_pos]
    any(_isna, grpv isa RFactor ? grpv.codes : grpv) && _stop("Variable specified via 'grp' argument should not contain missing values.")

    lvls = grpv isa RFactor ? copy(grpv.levels) : _sort_unique(grpv)
    lvlstr = String[_str(l) for l in lvls]
    grplab = grpv isa RFactor ? labels(grpv) : Union{Missing,Any}[g for g in grpv]

    if ref === nothing
        # names(sort(table(grp), decreasing = TRUE)[1]): most frequent level, ties -> first level
        counts = [count(g -> !ismissing(g) && _str(g) == l, grplab) for l in lvlstr]
        ref = lvlstr[argmax(counts)]
    end
    (ref isa AbstractVector ? length(ref) : 1) != 1 && _stop("Argument 'ref' must be of length one.")
    ref isa AbstractVector && (ref = ref[1])
    refpos = _charmatch(_str(ref), lvlstr)
    (refpos === nothing || refpos == 0) && _stop("Could not find or uniquely identify reference group specified via the 'ref' argument.")

    # reorder levels so that the reference is last, and rows by study, then group
    order_lv = vcat(lvlstr[1:refpos - 1], lvlstr[refpos + 1:end], [lvlstr[refpos]])
    lvrank = Dict(l => i for (i, l) in enumerate(order_lv))
    grpkey = Int[lvrank[_str(g)] for g in grplab]
    skey = studyv isa RFactor ? Union{Missing,Int}[c for c in studyv.codes] : collect(studyv)
    ord = sort(collect(1:nrow(df)); alg=MergeSort, lt=(i, j) -> begin
        si, sj = skey[i], skey[j]
        if si != sj
            return _lt(si, sj)
        end
        grpkey[i] < grpkey[j]
    end)
    df = _rows(df, ord)
    studyv = df.columns[study_pos]
    grpv = df.columns[grp_pos]

    grpvars === nothing && _stop("argument \"grpvars\" is missing, with no default")
    gv = grpvars isa AbstractVector ? grpvars : [grpvars]
    (all(e -> e isa AbstractString, gv) || all(e -> e isa Real && !(e isa Bool), gv)) ||
        _stop("Argument 'grpvars' must either be a string or numeric vector.")
    local gpos::Vector{Int}
    if all(e -> e isa AbstractString, gv)
        raw = Union{Nothing,Int}[_charmatch(s, varnames) for s in gv]
        pos = unique(raw)
        any(p -> p === nothing || p == 0, pos) && _stop("Could not find or uniquely identify variable(s) specified via the 'grpvars' argument.")
        gpos = Int[p for p in pos]
    else
        pos = unique(Int[round(Int, x) for x in gv])
        (any(<(1), pos) | any(>(nvars), pos)) && _stop("Specified positions of 'grpvars' variables do not exist in the data frame.")
        gpos = pos
    end
    grp_pos in gpos || (gpos = vcat([grp_pos], gpos))
    gpos = unique(vcat([grp_pos], gpos))

    # ---- restructure into wide format (study groups in sorted-level order)
    slabels = studyv isa RFactor ? labels(studyv) : studyv
    skeys = studyv isa RFactor ? Union{Missing,Int}[c for c in studyv.codes] : collect(studyv)
    ulev = studyv isa RFactor ? sort(unique(Int[c for c in studyv.codes])) : _sort_unique(skeys)
    groups = [findall(i -> isequal(skeys[i], u), 1:nrow(df)) for u in ulev]
    ncolsnew = nvars + length(gpos)
    outrows_main = Int[]       # source row for the first block
    outrows_ref = Union{Nothing,Int}[]    # source row for the second block (nothing = NA, one-arm studies)
    for g in groups
        n = length(g)
        if n > 1
            for r in g[1:end - 1]
                push!(outrows_main, r); push!(outrows_ref, g[end])
            end
        elseif n == 1
            push!(outrows_main, g[1]); push!(outrows_ref, nothing)
        end
    end

    arms_per_study = length.(groups)
    # R quirk: when every study has a single arm, do.call(rbind, ...) of plain lists returns a list-matrix
    if all(==(1), arms_per_study)
        return _wide_all_onearm(df, gpos, outrows_main, nvars, postfix, addid, addcomp, adddesign, vn,
                                String[_str(slabels[g[1]]) for g in groups])
    end

    newnames = vcat(copy(df.names), df.names[gpos])
    cols = Any[]
    for j in 1:nvars
        push!(cols, _take(df.columns[j], outrows_main))
    end
    for j in gpos
        push!(cols, _take(df.columns[j], outrows_ref))
    end
    pf(i) = i <= length(postfix) ? String(postfix[i]) : "NA"
    for j in gpos
        newnames[j] = newnames[j] * pf(1)
    end
    for j in (nvars + 1):ncolsnew
        newnames[j] = newnames[j] * pf(2)
    end
    dat = RFrame(newnames, cols)
    dat.rownames = string.(1:nrow(dat))

    # ---- comp / design
    gl = grpv isa RFactor ? String.(labels(grpv)) : String[_str(g) for g in grpv]
    grps = _shorten(gl, minlen)
    comp = Union{Missing,String}[]
    design = Union{Missing,String}[]
    for g in groups
        x = grps[g]
        if length(x) > 1
            for i in 1:length(x) - 1
                push!(comp, x[i] * "-" * x[end])
                push!(design, join(x, "-"))
            end
        else
            push!(comp, missing)
            push!(design, missing)
        end
    end
    mat = length(unique(arms_per_study)) == 1 && arms_per_study[1] >= 3
    wrapc(v) = mat ? MatrixColumn(v) : v
    # R: dat[[name]] <- value (an existing column of that name is replaced in place)
    function setcol!(nm, val)
        p = findfirst(==(nm), dat.names)
        if p === nothing
            push!(dat.names, nm); push!(dat.columns, val)
        else
            dat.columns[p] = val
        end
    end
    addid && setcol!(vn[1], collect(1:nrow(dat)))
    addcomp && setcol!(vn[2], wrapc(comp))
    adddesign && setcol!(vn[3], wrapc(design))
    dat
end

# R returns an unnamed list-matrix flattened into a plain list in this degenerate case (see PROVENANCE)
function _wide_all_onearm(df, gpos, rows, nvars, postfix, addid, addcomp, adddesign, vn, snames)
    n = length(rows)
    nc = nvars + length(gpos)
    items = Any[]
    names = Union{Missing,String}[]
    pf(i) = i <= length(postfix) ? String(postfix[i]) : "NA"
    for c in 1:nc, r in 1:n
        if c <= nvars
            push!(items, _take(df.columns[c], [rows[r]]))
        else
            push!(items, Union{Missing,Bool}[missing])
        end
    end
    nm = Vector{Union{Missing,String}}(missing, nc)
    for j in gpos
        nm[j] = "" * pf(1)
    end
    for j in (nvars + 1):nc
        nm[j] = "NA" * pf(2)
    end
    # names(dat) <- (length nc) on a list of length n*nc: the remaining names are NA
    for q in 1:n * nc
        push!(names, q <= nc ? nm[q] : missing)
    end
    if addid
        push!(items, collect(1:n)); push!(names, vn[1])
    end
    # R: unlist(sapply(split(grps, study), restruct)) keeps the study labels as names, and a list (unlike a data frame) keeps them
    PM = parentmodule(@__MODULE__)
    NV = isdefined(PM, :NamedVec) ? PM.NamedVec : (nms, v) -> v     # a standalone include of this file has no NamedVec
    if addcomp
        push!(items, NV(snames, Union{Missing,Bool}[missing for _ in 1:n])); push!(names, vn[2])
    end
    if adddesign
        push!(items, NV(snames, Union{Missing,Bool}[missing for _ in 1:n])); push!(names, vn[3])
    end
    RList(items, names)
end

# =============================================================================================
# bldiag / blsplit
# =============================================================================================

_is_rlist(x) = x isa RList || (x isa AbstractVector && !(eltype(x) <: Union{Missing,Number,Bool,AbstractString}))
_dense(x::AbstractMatrix) = x isa RArray ? _dense(x.data) : x isa SparseMatrixCSC ? Matrix(x) : x
function _f64(x)
    x isa Bool && return Float64(x)
    _isna(x) && return NaN
    if x isa AbstractString
        v = tryparse(Float64, x)
        v === nothing && @warn "NAs introduced by coercion"
        return v === nothing ? NaN : v
    end
    Float64(x)
end

# R: as.numeric() of one element of a block: NA (missing) stays NA, NaN stays NaN; a string is parsed (NA with a warning if it fails)
function _f64m(x)
    (x === nothing || ismissing(x)) && return missing
    x isa Bool && return Float64(x)
    if x isa AbstractString
        v = tryparse(Float64, strip(x))
        v === nothing && (@warn "NAs introduced by coercion"; return missing)
        return v
    end
    Float64(x)
end
# R: diag(list(...)): a list whose elements all have length one is coerced to a numeric vector; anything else cannot be
function _listnum(l)
    items = l isa RList ? l.items : l
    all(e -> e isa Union{Number,Missing,AbstractString,Bool,Nothing}, items) || _stop("'list' object cannot be coerced to type 'double'")
    Any[_f64m(e) for e in items]
end
_nomissing(m::AbstractMatrix{Float64}) = m
_nomissing(m::AbstractMatrix) = any(ismissing, m) ? m : Matrix{Float64}(m)

"""
    bldiag(mats...; order=nothing, ordered=false)

Translation of R `bldiag()`: block-diagonal matrix from matrices, scalars (1x1), vectors (diagonal matrices) or a
single list of these. `order` permutes rows/columns; set `ordered=true` when `order` is itself the result
of `order(...)` (R detects this by the deparsed expression). Returns a `Matrix{Float64}` (or an
[`RArray`](@ref) with `vcovmat = true` when any argument is a `vcovmat`).
"""
function bldiag(mats...; order=nothing, ordered::Bool=false)
    mlist = Any[mats...]
    if length(mlist) == 1 && _is_rlist(mlist[1])
        l = mlist[1]
        mlist = Any[x for x in (l isa RList ? l.items : l)]
    end
    vcm = any(x -> x isa RArray && x.vcovmat, mlist)
    mm = Matrix{Union{Missing,Float64}}[]
    for x in mlist
        if x isa AbstractMatrix
            push!(mm, Union{Missing,Float64}[_f64m(e) for e in _dense(x)])
        elseif x === nothing
            push!(mm, zeros(0, 0))
        elseif _is_rlist(x)
            v = _listnum(x)
            m = Matrix{Union{Missing,Float64}}(zeros(length(v), length(v)))
            for i in eachindex(v); m[i, i] = v[i]; end
            push!(mm, m)
        elseif x isa AbstractString
            push!(mm, fill(_f64m(x), 1, 1))
        elseif x isa AbstractVector
            v = Any[_f64m(e) for e in x]
            m = Matrix{Union{Missing,Float64}}(zeros(length(v), length(v)))
            for i in eachindex(v); m[i, i] = v[i]; end
            push!(mm, m)
        else
            push!(mm, fill(_f64m(x), 1, 1))
        end
    end
    is00 = [size(m, 1) == 0 || size(m, 2) == 0 for m in mm]
    all(is00) && return Matrix{Bool}(undef, 0, 0)
    mm = mm[.!is00]
    nr = sum(size(m, 1) for m in mm)
    nc = sum(size(m, 2) for m in mm)
    out = Matrix{Union{Missing,Float64}}(zeros(nr, nc))
    ro = co = 0
    for m in mm
        out[ro + 1:ro + size(m, 1), co + 1:co + size(m, 2)] = m
        ro += size(m, 1); co += size(m, 2)
    end
    if order !== nothing
        nr != nc && _stop("Can only use 'order' argument for square matrices.")
        length(order) != nr && _stop("Length of the 'order' argument ($(length(order))) does not correspond to the dimensions of the matrix ($(nr)x$(nc)).")
        sv = ordered ? Int[round(Int, x) for x in order] : _order(order)
        new = copy(out)
        new[sv, sv] = out
        out = new
    end
    out = _nomissing(out)
    vcm ? RArray(out; vcovmat=true) : out
end

_matchfun(f::Function) = f
# R function names that mean something else in Julia (or live elsewhere): match.fun() finds R's version
_rmat_t(x) = x isa AbstractMatrix ? Matrix(transpose(x)) : x
# blsplit() hands `args` to the function (R: do.call(fun, c(block, args))), so mean, sum, max and min take R's own arguments:
# mean(x, trim = 0, na.rm = FALSE, ...) and sum / max / min(..., na.rm = FALSE). `na.rm` can also be written `na_rm` (a NamedTuple key).
_rna(e) = ismissing(e) || (e isa AbstractFloat && isnan(e))
_rnarm(kw) = get(kw, Symbol("na.rm"), get(kw, :na_rm, false)) === true
function _rmat_mean(x, pos...; kw...)
    trim = length(pos) >= 1 ? pos[1] : get(kw, :trim, 0)       # R: the second and third positional arguments are trim and na.rm
    narm = length(pos) >= 2 ? pos[2] === true : _rnarm(kw)
    v = vec([e for e in x])
    narm && (v = filter(!_rna, v))
    any(ismissing, v) && return missing
    n = length(v)
    n == 0 && return NaN
    if trim > 0                                                # R mean.default: NA if any NA, the median from trim = 0.5, else drop floor(n * trim) values at each end
        any(_rna, v) && return missing
        v = Base.sort(v)
        trim >= 0.5 && return isodd(n) ? v[(n + 1) ÷ 2] : (v[n ÷ 2] + v[n ÷ 2 + 1]) / 2
        lo = floor(Int, n * trim) + 1
        v = v[lo:(n + 1 - lo)]
    end
    sum(v) / length(v)
end
# sum, max, min: any further value (named or not, except na.rm) is part of the data, as in R's sum(...), max(...), min(...)
function _rmat_agg(f, empty, x, pos...; kw...)
    isempty(pos) && isempty(kw) && return f(x)
    v = Any[]; append!(v, x)
    for a in pos; a isa Union{AbstractArray,Tuple} ? append!(v, a) : push!(v, a); end
    for (k, a) in kw
        k in (Symbol("na.rm"), :na_rm) && continue
        a isa Union{AbstractArray,Tuple} ? append!(v, a) : push!(v, a)
    end
    _rnarm(kw) && (v = filter(!_rna, v))
    any(ismissing, v) && return missing
    if isempty(v)
        f === sum || @warn "no non-missing arguments to $(f === maximum ? "max" : "min"); returning $(f === maximum ? "-Inf" : "Inf")"
        return empty
    end
    f(Float64[e for e in v])
end
_rmat_cov2cor(x) = (d = 1 ./ sqrt.(diag(x)); d .* x .* d')
_RFUNS = Dict{String,Function}("t" => _rmat_t, "solve" => x -> inv(Matrix(x)), "mean" => _rmat_mean, "sqrt" => x -> sqrt.(x),
                               "exp" => x -> exp.(x), "log" => x -> log.(x), "abs" => x -> abs.(x), "cov2cor" => _rmat_cov2cor,
                               "round" => (x, dig=0; digits=dig) -> (e -> ismissing(e) ? e : parentmodule(@__MODULE__)._rround(e, digits)).(x),
                               "sum" => (x, a...; kw...) -> _rmat_agg(sum, 0.0, x, a...; kw...),
                               "max" => (x, a...; kw...) -> _rmat_agg(maximum, -Inf, x, a...; kw...),
                               "min" => (x, a...; kw...) -> _rmat_agg(minimum, Inf, x, a...; kw...), "diag" => x -> diag(x))
function _matchfun(s::AbstractString)
    haskey(_RFUNS, s) && return _RFUNS[s]
    sym = Symbol(s)
    for m in (Base, LinearAlgebra)
        isdefined(m, sym) && return getfield(m, sym)
    end
    _stop("object '$s' of mode 'function' was not found")
end

# lapply-style call: positional values and `Pair{Symbol}` keyword entries
function _docall(f, x, args)
    pos = Any[]
    kw = Pair{Symbol,Any}[]
    if args !== nothing
        items = args isa NamedTuple ? [k => v for (k, v) in pairs(args)] : args isa AbstractDict ? [Symbol(k) => v for (k, v) in args] : collect(args)
        for it in items
            if it isa Pair
                push!(kw, Symbol(it.first) => it.second)
            else
                push!(pos, it)
            end
        end
    end
    f(x, pos...; kw...)
end

_na1(a) = ismissing(a) || (a isa AbstractFloat && isnan(a))
function _issymm(x::AbstractMatrix)
    nr, nc = size(x)
    nr == nc || return false
    if x isa RArray
        rn, cn = x.dimnames
        (rn === nothing) != (cn === nothing) && return false
        rn !== nothing && !isequal(rn, cn) && return false
    end
    d = _dense(x)
    tol = 100 * eps()
    s = 0.0; t = 0.0; cnt = 0
    for i in 1:nr, j in 1:nc
        a, b = d[i, j], d[j, i]
        (_na1(a) != _na1(b)) && return false
        (_na1(a) || _na1(b)) && continue
        s += abs(a - b); t += abs(a); cnt += 1
    end
    cnt == 0 && return true
    xy = s / cnt
    tm = t / cnt
    (isfinite(tm) && tm > tol) ? xy / tm < tol : xy < tol
end

"""
    blsplit(x; cluster, fun=nothing, args=nothing, sort=false)

Translation of R `blsplit()`: split a symmetric matrix into its diagonal blocks by `cluster`; optionally apply
`fun` (a function or the name of one) to each block (`args`: positional values and `Symbol => value`
pairs, or a `NamedTuple`). Returns an [`RList`](@ref) named by the clusters.
"""
function blsplit(x; cluster=nothing, fun=nothing, args=nothing, sort::Bool=false)
    cluster === nothing && _stop("Must specify the 'cluster' variable.")
    x isa AbstractMatrix || _stop("Argument 'x' must be a matrix.")
    _issymm(x) || _stop("Argument 'x' must be a symmetric matrix.")
    k = size(x, 1)
    length(cluster) != k && _stop("Length of the variable specified via 'cluster' ($(length(cluster))) does not correspond to the dimensions of the matrix ($(k)x$(k)).")
    isfac = cluster isa RFactor
    vals = isfac ? labels(cluster) : collect(cluster)
    vals = Any[_isna(v) ? missing : v for v in vals]
    clusters = unique(vals)
    if sort
        nn = filter(!ismissing, clusters)
        if isfac
            rk = Dict(l => i for (i, l) in enumerate(cluster.levels))
            clusters = Base.sort(nn; by=l -> rk[l])
        else
            clusters = Base.sort(nn; lt=_lt)
        end
    end
    res = Any[]
    for c in clusters
        mask = Union{Missing,Bool}[ismissing(c) || ismissing(v) ? missing : isequal(v, c) for v in vals]
        push!(res, _subblock(x, mask))
    end
    nms = Union{Missing,String}[ismissing(c) ? missing : _str(c) for c in clusters]
    if fun !== nothing
        f = _matchfun(fun)
        if args === nothing
            res = Any[f(r) for r in res]
        else
            res = Any[_docall(f, r, args) for r in res]
        end
    end
    RList(res, nms)
end

function _subblock(x::AbstractMatrix, mask)
    idx = Union{Nothing,Int}[]
    for (i, m) in enumerate(mask)
        ismissing(m) ? push!(idx, nothing) : (m && push!(idx, i))
    end
    d = _dense(x)
    n = length(idx)
    # R: NA rows/columns for an NA cluster value, and NA stays NA (missing), not NaN
    blk = Matrix{Union{Missing,Float64}}(undef, n, n)
    for (a, i) in enumerate(idx), (b, j) in enumerate(idx)
        blk[a, b] = (i === nothing || j === nothing) ? missing : (ismissing(d[i, j]) ? missing : Float64(d[i, j]))
    end
    any(ismissing, blk) || (blk = Matrix{Float64}(blk))
    if x isa RArray
        dn = ntuple(2) do d_
            nm = x.dimnames[d_]
            nm === nothing ? nothing : Union{Missing,String}[i === nothing ? missing : nm[i] for i in idx]
        end
        data = x.data isa SparseMatrixCSC ? sparse(Matrix{Float64}(coalesce.(blk, NaN))) : blk
        return RArray(data; dimnames=dn, vcovmat=x.vcovmat)
    end
    x isa SparseMatrixCSC ? sparse(Matrix{Float64}(coalesce.(blk, NaN))) : blk
end

# =============================================================================================
# rcalc
# =============================================================================================

"a numeric argument as Vector{Float64} (NaN = NA); `nothing` stays `nothing`"
_numarg(x) = x === nothing ? nothing : x isa AbstractVector ? Float64[_isna(e) ? NaN : Float64(e) for e in x] : Float64[_isna(x) ? NaN : Float64(x)]

"""
    rcalc(x; ni, data=nothing, rtoz=false, nfun="min", sparse=false, upper=false, simplify=true, rowid=nothing,
          vnames=nothing, noid=nothing, extra...)

Translation of R `rcalc()`: from a correlation matrix, a list of matrices, or a formula (`RFormula`, e.g.
`RFormula("ri ~ var1 + var2 | study")`) plus `data`, compute the stacked correlations and the Olkin-Finn
(1995) sampling covariance matrix. `ni` is a number/vector (or, with a formula, a `Symbol` naming a column
of `data` or a vector of length nrow(data)). Unknown keyword arguments are disregarded with a warning, as
R does. Returns `(dat = RFrame, V = RArray)`; `(dat = nothing, V = nothing)` for a 1x1/0x0 matrix; an
[`RList`](@ref) of such results when `simplify = false`.
"""
function rcalc(x; ni=nothing, data=nothing, rtoz::Bool=false, nfun="min", sparse::Bool=false,
               upper::Bool=false, simplify::Bool=true, rowid=nothing, vnames=nothing, noid=nothing, extra...)
    (x isa RFormula || x isa AbstractMatrix || _is_rlist(x)) ||
        _stop("Argument 'x' must be either a formula, a matrix, or a list of matrices.")
    ni === nothing && _stop("Argument 'ni' must be specified.")
    if nfun isa AbstractString
        cand = [s for s in ("min", "harmonic", "mean") if startswith(s, nfun)]
        exact = [s for s in ("min", "harmonic", "mean") if s == nfun]
        nfun = length(exact) == 1 ? exact[1] : length(cand) == 1 ? cand[1] :
               _stop("'arg' should be one of “min”, “harmonic”, “mean”")
    end
    if !isempty(extra)
        nm = collect(keys(extra))
        @warn "Extra argument$(length(nm) > 1 ? "s " : " ")($(join(["'$k'" for k in nm], ", "))) disregarded."
    end

    if x isa RFormula
        data === nothing && _stop("Must specify the 'data' argument when 'x' is a formula.")
        df = _as_frame(data)
        niv = ni isa Symbol ? (haskey(df, ni) ? collect(df[ni]) : _stop("Cannot find the object/variable ('$ni') specified for the 'ni' argument.")) : ni
        niv = _tonum(niv, "ni")
        for v in x.vars
            haskey(df, v) || _stop("object '$v' not found")
        end
        dcols = Any[df[v] for v in x.vars]
        dnames = copy(x.vars)
        nd = length(dcols)
        if nd == 3
            push!(dcols, fill(1.0, nrow(df)))
            push!(dnames, "V4")
            noid = true
        else
            noid = false
        end
        vn = copy(dnames)
        length(dcols) != 4 && _stop("Formula should contain 4 variables, but contains $(length(dcols)) variables.")
        c2 = _aschar_any(dcols[2]); c3 = _aschar_any(dcols[3])
        (any(ismissing, c2) || any(ismissing, c3)) && _stop("No missing values allowed in variable identifiers.")
        idcol = dcols[4]
        length(niv) != nrow(df) && _stop("Argument 'ni' must be of the same length as the data frame specified via 'data'.")
        idlab = _aschar_any(idcol)
        any(ismissing, idlab) && _stop("No missing values allowed in study identifier.")
        idv1 = String[string(i, ".", a) for (i, a) in zip(idlab, c2)]
        idv2 = String[string(i, ".", b) for (i, b) in zip(idlab, c3)]
        for i in eachindex(idv1)
            if _collate_cmp(idv1[i], idv2[i]) > 0
                idv1[i], idv2[i] = idv2[i], idv1[i]
            end
        end
        rid = String[string(a, ".", b) for (a, b) in zip(idv1, idv2)]

        # split by study id: levels in sorted order (factor: its levels)
        if idcol isa RFactor
            lv = idcol.levels
            groups = [findall(c -> !ismissing(c) && c == i, idcol.codes) for i in eachindex(lv)]
            gnames = copy(lv)
        else
            ulev = _sort_unique(idcol)
            groups = [findall(e -> isequal(e, u), idcol) for u in ulev]
            gnames = String[_str(u) for u in ulev]
        end
        Rlist = Any[]
        nmi = fill(NaN, length(groups))
        for (gi, g) in enumerate(groups)
            nig = niv[g]
            sid = isempty(g) ? nothing : idlab[g[1]]
            any(e -> !isnan(e) && e <= 0, nig) && _stop("One or more sample sizes are <= 0 in study $sid.")
            nn = filter(!isnan, nig)
            if nfun isa Function
                r = nfun(nig)
                (r isa AbstractArray && length(r) != 1) && _stop("Function specified via 'nfun' does not return a single value.")
                nmi[gi] = Float64(r isa AbstractArray ? r[1] : r)
            elseif nfun == "min"
                if isempty(nn)
                    @warn "no non-missing arguments to min; returning Inf"
                    nmi[gi] = Inf
                else
                    nmi[gi] = minimum(nn)
                end
            elseif nfun == "harmonic"
                nmi[gi] = 1 / (isempty(nn) ? NaN : sum(1 ./ nn) / length(nn))
            else
                nmi[gi] = isempty(nn) ? NaN : sum(nn) / length(nn)
            end
            v1 = String[ismissing(e) ? "NA" : e for e in c2[g]]
            v2 = String[ismissing(e) ? "NA" : e for e in c3[g]]
            v12 = String[string(a, ".", b) for (a, b) in zip(v1, v2)]
            eq = v1 .== v2
            if any(eq)
                _stop("Identical var1-var2 pair$(sum(eq) >= 2 ? "s" : "") ($(join(v12[eq], ", "))) in study $sid.")
            end
            dup = [i > 1 && v12[i] in view(v12, 1:i - 1) for i in eachindex(v12)]
            if any(dup)
                _stop("Duplicated var1-var2 pair$(sum(dup) >= 2 ? "s" : "") ($(join(v12[dup], ", "))) in study $sid.")
            end
            ri = _tonum(collect(dcols[1][g]), "ri")
            any(e -> !isnan(e) && abs(e) > 1, ri) && _stop("One or more correlations are > 1 or < -1 in study $sid.")
            vars = sort(unique(vcat(v1, v2)); lt=_collate_lt)
            nv = length(vars)
            Ri = fill(NaN, nv, nv)
            for i in 1:nv
                Ri[i, i] = 1.0
            end
            pos = Dict(v => i for (i, v) in enumerate(vars))
            for j in eachindex(v1)
                Ri[pos[v1[j]], pos[v2[j]]] = ri[j]
                Ri[pos[v2[j]], pos[v1[j]]] = ri[j]
            end
            push!(Rlist, RArray(Ri; dimnames=(vars, vars)))
        end
        return rcalc(RList(Rlist, Union{Missing,String}[g for g in gnames]); ni=nmi, simplify=simplify, rtoz=rtoz,
                     sparse=sparse, rowid=rid, vnames=vn, noid=noid)
    end

    if _is_rlist(x)
        xs = x isa RList ? x.items : collect(x)
        xnames = x isa RList ? x.names : nothing
        k = length(xs)
        niv = _numarg(ni)
        k != length(niv) && _stop("Argument 'ni' must be of the same length as there are elements in 'x'.")
        res = Any[]
        for i in 1:k
            # R passes upper=upper through `...` of the inner call, whose .chkdots() then reports it
            upper && @warn "Extra argument ('upper') disregarded."
            push!(res, rcalc(xs[i]; ni=niv[i], upper=upper, rtoz=rtoz, sparse=sparse, rowid=rowid, vnames=vnames,
                             noid=noid, extra...))
        end
        nms = xnames === nothing ? Union{Missing,String}[string(i) for i in 1:k] : xnames
        if simplify
            ki = [r.dat === nothing ? 0 : nrow(r.dat) for r in res]
            ids = Union{Missing,String}[nms[i] for i in 1:k for _ in 1:ki[i]]
            dats = [r.dat for r in res if r.dat !== nothing]
            cols = Any[]
            names_ = String["id"]
            push!(cols, ids)
            if !isempty(dats)
                for (j, nm) in enumerate(dats[1].names)
                    push!(names_, nm)
                    push!(cols, _vcat_cols([d.columns[j] for d in dats]))
                end
            end
            dat = RFrame(names_, cols)
            Vs = Any[r.V for r in res if r.V !== nothing]
            if sparse
                V = _bdiag_sparse(Vs)
            else
                Vb = isempty(Vs) ? Matrix{Bool}(undef, 0, 0) : bldiag(Vs)
                V = Vb isa RArray ? Vb : RArray(Matrix{Float64}(Vb); vcovmat=false)
            end
            rn = Union{Missing,String}[]
            for r in res
                r.V === nothing && continue
                append!(rn, r.V.dimnames[1])
            end
            vcm = V isa RArray && V.vcovmat
            V = RArray(V.data; dimnames=(rn, rn), vcovmat=vcm)
            if rowid !== nothing
                key = String[string(dat["id"][i], ".", dat["var1"][i], ".", dat["id"][i], ".", dat["var2"][i]) for i in 1:nrow(dat)]
                pos = Union{Nothing,Int}[(p = findfirst(==(r), key); p) for r in rowid]
                dat = _rows(dat, pos)
                V = _vsub(V, pos)
            end
            if vnames !== nothing
                dat.names[1] = vnames[4]; dat.names[2] = vnames[2]; dat.names[3] = vnames[3]
                dat.names[4] = string(vnames[2], ".", vnames[3])
            end
            if noid !== nothing && noid
                deleteat!(dat.names, 1); deleteat!(dat.columns, 1)
            end
            dat.rownames = string.(1:nrow(dat))
            return (dat = dat, V = V)
        else
            return RList(Any[r for r in res], Union{Missing,String}[n for n in nms])
        end
    end

    # ---- a single matrix
    x isa AbstractMatrix || _stop("Argument 'x' must be a matrix.")
    nr, nc = size(x)
    nr != nc && _stop("Argument 'x' must be a square matrix.")
    dimsx = nr
    dnames = String["x$i" for i in 1:dimsx]
    if x isa RArray
        x.dimnames[1] !== nothing && (dnames = String.(x.dimnames[1]))
        x.dimnames[2] !== nothing && (dnames = String.(x.dimnames[2]))
    end
    dimsx <= 1 && return (dat = nothing, V = nothing)
    xm = Matrix{Float64}(map(_f64, _dense(x)))      # a `missing` is R's NA, as NaN is
    xs = copy(xm)
    for i in 1:dimsx, j in 1:dimsx
        if upper
            i > j && (xs[i, j] = xm[j, i])
        else
            i < j && (xs[i, j] = xm[j, i])
        end
    end
    I = Int[]; J = Int[]
    for c in 1:dimsx, r in 1:dimsx
        if upper ? r < c : r > c
            push!(I, r); push!(J, c)
        end
    end
    ri = Float64[xs[I[q], J[q]] for q in eachindex(I)]
    any(e -> !isnan(e) && abs(e) > 1, ri) && _stop("One or more correlations are > 1 or < -1.")
    niv = _numarg(ni)
    (length(niv) == 1 && !isnan(niv[1]) && niv[1] <= 0) && _stop("One or more sample sizes are <= 0.")
    rtoz && (ri = atanh.(ri))
    dimsV = length(ri)
    V = fill(NaN, dimsV, dimsV)
    for ro in 1:dimsV, co in 1:dimsV
        i, j, kk, l = I[ro], J[ro], I[co], J[co]
        v = ((0.5 * xs[i, j] * xs[kk, l] * (xs[i, kk]^2 + xs[i, l]^2 + xs[j, kk]^2 + xs[j, l]^2) +
              xs[i, kk] * xs[j, l] + xs[i, l] * xs[j, kk]) -
             (xs[i, j] * xs[i, kk] * xs[i, l] + xs[j, i] * xs[j, kk] * xs[j, l] + xs[kk, i] * xs[kk, j] * xs[kk, l] +
              xs[l, i] * xs[l, j] * xs[l, kk]))
        if rtoz
            v = v / ((1 - xs[i, j]^2) * (1 - xs[kk, l]^2))
        end
        V[ro, co] = v
    end
    if length(niv) == 1 && !isnan(niv[1]) && niv[1] >= 5
        V = rtoz ? V ./ (niv[1] - 3) : V ./ (niv[1] - 1)
    else
        V = fill(NaN, dimsV, dimsV)
    end
    d1 = String[]; d2 = String[]
    for q in eachindex(I)
        a, b = dnames[I[q]], dnames[J[q]]
        if _collate_cmp(a, b) > 0
            a, b = b, a
        end
        push!(d1, a); push!(d2, b)
    end
    v12 = String[string(a, ".", b) for (a, b) in zip(d1, d2)]
    Vr = RArray(V; dimnames=(v12, v12), vcovmat=!sparse)
    n = dimsV
    nin = length(niv)
    (nin == 0 || n % nin != 0) && _stop("arguments imply differing number of rows: $n, $nin")
    nicol = nin == 1 && isnan(niv[1]) ? Union{Missing,Bool}[missing for _ in 1:n] :
            _tocol(Float64[niv[(q - 1) % nin + 1] for q in 1:n])
    dat = RFrame(["var1", "var2", "var1.var2", "yi", "ni"], Any[Union{Missing,String}[d for d in d1], Union{Missing,String}[d for d in d2],
                 Union{Missing,String}[d for d in v12], _tocol(ri), nicol])
    (dat = dat, V = Vr)
end

_aschar_any(c::RFactor) = labels(c)
_aschar_any(c::AbstractVector) = Union{Missing,String}[_isna(e) && !(e isa AbstractString) ? missing : (e isa AbstractString ? String(e) : _str(e)) for e in c]

function _vcat_cols(cs)
    c1 = cs[1]
    if c1 isa RFactor
        return RFactor(c1.levels, reduce(vcat, [c.codes for c in cs]))
    end
    reduce(vcat, [collect(c) for c in cs])
end

function _bdiag_sparse(Vs)
    isempty(Vs) && return RArray(sparse(zeros(0, 0)))
    n = sum(size(v, 1) for v in Vs)
    out = zeros(n, n)
    o = 0
    for v in Vs
        m = size(v, 1)
        out[o + 1:o + m, o + 1:o + m] = _dense(v)
        o += m
    end
    RArray(sparse(out))
end

function _vsub(V::RArray, pos)
    d = _dense(V)
    n = length(pos)
    out = fill(NaN, n, n)
    for (a, i) in enumerate(pos), (b, j) in enumerate(pos)
        (i === nothing || j === nothing) || (out[a, b] = d[i, j])
    end
    rn = Union{Missing,String}[i === nothing ? missing : V.dimnames[1][i] for i in pos]
    RArray(V.data isa SparseMatrixCSC ? sparse(out) : out; dimnames=(rn, rn), vcovmat=V.vcovmat)
end

end # module Reshape
