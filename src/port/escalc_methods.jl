# SPDX-License-Identifier: GPL-2.0-only
#
# Escalc-methods: translation of the methods of the "escalc" class of R metafor 5.3-4
# (pinned commit 0031b3e): R/methods.escalc.r (`[.escalc`, `$<-.escalc`, cbind.escalc, rbind.escalc),
# R/summary.escalc.r, R/print.escalc.r, R/aggregate.escalc.r and the internal helpers they use
# (.get.digits, .level, .psort, .applyolim, .chksubset, .getsubset, .make.unique, .getx, .chkpd,
# .anyNAv ...). Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# See PROVENANCE-escalc-methods.md for what follows R closely and what was adapted.
#
# HOW THIS FILE IS INCLUDED. It is a self-contained submodule (`EscalcMethods`) so that its R-like data
# types cannot clash with names of other slices. It must be included INSIDE `module Metafor`, after
# `print_s5.jl` (it imports `Escalc`, `head` and the print helpers from the parent module):
#
#     include("escalc_methods.jl")        # in Metafor.jl, after include("print_s5.jl")
#     using .EscalcMethods               # (optional) re-export names listed in EXPORTS-escalc-methods.txt
#
# The pilot struct `Escalc` (src/port/escalc.jl) holds only yi/vi (+ data columns); an R "escalc" object is a
# data frame carrying attributes (yi.names, digits, ni/slab/measure on the yi column, row names ...). The faithful
# carrier of that state is `EscalcFrame` below; every method here accepts an `Escalc` as well and converts it
# with `EscalcFrame(x::Escalc; ...)` first, so `x[1:3, :]`, `summary(x)`, `aggregate(x; ...)` work on both.

module EscalcMethods

import .._rcoll_lt, .._factor_pos
import ..DataFrames, .._f_levels
# the nrow/ncol of DataFrames (DataAPI's), extended here: `using Metafor, DataFrames` leaves one function, not two
import ..DataFrames: nrow, ncol
import ..Escalc, ..eattr, ..EsFrame, ..EsCol, ..EsFactor, ..es_rownames_auto, ..head, .._RWIDTH, .._rfmtx, .._rfmtp, .._rformat_num, .._rline, .._RDIGITS, .._rnum, .._make_unique
using Distributions: Normal, quantile, ccdf
using LinearAlgebra: Symmetric, cholesky, issuccess, eigvals, inv

export EscalcFrame, EFactor, ECol, nrow, ncol, rownames, attr, setattr!, colattrs, rsubset, cbind, rbind,
       aggregate, print_escalc, rclass

_fail(msg) = throw(ArgumentError(msg))

# =============================================================================================
# R-like containers
# =============================================================================================

"""
    EFactor(x; levels=nothing)

R factor: `codes` (1-based, `missing` = NA) and `levels`. Behaves as a vector of level labels.
Default levels are the sorted unique values (plain code-unit order, not R's locale order).
"""
struct EFactor <: AbstractVector{Union{Missing,String}}
    codes::Vector{Union{Missing,Int}}
    levels::Vector{String}
    ordered::Bool
end
EFactor(codes::Vector{Union{Missing,Int}}, levels::Vector{String}) = EFactor(codes, levels, false)
function EFactor(x::AbstractVector; levels=nothing, ordered::Bool=false)
    vals = Union{Missing,String}[ismissing(v) ? missing : String(v) for v in x]
    lv = levels === nothing ? sort(unique(String[v for v in vals if !ismissing(v)]); lt=_rcoll_lt) : String.(levels)
    codes = Union{Missing,Int}[ismissing(v) ? missing : something(findfirst(==(v), lv), missing) for v in vals]
    EFactor(codes, lv, ordered)
end
Base.size(f::EFactor) = size(f.codes)
Base.getindex(f::EFactor, i::Int) = ismissing(f.codes[i]) ? missing : f.levels[f.codes[i]]
# a copy keeps the levels, as in escalc.jl for EsFactor
Base.copy(f::EFactor) = EFactor(copy(f.codes), copy(f.levels), f.ordered)
# a vector subscript keeps the levels, as `[.factor` does
Base.getindex(f::EFactor, I::AbstractVector) = EFactor(f.codes[_factor_pos(I, length(f.codes))], f.levels, f.ordered)

"""
    ECol(data, attrs)

A column returned by `x.name` / `x[:, name]` with its R attributes (`ni`, `slab`, `measure` of a `yi`
variable). Behaves as the plain vector `data`; `attributes(col)` gives the attribute dictionary. Assigning an
element (`x.yi[1] = 5.0`) changes `x`. A change of length (`push!`, `deleteat!`, `filter!`, ..., also through a
`DataFrame` that holds the column) first gives the column its own copy of the values, so `x` is not changed.
Assigning the column to a `DataFrame` (`df.yi = x.yi`, `df[!, :yi] = x.yi`) stores a copy. `ni` and `slab` are
reported as long as the rows have not been reordered or subsetted (values may be edited, as in R).
"""
mutable struct ECol{T,V<:AbstractVector{T}} <: AbstractVector{T}
    data::V
    attrs::Dict{String,Any}
    shared::Bool          # `data` is the escalc object's own vector
    orig::Union{Nothing,AbstractVector}   # the values 'ni' and 'slab' belong to
end
ECol(data::AbstractVector, attrs::Dict{String,Any}, shared::Bool=true) =
    ECol(data, attrs, shared, haskey(attrs, "ni") || haskey(attrs, "slab") ? copy(data) : nothing)

# R copies on assignment: sort!(df) must not reorder the vector of the escalc object
_detach(c::ECol) = ECol(copy(c.data), copy(c.attrs), false, c.orig)
_detach(c::EsFactor) = copy(c)
Base.setindex!(df::DataFrames.DataFrame, v::Union{ECol,EsFactor}, ::typeof(!), col::DataFrames.ColumnIndex) =
    invoke(setindex!, Tuple{DataFrames.DataFrame,AbstractVector,typeof(!),DataFrames.ColumnIndex}, df, _detach(v), !, col)

# before a change of length: take a copy; 'ni' and 'slab' no longer line up with the rows, so they are dropped
function _own!(c::ECol)
    if c.shared
        c.data = copy(c.data); c.shared = false
    end
    delete!(c.attrs, "ni"); delete!(c.attrs, "slab")
    c.data
end
Base.push!(c::ECol, x) = (push!(_own!(c), x); c)
Base.pushfirst!(c::ECol, x) = (pushfirst!(_own!(c), x); c)
Base.append!(c::ECol, x::AbstractVector) = (append!(_own!(c), x); c)
Base.prepend!(c::ECol, x::AbstractVector) = (prepend!(_own!(c), x); c)
Base.insert!(c::ECol, i::Integer, x) = (insert!(_own!(c), i, x); c)
Base.deleteat!(c::ECol, i::Integer) = (deleteat!(_own!(c), i); c)
Base.deleteat!(c::ECol, inds) = (deleteat!(_own!(c), inds); c)
Base.keepat!(c::ECol, inds) = (keepat!(_own!(c), inds); c)
Base.keepat!(c::ECol, m::AbstractVector{Bool}) = (keepat!(_own!(c), m); c)
Base.resize!(c::ECol, n::Integer) = (resize!(_own!(c), n); c)
Base.empty!(c::ECol) = (empty!(_own!(c)); c)
Base.sizehint!(c::ECol, n::Integer) = (sizehint!(_own!(c), n); c)
Base.pop!(c::ECol) = pop!(_own!(c))
Base.popfirst!(c::ECol) = popfirst!(_own!(c))
Base.popat!(c::ECol, i::Integer) = popat!(_own!(c), i)
Base.splice!(c::ECol, i::Integer, args...) = splice!(_own!(c), i, args...)
Base.splice!(c::ECol, i::AbstractUnitRange{<:Integer}, args...) = splice!(_own!(c), i, args...)
# Base's methods move elements before they shorten the vector, so the copy has to come first
Base.filter!(f, c::ECol) = (filter!(f, _own!(c)); c)
Base.unique!(c::ECol) = (unique!(_own!(c)); c)
Base.size(c::ECol) = size(c.data)
Base.getindex(c::ECol, i::Int) = c.data[i]
Base.setindex!(c::ECol, v, i::Int) = (c.data[i] = v)
# R keeps 'ni' and 'slab' when values are edited and drops them when rows are reordered or subsetted. A change of
# length is handled by _own!; a reorder shows as two or more changed values that are all among the original ones.
attributes(c::ECol) = c.orig === nothing || !_rearranged(c.data, c.orig) ? c.attrs :
    filter(p -> p.first != "ni" && p.first != "slab", c.attrs)
function _rearranged(data, orig)
    count(((v, o),) -> !ismissing(v) && !isequal(v, o), zip(data, orig)) >= 2 || return false
    left = Dict{Any,Int}()
    for o in orig
        left[o] = get(left, o, 0) + 1
    end
    for v in data
        ismissing(v) && continue
        get(left, v, 0) > 0 || return false
        left[v] -= 1
    end
    return true
end

# ---- column normalisation: every column is Union{Missing,Int|Float64|Bool|String} or an EFactor

function _coltype(v)
    T = nonmissingtype(eltype(v))
    T === Union{} && return Float64
    T <: Bool && return Bool
    T <: Integer && return Int
    T <: AbstractFloat && return Float64
    T <: Real && return Float64
    T <: AbstractString && return String
    ts = unique(typeof(a) for a in v if !ismissing(a))
    isempty(ts) && return Float64
    all(t -> t <: Bool, ts) && return Bool
    all(t -> t <: Integer && !(t <: Bool), ts) && return Int
    all(t -> t <: Real, ts) && return Float64
    all(t -> t <: AbstractString, ts) && return String
    _fail("Unsupported column type.")
end
_norm(v::EFactor) = v
_norm(v::ECol) = _norm(v.data)
# a single value is a length-one column (R recycles it to the number of rows when it is added to a data frame)
_norm(v::Union{Real,AbstractString}) = _norm([v])
function _norm(v::AbstractVector)
    d = _f_levels(v)        # a CategoricalArray (or another factor) becomes a factor with the same levels
    d === nothing || return EFactor(Union{Missing,String}[ismissing(a) ? missing : string(a) for a in v];
                                    levels=d[1], ordered=d[2])
    T = _coltype(v)
    if T === Float64
        Union{Missing,Float64}[(ismissing(a) || (a isa AbstractFloat && isnan(a))) ? missing : Float64(a) for a in v]
    else
        Union{Missing,T}[ismissing(a) ? missing : T(a) for a in v]
    end
end

_rtype(v::EFactor) = "factor"
function _rtype(v)
    T = _coltype(v)
    T === Int ? "integer" : T === Float64 ? "double" : T === Bool ? "logical" : "character"
end

_take(v::EFactor, pos) = EFactor(Union{Missing,Int}[ismissing(p) ? missing : v.codes[p] for p in pos], v.levels, v.ordered)
function _take(v::AbstractVector{T}, pos) where {T}
    out = Vector{Union{Missing,nonmissingtype(T)}}(undef, length(pos))
    for (k, p) in enumerate(pos)
        out[k] = ismissing(p) ? missing : v[p]
    end
    out
end

# =============================================================================================
# the data frame
# =============================================================================================

"""
    EscalcFrame

An R data frame (class `c("escalc","data.frame")` or `"data.frame"`): column names (duplicates allowed),
columns, per-column attributes (`ni`, `slab`, `measure` of a `yi` column), row names with R's kind
(`:auto` compact 1:n, `:int` integer labels, `:chr` character labels), object attributes (`yi.names`,
`vi.names`, `sei.names`, `zi.names`, `pval.names`, `ci.lb.names`, `ci.ub.names`, `digits`, ...) and class.

`x.name` is R's `x\$name` and `x.name = value` is `x\$name <- value` (`nothing` removes the column);
internal fields start with an underscore. `x[i, j]` is `[.escalc` (row condition `i` may be a function of the
frame, R's non-standard evaluation `x[year > 1950, ]` becoming `x[d -> d.year .> 1950, :]`); the `drop`
keyword is available through [`rsubset`](@ref).
"""
mutable struct EscalcFrame
    _names::Vector{String}
    _cols::Vector{Any}
    _colattrs::Vector{Dict{String,Any}}
    _rn::Vector{String}
    _rnkind::Symbol
    _attrs::Dict{String,Any}
    _class::Vector{String}
end

_len(c::EFactor) = length(c.codes)
_len(c) = length(c)

function EscalcFrame(names::AbstractVector, cols::AbstractVector; colattrs=nothing, rn=nothing, rnkind::Symbol=:auto,
                     attrs=Dict{String,Any}(), class=["data.frame"])
    cs = Any[_norm(c) for c in cols]
    n = isempty(cs) ? (rn === nothing ? 0 : length(rn)) : _len(cs[1])
    all(c -> _len(c) == n, cs) || _fail("arguments imply differing number of rows")
    ca = colattrs === nothing ? [Dict{String,Any}() for _ in cs] : [Dict{String,Any}(d) for d in colattrs]
    rn === nothing && (rn = string.(1:n))
    EscalcFrame(String.(names), cs, ca, String.(rn), rnkind, Dict{String,Any}(attrs), String.(class))
end

"""
    nrow(x::EscalcFrame) -> Int
    nrow(x::Escalc) -> Int

Number of rows (studies) of an escalc object, like `nrow()` in R.

# Arguments
- `x`: an `EscalcFrame` (rows are its row names) or an `Escalc` (rows are its `yi` values).

# Example
```julia
d = escalc("SMD"; m1i=[10.0, 12.0], sd1i=[2.0, 2.5], n1i=[20, 25],
           m2i=[9.0, 10.5], sd2i=[2.0, 2.4], n2i=[20, 25])   # made-up data; the measure comes first
nrow(d)    # 2
```

Adapted from the R package metafor (Viechtbauer), GPL-2.0-or-later; base-R `nrow()` semantics.
"""
nrow(x::EscalcFrame) = length(getfield(x, :_rn))
"""
    ncol(x::EscalcFrame) -> Int
    ncol(x::Escalc) -> Int

Number of columns of an escalc object, like `ncol()` in R. For an `Escalc` the count is taken from its
`EscalcFrame` form.

# Arguments
- `x`: an `EscalcFrame` or an `Escalc`.

# Example
```julia
ncol(d)    # 2 for d as in the `nrow` example (only yi and vi; data columns passed via `data` add to this)
```
"""
ncol(x::EscalcFrame) = length(getfield(x, :_names))
"""
    rownames(x::EscalcFrame) -> Vector{String}
    rownames(x::Escalc) -> Vector{String}

Row names of an escalc object as strings (a copy, so editing the result does not change `x`), like
`rownames()` in R. Default row names are `"1"`, `"2"`, ...

# Arguments
- `x`: an `EscalcFrame` or an `Escalc`.

# Example
```julia
rownames(d)    # ["1", "2"]
```
"""
rownames(x::EscalcFrame) = copy(getfield(x, :_rn))
Base.names(x::EscalcFrame) = copy(getfield(x, :_names))
"""
    rclass(x::EscalcFrame) -> Vector{String}
    rclass(x::Escalc) -> Vector{String}

The R-style class vector of an escalc object (a copy), like `class(x)` in R; for example
`["escalc", "data.frame"]`.

# Arguments
- `x`: an `EscalcFrame` or an `Escalc`.

# Example
```julia
rclass(d)    # ["escalc", "data.frame"] for d as in the `nrow` example
```
"""
rclass(x::EscalcFrame) = copy(getfield(x, :_class))
"""
    attr(x::EscalcFrame, name::AbstractString)
    attr(x::Escalc, name::AbstractString)

Value of the attribute `name` of an escalc object, or `nothing` if it is not set, like `attr(x, "name")`
in R. Typical attributes are `"yi.names"`, `"vi.names"` and `"digits"`. The structural attributes R
keeps on every data frame are also answered: `"names"` (column names), `"class"` (a string when the class
has one element, as for `attr()` of a factor) and `"row.names"` (integers for automatic or integer row
names whose labels are integers, otherwise strings).

# Arguments
- `x`: an `EscalcFrame` or an `Escalc`.
- `name`: attribute name (any string).

# Example
```julia
attr(d, "digits")      # (est = 4, se = 4, ...) for d as in the `nrow` example
attr(d, "no.such")     # nothing
```
"""
function attr(x::EscalcFrame, name::AbstractString)
    nm = String(name)
    nm == "names" && return copy(getfield(x, :_names))
    if nm == "class"
        c = getfield(x, :_class)
        return length(c) == 1 ? c[1] : copy(c)
    end
    if nm == "row.names"
        rn = getfield(x, :_rn)
        ints = getfield(x, :_rnkind) == :chr ? nothing : tryparse.(Int, rn)
        return ints === nothing || any(isnothing, ints) ? copy(rn) : Int.(ints)
    end
    get(getfield(x, :_attrs), nm, nothing)
end
"""
    setattr!(x::EscalcFrame, name::AbstractString, value)
    setattr!(x::Escalc, name::AbstractString, value)

Set the attribute `name` of an escalc object in place, like `attr(x, "name") <- value` in R. Setting
`value` to `nothing` removes the attribute. Changes `x` itself.

# Arguments
- `x`: an `EscalcFrame` or an `Escalc`.
- `name`: attribute name.
- `value`: any value, or `nothing` to delete.

# Returns
The `EscalcFrame` method returns `x`; the `Escalc` method returns `value`.

# Example
```julia
setattr!(d, "digits", 3)
attr(d, "digits")      # 3
setattr!(d, "digits", nothing)
attr(d, "digits")      # nothing
```
"""
function setattr!(x::EscalcFrame, name::AbstractString, value)
    value === nothing ? delete!(getfield(x, :_attrs), String(name)) : (getfield(x, :_attrs)[String(name)] = value)
    x
end
_iscls(x::EscalcFrame) = "escalc" in getfield(x, :_class)
Base.size(x::EscalcFrame) = (nrow(x), ncol(x))
Base.copy(x::EscalcFrame) = EscalcFrame(copy(getfield(x, :_names)), copy(getfield(x, :_cols)),
    [_copyattrs(d) for d in getfield(x, :_colattrs)], copy(getfield(x, :_rn)), getfield(x, :_rnkind),
    _copyattrs(getfield(x, :_attrs)), copy(getfield(x, :_class)))
# an attribute dictionary with its own vectors
_copyattrs(d::Dict{String,Any}) = Dict{String,Any}(k => v isa Array ? copy(v) : v for (k, v) in d)

const _FIELDS = (:_names, :_cols, :_colattrs, :_rn, :_rnkind, :_attrs, :_class)
_colidx(x::EscalcFrame, name::AbstractString) = findfirst(==(String(name)), getfield(x, :_names))

function _getcol(x::EscalcFrame, name::AbstractString)
    j = _colidx(x, name)
    j === nothing && return nothing
    _wrap(getfield(x, :_cols)[j], getfield(x, :_colattrs)[j])
end
_wrap(c, a) = isempty(a) ? c : ECol(c, copy(a))
# a column returned by `[` of an `Escalc` (the second argument is then the measure, not the attributes)
_wrap(c::AbstractVector, ::AbstractString) = c
"""
    colattrs(x::EscalcFrame, name::AbstractString)
    colattrs(x::EscalcFrame, j::Integer)
    colattrs(x::Escalc, name::AbstractString)

Attributes attached to one column, as a `Dict{String,Any}`. In R these are the attributes of the column
vector, e.g. `attributes(x\$yi)` (`ni`, `slab`, `measure`). Returns the stored dictionary itself, not a copy,
except for a factor column: R's `attributes()` of a factor also holds `levels` and `class`, so a new
dictionary with those two entries added to the stored ones is returned.

# Arguments
- `x`: an `EscalcFrame` (or an `Escalc`, by name only).
- `name`: column name; gives `nothing` if there is no such column.
- `j`: column position (1-based); an out-of-range `j` throws.

# Example
```julia
colattrs(d, "yi")      # Dict("measure" => "SMD", "ni" => [40.0, 50.0]) for d as in the `nrow` example
# by position (EscalcFrame only): colattrs(frame, 1)
```
"""
colattrs(x::EscalcFrame, name::AbstractString) = (j = _colidx(x, name); j === nothing ? nothing : colattrs(x, j))
function colattrs(x::EscalcFrame, j::Integer)
    a = getfield(x, :_colattrs)[j]; c = getfield(x, :_cols)[j]
    c isa EFactor || return a
    merge(a, Dict{String,Any}("levels" => copy(c.levels), "class" => "factor"))
end

Base.propertynames(x::EscalcFrame, private::Bool=false) = Tuple(Symbol.(getfield(x, :_names)))
function Base.getproperty(x::EscalcFrame, s::Symbol)
    s in _FIELDS && return getfield(x, s)
    c = _getcol(x, String(s))
    c isa Vector ? ECol(c, Dict{String,Any}()) : c
end

# ---- `$<-.escalc`

const _NAMEATTRS = ("yi.names", "vi.names", "sei.names", "zi.names", "pval.names", "ci.lb.names", "ci.ub.names")

function _clean_nameattrs!(x::EscalcFrame)
    at = getfield(x, :_attrs); nm = getfield(x, :_names)
    for a in _NAMEATTRS
        haskey(at, a) || continue
        v = String[s for s in at[a] if s in nm]
        isempty(v) ? delete!(at, a) : (at[a] = v)
    end
    x
end

function Base.setproperty!(x::EscalcFrame, s::Symbol, value)
    s in _FIELDS && return setfield!(x, s, value)
    name = String(s)
    nm = getfield(x, :_names); cs = getfield(x, :_cols); ca = getfield(x, :_colattrs)
    j = _colidx(x, name)
    if value === nothing
        if j !== nothing
            deleteat!(nm, j); deleteat!(cs, j); deleteat!(ca, j)
        end
    else
        n = nrow(x)
        attrs = value isa ECol ? copy(attributes(value)) : Dict{String,Any}()
        v = _norm(value)
        if n == 0 && isempty(nm)
            setfield!(x, :_rn, string.(1:_len(v)))
            n = _len(v)
        end
        if _len(v) == 1 && n != 1
            v = _take(v, fill(1, n))
        end
        _len(v) == n || _fail("replacement has $(_len(v)) rows, data has $n")
        if j === nothing
            push!(nm, name); push!(cs, v); push!(ca, attrs)
        else
            cs[j] = v; ca[j] = attrs
        end
    end
    _iscls(x) && _clean_nameattrs!(x)
    value
end

# ---- converting the pilot `Escalc`

"""
    EscalcFrame(x::Escalc; var_names=("yi","vi"), slab=nothing, ni=nothing, digits=nothing)

R-style data frame for a pilot [`Escalc`](@ref): the `data` columns of `x` (if any), then `yi` and `vi`.
`ni` and `slab` become attributes of the `yi` column (as `escalc()` does), `measure` is taken from `x`.
"""
function EscalcFrame(x::Escalc; var_names=("yi", "vi"), slab=nothing, ni=nothing, digits=nothing)
    names = String[]; cols = Any[]; cattrs = Dict{String,Any}[]
    if x.data !== nothing
        for (nm, c) in pairs(x.data)
            push!(names, String(nm)); push!(cols, c); push!(cattrs, Dict{String,Any}())
        end
    end
    ya = Dict{String,Any}()
    ni === nothing || (ya["ni"] = _norm(ni))
    slab === nothing || (ya["slab"] = _norm(String.(slab)))
    ya["measure"] = x.measure
    push!(names, String(var_names[1])); push!(cols, x.yi); push!(cattrs, ya)
    push!(names, String(var_names[2])); push!(cols, x.vi); push!(cattrs, Dict{String,Any}())
    EscalcFrame(names, cols; colattrs=cattrs,
                attrs=Dict{String,Any}("yi.names" => [String(var_names[1])], "vi.names" => [String(var_names[2])],
                                       "digits" => _get_digits(digits, nothing)),
                class=["escalc", "data.frame"])
end
_asframe(x::EscalcFrame) = x
_asframe(x::Escalc) = _ef(x)

# =============================================================================================
# digits, level, names helpers
# =============================================================================================

# R: .get.digits(digits, xdigits, dmiss = FALSE) (digits = nothing means "missing")
_digint(v) = (v isa AbstractFloat && isfinite(v) && isinteger(v)) ? Int(v) : v    # R's digits = 2 is a double
const _NV = parentmodule(@__MODULE__).NamedVec
function _get_digits(d, xd)
    xd isa _NV && (xd = NamedTuple{Tuple(Symbol.(xd.names))}(Tuple(xd.values)))      # the 'digits' attribute the conv_*() functions store
    d = _digint(d); xd = _digint(xd)
    base = xd === nothing ? _RDIGITS : xd isa Integer ? map(_ -> Int(xd), _RDIGITS) : map(_digint, xd)
    r = if d === nothing
        base
    elseif d isa Integer
        map(_ -> Int(d), _RDIGITS)
    else
        merge(base, map(_digint, NamedTuple(d)))
    end
    r.pval <= 1 ? merge(r, (pval=2,)) : r
end

# R: .level()
function _level(level)
    (level > 100 || level < 0) && _fail("Argument 'level' must be between 0 and 100.")
    level == 0 ? 1.0 : level >= 1 ? (100 - level) / 100 : level > 0.5 ? 1 - level : float(level)
end

const _RESERVED = ("if", "else", "repeat", "while", "function", "for", "next", "break", "TRUE", "FALSE", "NULL",
                   "Inf", "NaN", "NA", "NA_integer_", "NA_real_", "NA_character_", "in")

# R: make.unique(x, sep)
function _make_unique_sep(x::Vector{String}; sep::AbstractString=".")
    used = Set(x); seen = Set{String}(); out = copy(x); cnt = Dict{String,Int}()
    for (k, s) in enumerate(x)
        if !(s in seen)
            push!(seen, s)
        else
            c = get(cnt, s, 0) + 1
            cand = string(s, sep, c)
            while cand in used || cand in seen
                c += 1; cand = string(s, sep, c)
            end
            cnt[s] = c; out[k] = cand; push!(seen, cand)
        end
    end
    out
end

# R: make.names(x, unique = TRUE)
function _make_names(x::Vector{String})
    out = map(x) do s
        n = replace(s, r"[^A-Za-z0-9._]" => ".")
        (isempty(n) || !occursin(r"^[A-Za-z.]", n) || occursin(r"^\.[0-9]", n)) && (n = "X" * n)
        n in _RESERVED ? n * "." : n
    end
    _make_unique_sep(out)
end

# R: unique(c(a, b)) / union()
_union(a, b) = unique(vcat(a === nothing ? String[] : String.(a), b === nothing ? String[] : String.(b)))

# =============================================================================================
# row and column selection
# =============================================================================================

# R vector indexing -> positions (`missing` = NA). `rn` is used for character indices.
function _rowpos(i, n::Int, rn::Vector{String})::Vector{Union{Missing,Int}}
    i isa Colon && return Union{Missing,Int}[1:n;]
    i isa Integer && (i = [i])
    i isa AbstractString && (i = [i])
    T = nonmissingtype(eltype(i))
    if T <: Bool
        L = length(i)
        out = Union{Missing,Int}[]
        L == 0 && return out
        for k in 1:max(n, L)
            v = i[mod1(k, L)]
            if ismissing(v)
                push!(out, missing)
            elseif v
                push!(out, k <= n ? k : missing)
            end
        end
        return out
    elseif T <: AbstractString
        return Union{Missing,Int}[ismissing(s) ? missing : findfirst(==(String(s)), rn) === nothing ? missing : findfirst(==(String(s)), rn) for s in i]
    elseif T <: Real
        vals = Union{Missing,Int}[ismissing(v) ? missing : trunc(Int, v) for v in i]
        nz = Union{Missing,Int}[v for v in vals if ismissing(v) || v != 0]
        pos = any(v -> !ismissing(v) && v > 0, nz); neg = any(v -> !ismissing(v) && v < 0, nz)
        pos && neg && _fail("can't mix positive and negative subscripts")
        if neg
            any(ismissing, nz) && _fail("can't mix NAs and negative subscripts")
            ex = Set(-v for v in nz)
            return Union{Missing,Int}[k for k in 1:n if !(k in ex)]
        end
        return Union{Missing,Int}[(!ismissing(v) && v > n) ? missing : v for v in nz]
    end
    # empty (e.g. integer(0) of unknown type)
    isempty(i) && return Union{Missing,Int}[]
    _fail("invalid subscript type")
end

# R: attr(x, "ni")[i] with an unnamed atomic vector `a`
function _vecidx(a, i)
    a === nothing && return nothing
    if i isa AbstractVector && nonmissingtype(eltype(i)) <: AbstractString
        return _take(a, Union{Missing,Int}[missing for _ in i])
    end
    _take(a, _rowpos(i, length(a), String[]))
end

function _colpos(x::EscalcFrame, j)::Vector{Int}
    p = ncol(x); nm = getfield(x, :_names)
    j isa Colon && return collect(1:p)
    (j isa Integer || j isa AbstractString || j isa Symbol) && (j = [j])
    T = nonmissingtype(eltype(j))
    if T <: Bool
        length(j) == p || _fail("undefined columns selected")
        return findall(j)
    elseif T <: AbstractString || T <: Symbol
        return Int[(k = findfirst(==(String(s)), nm); k === nothing ? _fail("undefined columns selected") : k) for s in j]
    else
        vals = Int[trunc(Int, v) for v in j if v != 0]
        any(>(0), vals) && any(<(0), vals) && _fail("can't mix positive and negative subscripts")
        if any(<(0), vals)
            ex = Set(-v for v in vals)
            return Int[k for k in 1:p if !(k in ex)]
        end
        any(>(p), vals) && _fail("undefined columns selected")
        return vals
    end
end

# row names of the selected rows (R: `[.data.frame`)
function _newrn(x::EscalcFrame, pos)
    rn = getfield(x, :_rn); kind = getfield(x, :_rnkind)
    ina = any(ismissing, pos)
    rows = Union{Missing,String}[ismissing(p) ? missing : rn[p] for p in pos]
    dup = !allunique(rows)
    if !ina && !dup
        return String[r for r in rows], kind == :chr ? :chr : :int
    end
    labs = String[ismissing(r) ? "NA" : r for r in rows]
    _make_unique_sep(labs), :chr
end

"""
    rsubset(x, i=:, j=:; drop=nothing)

`[.escalc` (and `[.data.frame`): select rows `i` and columns `j`. `i` may be `:`, integers (negative to
exclude), logicals (`missing` gives an NA row), row-name strings or a function of the frame (R's
non-standard evaluation). When one column remains the result is the column itself (as in R) unless
`drop=false`. For class "escalc" the `ni`/`slab`/`measure` attributes of the `yi` variables, the `*.names`
attributes and `digits` are carried over as in R.
"""
function rsubset(x0, i=:, j=:; drop=nothing)
    x = _asframe(x0)
    rowspec = (i isa Function && !(i isa Colon)) ? i(x) : i
    rowsel = !(rowspec isa Colon)
    jj = _colpos(x, j)
    cols = getfield(x, :_cols); cattrs = getfield(x, :_colattrs); nm = getfield(x, :_names)
    pos = rowsel ? _rowpos(rowspec, nrow(x), getfield(x, :_rn)) : nothing
    newcols = Any[rowsel ? _take(cols[c], pos) : cols[c] for c in jj]
    newattrs = [rowsel ? Dict{String,Any}() : copy(cattrs[c]) for c in jj]
    dodrop = drop === nothing ? length(jj) == 1 : drop
    if dodrop && length(jj) == 1
        return _wrap(rowsel ? newcols[1] : copy(newcols[1]), newattrs[1])
    end
    if rowsel
        rn, kind = _newrn(x, pos)
    else
        rn, kind = copy(getfield(x, :_rn)), getfield(x, :_rnkind)
    end
    # R: `drop = TRUE` on a single row gives a list of that row's values
    drop === true && rowsel && length(pos) == 1 && length(jj) > 1 &&
        return parentmodule(@__MODULE__).Reshape.RList(Any[c[1] for c in newcols], Union{Missing,String}[String(s) for s in nm[jj]])
    dat = EscalcFrame(nm[jj], newcols; colattrs=newattrs, rn=rn, rnkind=kind, class=getfield(x, :_class))
    _iscls(x) && _escalc_fix!(dat, x, rowsel, rowspec)
    dat
end

function _rsub_list(x0, j)
    x = _asframe(x0)
    jj = _colpos(x, j)
    cols = getfield(x, :_cols); cattrs = getfield(x, :_colattrs); nm = getfield(x, :_names)
    dat = EscalcFrame(nm[jj], Any[cols[c] for c in jj]; colattrs=[copy(cattrs[c]) for c in jj],
                      rn=copy(getfield(x, :_rn)), rnkind=getfield(x, :_rnkind), class=getfield(x, :_class))
    _iscls(x) && _escalc_fix!(dat, x, false, :)
    dat
end

# the part of `[.escalc` after NextMethod()
function _escalc_fix!(dat::EscalcFrame, x::EscalcFrame, rowsel::Bool, rowspec)
    at = getfield(x, :_attrs); dn = getfield(dat, :_names)
    yin = String[s for s in get(at, "yi.names", String[]) if s in dn]
    for s in yin
        jd = findfirst(==(s), dn); jx = findfirst(==(s), getfield(x, :_names))
        ad = getfield(dat, :_colattrs)[jd]; ax = getfield(x, :_colattrs)[jx]
        if rowsel
            for a in ("ni", "slab")
                v = _vecidx(get(ax, a, nothing), rowspec)
                v === nothing ? delete!(ad, a) : (ad[a] = v)
            end
        end
        haskey(ax, "measure") ? (ad["measure"] = ax["measure"]) : delete!(ad, "measure")
    end
    dat_at = getfield(dat, :_attrs)
    for a in _NAMEATTRS
        haskey(at, a) || continue
        v = String[s for s in at[a] if s in dn]
        isempty(v) || (dat_at[a] = v)
    end
    haskey(at, "digits") && (dat_at["digits"] = at["digits"])
    dat
end

Base.getindex(x::EscalcFrame, i, j) = rsubset(x, i, j)
Base.getindex(x::EscalcFrame, j) = _rsub_list(x, j)

"""
    head(x::EscalcFrame, n=6)

First `n` rows (all but the last `-n` rows if `n < 0`), through `[.escalc`.
"""
function head(x::EscalcFrame, n::Integer=6)
    k = nrow(x)
    m = n >= 0 ? min(n, k) : max(k + n, 0)
    rsubset(x, 1:m, :; drop=false)
end

# =============================================================================================
# cbind / rbind
# =============================================================================================

"""
    cbind(x, ys...; name=value...)

`cbind.escalc` / `cbind.data.frame`. Arguments are data frames (or pilot `Escalc`) and vectors; vectors
must be given as keywords (R: `cbind(x, w = 1:13)`), a data frame given as a keyword gets its name as a
column-name prefix (`name.col`, as `data.frame()` does). If the first argument is an escalc object the
result is one: the `*.names` attributes of all arguments are collected (later arguments first, unique),
and `digits` is taken from the last argument as R does (so it is dropped when that is a plain vector or
data frame). With any other first argument the result is a plain data frame.
"""
function cbind(args...; deparse_level=1, kwargs...)   # R: deparse.level is not a column
    items = Tuple{Union{Nothing,String},Any}[(nothing, a) for a in args]
    for (k, v) in kwargs
        push!(items, (String(k), v))
    end
    isempty(items) && _fail("no arguments")
    frames = Any[(nm, _argframe(a)) for (nm, a) in items]
    nr = maximum(it -> it[2] isa EscalcFrame ? nrow(it[2]) : length(it[2]), frames)
    names = String[]; cols = Any[]; cattrs = Dict{String,Any}[]
    rn = nothing; rnkind = :auto
    for (k, (nm, a)) in enumerate(frames)
        if a isa EscalcFrame
            n = nrow(a)
            (n != nr && (n == 0 || nr % n != 0)) && _fail("arguments imply differing number of rows: " * join(unique(it[2] isa EscalcFrame ? nrow(it[2]) : length(it[2]) for it in frames), ", "))
            for (j, c) in enumerate(getfield(a, :_cols))
                push!(names, nm === nothing ? getfield(a, :_names)[j] : string(nm, ".", getfield(a, :_names)[j]))
                push!(cols, n == nr ? c : _take(c, [mod1(r, n) for r in 1:nr]))
                push!(cattrs, _copyattrs(getfield(a, :_colattrs)[j]))
            end
            if rn === nothing && getfield(a, :_rnkind) != :auto && n == nr
                rn = copy(getfield(a, :_rn)); rnkind = getfield(a, :_rnkind)
            end
        else
            nm === nothing && (nm = "V$k")
            n = length(a)
            (n != nr && (n == 0 || nr % n != 0)) && _fail("arguments imply differing number of rows")
            v = _norm(a)
            push!(names, nm); push!(cols, n == nr ? v : _take(v, [mod1(r, n) for r in 1:nr]))
            push!(cattrs, a isa ECol ? _copyattrs(attributes(a)) : Dict{String,Any}())
        end
    end
    first_is_escalc = frames[1][2] isa EscalcFrame && _iscls(frames[1][2])
    at = Dict{String,Any}()
    if first_is_escalc
        for a in _NAMEATTRS
            acc = String[]
            for (_, f) in frames
                f isa EscalcFrame && (acc = vcat(String.(something(attr(f, a), String[])), acc))
            end
            acc = unique(acc)
            isempty(acc) || (at[a] = acc)
        end
        lastf = frames[end][2]
        if lastf isa EscalcFrame && _iscls(lastf) && attr(lastf, "digits") !== nothing
            at["digits"] = attr(lastf, "digits")
        end
    end
    EscalcFrame(names, cols; colattrs=cattrs, rn=rn, rnkind=rnkind, attrs=at,
                class=first_is_escalc ? ["escalc", "data.frame"] : ["data.frame"])
end

_rank(v) = v isa EFactor ? 5 : (T = _coltype(v); T === Bool ? 1 : T === Int ? 2 : T === Float64 ? 3 : 4)

function _vcat_cols(a, b)
    if a isa EFactor
        extra = String[l for l in unique(String[s for s in b if !ismissing(s)]) if !(l in a.levels)]
        lv = vcat(a.levels, b isa EFactor ? String[l for l in b.levels if !(l in a.levels)] : extra)
        return EFactor(vcat(a, b); levels=lv)
    end
    b isa EFactor && return _norm(vcat(a, b))
    r = max(_rank(a), _rank(b))
    if r == 4
        conv(v) = Union{Missing,String}[ismissing(s) ? missing : (s isa AbstractString ? String(s) : s isa Bool ? (s ? "TRUE" : "FALSE") : _rnum(s)) for s in v]
        return conv(vcat(a, b))
    end
    _norm(vcat(a, b))
end

"""
    rbind(x, ys...)

`rbind.escalc`: row-bind data frames (columns matched by name, as `rbind.data.frame`), keep the attributes
of the first argument, rebuild the `ni` and `slab` attributes of each `yi` variable (dropped unless every
argument has them; `slab` made unique), and give row names as `rbind.data.frame` does.
"""
function rbind(args...)
    fr = EscalcFrame[_argframe(a) for a in args]
    isempty(fr) && _fail("no arguments")
    f1 = fr[1]
    nm1 = getfield(f1, :_names)
    for f in fr[2:end]
        ncol(f) == ncol(f1) || _fail("numbers of columns of arguments do not match")
        sort(getfield(f, :_names)) == sort(nm1) || _fail("names do not match previous names")
    end
    cols = Any[]; cattrs = [_copyattrs(d) for d in getfield(f1, :_colattrs)]
    for (j, nm) in enumerate(nm1)
        acc = getfield(f1, :_cols)[j]
        for f in fr[2:end]
            jf = findfirst(==(nm), getfield(f, :_names))
            acc = _vcat_cols(acc, getfield(f, :_cols)[jf])
        end
        push!(cols, acc)
    end
    # row names (R: Make.row.names)
    # (the flag `auto` is R's autoRnms: once a frame has row names of its own, later frames keep theirs as they are)
    labs = String[]; auto = true; nrw = 0
    for f in fr
        ri = getfield(f, :_rn); n = length(ri)
        isseq = getfield(f, :_rnkind) != :chr && ri == string.(1:n)
        if auto && nrw > 0 && isseq
            append!(labs, string.(nrw+1:nrw+n))
        else
            auto && (nrw > 0 || !isseq) && (auto = false)
            append!(labs, ri)
        end
        nrw += n
    end
    uniq = _make_unique_sep(labs; sep="")
    kind = auto && uniq == labs ? :auto : (uniq != labs || any(f -> getfield(f, :_rnkind) == :chr, fr)) ? :chr : :int
    dat = EscalcFrame(nm1, cols; colattrs=cattrs, rn=uniq, rnkind=kind, attrs=_copyattrs(getfield(f1, :_attrs)),
                      class=getfield(f1, :_class))
    if _iscls(f1)
        dn = getfield(dat, :_names)
        yin = String[s for s in get(getfield(dat, :_attrs), "yi.names", String[]) if s in dn]
        for s in yin
            pos = [findfirst(==(s), getfield(f, :_names)) for f in fr]
            ypos = first(p for p in pos if p !== nothing)
            ad = getfield(dat, :_colattrs)[ypos]
            for a in ("ni", "slab")
                got = Any[]
                for f in fr
                    ok = ypos <= ncol(f) && getfield(f, :_names)[ypos] == s
                    push!(got, ok ? get(getfield(f, :_colattrs)[ypos], a, nothing) : nothing)
                end
                if all(g -> g !== nothing, got)
                    v = reduce(vcat, got)
                    ad[a] = a == "slab" ? Union{Missing,String}[ismissing(s) ? missing : s for s in _make_unique(String[ismissing(s) ? "NA" : s for s in v])] : _norm(v)
                else
                    delete!(ad, a)
                end
            end
        end
    end
    dat
end

# =============================================================================================
# summary.escalc
# =============================================================================================

_psort(lb, ub) = begin
    l = copy(lb); u = copy(ub)
    for k in eachindex(l)
        (ismissing(l[k]) || ismissing(u[k])) && continue
        if l[k] > u[k]
            l[k], u[k] = u[k], l[k]
        end
    end
    l, u
end

_clip(v, olim) = Union{Missing,Float64}[ismissing(a) ? missing : a < olim[1] ? olim[1] : a > olim[2] ? olim[2] : a for a in v]

_applyf(f, v, a, kw) = Union{Missing,Float64}[ismissing(z) ? missing : (r = f(z, a...; kw...); (r isa Real && isnan(r)) ? missing : Float64(r)) for z in v]

"""
    summary(x::EscalcFrame; out_names=["sei","zi","pval","ci.lb","ci.ub"], var_names=nothing, H0=0,
            append=true, replace=true, level=95, olim=nothing, digits=nothing, transf=nothing,
            transf_args=(), transf_kwargs=(;))

`summary.escalc`: add standard errors, test statistics, p-values and confidence interval bounds.
`transf` is applied element-wise to `yi` and the bounds (`mapply(transf, x, ...)`); the extra arguments
of R's `...` are `transf_args` (positional) and `transf_kwargs`.
"""
function Base.summary(object::Union{EscalcFrame,Escalc}; out_names=["sei", "zi", "pval", "ci.lb", "ci.ub"],
                      var_names=nothing, H0=0, append::Bool=true, replace::Bool=true, level=95, olim=nothing,
                      digits=nothing, transf=nothing, transf_args=(), transf_kwargs=(;))
    object = _asframe(object)
    _iscls(object) || _fail("Argument 'object' must be an object of class \"escalc\".")
    x = copy(object)
    lvl = _level(level)
    crit = -quantile(Normal(), lvl / 2)
    out_names = String.(out_names isa AbstractString ? [out_names] : out_names)
    length(out_names) == 5 || _fail("Argument 'out.names' must be of length 5.")
    if any(out_names .!= _make_names(out_names))
        out_names = _make_names(out_names)
        @warn string("Argument 'out.names' does not contain syntactically valid variable names.\nVariable names adjusted to: out.names = c('",
                     join(out_names, "','"), "').")
    end
    at = getfield(x, :_attrs); nm = getfield(x, :_names)
    if var_names === nothing
        if haskey(at, "yi.names")
            yi_name = at["yi.names"][1]
        else
            "yi" in nm || _fail("Cannot determine the name of the 'yi' variable.")
            yi_name = "yi"
        end
        if haskey(at, "vi.names")
            vi_name = at["vi.names"][1]
        else
            "vi" in nm || _fail("Cannot determine the name of the 'vi' variable.")
            vi_name = "vi"
        end
    else
        var_names = String.(var_names isa AbstractString ? [var_names] : var_names)
        length(var_names) == 2 || _fail("Argument 'var.names' must be of length 2.")
        if any(var_names .!= _make_names(var_names))
            var_names = _make_names(var_names)
            @warn string("Argument 'var.names' does not contain syntactically valid variable names.\nVariable names adjusted to: var.names = c('",
                         var_names[1], "','", var_names[2], "').")
        end
        yi_name, vi_name = var_names
    end
    jy = _colidx(x, yi_name); jv = _colidx(x, vi_name)
    jy === nothing && _fail("Cannot find variable '$yi_name' in the data frame.")
    jv === nothing && _fail("Cannot find variable '$vi_name' in the data frame.")
    yi = getfield(x, :_cols)[jy]; yia = copy(getfield(x, :_colattrs)[jy]); vi = getfield(x, :_cols)[jv]
    k = length(yi)
    H0v = length(H0) == 1 ? fill(H0[1], k) : collect(H0)
    sei = Union{Missing,Float64}[(ismissing(v) || v < 0) ? missing : sqrt(v) for v in vi]
    zi = Union{Missing,Float64}[(ismissing(yi[a]) || ismissing(sei[a])) ? missing : (yi[a] - H0v[a]) / sei[a] for a in 1:k]
    pval = Union{Missing,Float64}[ismissing(z) ? missing : 2 * ccdf(Normal(), abs(z)) for z in zi]
    istf = transf !== nothing
    if istf
        lb = Union{Missing,Float64}[(ismissing(yi[a]) || ismissing(sei[a])) ? missing : yi[a] - crit * sei[a] for a in 1:k]
        ub = Union{Missing,Float64}[(ismissing(yi[a]) || ismissing(sei[a])) ? missing : yi[a] + crit * sei[a] for a in 1:k]
        cilb = _applyf(transf, lb, transf_args, transf_kwargs)
        ciub = _applyf(transf, ub, transf_args, transf_kwargs)
        yi = _applyf(transf, yi, transf_args, transf_kwargs); yia = Dict{String,Any}()
        vi = nothing; sei = nothing; zi = nothing; pval = nothing
    else
        cilb = Union{Missing,Float64}[(ismissing(yi[a]) || ismissing(sei[a])) ? missing : yi[a] - crit * sei[a] for a in 1:k]
        ciub = Union{Missing,Float64}[(ismissing(yi[a]) || ismissing(sei[a])) ? missing : yi[a] + crit * sei[a] for a in 1:k]
    end
    cilb, ciub = _psort(cilb, ciub)
    if olim !== nothing
        length(olim) == 2 || _fail("Argument 'olim' must be of length 2.")
        ol = sort(collect(olim))
        yi = _clip(yi, ol); cilb = _clip(cilb, ol); ciub = _clip(ciub, ol)
    end
    # x[[yi.name]] <- yi ; x[[vi.name]] <- vi
    getfield(x, :_cols)[jy] = _norm(yi); getfield(x, :_colattrs)[jy] = yia
    if vi === nothing
        deleteat!(getfield(x, :_names), jv); deleteat!(getfield(x, :_cols), jv); deleteat!(getfield(x, :_colattrs), jv)
    end
    xdig = at === nothing ? nothing : get(at, "digits", nothing)
    if append
        dat = EscalcFrame(_make_names(copy(getfield(x, :_names))), copy(getfield(x, :_cols)); colattrs=[copy(d) for d in getfield(x, :_colattrs)],
                          rn=copy(getfield(x, :_rn)), rnkind=getfield(x, :_rnkind))
        vals = (sei, zi, pval, cilb, ciub)
        for (a, name) in enumerate(out_names)
            v = vals[a]
            j = _colidx(dat, name)
            if replace
                if v === nothing
                    if j !== nothing
                        deleteat!(getfield(dat, :_names), j); deleteat!(getfield(dat, :_cols), j); deleteat!(getfield(dat, :_colattrs), j)
                    end
                elseif j === nothing
                    push!(getfield(dat, :_names), name); push!(getfield(dat, :_cols), _norm(v)); push!(getfield(dat, :_colattrs), Dict{String,Any}())
                else
                    getfield(dat, :_cols)[j] = _norm(v); getfield(dat, :_colattrs)[j] = Dict{String,Any}()
                end
            else
                if j === nothing
                    v === nothing || (push!(getfield(dat, :_names), name); push!(getfield(dat, :_cols), _norm(v)); push!(getfield(dat, :_colattrs), Dict{String,Any}()))
                else
                    cur = getfield(dat, :_cols)[j]
                    nv = Any[ismissing(cur[a2]) && v !== nothing ? v[a2] : cur[a2] for a2 in 1:k]
                    getfield(dat, :_cols)[j] = _norm(nv)
                end
            end
        end
    else
        if istf
            dat = EscalcFrame([yi_name, out_names[4], out_names[5]], Any[yi, cilb, ciub];
                              colattrs=[yia, Dict{String,Any}(), Dict{String,Any}()], rn=copy(getfield(x, :_rn)), rnkind=getfield(x, :_rnkind))
        else
            dat = EscalcFrame([yi_name, vi_name, out_names...], Any[yi, vi, sei, zi, pval, cilb, ciub];
                              colattrs=[yia, [Dict{String,Any}() for _ in 1:6]...], rn=copy(getfield(x, :_rn)), rnkind=getfield(x, :_rnkind))
        end
    end
    da = getfield(dat, :_attrs)
    if digits !== nothing
        da["digits"] = _get_digits(digits, xdig)
    elseif xdig !== nothing
        da["digits"] = xdig
    end
    haskey(da, "digits") || (da["digits"] = 4)
    oat = getfield(object, :_attrs)
    da["yi.names"] = _union(var_names === nothing ? yi_name : var_names[1], get(oat, "yi.names", nothing))
    da["vi.names"] = _union(var_names === nothing ? vi_name : var_names[2], get(oat, "vi.names", nothing))
    for (a, key) in zip(out_names, ("sei.names", "zi.names", "pval.names", "ci.lb.names", "ci.ub.names"))
        da[key] = _union(a, get(oat, key, nothing))
    end
    setfield!(dat, :_class, ["escalc", "data.frame"])
    dat
end

# =============================================================================================
# aggregate.escalc
# =============================================================================================

# R: .getx(): a column name (Symbol/String), a function of the frame, or the values themselves
function _getx(spec, x::EscalcFrame, name::AbstractString)
    spec === nothing && return nothing
    if spec isa Symbol || spec isa AbstractString
        c = _getcol(x, String(spec))
        c === nothing && _fail("Cannot find the object/variable ('$(spec)') specified for the '$name' argument.")
        return c isa ECol ? c.data : c
    end
    (spec isa Function && !(spec isa Colon)) && return spec(x)
    spec isa ECol ? spec.data : spec
end

# R: .chksubset(x, k)
function _chksubset(x, k::Int)
    x === nothing && return nothing
    length(x) == 0 && _fail("Argument 'subset' is of length 0.")
    nonmissingtype(eltype(x)) <: AbstractString && _fail("Argument 'subset' is not a logical or numeric vector.")
    if nonmissingtype(eltype(x)) <: Bool
        length(x) == k || _fail("Length of the 'subset' argument ($(length(x))) is not of length k = $k.")
        x = Bool[ismissing(a) ? false : a for a in x]
    else
        v = Int[round(Int, a) for a in x if !ismissing(a) && !isnan(a)]
        v = filter(!=(0), v)
        any(>(0), v) && any(<(0), v) && _fail("Cannot mix positive and negative values in 'subset' argument.")
        if all(>(0), v)
            any(>(k), v) && _fail("Argument 'subset' includes values larger than k = $k.")
            x = Bool[i in v for i in 1:k]
        else
            any(<(-k), v) && _fail("Argument 'subset' includes values larger than k = $k.")
            x = Bool[!(i in abs.(v)) for i in 1:k]
        end
    end
    any(x) || _fail("Stopped because k = 0 after subsetting.")
    x
end

# R: .anyNAv()
function _anyNAv(V)
    k = size(V, 1)
    notna = [!isnan(V[i, i]) for i in 1:k]
    out = copy(notna)
    idx = findall(notna)
    for i in idx
        out[i] = !any(isnan, V[i, idx])
    end
    .!out
end

_mean(v) = sum(v) / length(v)

# default fun1/fun2: mean(x, na.rm = na.rm[2]) with NaN -> NA
function _fun_mean(narm::Bool)
    x -> begin
        if narm
            vals = Float64[Float64(a) for a in x if !ismissing(a)]
        else
            any(ismissing, x) && return missing
            vals = Float64[Float64(a) for a in x]
        end
        isempty(vals) && return missing
        m = _mean(vals)
        isnan(m) ? missing : m
    end
end

# default fun3: the most frequent value (ties: the last one in sorted order)
function _fun_mode(narm::Bool, levels=nothing)
    x -> begin
        vals = narm ? String[a for a in x if !ismissing(a)] : x
        hasna = !narm && any(ismissing, vals)
        # (table() of a factor has its levels in their order)
        keys_ = levels === nothing ? sort(unique(String[a for a in vals if !ismissing(a)]); lt=_rcoll_lt) : levels
        cnt = Dict(k => count(v -> !ismissing(v) && v == k, vals) for k in keys_)   # (missing == k is missing, not false)
        tab = Pair{Union{Missing,String},Int}[k => cnt[k] for k in keys_]
        hasna && push!(tab, missing => count(ismissing, vals))
        isempty(tab) && return missing
        ord = sortperm(last.(tab); alg=Base.Sort.MergeSort)
        first(tab[ord[end]])
    end
end

function _results_col(rs)
    ts = unique(typeof(r) for r in rs if !ismissing(r))
    if all(t -> t <: AbstractString, ts) || isempty(ts)
        isempty(ts) && return _norm(Union{Missing,Float64}[missing for _ in rs])
        return Union{Missing,String}[ismissing(r) ? missing : String(r) for r in rs]
    end
    _norm(Any[r for r in rs])
end

"""
    aggregate(x; cluster, time=nothing, obs=nothing, V=nothing, struct_="CS", rho=nothing, phi=nothing,
              weighted=true, checkpd=true, fun=nothing, na_rm=true, addk=false, subset=nothing,
              select=nothing, digits=nothing, var_names=nothing)

`aggregate.escalc`: aggregate estimates within clusters. `cluster`, `time`, `obs`, `V` and `subset` may be a
vector, a column name (`:study`, R's `cluster = study`) or a function of the frame. `struct_` is R's
`struct` (a reserved word in Julia). `fun` is a 3-tuple of functions (numeric, logical, other columns);
`na_rm` is a Bool or a pair. `select` is a vector of column names or integers.
"""
function aggregate(x0::Union{EscalcFrame,Escalc}; cluster=nothing, time=nothing, obs=nothing, V=nothing,
                   struct_="CS", rho=nothing, phi=nothing, weighted::Bool=true, checkpd::Bool=true, fun=nothing,
                   na_rm=true, addk::Bool=false, subset=nothing, select=nothing, digits=nothing, var_names=nothing)
    x = _asframe(x0)
    _iscls(x) || _fail("Argument 'x' must be an object of class \"escalc\".")
    struct_ in ("ID", "CS", "CAR", "CS+CAR", "CS*CAR") || _fail("Unknown 'struct' specified.")
    cluster === nothing && _fail("Must specify the 'cluster' variable.")
    narm = length(na_rm) == 1 ? [na_rm[1], na_rm[1]] : collect(na_rm)
    k = nrow(x)
    Vs = _getx(V, x, "V"); cl = _getx(cluster, x, "cluster"); tm = _getx(time, x, "time")
    ob = _getx(obs, x, "obs"); sub = _getx(subset, x, "subset")
    # R: anyNA(cluster) (NaN counts as missing)
    any(c -> ismissing(c) || (c isa AbstractFloat && isnan(c)), cl) && _fail("No missing values allowed in 'cluster' variable.")
    length(cl) != k && _fail("Length of the variable specified via 'cluster' ($(length(cl))) does not match the length of the data ($k).")
    cl = Any[a for a in cl]
    ucl = unique(cl); n = length(ucl)
    at = getfield(x, :_attrs)
    if var_names === nothing
        if haskey(at, "yi.names")
            yi_name = at["yi.names"][1]
        else
            _colidx(x, "yi") === nothing && _fail("Cannot determine the name of the 'yi' variable.")
            yi_name = "yi"
        end
        if haskey(at, "vi.names")
            vi_name = at["vi.names"][1]
        else
            _colidx(x, "vi") === nothing && _fail("Cannot determine the name of the 'vi' variable.")
            vi_name = "vi"
        end
    else
        var_names = String.(var_names isa AbstractString ? [var_names] : var_names)
        length(var_names) == 2 || _fail("Argument 'var.names' must be of length 2.")
        yi_name, vi_name = var_names
    end
    jy = _colidx(x, yi_name); jv = _colidx(x, vi_name)
    jy === nothing && _fail("Cannot find variable '$yi_name' in the data frame.")
    jv === nothing && _fail("Cannot find variable '$vi_name' in the data frame.")
    yv = getfield(x, :_cols)[jy]; vv = getfield(x, :_cols)[jv]
    _rtype(yv) in ("integer", "double") || _fail("Variable '$yi_name' is not numeric.")
    _rtype(vv) in ("integer", "double") || _fail("Variable '$vi_name' is not numeric.")
    yi = Float64[ismissing(a) ? NaN : Float64(a) for a in yv]
    vi = Float64[ismissing(a) ? NaN : Float64(a) for a in vv]

    if Vs === nothing
        R = zeros(k, k)
        struct_ == "ID" && (R = Matrix{Float64}(I_(k)))
        if struct_ in ("CS", "CS+CAR", "CS*CAR")
            rho === nothing && _fail("Must specify 'rho' for this var-cov structure.")
            rhov = length(rho) == 1 ? fill(float(rho[1]), n) : Float64.(collect(rho))
            length(rhov) != n && _fail("Length of 'rho' ($(length(rhov))) does not match the number of clusters ($n).")
            (any(>(1), rhov) || any(<(-1), rhov)) && _fail("Value(s) of 'rho' must be in [-1,1].")
            rho = rhov
        end
        if struct_ in ("CAR", "CS+CAR", "CS*CAR")
            phi === nothing && _fail("Must specify 'phi' for this var-cov structure.")
            phiv = length(phi) == 1 ? fill(float(phi[1]), n) : Float64.(collect(phi))
            length(phiv) != n && _fail("Length of 'phi' ($(length(phiv))) does not match the number of clusters ($n).")
            (any(>(1), phiv) || any(<(0), phiv)) && _fail("Value(s) of 'phi' must be in [0,1].")
            phi = phiv
            time === nothing && _fail("Must specify a 'time' variable for this var-cov structure.")
            length(tm) != k && _fail("Length of the variable specified via 'time' ($(length(tm))) does not match the length of the data ($k).")
            if struct_ == "CS*CAR"
                obs === nothing && _fail("Must specify an 'obs' variable for this var-cov structure.")
                length(ob) != k && _fail("Length of the variable specified via 'obs' ($(length(ob))) does not match the length of the data ($k).")
            end
        end
        for (i, u) in enumerate(ucl)
            ix = findall(c -> isequal(c, u), cl)
            if struct_ == "CS"
                R[ix, ix] .= rho[i]
            elseif struct_ == "CAR"
                R[ix, ix] = [phi[i]^abs(tm[a] - tm[b]) for a in ix, b in ix]
            elseif struct_ == "CS+CAR"
                R[ix, ix] = [rho[i] + (1 - rho[i]) * phi[i]^abs(tm[a] - tm[b]) for a in ix, b in ix]
            elseif struct_ == "CS*CAR"
                R[ix, ix] = [(ob[a] == ob[b] ? 1.0 : rho[i]) * phi[i]^abs(tm[a] - tm[b]) for a in ix, b in ix]
            end
        end
        for a in 1:k
            R[a, a] = 1.0
        end
        if any(isnan, R) || any(v -> isnan(v) || v < 0, vi)
            # R: S <- diag(sqrt(vi)); V <- S %*% R %*% S. A matrix product spreads a NaN (0 * NaN is NaN) over whole rows
            # and columns, and sqrt() of a negative variance is NaN with the warning "NaNs produced"
            any(v -> v < 0, vi) && @warn "NaNs produced"
            S = zeros(k, k)
            for a in 1:k
                S[a, a] = vi[a] < 0 ? NaN : sqrt(vi[a])
            end
            SR = [sum(S[a, c] * R[c, b] for c in 1:k) for a in 1:k, b in 1:k]
            Vm = [sum(SR[a, c] * S[c, b] for c in 1:k) for a in 1:k, b in 1:k]
        else
            s = sqrt.(vi)
            Vm = s .* R .* s'
        end
    else
        if Vs isa Real || (Vs isa AbstractVector && !(Vs isa AbstractMatrix))
            Vv = length(Vs) == 1 ? fill(Vs[1], k) : collect(Vs)
            length(Vv) != k && _fail("Length of 'V' ($(length(Vv))) does not match the length of the data frame ($k).")
            Vm = zeros(k, k)
            for a in 1:k
                Vm[a, a] = ismissing(Vv[a]) ? NaN : Float64(Vv[a])
            end
        else
            Vs isa EscalcFrame && (Vs = hcat((Float64[ismissing(a) ? NaN : a for a in c] for c in getfield(Vs, :_cols))...))
            Vm = Float64.(Matrix(Vs))
        end
        size(Vm, 1) == size(Vm, 2) || _fail("'V' must be a square matrix.")
        _issym(Vm) || _fail("'V' must be a symmetric matrix.")
        size(Vm, 1) != k && _fail("Dimensions of 'V' ($(size(Vm, 1))x$(size(Vm, 2))) do not match the length of the data frame ($k).")
        for (i, u) in enumerate(ucl)
            ins = findall(c -> isequal(c, u), cl); out = findall(c -> !isequal(c, u), cl)
            if any(v -> !isnan(v) && abs(v) >= eps(), Vm[ins, out])
                @warn "Estimates in cluster '$(_lab(u))' appear to have non-zero covariances with estimates belonging to different clusters."
            end
        end
    end

    if sub !== nothing
        sb = _chksubset(sub, k)
        x = rsubset(x, sb, :; drop=false)
        yi = yi[sb]; Vm = Vm[sb, sb]; cl = cl[sb]
        k = nrow(x); ucl = unique(cl); n = length(ucl)
        k == 0 && _fail("Processing terminated since k == 0.")
    end
    if narm[1]
        hasna = isnan.(yi) .| _anyNAv(Vm)
        if any(hasna)
            nn = .!hasna
            x = rsubset(x, nn, :; drop=false)
            yi = yi[nn]; Vm = Vm[nn, nn]; cl = cl[nn]
        end
        k = nrow(x); ucl = unique(cl); n = length(ucl)
        k == 0 && _fail("Processing terminated since k == 0.")
    end
    if checkpd
        allpd = true
        for u in ucl
            ix = findall(c -> isequal(c, u), cl)
            Vi = Vm[ix, ix]
            # R: eigen(Vi, symmetric=TRUE, only.values=TRUE) reads the lower triangle (LAPACK dsyevr, uplo = "L")
            if !any(isnan, Vi) && any(eigvals(Symmetric(Vi, :L)) .<= eps())
                allpd = false
                @warn "'V' appears to be not positive definite in cluster $(_lab(u))."
            end
        end
        allpd || _fail("Cannot aggregate estimates with a non-positive-definite 'V' matrix.")
    end
    yagg = Vector{Union{Missing,Float64}}(missing, n); vagg = Vector{Union{Missing,Float64}}(missing, n)
    for (i, u) in enumerate(ucl)
        ix = findall(c -> isequal(c, u), cl)
        Vi = Vm[ix, ix]
        if weighted
            ch = any(isnan, Vi) ? nothing : cholesky(Symmetric(Vi, :U); check=false)
            (ch === nothing || !issuccess(ch)) && _fail("Cannot take inverse of 'V' in cluster $(_lab(u)).")
            Wi = inv(ch)
            sW = sum(Wi)
            val = sum(Wi * yi[ix]) / sW
            yagg[i] = isnan(val) ? missing : val
            vagg[i] = 1 / sW
        else
            ki = length(ix)
            val = sum(yi[ix]) / ki
            yagg[i] = isnan(val) ? missing : val
            vagg[i] = sum(Vi) / ki^2
        end
    end
    if fun !== nothing
        (fun isa Union{Tuple,AbstractVector} && length(fun) == 3 && all(f -> f isa Function, fun)) ||
            _fail("Argument 'fun' must be a list of functions of length 3.")
        fun1, fun2, fun3 = fun
    else
        fun1 = _fun_mean(narm[2]); fun2 = fun1; fun3 = _fun_mode(narm[2])
    end
    groups = [findall(c -> isequal(c, u), cl) for u in ucl]
    xcols = getfield(x, :_cols); xnames = getfield(x, :_names)
    newcols = Any[]
    for c in xcols
        T = c isa EFactor ? "factor" : _rtype(c)
        f = T in ("integer", "double") ? fun1 : T == "logical" ? fun2 : fun3
        rs = Any[]
        for g in groups
            v = c isa EFactor ? Union{Missing,String}[c[a] for a in g] : _take(c, g)
            push!(rs, fun === nothing && c isa EFactor ? _fun_mode(narm[2], c.levels)(v) : f(v))
        end
        col = _results_col(rs)
        T == "factor" && (col = EFactor(col))
        push!(newcols, col)
    end
    for (j, nmj) in enumerate(xnames)
        if nmj == yi_name
            newcols[j] = yagg
        elseif nmj == vi_name
            newcols[j] = vagg
        end
    end
    xnm = copy(xnames)
    cattrs = [Dict{String,Any}() for _ in xnm]
    if addk
        push!(xnm, "ki"); push!(newcols, Int[length(g) for g in groups]); push!(cattrs, Dict{String,Any}())
    end
    jyx = findfirst(==(yi_name), xnames)
    measure = get(getfield(x, :_colattrs)[jyx], "measure", "GEN")
    cattrs[findfirst(==(yi_name), xnm)]["measure"] = measure
    xagg = EscalcFrame(xnm, newcols; colattrs=cattrs,
                       attrs=Dict{String,Any}("yi.names" => [yi_name], "vi.names" => [vi_name]),
                       class=["escalc", "data.frame"])
    xd = get(at, "digits", nothing)
    getfield(xagg, :_attrs)["digits"] = digits !== nothing ? _get_digits(digits, xd) : xd === nothing ? 4 : xd
    if select !== nothing
        sel = select isa Union{AbstractString,Symbol} ? [select] : select
        xagg = rsubset(xagg, :, sel; drop=false)
    end
    setfield!(xagg, :_rn, string.(1:nrow(xagg))); setfield!(xagg, :_rnkind, :auto)
    xagg
end

_lab(u) = u isa Real ? _rnum(u) : string(u)
# base::all.equal.numeric(target, current, tolerance = tol) as TRUE / FALSE: only the elements that differ are counted,
# the mean difference is relative to their mean absolute value (absolute where that mean is not above the tolerance)
function _allequal(t::AbstractVector{Float64}, c::AbstractVector{Float64}, tol::Float64)
    out = isnan.(t)
    out == isnan.(c) || return false
    out = out .| (t .== c)
    all(out) && return true
    tt = t[.!out]; cc = c[.!out]
    N = length(tt)
    scale = 0.0; xy = 0.0                    # R: sum(abs(target)/N), sum(abs(target - current)/N), added in order
    for i in 1:N
        scale += abs(tt[i]) / N
        xy += abs(tt[i] - cc[i]) / N
    end
    (isfinite(scale) && scale > tol) && (xy = xy / scale)
    return !(isnan(xy) || xy > tol)
end
# base::isSymmetric.matrix(V): rows 1, 2, n - 1 and n against their columns at 8 * tol, then the whole matrix at
# tol = 100 * .Machine$double.eps
_issym(V) = begin
    n = size(V, 1)
    tol = 100 * eps()
    if n > 1
        for i in unique((1, 2, n - 1, n))
            _allequal(Float64.(V[i, :]), Float64.(V[:, i]), 8 * tol) || return false
        end
    end
    return _allequal(Float64.(vec(V)), Float64.(vec(permutedims(V))), tol)
end
I_(k) = [a == b ? 1.0 : 0.0 for a in 1:k, b in 1:k]

# =============================================================================================
# print.escalc
# =============================================================================================

# R: format() of one data-frame column; character/factor columns are not padded here
function _fmt_df_col(c)
    if c isa EFactor || _coltype(c) === String
        return String[ismissing(s) ? "<NA>" : s for s in c]
    end
    T = _coltype(c)
    s = T === Bool ? String[ismissing(a) ? "NA" : a ? "TRUE" : "FALSE" for a in c] :
        T === Int ? String[ismissing(a) ? "NA" : string(a) for a in c] : _rformat_num(c)
    w = maximum(length, s; init=0)
    String[lpad(a, w) for a in s]
end

# One output line. `table=true`: metafor's .print.table() does cat(line, "\n"), so the line ends in a space
# (print.escalc); `table=false`: plain print.data.frame / print.default output, no trailing space.
_dfline(io::IO, s::AbstractString, table::Bool) = table ? _rline(io, s) : println(io, s)

# R: print.data.frame() core (cols already formatted); `width` is R's `width` option
function _print_df(io::IO, rn::Vector{String}, cn::Vector{String}, cols::Vector{Vector{String}}; right::Bool=true, width::Int=_RWIDTH[],
                   table::Bool=true)
    nc = length(cn)
    rlabw = maximum(length, rn; init=0)
    w = [max(length(cn[j]), maximum(length, cols[j]; init=0)) for j in 1:nc]
    just(s, wd) = right ? lpad(s, wd) : rpad(s, wd)
    jmin = 1
    while jmin <= nc
        wd = rlabw; jmax = jmin
        while true
            wd += w[jmax] + 1; jmax += 1
            (jmax <= nc && wd + w[jmax] + 1 < width) || break
        end
        js = jmin:jmax-1
        _dfline(io, repeat(" ", rlabw) * join(" " * just(cn[j], w[j]) for j in js), table)
        for r in eachindex(rn)
            _dfline(io, rpad(rn[r], rlabw) * join(" " * just(cols[j][r], w[j]) for j in js), table)
        end
        jmin = jmax
    end
end

function _print_frame(io::IO, x::EscalcFrame, cols::Vector{Vector{String}}; row_names::Bool=true, right::Bool=true,
                      max=nothing, width::Int=_RWIDTH[], table::Bool=true)
    cn = getfield(x, :_names); n = nrow(x)
    if n == 0
        # print.default(names(x), quote = FALSE) followed by the "<0 rows>" line
        # (a vector longer than one line is wrapped at the option 'width', with the index of its first element in front)
        w = maximum(length, cn; init=0)
        items = [rpad(s, w) for s in cn]
        lw = length(string("[", length(items), "]"))
        perline = Base.max(1, (width - lw) ÷ (w + 1))
        for i in 1:perline:length(items)
            _dfline(io, string(lpad(string("[", i, "]"), lw), " ", join(items[i:Base.min(i + perline - 1, end)], " ")), table)
        end
        isempty(items) && _dfline(io, "character(0)", table)
        _dfline(io, "<0 rows> (or 0-length row.names)", table)
        return
    end
    mx = max === nothing ? 99999 : max
    n0 = length(cn) == 0 ? n : mx ÷ length(cn)
    omit = n0 < n
    rows = omit ? (1:n0) : (1:n)
    rn = row_names ? getfield(x, :_rn)[rows] : fill("", length(rows))
    _print_df(io, rn, cn, [c[rows] for c in cols]; right=right, width=width, table=table)
    omit && _dfline(io, " [ reached 'max' / getOption(\"max.print\") -- omitted $(n - n0) rows ]", table)
    nothing
end

"""
    print_escalc(io, x; digits=nothing, row_names=true, right=true, max=nothing, width=80)

`print.escalc`: the `yi`, `vi`, `sei`, `zi`, `pval`, `ci.lb` and `ci.ub` variables are rounded according to
`digits` (a number, a `NamedTuple` or a `Dict` with names est, se, test, pval, ci, var, ...; default: the
`digits` attribute), then the data frame is printed as `print.data.frame` does, between blank lines.
`row_names`, `right` and `max` are the arguments of `print.data.frame` that R passes through `...`.
"""
function print_escalc(io::IO, x0::Union{EscalcFrame,Escalc}; digits=nothing, row_names::Bool=true, right::Bool=true,
                      max=nothing, width::Int=_RWIDTH[])
    x = _asframe(x0)
    _iscls(x) || _fail("Argument 'x' must be an object of class \"escalc\".")
    d = _get_digits(digits, attr(x, "digits"))
    nm = getfield(x, :_names)
    cols = Vector{String}[]
    pos(a) = Int[p for p in (findfirst(==(s), nm) for s in something(attr(x, a), String[])) if p !== nothing]
    fm = Dict{Int,Function}()
    for (a, dg, f) in (("yi.names", d.est, _rfmtx), ("vi.names", d.var, _rfmtx), ("sei.names", d.se, _rfmtx),
                       ("zi.names", d.test, _rfmtx), ("pval.names", d.pval, _rfmtp),
                       ("ci.lb.names", d.ci, _rfmtx), ("ci.ub.names", d.ci, _rfmtx))
        for p in pos(a)
            fm[p] = v -> f(v, dg)
        end
    end
    # R: print.data.frame() keeps the first max %/% ncol rows before format.data.frame() pads the
    # columns, whereas the fmtx()-formatted yi/vi/... columns were formatted over all rows
    nr = nrow(x); nc = length(nm)
    n0 = (max === nothing || nc == 0) ? nr : min(nr, max ÷ nc)
    for (j, c) in enumerate(getfield(x, :_cols))
        push!(cols, haskey(fm, j) ? String[fm[j](v) for v in c] : _fmt_df_col(c[1:n0]))
    end
    println(io)
    _print_frame(io, x, cols; row_names=row_names, right=right, max=max, width=width)
    println(io)
    nothing
end
print_escalc(io::IO, x; kw...) = _fail("Argument 'x' must be an object of class \"escalc\".")

function Base.show(io::IO, ::MIME"text/plain", x::EscalcFrame; kwargs...)
    if _iscls(x)
        print_escalc(io, x; kwargs...)
    else
        cols = [_fmt_df_col(c) for c in getfield(x, :_cols)]
        _print_frame(io, x, cols; table=false, kwargs...)   # plain data.frame: print.data.frame, no .print.table
    end
end
Base.show(io::IO, x::EscalcFrame) = show(io, MIME"text/plain"(), x)


# =============================================================================================
# `Escalc` (the result of `escalc()`) as a first-class escalc object
# =============================================================================================
#
# `Escalc` keeps yi, vi, measure and the full data frame (`frame::EsFrame`). The methods of this file work on
# `EscalcFrame`; for an `Escalc` they convert to an `EscalcFrame` (`_ef`, lossless: columns, column attributes,
# row names with their kind, object attributes, class), apply the R method, and convert the result back
# (`_wrap`). The result is again an `Escalc` whenever it is still an escalc object with its yi and vi columns,
# otherwise (e.g. `x[:, ["author", "year"]]`, R's plain data.frame) it is an `EscalcFrame`.

const _ESFIELDS = (:measure, :columns, :yi, :vi, :data, :frame)

_dig_to_nt(d::Pair...) = NamedTuple{Tuple(Symbol(p.first) for p in d)}(Tuple(p.second for p in d))
_dig_to_nt(d::AbstractVector{<:Pair}) = _dig_to_nt(d...)
_dig_to_nt(d) = d

function _ef(x::Escalc)
    f = x.frame
    f === nothing && return EscalcFrame(x)
    return _ef(f, ["escalc", "data.frame"])    # R: removing or re-adding 'yi' does not change the class
end
function _ef(f, cls::Vector{String})
    names = String[c.name for c in f.cols]
    cols = Any[c.v isa EsFactor ? EFactor(c.v.vals; levels=c.v.levels, ordered=c.v.ordered) : c.v for c in f.cols]
    cattrs = Dict{String,Any}[]
    for c in f.cols
        d = Dict{String,Any}()
        for (k, v) in c.attrs
            d[k] = (k == "measure" && v isa AbstractVector && length(v) == 1) ? v[1] : v
        end
        push!(cattrs, d)
    end
    at = Dict{String,Any}()
    for (k, v) in f.attrs
        at[k] = k == "digits" ? _dig_to_nt(v) : v
    end
    EscalcFrame(names, cols; colattrs=cattrs, rn=f.rownames,
                rnkind=es_rownames_auto(f) ? :auto : f.rn_int ? :int : :chr, attrs=at, class=cls)
end

function _esframe(x::EscalcFrame)
    nm = getfield(x, :_names); cs = getfield(x, :_cols); ca = getfield(x, :_colattrs)
    cols = EsCol[]
    for j in eachindex(nm)
        v = cs[j] isa EFactor ? EsFactor(cs[j].levels, Union{Missing,String}[cs[j][i] for i in 1:length(cs[j])], cs[j].ordered) : cs[j]
        at = Pair{String,Any}[k => (k == "measure" && v isa AbstractVector && !(ca[j][k] isa AbstractVector) ? [ca[j][k]] : ca[j][k])
                              for k in keys(ca[j])]
        # keep R's attribute order for the ones escalc() creates
        sort!(at, by=p -> something(findfirst(==(p.first), ("ni", "slab", "measure")), 4))
        push!(cols, EsCol(nm[j], v, at))
    end
    ga = getfield(x, :_attrs)
    fa = Pair{String,Any}[]
    order = vcat(["digits", "yi.names", "vi.names"], sort!(String[k for k in keys(ga) if !(k in ("digits", "yi.names", "vi.names"))]))
    for k in order
        haskey(ga, k) || continue
        v = ga[k]
        push!(fa, k => (k == "digits" && v isa NamedTuple ? Pair{String,Any}[string(a) => b for (a, b) in pairs(v)] : v))
    end
    rk = getfield(x, :_rnkind)
    EsFrame(cols, copy(getfield(x, :_rn)), rk != :chr, fa, rk == :int)
end

_fvec(v) = Union{Missing,Float64}[(ismissing(a) || (a isa AbstractFloat && isnan(a))) ? missing : Float64(a) for a in v]

# result of an R method on an `Escalc`: an `Escalc` when it still is an escalc object with its yi/vi columns
function _wrap(ef::EscalcFrame, measure="GEN")
    _iscls(ef) || return ef
    nm = getfield(ef, :_names)
    yn = attr(ef, "yi.names"); vn = attr(ef, "vi.names")
    (yn === nothing || vn === nothing || isempty(yn) || isempty(vn)) && return ef
    jy = findfirst(==(yn[1]), nm); jv = findfirst(==(vn[1]), nm)
    (jy === nothing || jv === nothing) && return ef
    cs = getfield(ef, :_cols)
    all(c -> !(c isa EFactor) && eltype(c) <: Union{Missing,Real}, (cs[jy], cs[jv])) || return ef
    # the 'yi' / 'vi' fields and the columns of the frame are the same vectors, so that x.yi[i] = v changes both
    for j in (jy, jv)
        cs[j] isa Vector{Union{Missing,Float64}} || (cs[j] = _fvec(cs[j]))
    end
    m = get(getfield(ef, :_colattrs)[jy], "measure", measure)
    m isa AbstractVector && (m = m[1])
    keep = unique!(j -> nm[j], [j for j in eachindex(nm) if j != jy && j != jv])
    data = isempty(keep) ? nothing :
        NamedTuple{Tuple(Symbol(nm[j]) for j in keep)}(Tuple(cs[j] isa EFactor ? cs[j] : cs[j] for j in keep))
    Escalc(String(m), NamedTuple(), cs[jy], cs[jv], data, _esframe(ef))
end

function _resync!(x::Escalc, ef::EscalcFrame)
    y = _wrap(ef, x.measure)
    if !(y isa Escalc)
        # R: x$yi <- NULL (or vi) removes the column; the removed values are not kept in the object
        nm = getfield(ef, :_names); cs = getfield(ef, :_cols)
        for s in (:yi, :vi)
            a = attr(ef, "$s.names")
            j = findfirst(==(a === nothing || isempty(a) ? String(s) : a[1]), nm)
            num = j !== nothing && !(cs[j] isa EFactor) && eltype(cs[j]) <: Union{Missing,Real}
            num && !(cs[j] isa Vector{Union{Missing,Float64}}) && (cs[j] = _fvec(cs[j]))
            setfield!(x, s, num ? cs[j] : Vector{Union{Missing,Float64}}(missing, nrow(ef)))
        end
        setfield!(x, :data, nothing)
        setfield!(x, :frame, _esframe(ef))
        return x
    end
    for f in _ESFIELDS
        setfield!(x, f, getfield(y, f))
    end
    x
end

# ---- the R-like data frame interface on `Escalc`
nrow(x::Escalc) = length(getfield(x, :yi))
ncol(x::Escalc) = ncol(_ef(x))
rownames(x::Escalc) = rownames(_ef(x))
rclass(x::Escalc) = rclass(_ef(x))
attr(x::Escalc, name::AbstractString) = attr(_ef(x), name)
colattrs(x::Escalc, name::AbstractString) = colattrs(_ef(x), name)
Base.size(x::Escalc) = (nrow(x), ncol(x))
Base.copy(x::Escalc) = _wrap(copy(_ef(x)), x.measure)
function setattr!(x::Escalc, name::AbstractString, value)
    ef = _ef(x); setattr!(ef, name, value); _resync!(x, ef); value
end

Base.propertynames(x::Escalc, private::Bool=false) =
    (_ESFIELDS..., Tuple(Symbol.(x.frame === nothing ? String[] : names(x.frame)))...)
function Base.getproperty(x::Escalc, s::Symbol)
    f = getfield(x, :frame)
    (s in _ESFIELDS && s !== :yi && s !== :vi) && return getfield(x, s)
    name = String(s)
    i = f === nothing ? nothing : findfirst(c -> c.name == name, f.cols)
    if s === :yi || s === :vi
        f === nothing && return ECol(getfield(x, s), Dict{String,Any}())
        i === nothing && return eattr(f, name * ".names") === nothing ? nothing : ECol(getfield(x, s), Dict{String,Any}())
    end
    i === nothing && return nothing                            # R: x$name of a column that is not there is NULL
    c = f.cols[i]
    # the 'yi'/'vi' field only when this column is listed in the 'yi.names'/'vi.names' attribute
    a = s === :yi || s === :vi ? eattr(f, name * ".names") : nothing
    v = a !== nothing && name in (a isa AbstractString ? [a] : a) ? getfield(x, s) : c.v
    isempty(c.attrs) && !(v isa Vector) && return v
    ECol(v, Dict{String,Any}(k => (k == "measure" && a isa AbstractVector && length(a) == 1 ? a[1] : a) for (k, a) in c.attrs))
end
# `x.name = value` for an `Escalc` is R's `$<-.escalc` (`nothing` removes the column)
function Base.setproperty!(x::Escalc, s::Symbol, value)
    ef = _ef(x)
    setproperty!(ef, s, value)
    _resync!(x, ef)
    value
end

# `[.escalc`
Base.getindex(x::Escalc, i, j) = _wrap(rsubset(_ef(x), i, j), x.measure)
Base.getindex(x::Escalc, j::AbstractVector) = (r = _rsub_list(_ef(x), j); r isa EscalcFrame ? _wrap(r, x.measure) : r)
Base.getindex(x::Escalc, j::Integer) = x[[j]]
rsubset(x::Escalc, i, j; kwargs...) = (r = rsubset(_ef(x), i, j; kwargs...); r isa parentmodule(@__MODULE__).Reshape.RList ? r : _wrap(r, x.measure))

head(x::Escalc, n::Integer=6) = _wrap(head(_ef(x), n), x.measure)

cbind(x::Escalc, args...; kwargs...) = _wrap(cbind(_ef(x), args...; kwargs...), x.measure)
rbind(x::Escalc, args...; deparse_level=1) = _wrap(rbind(_ef(x), args...), x.measure)     # deparse.level only names matrix arguments in R
Base.summary(x::Escalc; kwargs...) = _wrap(summary(_ef(x); kwargs...), x.measure)
aggregate(x::Escalc; kwargs...) = _wrap(aggregate(_ef(x); kwargs...), x.measure)
const _PM = parentmodule(@__MODULE__)
# a selection of columns without yi and vi, or the result of cbind(), is a plain data frame and still serves as 'data'
_PM.es_frame(x::EscalcFrame) = _esframe(x)
_PM.Reshape._as_frame(x::EscalcFrame) = _PM.Reshape._as_frame(_esframe(x))
_PM._fit_data(x::EscalcFrame) = _PM._fit_data(_esframe(x))
_PM._fit_colattrs(x::EscalcFrame, name::AbstractString) = _PM._fit_colattrs(_esframe(x), name)
# the conv_*() functions return a HelperFrame of R's class "escalc"
aggregate(x::_PM.HelperFrame; kwargs...) = aggregate(_PM._hf_escalc(x); kwargs...)
cbind(x::_PM.HelperFrame, args...; kwargs...) = _wrap(cbind(_argframe(x), args...; kwargs...))
rbind(x::_PM.HelperFrame, args...; deparse_level=1) = _wrap(rbind(_argframe(x), args...))
# an argument of cbind() and rbind(): the data frames of the package as an EscalcFrame
_argframe(a) = a
_argframe(a::Escalc) = _asframe(a)
_argframe(a::_PM.HelperFrame) = _ef(_PM.es_frame(copy(a)), copy(a.cls))
_argframe(a::_PM.Reshape.RFrame) = _ef(_PM.es_frame(a), ["data.frame"])
_argframe(a::DataFrames.DataFrame) = _ef(_PM.es_frame(a), ["data.frame"])

Base.show(io::IO, ::MIME"text/plain", x::Escalc; kwargs...) = print_escalc(io, x; kwargs...)
Base.show(io::IO, x::Escalc) = print_escalc(io, x)

end # module EscalcMethods
