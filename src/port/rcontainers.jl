# SPDX-License-Identifier: GPL-2.0-only
# R-style `rclass`, `head`, `rownames`, `attr` and text `show` for the non-frame containers
# (RList, RArray, RFactor, NamedVec, plain vectors and matrices). Behaviour follows the R 5.0-1
# cross-check output (test/port/oracle_r50/r_style_frame_and_vector_containers.json).
# Part of the Julia version of the R package metafor (GPL >= 2); see the package LICENSE.
#
# Included in the top-level Metafor module after escalc_methods.jl (uses _rformat_num from print_s5.jl).

using .Reshape: RFactor, RArray, RList

# ---- rclass --------------------------------------------------------------------------------------------
_rclass_scalar(::Type{T}) where {T} =
    nonmissingtype(T) <: Bool ? "logical" :
    nonmissingtype(T) <: Integer ? "integer" :
    nonmissingtype(T) <: AbstractFloat ? "numeric" :
    nonmissingtype(T) <: AbstractString ? "character" : "list"

function EscalcMethods.rclass(x::AbstractArray)
    n = ndims(x)
    n == 1 && return [_rclass_scalar(eltype(x))]
    n == 2 ? ["matrix", "array"] : ["array"]
end
EscalcMethods.rclass(x::RArray) = ndims(x.data) == 2 ? ["matrix", "array"] : ["array"]
EscalcMethods.rclass(::RList) = ["list"]
EscalcMethods.rclass(::RFactor) = ["factor"]
EscalcMethods.rclass(::EscalcMethods.EFactor) = ["factor"]
EscalcMethods.rclass(x::NamedVec) = [_rclass_scalar(eltype(x.values))]

# ---- head / rownames / attr ----------------------------------------------------------------------------
function head(x::NamedVec, n::Integer=6)
    k = length(x.values)
    m = n >= 0 ? min(n, k) : max(k + n, 0)
    NamedVec(x.names[1:m], x.values[1:m])
end
EscalcMethods.rownames(x::NamedVec) = nothing     # R: rownames() of a vector is NULL (its labels are names())
# nrow/ncol/rownames of a data frame (Reshape keeps its own nrow/ncol for internal use; these are the package functions)
EscalcMethods.nrow(x::Reshape.RFrame) = Reshape.nrow(x)
EscalcMethods.ncol(x::Reshape.RFrame) = Reshape.ncol(x)
EscalcMethods.rownames(x::Reshape.RFrame) = copy(x.rownames)

EscalcMethods.attr(x::RArray, name::AbstractString) =
    name == "dim" ? collect(size(x.data)) :
    name == "dimnames" ? Any[d === nothing ? nothing : copy(d) for d in x.dimnames] : nothing
EscalcMethods.attr(x::RFactor, name::AbstractString) =
    name == "levels" ? copy(x.levels) : name == "class" ? "factor" : nothing
EscalcMethods.attr(x::NamedVec, name::AbstractString) = name == "names" ? copy(x.names) : nothing

# ---- R-style printing ----------------------------------------------------------------------------------
# format() of one atomic vector as R's print.default would show its elements (strings quoted when `quote`)
function _rc_fmt(v::AbstractVector; quote_str::Bool=true)
    T = nonmissingtype(eltype(v))
    if T <: Bool
        String[ismissing(a) ? "NA" : a ? "TRUE" : "FALSE" for a in v]
    elseif T <: Integer
        String[ismissing(a) ? "NA" : string(a) for a in v]
    elseif T <: AbstractFloat
        _rformat_num(v)
    else
        String[ismissing(a) ? (quote_str ? "NA" : "<NA>") : (quote_str ? string('"', a, '"') : String(a)) for a in v]
    end
end

# print.default of an atomic vector: `[i]`-prefixed lines wrapped to `width`; strings left-justified, else right
function _rc_print_vec(io::IO, items::Vector{String}; left::Bool=false, width::Int=_RWIDTH[])
    n = length(items)
    n == 0 && return nothing
    w = maximum(length, items)
    lw = length(string("[", n, "]"))
    per = max(1, (width - lw) ÷ (w + 1))
    for s in 1:per:n
        idx = s:min(s + per - 1, n)
        println(io, lpad(string("[", s, "]"), lw), " ",
                join((left ? rpad(items[i], w) : lpad(items[i], w) for i in idx), " "))
    end
    nothing
end

# print of a matrix whose columns are already formatted; row/column labels default to [i,] / [,j]
function _rc_print_matrix(io::IO, rn, cn, cols::Vector{Vector{String}}; left::Bool=false, width::Int=_RWIDTH[])
    nr = isempty(cols) ? 0 : length(cols[1]); nc = length(cols)
    rl = rn === nothing ? ["[$i,]" for i in 1:nr] : String[ismissing(s) ? "<NA>" : s for s in rn]
    cl = cn === nothing ? ["[,$j]" for j in 1:nc] : String[ismissing(s) ? "<NA>" : s for s in cn]
    rlabw = maximum(length, rl; init=0)
    w = [max(length(cl[j]), maximum(length, cols[j]; init=0)) for j in 1:nc]
    jmin = 1
    while jmin <= nc
        wd = rlabw; jmax = jmin
        while true
            wd += w[jmax] + 1; jmax += 1
            (jmax <= nc && wd + w[jmax] + 1 < width) || break
        end
        js = jmin:jmax-1
        pad = left ? rpad : lpad
        println(io, repeat(" ", rlabw), join(" " * pad(cl[j], w[j]) for j in js))
        for r in 1:nr
            println(io, rpad(rl[r], rlabw), join(" " * pad(cols[j][r], w[j]) for j in js))
        end
        jmin = jmax
    end
    nothing
end

function _rc_print_slice(io::IO, A::AbstractMatrix, rn, cn)
    cols = Vector{String}[_rc_fmt(collect(A[:, j]); quote_str=true) for j in 1:size(A, 2)]
    # character matrices are printed quoted by R and left-justified; numbers/logicals right-justified
    _rc_print_matrix(io, rn, cn, cols; left=eltype(A) <: Union{Missing,AbstractString})
end

function Base.show(io::IO, ::MIME"text/plain", x::RArray)
    A = x.data; nd = ndims(A)
    if nd == 1
        dn = x.dimnames[1]
        if dn === nothing
            _rc_print_vec(io, _rc_fmt(vec(collect(A))))
        else
            show(io, MIME"text/plain"(), NamedVec(String[ismissing(s) ? "<NA>" : s for s in dn], collect(A)))
        end
    elseif nd == 2
        _rc_print_slice(io, A, x.dimnames[1], x.dimnames[2])
    else
        # R: ", , k1" header, blank line, the 2-d slice, blank line (for every slice of dims 3..N)
        for I in CartesianIndices(size(A)[3:end])
            lab = join((x.dimnames[d + 2] === nothing ? string(I[d]) : string(x.dimnames[d + 2][I[d]])
                        for d in 1:length(I)), ", ")
            println(io, ", , ", lab)
            println(io)
            _rc_print_slice(io, A[:, :, Tuple(I)...], x.dimnames[1], x.dimnames[2])
            println(io)
        end
    end
    nothing
end

function Base.show(io::IO, ::MIME"text/plain", x::RFactor)
    if isempty(x.codes)
        println(io, "factor(0)")
    else
        lab = String[ismissing(c) ? "<NA>" : x.levels[c] for c in x.codes]
        w = maximum(length, lab)
        _rc_print_vec(io, String[rpad(s, w) for s in lab]; left=true)
    end
    println(io, "Levels: ", join(x.levels, " "))
    nothing
end

function Base.show(io::IO, ::MIME"text/plain", x::NamedVec; width::Int=_RWIDTH[])
    n = length(x.values)
    if n == 0
        println(io, "named ", lowercase(rclass(x)[1]) == "numeric" ? "numeric(0)" : string(rclass(x)[1], "(0)"))
        return nothing
    end
    vals = _rc_fmt(x.values)
    w = max(maximum(length, x.names), maximum(length, vals))
    per = max(1, width ÷ (w + 1))
    for s in 1:per:n
        idx = s:min(s + per - 1, n)
        println(io, join((lpad(x.names[i], w) * " " for i in idx)))
        println(io, join((lpad(vals[i], w) * " " for i in idx)))
    end
    nothing
end

# print.default of a list: `$name` / `[[i]]` headers, element print, blank line; nested lists get a prefix
function _rc_print_item(io::IO, v; prefix::String)
    if v isa RList
        _rc_print_list(io, v; prefix=prefix)
    elseif v isa AbstractVector || v isa Number || v isa AbstractString || v isa Missing
        vv = v isa AbstractVector ? v : [v]
        _rc_print_vec(io, _rc_fmt(vv); left=nonmissingtype(eltype(vv)) <: AbstractString)
    else
        show(io, MIME"text/plain"(), v)
    end
end
function _rc_print_list(io::IO, x::RList; prefix::String="")
    if isempty(x.items)
        println(io, prefix == "" ? "list()" : "list()")
        return nothing
    end
    for (i, v) in enumerate(x.items)
        nm = x.names === nothing ? nothing : x.names[i]
        tag = (nm === nothing || ismissing(nm) || nm == "") ? string(prefix, "[[", i, "]]") : string(prefix, "\$", nm)
        println(io, tag)
        _rc_print_item(io, v; prefix=tag)
        println(io)    # R: a blank line after every element, also after a nested list (which ends in its own blank)
    end
    nothing
end
function Base.show(io::IO, ::MIME"text/plain", x::RList)
    _rc_print_list(io, x)
    nothing
end
