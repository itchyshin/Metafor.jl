# SPDX-License-Identifier: GPL-2.0-only
# Translated from metafor R/formatters.r (fmtp, fmtp2, fmtx, fmtt), R/replmiss.r and R/dfround.r
# (Wolfgang Viechtbauer), R 5.3-4, pinned commit 0031b3e. See PROVENANCE-helpers.md.
#
# Data representation (shared with conv.jl):
#  * NA is `missing`; NaN is NaN.
#  * `HelperFrame` is a minimal R data.frame: column names, columns, per-column attributes
#    (R attributes such as `ni`, `measure`, `tval`), optional row names, frame attributes and class.
#  * `HFactor` is an R factor column.
#  * fmtp/fmtp2/fmtx return a `FmtChar` (R: a `noquote` character vector or matrix);
#    fmtt returns a `FmtChar` of length one, or an `RCall` when `call=true`.
#  * `Int32` stands for an R integer scalar (`2L`); `Int`/`Float64` stand for an R double. This only
#    matters for fmtx(drop0ifint=TRUE), which in R acts only when `digits` is an integer.

using Printf

# ------------------------------------------------------------------------------------------------
# containers

"""
    HFactor(levels, codes)
    HFactor(x)

A categorical column, the counterpart of an R factor. It stores the distinct labels and, for each
element, the position of its label (or `missing`).

# Arguments
- `levels::Vector{String}`: the distinct labels, in order.
- `codes::Vector{Union{Missing,Int}}`: for each element, the index into `levels`, or `missing`.
- `x`: (second form) a vector of strings, possibly with `missing`; the levels are the sorted unique values.

`length(f)`, `copy(f)` and `f[i]` (the label of element `i`) work as you would expect.

# Example
```julia
f = HFactor(["b", "a", "b", missing])
f.levels   # ["a", "b"]
f.codes    # [2, 1, 2, missing]
f[1]       # "b"
```
"""
struct HFactor
    levels::Vector{String}
    codes::Vector{Union{Missing,Int}}
end
Base.length(f::HFactor) = length(f.codes)
Base.copy(f::HFactor) = HFactor(f.levels, copy(f.codes))
Base.getindex(f::HFactor, i::Int) = ismissing(f.codes[i]) ? missing : f.levels[f.codes[i]]
"""
Positions selected by an R vector subscript `I` on a vector of length `n` (R: `[.factor`): a logical mask, positive integers
(0 selects nothing) or negative integers (those positions are dropped; mixing positive and negative is an error).
"""
function _factor_pos(I, n::Integer)
    I isa AbstractVector{Bool} && return findall(I)
    p = collect(Int, I)
    if any(<(0), p)
        any(>(0), p) && throw(ArgumentError("only 0's may be mixed with negative subscripts"))
        return [j for j in 1:n if !(-j in p)]
    end
    return filter(!=(0), p)
end
# a vector subscript keeps the levels, as `[.factor` does
Base.getindex(f::HFactor, I::AbstractVector) = HFactor(f.levels, f.codes[_factor_pos(I, length(f.codes))])
HFactor(x::AbstractVector{<:Union{Missing,AbstractString}}) = begin
    lv = sort(unique(String[v for v in x if !ismissing(v)]); lt=(a, b) -> Reshape._collate_lt(a, b))   # R's locale order
    HFactor(lv, Union{Missing,Int}[ismissing(v) ? missing : findfirst(==(v), lv) for v in x])
end

"""
    HelperFrame(names, cols; rownames=nothing, attrs=Dict{String,Any}(), cls=["data.frame"])

A small table of named columns, standing in for an R data frame in the helper functions
(`replmiss`, `dfround`, and the like). It is not a general data-frame type.

# Arguments
- `names`: column names (converted to strings).
- `cols`: a vector of columns (numeric vectors, string vectors, or `HFactor`), one per name, all of the same length.
- `rownames`: row names, or `nothing` for automatic numbering `1..n`.
- `attrs`: attributes of the whole frame (a `Dict{String,Any}`).
- `cls`: the class labels, by default `["data.frame"]`.

Each column can also carry its own attributes (the `colattrs` field), such as R's `ni` or `measure`.

# Example
```julia
f = HelperFrame(["yi", "vi"], [[0.1, 0.4, missing], [0.02, 0.03, 0.05]])
f.names   # ["yi", "vi"]
copy(f)   # an independent copy
```
"""
mutable struct HelperFrame
    names::Vector{String}
    cols::Vector{Any}
    colattrs::Vector{Dict{String,Any}}
    rownames::Union{Nothing,Vector{String}}      # nothing: automatic row names 1..n
    attrs::Dict{String,Any}
    cls::Vector{String}
end
HelperFrame(names, cols; rownames=nothing, attrs=Dict{String,Any}(), cls=["data.frame"]) =
    HelperFrame(String.(names), Any[c for c in cols], [Dict{String,Any}() for _ in cols], rownames,
                Dict{String,Any}(attrs), String.(cls))
Base.copy(f::HelperFrame) = HelperFrame(copy(f.names), Any[copy(c) for c in f.cols],
    [deepcopy(a) for a in f.colattrs], f.rownames === nothing ? nothing : copy(f.rownames), deepcopy(f.attrs), copy(f.cls))
hnrow(f::HelperFrame) = isempty(f.cols) ? 0 : length(f.cols[1])
hncol(f::HelperFrame) = length(f.cols)
hasname(f::HelperFrame, nm) = nm in f.names
colindex(f::HelperFrame, nm) = findfirst(==(nm), f.names)
getcol(f::HelperFrame, nm) = f.cols[colindex(f, nm)]
function setcol!(f::HelperFrame, nm, v; attrs=nothing)
    i = colindex(f, nm)
    if i === nothing
        push!(f.names, nm); push!(f.cols, v); push!(f.colattrs, attrs === nothing ? Dict{String,Any}() : attrs)
    else
        f.cols[i] = v
        attrs !== nothing && (f.colattrs[i] = attrs)
    end
    f
end
colattr(f::HelperFrame, nm) = f.colattrs[colindex(f, nm)]

"An R matrix: `data` plus optional dimnames."
struct HMatrix{T}
    data::Matrix{T}
    rownames::Union{Nothing,Vector{String}}
    colnames::Union{Nothing,Vector{String}}
end
HMatrix(data::AbstractMatrix; rownames=nothing, colnames=nothing) = HMatrix(data, rownames, colnames)
# a matrix of another type is stored as a Matrix: in Julia 1.10 `reshape` of a Vector{Union{Missing,Float64}}
# gives a Base.ReshapedArray, not a Matrix (from 1.11 on it gives a Matrix)
HMatrix(data::AbstractMatrix, rownames::Union{Nothing,Vector{String}}, colnames::Union{Nothing,Vector{String}}) =
    HMatrix(Matrix(data), rownames, colnames)

"""
    FmtChar(values, names, rownames, colnames, noquote, right=false)

Result of the `fmt*` functions (R: a `noquote` character vector, or matrix when `values` is a matrix). `right` is R's
`noquote(x, right = TRUE)` of `fmtx()`: the printed cells are right-aligned. Printing (`show` with `text/plain`) follows R's `print()`.
"""
struct FmtChar
    values::Array{String}
    names::Union{Nothing,Vector{String}}
    rownames::Union{Nothing,Vector{String}}
    colnames::Union{Nothing,Vector{String}}
    noquote::Bool
    right::Bool
end
FmtChar(values, names, rownames, colnames, noquote::Bool) = FmtChar(values, names, rownames, colnames, noquote, false)
FmtChar(v::Vector{String}, names=nothing; noquote=true, right=false) = FmtChar(v, names, nothing, nothing, noquote, right)
Base.length(x::FmtChar) = length(x.values)
Base.getindex(x::FmtChar, i...) = x.values[i...]
Base.iterate(x::FmtChar, s...) = iterate(x.values, s...)
Base.size(x::FmtChar) = size(x.values)
Base.eltype(::Type{FmtChar}) = String
Base.show(io::IO, x::FmtChar) = print(io, x.noquote ? "noquote " : "", x.values)

# R's print() of a character vector or matrix (print.default / print.noquote, options(width = 80)): `[1] a b`, quotes unless noquote,
# cells padded to a common width (left-aligned, right-aligned for `right`), index labels, line wrapping; a named vector is printed
# as name / value rows with right-aligned cells; a matrix as columns with `[i,]` / `[,j]` labels when there are no dimnames.
const _FMT_PRINT_WIDTH = 80
_fmt_quote(s::AbstractString) = "\"" * replace(s, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\t" => "\\t", "\r" => "\\r") * "\""
_fmt_pad(s::AbstractString, w::Integer, right::Bool) = (k = max(0, w - textwidth(s)); right ? " "^k * s : s * " "^k)

function _fmt_print_lines(x::FmtChar; width::Integer=_FMT_PRINT_WIDTH)
    cell(s) = x.noquote ? String(s) : _fmt_quote(s)
    vals = String[cell(v) for v in x.values]
    if ndims(x.values) == 2
        nr, nc = size(x.values)
        rl = x.rownames === nothing ? ["[$i,]" for i in 1:nr] : x.rownames
        cl = x.colnames === nothing ? ["[,$j]" for j in 1:nc] : x.colnames
        M = reshape(vals, nr, nc)
        # R: without row names the `[i,]` labels are right-aligned to width IndexWidth(nr + 1) + 3 (a 9-row matrix gets a leading space)
        rw = x.rownames === nothing ? ndigits(nr + 1) + 3 : maximum(textwidth, rl; init=0)
        w = [max(textwidth(cl[j]), maximum(textwidth, view(M, :, j); init=0)) for j in 1:nc]
        lines = String[]
        j0 = 1
        while j0 <= nc
            j1 = j0; tot = rw + w[j0] + 1; j1 += 1                       # R (printMatrix): at least one column, then while width + w + gap < width
            while j1 <= nc && tot + w[j1] + 1 < width
                tot += w[j1] + 1; j1 += 1
            end
            cols = j0:j1-1
            push!(lines, " "^rw * join((" " * _fmt_pad(cl[j], w[j], x.right) for j in cols)))
            for i in 1:nr
                push!(lines, _fmt_pad(rl[i], rw, x.rownames === nothing) * join((" " * _fmt_pad(M[i, j], w[j], x.right) for j in cols)))
            end
            j0 = j1
        end
        nr == 0 && nc == 0 && return ["<0 x 0 matrix>"]
        return lines
    end
    n = length(vals)
    if n == 0
        return [x.names === nothing ? "character(0)" : "named character(0)"]
    end
    if x.names !== nothing
        nm = String[string(s) for s in x.names]
        w = max(maximum(textwidth, vals), maximum(textwidth, nm))
        per = max(1, width ÷ (w + 1))
        lines = String[]
        for i in 1:per:n
            r = i:min(n, i + per - 1)
            push!(lines, join((_fmt_pad(nm[k], w, true) * " " for k in r)))
            push!(lines, join((_fmt_pad(vals[k], w, true) * " " for k in r)))
        end
        return lines
    end
    w = maximum(textwidth, vals)
    lab = textwidth("[$n]")
    per = max(1, (width - lab) ÷ (w + 1))
    return String[_fmt_pad("[$i]", lab, true) * join((" " * _fmt_pad(vals[k], w, x.right) for k in i:min(n, i + per - 1))) for i in 1:per:n]
end
Base.show(io::IO, ::MIME"text/plain", x::FmtChar) = print(io, join(_fmt_print_lines(x), "\n"))

"A language object (R: the call returned by `fmtt(call=TRUE)`), kept as its deparsed text."
struct RCall
    text::String
end
Base.show(io::IO, x::RCall) = print(io, x.text)

_fmt_stop(msg) = throw(ArgumentError(msg))

# ------------------------------------------------------------------------------------------------
# R numerics helpers

# R's round(x, digits) (R >= 4.0.0 algorithm, src/nmath/fround.c)
function _rround(x::Real, digits::Real)
    x = float(x)
    (isnan(x) || isnan(digits)) && return NaN
    isfinite(x) || return x
    dig = Int(floor(digits + 0.5))        # R: (int)floor(digits + 0.5)
    dig > 308 + 15 && return x
    dig < -308 && return 0.0
    x == 0 && return x
    dig == 0 && return round(x)
    sgn = x < 0 ? -1.0 : 1.0
    ax = abs(x)
    if dig > 0
        # already fewer digits than requested?
        (dig + (floor(log2(ax)) + 0.5) * 0.301029995663981195 > 15) && return x
        p10 = 10.0^dig
        x10 = p10 * ax; i10 = floor(x10)
        xd = i10 / p10; xu = ceil(x10) / p10
        du = xu - ax; dd = ax - xd
        return sgn * ((dd < du || (dd == du && iseven(Int(i10)))) ? xd : xu)
    else
        p10 = 10.0^(-dig)
        return sgn * round(ax / p10) * p10
    end
end

# as.character(<double>): up to 15 significant digits, fixed or scientific whichever is shorter
function _hrnum(x::Real)
    x = float(x)
    isnan(x) && return "NaN"
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    x == 0 && return "0"
    s = @sprintf("%.14e", abs(x))
    mant, ex = split(s, 'e')
    e = parse(Int, ex)
    digs = replace(replace(mant, "." => ""), r"0+$" => "")
    isempty(digs) && (digs = "0")
    d = length(digs)
    sign = x < 0 ? "-" : ""
    # fixed notation
    if e >= 0
        fixed = d <= e + 1 ? digs * "0"^(e + 1 - d) : digs[1:(e + 1)] * "." * digs[(e + 2):end]
    else
        fixed = "0." * "0"^(-e - 1) * digs
    end
    sci = (d == 1 ? digs : digs[1:1] * "." * digs[2:end]) * "e" * (e < 0 ? "-" : "+") * lpad(string(abs(e)), 2, '0')
    return sign * (length(fixed) <= length(sci) ? fixed : sci)
end

# R's formatC(x, format = "f", digits, flag, width) for a single number (NA: `missing`)
const _PFCACHE = Dict{String,Printf.Format}()
function _formatC_f(x, digits, flag::AbstractString="", width=nothing; drop0trailing::Bool=false, specw::Int=0)
    digits = digits < 0 ? 6 : Int(digits)
    w = width === nothing ? digits + 1 : (Int(width) == 0 ? digits : Int(width))
    local r::String
    if ismissing(x) || !isfinite(x)
        rq = ismissing(x) ? "NA" : isnan(x) ? "NaN" : x > 0 ? "Inf" : "-Inf"
        w = max(w, specw)            # format.default() pads a vector of special values to a common width
        if w < 0
            left = true; w = -w
        else
            left = occursin('-', flag)
        end
        r = left ? rpad(rq, w) : lpad(rq, w)
    else
        fl = flag
        d = digits
        key = string(fl, "|", w, "|", d)
        f = get!(() -> Printf.Format("%" * fl * string(w) * "." * string(d) * "f"), _PFCACHE, key)
        r = Printf.format(f, float(x))
    end
    drop0trailing && (r = _drop0(r))
    return r
end
function _drop0(r::String)
    occursin('.', r) || return r
    a, b = split(r, '.'; limit=2)
    b = replace(b, r"0+$" => "")
    return isempty(b) ? String(a) : string(a, ".", b)
end

_hisna(x) = ismissing(x) || (x isa AbstractFloat && isnan(x))
_vecof(x) = x isa AbstractArray ? x : [x]

# ------------------------------------------------------------------------------------------------
# fmtp

function _clamp01(p)
    return [(ismissing(v) || isnan(v)) ? v : (v < 0 ? 0.0 : v > 1 ? 1.0 : float(v)) for v in p]
end

"""
    fmtp(p; digits=4, pname="", equal=false, sep=false, add0=false, quote_=false, names=nothing)

Format p-values for printing. Values are rounded to `digits` decimal places; a value smaller than
`10^(-digits)` is shown as a bound such as `<.0001`. Missing values give `NA`. Values outside
[0, 1] are first clamped to that range. Returns a `FmtChar` (R: a `noquote` character vector).

# Arguments
- `p`: a p-value or a vector of p-values (a `NamedVec` keeps its names).
- `digits`: number of decimal places (at least 1).
- `pname`: text put in front of each value, for example `"p"`.
- `equal`: show `=` before values that are not below the bound.
- `sep`: put a space between `pname`, the `=`/`<` sign and the value.
- `add0`: show a leading 0 before the decimal point (below the bound only).
- `quote_`: keep quotes when printing (R: `quote`).
- `names`: names for the result; default is the names of `p`, if any.

# Example
```julia
p = [0.0002, 0.00008]
fmtp(p; digits=4, equal=true, sep=true)   # ["= 0.0002", "< .0001"]
```
"""
function fmtp(p; digits=4, pname="", equal=false, sep=false, add0=false, quote_=false, names=nothing)
    nm0 = p isa NamedVec ? p.names : nothing
    p isa NamedVec && (p = p.values)
    names === nothing && (names = nm0)
    pv = _clamp01(_vecof(p))
    d = maximum(_vecof(digits)); d = max(d, 1)
    d = Int(d)
    cutoff = "." * "0"^(d - 1) * "1"
    ncutoff = parse(Float64, cutoff)
    eq = equal ? "=" : ""
    if sep
        pname != "" && (pname = pname * " ")
        sp = " "
    else
        sp = ""
    end
    out = String[]
    for v in pv
        if _hisna(v)
            push!(out, string(pname, eq, sp, "NA"))
        elseif v >= ncutoff
            push!(out, string(pname, eq, sp, _formatC_f(v, d)))
        else
            push!(out, string(pname, "<", sp, add0 ? "0" : "", cutoff))
        end
    end
    return FmtChar(out, names; noquote=!quote_)
end
function fmtp(p::HMatrix; digits=4, kwargs...)
    # R: a matrix keeps its dimensions and dimnames
    r = fmtp(vec(p.data); digits=digits, kwargs...)
    return FmtChar(reshape(r.values, size(p.data)), nothing, p.rownames, p.colnames, r.noquote)
end
_names_of(x) = x isa NamedVec ? x.names : nothing

# ------------------------------------------------------------------------------------------------
# fmtp2

"""
    fmtp2(p; cutoff=[0.001, 0.06], pname="p", sep=true, add0=false, quote_=false, names=nothing)

Format p-values in a style close to APA guidelines. A value below the first cutoff is shown as
`p < .001`; a value between the cutoffs is shown exactly with the number of decimals of the first
cutoff (`p = .042`); a value above the second cutoff uses the decimals of the second cutoff
(`p = .53`). The default second cutoff of 0.06 makes values such as 0.052 show as above 0.05.
Returns a `FmtChar`.

# Arguments
- `p`: a p-value or a vector of p-values.
- `cutoff`: two positive cutoffs (sorted internally); the lower one must be greater than 0.
- `pname`: prefix for each value.
- `sep`: put a space after `pname` and around the `=`/`<` sign.
- `add0`: keep the leading 0 before the decimal point.
- `quote_`: keep quotes when printing (R: `quote`).
- `names`: names for the result.

# Example
```julia
fmtp2([0.0005, 0.0423, 0.0578, 0.5329])
# ["p < .001", "p = .042", "p = .058", "p = .53"]
```
"""
function fmtp2(p; cutoff=[0.001, 0.06], pname="p", sep=true, add0=false, quote_=false, names=nothing)
    nm0 = p isa NamedVec ? p.names : nothing
    p isa NamedVec && (p = p.values)
    names === nothing && (names = nm0)
    pv = _clamp01(_vecof(p))
    cutoff = collect(_vecof(cutoff))
    length(cutoff) == 1 && _fmt_stop("Argument 'cutoff' must be of length 2.")
    cutoff = sort(float.(cutoff))
    cutoff[1] == 0 && _fmt_stop("The lower 'cutoff' value must be > 0.")
    digits1 = length(_formatC_f(cutoff[1], 10; drop0trailing=true)) - 2
    digits2 = length(_formatC_f(cutoff[2], 10; drop0trailing=true)) - 2
    if sep
        pname != "" && (pname = pname * " ")
        sp = " "
    else
        sp = ""
    end
    out = String[]
    for x in pv
        if _hisna(x)
            push!(out, string(pname, "=", sp, "NA"))
        elseif x < cutoff[1]
            push!(out, string(pname, "<", sp, _formatC_f(cutoff[1], digits1)))
        elseif x < cutoff[2]
            push!(out, string(pname, "=", sp, _formatC_f(x, digits1)))
        else
            push!(out, string(pname, "=", sp, _formatC_f(x, digits2)))
        end
    end
    add0 || (out = String[replace(s, "0." => ".") for s in out])
    return FmtChar(out, names; noquote=!quote_)
end

# ------------------------------------------------------------------------------------------------
# fmtx

"""
    fmtx(x; digits=4, flag="", quote_=false, addwidth, drop0ifint, add0, thresh, postfix)

R `fmtx()`. `x` is a number, a vector, or a matrix.
"""
function fmtx(x; digits=4, flag="", quote_=false, names=nothing, kwargs...)
    nm0 = x isa NamedVec ? x.names : nothing
    x isa NamedVec && (x = x.values)
    names === nothing && (names = nm0)
    if x isa HMatrix
        nc = size(x.data, 2)
        dg = digits isa AbstractArray ? digits : fill(digits, nc)       # .expand1
        out = Matrix{String}(undef, size(x.data, 1), nc)
        for j in 1:nc
            j > length(dg) && _stopf("subscript out of bounds")
            out[:, j] = size(x.data, 1) == 0 ? String[] : fmtx(x.data[:, j]; digits=dg[j], flag=flag, kwargs...).values
        end
        return FmtChar(out, nothing, x.rownames, x.colnames, !quote_, !quote_)
    end
    # R: formatC() of character values returns them as they are
    (x isa AbstractString || (x isa AbstractVector && !isempty(x) && all(v -> v isa AbstractString, x))) &&
        (vals = String[String(v) for v in (x isa AbstractString ? [x] : x)]; return FmtChar(vals, names === nothing ? copy(vals) : names; noquote=!quote_, right=!quote_))   # (R names the result by the values)
    kw = Dict{Symbol,Any}(kwargs)
    width = haskey(kw, :addwidth) ? digits .+ kw[:addwidth] : nothing
    drop0ifint = get(kw, :drop0ifint, false)
    add0 = get(kw, :add0, true)
    postfix = get(kw, :postfix, "")
    xv = _vecof(x)
    dg = digits
    if haskey(kw, :thresh) && kw[:thresh] !== nothing
        length(xv) != 1 && _fmt_stop("Can only use 'thresh' when 'x' is a scalar.")
        (!_hisna(xv[1]) && abs(xv[1]) <= kw[:thresh]) && (dg = 0)
    end
    isempty(xv) && return RList(Any[], nothing)      # R: sapply() over a zero-length x returns list()
    out = String[]
    for v in xv
        if _hisna(v)
            push!(out, "NA" * postfix)
            continue
        end
        # R >= 4.2: formatC() does `if (digits < 0L)`, an error for a vector of digits
        (dg isa AbstractArray && length(dg) > 1) && _fmt_stop("the condition has length > 1")
        dgs = dg isa AbstractArray ? dg[1] : dg
        w = width === nothing ? nothing : (width isa AbstractArray ? width[1] : width)
        s = _formatC_f(v, dgs, flag, w; drop0trailing=(drop0ifint && dgs isa Int32))
        add0 || (s = replace(s, "0." => "."))
        push!(out, s * postfix)
    end
    return FmtChar(out, names; noquote=!quote_, right=!quote_)
end

# ------------------------------------------------------------------------------------------------
# fmtt

_dq(s) = "\"" * replace(replace(string(s), "\\" => "\\\\"), "\"" => "\\\"") * "\""

"""
    fmtt(val, tname; df, df1, df2, pval, digits=4, pname="p-val", format=1, sep=true, quote_=false, call=false, flag="")

Format a test statistic, its degrees of freedom and its p-value as one line of text, for example
`z = 2.45, p-val = 0.01`. Returns a one-element `FmtChar`, or an `RCall` when `call=true`.

# Arguments
- `val`: the test statistic (a single number).
- `tname`: name of the statistic, for example `"z"`, `"t"`, `"Q"` or `"F"`.
- `df`: degrees of freedom (optional).
- `df1`, `df2`: numerator and denominator degrees of freedom (optional, for an F test).
- `pval`: the p-value (required).
- `digits`: decimals; one number, or two numbers (test statistic, p-value).
- `pname`: label for the p-value.
- `format`: `1` puts the degrees of freedom in parentheses before the value; `2` puts them after it.
- `sep`: put spaces around the signs.
- `quote_`: keep quotes when printing (R: `quote`).
- `call`: return the result as a language object (for plot labels) instead of text.
- `flag`: a `formatC`-style modifier for the statistic, passed to `fmtx`.

# Example
```julia
fmtt(2.45, "z"; pval=0.01429, digits=2)                    # "z = 2.45, p-val = 0.01"
fmtt(3.45, "t"; df=23, pval=0.00218, digits=2, format=2)   # "t = 3.45, df = 23, p-val < .01"
```
"""
function fmtt(val, tname=nothing; df=nothing, df1=nothing, df2=nothing, pval=nothing, digits=4,
              pname="p-val", format=1, sep=true, quote_=false, call=false, flag="")
    _vecof(val) |> length != 1 && _fmt_stop("Argument 'val' must be a scalar.")
    (format == 1 || format == 2) || _fmt_stop("Argument 'format' can only be equal to 1 or 2.")
    pval === nothing && _fmt_stop("Must specify the 'pval' argument.")
    sepset = sep
    sp = sep ? " " : ""
    # digits: c(test=, pval=)
    local dtest, dpval
    if digits isa Real || (digits isa AbstractArray && length(digits) == 1)
        dtest = dpval = _vecof(digits)[1]
    elseif digits isa NamedVec && length(digits.values) == 2 || (digits isa AbstractArray && length(digits) == 2)
        v = digits isa NamedVec ? digits.values : digits
        dtest, dpval = v[1], v[2]          # names are overwritten with c("test", "pval") in order
    elseif digits isa NamedVec && all(nm -> nm in digits.names, ("test", "pval"))
        dtest = digits.values[findfirst(==("test"), digits.names)]
        dpval = digits.values[findfirst(==("pval"), digits.names)]
    else
        _fmt_stop("Argument 'digits' must have a 'test' and a 'pval' element.")
    end
    tname === nothing && _fmt_stop("argument \"tname\" is missing, with no default")
    fval = fmtx(val; digits=dtest, flag=flag)
    fp = fmtp(pval; digits=dpval, equal=true, sep=sepset)
    vs = fval.values[1]; ps = fp.values[1]
    # parts of paste(..., sep = ""), as (text, deparse) pairs
    parts = Tuple{String,String}[]
    lit(s) = push!(parts, (s, _dq(s)))
    num(x) = push!(parts, (_hrnum(x), _hrnum(x)))
    valp() = push!(parts, (vs, "structure(" * _dq(vs) * ", class = c(right = \"noquote\"))"))
    pvp() = push!(parts, (ps, "structure(" * _dq(ps) * ", class = \"noquote\")"))
    hasdf = df !== nothing
    hasdf12 = df1 !== nothing && df2 !== nothing
    if format == 1
        if !hasdf
            if hasdf12
                lit(tname); lit("(df1"); lit(sp); lit("="); lit(sp); num(df1); lit(","); lit(sp); lit("df2"); lit(sp)
                lit("="); lit(sp); num(_rround(df2, 2)); lit(")"); lit(sp); lit("="); lit(sp); valp(); lit(", ")
                lit(pname); lit(sp); pvp()
            else
                lit(tname); lit(sp); lit("="); lit(sp); valp(); lit(", "); lit(pname); lit(sp); pvp()
            end
        else
            lit(tname); lit("(df"); lit(sp); lit("="); lit(sp); num(df); lit(")"); lit(sp); lit("="); lit(sp); valp()
            lit(", "); lit(pname); lit(sp); pvp()
        end
    else
        if !hasdf
            if hasdf12
                lit(tname); lit(sp); lit("="); lit(sp); valp(); lit(", df1"); lit(sp); lit("="); lit(sp); num(df1)
                lit(", df2"); lit(sp); lit("="); lit(sp); num(_rround(df2, 2)); lit(", "); lit(pname); lit(sp); pvp()
            else
                lit(tname); lit(sp); lit("="); lit(sp); valp(); lit(", "); lit(pname); lit(sp); pvp()
            end
        else
            lit(tname); lit(sp); lit("="); lit(sp); valp(); lit(", df"); lit(sp); lit("="); lit(sp); num(df)
            lit(", "); lit(pname); lit(sp); pvp()
        end
    end
    if call
        return RCall("paste(" * join((p[2] for p in parts), ", ") * ")")
    end
    return FmtChar([join((p[1] for p in parts))]; noquote=!quote_)
end

# ------------------------------------------------------------------------------------------------
# column access helper shared with conv.jl (R: .getx)

_stopf(msg) = throw(ArgumentError(msg))

_isnumeric_val(x) = x === nothing || all(_hisna, x isa AbstractArray ? x : [x]) ||
                    (x isa AbstractArray ? all(v -> ismissing(v) || v isa Real && !(v isa Bool), x) : x isa Real && !(x isa Bool))

"""
    _hgetx(name, val, data; checknumeric=false, checknull=true, default=nothing)

R's `.getx()`: `val` is a value, `nothing` (argument not specified), or a `Symbol` naming a variable
in `data`. A `Symbol` that cannot be resolved is an error with R's message.
"""
function _hgetx(name::AbstractString, val, data; checknumeric::Bool=false, checknull::Bool=true, default=nothing)
    out = val
    if val isa Symbol
        nm = String(val)
        if data isa HelperFrame && hasname(data, nm)
            out = getcol(data, nm)
        else
            _stopf("Cannot find the object/variable ('$nm') specified for the '$name' argument.")
        end
    end
    if out === nothing && val === nothing && default !== nothing
        out = default
    end
    if checknumeric && out !== nothing && !(out isa AbstractVector{<:Union{Missing,AbstractString}} && false) &&
       !_isnumeric_val(out)
        _stopf("The object/variable specified for the '$name' argument is not numeric.")
    end
    return out
end

# ------------------------------------------------------------------------------------------------
# replmiss

_to_frame(data::HelperFrame) = data
function _to_frame(data::HMatrix)
    nc = size(data.data, 2)
    cn = data.colnames === nothing ? [string(j) for j in 1:nc] : data.colnames
    HelperFrame(cn, [Vector(data.data[:, j]) for j in 1:nc]; rownames=data.rownames)
end
function _to_frame(data::AbstractDict)
    HelperFrame(collect(String.(keys(data))), [data[k] for k in keys(data)])
end
# a NamedTuple, a DataFrame or another Tables.jl table, an escalc() result: its columns (as rma() reads 'data'); the
# functions that append columns return a HelperFrame
function _to_frame(data)
    nt = _fit_data(data)
    f = HelperFrame(String[String(k) for k in keys(nt)], Any[v isa HFactor ? copy(v) : collect(v) for v in values(nt)])
    # R: the 'yi' column of an escalc() result carries measure, slab and ni, which the conv.*() functions keep and use
    for (i, nm) in enumerate(f.names)
        a = _fit_yattr(data, nt, nm)
        a === nothing || (f.colattrs[i] = Dict{String,Any}(k => deepcopy(v) for (k, v) in a))
    end
    if data isa Union{Escalc,EsFrame,EscalcMethods.EscalcFrame}
        for (k, v) in es_frame(data).attrs
            k in ("yi.names", "vi.names") && (f.attrs[k] = copy(v))
        end
        haskey(f.attrs, "yi.names") && (f.cls = ["escalc", "data.frame"])
    end
    return f
end

"""
    replmiss(x, y; data=nothing)

R `replmiss(x, y, data)`: replace the NAs in `x` by the corresponding values of `y` (`y` may be a
scalar). `x`, `y` may be vectors, lists (`Vector{Any}`), factors (`HFactor`), matrices or
`HelperFrame`s; with `data`, a `Symbol` argument names a column of `data`.
"""
function replmiss(x, y=nothing; data=nothing)
    if data !== nothing && !(data isa HelperFrame)
        data = _to_frame(data)
    end
    x = _hgetx("x", x, data; checknull=false)
    y = _hgetx("y", y, data; checknull=false)
    ylen(v) = v === nothing ? 0 : (v isa HelperFrame ? hncol(v) : v isa HMatrix ? length(v.data) : (v isa AbstractArray || v isa HFactor ? length(v) : 1))
    xnames = x isa NamedVec ? x.names : nothing
    x isa NamedVec && (x = x.values)
    y isa NamedVec && (y = y.values)
    ylen(y) == 0 && return xnames === nothing ? x : NamedVec(xnames, x)
    if x === nothing || (x isa AbstractArray && length(x) == 0)
        x = Union{Missing,Float64}[missing for _ in 1:ylen(y)]
    end
    r = _hreplmiss(x, y)
    return xnames === nothing ? r : NamedVec(xnames, r)
end

function _hreplmiss(x::HMatrix, y)
    r = _hreplmiss(vec(x.data), y isa HMatrix ? vec(y.data) : y)
    HMatrix(reshape(r, size(x.data)), x.rownames, x.colnames)
end
# R's type of a vector for `x[i] <- value` coercion: 0 logical, 1 integer, 2 double, 3 character (or factor), 4 list
function _rclass(v)
    v isa HFactor && return 3
    et = v isa AbstractArray ? eltype(v) : typeof(v)
    et === Any && return 4
    et <: Union{Missing,Bool} && return 0
    et <: Union{Missing,AbstractString} && return 3
    et <: Union{Missing,Integer} && return 1
    et <: Union{Missing,Real} && return 2
    return 4
end

# R: replmiss() on data frames is `x[is.na(x)] <- y[is.na(x)]`; the values come from as.matrix(y), a character matrix as soon as
# y has a non-numeric column, and every column of x that has a missing value then becomes character (numbers as as.character()
# gives them in x, as format() gives them in y; format()'s common-width padding is applied)
function _hreplmiss(x::HelperFrame, y::HelperFrame)
    out = copy(x)
    ychar = any(c -> _rclass(c) == 3, y.cols)
    for j in 1:hncol(x)
        if ychar
            xc = x.cols[j]
            isn = [_hisna(v) for v in xc]
            any(isn) || continue
            yc = y.cols[j]
            ys = yc isa HFactor ? [ismissing(v) ? missing : string(v) for v in yc] :
                 _rclass(yc) == 3 ? collect(yc) : _hy_format(yc)
            out.cols[j] = Union{Missing,String}[isn[i] ? (ismissing(ys[i]) ? missing : String(ys[i])) :
                                                (ismissing(xc[i]) ? missing : string(xc[i] isa AbstractString ? xc[i] : _hy_str(xc[i]))) for i in eachindex(xc)]
        else
            out.cols[j] = _hreplmiss(x.cols[j], y.cols[j])
        end
    end
    out
end
_hy_str(v) = v isa Bool ? (v ? "TRUE" : "FALSE") : v isa Integer ? string(v) : v isa Real ? (isinteger(v) && abs(v) < 1e15 ? string(Int(round(v))) : string(v)) : string(v)
# format() of a numeric column: every element padded on the left to the common width
function _hy_format(v)
    s = [ismissing(z) || (z isa AbstractFloat && isnan(z)) ? missing : _hy_str(z) for z in v]
    w = maximum((length(z) for z in s if !ismissing(z)); init=0)
    [ismissing(z) ? missing : lpad(z, w) for z in s]
end

function _hreplmiss(x::HFactor, y)
    codes = copy(x.codes)
    warned = false
    for i in eachindex(codes)
        if ismissing(codes[i])
            v = y isa HFactor ? y[mod1(i, length(y))] : (y isa AbstractArray ? y[mod1(i, length(y))] : y)
            if !ismissing(v)
                k = findfirst(==(string(v)), x.levels)
                if k === nothing
                    warned = true
                else
                    codes[i] = k
                end
            end
        end
    end
    warned && @warn "invalid factor level, NA generated"
    HFactor(x.levels, codes)
end
function _hreplmiss(x::AbstractArray, y)
    yv = y isa HFactor ? Any[y[i] for i in 1:length(y)] : y isa AbstractArray ? y : [y]
    length(yv) == 1 && length(x) != 1 && (yv = fill(yv[1], length(x)))
    length(x) != length(yv) && _stopf("Length of 'x' and 'y' are not the same.")
    res = Any[x[i] for i in eachindex(x)]
    for i in eachindex(res)
        _hisna(res[i]) && (res[i] = yv[i])
    end
    x isa Vector{Any} && return res
    # R: x[is.na(x)] <- y[is.na(x)] gives the higher of the two types, also when nothing is replaced
    cx = _rclass(x); cy = y isa HFactor ? 3 : _rclass(y)
    cls = max(cx, cy)
    cls == 4 && return res
    vals = [v for v in res if !ismissing(v)]
    if cls == 3
        return Union{Missing,String}[ismissing(v) ? missing : (v isa AbstractString ? String(v) : _hy_str(v)) for v in res]
    elseif cls == 2
        return Union{Missing,Float64}[ismissing(v) ? missing : Float64(v) for v in res]
    elseif cls == 1
        return Union{Missing,Int}[ismissing(v) ? missing : Int(v) for v in res]
    end
    isempty(vals) && return Union{Missing,Float64}[missing for _ in res]
    all(v -> v isa Bool, vals) && return Union{Missing,Bool}[v for v in res]
    res
end
_hreplmiss(x, y) = _hreplmiss([x], y)

# ------------------------------------------------------------------------------------------------
# dfround

"""
    dfround(x; digits=0, drop0=true)

R `dfround(x, digits, drop0)`: round the numeric columns of a data frame (or matrix) to `digits`
(scalar or one per column); with `drop0=false` the column is formatted with `formatC(format="f")`
(character, trailing zeros kept).
"""
function dfround(x; digits=0, drop0=true)
    x isa HMatrix && (x = _to_frame(x))
    x isa HelperFrame || _stopf("Argument 'x' must be an object of class \"data.frame\".")
    x = copy(x)
    p = hncol(x)
    dg = digits isa AbstractArray ? digits : (_rlen(digits) == 1 ? fill(digits, p) : digits)
    d0 = drop0 isa AbstractArray ? drop0 : (_rlen(drop0) == 1 ? fill(drop0, p) : drop0)
    p != length(dg) && _stopf("Number of columns in 'x' ($p) does not match the length of 'digits' ($(length(dg))).")
    p != length(d0) && _stopf("Number of columns in 'x' ($p) does not match the length of 'drop0' ($(length(d0))).")
    all(v -> v isa Real && !(v isa Bool) || ismissing(v), dg) || _stopf("Argument 'digits' must be a numeric vector.")
    all(v -> v isa Bool || ismissing(v), d0) || _stopf("Argument 'drop0' must be a logical vector.")
    for i in 1:p
        col = x.cols[i]
        (col isa AbstractVector{<:Union{Missing,Real}} && !(col isa AbstractVector{<:Union{Missing,Bool}})) || continue
        if d0[i]
            x.cols[i] = Union{Missing,Float64}[ismissing(v) ? missing : (ismissing(dg[i]) ? missing : _rround(v, dg[i])) for v in col]
        else
            spc = [ismissing(v) ? "NA" : isnan(v) ? "NaN" : v > 0 ? "Inf" : "-Inf" for v in col if ismissing(v) || !isfinite(v)]
            specw = isempty(spc) ? 0 : maximum(length, spc)
            x.cols[i] = String[_formatC_f(v, ismissing(dg[i]) ? 6 : dg[i], ""; specw=specw) for v in col]
        end
    end
    return x
end
_rlen(x) = x isa AbstractArray ? length(x) : 1
