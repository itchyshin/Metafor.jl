# SPDX-License-Identifier: GPL-2.0-only
# Translated from metafor R/escalc.r, R/cmicalc.r, R/replmiss.r and R/misc.func.hidden{,.escalc}.r (5.3-4),
# Copyright (C) Wolfgang Viechtbauer.
#
# NA handling: inputs may contain `missing`; internally NA is carried as NaN
# (R's is.na() treats NA and NaN alike) and `Inf`/`NaN` results are recoded to
# `missing` at the end, as escalc() does.
#
# The escalc core extends the pilot to all 90 measure codes, all vtype codes and every
# argument of R's escalc(); see PROVENANCE-escalc.md.

using Distributions: cquantile, TDist, FDist, Beta, Poisson, logpdf

"""
    EsFactor(levels, vals)
    EsFactor(x::AbstractVector)

An R factor: a vector of labels (`missing` = NA) together with its `levels`.
`getindex` with a vector index returns an `EsFactor` with the same levels (as `[.factor` does).
"""
struct EsFactor <: AbstractVector{Union{Missing,String}}
    levels::Vector{String}
    vals::Vector{Union{Missing,String}}
    ordered::Bool
end
EsFactor(levels, vals) = EsFactor(levels, vals, false)
# R's sort() of character values in a UTF-8 locale (Reshape._collate_cmp): the order of factor levels
_rcoll_lt(a, b) = Reshape._collate_lt(a, b)
EsFactor(x::AbstractVector) =
    EsFactor(sort!(unique!(String[String(v) for v in x if !ismissing(v)]); lt=_rcoll_lt),
            Union{Missing,String}[ismissing(v) ? missing : String(v) for v in x])
Base.size(f::EsFactor) = size(f.vals)
Base.getindex(f::EsFactor, i::Integer) = f.vals[i]
Base.getindex(f::EsFactor, I::AbstractVector) = EsFactor(f.levels, f.vals[_factor_pos(I, length(f.vals))], f.ordered)
Base.setindex!(f::EsFactor, v, i::Integer) = (f.vals[i] = v)
# a copy keeps the levels (the default copy of an AbstractVector would give a plain vector of labels)
Base.copy(f::EsFactor) = EsFactor(copy(f.levels), copy(f.vals), f.ordered)

"""
    EsCol(name, v, attrs)

One column of an [`EsFrame`](@ref): its name, its values (a vector; `missing` = NA) and the R
attributes of the column (ordered pairs, e.g. `"ni" => ...`, `"slab" => ...`, `"measure" => "RR"`).
"""
struct EsCol
    name::String
    v::AbstractVector
    attrs::Vector{Pair{String,Any}}
end
EsCol(name::AbstractString, v::AbstractVector) = EsCol(String(name), v, Pair{String,Any}[])

"""
    EsFrame(cols; rownames=nothing, rn_int=true, attrs=[])

A minimal R `data.frame`: ordered columns ([`EsCol`](@ref)), row names (`rn_int = true` when the
row names are integers, i.e. R's automatic ones are `1:n` with `rn_int = true`) and the data frame
attributes (`"digits"`, `"yi.names"`, `"vi.names"`, ...). Accepted as the `data` argument of
[`escalc`](@ref); it is also what `escalc` stores in `Escalc.frame`.
"""
struct EsFrame
    cols::Vector{EsCol}
    rownames::Vector{String}
    rn_int::Bool
    attrs::Vector{Pair{String,Any}}
    rn_explicit::Bool      # integer row names stored as they are (R: after `[` on rows), so not R's automatic ones even if they are 1:n
end
EsFrame(cols, rownames, rn_int::Bool, attrs) = EsFrame(cols, rownames, rn_int, attrs, false)
function EsFrame(cols::Vector{EsCol}; rownames=nothing, rn_int=true, attrs=Pair{String,Any}[])
    n = isempty(cols) ? (rownames === nothing ? 0 : length(rownames)) : length(cols[1].v)
    rn = rownames === nothing ? string.(1:n) : String.(rownames)
    EsFrame(cols, rn, rn_int, Pair{String,Any}[Pair{String,Any}(k, v) for (k, v) in attrs])
end
Base.size(f::EsFrame) = (isempty(f.cols) ? length(f.rownames) : length(f.cols[1].v), length(f.cols))
Base.names(f::EsFrame) = [c.name for c in f.cols]
"""`true` when the row names are R's automatic ones (`.row_names_info(x) < 0`)."""
es_rownames_auto(f::EsFrame) = f.rn_int && !f.rn_explicit && f.rownames == string.(1:length(f.rownames))
function Base.getindex(f::EsFrame, name::AbstractString)
    for c in f.cols
        c.name == name && return c.v
    end
    throw(KeyError(name))
end
Base.haskey(f::EsFrame, name::AbstractString) = any(c.name == name for c in f.cols)
_es_eattr(a::Vector{Pair{String,Any}}, k) = (i = findfirst(p -> p.first == k, a); i === nothing ? nothing : a[i].second)
function _es_eattr!(a::Vector{Pair{String,Any}}, k, v)
    i = findfirst(p -> p.first == k, a)
    if v === nothing
        i === nothing || deleteat!(a, i)
    elseif i === nothing
        push!(a, Pair{String,Any}(k, v))
    else
        a[i] = Pair{String,Any}(k, v)
    end
    a
end
"""`eattr(f, name)`: the data frame attribute `name` (or `nothing`)."""
eattr(f::EsFrame, name::AbstractString) = _es_eattr(f.attrs, name)
"""`eattr(col, name)`: the attribute `name` of an `EsCol` (or `nothing`)."""
eattr(c::EsCol, name::AbstractString) = _es_eattr(c.attrs, name)

"""
    Escalc

Result of [`escalc`](@ref): the input columns, plus `yi` and `vi`
(`missing` where R returns `NA`). `frame` holds the complete R data frame (all columns with
their attributes, row names, `digits`, `yi.names`, `vi.names`, ...) as an [`EsFrame`](@ref).
`data` are the original data columns carried along for printing.
"""
mutable struct Escalc
    measure::String
    columns::NamedTuple
    yi::Vector{Union{Missing,Float64}}
    vi::Vector{Union{Missing,Float64}}
    data::Union{Nothing,NamedTuple}      # optional data columns carried along for printing (R: the `data` argument)
    frame::Union{Nothing,EsFrame}        # full R data frame
end
Escalc(measure, columns, yi, vi) = Escalc(measure, columns, yi, vi, nothing, nothing)
Escalc(measure, columns, yi, vi, data) = Escalc(measure, columns, yi, vi, data, nothing)

Base.length(x::Escalc) = length(getfield(x, :yi))
function Base.getindex(x::Escalc, name::AbstractString)
    x.frame === nothing && throw(KeyError(name))
    v = x.frame[name]
    v isa Vector ? EscalcMethods.ECol(v, Dict{String,Any}()) : v     # a change of length does not reach `x`
end
Base.getindex(x::Escalc, name::Symbol) = x[String(name)]
Base.names(x::Escalc) = x.frame === nothing ? String[] : names(x.frame)
eattr(x::Escalc, name::AbstractString) = x.frame === nothing ? nothing : eattr(x.frame, name)


# ---------------------------------------------------------------- helpers (pilot)
# ---------------------------------------------------------------- helpers

_fail(msg) = throw(ArgumentError(msg))
_chk(cond, msg) = cond && _fail(msg)

# R-style numerics that return NaN instead of throwing
# (a NaN argument is returned as it is, so that R's NA payload survives: see `_ES_NA`)
_log(x) = isnan(x) ? x : x < 0 ? NaN : log(x)
# R: log() of a vector with negative values returns NaN there and warns "NaNs produced" once per call
function _logw(v)
    any(x -> !isnan(x) && x < 0, v) && @warn "NaNs produced"
    return _log.(v)
end
function _sqrtw(v)    # R: sqrt() of a vector with negative values warns "NaNs produced" once per call
    any(x -> !isnan(x) && x < 0, v) && @warn "NaNs produced"
    return _sqrt.(v)
end
function _asinw(v)    # R: asin() of a vector with values outside [-1, 1] warns "NaNs produced" once per call
    any(x -> !isnan(x) && (x < -1 || x > 1), v) && @warn "NaNs produced"
    return _asin.(v)
end
function _qnormw(v)   # R: qnorm() of a vector with values outside [0, 1] warns "NaNs produced" once per call
    any(x -> !isnan(x) && (x < 0 || x > 1), v) && @warn "NaNs produced"
    return _qnorm.(v)
end
_sqrt(x) = isnan(x) ? x : x < 0 ? NaN : sqrt(x)
_sqrt1w(x) = (!isnan(x) && x < 0 && @warn("NaNs produced"); _sqrt(x))   # scalar sqrt() inside an R element loop: one warning per negative call
_asin(x) = isnan(x) ? x : (x < -1 || x > 1) ? NaN : asin(x)
_qnorm(p) = isnan(p) ? p : (p < 0 || p > 1) ? NaN : quantile(Normal(), p)
_dnorm(z) = pdf(Normal(), z)

_tovec(::Nothing) = nothing
_tovec(x::AbstractVector) = Float64[ismissing(v) ? NaN : float(v) for v in x]
_tovec(x::Real) = Float64[x]

_any(f, xs...) = any(f(v) for v in Iterators.flatten(x for x in xs if x !== nothing))

# .equal.length() / .all.specified()
_equal_length(xs...) = (ks = [length(x) for x in xs if x !== nothing && length(x) > 0]; isempty(ks) || all(==(ks[1]), ks))
_all_specified(xs...) = all(x !== nothing && length(x) > 0 for x in xs)

# replmiss(x, y): replace NA in x by y (x may be absent)
_replmiss(x::Nothing, y) = y
_replmiss(x, y) = [isnan(x[i]) ? y[i] : x[i] for i in eachindex(x)]

# .wmean(x, w, na.rm=TRUE)
function _wmean(x, w)
    keep = [!(isnan(x[i]) || isnan(w[i])) for i in eachindex(x)]
    sum(x[keep] .* w[keep]) / sum(w[keep])
end


# vtype given as a String or a vector of Strings
_vtypes(v::AbstractString) = [String(v)]
_vtypes(v::AbstractVector) = String.(v)

# cmicalc(): small-sample bias correction for SMDs
function _cmicalc(mi, correct)
    if correct isa Bool || ismissing(correct)   # R: is.logical(method); ifelse(isTRUE(method), "exact", "none")
        method = correct === true ? "exact" : "none"
    else
        cs = correct isa AbstractString ? String(correct) : ""
        opts = ["exact", "approx"]
        hit = findall(o -> startswith(o, cs), opts)
        any(==(cs), opts) && (hit = [findfirst(==(cs), opts)])
        (isempty(cs) || length(hit) != 1) && _fail("Correction method must be either 'exact' or 'approx'.")
        method = opts[hit[1]]
    end
    map(mi) do m
        method == "none" && return 1.0
        m <= 1 && return _ES_NA   # NaN <= 1 is false, so NaN propagates below
        method == "exact" ? exp(loggamma(m / 2) - log(sqrt(m / 2)) - loggamma((m - 1) / 2)) : 1 - 3 / (4m - 1)
    end
end

# .Fcalc(): Gaussian hypergeometric 2F1(a, b; g; x) (NA unless g > a + b). R calls gsl::hyperg_2F1(), whose value is too
# large for x above about 0.995 when g - a - b is a whole number (it then exceeds the value at x = 1), and which returns
# the value at x = 1 whenever 1 - x < 1000 * eps (2.2e-13). In escalc("UCOR"), x = 1 - ri^2, so that is abs(ri) < 4.71e-7;
# R's yi is then too large by up to 3.0e-7 (relative) at ni = 5, and by less than 1e-10 for ni of 6 and more.
#   x <= 0.9, or g > 30 (the series then needs a few hundred terms at most, for every x), or a <= 0 or b <= 0:
#     the Gauss series in x.
#   0.9 < x < 1 and g <= 30: the two connection formulas to w = 1 - x (Abramowitz and Stegun 15.3.6 for g - a - b not a
#     whole number, 15.3.11 for a whole number), whose series converge like w^n.
#   x = 1 and g <= 30: Gauss's closed form.
# `w` is 1 - x; a caller that knows it more exactly than the rounded difference passes it (escalc() passes ri^2, which
# matters for abs(ri) below about 1e-5: 1 - ri^2 keeps few digits of ri^2).
# Agreement with a 256-bit evaluation, with an adaptive quadrature of Euler's integral and with mpmath (50 digits):
# 1e-13 or better for a whole g - a - b and for one that is 1e-3 or more away from a whole number
# (test/port/runtests_jlfix4.jl, runtests_jlfix6.jl, runtests_jlfix7.jl).
# Limit: for 0.9 < x < 1, g <= 30 and g - a - b within 1e-3 of a whole number without being one (a sample size that is
# not a whole number), 15.3.6 cancels, and the Gauss series is used with a cap of 2e7 terms. Measured there: 7.1e-12
# for F(1/2, 1/2; (ni-2)/2; x) and 1.1e-11 for F(1, 1; ni/2; x), the second factor (ni = 8.0004); stated bound 2e-11.
# The series is short of that only if 1 - x is below about 1e-6 and g - a - b is below 1.5; the error is then at most
# 2e-8 (relative).
function _Fcalc(a, b, g, x, w=1 - x)
    (isnan(g) || isnan(x) || !(g > a + b)) && return _ES_NA
    if x > 0.9 && x <= 1 && a > 0 && b > 0 && g <= 30
        m = g - a - b
        f1 = _es_gamma(g) * _es_gamma(m) / (_es_gamma(g - a) * _es_gamma(g - b))    # value at x = 1 (g <= 30: no overflow)
        w == 0 && return f1
        isinteger(m) && return _Fcalc_near1_int(a, b, g, Int(m), w, f1)
        abs(m - round(m)) >= 1e-3 && return _Fcalc_near1(a, b, g, m, w, f1)
    end
    return _Fcalc_series(a, b, g, x, 20_000_000)
end

import Distributions.SpecialFunctions: gamma as _es_gamma

# R hands gsl::hyperg_2F1() the argument x only, so a 1 - r^2 that rounds to exactly 1 is evaluated at x = 1 there (the
# sqrt(w) term, about 1e-10 for r = 1e-10, is lost); _Fcalc() itself keeps w (runtests_jlfix6.jl), escalc() follows R
_Fcalc_r(a, b, g, x, w) = _Fcalc(a, b, g, x, x == 1 ? 0.0 : w)

# Gauss series of 2F1(a, b; g; x)
function _Fcalc_series(a, b, g, x, nmax)
    term = 1.0
    s = 1.0
    for n in 0:nmax
        term *= (a + n) * (b + n) / ((g + n) * (n + 1)) * x
        s += term
        abs(term) <= 1e-18 * abs(s) && break
    end
    return s
end

# A&S 15.3.6, m = g - a - b > 0 not a whole number, w = 1 - x < 0.1, f1 = the value at x = 1:
# F = f1 F(a, b; 1 - m; w) + w^m Gamma(g) Gamma(-m) / (Gamma(a) Gamma(b)) F(g - a, g - b; m + 1; w)
function _Fcalc_near1(a, b, g, m, w, f1)
    c2 = w^m * _es_gamma(g) * _es_gamma(-m) / (_es_gamma(a) * _es_gamma(b))
    return f1 * _Fcalc_series(a, b, 1 - m, w, 10_000) + c2 * _Fcalc_series(g - a, g - b, m + 1, w, 10_000)
end

# A&S 15.3.11, m = g - a - b a whole number >= 1, w = 1 - x < 0.1:
# F = f1 sum_{k<m} (a)_k (b)_k (m-k-1)! / ((m-1)! k!) (-w)^k
#     - (-w)^m Gamma(g) / (Gamma(a) Gamma(b)) sum_k (a+m)_k (b+m)_k / (k! (k+m)!) w^k
#       (log(w) - psi(k+1) - psi(k+m+1) + psi(a+k+m) + psi(b+k+m))
function _Fcalc_near1_int(a, b, g, m::Int, w, f1)
    t = f1
    s = f1
    for k in 0:(m - 2)
        t *= -(a + k) * (b + k) / ((k + 1) * (m - k - 1)) * w
        s += t
        abs(t) <= 1e-18 * abs(s) && break
    end
    u = (iseven(m) ? -1.0 : 1.0) * w^m * _es_gamma(g) / (_es_gamma(a) * _es_gamma(b) * _es_gamma(m + 1.0))
    h = log(w) - digamma(1.0) - digamma(m + 1.0) + digamma(a + m) + digamma(b + m)
    s2 = 0.0
    for k in 0:10_000
        d = u * h
        s2 += d
        (abs(d) <= 1e-18 * abs(s + s2) && abs(u) <= 1e-18 * abs(s + s2)) && break
        h += -1 / (k + 1) - 1 / (k + m + 1) + 1 / (a + k + m) + 1 / (b + k + m)
        u *= (a + m + k) * (b + m + k) / ((k + 1) * (k + m + 1)) * w
    end
    return s + s2
end


# ------------------------------------------------ helpers (R internals used by escalc)

_esna(x) = ismissing(x) || (x isa AbstractFloat && isnan(x))

# R's NA_real_ is a NaN with payload 1954; it propagates through arithmetic, which lets escalc() tell NA from NaN
# (it recodes the pair (yi, vi) to NA only when one of them is a true NaN, `is.nan()`)
const _ES_NA = reinterpret(Float64, 0x7FF00000000007A2)
_es_isnapay(x::Float64) = isnan(x) && (reinterpret(UInt64, x) & 0xFFFFFFFF) == 1954
_es_isnan_r(x::Float64) = isnan(x) && !_es_isnapay(x)

# any(f(x) & !is.na(...)): R's `any(cond, na.rm=TRUE)` where the comparison is NaN-safe by construction
_es_neq(a, b) = !(isnan(a) || isnan(b)) && a != b

# `.getx(..., checknumeric=TRUE)`: numeric when the first element is NA or a (non-logical) number
function _es_isnumeric(x::AbstractVector)
    isempty(x) && return true
    v = x[1]
    (ismissing(v) || (v isa AbstractFloat && isnan(v))) && return true
    return v isa Real && !(v isa Bool)
end

struct _ES_Formula end   # marker for an R formula (the deprecated formula interface)

# numeric value of an argument -> Vector{Float64} (NA = NaN), or nothing
function _es_num(name, x)
    x === nothing && return nothing
    x isa _ES_Formula && _fail("The 'formula interface' to escalc() has been deprecated.")
    v = x isa AbstractVector ? x : (x isa Number ? [x] : [x])
    _es_isnumeric(v) || _fail("The object/variable specified for the '$name' argument is not numeric.")
    return Float64[ismissing(e) ? _ES_NA : float(e) for e in v]
end

# look up a Symbol in the data frame (R's NSE evaluation in `data`); other values are used as they are
function _es_resolve(name, x, data::Union{Nothing,EsFrame})
    if x isa Symbol
        (data !== nothing && haskey(data, String(x))) ||
            _fail("Cannot find the object/variable ('$(x)') specified for the '$name' argument.")
        return data[String(x)]
    end
    return x
end

# .chksubset(): turn a logical / numeric subset specification into a logical vector of length k
function _es_chksubset(x, k, argname; stoponk0=true)
    x === nothing && return nothing
    xv = x isa AbstractVector ? collect(x) : [x]
    isempty(xv) && _fail("Argument '$argname' is of length 0.")
    any(v -> v isa AbstractString, xv) && _fail("Argument '$argname' is not a logical or numeric vector.")
    local out::Vector{Bool}
    if all(v -> ismissing(v) || v isa Bool, xv) && any(v -> v isa Bool, xv) || all(ismissing, xv)
        length(xv) != k && _fail("Length of the '$argname' argument ($(length(xv))) is not of length k = $k.")
        out = Bool[ismissing(v) ? false : v for v in xv]
    else
        iv = Int[round(Int, Float64(v)) for v in xv if !_esna(v)]   # R's round() is half-even, as is Julia's
        filter!(!=(0), iv)
        (any(>(0), iv) && any(<(0), iv)) && _fail("Cannot mix positive and negative values in '$argname' argument.")
        if all(>(0), iv)
            any(>(k), iv) && _fail("Argument '$argname' includes values larger than k = $k.")
            out = [i in iv for i in 1:k]
        else
            any(<(-k), iv) && _fail("Argument '$argname' includes values larger than k = $k.")
            out = [!(i in abs.(iv)) for i in 1:k]
        end
    end
    stoponk0 && !any(out) && _fail("Stopped because k = 0 after subsetting.")
    return out
end

# .make.unique()
function _es_make_unique(x::Vector{String})
    x = copy(x)
    for u in unique(x)
        idx = findall(==(u), x)
        length(idx) == 1 && continue
        for (j, i) in enumerate(idx)
            x[i] = string(x[i], ".", j)
        end
    end
    return x
end

# make.names(x, unique=TRUE)
const _ES_RESERVED = Set(["if","else","repeat","while","function","for","next","break","TRUE","FALSE","NULL","Inf","NaN",
                         "NA","NA_integer_","NA_real_","NA_character_","NA_complex_","in"])
function _es_make_names(x::Vector{String}; unique=true)
    out = String[]
    for s in x
        isempty(s) && (s = "X")
        t = String(map(c -> (isletter(c) || isdigit(c) || c == '.' || c == '_') ? c : '.', collect(s)))
        f = first(t)
        if !(isletter(f) || f == '.') || (f == '.' && length(t) > 1 && isdigit(t[2]))
            t = "X" * t
        end
        t in _ES_RESERVED && (t *= ".")
        push!(out, t)
    end
    unique || return out
    # make.unique(out, sep=".")
    seen = Set(out)
    res = copy(out)
    cnt = Dict{String,Int}()
    firsts = Set{String}()
    for i in eachindex(res)
        s = res[i]
        if !(s in firsts)
            push!(firsts, s)
            continue
        end
        j = get(cnt, s, 0)
        while true
            j += 1
            cand = string(s, ".", j)
            if !(cand in seen)
                cnt[s] = j
                res[i] = cand
                push!(seen, cand)
                break
            end
        end
    end
    return res
end

# .set.digits(digits, dmiss)
const _ES_DIGITS_NAMES = ["est", "se", "test", "pval", "ci", "var", "sevar", "fit", "het"]
function _es_set_digits(digits)
    res = Pair{String,Any}[n => 4 for n in _ES_DIGITS_NAMES]
    if digits !== nothing
        names_ = digits isa AbstractDict ? String.(collect(keys(digits))) :
                 digits isa NamedTuple ? String.(collect(keys(digits))) : nothing
        if names_ === nothing
            d = digits isa AbstractVector ? digits[1] : digits
            res = Pair{String,Any}[n => d for n in _ES_DIGITS_NAMES]
        else
            vals = digits isa AbstractDict ? collect(values(digits)) : collect(values(digits))
            for (nm, v) in zip(names_, vals)
                pos = findfirst(==(nm), _ES_DIGITS_NAMES)                       # pmatch(): exact, then unique partial
                if pos === nothing
                    cand = findall(n -> startswith(n, nm), _ES_DIGITS_NAMES)
                    pos = length(cand) == 1 ? cand[1] : nothing
                end
                pos === nothing || (res[pos] = _ES_DIGITS_NAMES[pos] => v)
            end
        end
    end
    ip = findfirst(p -> p.first == "pval", res)
    (res[ip].second isa Real && res[ip].second <= 1) && (res[ip] = "pval" => 2)
    return res
end

# .convp2t / .convp2f
function _es_convp2t(pval, df)
    (pval === nothing || df === nothing) && return nothing
    map(pval, df) do p, d
        d = d < 1 ? _ES_NA : d
        p = abs(p) > 1 ? _ES_NA : p
        (isnan(p) || isnan(d)) && return _ES_NA
        sign(p) * cquantile(TDist(d), abs(p) / 2)
    end
end
function _es_convp2f(pval, df1, df2)
    (pval === nothing || df1 === nothing || df2 === nothing) && return nothing
    map(pval, df1, df2) do p, a, b
        a = a < 1 ? _ES_NA : a
        b = b < 1 ? _ES_NA : b
        p = (p < 0 || p > 1) ? _ES_NA : p
        (isnan(p) || isnan(a) || isnan(b)) && return _ES_NA
        cquantile(FDist(a, b), p)
    end
end

# NULL-propagating vector arithmetic: `nothing` stands for NULL / numeric(0)
_es_lift(f, xs...) = any(x -> x === nothing, xs) ? nothing : f.(xs...)

# replmiss(x, y): replace NA in x by y (x may be absent); y absent -> x
function _es_repl(x, y)
    y === nothing && return x
    x === nothing && (x = fill(_ES_NA, length(y)))
    length(y) == 1 && length(x) != 1 && (y = fill(y[1], length(x)))
    length(x) == length(y) || _fail("Length of 'x' and 'y' are not the same.")
    z = copy(x)
    for i in eachindex(z)
        isnan(z[i]) && (z[i] = y[i])
    end
    return z
end

# x[mask] <- vals where x may be NULL (then x is created, NA elsewhere)
function _es_setmask(x, mask::AbstractVector{Bool}, vals)
    x = x === nothing ? fill(_ES_NA, length(mask)) : copy(x)
    if vals isa Number
        x[mask] .= vals
    else
        x[mask] .= vals[mask]
    end
    return x
end

# R's `[<-` recycling when adding `add` (scalar or vector) to x[idx]
function _es_addat!(x::Vector{Float64}, idx::AbstractVector{Bool}, add::Vector{Float64})
    pos = findall(idx)
    m = length(pos)
    m == 0 && return x
    la = length(add)
    if max(m, la) % min(m, la) != 0
        @warn "longer object length is not a multiple of shorter object length"
    end
    # R: `x[id] <- x[id] + add` with length(add) > sum(id) assigns a longer value to fewer positions
    la > m && @warn "number of items to replace is not a multiple of replacement length"
    for (j, p) in enumerate(pos)
        x[p] += add[mod1(j, la)]
    end
    x
end
function _es_addall(x::Vector{Float64}, add::Vector{Float64})
    la = length(add)
    la == 1 && return x .+ add[1]
    n = length(x)
    max(n, la) % min(n, la) != 0 && @warn "longer object length is not a multiple of shorter object length"
    [x[i] + add[mod1(i, la)] for i in 1:n]
end

_es_equal_len(xs...) = (ks = [length(x) for x in xs if x !== nothing && length(x) > 0]; isempty(ks) || all(==(ks[1]), ks))
_es_all_spec(xs...) = all(x !== nothing && length(x) > 0 for x in xs)
_es_maxlen(xs...) = maximum(x === nothing ? 0 : length(x) for x in xs)

# R's x^y returning NaN for a negative base with a fractional exponent
_es_rpow(x, y) = (x < 0 && y != round(y)) ? NaN : x^y

# vtype vector accessors
function _es_vtget(vt, i)
    i <= length(vt) || _fail("missing value where TRUE/FALSE needed")
    v = vt[i]
    ismissing(v) && _fail("missing value where TRUE/FALSE needed")
    return v
end
_es_vtok(vt, allowed, msg) = all(v -> !ismissing(v) && v in allowed, vt) || _fail(msg)

const _ES_VTYPES_ALL = ("UB","LS","LS2","LS3","HO","ST","CS","AV","AV2","AVHO","H0","H0a","H0b","MAX")

# .chkyisize(): warn about unusually large estimates (cached per yi vector, like R's `yichecks`)
const _ES_YICHECKS = UInt[]
function _es_chkyisize(yi::Vector{Float64}, measure, cutoff)
    addtxt = nothing
    user = cutoff !== nothing
    if cutoff === nothing
        cutoff = NaN
        if measure in ("SMD", "SMDH", "SMD1", "SMD1H")
            cutoff = 2.0
            addtxt = "Maybe SEs were used in place of SDs to compute them?"
        end
    else
        (cutoff isa AbstractVector && length(cutoff) != 1) && _fail("Argument 'cutoff' must specify a single value.")
        cutoff isa AbstractVector && (cutoff = cutoff[1])
        ismissing(cutoff) && (cutoff = NaN)
        (cutoff isa Real && !(cutoff isa Bool)) || _fail("Argument 'cutoff' must be numeric.")
        cutoff = abs(float(cutoff))
    end
    sig = hash(yi)
    if !(sig in _ES_YICHECKS) && !isnan(cutoff)
        if any(v -> !isnan(v) && abs(v) > cutoff, yi)
            # R 5.3-4 bug: `addtxt` is only defined when no cutoff is supplied, so a user-supplied cutoff that is
            # exceeded fails with "object 'addtxt' not found"
            user && _fail("object 'addtxt' not found")
            @warn "One or more $measure values are unusually large (i.e., abs(yi) > $(Int(cutoff))).\n$addtxt"
            pushfirst!(_ES_YICHECKS, sig)
            length(_ES_YICHECKS) > 100 && resize!(_ES_YICHECKS, 100)
        end
    end
    nothing
end


# ----------------------------------------------------------------- context shared by the measure blocks

mutable struct _EsCtx
    args::Dict{Symbol,Any}
    data::Union{Nothing,EsFrame}
    subset::Any
    ss::Union{Nothing,Vector{Bool}}
    k_all::Int
    to::String
    add::Vector{Float64}
    drop00::Bool
    vt::Vector{Any}
    correct::Any
    onlyo1::Bool
    addyi::Bool
    addvi::Bool
end

# .getx(..., checknumeric=TRUE)
_es_gx(c::_EsCtx, nm::Symbol) = _es_num(String(nm), _es_resolve(String(nm), get(c.args, nm, nothing), c.data))

function _es_setk!(c::_EsCtx, k_all)
    c.k_all = k_all
    c.subset === nothing || (c.ss = _es_chksubset(c.subset, k_all, "subset"))
    nothing
end
function _es_sub(c::_EsCtx, x)
    (x === nothing || c.ss === nothing) && return x
    length(x) == length(c.ss) || _fail("Element 'x' is not of length $(length(c.ss)).")
    return x[c.ss]
end

_ES_NOINFO(spec) = "Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., $spec)."
const _ES_LEN = "Supplied data vectors are not all of the same length."

_es_expvt(c::_EsCtx, k) = length(c.vt) == 1 ? fill(c.vt[1], k) : c.vt

# add/to adjustment of a set of cells; `zerocells` define which rows contain a zero
function _es_addto!(c::_EsCtx, cells::Vector{Vector{Float64}}, zerocells::Vector{Vector{Float64}})
    to, add = c.to, c.add
    if to == "all"
        for j in eachindex(cells)
            cells[j] = _es_addall(cells[j], add)
        end
    elseif to == "only0" || to == "if0all"
        id0 = falses(length(zerocells[1]))
        for z in zerocells
            id0 .|= (z .== 0)
        end
        if to == "only0"
            for j in eachindex(cells)
                _es_addat!(cells[j], id0, add)
            end
        elseif any(id0)
            for j in eachindex(cells)
                cells[j] = _es_addall(cells[j], add)
            end
        end
    end
    return cells
end

# R: transf.rtoz(xi) is atanh() of xi limited to [-1, 1], with the C library's atanh (it was 1/2 * log((1 + x) / (1 - x)),
# which differs from R in the last bit for about a quarter of the values; test/port/runtests_escalc_r2f_r.jl)
_es_rtoz(x) = isnan(x) ? x : _catanh(clamp(Float64(x), -1.0, 1.0))

# R's `ti * sqrt(1/n1i + 1/n2i)` (and, with one group, `ti * sqrt(1/ni)`): sqrt() is evaluated on the whole vector
# (warning "NaNs produced" if negative) even when `ti` is absent
function _es_tisqrt(ti, n1i, n2i=nothing)
    n1i === nothing && return nothing
    s = n2i === nothing ? _sqrtw(1 ./ n1i) : _sqrtw(1 ./ n1i .+ 1 ./ n2i)
    return ti === nothing ? nothing : ti .* s
end

# ============================================================== 2x2 table measures

function _es_binary(c::_EsCtx, measure)
    ai, bi, ci, di = (_es_gx(c, s) for s in (:ai, :bi, :ci, :di))
    n1i, n2i, ri, pi_ = (_es_gx(c, s) for s in (:n1i, :n2i, :ri, :pi))
    _es_equal_len(ai, bi, ci, di, n1i, n2i, ri, pi_) || _fail(_ES_LEN)
    n1inc = _es_lift((n, a, b) -> _es_neq(n, a + b), n1i, ai, bi)
    n2inc = _es_lift((n, a, b) -> _es_neq(n, a + b), n2i, ci, di)
    (n1inc !== nothing && any(n1inc)) && _fail("One or more 'n1i' values are not equal to 'ai + bi'.")
    (n2inc !== nothing && any(n2inc)) && _fail("One or more 'n2i' values are not equal to 'ci + di'.")
    bi = _es_repl(bi, _es_lift(-, n1i, ai))
    di = _es_repl(di, _es_lift(-, n2i, ci))
    _es_all_spec(ai, bi, ci, di) || _fail(_ES_NOINFO("ai, bi, ci, di or ai, n1i, ci, n2i"))
    (measure == "MPORM" && !(_es_all_spec(ri) || _es_all_spec(pi_))) &&
        _fail("Need to specify also argument 'ri' (and/or 'pi') for this measure.")
    _es_setk!(c, length(ai))
    ai, bi, ci, di, ri, pi_ = (_es_sub(c, x) for x in (ai, bi, ci, di, ri, pi_))
    n1i = ai .+ bi
    n2i = ci .+ di
    (any(ai .> n1i) || any(ci .> n2i)) && _fail("One or more event counts are larger than the corresponding group sizes.")
    (any(<(0), ai) || any(<(0), bi) || any(<(0), ci) || any(<(0), di)) && _fail("One or more counts are negative.")
    (any(<(0), n1i) || any(<(0), n2i)) && _fail("One or more group sizes are negative.")
    (measure == "MPORM" && ri !== nothing && any(r -> abs(r) > 1, ri)) && _fail("One or more correlations are > 1 or < -1.")
    (measure == "MPORM" && pi_ !== nothing && any(p -> p < 0 || p > 1, pi_)) && _fail("One or more proportions are > 1 or < 0.")
    ni_u = ai .+ bi .+ ci .+ di
    measure == "MPORM" && (ni_u = round.(ni_u ./ 2))
    k = length(ai)
    vt = _es_expvt(c, k)
    addyi, addvi, onlyo1 = c.addyi, c.addvi, c.onlyo1

    if c.drop00
        id00 = [(ai[i] == 0 && ci[i] == 0) || (bi[i] == 0 && di[i] == 0) for i in 1:k]
        for x in (ai, bi, ci, di)
            x[id00] .= _ES_NA
        end
    end

    ai_u, bi_u, ci_u, di_u = copy(ai), copy(bi), copy(ci), copy(di)
    n1i_u = ai .+ bi
    n2i_u = ci .+ di

    cells = onlyo1 ? [ai, ci] : [ai, ci, bi, di]
    _es_addto!(c, cells, [ai, ci, bi, di])
    ai, ci = cells[1], cells[2]
    if !onlyo1
        bi, di = cells[3], cells[4]
    end
    n1i = ai .+ bi
    n2i = ci .+ di
    ni = n1i .+ n2i
    measure == "MPORM" && (ni = round.(ni ./ 2))

    p1i_u = ai_u ./ n1i_u
    p2i_u = ci_u ./ n2i_u
    p1i = ai ./ n1i
    p2i = ci ./ n2i
    mnwp1i = mnwp2i = mnwp1i_u = mnwp2i_u = NaN
    if addvi
        mnwp1i = _wmean(p1i, n1i)
        mnwp2i = _wmean(p2i, n2i)
    else
        mnwp1i_u = _wmean(p1i_u, n1i_u)
        mnwp2i_u = _wmean(p2i_u, n2i_u)
    end
    ppi = (ai .+ ci) ./ (n1i .+ n2i)
    ppi_u = (ai_u .+ ci_u) ./ (n1i_u .+ n2i_u)

    yi = fill(_ES_NA, k)
    vi = fill(_ES_NA, k)

    if measure == "RR"
        yi = addyi ? _logw(p1i) .- _logw(p2i) : _logw(p1i_u) .- _logw(p2i_u)
        _es_vtok(vt, ("LS", "AV", "H0"), "For this outcome measure, 'vtype' must be either 'LS' or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            if v == "LS"
                vi[i] = addvi ? 1/ai[i] - 1/n1i[i] + 1/ci[i] - 1/n2i[i] : 1/ai_u[i] - 1/n1i_u[i] + 1/ci_u[i] - 1/n2i_u[i]
            end
            if v == "AV"
                vi[i] = addvi ? (1-mnwp1i)/(mnwp1i*n1i[i]) + (1-mnwp2i)/(mnwp2i*n2i[i]) :
                                (1-mnwp1i_u)/(mnwp1i_u*n1i_u[i]) + (1-mnwp2i_u)/(mnwp2i_u*n2i_u[i])
            end
            if v == "H0"
                vi[i] = addvi ? (1-ppi[i]) / ppi[i] * (1/n1i[i] + 1/n2i[i]) : (1-ppi_u[i]) / ppi_u[i] * (1/n1i_u[i] + 1/n2i_u[i])
            end
        end
    end

    if measure in ("OR", "OR2D", "OR2DN", "OR2DL", "MPORM")
        yi = addyi ? _logw(p1i ./ (1 .- p1i)) .- _logw(p2i ./ (1 .- p2i)) :
                     _logw(p1i_u ./ (1 .- p1i_u)) .- _logw(p2i_u ./ (1 .- p2i_u))
        _es_vtok(vt, ("LS", "AV", "H0"), "For this outcome measure, 'vtype' must be either 'LS' or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            if v == "LS"
                vi[i] = addvi ? 1/ai[i] + 1/bi[i] + 1/ci[i] + 1/di[i] : 1/ai_u[i] + 1/bi_u[i] + 1/ci_u[i] + 1/di_u[i]
            end
            if v == "AV"
                # R uses n1i/n2i (not the unadjusted sizes) in the addvi=FALSE branch
                vi[i] = addvi ? 1/(mnwp1i*(1-mnwp1i)*n1i[i]) + 1/(mnwp2i*(1-mnwp2i)*n2i[i]) :
                                1/(mnwp1i_u*(1-mnwp1i_u)*n1i[i]) + 1/(mnwp2i_u*(1-mnwp2i_u)*n2i[i])
            end
            if v == "H0"
                vi[i] = addvi ? 1 / (ppi[i]*(1-ppi[i])) * (1/n1i[i] + 1/n2i[i]) : 1 / (ppi_u[i]*(1-ppi_u[i])) * (1/n1i_u[i] + 1/n2i_u[i])
            end
        end
    end

    if measure == "RD"
        yi = addyi ? p1i .- p2i : p1i_u .- p2i_u
        _es_vtok(vt, ("UB", "LS", "AV", "H0"), "For this outcome measure, 'vtype' must be either 'UB', 'LS', or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            if v == "UB"
                vi[i] = addvi ? p1i[i]*(1-p1i[i])/(n1i[i]-1) + p2i[i]*(1-p2i[i])/(n2i[i]-1) :
                                p1i_u[i]*(1-p1i_u[i])/(n1i_u[i]-1) + p2i_u[i]*(1-p2i_u[i])/(n2i_u[i]-1)
            end
            if v == "LS"
                vi[i] = addvi ? p1i[i]*(1-p1i[i])/n1i[i] + p2i[i]*(1-p2i[i])/n2i[i] :
                                p1i_u[i]*(1-p1i_u[i])/n1i_u[i] + p2i_u[i]*(1-p2i_u[i])/n2i_u[i]
            end
            if v == "AV"
                vi[i] = addvi ? mnwp1i*(1-mnwp1i)/n1i[i] + mnwp2i*(1-mnwp2i)/n2i[i] :
                                mnwp1i_u*(1-mnwp1i_u)/n1i_u[i] + mnwp2i_u*(1-mnwp2i_u)/n2i_u[i]
            end
            if v == "H0"
                vi[i] = addvi ? (1/n1i[i] + 1/n2i[i]) * ppi[i] * (1-ppi[i]) : (1/n1i_u[i] + 1/n2i_u[i]) * ppi_u[i] * (1-ppi_u[i])
            end
        end
    end

    if measure == "PETO"
        xt = ai .+ ci
        yt = bi .+ di
        Ei = xt .* n1i ./ ni
        Vi = xt .* yt .* (n1i ./ ni) .* (n2i ./ ni) ./ (ni .- 1)
        yi = (ai .- Ei) ./ Vi
        vi = 1 ./ Vi
    end

    if measure == "AS"
        yi = _asinw(_sqrtw(p1i)) .- _asinw(_sqrtw(p2i))
        vi = 1 ./ (4 .* n1i) .+ 1 ./ (4 .* n2i)
    end

    if measure in ("PHI", "ZPHI")
        yi = (ai .* di .- bi .* ci) ./ _sqrtw((ai .+ bi) .* (ci .+ di) .* (ai .+ ci) .* (bi .+ di))
        q1i = 1 .- p1i
        q2i = 1 .- p2i
        pi1d = (ai .+ bi) ./ ni
        pi2d = (ci .+ di) ./ ni
        pid1 = (ai .+ ci) ./ ni
        pid2 = (bi .+ di) ./ ni
        _es_vtok(vt, ("ST", "CS", "LS"), "For this outcome measure, 'vtype' must be either 'ST', 'CS', or 'LS'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            if v == "ST"
                vi[i] = ((n1i[i]+n2i[i])^2 * (4*n1i[i]^3*p1i[i]^2*p2i[i]*q1i[i]^2*q2i[i] +
                                              4*n2i[i]^3*p1i[i]*p2i[i]^2*q1i[i]*q2i[i]^2 +
                                              n1i[i]*n2i[i]^2*p2i[i]*q2i[i]*(p2i[i]*q1i[i] + p1i[i]*q2i[i])*(p2i[i]*q1i[i] + p1i[i]*(4*q1i[i] + q2i[i])) +
                                              n1i[i]^2*n2i[i]*p1i[i]*q1i[i]*(p2i[i]*q1i[i] + p1i[i]*q2i[i])*(p1i[i]*q2i[i] + p2i[i]*(q1i[i] + 4*q2i[i])))) /
                         (4*(ai[i]+ci[i])^3*(bi[i]+di[i])^3)
            end
            if v == "CS" || v == "LS"
                vi[i] = 1/ni[i] * (1 - yi[i]^2 + yi[i]*(1+1/2*yi[i]^2) * (pi1d[i]-pi2d[i])*(pid1[i]-pid2[i]) / _sqrt1w(pi1d[i]*pi2d[i]*pid1[i]*pid2[i]) -
                                   3/4 * yi[i]^2 * ((pi1d[i]-pi2d[i])^2/(pi1d[i]*pi2d[i]) + (pid1[i]-pid2[i])^2/(pid1[i]*pid2[i])))
            end
        end
    end

    if measure == "YUQ"
        yi = (ai ./ bi) ./ (ci ./ di)
        yi = (yi .- 1) ./ (yi .+ 1)
        vi = 1/4 .* (1 .- yi.^2).^2 .* (1 ./ ai .+ 1 ./ bi .+ 1 ./ ci .+ 1 ./ di)
    end

    if measure == "YUY"
        yi = (ai ./ bi) ./ (ci ./ di)
        yi = (_sqrtw(yi) .- 1) ./ (_sqrtw(yi) .+ 1)
        vi = 1/16 .* (1 .- yi.^2).^2 .* (1 ./ ai .+ 1 ./ bi .+ 1 ./ ci .+ 1 ./ di)
    end

    if measure in ("RTET", "ZTET")
        yi = fill(_ES_NA, k)
        vi = fill(_ES_NA, k)
        for i in 1:k
            (isnan(ai[i]) || isnan(bi[i]) || isnan(ci[i]) || isnan(di[i])) && continue
            a_, b_ = _rtet(ai[i], bi[i], ci[i], di[i]; maxcor=0.9999)
            yi[i] = isnan(a_) ? _ES_NA : a_
            vi[i] = isnan(b_) ? _ES_NA : b_
        end
    end

    if measure in ("ZPHI", "ZTET")
        vi = vi ./ (1 .- ifelse.(yi.^2 .> 1, 1.0, yi.^2)).^2
        yi = _es_rtoz.(yi)
    end

    if measure == "PBIT"
        z1i = _qnormw(p1i)
        z2i = _qnormw(p2i)
        yi = z1i .- z2i
        vi = 2*π .* p1i .* (1 .- p1i) .* exp.(z1i.^2) ./ n1i .+ 2*π .* p2i .* (1 .- p2i) .* exp.(z2i.^2) ./ n2i
    end

    if measure in ("OR2D", "OR2DL")
        yi = sqrt(3) / π .* yi
        vi = 3 / π^2 .* vi
    end

    if measure == "OR2DN"
        yi = yi ./ 1.65
        vi = vi ./ 1.65^2
    end

    if measure in ("MPRD", "MPRR", "MPOR")
        pi12 = bi ./ ni
        pi21 = ci ./ ni
        pi1d = (ai .+ bi) ./ ni
        pid1 = (ai .+ ci) ./ ni
        if measure == "MPRD"
            yi = pi1d .- pid1
            vi = pi12 .* (1 .- pi12) ./ ni .+ 2 .* pi12 .* pi21 ./ ni .+ pi21 .* (1 .- pi21) ./ ni
        elseif measure == "MPRR"
            yi = _logw(pi1d) .- _logw(pid1)
            vi = (pi12 .+ pi21) ./ (ni .* pi1d .* pid1)
        else
            yi = _logw(pi1d ./ (1 .- pi1d)) .- _logw(pid1 ./ (1 .- pid1))
            vi = (pi12 .* (1 .- pi12) .+ pi21 .* (1 .- pi21) .+ 2 .* pi12 .* pi21) ./ (ni .* pi1d .* (1 .- pi1d) .* pid1 .* (1 .- pid1))
        end
    end

    if measure == "MPORM"
        ai_p = _es_lift(*, pi_, ai_u .+ bi_u)
        if ai_p !== nothing
            bi_p = ai_u .- ai_p
            ci_p = ci_u .- ai_p
            di_p = bi_u .- ci_u .+ ai_p
            ri_p = (ai_p .* di_p .- bi_p .* ci_p) ./ _sqrtw((ai_p .+ bi_p) .* (ci_p .+ di_p) .* (ai_p .+ ci_p) .* (bi_p .+ di_p))
            ri_p[(ri_p .< -1) .| (ri_p .> 1)] .= _ES_NA
        else
            ri_p = nothing
        end
        ri = _es_repl(ri, ri_p)
        if addvi
            si = (ri .* _sqrtw(ai .* bi .* ci .* di) .+ (ai .* bi)) ./ ni
            deltai = ni.^2 .* (ni .* si .- ai .* bi) ./ (ai .* bi .* ci .* di)
            vi = vi .- 2 .* deltai ./ ni
        else
            si_u = (ri .* _sqrtw(ai_u .* bi_u .* ci_u .* di_u) .+ (ai_u .* bi_u)) ./ ni_u
            # R uses the adjusted `bi` (not `bi.u`) in `deltai.u`
            deltai_u = ni_u.^2 .* (ni_u .* si_u .- ai_u .* bi) ./ (ai_u .* bi_u .* ci_u .* di_u)
            vi = vi .- 2 .* deltai_u ./ ni_u
        end
    end

    if measure == "MPORC"
        yi = _logw(bi) .- _logw(ci)
        vi = 1 ./ bi .+ 1 ./ ci
    end

    if measure == "MPPETO"
        Ei = (bi .+ ci) ./ 2
        Vi = (bi .+ ci) ./ 4
        yi = (bi .- Ei) ./ Vi
        vi = 1 ./ Vi
    end

    return (yi=yi, vi=vi, ni=ni_u)
end

# ====================================================== two-group person-time data

function _es_irr(c::_EsCtx, measure)
    x1i, x2i, t1i, t2i = (_es_gx(c, s) for s in (:x1i, :x2i, :t1i, :t2i))
    _es_all_spec(x1i, x2i, t1i, t2i) || _fail(_ES_NOINFO("x1i, x2i, t1i, t2i"))
    _es_equal_len(x1i, x2i, t1i, t2i) || _fail(_ES_LEN)
    _es_setk!(c, length(x1i))
    x1i, x2i, t1i, t2i = (_es_sub(c, x) for x in (x1i, x2i, t1i, t2i))
    (any(<(0), x1i) || any(<(0), x2i)) && _fail("One or more counts are negative.")
    (any(<=(0), t1i) || any(<=(0), t2i)) && _fail("One or more person-times are <= 0.")
    ni_u = t1i .+ t2i
    k = length(x1i)
    if c.drop00
        id00 = [x1i[i] == 0 && x2i[i] == 0 for i in 1:k]
        x1i[id00] .= _ES_NA
        x2i[id00] .= _ES_NA
    end
    x1i_u, x2i_u = copy(x1i), copy(x2i)
    cells = [x1i, x2i]
    _es_addto!(c, cells, [x1i, x2i])
    x1i, x2i = cells
    ir1i_u = x1i_u ./ t1i
    ir2i_u = x2i_u ./ t2i
    ir1i = x1i ./ t1i
    ir2i = x2i ./ t2i
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)
    if measure == "IRR"
        yi = c.addyi ? _logw(ir1i) .- _logw(ir2i) : _logw(ir1i_u) .- _logw(ir2i_u)
        vi = c.addvi ? 1 ./ x1i .+ 1 ./ x2i : 1 ./ x1i_u .+ 1 ./ x2i_u
    end
    if measure == "IRD"
        yi = c.addyi ? ir1i .- ir2i : ir1i_u .- ir2i_u
        vi = c.addvi ? ir1i ./ t1i .+ ir2i ./ t2i : ir1i_u ./ t1i .+ ir2i_u ./ t2i
    end
    if measure == "IRSD"
        yi = c.addyi ? _sqrtw(ir1i) .- _sqrtw(ir2i) : _sqrtw(ir1i_u) .- _sqrtw(ir2i_u)
        vi = 1 ./ (4 .* t1i) .+ 1 ./ (4 .* t2i)
    end
    return (yi=yi, vi=vi, ni=ni_u)
end


# ============================================================== two-group mean/SD measures

# R: ifelse(vtype == "HO", sqrt(<pooled>), sqrt(<average>)) evaluates each sqrt() on the whole vector, when any test is TRUE / FALSE
function _es_sdp_ifelse(vt, sd1i, sd2i, n1i, n2i)
    tst = [ismissing(vt[i]) ? missing : vt[i] == "HO" for i in eachindex(sd1i)]
    ok = collect(skipmissing(tst))
    sy = any(ok) ? _sqrtw(((n1i .- 1) .* sd1i.^2 .+ (n2i .- 1) .* sd2i.^2) ./ (n1i .+ n2i .- 2)) : nothing
    sn = any(!, ok) ? _sqrtw((sd1i.^2 .+ sd2i.^2) ./ 2) : nothing
    return [ismissing(tst[i]) ? NaN : tst[i] ? sy[i] : sn[i] for i in eachindex(sd1i)]
end

function _es_cont2(c::_EsCtx, measure)
    m1i, m2i, sd1i, sd2i, n1i, n2i = (_es_gx(c, s) for s in (:m1i, :m2i, :sd1i, :sd2i, :n1i, :n2i))
    di, ti, pi_, ri, mini, maxi = (_es_gx(c, s) for s in (:di, :ti, :pi, :ri, :mini, :maxi))
    vt0 = c.vt
    if measure in ("SMD", "RPB", "ZPB", "RBIS", "ZBIS", "D2OR", "D2ORN", "D2ORL")
        _es_equal_len(m1i, m2i, sd1i, sd2i, n1i, n2i, di, ti, pi_, ri) || _fail(_ES_LEN)
        nn = _es_lift((a, b) -> a + b - 2, n1i, n2i)
        ti = _es_repl(ti, _es_convp2t(pi_, nn))
        di = _es_repl(di, n2i === nothing ? nothing : _es_tisqrt(ti, n1i, n2i))
        mi_ = nn
        hi_ = _es_lift((m, a, b) -> m / a + m / b, mi_, n1i, n2i)
        # R: sqrt(hi) * ri / sqrt(1 - ri^2), both sqrt() evaluated even when `ri` is absent
        sh_ = hi_ === nothing ? nothing : _sqrtw(hi_)
        sr_ = ri === nothing ? nothing : _sqrtw(1 .- ri.^2)
        di = _es_repl(di, _es_lift((h, r, q) -> h * r / q, sh_, ri, sr_))
        if di !== nothing
            mask = .!isnan.(di)
            m1i = _es_setmask(m1i, mask, di)
            m2i = _es_setmask(m2i, mask, 0.0)
            sd1i = _es_setmask(sd1i, mask, 1.0)
            sd2i = _es_setmask(sd2i, mask, 1.0)
        end
        _es_all_spec(m1i, m2i, sd1i, sd2i, n1i, n2i) ||
            _fail(_ES_NOINFO("m1i, m2i, sd1i, sd2i, n1i, n2i (and di, ti, pi)"))
    end
    if measure in ("MD", "SMDH", "SMD1H", "ROM", "CVR")
        _es_all_spec(m1i, m2i, sd1i, sd2i, n1i, n2i) || _fail(_ES_NOINFO("m1i, m2i, sd1i, sd2i, n1i, n2i"))
        _es_equal_len(m1i, m2i, sd1i, sd2i, n1i, n2i) || _fail(_ES_LEN)
    end
    if measure == "POMPMD"
        _es_all_spec(m1i, m2i, sd1i, sd2i, n1i, n2i, mini, maxi) ||
            _fail(_ES_NOINFO("m1i, m2i, sd1i, sd2i, n1i, n2i, mini, maxi"))
        _es_equal_len(m1i, m2i, sd1i, sd2i, n1i, n2i, mini, maxi) || _fail(_ES_LEN)
        m1i = 100 .* (m1i .- mini) ./ (maxi .- mini)
        m2i = 100 .* (m2i .- mini) ./ (maxi .- mini)
        sd1i = 100 .* sd1i ./ (maxi .- mini)
        sd2i = 100 .* sd2i ./ (maxi .- mini)
    end
    if measure == "VR"
        _es_all_spec(sd1i, sd2i, n1i, n2i) || _fail(_ES_NOINFO("sd1i, sd2i, n1i, n2i"))
        _es_equal_len(sd1i, sd2i, n1i, n2i) || _fail(_ES_LEN)
    end
    if measure == "SMD1"
        _es_all_spec(m1i, m2i, sd2i, n1i, n2i) || _fail(_ES_NOINFO("m1i, m2i, sd2i, n1i, n2i"))
        _es_equal_len(m1i, m2i, sd2i, n1i, n2i) || _fail(_ES_LEN)
    end
    _es_setk!(c, length(n1i))
    m1i, m2i, sd1i, sd2i, n1i, n2i = (_es_sub(c, x) for x in (m1i, m2i, sd1i, sd2i, n1i, n2i))
    ((sd1i !== nothing && any(<(0), sd1i)) || (sd2i !== nothing && any(<(0), sd2i))) &&
        _fail("One or more standard deviations are negative.")
    (any(<=(0), n1i) || any(<=(0), n2i)) && _fail("One or more group sizes are <= 0.")
    ni_u = n1i .+ n2i
    k = length(n1i)
    ni = ni_u
    vt = _es_expvt(c, k)
    correct = c.correct
    if measure in ("SMD1", "SMD1H")
        mi = n2i .- 1
        sdpi = sd2i
        npi = n2i
    else
        mi = ni .- 2
        sdpi = _sqrtw(((n1i .- 1) .* sd1i.^2 .+ (n2i .- 1) .* sd2i.^2) ./ mi)
        npi = ni
    end
    di = (m1i === nothing || m2i === nothing) ? nothing : (m1i .- m2i) ./ sdpi
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)

    if measure in ("MD", "POMPMD")
        yi = m1i .- m2i
        _es_vtok(vt, ("LS", "UB", "HO"), "For this outcome measure, 'vtype' must be either 'LS', 'UB', or 'HO'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            (v == "UB" || v == "LS") && (vi[i] = sd1i[i]^2/n1i[i] + sd2i[i]^2/n2i[i])
            v == "HO" && (vi[i] = sdpi[i]^2 * (1/n1i[i] + 1/n2i[i]))
        end
    end

    if measure in ("SMD", "SMD1")
        cmi = _cmicalc(mi, correct)
        yi = cmi .* di
        mnwyi = _wmean(yi, ni)
        _es_vtok(vt, ("LS", "LS2", "LS3", "UB", "AV", "H0"), "For this outcome measure, 'vtype' must be either 'LS', 'LS2', 'UB', or 'H0'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = 1/n1i[i] + 1/n2i[i] + yi[i]^2/(2*npi[i]))
            v == "LS2" && (vi[i] = cmi[i]^2 * (1/n1i[i] + 1/n2i[i] + di[i]^2/(2*npi[i])))
            v == "LS3" && (vi[i] = 1/n1i[i] + 1/n2i[i] + yi[i]^2/(2*(npi[i]-3.94)))
            v == "UB" && (vi[i] = 1/n1i[i] + 1/n2i[i] + (1 - (mi[i]-2)/(mi[i]*cmi[i]^2)) * yi[i]^2)
            v == "AV" && (vi[i] = 1/n1i[i] + 1/n2i[i] + mnwyi^2/(2*npi[i]))
            v == "H0" && (vi[i] = mi[i] > 2 ? cmi[i]^2 * (1/n1i[i] + 1/n2i[i]) * mi[i] / (mi[i] - 2) : _ES_NA)
        end
    end

    if measure == "SMDH"
        cmi = _cmicalc(mi, correct)
        sdpi = _sqrtw((sd1i.^2 .+ sd2i.^2) ./ 2)
        di = (m1i .- m2i) ./ sdpi
        yi = cmi .* di
        _es_vtok(vt, ("LS", "LS2", "LS3"), "For this outcome measure, 'vtype' must be either 'LS' or 'LS2'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = yi[i]^2 * (sd1i[i]^4 / (n1i[i]-1) + sd2i[i]^4 / (n2i[i]-1)) / (8*sdpi[i]^4) +
                                  (sd1i[i]^2 / (n1i[i]-1) + sd2i[i]^2 / (n2i[i]-1)) / sdpi[i]^2)
            v == "LS2" && (vi[i] = sd1i[i]^2 / (n1i[i] * sdpi[i]^2) + sd2i[i]^2 / (n2i[i] * sdpi[i]^2) +
                                   yi[i]^2 / (8 * sdpi[i]^4) * (sd1i[i]^4 / n1i[i] + sd2i[i]^4 / n2i[i]))
            v == "LS3" && (vi[i] = sd1i[i]^2 / (n1i[i] * sdpi[i]^2) + sd2i[i]^2 / (n2i[i] * sdpi[i]^2) +
                                   yi[i]^2 / (8 * sdpi[i]^4) * (sd1i[i]^4 / (n1i[i]-1) + sd2i[i]^4 / (n2i[i]-1)))
        end
    end

    if measure == "SMD1H"
        cmi = _cmicalc(mi, correct)
        yi = cmi .* di
        vi = (sd1i.^2 ./ sd2i.^2) ./ (n1i .- 1) .+ 1 ./ (n2i .- 1) .+ yi.^2 ./ (2 .* (n2i .- 1))
    end

    if measure == "ROM"
        yi = correct ? _logw(m1i ./ m2i) .+ 1/2 .* (sd1i.^2 ./ (n1i .* m1i.^2) .- sd2i.^2 ./ (n2i .* m2i.^2)) : _logw(m1i ./ m2i)
        mn1wcvi = _wmean(sd1i ./ m1i, n1i)
        mn2wcvi = _wmean(sd2i ./ m2i, n2i)
        c1 = sd1i ./ m1i; c2 = sd2i ./ m2i
        nn_ = .!(isnan.(n1i) .| isnan.(n2i) .| isnan.(c1) .| isnan.(c2))
        mnwcvi = (sum(n1i[nn_] .* c1[nn_]) + sum(n2i[nn_] .* c2[nn_])) / sum((n1i .+ n2i)[nn_])
        _es_vtok(vt, ("LS", "HO", "AV", "AVHO", "LS2"), "For this outcome measure, 'vtype' must be either 'LS', 'LS2', 'HO', 'AV', or 'AVHO'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = sd1i[i]^2/(n1i[i]*m1i[i]^2) + sd2i[i]^2/(n2i[i]*m2i[i]^2))
            v == "HO" && (vi[i] = sdpi[i]^2/(n1i[i]*m1i[i]^2) + sdpi[i]^2/(n2i[i]*m2i[i]^2))
            v == "AV" && (vi[i] = mn1wcvi^2/n1i[i] + mn2wcvi^2/n2i[i])
            v == "AVHO" && (vi[i] = mnwcvi^2 * (1/n1i[i] + 1/n2i[i]))
            v == "LS2" && (vi[i] = sd1i[i]^2/(n1i[i]*m1i[i]^2) + sd2i[i]^2/(n2i[i]*m2i[i]^2) + sd1i[i]^4/(2*n1i[i]^2*m1i[i]^4) + sd2i[i]^4/(2*n2i[i]^2*m2i[i]^4))
        end
    end

    if measure in ("RPB", "ZPB")
        hi = mi ./ n1i .+ mi ./ n2i
        yi = di ./ _sqrtw(di.^2 .+ hi)
        _es_vtok(vt, ("ST", "CS", "LS"), "For this outcome measure, 'vtype' must be either 'ST', 'CS', or 'LS'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            (v == "ST" || v == "LS") && (vi[i] = hi[i]^2 / (hi[i] + di[i]^2)^3 * (1/n1i[i] + 1/n2i[i] + di[i]^2/(2*ni[i])))
            v == "CS" && (vi[i] = (1-yi[i]^2)^2 * (ni[i]*yi[i]^2 / (4*n1i[i]*n2i[i]) + (2-3*yi[i]^2)/(2*ni[i])))
        end
    end

    if measure in ("RBIS", "ZBIS")
        hi = mi ./ n1i .+ mi ./ n2i
        yi = di ./ _sqrtw(di.^2 .+ hi)
        p1i = n1i ./ ni
        p2i = n2i ./ ni
        zi = -_qnormw(p1i)
        zi = [_qnorm(1 - p) for p in p1i]
        fzi = _dnorm.(zi)
        yi = sqrt.(p1i .* p2i) ./ fzi .* yi
        yit = ifelse.(abs.(yi) .> 1, sign.(yi), yi)
        vi = 1 ./ (ni .- 1) .* (p1i .* p2i ./ fzi.^2 .- (3/2 .+ (1 .- p1i .* zi ./ fzi) .* (1 .+ p2i .* zi ./ fzi)) .* yit.^2 .+ yit.^4)
    end

    if measure in ("ZPB", "ZBIS")
        vi = vi ./ (1 .- ifelse.(yi.^2 .> 1, 1.0, yi.^2)).^2
        yi = _es_rtoz.(yi)
    end

    if measure in ("D2OR", "D2ORL")
        yi = π / sqrt(3) .* di
        vi = π^2 / 3 .* (1 ./ n1i .+ 1 ./ n2i .+ di.^2 ./ (2 .* ni))
    end

    if measure == "D2ORN"
        yi = 1.65 .* di
        vi = 1.65^2 .* (1 ./ n1i .+ 1 ./ n2i .+ di.^2 ./ (2 .* ni))
    end

    if measure == "VR"
        yi = correct ? _logw(sd1i ./ sd2i) .+ 1 ./ (2 .* (n1i .- 1)) .- 1 ./ (2 .* (n2i .- 1)) : _logw(sd1i ./ sd2i)
        _es_vtok(vt, ("LS", "LS2"), "For this outcome measure, 'vtype' must be either 'LS' or 'LS2'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = 1/(2*(n1i[i]-1)) + 1/(2*(n2i[i]-1)))
            v == "LS2" && (vi[i] = 1/2 * (n1i[i]/(n1i[i]-1)^2 + n2i[i]/(n2i[i]-1)^2))
        end
    end

    if measure == "CVR"
        yi = correct ? _logw(sd1i ./ m1i) .- _logw(sd2i ./ m2i) .+ 1 ./ (2 .* (n1i .- 1)) .- 1 ./ (2 .* (n2i .- 1)) .+
                       1/2 .* (sd2i.^2 ./ (n2i .* m2i.^2) .- sd1i.^2 ./ (n1i .* m1i.^2)) :
                       _logw(sd1i ./ m1i) .- _logw(sd2i ./ m2i)
        _es_vtok(vt, ("LS", "LS2"), "For this outcome measure, 'vtype' must be either 'LS' or 'LS2'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = 1/(2*(n1i[i]-1)) + sd1i[i]^2/(n1i[i]*m1i[i]^2) + 1/(2*(n2i[i]-1)) + sd2i[i]^2/(n2i[i]*m2i[i]^2))
            v == "LS2" && (vi[i] = sd1i[i]^2/(n1i[i]*m1i[i]^2) + sd2i[i]^2/(n2i[i]*m2i[i]^2) + sd1i[i]^4/(2*n1i[i]^2*m1i[i]^4) +
                                   sd2i[i]^4/(2*n2i[i]^2*m2i[i]^4) + 1/2 * (n1i[i]/(n1i[i]-1)^2 + n2i[i]/(n2i[i]-1)^2))
        end
    end
    return (yi=yi, vi=vi, ni=ni_u)
end

# ============================================================== CLES / AUC (two independent groups)

function _es_cles(c::_EsCtx, measure)
    ai, n1i, n2i, mi = (_es_gx(c, s) for s in (:ai, :n1i, :n2i, :mi))
    _es_all_spec(ai, n1i, n2i) || _fail(_ES_NOINFO("ai, n1i, n2i"))
    _es_equal_len(ai, n1i, n2i, mi) || _fail(_ES_LEN)
    mi === nothing && (mi = zeros(length(ai)))
    mi = [isnan(x) ? 0.0 : x for x in mi]
    _es_setk!(c, length(ai))
    ai, n1i, n2i, mi = (_es_sub(c, x) for x in (ai, n1i, n2i, mi))
    (any(<=(0), n1i) || any(<=(0), n2i)) && _fail("One or more group sizes are <= 0.")
    (any(<(0), ai) || any(>(1), ai)) && _fail("One or more AUC values are < 0 or > 1.")
    (any(<(0), mi) || any(>(1), mi)) && _fail("One or more 'mi' values are < 0 or > 1.")
    ni = n1i .+ n2i
    k = length(ai)
    yi = copy(ai)
    vt = _es_expvt(c, k)
    vi = fill(_ES_NA, k)
    navgi = (n1i .+ n2i) ./ 2
    q0 = ai .* (1 .- ai)
    q1 = ai ./ (2 .- ai)
    q2 = 2 .* ai.^2 ./ (1 .+ ai)
    _es_vtok(vt, ("LS", "LS2", "H0", "MAX"), "For this outcome measure, 'vtype' must be 'LS' or 'LS2'.")
    for i in 1:k
        v = _es_vtget(vt, i)
        v == "LS" && (vi[i] = q0[i] / ((n1i[i]-1)*(n2i[i]-1)) * (2*navgi[i] - 1 - (3*navgi[i]-3) / ((2-ai[i])*(1+ai[i]))))
        v == "LS2" && (vi[i] = (q0[i] - mi[i]/4 + (n1i[i]-1)*(q1[i]-ai[i]^2) + (n2i[i]-1)*(q2[i]-ai[i]^2)) / ((n1i[i]-1)*(n2i[i]-1)))
        v == "H0" && (vi[i] = (n1i[i]+n2i[i]+1)/(12*n1i[i]*n2i[i]))
        v == "MAX" && (vi[i] = q0[i] / (min(n1i[i], n2i[i])-1))
    end
    return (yi=yi, vi=vi, ni=ni)
end

function _es_clesn(c::_EsCtx, measure)
    m1i, m2i, sd1i, sd2i, n1i, n2i = (_es_gx(c, s) for s in (:m1i, :m2i, :sd1i, :sd2i, :n1i, :n2i))
    di, ti, pi_, ai = (_es_gx(c, s) for s in (:di, :ti, :pi, :ai))
    _es_equal_len(m1i, m2i, sd1i, sd2i, n1i, n2i, di, ti, pi_, ai) || _fail(_ES_LEN)
    _es_all_spec(n1i, n2i) || _fail("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments.")
    k_all = _es_maxlen(m1i, m2i, sd1i, sd2i, n1i, n2i, di, ti, pi_, ai)
    vt = Any[_es_expvt(c, k_all)...]
    if length(vt) > 1 && length(vt) < k_all
        # R: a vtype shorter than k is recycled by ifelse() / `[<-` and padded with NA, which ends in the vtype error below
        k_all % length(vt) != 0 && @warn "longer object length is not a multiple of shorter object length"
        append!(vt, fill(missing, k_all - length(vt)))
    end
    if sd1i === nothing || sd2i === nothing
        sd1i = fill(_ES_NA, k_all)
        sd2i = fill(_ES_NA, k_all)
    end
    ti = _es_repl(ti, _es_convp2t(pi_, _es_lift((a, b) -> a + b - 2, n1i, n2i)))
    di = _es_repl(di, n2i === nothing ? nothing : _es_tisqrt(ti, n1i, n2i))
    if di !== nothing
        # R: vtype[!is.na(di)] <- "HO" extends a shorter vtype with NA (a logical index longer than the vector)
        length(vt) < length(di) && append!(vt, fill(missing, length(di) - length(vt)))
        for i in eachindex(di)
            isnan(di[i]) || (vt[i] = "HO")
        end
    end
    sdpi = _es_sdp_ifelse(vt, sd1i, sd2i, n1i, n2i)
    di = _es_repl(di, _es_lift((a, b, s) -> (a - b) / s, m1i, m2i, sdpi))
    ai = _es_repl(ai, _es_lift(d -> cdf(Normal(), d / sqrt(2)), di))
    ai === nothing && _fail("Cannot find the object/variable ('qnorm(ai) * sqrt(2)') specified for the 'y' argument.")
    di = _es_repl(di, _es_lift(a -> a * sqrt(2), _qnormw(ai)))
    k_all = length(ai)
    sdsmiss = isnan.(sd1i) .| isnan.(sd2i)
    sd1i = ifelse.(sdsmiss, 1.0, sd1i)
    sd2i = ifelse.(sdsmiss, 1.0, sd2i)
    for i in eachindex(sdsmiss)
        sdsmiss[i] && (vt[i] = "HO")
    end
    _es_setk!(c, k_all)
    vt, ai, di, sd1i, sd2i, n1i, n2i = (_es_sub(c, x) for x in (vt, ai, di, sd1i, sd2i, n1i, n2i))
    (any(<(0), sd1i) || any(<(0), sd2i)) && _fail("One or more standard deviations are negative.")
    (any(<=(0), n1i) || any(<=(0), n2i)) && _fail("One or more group sizes are <= 0.")
    (any(<(0), ai) || any(>(1), ai)) && _fail("One or more AUC values are < 0 or > 1.")
    ni_u = n1i .+ n2i
    k = length(ai)
    yi = copy(ai)
    vi = fill(_ES_NA, k)
    _es_vtok(vt, ("LS", "LS2", "LS3", "HO", "H0"), "For this outcome measure, 'vtype' must be 'LS' or 'HO'.")
    vri = sd1i.^2 ./ (sd1i.^2 .+ sd2i.^2)
    for i in 1:k
        v = _es_vtget(vt, i)
        d = di[i]
        v == "LS" && (vi[i] = exp(-d^2 / 2) / (8*π) * (d^2 * vri[i]^2 / (n1i[i]-1) + d^2 * (1-vri[i])^2 / (n2i[i]-1) + 4*vri[i]/(n1i[i]-1) + 4*(1-vri[i])/(n2i[i]-1)))
        v == "LS2" && (vi[i] = exp(-d^2 / 2) / (8*π) * (d^2 * vri[i]^2 / (n1i[i]-0) + d^2 * (1-vri[i])^2 / (n2i[i]-0) + 4*vri[i]/(n1i[i]-0) + 4*(1-vri[i])/(n2i[i]-0)))
        v == "LS3" && (vi[i] = exp(-d^2 / 2) / (8*π) * (d^2 * vri[i]^2 / (n1i[i]-1) + d^2 * (1-vri[i])^2 / (n2i[i]-1) + 4*vri[i]/(n1i[i]-0) + 4*(1-vri[i])/(n2i[i]-0)))
        v == "HO" && (vi[i] = exp(-d^2 / 2) / (4*π) * (1/n1i[i] + 1/n2i[i] + d^2 / (2*(n1i[i]+n2i[i]))))
        v == "H0" && (vi[i] = 1 / (8*π) * (4*vri[i]/(n1i[i]-1) + 4*(1-vri[i])/(n2i[i]-1)))
    end
    return (yi=yi, vi=vi, ni=ni_u)
end


# ============================================================== correlations

function _es_cor(c::_EsCtx, measure)
    ri, ni, ti, pi_ = (_es_gx(c, s) for s in (:ri, :ni, :ti, :pi))
    _es_equal_len(ri, ni, ti, pi_) || _fail(_ES_LEN)
    ti = _es_repl(ti, _es_convp2t(pi_, _es_lift(n -> n - 2, ni)))
    ri = _es_repl(ri, (ti === nothing || ni === nothing) ? nothing : ti ./ _sqrtw(ti.^2 .+ ni .- 2))
    _es_all_spec(ri, ni) || _fail(_ES_NOINFO("ri, ni (and ti, pi)"))
    _es_setk!(c, length(ri))
    ri, ni = (_es_sub(c, x) for x in (ri, ni))
    any(r -> abs(r) > 1, ri) && _fail("One or more correlations are > 1 or < -1.")
    any(<=(0), ni) && _fail("One or more sample sizes are <= 0.")
    (measure != "UCOR" && any(v -> !ismissing(v) && v == "UB", c.vt)) && _fail("Use of vtype='UB' only permitted when measure='UCOR'.")
    (measure == "UCOR" && any(<=(4), ni)) && @warn "Cannot compute the bias-corrected correlation coefficient when ni <= 4."
    (measure == "ZCOR" && any(<=(3), ni)) && @warn "Cannot estimate the sampling variance when ni <= 3."
    k = length(ri)
    vt = _es_expvt(c, k)
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)
    measure == "COR" && (yi = copy(ri))
    measure == "UCOR" && (yi = ri .* _Fcalc_r.(1/2, 1/2, (ni .- 2) ./ 2, 1 .- ri.^2, ri.^2))
    if measure in ("COR", "UCOR")
        mnwyi = _wmean(yi, ni)
        measure == "COR" && _es_vtok(vt, ("LS", "UB", "AV", "H0", "H0a", "H0b"), "For this outcome measure, 'vtype' must be either 'LS', 'UB', 'AV', or 'H0'.")
        measure == "UCOR" && _es_vtok(vt, ("LS", "UB", "AV"), "For this outcome measure, 'vtype' must be either 'LS', 'UB', or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = (1-yi[i]^2)^2 / (ni[i]-1))
            v == "UB" && (vi[i] = yi[i]^2 - (1 - (ni[i]-3) / (ni[i]-2) * (1-ri[i]^2) * _Fcalc_r(1, 1, ni[i]/2, 1-ri[i]^2, ri[i]^2)))
            v == "AV" && (vi[i] = (1-mnwyi^2)^2 / (ni[i]-1))
            (v == "H0" || v == "H0a") && (vi[i] = (1-yi[i]^2) / (ni[i]-2))
            v == "H0b" && (vi[i] = 1 / ni[i])
        end
    end
    if measure == "ZCOR"
        yi = _es_rtoz.(ri)
        vi = 1 ./ (ni .- 3)
    end
    vi[ni .<= 3] .= _ES_NA
    return (yi=yi, vi=vi, ni=copy(ni))
end

# ====================================================== partial / semi-partial correlations

function _es_pcor(c::_EsCtx, measure)
    ri, ti, mi, ni, pi_, r2i = (_es_gx(c, s) for s in (:ri, :ti, :mi, :ni, :pi, :r2i))
    _es_equal_len(ri, ti, mi, ni, pi_, r2i) || _fail(_ES_LEN)
    ti = _es_repl(ti, _es_convp2t(pi_, _es_lift((n, m) -> n - m - 1, ni, mi)))
    if measure in ("PCOR", "ZPCOR")
        ri = _es_repl(ri, (ti === nothing || ni === nothing || mi === nothing) ? nothing : ti ./ _sqrtw(ti.^2 .+ ni .- mi .- 1))
    else
        # R evaluates ti * sqrt(1 - r2i) / sqrt(ni - mi - 1) even when ti is absent (sqrt() warns "NaNs produced" per call)
        a1 = r2i === nothing ? nothing : _sqrtw(1 .- r2i)
        a2 = (ni === nothing || mi === nothing) ? nothing : _sqrtw(ni .- mi .- 1)
        ri = _es_repl(ri, (ti === nothing || a1 === nothing || a2 === nothing) ? nothing : ti .* a1 ./ a2)
    end
    (measure in ("PCOR", "ZPCOR") && !_es_all_spec(ri, mi, ni)) && _fail(_ES_NOINFO("ri, ti, mi, ni (and pi)"))
    (measure in ("SPCOR", "ZSPCOR") && !_es_all_spec(ri, mi, ni, r2i)) && _fail(_ES_NOINFO("ri, ti, mi, ni, r2i (and pi)"))
    _es_setk!(c, length(ri))
    ri, mi, ni, r2i = (_es_sub(c, x) for x in (ri, mi, ni, r2i))
    any(r -> abs(r) > 1, ri) && _fail("One or more (semi-)partial correlations are > 1 or < -1.")
    (measure in ("SPCOR", "ZSPCOR") && any(r -> r > 1 || r < 0, r2i)) && _fail("One or more R^2 values are > 1 or < 0.")
    any(<=(0), ni) && _fail("One or more sample sizes are <= 0.")
    any(<=(0), mi) && _fail("One or more mi values are <= 0.")
    any(<=(0), ni .- mi .- 1) && _fail("One or more dfs are <= 0.")
    k = length(ri)
    vt = _es_expvt(c, k)
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)
    if measure == "PCOR"
        yi = copy(ri)
        mnwyi = _wmean(yi, ni)
        _es_vtok(vt, ("LS", "AV"), "For this outcome measure, 'vtype' must be either 'LS' or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = (1 - yi[i]^2)^2 / (ni[i] - mi[i]))
            v == "AV" && (vi[i] = (1 - mnwyi^2)^2 / (ni[i] - mi[i]))
        end
    end
    if measure == "ZPCOR"
        yi = _es_rtoz.(ri)
        vi = 1 ./ (ni .- mi .- 2)
    end
    if measure in ("SPCOR", "ZSPCOR")
        yi = copy(ri)
        mnwyi = _wmean(yi, ni)
        _es_vtok(vt, ("LS", "AV"), "For this outcome measure, 'vtype' must be either 'LS' or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = (r2i[i]^2 - 2*r2i[i] + (r2i[i] - yi[i]^2) + 1 - (r2i[i] - yi[i]^2)^2) / ni[i])
            v == "AV" && (vi[i] = (r2i[i]^2 - 2*r2i[i] + (r2i[i] - mnwyi^2) + 1 - (r2i[i] - mnwyi^2)^2) / ni[i])
        end
    end
    if measure == "ZSPCOR"
        vi = vi ./ (1 .- ifelse.(yi.^2 .> 1, 1.0, yi.^2)).^2
        yi = _es_rtoz.(yi)
    end
    return (yi=yi, vi=vi, ni=copy(ni))
end

# ====================================================== R^2

# density of the noncentral F distribution (translation of R's nmath dnf / dnbeta)
function _es_dnbeta(x, a, b, ncp)
    (x < 0 || x > 1) && return 0.0
    ncp2 = 0.5 * ncp
    dx2 = ncp2 * x
    d = (dx2 - a - 1) / 2
    D = d * d + dx2 * (a + b) - a
    kmax = if D <= 0
        0.0
    else
        Dc = ceil(d + sqrt(D))
        Dc > 0 ? Dc : 0.0
    end
    term = logpdf(Beta(a + kmax, b), x)
    p_k = logpdf(Poisson(ncp2), Int(kmax))
    (!isfinite(term) || !isfinite(p_k)) && return exp(p_k + term)
    p_k += term
    eps_ = 1e-15
    sm = term = 1.0
    k = kmax
    while k > 0 && term > sm * eps_
        k -= 1
        q = (k + 1) * (k + a) / (k + a + b) / dx2
        term *= q
        sm += term
    end
    term = 1.0
    k = kmax
    while true
        q = dx2 * (k + a + b) / (k + a) / (k + 1)
        k += 1
        term *= q
        sm += term
        term > sm * eps_ || break
    end
    return exp(p_k + log(sm))
end
# R: df(x, df1, df2, ncp) is nmath's dnf() also for ncp = 0. R's dnbeta() and R's sum() add in C's `long double`.
# On arm64 macOS a long double is a double, and there the port uses translations of R's routines in doubles
# (RNmath._dnf, rmath_nmath.jl: dnbeta, dbeta, dbinom_raw, lbeta, dpois_raw) and adds in R's order: equal to R bit for
# bit (test/port/runtests_escalc_r2f_r.jl). On x86 a long double has 64 bits of significand, so R there adds more
# exactly than doubles can: R 4.6.1 on x86-64 Linux is 4.2e-11 from R on arm64 macOS in the R2F variance. Off arm64
# macOS the port keeps its earlier computation (Distributions' densities, sums in pairs), which is 1.3e-12 from R on
# x86-64 Linux; the translation in doubles would be 4.2e-11 from it. R's long double arithmetic is not reproduced.
const _ES_R_LDOUBLE_IS_DOUBLE = Sys.isapple() && Sys.ARCH === :aarch64
function _es_dnf(x, df1, df2, ncp)
    _ES_R_LDOUBLE_IS_DOUBLE && return RNmath._dnf(Float64(x), Float64(df1), Float64(df2), Float64(ncp))
    x < 0 && return 0.0
    if ncp == 0
        return pdf(FDist(df1, df2), x)
    end
    y = (df1 / df2) * x
    z = _es_dnbeta(y / (1 + y), df1 / 2, df2 / 2, ncp)
    return z * (df1 / df2) / (1 + y)^2
end

function _es_r2(c::_EsCtx, measure)
    r2i, mi, ni, fi, pi_ = (_es_gx(c, s) for s in (:r2i, :mi, :ni, :fi, :pi))
    _es_equal_len(r2i, mi, ni) || _fail(_ES_LEN)
    fi = _es_repl(fi, _es_convp2f(pi_, mi, _es_lift((n, m) -> n - m - 1, ni, mi)))
    r2i = _es_repl(r2i, _es_lift((m, f, n) -> m * f / (m * f + (n - m - 1)), mi, fi, ni))
    _es_all_spec(r2i, mi, ni) || _fail(_ES_NOINFO("r2i, mi, ni (and fi, pi)"))
    _es_setk!(c, length(r2i))
    r2i, mi, ni = (_es_sub(c, x) for x in (r2i, mi, ni))
    any(r -> r > 1 || r < 0, r2i) && _fail("One or more R^2 values are > 1 or < 0.")
    any(<=(0), ni) && _fail("One or more sample sizes are <= 0.")
    any(<=(0), mi) && _fail("One or more mi values are <= 0.")
    any(<=(0), ni .- mi .- 1) && _fail("One or more dfs are <= 0.")
    k = length(r2i)
    vt = _es_expvt(c, k)
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)
    if measure == "R2"
        yi = copy(r2i)
        mnwyi = _wmean(yi, ni)
        _es_vtok(vt, ("LS", "AV", "LS2", "AV2"), "For this outcome measure, 'vtype' must be either 'LS' or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = 4 * yi[i] * (1 - yi[i])^2 / ni[i])
            v == "AV" && (vi[i] = 4 * mnwyi * (1 - mnwyi)^2 / ni[i])
            v == "LS2" && (vi[i] = 4 * yi[i] * (1 - yi[i])^2 * (ni[i] - mi[i] - 1)^2 / ((ni[i]^2 - 1) * (ni[i] + 3)))
            v == "AV2" && (vi[i] = 4 * mnwyi * (1 - mnwyi)^2 * (ni[i] - mi[i] - 1)^2 / ((ni[i]^2 - 1) * (ni[i] + 3)))
        end
    end
    if measure == "ZR2"
        all(v -> !ismissing(v) && v == "LS", vt) || _fail("For this outcome measure, 'vtype' must be 'LS'.")
        yi = _es_rtoz.(sqrt.(r2i))
        vi = 1 ./ ni
    end
    if measure in ("R2F", "ZR2F")
        yi = copy(r2i)
        all(v -> !ismissing(v) && v == "LS", vt) || _fail("For this outcome measure, 'vtype' must be 'LS'.")
        R2s = _plot_seq(0.0001, 0.9999, 10^5)      # R: seq(0.0001, 0.9999, length=10^5); range() differs in the last bit of half the points
        dR = R2s[2] - R2s[1]
        nR = length(R2s)
        for i in 1:k
            (isnan(ni[i]) || isnan(mi[i]) || isnan(r2i[i])) && continue      # R: vi stays NA for a row with a missing input
            Fval = (ni[i] - mi[i] - 1) / mi[i] * r2i[i] / (1 - r2i[i])
            den = Vector{Float64}(undef, nR)
            for (j, R2) in enumerate(R2s)
                ncp = (mi[i] + ni[i] - mi[i]) * R2 / (1 - R2)
                den[j] = _es_dnf(Fval, mi[i], ni[i] - mi[i] - 1, ncp)
            end
            if !_ES_R_LDOUBLE_IS_DOUBLE       # R's sums run in extended precision here: the earlier computation
                den ./= sum(diff(R2s) .* (den[2:end] .+ den[1:end-1])) / 2
                vi[i] = sum(dR .* R2s.^2 .* den) - sum(dR .* R2s .* den)^2
                continue
            end
            # R's sum() adds from the first element on (Julia's sum() adds in pairs, which rounds differently); vi is the
            # difference of two moments, so the order of the additions shows in its last four digits
            tz = 0.0
            for j in 1:(nR - 1)
                tz += (R2s[j + 1] - R2s[j]) * (den[j + 1] + den[j])      # R: .trapezoid(R2s, denFval)
            end
            tz /= 2
            m1 = 0.0; m2 = 0.0
            for j in 1:nR
                dj = den[j] / tz
                m2 += dR * (R2s[j] * R2s[j]) * dj
                m1 += dR * R2s[j] * dj
            end
            vi[i] = m2 - m1 * m1
        end
    end
    if measure == "ZR2F"
        vi = vi ./ (1 .- yi.^2).^2
        yi = _es_rtoz.(sqrt.(r2i))
    end
    return (yi=yi, vi=vi, ni=copy(ni))
end

# ====================================================== single proportions

function _es_prop(c::_EsCtx, measure)
    xi, mi, ni = (_es_gx(c, s) for s in (:xi, :mi, :ni))
    _es_equal_len(xi, mi, ni) || _fail(_ES_LEN)
    ninc = _es_lift((n, x, m) -> _es_neq(n, x + m), ni, xi, mi)
    (ninc !== nothing && any(ninc)) && _fail("One or more 'ni' values are not equal to 'xi + mi'.")
    mi = _es_repl(mi, _es_lift(-, ni, xi))
    _es_all_spec(xi, mi) || _fail(_ES_NOINFO("xi, mi or xi, ni"))
    _es_setk!(c, length(xi))
    xi, mi = (_es_sub(c, x) for x in (xi, mi))
    ni = xi .+ mi
    any(xi .> ni) && _fail("One or more event counts are larger than the corresponding group sizes.")
    (any(<(0), xi) || any(<(0), mi)) && _fail("One or more counts are negative.")
    any(<=(0), ni) && _fail("One or more group sizes are <= 0.")
    ni_u = copy(ni)
    k = length(xi)
    vt = _es_expvt(c, k)
    xi_u, mi_u = copy(xi), copy(mi)
    cells = [xi, mi]
    _es_addto!(c, cells, [xi, mi])
    xi, mi = cells
    ni = xi .+ mi
    pri_u = xi_u ./ ni_u
    pri = xi ./ ni
    addyi, addvi = c.addyi, c.addvi
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)
    mnwpri = addvi ? _wmean(pri, ni) : _wmean(pri_u, ni_u)
    if measure == "PR"
        yi = addyi ? copy(pri) : copy(pri_u)
        _es_vtok(vt, ("LS", "UB", "AV"), "For this outcome measure, 'vtype' must be either 'LS', 'UB', or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = addvi ? pri[i]*(1-pri[i])/ni[i] : pri_u[i]*(1-pri_u[i])/ni_u[i])
            v == "UB" && (vi[i] = addvi ? pri[i]*(1-pri[i])/(ni[i]-1) : pri_u[i]*(1-pri_u[i])/(ni_u[i]-1))
            v == "AV" && (vi[i] = addvi ? mnwpri*(1-mnwpri)/ni[i] : mnwpri*(1-mnwpri)/ni_u[i])
        end
    end
    if measure == "PLN"
        yi = addyi ? _logw(pri) : _logw(pri_u)
        _es_vtok(vt, ("LS", "AV"), "For this outcome measure, 'vtype' must be either 'LS' or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = addvi ? 1/xi[i] - 1/ni[i] : 1/xi_u[i] - 1/ni_u[i])
            v == "AV" && (vi[i] = addvi ? 1/(mnwpri*ni[i]) - 1/ni[i] : 1/(mnwpri*ni_u[i]) - 1/ni_u[i])
        end
    end
    if measure == "PLO"
        yi = addyi ? _logw(pri ./ (1 .- pri)) : _logw(pri_u ./ (1 .- pri_u))
        _es_vtok(vt, ("LS", "AV"), "For this outcome measure, 'vtype' must be either 'LS' or 'AV'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = addvi ? 1/xi[i] + 1/mi[i] : 1/xi_u[i] + 1/mi_u[i])
            v == "AV" && (vi[i] = addvi ? 1/(mnwpri*ni[i]) + 1/((1-mnwpri)*ni[i]) : 1/(mnwpri*ni_u[i]) + 1/((1-mnwpri)*ni_u[i]))
        end
    end
    if measure == "PRZ"
        yi = _qnormw(pri)
        vi = 2*π .* pri .* (1 .- pri) .* exp.(yi.^2) ./ ni
    end
    if measure == "PAS"
        yi = _asinw(_sqrtw(pri))
        vi = 1 ./ (4 .* ni)
    end
    if measure == "PFT"
        yi = 1/2 .* (_asinw(_sqrtw(xi ./ (ni .+ 1))) .+ _asinw(_sqrtw((xi .+ 1) ./ (ni .+ 1))))
        vi = 1 ./ (4 .* ni .+ 2)
    end
    return (yi=yi, vi=vi, ni=ni_u)
end

# ====================================================== single-group person-time data

function _es_rate(c::_EsCtx, measure)
    xi, ti = (_es_gx(c, s) for s in (:xi, :ti))
    _es_all_spec(xi, ti) || _fail(_ES_NOINFO("xi, ti"))
    _es_equal_len(xi, ti) || _fail(_ES_LEN)
    _es_setk!(c, length(xi))
    xi, ti = (_es_sub(c, x) for x in (xi, ti))
    any(<(0), xi) && _fail("One or more counts are negative.")
    any(<=(0), ti) && _fail("One or more person-times are <= 0.")
    ni_u = copy(ti)
    k = length(xi)
    xi_u = copy(xi)
    cells = [xi]
    _es_addto!(c, cells, [xi])
    xi = cells[1]
    iri_u = xi_u ./ ti
    iri = xi ./ ti
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)
    if measure == "IR"
        yi = c.addyi ? copy(iri) : copy(iri_u)
        vi = c.addvi ? iri ./ ti : iri_u ./ ti
    end
    if measure == "IRLN"
        yi = c.addyi ? _logw(iri) : _logw(iri_u)
        vi = c.addvi ? 1 ./ xi : 1 ./ xi_u
    end
    if measure == "IRS"
        yi = c.addyi ? _sqrtw(iri) : _sqrtw(iri_u)
        vi = 1 ./ (4 .* ti)
    end
    if measure == "IRFT"
        yi = 1/2 .* (_sqrtw(iri) .+ _sqrtw(iri .+ 1 ./ ti))
        vi = 1 ./ (4 .* ti)
    end
    return (yi=yi, vi=vi, ni=ni_u)
end

# ====================================================== single-group means / SDs

function _es_mean(c::_EsCtx, measure)
    mi, sdi, ni, mini, maxi = (_es_gx(c, s) for s in (:mi, :sdi, :ni, :mini, :maxi))
    if measure in ("MN", "SMN", "MNLN", "CVLN")
        _es_all_spec(mi, sdi, ni) || _fail(_ES_NOINFO("mi, sdi, ni"))
        _es_equal_len(mi, sdi, ni) || _fail(_ES_LEN)
    end
    if measure == "POMPMN"
        _es_all_spec(mi, sdi, ni, mini, maxi) || _fail(_ES_NOINFO("mi, sdi, ni, mini, maxi"))
        _es_equal_len(mi, sdi, ni, mini, maxi) || _fail(_ES_LEN)
        mi = 100 .* (mi .- mini) ./ (maxi .- mini)
        sdi = 100 .* sdi ./ (maxi .- mini)
    end
    if measure == "SDLN"
        _es_all_spec(sdi, ni) || _fail(_ES_NOINFO("sdi, ni"))
        _es_equal_len(sdi, ni) || _fail(_ES_LEN)
    end
    _es_setk!(c, length(ni))
    mi, sdi, ni = (_es_sub(c, x) for x in (mi, sdi, ni))
    any(<(0), sdi) && _fail("One or more standard deviations are negative.")
    any(<=(0), ni) && _fail("One or more sample sizes are <= 0.")
    (measure in ("MNLN", "CVLN") && any(<(0), mi)) && _fail("One or more means are negative.")
    ni_u = copy(ni)
    k = length(ni)
    vt = _es_expvt(c, k)
    correct = c.correct
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)
    if measure in ("MN", "POMPMN")
        yi = copy(mi)
        sdpi = sqrt(_wmean(sdi.^2, ni .- 1))
        _es_vtok(vt, ("LS", "HO"), "For this outcome measure, 'vtype' must be either 'LS' or 'HO'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = sdi[i]^2 / ni[i])
            v == "HO" && (vi[i] = sdpi^2 / ni[i])
        end
    end
    if measure == "SMN"
        cmi = _cmicalc(ni .- 1, correct)
        yi = cmi .* mi ./ sdi
        vi = 1 ./ ni .+ yi.^2 ./ (2 .* ni)
    end
    if measure == "MNLN"
        yi = _logw(mi)
        vi = sdi.^2 ./ (ni .* mi.^2)
    end
    if measure == "SDLN"
        yi = correct ? _logw(sdi) .+ 1 ./ (2 .* (ni .- 1)) : _logw(sdi)
        vi = 1 ./ (2 .* (ni .- 1))
    end
    if measure == "CVLN"
        yi = correct ? _logw(sdi ./ mi) .+ 1 ./ (2 .* (ni .- 1)) : _logw(sdi ./ mi)
        vi = 1 ./ (2 .* (ni .- 1)) .+ sdi.^2 ./ (ni .* mi.^2)
    end
    return (yi=yi, vi=vi, ni=ni_u)
end


# ============================================================== dependent samples (raw / standardized mean change etc.)

function _es_change(c::_EsCtx, measure)
    m1i, m2i, sd1i, sd2i, ri, ni = (_es_gx(c, s) for s in (:m1i, :m2i, :sd1i, :sd2i, :ri, :ni))
    di, ti, pi_, mini, maxi = (_es_gx(c, s) for s in (:di, :ti, :pi, :mini, :maxi))
    if ri !== nothing && length(ri) == 1
        kk = _es_maxlen(m1i, m2i, sd1i, sd2i, ni, di, ti, pi_)
        ri = fill(ri[1], kk)
    end
    if measure in ("MC", "SMCRH", "SMCRP", "SMCRPH", "CLESCN", "AUCCN", "ROMC", "CVRC")
        _es_all_spec(m1i, m2i, sd1i, sd2i, ri, ni) || _fail(_ES_NOINFO("m1i, m2i, sd1i, sd2i, ni, ri"))
        _es_equal_len(m1i, m2i, sd1i, sd2i, ri, ni) || _fail(_ES_LEN)
    end
    if measure == "POMPMC"
        _es_all_spec(m1i, m2i, sd1i, sd2i, ni, ri, mini, maxi) || _fail(_ES_NOINFO("m1i, m2i, sd1i, sd2i, ni, mini, maxi"))
        _es_equal_len(m1i, m2i, sd1i, sd2i, ni, ri, mini, maxi) || _fail(_ES_LEN)
        m1i = 100 .* (m1i .- mini) ./ (maxi .- mini)
        m2i = 100 .* (m2i .- mini) ./ (maxi .- mini)
        sd1i = 100 .* sd1i ./ (maxi .- mini)
        sd2i = 100 .* sd2i ./ (maxi .- mini)
    end
    if measure == "SMCC"
        _es_equal_len(m1i, m2i, sd1i, sd2i, ri, ni, di, ti, pi_) || _fail(_ES_LEN)
        ti = _es_repl(ti, _es_convp2t(pi_, _es_lift(n -> n - 1, ni)))
        di = _es_repl(di, ni === nothing ? nothing : _es_tisqrt(ti, ni))
        if di !== nothing
            mask = .!isnan.(di)
            m1i = _es_setmask(m1i, mask, di)
            m2i = _es_setmask(m2i, mask, 0.0)
            sd1i = _es_setmask(sd1i, mask, 1.0)
            sd2i = _es_setmask(sd2i, mask, 1.0)
            ri = _es_setmask(ri, mask, 0.5)
        end
        _es_all_spec(m1i, m2i, sd1i, sd2i, ri, ni) || _fail(_ES_NOINFO("m1i, m2i, sd1i, sd2i, ni, ri (and di, ti, pi)"))
    end
    if measure == "SMCR"
        _es_all_spec(m1i, m2i, sd1i, ri, ni) || _fail(_ES_NOINFO("m1i, m2i, sd1i, ni, ri"))
        _es_equal_len(m1i, m2i, sd1i, ri, ni) || _fail(_ES_LEN)
    end
    if measure == "VRC"
        _es_all_spec(sd1i, sd2i, ri, ni) || _fail(_ES_NOINFO("sd1i, sd2i, ni, ri"))
        _es_equal_len(sd1i, sd2i, ri, ni) || _fail(_ES_LEN)
    end
    _es_setk!(c, length(ni))
    m1i, m2i, sd1i, sd2i, ni, ri = (_es_sub(c, x) for x in (m1i, m2i, sd1i, sd2i, ni, ri))
    if measure in ("MC", "POMPMC", "SMCC", "SMCRH", "SMCRP", "SMCRPH", "CLESCN", "AUCCN", "ROMC", "VRC", "CVRC")
        ((sd1i !== nothing && any(<(0), sd1i)) || (sd2i !== nothing && any(<(0), sd2i))) &&
            _fail("One or more standard deviations are negative.")
    end
    (measure == "SMCR" && any(<(0), sd1i)) && _fail("One or more standard deviations are negative.")
    any(r -> abs(r) > 1, ri) && _fail("One or more correlations are > 1 or < -1.")
    any(<=(0), ni) && _fail("One or more sample sizes are <= 0.")
    ni_u = copy(ni)
    k = length(ni)
    vt = _es_expvt(c, k)
    correct = c.correct
    mi = ni .- 1
    sddiffi = sd2i === nothing ? nothing : _sqrtw(sd1i.^2 .+ sd2i.^2 .- 2 .* ri .* sd1i .* sd2i)
    sdpi = sd2i === nothing ? nothing : _sqrtw((sd1i.^2 .+ sd2i.^2) ./ 2)
    yi = fill(_ES_NA, k); vi = fill(_ES_NA, k)

    if measure in ("MC", "POMPMC")
        yi = m1i .- m2i
        vi = sddiffi.^2 ./ ni
    end

    if measure == "SMCC"
        cmi = _cmicalc(mi, correct)
        di = (m1i .- m2i) ./ sddiffi
        yi = cmi .* di
        _es_vtok(vt, ("LS", "LS2", "UB", "H0"), "For this outcome measure, 'vtype' must be either 'LS', 'LS2', 'UB', or 'H0'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = 1/ni[i] + yi[i]^2 / (2*ni[i]))
            v == "LS2" && (vi[i] = cmi[i]^2 * (1/ni[i] + di[i]^2 / (2*ni[i])))
            v == "UB" && (vi[i] = 1/ni[i] + (1 - (mi[i]-2)/(mi[i]*cmi[i]^2)) * yi[i]^2)
            v == "H0" && (vi[i] = mi[i] > 2 ? cmi[i]^2 / ni[i] * mi[i] / (mi[i] - 2) : _ES_NA)
        end
    end

    if measure == "SMCR"
        cmi = _cmicalc(mi, correct)
        di = (m1i .- m2i) ./ sd1i
        yi = cmi .* di
        _es_vtok(vt, ("LS", "LS2", "UB", "H0"), "For this outcome measure, 'vtype' must be either 'LS', 'LS2', 'UB', or 'H0'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = 2*(1-ri[i])/ni[i] + yi[i]^2 / (2*ni[i]))
            v == "LS2" && (vi[i] = cmi[i]^2 * (2*(1-ri[i])/ni[i] + di[i]^2 / (2*ni[i])))
            if v == "UB"
                rui = ri[i] * _Fcalc(1/2, 1/2, (ni[i]-2)/2, 1-ri[i]^2, ri[i]^2)
                vi[i] = 2*(1-rui)/ni[i] + (1 - (mi[i]-2)/(mi[i]*cmi[i]^2)) * yi[i]^2
            end
            if v == "H0"
                rui = ri[i] * _Fcalc(1/2, 1/2, (ni[i]-2)/2, 1-ri[i]^2, ri[i]^2)
                vi[i] = mi[i] > 2 ? cmi[i]^2 * 2*(1-rui) / ni[i] * mi[i] / (mi[i] - 2) : _ES_NA
            end
        end
    end

    if measure == "SMCRH"
        cmi = _cmicalc(mi, correct)
        di = (m1i .- m2i) ./ sd1i
        yi = cmi .* di
        _es_vtok(vt, ("LS", "LS2"), "For this outcome measure, 'vtype' must be either 'LS' or 'LS2'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = sddiffi[i]^2/(sd1i[i]^2*(ni[i]-1)) + yi[i]^2 / (2*(ni[i]-1)))
            v == "LS2" && (vi[i] = sddiffi[i]^2/(sd1i[i]^2*ni[i]) + yi[i]^2 / (2*ni[i]))
        end
    end

    if measure == "SMCRP"
        mi = 2 .* (ni .- 1) ./ (1 .+ ri.^2)
        cmi = _cmicalc(mi, correct)
        di = (m1i .- m2i) ./ sdpi
        yi = cmi .* di
        _es_vtok(vt, ("LS",), "For this outcome measure, 'vtype' must be 'LS'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = 2 * (1-ri[i]) / ni[i] + yi[i]^2 * (1 + ri[i]^2) / (4*ni[i]))
        end
    end

    if measure == "SMCRPH"
        mi = 2 .* (ni .- 1) ./ (1 .+ ri.^2)
        cmi = _cmicalc(mi, correct)
        di = (m1i .- m2i) ./ sdpi
        yi = cmi .* di
        _es_vtok(vt, ("LS", "LS2"), "For this outcome measure, 'vtype' must be 'LS' or 'LS2'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = sddiffi[i]^2 / (sdpi[i]^2 * (ni[i]-1)) + yi[i]^2 * (sd1i[i]^4 + sd2i[i]^4 + 2*ri[i]^2*sd1i[i]^2*sd2i[i]^2) / (8 * sdpi[i]^4 * (ni[i]-1)))
            v == "LS2" && (vi[i] = sddiffi[i]^2 / (sdpi[i]^2 * ni[i]) + yi[i]^2 * (sd1i[i]^4 + sd2i[i]^4 + 2*ri[i]^2*sd1i[i]^2*sd2i[i]^2) / (8 * sdpi[i]^4 * ni[i]))
        end
    end

    if measure in ("CLESCN", "AUCCN")
        di = (m1i .- m2i) ./ sdpi
        yi = [cdf(Normal(), d / sqrt(2)) for d in di]
        vi = exp.(-di.^2 ./ 2) ./ (4*π) .* (sddiffi.^2 ./ (sdpi.^2 .* (ni .- 1)) .+ di.^2 .* (sd1i.^4 .+ sd2i.^4 .+ 2 .* ri.^2 .* sd1i.^2 .* sd2i.^2) ./ (8 .* sdpi.^4 .* (ni .- 1)))
    end

    if measure == "ROMC"
        yi = correct ? _logw(m1i ./ m2i) .+ 1/2 .* (sd1i.^2 ./ (ni .* m1i.^2) .- sd2i.^2 ./ (ni .* m2i.^2)) : _logw(m1i ./ m2i)
        _es_vtok(vt, ("LS", "LS2"), "For this outcome measure, 'vtype' must be either 'LS' or 'LS2'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = sd1i[i]^2 / (ni[i]*m1i[i]^2) + sd2i[i]^2 / (ni[i]*m2i[i]^2) - 2*ri[i]*sd1i[i]*sd2i[i]/(m1i[i]*m2i[i]*ni[i]))
            v == "LS2" && (vi[i] = sd1i[i]^2 / (ni[i]*m1i[i]^2) + sd2i[i]^2 / (ni[i]*m2i[i]^2) - 2*ri[i]*sd1i[i]*sd2i[i]/(m1i[i]*m2i[i]*ni[i]) +
                                   sd1i[i]^4/(2*ni[i]^2*m1i[i]^4) + sd2i[i]^4/(2*ni[i]^2*m2i[i]^4) - ri[i]^2*sd1i[i]^2*sd2i[i]^2/(ni[i]^2*m1i[i]^2*m2i[i]^2))
        end
    end

    if measure == "VRC"
        yi = _logw(sd1i ./ sd2i)
        _es_vtok(vt, ("LS", "LS2"), "For this outcome measure, 'vtype' must be either 'LS' or 'LS2'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = (1-ri[i]^2) / (ni[i]-1))
            v == "LS2" && (vi[i] = (1-ri[i]^2) / (ni[i]-1) + (1-ri[i]^4) / (ni[i]-1)^2)
        end
    end

    if measure == "CVRC"
        yi = correct ? _logw(sd1i ./ m1i) .- _logw(sd2i ./ m2i) .+ 1/2 .* (sd2i.^2 ./ (ni .* m2i.^2) .- sd1i.^2 ./ (ni .* m1i.^2)) :
                       _logw(sd1i ./ m1i) .- _logw(sd2i ./ m2i)
        _es_vtok(vt, ("LS", "LS2"), "For this outcome measure, 'vtype' must be either 'LS' or 'LS2'.")
        for i in 1:k
            v = _es_vtget(vt, i)
            v == "LS" && (vi[i] = sd1i[i]^2 / (ni[i]*m1i[i]^2) + sd2i[i]^2 / (ni[i]*m2i[i]^2) - 2*ri[i]*sd1i[i]*sd2i[i]/(m1i[i]*m2i[i]*ni[i]) + (1-ri[i]^2) / (ni[i]-1))
            v == "LS2" && (vi[i] = sd1i[i]^2 / (ni[i]*m1i[i]^2) + sd2i[i]^2 / (ni[i]*m2i[i]^2) - 2*ri[i]*sd1i[i]*sd2i[i]/(m1i[i]*m2i[i]*ni[i]) +
                                   sd1i[i]^4/(2*ni[i]^2*m1i[i]^4) + sd2i[i]^4/(2*ni[i]^2*m2i[i]^4) - ri[i]^2*sd1i[i]^2*sd2i[i]^2/(ni[i]^2*m1i[i]^2*m2i[i]^2) +
                                   (1-ri[i]^2) / (ni[i]-1) + (1-ri[i]^4) / (ni[i]-1)^2)
        end
    end
    return (yi=yi, vi=vi, ni=ni_u)
end

# ============================================================== reliability (alpha), REH

function _es_alpha(c::_EsCtx, measure)
    ai, mi, ni = (_es_gx(c, s) for s in (:ai, :mi, :ni))
    _es_all_spec(ai, mi, ni) || _fail(_ES_NOINFO("ai, mi, ni"))
    _es_equal_len(ai, mi, ni) || _fail(_ES_LEN)
    _es_setk!(c, length(ai))
    ai, mi, ni = (_es_sub(c, x) for x in (ai, mi, ni))
    any(>(1), ai) && _fail("One or more alpha values are > 1.")
    any(<(2), mi) && _fail("One or more mi values are < 2.")
    any(<=(0), ni) && _fail("One or more sample sizes are <= 0.")
    ni_u = copy(ni)
    yi = fill(_ES_NA, length(ai)); vi = fill(_ES_NA, length(ai))
    if measure == "ARAW"
        yi = copy(ai)
        vi = 2 .* mi .* (1 .- ai).^2 ./ ((mi .- 1) .* (ni .- 2))
    end
    if measure == "AHW"
        yi = 1 .- _es_rpow.(1 .- ai, 1/3)
        vi = 18 .* mi .* (ni .- 1) .* _es_rpow.(1 .- ai, 2/3) ./ ((mi .- 1) .* (9 .* ni .- 11).^2)
    end
    if measure == "ABT"
        yi = -_logw(1 .- ai)
        vi = 2 .* mi ./ ((mi .- 1) .* (ni .- 2))
    end
    return (yi=yi, vi=vi, ni=ni_u)
end

function _es_reh(c::_EsCtx, measure)
    ai, bi, ci = (_es_gx(c, s) for s in (:ai, :bi, :ci))
    _es_all_spec(ai, bi, ci) || _fail(_ES_NOINFO("ai, bi, ci"))
    _es_equal_len(ai, bi, ci) || _fail(_ES_LEN)
    _es_setk!(c, length(ai))
    ai, bi, ci = (_es_sub(c, x) for x in (ai, bi, ci))
    (any(<(0), ai) || any(<(0), bi) || any(<(0), ci)) && _fail("One or more group sizes are negative.")
    ni = ai .+ bi .+ ci
    p0i = ai ./ ni; p1i = bi ./ ni; p2i = ci ./ ni
    yi = _logw(p1i) .- _logw(2 .* _sqrtw(p0i .* p2i))
    vi = ((1 .- p1i) ./ (4 .* p0i .* p2i) .+ 1 ./ p1i) ./ ni
    return (yi=yi, vi=vi, ni=copy(ni))
end


const _MEASURES_R = Set(["RR","OR","PETO","RD","AS","PHI","ZPHI","YUQ","YUY","RTET","ZTET","PBIT","OR2D","OR2DN","OR2DL",
    "MPRD","MPRR","MPOR","MPORC","MPPETO","MPORM","IRR","IRD","IRSD","MD","POMPMD","SMD","SMDH","SMD1","SMD1H","ROM","VR","CVR",
    "RPB","ZPB","RBIS","ZBIS","D2OR","D2ORN","D2ORL","COR","UCOR","ZCOR","PCOR","ZPCOR","SPCOR","ZSPCOR","R2","ZR2","R2F","ZR2F",
    "PR","PLN","PLO","PRZ","PAS","PFT","IR","IRLN","IRS","IRFT","MN","POMPMN","SMN","MNLN","SDLN","CVLN",
    "MC","POMPMC","SMCC","SMCR","SMCRH","SMCRP","SMCRPH","CLESCN","AUCCN","ROMC","VRC","CVRC","ARAW","AHW","ABT",
    "REH","CLES","CLESN","AUC","AUCN","HR","HD","GEN"])

# ====================================================================== data frame helpers

_es_isstr(x) = x isa AbstractString
_es_tovalues(v::AbstractVector{<:Real}) = Union{Missing,Float64}[float(x) for x in v]

"""`es_frame(data)`: convert a `NamedTuple`/`Dict` of columns (or an `Escalc`) to an [`EsFrame`](@ref) (R: `data.frame(data)`)."""
es_frame(f::EsFrame) = f
_es_colv(v) = v isa EsFactor ? v : collect(v)      # a factor column stays a factor (R: data.frame() keeps it)
function es_frame(d::NamedTuple)
    EsFrame(EsCol[EsCol(String(k), _es_colv(v)) for (k, v) in pairs(d)])
end
function es_frame(d::AbstractDict)
    EsFrame(EsCol[EsCol(String(k), _es_colv(v)) for (k, v) in d])
end
# a DataFrame or any other Tables.jl table
function es_frame(d)
    (!(d isa AbstractArray) && Tables.istable(d)) ||
        throw(ArgumentError("Unsupported 'data' argument (use a NamedTuple, a Dict, an escalc() result or a table of columns)."))
    return es_frame(_table_columns(d))
end

# Tables.columntable(), except that a DataFrame column with the column metadata "levels" (a factor in R, as stored by
# load_dataset()) comes back as a factor with that level order. The metadata is disregarded when the column holds a
# value that is not one of the levels.
function _table_columns(d)
    nt = Tables.columntable(d)
    d isa DataFrames.AbstractDataFrame || return nt
    cols = map(keys(nt)) do nm
        col = nt[nm]
        "levels" in DataFrames.colmetadatakeys(d, nm) || return col
        lv = String[string(l) for l in DataFrames.colmetadata(d, nm, "levels")]
        all(x -> ismissing(x) || (x isa AbstractString && x in lv), col) || return col
        ordered = "ordered" in DataFrames.colmetadatakeys(d, nm) && DataFrames.colmetadata(d, nm, "ordered") === true
        return EsFactor(lv, Union{Missing,String}[ismissing(x) ? missing : String(x) for x in col], ordered)
    end
    return NamedTuple{keys(nt)}(cols)
end
function es_frame(x::Escalc)
    x.frame !== nothing && return x.frame
    cols = EsCol[]
    if x.data !== nothing
        for (k, v) in pairs(x.data)
            push!(cols, EsCol(String(k), collect(v)))
        end
    end
    push!(cols, EsCol("yi", collect(x.yi), Pair{String,Any}["measure" => x.measure]))
    push!(cols, EsCol("vi", collect(x.vi)))
    EsFrame(cols; attrs=Pair{String,Any}["yi.names" => ["yi"], "vi.names" => ["vi"]])
end

# R: conv.wald(), conv.2x2(), to.long(), to.wide() ... return data frames, which every function with a 'data' argument reads.
# Here these are HelperFrame and RFrame objects; their factor columns become factor columns of the EsFrame. to_long() can return two
# columns 'study', which R's data.frame() names 'study' and 'study.1'.
_es_framecol(v) = v isa Union{HFactor,Reshape.RFactor} ?
    EsFactor(v.levels, Union{Missing,String}[ismissing(c) ? missing : v.levels[c] for c in v.codes]) : _es_colv(v)
es_frame(d::HelperFrame) =
    EsFrame(EsCol[EsCol(n, _es_framecol(v), Pair{String,Any}[k => deepcopy(a[k]) for k in sort!(collect(keys(a)))]) for (n, v, a) in zip(d.names, d.cols, d.colattrs)];
            rownames=d.rownames, rn_int=d.rownames === nothing, attrs=Pair{String,Any}[k => deepcopy(d.attrs[k]) for k in sort!(collect(keys(d.attrs)))])
es_frame(d::Reshape.RFrame) =
    EsFrame(EsCol[EsCol(n, _es_framecol(v)) for (n, v) in zip(Reshape._make_unique(d.names), d.columns)]; rownames=d.rownames,
            rn_int=all(s -> occursin(r"^[0-9]+$", s), d.rownames))
# and the reverse: to_long(), to_wide(), rcalc() and contrmat() read an escalc() or conv_*() result as their data
_rf_col(v) = v isa EsFactor ? Reshape.RFactor(v.levels, Union{Missing,Int}[ismissing(e) ? missing : findfirst(==(e), v.levels) for e in v.vals]) : Reshape._normcol(v)
Reshape._as_frame(d::EsFrame) = Reshape.RFrame(String[c.name for c in d.cols], Any[_rf_col(c.v) for c in d.cols], String.(d.rownames))
Reshape._as_frame(d::Union{Escalc,HelperFrame}) = Reshape._as_frame(es_frame(d))
# a HelperFrame of R's class "escalc" (the conv_*() results with effect sizes) as the Escalc object it stands for
function _hf_escalc(d::HelperFrame)
    "escalc" in d.cls || throw(ArgumentError("The data frame is not an escalc object."))
    f = es_frame(d)
    yn = first(d.attrs["yi.names"]); vn = first(d.attrs["vi.names"])
    m = get(colattr(d, yn), "measure", "GEN")
    fl(v) = Union{Missing,Float64}[ismissing(a) ? missing : Float64(a) for a in v]
    return copy(Escalc(String(m isa AbstractVector ? first(m) : m), (;), fl(f[yn]), fl(f[vn]), nothing, f))
end
Base.summary(d::HelperFrame; kwargs...) = summary(_hf_escalc(d); kwargs...)
# x$name and names(x) of R
Base.names(d::HelperFrame) = copy(d.names)
Base.haskey(d::HelperFrame, name::Union{Symbol,AbstractString}) = String(name) in d.names
# x$yi keeps the attributes measure, slab and ni, as a column of an escalc() result does
function _hf_col(d::HelperFrame, nm)
    v = getcol(d, nm); a = colattr(d, nm)
    return isempty(a) || !(v isa Vector) ? v : EscalcMethods.ECol(v, copy(a))
end
Base.getindex(d::HelperFrame, name::Union{Symbol,AbstractString}) = haskey(d, name) ? _hf_col(d, String(name)) : throw(KeyError(name))
Base.setproperty!(d::HelperFrame, s::Symbol, v) =
    hasfield(HelperFrame, s) ? setfield!(d, s, convert(fieldtype(HelperFrame, s), v)) : (setcol!(d, String(s), v); v)
for T in (:HelperFrame, :(Reshape.RFrame))
    @eval Base.getproperty(d::$T, s::Symbol) = hasfield($T, s) || !(String(s) in getfield(d, :names)) ? getfield(d, s) : d[s]
    @eval Base.propertynames(d::$T, private::Bool=false) = Tuple(unique!(Symbol[Symbol.(getfield(d, :names)); fieldnames($T)...]))
end

_es_nrow(f::EsFrame) = size(f)[1]

# `x[subset, , drop = FALSE]` on a data frame (row names kept); column attributes kept only for `escalc` objects
function _es_rowsub(f::EsFrame, mask::AbstractVector{Bool})
    isesc = _es_eattr(f.attrs, "yi.names") !== nothing
    cols = EsCol[]
    for c in f.cols
        at = Pair{String,Any}[]
        if isesc
            for (k, v) in c.attrs
                push!(at, k => (v isa AbstractVector && length(v) == length(mask) ? v[mask] : v))
            end
        end
        push!(cols, EsCol(c.name, c.v[mask], at))
    end
    EsFrame(cols, f.rownames[mask], f.rn_int, copy(f.attrs), f.rn_int)
end

# dat[[name]][mask] <- vals  (the column is created, NA elsewhere, when it does not exist yet)
function _es_assign_col!(dat::EsFrame, name::String, mask::AbstractVector{Bool}, vals)
    n = length(mask)
    pos = findfirst(c -> c.name == name, dat.cols)
    if pos === nothing
        v = (vals isa AbstractString || vals isa AbstractVector{<:AbstractString}) ? Union{Missing,String}[missing for _ in 1:n] : Union{Missing,Float64}[missing for _ in 1:n]
        at = Pair{String,Any}[]
    else
        old = dat.cols[pos]
        at = copy(old.attrs)
        if vals isa AbstractVector{<:AbstractString} || (vals isa AbstractString)
            v = Union{Missing,String}[ismissing(x) ? missing : string(x) for x in old.v]
        else
            v = Union{Missing,Float64}[(ismissing(x) || (x isa Number && isnan(x))) ? missing : float(x) for x in old.v]
        end
    end
    idx = findall(mask)
    for (j, i) in enumerate(idx)
        x = vals isa AbstractVector ? vals[i] : vals
        v[i] = (x isa Number && isnan(x)) ? missing : (x isa Number ? float(x) : x)
    end
    newcol = EsCol(name, v, at)
    if pos === nothing
        push!(dat.cols, newcol)
    else
        dat.cols[pos] = newcol
    end
    nothing
end

function _es_setattr!(dat::EsFrame, name::String, key::String, val)
    pos = findfirst(c -> c.name == name, dat.cols)
    _es_eattr!(dat.cols[pos].attrs, key, val)
    nothing
end

function _es_union(a::String, b)
    b === nothing && return [a]
    out = String[a]
    for x in b
        x in out || push!(out, x)
    end
    out
end

# ====================================================================== escalc

const _ES_COLARGS = (:ai, :bi, :ci, :di, :n1i, :n2i, :x1i, :x2i, :t1i, :t2i, :m1i, :m2i, :sd1i, :sd2i, :xi, :mi, :ri, :ti,
                     :fi, :pi, :sdi, :r2i, :mini, :maxi, :ni)

const _ES_DEFAULT_ADD0 = ("AS", "PHI", "ZPHI", "RTET", "ZTET", "IRSD", "PAS", "PFT", "IRS", "IRFT")

"""
    escalc(measure=nothing; ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, m1i, m2i, sd1i, sd2i, xi, mi, ri, ti, fi, pi,
           sdi, r2i, mini, maxi, ni, yi, vi, sei, data, slab, flip, subset, include, add, to="only0", drop00=false,
           vtype="LS", correct=true, cutoff, var_names=["yi","vi"], add_measure=false, append=true, replace=true,
           digits, addyi, addvi, onlyo1)

Translation of metafor's `escalc()` (all 90 `measure` codes and `"GEN"`). Arguments mirror R's (`var.names` is `var_names`,
`add.measure` is `add_measure`). Vector arguments may contain `missing`; a `Symbol` value names a column of `data`.
`add = nothing` selects R's default (1/2, or 0 for AS, PHI, ZPHI, RTET, ZTET, IRSD, PAS, PFT, IRS, IRFT).
Returns an [`Escalc`](@ref); its `frame` field is the full R data frame (with the `ni`, `slab` and `measure` column
attributes, row names, `digits`, `yi.names`, `vi.names`).
"""
struct _NoMeasure end   # R's missing(measure): an omitted argument, told apart from an explicit measure = NULL (`nothing`)
function escalc(measure=_NoMeasure(); yi=nothing, vi=nothing, sei=nothing, data=nothing, slab=nothing, flip=nothing,
                subset=nothing, include=nothing, add=nothing, to="only0", drop00=false, vtype="LS", correct=true,
                cutoff=nothing, var_names=["yi", "vi"], add_measure=false, append=true, replace=true, digits=nothing,
                addyi=nothing, addvi=nothing, onlyo1=nothing, kwargs...)
    args = Dict{Symbol,Any}()
    extra = Symbol[]
    for (k, v) in kwargs
        if k in _ES_COLARGS
            args[k] = v
        elseif k in (:formula, :weights)
            _fail("The 'formula interface' to escalc() has been deprecated.")
        else
            push!(extra, k)
        end
    end
    (measure isa _NoMeasure && yi === nothing) &&
        _fail("Must specify an effect size or outcome measure via the 'measure' argument.")
    (yi !== nothing && measure isa _NoMeasure) && (measure = "GEN")
    measure isa AbstractString || _fail("The 'measure' argument must be a character string.")
    measure = String(measure)
    measure in _MEASURES_R || _fail("Unknown 'measure' specified.")
    (to isa AbstractString && to in ("all", "only0", "if0all", "none")) || _fail("Unknown 'to' argument specified.")
    (drop00 isa Bool) || _fail("Unknown 'drop00' argument specified.")
    vts = vtype isa AbstractString || ismissing(vtype) ? Any[vtype] : Any[v for v in vtype]
    all(v -> !ismissing(v) && v in _ES_VTYPES_ALL, vts) || _fail("Unknown 'vtype' argument specified.")
    vn = String[String(v) for v in (var_names isa AbstractString ? [var_names] : var_names)]
    if add_measure
        length(vn) == 2 && push!(vn, "measure")
        length(vn) == 3 || _fail("Argument 'var.names' must be of length 2 or 3.")
        if vn != _es_make_names(vn; unique=true)
            vn = _es_make_names(vn; unique=true)
            @warn "Argument 'var.names' does not contain syntactically valid variable names.\nVariable names adjusted to: var.names = c('$(vn[1])','$(vn[2])','$(vn[3])')."
        end
    else
        length(vn) == 3 && (vn = vn[1:2])
        length(vn) == 2 || _fail("Argument 'var.names' must be of length 2.")
        if vn != _es_make_names(vn; unique=true)
            vn = _es_make_names(vn; unique=true)
            @warn "Argument 'var.names' does not contain syntactically valid variable names.\nVariable names adjusted to: var.names = c('$(vn[1])','$(vn[2])')."
        end
    end
    for k in extra
        @warn "Extra argument ('$(k)') disregarded."
    end
    ddd = (onlyo1=onlyo1, addyi=addyi, addvi=addvi)
    _on = onlyo1 === nothing ? false : onlyo1 === true
    _ay = addyi === nothing ? true : addyi === true
    _av = addvi === nothing ? true : addvi === true
    dig = _es_set_digits(digits)

    has_data = data !== nothing
    dframe = has_data ? es_frame(data) : nothing
    slab = _es_resolve("slab", slab, dframe)
    subset = _es_resolve("subset", subset, dframe)
    include = _es_resolve("include", include, dframe)
    yi = _es_resolve("yi", yi, dframe)
    yi_slab = nothing
    if yi isa EsCol                                  # a column that carries a `slab` attribute (R: attributes(yi)$slab)
        yi_slab = eattr(yi, "slab")
        yi = yi.v
    end
    flip = _es_resolve("flip", flip, dframe)

    addv = add === nothing ? (measure in _ES_DEFAULT_ADD0 ? [0.0] : [0.5]) : Float64[ismissing(x) ? _ES_NA : float(x) for x in (add isa Union{Number,Missing} ? [add] : add)]
    (measure in ("ROM", "VR", "CVR", "SDLN", "CVLN", "ROMC", "CVRC") && !(correct isa Bool)) &&
        _fail("Argument 'correct' must be a logical for this measure.")

    ctx = _EsCtx(args, dframe, subset, nothing, 0, to, addv, drop00, vts, correct, _on, _ay, _av)
    local res
    ni_u = nothing
    k_all = 0
    if yi === nothing
        res = if measure in ("RR","OR","PETO","RD","AS","PHI","ZPHI","YUQ","YUY","RTET","ZTET","PBIT","OR2D","OR2DN","OR2DL","MPRD","MPRR","MPOR","MPORC","MPPETO","MPORM")
            _es_binary(ctx, measure)
        elseif measure in ("IRR", "IRD", "IRSD")
            _es_irr(ctx, measure)
        elseif measure in ("MD","POMPMD","SMD","SMDH","SMD1","SMD1H","ROM","RPB","ZPB","RBIS","ZBIS","D2OR","D2ORN","D2ORL","VR","CVR")
            _es_cont2(ctx, measure)
        elseif measure in ("CLES", "AUC")
            _es_cles(ctx, measure)
        elseif measure in ("CLESN", "AUCN")
            _es_clesn(ctx, measure)
        elseif measure in ("COR", "UCOR", "ZCOR")
            _es_cor(ctx, measure)
        elseif measure in ("PCOR", "ZPCOR", "SPCOR", "ZSPCOR")
            _es_pcor(ctx, measure)
        elseif measure in ("R2", "ZR2", "R2F", "ZR2F")
            _es_r2(ctx, measure)
        elseif measure in ("PR", "PLN", "PLO", "PRZ", "PAS", "PFT")
            _es_prop(ctx, measure)
        elseif measure in ("IR", "IRLN", "IRS", "IRFT")
            _es_rate(ctx, measure)
        elseif measure in ("MN", "POMPMN", "SMN", "MNLN", "SDLN", "CVLN")
            _es_mean(ctx, measure)
        elseif measure in ("MC","POMPMC","SMCC","SMCR","SMCRH","SMCRP","SMCRPH","CLESCN","AUCCN","ROMC","VRC","CVRC")
            _es_change(ctx, measure)
        elseif measure in ("ARAW", "AHW", "ABT")
            _es_alpha(ctx, measure)
        elseif measure == "REH"
            _es_reh(ctx, measure)
        else
            _fail("argument \"vi\" is missing, with no default")
        end
        yi_v, vi_v, ni_u = res.yi, res.vi, res.ni
        k_all = ctx.k_all
    else
        _es_isnumeric(yi isa AbstractVector ? yi : [yi]) || _fail("The object/variable specified for the 'yi' argument is not numeric.")
        yi_v = _es_num("yi", yi)
        vi_a = _es_gx_named("vi", vi, dframe)
        sei_a = _es_gx_named("sei", sei, dframe)
        ni_a = _es_gx(ctx, :ni)
        if vi_a === nothing
            sei_a === nothing && _fail("Must specify the 'vi' or 'sei' argument.")
            vi_a = sei_a .^ 2
        end
        _es_equal_len(yi_v, vi_a, ni_a) || _fail(_ES_LEN)
        k_all = length(yi_v)
        if slab === nothing && yi_slab !== nothing && length(yi_slab) == k_all
            slab = yi_slab
        end
        if subset !== nothing
            ctx.ss = _es_chksubset(subset, k_all, "subset")
            yi_v = yi_v[ctx.ss]
            vi_a = vi_a[ctx.ss]
            ni_a = ni_a === nothing ? nothing : ni_a[ctx.ss]
        end
        vi_v = copy(vi_a)
        ni_u = ni_a
    end
    ss = ctx.ss
    k = length(yi_v)
    yi_v = copy(yi_v); vi_v = copy(vi_v)

    isinf_ = [isinf(yi_v[i]) || isinf(vi_v[i]) for i in 1:k]
    if any(isinf_)
        @warn "Some 'yi' and/or 'vi' values equal to +-Inf. Recoded to NAs."
        yi_v[isinf_] .= _ES_NA
        vi_v[isinf_] .= _ES_NA
    end
    nanr = [_es_isnan_r(yi_v[i]) || _es_isnan_r(vi_v[i]) for i in 1:k]
    yi_v[nanr] .= _ES_NA
    vi_v[nanr] .= _ES_NA
    _es_chkyisize(yi_v, measure, cutoff)
    for i in 1:k
        (!isnan(vi_v[i]) && vi_v[i] < 0) && (vi_v[i] = _ES_NA)
    end

    if slab !== nothing
        sl = slab isa EsFactor ? Union{Missing,String}[x for x in slab.vals] : (slab isa AbstractVector ? collect(slab) : [slab])
        length(sl) != k_all && _fail("Length of the 'slab' argument ($(length(sl))) does not correspond to the size of the dataset ($k_all).")
        ss !== nothing && (sl = sl[ss])
        any(x -> ismissing(x) || (x isa AbstractFloat && isnan(x)), sl) && _fail("NAs in study labels.")
        if length(unique(sl)) < length(sl)
            sl = _es_make_unique(String[_slabtext(x) for x in sl])
        end
        slab = sl
    end

    (include === nothing && k_all == 0) && _fail("Argument 'include' is of length 0.")     # R: rep(TRUE, 0) goes through .chksubset()
    incl = include === nothing ? trues(k_all) : _es_chksubset(include, k_all, "include"; stoponk0=false)
    ss === nothing && (ss = trues(k_all))
    incl = incl[ss]

    if flip === nothing
        fl = ones(k_all)
    else
        fv = flip isa AbstractVector ? collect(flip) : [flip]
        if all(x -> ismissing(x) || x isa Bool, fv)
            length(fv) == 1 && (fv = fill(fv[1], k_all))
            fl = Float64[(!ismissing(x) && x === true) ? -1.0 : 1.0 for x in fv]
        else
            fl = Float64[ismissing(x) ? NaN : float(x) for x in fv]
        end
    end
    length(fl) != k_all && _fail("Length of the 'flip' argument ($(length(fl))) does not correspond to the size of the dataset ($k_all).")
    fl = fl[ss]
    for i in 1:k
        if incl[i]
            yi_v[i] = fl[i] * yi_v[i]
            vi_v[i] = fl[i]^2 * vi_v[i]
        end
    end

    vn1, vn2 = vn[1], vn[2]
    attrs_in = has_data ? dframe.attrs : Pair{String,Any}[]
    if has_data && any(!, ss)
        dframe = _es_rowsub(dframe, ss)
    end
    local dat::EsFrame
    if has_data && append
        dat = EsFrame(EsCol[EsCol(c.name, copy(c.v), Pair{String,Any}[k => v isa AbstractArray ? copy(v) : v for (k, v) in c.attrs]) for c in dframe.cols], copy(dframe.rownames), dframe.rn_int, Pair{String,Any}[], dframe.rn_explicit)
        has(nm) = any(c -> c.name == nm, dat.cols)
        colv(nm) = dat.cols[findfirst(c -> c.name == nm, dat.cols)].v
        yi_rep = (replace || !has(vn1)) ? trues(k) : Bool[ismissing(x) || (x isa Number && isnan(x)) for x in colv(vn1)]
        vi_rep = (replace || !has(vn2)) ? trues(k) : Bool[ismissing(x) || (x isa Number && isnan(x)) for x in colv(vn2)]
        mrep = trues(k)
        if add_measure && !(replace || !has(vn[3]))
            mrep = Bool[ismissing(x) || x == "" for x in colv(vn[3])]
        end
        _es_assign_col!(dat, vn1, incl .& yi_rep, yi_v)
        _es_assign_col!(dat, vn2, incl .& vi_rep, vi_v)
        if add_measure
            _es_assign_col!(dat, vn[3], (.!isnan.(yi_v)) .& incl .& mrep, measure)
        end
        if ni_u !== nothing
            col = dat.cols[findfirst(c -> c.name == vn1, dat.cols)]
            old = _es_eattr(col.attrs, "ni")
          if old !== nothing || any(incl .& yi_rep)       # R: ni[<nothing replaced>] <- on a NULL attribute leaves no attribute
            nv = old === nothing ? Union{Missing,Float64}[missing for _ in 1:k] : Union{Missing,Float64}[ismissing(x) ? missing : float(x) for x in old]
            for i in 1:k
                (incl[i] && yi_rep[i]) && (nv[i] = isnan(ni_u[i]) ? missing : ni_u[i])
            end
            _es_eattr!(col.attrs, "ni", nv)
          end
        end
    else
        dat = EsFrame(EsCol[EsCol("yi", Union{Missing,Float64}[missing for _ in 1:k]), EsCol("vi", Union{Missing,Float64}[missing for _ in 1:k])];
                      rownames=string.(1:k), rn_int=true)
        _es_assign_col!(dat, "yi", incl, yi_v)
        _es_assign_col!(dat, "vi", incl, vi_v)
        if add_measure
            _es_assign_col!(dat, "measure", (.!isnan.(yi_v)) .& incl, measure)
        end
        if ni_u !== nothing && any(incl)                  # R: with include all FALSE, yi has no 'ni' attribute
            nv = Union{Missing,Float64}[missing for _ in 1:k]
            for i in 1:k
                incl[i] && (nv[i] = isnan(ni_u[i]) ? missing : ni_u[i])
            end
            _es_eattr!(dat.cols[1].attrs, "ni", nv)
        end
        dat.cols[1] = EsCol(vn1, dat.cols[1].v, dat.cols[1].attrs)
        dat.cols[2] = EsCol(vn2, dat.cols[2].v, dat.cols[2].attrs)
        if add_measure
            dat.cols[3] = EsCol(vn[3], dat.cols[3].v, dat.cols[3].attrs)
        end
    end
    if add_measure
        pos = findfirst(c -> c.name == vn[3], dat.cols)
        c3 = dat.cols[pos]
        dat.cols[pos] = EsCol(c3.name, Union{Missing,String}[ismissing(x) ? "" : x for x in c3.v], c3.attrs)
    end
    if slab !== nothing
        _es_setattr!(dat, vn1, "slab", slab)
    end
    _es_setattr!(dat, vn1, "measure", [measure])
    yin = _es_union(vn1, _es_eattr(attrs_in, "yi.names"))
    vin = _es_union(vn2, _es_eattr(attrs_in, "vi.names"))
    cn = names(dat)
    yin = filter(x -> x in cn, yin)
    vin = filter(x -> x in cn, vin)
    fa = Pair{String,Any}["digits" => dig, "yi.names" => yin, "vi.names" => vin]
    for nm in ("sei.names", "zi.names", "pval.names", "ci.lb.names", "ci.ub.names")
        v = _es_eattr(attrs_in, nm)
        v === nothing || push!(fa, nm => v)
    end
    frame = EsFrame(dat.cols, dat.rownames, dat.rn_int, fa, dat.rn_explicit)
    # the 'yi' / 'vi' fields and the columns of the frame are the same vectors, so that x.yi[i] = v changes both
    function shared_col(nm)
        j = findfirst(c -> c.name == nm, frame.cols)
        c = frame.cols[j]
        c.v isa Vector{Union{Missing,Float64}} && return c.v
        v = Union{Missing,Float64}[z for z in c.v]
        frame.cols[j] = EsCol(c.name, v, c.attrs)
        v
    end
    ycol = shared_col(vn1)
    vcol = shared_col(vn2)
    carried = nothing
    if has_data && append
        keep = [c for c in frame.cols if c.name != vn1 && c.name != vn2 && !(add_measure && c.name == vn[3])]
        unique!(c -> c.name, keep)             # R finds the first of two columns with the same name
        carried = NamedTuple{Tuple(Symbol(c.name) for c in keep)}(Tuple(c.v for c in keep))
    end
    return Escalc(measure, NamedTuple(), ycol, vcol, carried, frame)
end

function _es_gx_named(name, x, data)
    x === nothing && return nothing
    _es_num(name, _es_resolve(name, x, data))
end

include("tetrachoric.jl")
