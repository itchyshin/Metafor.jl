# SPDX-License-Identifier: GPL-2.0-only
# Container methods and data-frame coercions, translated from metafor 5.3-4 (Copyright (C) Wolfgang Viechtbauer,
# GPL-2.0-or-later): methods.list.rma.r ([.list.rma, $<-.list.rma, head/tail.list.rma, as.data.frame.list.rma,
# as.matrix.list.rma), methods.vcovmat.r ([.vcovmat, print.vcovmat with row and column names), the list branch of
# anova.rma (anova(x, btt=<list>) / anova(x, att=<list>) -> "list.anova.rma"), methods.anova.rma.r
# (as.data.frame.anova.rma, as.data.frame.list.anova.rma), print.list.anova.rma.r, methods.confint.rma.r
# (as.data.frame.confint.rma, as.data.frame.list.confint.rma) and methods.vif.rma.r (as.data.frame.vif.rma).
#
# Conventions: indices are Julia's (1-based integer vectors, ranges, Bool masks, or a function of the object, the
# analogue of R evaluating `i` within the object). Data frames are `RFrame`s and matrices `RArray`s (`vcovmat=true`
# for the R class "vcovmat"). print.list.confint.rma is already translated (print_rma.jl, `rtext`); it is not repeated.
# Included into module Metafor (not yet listed in Metafor.jl).

# ------------------------------------------------------------------------------------------------------------ list.rma

"PredictRma -> the R list.rma layout (pred, se, ci.lb, ci.ub, [pi.lb, pi.ub, cr.lb, cr.ub], [X], slab, ...)."
function _as_rmalist(x::PredictRma)
    ex = get(_PRED_EXTRA, getfield(x, :pred), (;))
    nt = Pair{Symbol,Any}[:pred => x.pred, :se => x.se, :ci_lb => x.ci_lb, :ci_ub => x.ci_ub]
    if haskey(ex, :cr_lb)
        push!(nt, :pi_lb => x.pi_lb, :pi_ub => x.pi_ub, :cr_lb => ex.cr_lb, :cr_ub => ex.cr_ub)
    end
    haskey(ex, :prob) && push!(nt, :prob => ex.prob)
    for k in (:tau2_level, :gamma2_level)         # R (predict.rma): out$tau2.level, out$gamma2.level come before out$X and out$slab
        haskey(ex, k) && push!(nt, k => ex[k])
    end
    haskey(ex, :X) && push!(nt, :X => RArray(Matrix{Float64}(ex.X); dimnames=(nothing, ex.Xnames)))
    haskey(ex, :Z) && push!(nt, :Z => RArray(Matrix{Float64}(ex.Z); dimnames=(nothing, ex.Znames)))
    push!(nt, :slab => _slabs(x), :digits => get(ex, :digits, nothing), :method => x.method, :transf => x.transf)
    for k in (:pred_type, :ddf, :pi_dist, :pi_ddf, :pi_se)
        haskey(ex, k) && push!(nt, k => ex[k])
    end
    return RmaList(NamedTuple(nt), "list.rma")
end
_as_rmalist(x::RmaList) = x
# list.rma results held as an ordered PropDict (rstandard, rstudent, ... of the influence code)
# (a PropDict made without a key order gets R's order of rstandard()/rstudent(): resid, se, z, slab, then the rest)
function _as_rmalist(x::InfluenceFamily.PropDict)
    ks = InfluenceFamily._ordkeys(x)
    if isempty(getfield(x, :ord))
        lead = filter(k -> haskey(x, k), ["resid", "se", "z"])
        ks = vcat(lead, "slab", sort(setdiff(ks, vcat(lead, "slab"))))
    end
    return RmaList(NamedTuple{Tuple(Symbol(replace(k, "." => "_")) for k in ks)}(Tuple(x[k] for k in ks)), "list.rma")
end

function _cols_before_slab(nt::NamedTuple)
    ks = collect(keys(nt))
    pos = findfirst(==(:slab), ks)
    pos === nothing && throw(ArgumentError("Object has no 'slab' element (not a 'list.rma' object)."))
    return ks[1:pos-1]
end

_nrow_el(v::AbstractMatrix) = size(v, 1)
_nrow_el(v) = length(v)
_rows_el(v::RArray{T,2}, idx) where {T} = RArray(parent(v)[idx, :]; dimnames=(v.dimnames[1] === nothing ? nothing : v.dimnames[1][idx], v.dimnames[2]))
_rows_el(v::AbstractMatrix, idx) = v[idx, :]
_rows_el(v, idx) = v[idx]

"""
    subset_list_rma(x, i=nothing)

R: `[.list.rma`: rows `i` of every element before `slab` (rows of matrix elements). Returns `nothing` when the
selection is empty or reaches outside the object (R then gets an NA label). Negative indices drop rows (R: `x[-1]`), 0 is
ignored, and mixing positive and negative indices is an error. `i` may be a function of `x`.
"""
function subset_list_rma(x, i=nothing)
    l = _as_rmalist(x)
    nt = getfield(l, :nt)
    cols = _cols_before_slab(nt)
    n = isempty(cols) ? 0 : _nrow_el(nt[cols[1]])
    out = Dict{Symbol,Any}(k => nt[k] for k in keys(nt))
    if i !== nothing
        i isa Function && (i = i(l))
        if i isa AbstractVector{Bool}
            idx = length(i) == n ? findall(i) : throw(ArgumentError("Logical index must have length $n."))
        else
            idx = collect(Int, i isa Integer ? [i] : i)
            if any(<(0), idx)         # R: negative indices drop rows (those beyond the last row are ignored); 0 may be mixed in
                any(>(0), idx) && throw(ArgumentError("only 0's may be mixed with negative subscripts"))
                drop = Set(-j for j in idx)
                idx = [j for j in 1:n if !(j in drop)]
            else
                filter!(!=(0), idx)   # R: an index of 0 selects nothing
            end
        end
        any(j -> j > n, idx) && return nothing
        for k in cols
            out[k] = _rows_el(nt[k], idx)
        end
        out[:slab] = _slabs(nt)[idx]
    end
    (!isempty(cols) && _nrow_el(out[cols[1]]) == 0) && return nothing
    return RmaList(NamedTuple{Tuple(keys(nt))}(Tuple(out[k] for k in keys(nt))), "list.rma")
end

"""
    set_list_rma(x, name, value)

R: `\$<-.list.rma`: replace element `name`, or add it as a new column just before `slab`.
"""
function set_list_rma(x, name, value)
    l = _as_rmalist(x)
    nt = getfield(l, :nt)
    key = Symbol(replace(String(name), "." => "_"))
    if haskey(nt, key)
        return RmaList(merge(nt, NamedTuple{(key,)}((value,))), getfield(l, :cls))
    end
    ks = collect(keys(nt))
    pos = findfirst(==(:slab), ks)
    newk = vcat(ks[1:pos-1], key, ks[pos:end])
    vals = Any[k === key ? value : nt[k] for k in newk]
    return RmaList(NamedTuple{Tuple(newk)}(Tuple(vals)), getfield(l, :cls))
end

function _nrows_list(x)
    nt = getfield(_as_rmalist(x), :nt)
    return _nrow_el(nt[_cols_before_slab(nt)[1]])
end

"R: head.list.rma(): the first n rows (n < 0: all but the last |n|)."
function head_list_rma(x, n::Integer=6)
    nrx = _nrows_list(x)
    n = n < 0 ? max(nrx + n, 0) : min(n, nrx)
    return subset_list_rma(x, collect(1:n))
end

"R: tail.list.rma(): the last n rows (n < 0: all but the first |n|)."
function tail_list_rma(x, n::Integer=6)
    nrx = _nrows_list(x)
    n = n < 0 ? max(nrx + n, 0) : min(n, nrx)
    return subset_list_rma(x, collect(nrx-n+1:nrx))
end

_rcolname(k::Symbol) = replace(String(k), "_" => ".")
_mat_colnames(v::RArray) = v.dimnames[2] === nothing ? nothing : String.(v.dimnames[2])
_mat_colnames(v) = nothing
_is_transf(nt) = haskey(nt, :transf) && nt.transf === true

"""
    as_data_frame_list_rma(x) -> RFrame

R: as.data.frame.list.rma(): the elements before `slab` as a data frame with the study labels as row names
(cr.lb/cr.ub dropped; `se` dropped when the values were transformed).
"""
function as_data_frame_list_rma(x)
    nt = getfield(_as_rmalist(x), :nt)
    names = String[]; cols = Any[]
    for k in _cols_before_slab(nt)
        k in (:cr_lb, :cr_ub) && continue
        v = nt[k]
        if v isa AbstractMatrix    # data.frame() splits a matrix into columns <name>.<colname> (<name>.<j> without)
            cn = something(_mat_colnames(v), string.(1:size(v, 2)))
            cn = [isempty(n) ? "V$j" : n for (j, n) in enumerate(cn)]       # R: an empty column name becomes V<j>
            mn = _r_make_names([_rcolname(k) * "." * c for c in cn]; unique=true)    # R: data.frame(check.names = TRUE)
            for j in axes(v, 2)
                push!(names, mn[j]); push!(cols, collect(v[:, j]))
            end
        else
            push!(names, _rcolname(k)); push!(cols, collect(vec(v)))
        end
    end
    (isempty(cols) || isempty(cols[1])) && return RFrame(String[], Any[], String[])
    if _is_transf(nt) && "se" in names
        j = findfirst(==("se"), names); deleteat!(names, j); deleteat!(cols, j)
    end
    return RFrame(names, cols, string.(_slabs(nt)))
end

# R: head(x, 0) and x[0] of a list.rma object are NULL, and as.data.frame(NULL) is a data frame without rows and columns
as_data_frame_list_rma(::Nothing) = RFrame(String[], Any[], String[])

"""
    as_matrix_list_rma(x) -> RArray

R: as.matrix.list.rma(): cbind() of the elements before `slab` (rows named by the study labels).
"""
function as_matrix_list_rma(x)
    nt = getfield(_as_rmalist(x), :nt)
    names = String[]; cols = Vector[]
    for k in _cols_before_slab(nt)
        k in (:cr_lb, :cr_ub) && continue
        v = nt[k]
        if v isa AbstractMatrix    # cbind() keeps the colnames of a matrix argument
            cn = something(_mat_colnames(v), fill("", size(v, 2)))
            for j in axes(v, 2)
                push!(names, cn[j]); push!(cols, _asm_col(v[:, j]))
            end
        else
            push!(names, _rcolname(k)); push!(cols, _asm_col(vec(v)))
        end
    end
    drop = false
    if _is_transf(nt) && "se" in names
        keep = findall(!=("se"), names); names = names[keep]; cols = cols[keep]
        drop = true                                    # R: out[, -j] drops a matrix with one row or one column
    end
    # R: cbind() of numeric and character columns (e.g. tau2.level of predict() of an rma.mv fit) is a character matrix;
    # the numbers go through as.character() (15 significant digits)
    if any(c -> nonmissingtype(eltype(c)) <: AbstractString, cols)
        cols = [nonmissingtype(eltype(c)) <: AbstractString ? c : [ismissing(v) || (v isa AbstractFloat && isnan(v)) ? missing : _r_as_character(v) for v in c] for c in cols]
        m = isempty(cols) ? Matrix{Union{Missing,String}}(undef, 0, 0) : reduce(hcat, [Vector{Union{Missing,String}}(c) for c in cols])
    else
        m = isempty(cols) ? zeros(0, 0) : reduce(hcat, [Float64[ismissing(v) ? NaN : v for v in c] for c in cols])
    end
    if drop && size(m, 1) == 1
        return NamedVec(names, vec(m[1, :]))
    elseif drop && size(m, 2) == 1
        return NamedVec(string.(_slabs(nt)), m[:, 1])
    end
    return RArray(m; dimnames=(string.(_slabs(nt)), names))
end

# a column of a list.rma object for as.matrix(): strings (or missing) stay as they are, numbers become Float64; a column
# of only NA (R: a logical NA vector) is numeric
function _asm_col(v::AbstractVector)
    any(e -> e isa AbstractString, v) && return Union{Missing,String}[ismissing(e) ? missing : String(e) for e in v]
    return Union{Missing,Float64}[ismissing(e) ? missing : Float64(e) for e in v]
end

# R: as.character() of a double (15 significant digits, no trailing zeros; fixed notation unless the scientific one is shorter)
function _r_as_character(v::Real)
    f = Float64(v)
    f == 0 && return "0"
    sci = Printf.format(Printf.Format("%.14e"), f)
    mant, ex = split(sci, 'e')
    occursin('.', mant) && (mant = rstrip(rstrip(mant, '0'), '.'))
    exn = parse(Int, ex)
    scis = mant * "e" * (exn < 0 ? "-" : "+") * lpad(string(abs(exn)), 2, '0')
    nd = count(isdigit, mant)                                  # significant digits
    fixed = if exn >= 0
        digs = replace(mant, "-" => "", "." => "")
        ip = exn + 1
        body = length(digs) <= ip ? digs * "0"^(ip - length(digs)) : digs[1:ip] * "." * digs[ip+1:end]
        (f < 0 ? "-" : "") * body
    else
        digs = replace(mant, "-" => "", "." => "")
        (f < 0 ? "-" : "") * "0." * "0"^(-exn - 1) * digs
    end
    return length(scis) < length(fixed) ? scis : fixed
end

# ------------------------------------------------------------------------------------------------------------ vcovmat

"A matrix of R class \"vcovmat\" (what vcov(type=\"obs\"/\"fitted\"/\"resid\") returns in R)."
as_vcovmat(m::AbstractMatrix, rownames=nothing, colnames=rownames) =
    RArray(Matrix{Float64}(m); dimnames=(rownames === nothing ? nothing : string.(rownames),
                                         colnames === nothing ? nothing : string.(colnames)), vcovmat=true)

"""
    vcov_mat(x; type="fixed", na_action="na.omit")

R: vcov.rma() with R's classes: types "obs"/"marginal", "fitted" and "resid" give a `vcovmat` `RArray` whose
dimnames are the study labels; other types are returned as by `vcov`.
"""
function vcov_mat(x; type="fixed", na_action="na.omit")
    out = vcov(x; type=type, na_action=na_action)
    t = _matcharg(type, ("fixed", "beta", "alpha", "delta", "obs", "marginal", "fitted", "resid"))
    t in ("obs", "marginal", "fitted", "resid") || return out
    # R: with one study, types other than "resid" give a number of class "vcovmat", without dimensions
    (t != "resid" && size(out) == (1, 1)) && return RArray(Float64[out[1, 1]]; vcovmat=true)
    slab = string.(_slabs(x))
    size(out, 1) == length(slab) || (slab = slab[x.not_na])
    return as_vcovmat(out, slab)
end

_axis_pos(::Nothing, nm, n) = collect(1:n)
_axis_pos(s::Colon, nm, n) = collect(1:n)
_axis_pos(s::Integer, nm, n) = s <= 0 ? _axis_pos([s], nm, n) : (1 <= s <= n || throw(ErrorException("subscript out of bounds")); [Int(s)])
_axis_pos(s::AbstractVector{Bool}, nm, n) = findall(s)
_axis_pos(s::AbstractString, nm, n) = _axis_pos([s], nm, n)
function _axis_pos(s::AbstractVector, nm, n)
    if !isempty(s) && all(a -> a isa AbstractString, s)
        nm === nothing && throw(ErrorException("subscript out of bounds"))
        return [something(findfirst(==(a), nm), 0) for a in s] |> p -> (any(==(0), p) ? throw(ErrorException("subscript out of bounds")) : p)
    end
    p = collect(Int, s)
    if any(<(0), p)            # R: negative subscripts drop those positions (beyond the last are ignored); 0 may be mixed in
        any(>(0), p) && throw(ErrorException("only 0's may be mixed with negative subscripts"))
        return [j for j in 1:n if !(-j in p)]
    end
    filter!(!=(0), p)          # R: a 0 selects nothing
    any(>(n), p) && throw(ErrorException("subscript out of bounds"))
    return p
end

"""
    subset_vcovmat(x, i=nothing, j=nothing; drop=true)

R: `[.vcovmat`: matrix subsetting that keeps the `vcovmat` class while the result is still a matrix. With
`drop=true` a single row/column gives a `NamedVec` (a plain vector without names) and a single cell a number.
"""
subset_vcovmat(x::AbstractVector, i=nothing, j=nothing; drop::Bool=true) = throw(ErrorException("incorrect number of dimensions"))
function subset_vcovmat(x::AbstractMatrix, i=nothing, j=nothing; drop::Bool=true)
    m = x isa RArray ? parent(x) : x
    dn = x isa RArray ? x.dimnames : (nothing, nothing)
    rn = dn[1] === nothing ? nothing : String.(dn[1]); cn = dn[2] === nothing ? nothing : String.(dn[2])
    ii = _axis_pos(i, rn, size(m, 1)); jj = _axis_pos(j, cn, size(m, 2))
    out = Matrix{Float64}(m[ii, jj])
    rs = rn === nothing ? nothing : rn[ii]; cs = cn === nothing ? nothing : cn[jj]
    if drop && (size(out, 1) == 1 || size(out, 2) == 1)
        size(out) == (1, 1) && return out[1, 1]
        vals, nms = size(out, 1) == 1 ? (vec(out[1, :]), cs) : (vec(out[:, 1]), rs)
        return nms === nothing ? vals : NamedVec(nms, vals)
    end
    return RArray(out; dimnames=(rs, cs), vcovmat=x isa RArray && x.vcovmat)
end

"""
    format_vcovmat(x; digits=4, tol=10eps(), zero=".", na="NA") -> String

R: print.vcovmat(): the text that print() writes (row and column names taken separately from the dimnames).
"""
function format_vcovmat(x::AbstractMatrix; digits::Integer=4, tol=10 * eps(Float64), zero::AbstractString=".", na::AbstractString="NA")
    m = Float64.(x isa RArray ? parent(x) : x)
    any(==(0), size(m)) && return "< table of extent $(size(m, 1)) x $(size(m, 2)) >\n"
    fc(v, dg, flag) = isnan(v) ? "NA" : ((flag && v >= 0 ? " " : "") * _fixed(v, dg))
    drop0(s) = occursin('.', s) ? replace(replace(s, r"0+$" => ""), r"\.$" => "") : s
    # R: formatC() pads NA, Inf and -Inf to a common width of at least digits + 1 characters
    special(v) = isnan(v) ? "NA" : v > 0 ? "Inf" : "-Inf"
    wsp = max(digits + 1, maximum((length(special(v)) for v in m if !isfinite(v)); init=0))
    dg = max(0, min(digits, maximum(isfinite(v) ? length(drop0(fc(v, digits, true))) : wsp for v in m) - 3))
    flag = any(v -> !isnan(v) && v < 0, m)
    xx = [isnan(v) ? na : (zero != "0" && abs(v) <= tol ? zero : fc(v, dg, flag)) for v in m]
    dn = x isa RArray ? x.dimnames : (nothing, nothing)
    cn = dn[2] === nothing ? string.(1:size(m, 2)) : String.(dn[2])
    rn = dn[1] === nothing ? string.(1:size(m, 2)) : String.(dn[1])
    io = IOBuffer()
    println(io)
    _print_matrix(io, rn, cn, [xx[:, j] for j in axes(xx, 2)]; gap=1)
    println(io)
    return String(take!(io))
end

# ------------------------------------------------------------------------------------------------------------ anova

_tt(test) = test in ("knha", "adhoc", "t")
_round2(v) = (v isa Missing || v === nothing) ? NaN : round(Float64(v); digits=2)
_dfpair(df) = df isa Missing ? (NaN, NaN) : (Float64(df[1]), df[2] isa Missing ? NaN : Float64(df[2]))

"""
    as_data_frame_anova(x) -> RFrame

R: as.data.frame.anova.rma(): the table of an `anova` result (Wald.btt, Wald.att, Wald.Xb, Wald.Za or LRT).
"""
function as_data_frame_anova(x::AnovaWald)
    test = get(getfield(x, :extra), :test, "z")
    if x.type in ("Wald.btt", "Wald.att")
        att = x.type == "Wald.att"
        b = att ? x.att : x.btt
        Q = att ? x.QS : x.QM; Qdf = att ? x.QSdf : x.QMdf; Qp = att ? x.QSp : x.QMp
        df1, df2 = _dfpair(Qdf)
        if _tt(test)
            return RFrame(["coefs", "Fval", "df1", "df2", "pval"],
                          Any[[_format_btt(b)], [Float64(Q)], [_round2(df1)], [_round2(df2)], [Float64(Qp)]])
        end
        return RFrame(["coefs", att ? "QS" : "QM", "df", "pval"], Any[[_format_btt(b)], [Float64(Q)], [_round2(df1)], [Float64(Qp)]])
    end
    # Wald.Xb / Wald.Za (the Za values are held in the Xb slot)
    h = x.hyp[Symbol("1")]; hyp = String.(h isa AbstractString ? [h] : h)
    rn = [string(k, ":") for k in 1:x.m]
    if _tt(test)
        ddf = x.ddf
        ddf = ddf isa AbstractVector ? [_round2(d) for d in ddf] : fill(_round2(ddf), x.m)
        return RFrame(["hyp", "estimate", "se", "tval", "df", "pval"], Any[hyp, copy(x.Xb), copy(x.se), copy(x.zval), ddf, copy(x.pval)], rn)
    end
    return RFrame(["hyp", "estimate", "se", "zval", "pval"], Any[hyp, copy(x.Xb), copy(x.se), copy(x.zval), copy(x.pval)], rn)
end

function as_data_frame_anova(x::AnovaLRT)
    ff, fr = x.fit_stats_f, x.fit_stats_r   # ll, dev, AIC, BIC, AICc
    nf(v) = (v isa Missing || v === nothing) ? NaN : Float64(v)
    names = ["df", "AIC", "BIC", "AICc", "logLik", "LRT", "pval", "QE", "tau^2", "R^2"]
    cols = Any[Float64[x.parms_f, x.parms_r], [ff[3], fr[3]], [ff[4], fr[4]], [ff[5], fr[5]], [ff[1], fr[1]],
               [NaN, x.LRT], [NaN, x.pval], [nf(x.QE_f), nf(x.QE_r)], [x.tau2_f, x.tau2_r], [NaN, x.R2]]
    if _isFE(x.method) || isnan(x.tau2_f) || isnan(x.tau2_r)
        j = findfirst(==("tau^2"), names); deleteat!(names, j); deleteat!(cols, j)
    end
    cf = get(getfield(x, :extra), :class_f, String[])
    if "rma.mv" in cf || "rma.ls" in cf
        j = findfirst(==("R^2"), names); deleteat!(names, j); deleteat!(cols, j)
    end
    return RFrame(names, cols, ["Full", "Reduced"])
end

"""
    ListAnovaRma(specs, tests)

R class "list.anova.rma": the Wald tests of `anova_list(x; btt=<list>)` (or `att=<list>`), named by their
specification.
"""
struct ListAnovaRma
    specs::Vector{String}
    tests::Vector{AnovaWald}
end
Base.length(x::ListAnovaRma) = length(x.tests)
Base.getindex(x::ListAnovaRma, i::Integer) = x.tests[i]
Base.getindex(x::ListAnovaRma, s::AbstractString) = x.tests[findfirst(==(s), x.specs)]
Base.keys(x::ListAnovaRma) = x.specs

# R: .format.btt() of the specification as given (a coefficient name is kept as it is)
_spec_name(s::AbstractString) = String(s)
_spec_name(s::AbstractVector{<:AbstractString}) = length(s) == 1 ? String(s[1]) : join(s)
_spec_name(s) = _format_btt(s)

function _with_pval(a::AnovaWald, p)
    ex = getfield(a, :extra)
    a.type == "Wald.att" && (ex = merge(ex, (QSp=p,)))
    return AnovaWald(getfield(a, :QM), getfield(a, :QMdf), p, getfield(a, :Xb), getfield(a, :se), getfield(a, :zval),
                     getfield(a, :pval), getfield(a, :btt), getfield(a, :m), getfield(a, :type), ex)
end

"""
    anova_list(x; btt=nothing, att=nothing, adjust=nothing, digits=nothing, fixed=false) -> ListAnovaRma

R: anova(x, btt=<list>) / anova(x, att=<list>): one Wald test per element of the list (a vector of integer
vectors or of coefficient names); `adjust` applies p.adjust() across the tests.
"""
function anova_list(x::Rma; btt=nothing, att=nothing, adjust=nothing, digits=nothing, fixed::Bool=false, _cs=_cs_ctx(x))
    (btt === nothing) == (att === nothing) && throw(ArgumentError("Specify a list for either 'btt' or 'att'."))
    specs = btt === nothing ? att : btt
    sav = AnovaWald[btt === nothing ? anova(x; att=s, digits=digits, fixed=fixed) : anova(x; btt=s, digits=digits, fixed=fixed, _cs=_cs)
                    for s in specs]
    adj = _adjmethod(adjust)
    if adj !== nothing
        p = _padjust([Float64(btt === nothing ? a.QSp : a.QMp) for a in sav], adj)
        sav = [_with_pval(a, pj) for (a, pj) in zip(sav, p)]
    end
    return ListAnovaRma([_spec_name(s) for s in specs], sav)
end

"""
    as_data_frame_list_anova(x::ListAnovaRma) -> RFrame

R: as.data.frame.list.anova.rma(): one row per test (spec column dropped when all specifications are numeric).
"""
function as_data_frame_list_anova(x::ListAnovaRma)
    its = x.tests
    tp = its[1].type
    att = tp == "Wald.att"
    tp in ("Wald.btt", "Wald.att") || throw(ErrorException("object 'tab' not found"))
    dfs = [_dfpair(att ? a.QSdf : a.QMdf) for a in its]
    names = ["spec", "coefs", att ? "QS" : "QM", "df", "pval"]
    cols = Any[copy(x.specs), [_format_btt(att ? a.att : a.btt) for a in its], [Float64(att ? a.QS : a.QM) for a in its],
               [_round2(d[1]) for d in dfs], [Float64(att ? a.QSp : a.QMp) for a in its]]
    if _tt(get(getfield(its[1], :extra), :test, "z"))
        names[3:4] = ["Fval", "df1"]
        insert!(names, 5, "df2"); insert!(cols, 5, [_round2(d[2]) for d in dfs])
    end
    if all(s -> !isempty(s) && s[1] in '1':'9', x.specs)
        deleteat!(names, 1); deleteat!(cols, 1)
    end
    return RFrame(names, cols)
end

"""
    format_list_anova(x::ListAnovaRma; digits=nothing) -> String

R: print.list.anova.rma(): the text that print() writes.
"""
function format_list_anova(x::ListAnovaRma; digits=nothing)
    d = _rdigits(digits === nothing ? get(getfield(x.tests[1], :extra), :digits, nothing) : digits)
    tab = as_data_frame_list_anova(x)
    cols = Vector{String}[]
    for nm in tab.names
        v = tab[nm]
        push!(cols, nm in ("QM", "QS", "Fval") ? [_rfmtx(a, d.test) for a in v] :
                    nm == "pval" ? [_rfmtp(a, d.pval) for a in v] :
                    nm in ("df", "df1", "df2") ? _rformat_num(Float64.(v)) : String.(v))
    end
    push!(cols, _sym(tab["pval"]))
    io = IOBuffer()
    println(io)
    _print_matrix(io, String.(tab.rownames), vcat(tab.names, ""), cols; gap=1)
    println(io)
    return String(take!(io))
end
format_list_anova(x; kw...) = throw(ArgumentError("Argument 'x' must be an object of class \"list.anova.rma\"."))

# ------------------------------------------------------------------------------------------------------------ confint

"""
    as_data_frame_confint(x::Confint; fixed=x.fixed !== nothing, random=x.random !== nothing) -> RArray

R: as.data.frame.confint.rma(): the fixed and/or random tables stacked (rbind) into one matrix.
"""
as_data_frame_confint(x::Confint; fixed::Bool=x.fixed !== nothing, random::Bool=x.random !== nothing) = _confint_table(x, fixed, random)

# shared by the confint.rma and the selection-model confint results (both hold fixed, random, fixed_names, random_names)
function _confint_table(x, fixed::Bool, random::Bool)
    blocks = Matrix{Float64}[]; rows = String[]
    if fixed && x.fixed !== nothing
        push!(blocks, x.fixed)
        append!(rows, isempty(x.fixed_names) ? string.(1:size(x.fixed, 1)) : x.fixed_names)
    end
    if random && x.random !== nothing
        push!(blocks, x.random); append!(rows, x.random_names)
    end
    isempty(blocks) && return nothing
    return RArray(reduce(vcat, blocks); dimnames=(rows, ["estimate", "ci.lb", "ci.ub"]))
end

"R: as.data.frame.list.confint.rma(): rbind() of the tables of a list of confint.rma objects."
function as_data_frame_list_confint(x::RmaList)
    getfield(x, :cls) == "list.confint.rma" || throw(ArgumentError("Argument 'x' must be an object of class \"list.confint.rma\"."))
    nt = getfield(x, :nt)
    tabs = [as_data_frame_confint(nt[k]) for k in keys(nt) if k !== :digits]
    tabs = filter(!isnothing, tabs)
    rows = reduce(vcat, [String.(t.dimnames[1]) for t in tabs])
    return RArray(reduce(vcat, [parent(t) for t in tabs]); dimnames=(rows, ["estimate", "ci.lb", "ci.ub"]))
end

# ------------------------------------------------------------------------------------------------------------ vif

"""
    as_data_frame_vif(x::AbstractDict)

R: as.data.frame.vif.rma(): an `RFrame` with one row per (set of) coefficient(s), or a Dict("beta" => ...,
"alpha" => ...) of two frames for a location-scale model with VIFs for both parts.
"""
function as_data_frame_vif(x::AbstractDict)
    haskey(x, "alpha") && haskey(x, "beta") && return Dict("beta" => as_data_frame_vif(x["beta"]), "alpha" => as_data_frame_vif(x["alpha"]))
    v = x["vif"]
    names = ["spec", "coefs", "m", "vif", "sif"]
    cols = Any[[string(a["spec"]) for a in v], [string(a["coefs"]) for a in v], Float64[a["m"] for a in v],
               Float64[a["vif"] for a in v], Float64[a["sif"] for a in v]]
    if haskey(x, "prop") && x["prop"] !== nothing
        push!(names, "prop"); push!(cols, Float64.(x["prop"]))
    end
    if all(s -> !isempty(s) && s[1] in '1':'9', cols[1])
        deleteat!(names, 1); deleteat!(cols, 1)
    end
    spec = get(x, "bttspec", false) === true || get(x, "attspec", false) === true
    return spec ? RFrame(names, cols) : RFrame(names, cols, String.(x["names"]))
end

# ------------------------------------------------------------------------------------------------------------ dispatch

"R: as.data.frame() for list.rma, anova.rma, list.anova.rma, confint.rma, list.confint.rma and vif.rma objects."
as_data_frame(x::Union{AnovaWald,AnovaLRT}) = as_data_frame_anova(x)
as_data_frame(x::ListAnovaRma) = as_data_frame_list_anova(x)
as_data_frame(x::Confint; kwargs...) = as_data_frame_confint(x; kwargs...)
as_data_frame(x::AbstractDict) = as_data_frame_vif(x)
as_data_frame(x::PredictRma) = as_data_frame_list_rma(x)
as_data_frame(::Nothing) = as_data_frame_list_rma(nothing)     # an empty selection, x[NULL]
as_data_frame(x::RmaList) = getfield(x, :cls) == "list.confint.rma" ? as_data_frame_list_confint(x) : as_data_frame_list_rma(x)

"R: as.matrix.list.rma()."
as_matrix(x::Union{RmaList,PredictRma}) = as_matrix_list_rma(x)

# The same R methods for the list.rma results that the influence code holds as a PropDict (leave1out(), rstandard(),
# rstudent() ...), which is what a user gets back from those functions.
# A PropDict is also what vif() returns, so only a result with study labels is a list.rma object here.
_is_listrma_pd(x::InfluenceFamily.PropDict) = haskey(x, "slab")
as_data_frame(x::InfluenceFamily.PropDict) = _is_listrma_pd(x) ? as_data_frame_list_rma(x) : as_data_frame_vif(x)
as_matrix(x::InfluenceFamily.PropDict) = as_matrix_list_rma(x)

"""
    tail(x, n=6)

R: `tail()` for list.rma results (`tail.list.rma`): the last `n` rows (n < 0: all but the first `|n|`).
"""
function tail end

const _ListRmaLike = Union{RmaList,PredictRma,InfluenceFamily.PropDict}
head(x::_ListRmaLike, n::Integer=6) = head_list_rma(x, n)
tail(x::_ListRmaLike, n::Integer=6) = tail_list_rma(x, n)

# R: x[i, ] on a list.rma result keeps the rows i of every element before 'slab'
Base.getindex(x::_ListRmaLike, i, ::Colon) = subset_list_rma(x, i)

# R: print(x, digits = x[[1]]$digits): the port's form is show(IOContext(io, :digits => d), MIME"text/plain"(), x); the digits
# of the first test, setmfopt() and the IOContext combine as in R's .get.digits() (show_r.jl)
Base.show(io::IO, ::MIME"text/plain", x::ListAnovaRma) =
    print(io, format_list_anova(x; digits=_show_digits(io, get(getfield(x.tests[1], :extra), :digits, nothing))))

# ------------------------------------------------------------------------------------------------------------ coef

# R: coef.summary.rma() / coef.permutest.rma.uni(): the coefficient table as a data frame; 'tval' and 'df' replace
# 'zval' when the test is a t-test
function _coef_table(rn, beta, se, zval, pval, ci_lb, ci_ub, test, ddf)
    if test in ("knha", "adhoc", "t")
        df = ddf isa Missing ? fill(NaN, length(beta)) : ddf isa Integer ? fill(Int(ddf), length(beta)) :
             ddf isa Real ? fill(Float64(ddf), length(beta)) : length(ddf) == 1 ? fill(Float64(first(ddf)), length(beta)) : Float64.(ddf)   # R: one df per coefficient
        return RFrame(["estimate", "se", "tval", "df", "pval", "ci.lb", "ci.ub"],
                      Any[copy(beta), copy(se), copy(zval), df, copy(pval), copy(ci_lb), copy(ci_ub)], String.(_rowdisp(rn)))
    end
    return RFrame(["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"],
                  Any[copy(beta), copy(se), copy(zval), copy(pval), copy(ci_lb), copy(ci_ub)], String.(_rowdisp(rn)))
end

"""
    coef(s::SummaryRma)

R: `coef(summary(x))`, the table of the model coefficients (estimate, se, zval or tval and df, pval, ci.lb, ci.ub).
"""
function coef(s::SummaryRma; kwargs...)
    x = getfield(s, :x)
    return _coef_table(x.coefnames, x.beta, x.se, x.zval, x.pval, x.ci_lb, x.ci_ub, x.test, x.dfs)
end

"""
    coef(s::SummaryRmaX)

R: `coef(summary(x))` of an rma.ls fit (a list with the data frames `beta` and `alpha`) or of an rma.mh / rma.peto fit (the
one-row table `intrcpt`).
"""
function coef(s::SummaryRmaX; kwargs...)
    x = getfield(s, :x)
    if x isa RmaLs
        u = x.uni
        tb = _coef_table(u.coefnames, u.beta, u.se, u.zval, u.pval, u.ci_lb, u.ci_ub, u.test, u.dfs)
        ta = _coef_table(x.alphanames, x.alpha, x.se_alpha, x.zval_alpha, x.pval_alpha, x.ci_lb_alpha, x.ci_ub_alpha, u.test, x.ddf_alpha)
        return (beta=tb, alpha=ta)
    end
    return _coef_table(["intrcpt"], [x.beta], [x.se], [x.zval], [x.pval], [x.ci_lb], [x.ci_ub], "z", missing)
end

"""
    coef(x::PermutestRmaUni)

R: `coef()` of a permutest result: the coefficient table with the permutation p-values.
"""
coef(x::PermutestRmaUni; kwargs...) =
    _coef_table(x.coefnames, x.beta, x.se, x.zval, x.pval, x.ci_lb, x.ci_ub, x.test, x.dfs)
