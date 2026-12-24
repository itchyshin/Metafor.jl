# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S2: rma_mh() (Mantel-Haenszel) and rma_peto() (Peto's one-step method) for 2x2 tables / person-time data.
# Translated line by line from metafor R/rma.mh.r and R/rma.peto.r (5.3-4), Copyright (C) Wolfgang Viechtbauer.
# Arguments are given as keywords (vectors, or column names looked up in `data`).

"""
    RmaMh

Result of [`rma_mh`](@ref). Field names follow R's `rma.mh` object (`.` replaced by `_`): `beta`, `se`, `zval`, `pval`,
`ci_lb`, `ci_ub`, `vb`, `tau2` (0), `QE`, `QEp`, `I2`, `H2`, `CO`, `COp`, `MH`, `MHp`, `BD`, `BDp`, `TA`, `TAp`, `k`, `k_f`,
`k_yi`, `k_pos`, `k_all`, `yi`, `vi`, `yi_f`, `vi_f`, `ni`, `ni_f`, `not_na`, `not_na_yivi`, `slab`, `slab_null`, `ids`,
`add`, `to`, `drop00`, `correct`, `measure`, `fit_stats`. `beta` is a scalar (NaN when undefined); statistics that R
reports as NA are `missing`.
"""
struct RmaMh <: Rma
    beta::Float64
    se::Float64
    zval::Float64
    pval::Float64
    ci_lb::Float64
    ci_ub::Float64
    vb::Matrix{Float64}
    tau2::Float64
    QE::Float64
    QEp::Float64
    I2::Float64
    H2::Float64
    CO::Union{Missing,Float64}
    COp::Union{Missing,Float64}
    MH::Union{Missing,Float64}
    MHp::Union{Missing,Float64}
    BD::Union{Missing,Float64}
    BDp::Union{Missing,Float64}
    TA::Union{Missing,Float64}
    TAp::Union{Missing,Float64}
    k::Int
    k_f::Int
    k_yi::Int
    k_pos::Union{Missing,Int}
    p::Int
    parms::Int
    measure::String
    method::String
    level::Float64
    yi::Vector{Float64}
    vi::Vector{Float64}
    fit_stats::NamedTuple{(:ML, :REML),Tuple{Vector{Float64},Vector{Float64}}}
    # additions
    k_all::Int
    yi_f::Vector{Float64}
    vi_f::Vector{Float64}
    ni::Vector{Float64}
    ni_f::Vector{Float64}
    not_na::Vector{Bool}
    not_na_yivi::Vector{Bool}
    ids::Vector{Int}
    slab::Vector{String}
    slab_null::Bool
    add::Vector{Float64}
    to::Vector{String}
    drop00::Vector{Bool}
    correct::Bool
    outdat_f::NamedTuple
    outdat::NamedTuple
end

"""
    RmaPeto

Result of [`rma_peto`](@ref): same fields as [`RmaMh`](@ref) without the Mantel-Haenszel tests (`CO`, `MH`, `BD`, `TA`).
"""
struct RmaPeto <: Rma
    beta::Float64
    se::Float64
    zval::Float64
    pval::Float64
    ci_lb::Float64
    ci_ub::Float64
    vb::Matrix{Float64}
    tau2::Float64
    QE::Float64
    QEp::Float64
    I2::Float64
    H2::Float64
    k::Int
    k_f::Int
    k_yi::Int
    k_pos::Int
    p::Int
    parms::Int
    measure::String
    method::String
    level::Float64
    yi::Vector{Float64}
    vi::Vector{Float64}
    fit_stats::NamedTuple{(:ML, :REML),Tuple{Vector{Float64},Vector{Float64}}}
    # additions
    k_all::Int
    yi_f::Vector{Float64}
    vi_f::Vector{Float64}
    ni::Vector{Float64}
    ni_f::Vector{Float64}
    not_na::Vector{Bool}
    not_na_yivi::Vector{Bool}
    ids::Vector{Int}
    slab::Vector{String}
    slab_null::Bool
    add::Vector{Float64}
    to::Vector{String}
    drop00::Vector{Bool}
    outdat_f::NamedTuple
    outdat::NamedTuple
end

const _MHLike = Union{RmaMh,RmaPeto}
# R fields that are aliases of stored ones
function Base.getproperty(x::_MHLike, s::Symbol)
    s === :k_eff && return getfield(x, :k)
    s === :p_eff && return getfield(x, :p)
    s === :test && return "z"
    s === :ddf && return missing
    s === :dfs && return missing
    s === :weighted && return true
    s === :int_only && return true
    s === :int_incl && return true
    s === :intercept && return true
    s === :btt && return [1]
    s === :m && return 1
    s === :tau2_f && return 0.0
    s === :coefnames && return ["intrcpt"]
    s === :X_f && return ones(getfield(x, :k_f), 1)
    s === :X && return ones(getfield(x, :k), 1)
    s === :coef_na && return [false]
    return getfield(x, s)
end
Base.propertynames(x::_MHLike, private::Bool=false) = (fieldnames(typeof(x))..., :k_eff, :p_eff, :test, :ddf, :dfs, :weighted,
                                                       :int_only, :int_incl, :intercept, :btt, :m, :tau2_f, :coefnames, :X_f, :X, :coef_na)

# argument given as a vector, or as a column name looked up in `data` (R: .getx)
function _getx(v, data)
    v === nothing && return nothing
    if v isa Symbol || v isa AbstractString
        data === nothing && throw(ArgumentError("Cannot find the object/variable ('$v') specified."))
        # a DataFrame, an escalc() result or another table: its columns (as rma_uni() reads 'data')
        data isa Union{AbstractDict,NamedTuple} || (data = _fit_data(data))
        haskey(data, Symbol(v)) || throw(ArgumentError("Cannot find the object/variable ('$v') specified."))
        v = data[Symbol(v)]
    end
    v isa AbstractVector && any(x -> x isa AbstractString, v) && throw(ArgumentError("The object/variable specified is not numeric."))
    return _tovec(v)
end

# R: .chksubset() -> logical mask of length k (the checks and messages of `_subset_idx`, rma_uni.jl)
function _chksubset(x, k::Int)
    x === nothing && return nothing
    ix = _subset_idx(x, k)
    return Bool[i in ix for i in 1:k]
end

# R evaluates `slab` inside `data`: a Symbol (or a String naming a column) picks that column of `data`
function _slab_from_data(slab, data)
    data === nothing && return slab
    (slab isa Symbol || slab isa AbstractString) || return slab
    cols = data isa Union{AbstractDict,NamedTuple} ? data : _fit_data(data)
    haskey(cols, Symbol(slab)) || return slab
    v = cols[Symbol(slab)]
    return v isa AbstractVector ? collect(v) : v
end

# R: slab handling shared by rma.mh / rma.peto (and rma.uni)
function _slab_setup(slab, k)
    if slab === nothing
        return string.(1:k), true
    end
    slab isa AbstractVector || (slab = [slab])
    any(z -> ismissing(z) || (z isa Real && isnan(z)), slab) && throw(ArgumentError("NAs in study labels."))
    length(slab) == k || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the dataset ($k)."))
    return String[_slabtext(z) for z in slab], false
end

function _pair(x, what, fn="rma.mh")
    xv = (x isa Tuple || x isa AbstractVector) ? collect(x) : [x]
    if length(xv) == 1
        xv = [xv[1], what == "add" ? 0.0 : what == "to" ? "none" : false]
    end
    length(xv) == 2 || throw(ArgumentError("Argument '$what' should specify one or two values (see 'help($fn)')."))
    return xv[1], xv[2]
end

# add/to procedure of the 2nd element on the 2x2 tables (or the two person-time counts)
function _mh_cc(ai, bi, ci, di, to, add)
    if to == "all"
        ai = ai .+ add; bi = bi .+ add; ci = ci .+ add; di = di .+ add
    elseif to == "only0"
        id0 = (ai .== 0) .| (bi .== 0) .| (ci .== 0) .| (di .== 0)
        ai = ai .+ add .* id0; bi = bi .+ add .* id0; ci = ci .+ add .* id0; di = di .+ add .* id0
    elseif to == "if0all"
        if any((ai .== 0) .| (bi .== 0) .| (ci .== 0) .| (di .== 0))
            ai = ai .+ add; bi = bi .+ add; ci = ci .+ add; di = di .+ add
        end
    end
    return ai, bi, ci, di
end
function _mh_cc2(x1, x2, to, add)
    if to == "all"
        x1 = x1 .+ add; x2 = x2 .+ add
    elseif to == "only0"
        id0 = (x1 .== 0) .| (x2 .== 0)
        x1 = x1 .+ add .* id0; x2 = x2 .+ add .* id0
    elseif to == "if0all"
        if any((x1 .== 0) .| (x2 .== 0))
            x1 = x1 .+ add; x2 = x2 .+ add
        end
    end
    return x1, x2
end

function _fixed_fitstats(yi, vi, QE, k_yi)
    if k_yi >= 1
        wi = 1 ./ vi
        ll_ML = -k_yi / 2 * log(2π) - sum(log.(vi)) / 2 - QE / 2
        ll_REML = -(k_yi - 1) / 2 * log(2π) + log(k_yi) / 2 - sum(log.(vi)) / 2 - log(sum(wi)) / 2 - QE / 2
        dev_ML = any(<=(0), vi) ? -2 * ll_ML : -2 * (ll_ML - sum(logpdf.(Normal.(yi, sqrt.(vi)), yi)))
        AIC_ML = -2 * ll_ML + 2
        BIC_ML = -2 * ll_ML + log(k_yi)
        AICc_ML = -2 * ll_ML + 2 * max(k_yi, 3) / (max(k_yi, 3) - 2)
        dev_REML = -2 * (ll_REML - 0)
        AIC_REML = -2 * ll_REML + 2
        BIC_REML = -2 * ll_REML + log(k_yi - 1)
        AICc_REML = -2 * ll_REML + 2 * max(k_yi - 1, 3) / (max(k_yi - 1, 3) - 2)
        return (ML=[ll_ML, dev_ML, AIC_ML, BIC_ML, AICc_ML], REML=[ll_REML, dev_REML, AIC_REML, BIC_REML, AICc_REML])
    end
    return (ML=fill(NaN, 5), REML=fill(NaN, 5))
end

# validation of add / to / drop00 (each: scalar or 2 values; 1st for escalc(), 2nd for the MH / Peto method)
function _mh_prepare(add, to, drop00, fn="rma.mh")
    add1, add2 = _pair(add, "add", fn); to1, to2 = _pair(to, "to", fn); d1, d2 = _pair(drop00, "drop00", fn)
    to1 in ("all", "only0", "if0all", "none") || throw(ArgumentError("Unknown 'to' argument specified."))
    to2 in ("all", "only0", "if0all", "none") || throw(ArgumentError("Unknown 'to' argument specified."))
    (add1 isa Real && add2 isa Real) || throw(ArgumentError("Argument 'add' should specify one or two numeric values."))
    (d1 isa Bool && d2 isa Bool) || throw(ArgumentError("Argument 'drop00' should specify one or two logical values."))
    return (add1=float(add1), add2=float(add2), to1=String(to1), to2=String(to2), d1=d1, d2=d2)
end

"""
    rma_mh(; ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, measure="OR", data, slab, subset, add=1/2, to="only0",
           drop00=true, correct=true, level=95, verbose=false, digits, na_action="na.omit") -> RmaMh

Mantel-Haenszel meta-analysis for `measure` in `"OR"`, `"RR"`, `"RD"` (2x2 tables) and `"IRR"`, `"IRD"` (person-time data).
Translation of R's `rma.mh()`. `add`, `to`, `drop00` may be scalars or 2-element vectors (1st: for `escalc`, 2nd: for the MH
method). Vectors may be given directly or as column names (Symbol / String) of `data`. `na_action` ("na.omit", "na.exclude",
"na.pass", "na.fail") is R's `options(na.action)`: "na.fail" stops when a table has a missing count.
"""
rma_mh(; kwargs...) = _record_mhpeto_call!(_rma_mh_fit(; kwargs...), rma_mh, (; kwargs...))   # R: x$call

# R: na.act <- getOption("na.action"); here the 'na_action' argument (as in rma_uni, rma_mv and rma_glmm)
function _mh_naact(na_action)
    na = String(na_action)
    na in ("na.omit", "na.exclude", "na.fail", "na.pass") || throw(ArgumentError("Unknown 'na.action' specified under options()."))
    return na
end

# R: sqrt() of a negative number is NaN with the warning "NaNs produced". The variance of the RR and RD estimates is a
# difference of sums and can round to a tiny negative number (every study with all events in both groups).
_mh_sqrt(v) = v < 0 ? (@warn "NaNs produced"; NaN) : sqrt(v)

function _rma_mh_fit(; ai=nothing, bi=nothing, ci=nothing, di=nothing, n1i=nothing, n2i=nothing,
                x1i=nothing, x2i=nothing, t1i=nothing, t2i=nothing,
                measure::AbstractString="OR", data=nothing, slab=nothing, subset=nothing,
                add=1 / 2, to="only0", drop00=true, correct::Bool=true, level=95, verbose=false, digits=nothing, na_action="na.omit", kwargs...)
    na_action = _mh_naact(na_action)
    # R: .chkdots(ddd, c("outlist", "onlyo1", "addyi", "addvi", "time"))
    _warn_extra([replace(string(k), "_" => ".") for k in keys(kwargs) if !(k in (:outlist, :onlyo1, :addyi, :addvi, :time))])
    slab = _slab_from_data(slab, data)
    measure = String(measure)
    measure in ("OR", "RR", "RD", "IRR", "IRD") ||
        throw(ArgumentError("Mantel-Haenszel method can only be used with measures OR, RR, RD, IRR, and IRD."))
    pr = _mh_prepare(add, to, drop00)
    addv = [pr.add1, pr.add2]; tov = [pr.to1, pr.to2]; dropv = [pr.d1, pr.d2]
    onlyo1 = get(kwargs, :onlyo1, false); addyi = get(kwargs, :addyi, true); addvi = get(kwargs, :addvi, true)
    kw_es = (onlyo1=onlyo1, addyi=addyi, addvi=addvi)
    local ai_, bi_, ci_, di_, x1_, x2_, t1_, t2_, ni, ni_f, yi, vi, yi_f, vi_f, k, k_f, k_all, ids, slabv, slab_null, not_na
    local outdat_f
    if measure in ("RR", "OR", "RD")
        ai_ = _getx(ai, data); bi_ = _getx(bi, data); ci_ = _getx(ci, data); di_ = _getx(di, data)
        n1_ = _getx(n1i, data); n2_ = _getx(n2i, data)
        bi_ === nothing && n1_ !== nothing && ai_ !== nothing && (bi_ = n1_ .- ai_)
        di_ === nothing && n2_ !== nothing && ci_ !== nothing && (di_ = n2_ .- ci_)
        (ai_ === nothing || bi_ === nothing || ci_ === nothing || di_ === nothing || isempty(ai_) || isempty(bi_) || isempty(ci_) || isempty(di_)) &&
            throw(ArgumentError("Must specify arguments ai, bi, ci, di (or ai, ci, n1i, n2i) for this measure."))
        ni = ai_ .+ bi_ .+ ci_ .+ di_
        k = length(ai_); k_all = k
        ids = collect(1:k)
        slabv, slab_null = _slab_setup(slab, k)
        subs = _chksubset(subset, k)
        if subs !== nothing
            ix = findall(subs)
            ai_ = ai_[ix]; bi_ = bi_[ix]; ci_ = ci_[ix]; di_ = di_[ix]; ni = ni[ix]; slabv = slabv[ix]; ids = ids[ix]
            k = length(ix)
        end
        allunique(slabv) || (slabv = _make_unique(slabv))
        dat = escalc(measure; ai=ai_, bi=bi_, ci=ci_, di=di_, add=pr.add1, to=pr.to1, drop00=pr.d1, kw_es...)
        yi = Float64[ismissing(v) ? NaN : v for v in dat.yi]; vi = Float64[ismissing(v) ? NaN : v for v in dat.vi]
        if pr.d2
            id00 = ((ai_ .== 0) .& (ci_ .== 0)) .| ((bi_ .== 0) .& (di_ .== 0))
            ai_ = copy(ai_); bi_ = copy(bi_); ci_ = copy(ci_); di_ = copy(di_)
            ai_[id00] .= NaN; bi_[id00] .= NaN; ci_[id00] .= NaN; di_[id00] .= NaN
        end
        outdat_f = (ai=copy(ai_), bi=copy(bi_), ci=copy(ci_), di=copy(di_))
        yi_f = copy(yi); vi_f = copy(vi); ni_f = copy(ni); k_f = k
        has_na = isnan.(ai_) .| isnan.(bi_) .| isnan.(ci_) .| isnan.(di_)
        not_na = .!has_na
        if any(has_na)
            na_action == "na.fail" && throw(ArgumentError("Missing values in tables."))
            n = sum(has_na)
            ai_ = ai_[not_na]; bi_ = bi_[not_na]; ci_ = ci_[not_na]; di_ = di_[not_na]
            k = length(ai_)
            @warn "$n $(n > 1 ? "studies" : "study") with NAs omitted from model fitting."
        end
        k < 1 && throw(ArgumentError("Processing terminated since k = 0."))
        yivi_na = isnan.(yi) .| isnan.(vi)
        not_na_yivi = .!yivi_na
        if any(yivi_na)
            na_action == "na.fail" && throw(ArgumentError("Missing yi/vi values."))
            yi = yi[not_na_yivi]; vi = vi[not_na_yivi]; ni = ni[not_na_yivi]
            @warn "Some yi/vi values are NA."
        end
        k_yi = length(yi)
        ai_, bi_, ci_, di_ = _mh_cc(ai_, bi_, ci_, di_, pr.to2, pr.add2)
        n1 = ai_ .+ bi_; n2 = ci_ .+ di_; Ni = ai_ .+ bi_ .+ ci_ .+ di_
    else
        x1_ = _getx(x1i, data); x2_ = _getx(x2i, data); t1_ = _getx(t1i, data); t2_ = _getx(t2i, data)
        (x1_ === nothing || x2_ === nothing || t1_ === nothing || t2_ === nothing || isempty(x1_) || isempty(x2_) || isempty(t1_) || isempty(t2_)) &&
            throw(ArgumentError("Must specify arguments x1i, x2i, t1i, t2i for this measure."))
        ni = t1_ .+ t2_
        k = length(x1_); k_all = k
        ids = collect(1:k)
        slabv, slab_null = _slab_setup(slab, k)
        subs = _chksubset(subset, k)
        if subs !== nothing
            ix = findall(subs)
            x1_ = x1_[ix]; x2_ = x2_[ix]; t1_ = t1_[ix]; t2_ = t2_[ix]; ni = ni[ix]; slabv = slabv[ix]; ids = ids[ix]
            k = length(ix)
        end
        allunique(slabv) || (slabv = _make_unique(slabv))
        dat = escalc(measure; x1i=x1_, x2i=x2_, t1i=t1_, t2i=t2_, add=pr.add1, to=pr.to1, drop00=pr.d1, kw_es...)
        yi = Float64[ismissing(v) ? NaN : v for v in dat.yi]; vi = Float64[ismissing(v) ? NaN : v for v in dat.vi]
        if pr.d2
            id00 = (x1_ .== 0) .& (x2_ .== 0)
            x1_ = copy(x1_); x2_ = copy(x2_)
            x1_[id00] .= NaN; x2_[id00] .= NaN
        end
        outdat_f = (x1i=copy(x1_), x2i=copy(x2_), t1i=copy(t1_), t2i=copy(t2_))
        yi_f = copy(yi); vi_f = copy(vi); ni_f = copy(ni); k_f = k
        has_na = isnan.(x1_) .| isnan.(x2_) .| isnan.(t1_) .| isnan.(t2_)
        not_na = .!has_na
        if any(has_na)
            na_action == "na.fail" && throw(ArgumentError("Missing values in tables."))
            n = sum(has_na)
            x1_ = x1_[not_na]; x2_ = x2_[not_na]; t1_ = t1_[not_na]; t2_ = t2_[not_na]
            k = length(x1_)
            @warn "$n $(n > 1 ? "studies" : "study") with NAs omitted from model fitting."
        end
        k < 1 && throw(ArgumentError("Processing terminated since k = 0."))
        yivi_na = isnan.(yi) .| isnan.(vi)
        not_na_yivi = .!yivi_na
        if any(yivi_na)
            na_action == "na.fail" && throw(ArgumentError("Missing yi/vi values."))
            yi = yi[not_na_yivi]; vi = vi[not_na_yivi]; ni = ni[not_na_yivi]
            @warn "Some yi/vi values are NA."
        end
        k_yi = length(yi)
        x1_, x2_ = _mh_cc2(x1_, x2_, pr.to2, pr.add2)
        Ti = t1_ .+ t2_
    end
    alpha = _level(level)
    zc = _qnorm_upper(alpha / 2)
    CO = COp = MH = MHp = BD = BDp = TA = TAp = missing
    k_pos = missing
    beta = NaN; se = NaN; zval = NaN; pval = NaN; ci_lb = NaN; ci_ub = NaN
    if measure == "OR"
        ai, bi, ci, di = ai_, bi_, ci_, di_
        Pi = ai ./ Ni .+ di ./ Ni; Qi = bi ./ Ni .+ ci ./ Ni
        Ri = (ai ./ Ni) .* di; Si = (bi ./ Ni) .* ci
        R = sum(Ri); S = sum(Si)
        beta_exp = NaN
        if !(R == 0 || S == 0)
            beta_exp = R / S
            beta = log(beta_exp)
            se = sqrt(1 / 2 * (sum(Pi .* Ri) / R^2 + sum(Pi .* Si .+ Qi .* Ri) / (R * S) + sum(Qi .* Si) / S^2))
            zval = beta / se; pval = _pnorm_two_sided(zval)
            ci_lb = beta - zc * se; ci_ub = beta + zc * se
        end
        xt = ai .+ ci; yt = bi .+ di
        if !(sum(xt) == 0 || sum(yt) == 0)
            cc = correct ? 0.5 : 0.0
            CO = (abs(sum(ai .- (n1 ./ Ni) .* xt)) - cc)^2 / sum((n1 ./ Ni) .* (n2 ./ Ni) .* (xt .* (yt ./ Ni)))
            COp = _pchisq_upper(CO, 1)
            MH = (abs(sum(ai .- (n1 ./ Ni) .* xt)) - cc)^2 / sum((n1 ./ Ni) .* (n2 ./ Ni) .* (xt .* (yt ./ (Ni .- 1))))
            MHp = _pchisq_upper(MH, 1)
        end
        if isnan(beta)
            BD = TA = BDp = TAp = missing; k_pos = 0
        else
            if beta_exp == 1
                N11 = (n1 ./ Ni) .* xt
            else
                A = beta_exp .* (n1 .+ xt) .+ (n2 .- xt)
                B = sqrt.(A .^ 2 .- 4 .* n1 .* xt .* beta_exp .* (beta_exp - 1))
                N11 = (A .- B) ./ (2 * (beta_exp - 1))
            end
            pos = (N11 .> 0) .& (xt .> 0) .& (yt .> 0)
            k_pos = sum(pos)
            N11 = N11[pos]
            N12 = n1[pos] .- N11; N21 = xt[pos] .- N11; N22 = N11 .- n1[pos] .- xt[pos] .+ Ni[pos]
            den = (1 ./ N11 .+ 1 ./ N12 .+ 1 ./ N21 .+ 1 ./ N22) .^ (-1)
            BD = max(0.0, sum((ai[pos] .- N11) .^ 2 ./ den))
            TA = max(0.0, BD - sum(ai[pos] .- N11)^2 / sum(den))
            if k_pos > 1
                BDp = _pchisq_upper(BD, k_pos - 1); TAp = _pchisq_upper(TA, k_pos - 1)
            end
        end
    elseif measure == "RR"
        ai, bi, ci, di = ai_, bi_, ci_, di_
        R = sum(ai .* (n2 ./ Ni)); S = sum(ci .* (n1 ./ Ni))
        if !(sum(ai) == 0 || sum(ci) == 0)
            beta = log(R / S)
            se = _mh_sqrt(sum((n1 ./ Ni) .* (n2 ./ Ni) .* (ai .+ ci) .- (ai ./ Ni) .* ci) / (R * S))
            zval = beta / se; pval = _pnorm_two_sided(zval)
            ci_lb = beta - zc * se; ci_ub = beta + zc * se
        end
    elseif measure == "RD"
        ai, bi, ci, di = ai_, bi_, ci_, di_
        beta = sum(ai .* (n2 ./ Ni) .- ci .* (n1 ./ Ni)) / sum(n1 .* (n2 ./ Ni))
        se = _mh_sqrt((beta * sum(ci .* (n1 ./ Ni) .^ 2 .- ai .* (n2 ./ Ni) .^ 2 .+ (n1 ./ Ni) .* (n2 ./ Ni) .* (n2 .- n1) ./ 2) +
                   sum(ai .* (n2 .- ci) ./ Ni .+ ci .* (n1 .- ai) ./ Ni) / 2) / sum(n1 .* (n2 ./ Ni))^2)
        zval = beta / se; pval = _pnorm_two_sided(zval)
        ci_lb = beta - zc * se; ci_ub = beta + zc * se
    elseif measure == "IRR"
        R = sum(x1_ .* (t2_ ./ Ti)); S = sum(x2_ .* (t1_ ./ Ti))
        if !(sum(x1_) == 0 || sum(x2_) == 0)
            beta = log(R / S)
            se = sqrt(sum((t1_ ./ Ti) .* (t2_ ./ Ti) .* (x1_ .+ x2_)) / (R * S))
            zval = beta / se; pval = _pnorm_two_sided(zval)
            ci_lb = beta - zc * se; ci_ub = beta + zc * se
        end
        xt = x1_ .+ x2_
        if !(sum(xt) == 0)
            cc = correct ? 0.5 : 0.0
            MH = (abs(sum(x1_ .- xt .* (t1_ ./ Ti))) - cc)^2 / sum(xt .* (t1_ ./ Ti) .* (t2_ ./ Ti))
            MHp = _pchisq_upper(MH, 1)
        end
    else  # IRD
        beta = sum((x1_ .* t2_ .- x2_ .* t1_) ./ Ti) / sum((t1_ ./ Ti) .* t2_)
        se = sqrt(sum(((t1_ ./ Ti) .* t2_) .^ 2 .* (x1_ ./ t1_ .^ 2 .+ x2_ ./ t2_ .^ 2))) / sum((t1_ ./ Ti) .* t2_)
        zval = beta / se; pval = _pnorm_two_sided(zval)
        ci_lb = beta - zc * se; ci_ub = beta + zc * se
    end
    wi = 1 ./ vi
    if k_yi > 1
        QE = max(0.0, sum(wi .* (yi .- beta) .^ 2))
        QEp = _pchisq_upper(QE, k_yi - 1)
        I2 = max(0.0, 100 * (QE - (k_yi - 1)) / QE)
        H2 = QE / (k_yi - 1)
    else
        QE = 0.0; QEp = 1.0; I2 = 0.0; H2 = 1.0
    end
    res = RmaMh(beta, se, zval, pval, ci_lb, ci_ub, fill(se^2, 1, 1), 0.0, QE, QEp, I2, H2,
                 CO, COp, MH, MHp, BD, BDp, TA, TAp, k, k_f, k_yi, k_pos, 1, 1, measure, "FE", alpha, yi, vi,
                 _fixed_fitstats(yi, vi, QE, k_yi),
                 k_all, yi_f, vi_f, ni, ni_f, Bool.(not_na), Bool.(not_na_yivi), ids, slabv, slab_null,
                 addv, tov, dropv, correct, outdat_f,
                 measure in ("IRR", "IRD") ? (x1i=x1_, x2i=x2_, t1i=t1_, t2i=t2_) : (ai=ai_, bi=bi_, ci=ci_, di=di_))
    _set_fit_digits!(res, digits)                      # R: x$digits
    return res
end

"""
    rma_peto(; ai, bi, ci, di, n1i, n2i, data, slab, subset, add=1/2, to="only0", drop00=true, level=95, verbose=false,
             digits, na_action="na.omit") -> RmaPeto

Peto's one-step method for the odds ratio of 2x2 tables. Translation of R's `rma.peto()`. `na_action` is as in [`rma_mh`](@ref).
"""
rma_peto(; kwargs...) = _record_mhpeto_call!(_rma_peto_fit(; kwargs...), rma_peto, (; kwargs...))   # R: x$call

function _rma_peto_fit(; ai=nothing, bi=nothing, ci=nothing, di=nothing, n1i=nothing, n2i=nothing,
                  data=nothing, slab=nothing, subset=nothing,
                  add=1 / 2, to="only0", drop00=true, level=95, verbose=false, digits=nothing, na_action="na.omit", kwargs...)
    na_action = _mh_naact(na_action)
    # R: .chkdots(ddd, c("outlist", "time"))
    _warn_extra([replace(string(k), "_" => ".") for k in keys(kwargs) if !(k in (:outlist, :time))])
    slab = _slab_from_data(slab, data)
    pr = _mh_prepare(add, to, drop00, "rma.peto")
    addv = [pr.add1, pr.add2]; tov = [pr.to1, pr.to2]; dropv = [pr.d1, pr.d2]
    ai_ = _getx(ai, data); bi_ = _getx(bi, data); ci_ = _getx(ci, data); di_ = _getx(di, data)
    n1_ = _getx(n1i, data); n2_ = _getx(n2i, data)
    bi_ === nothing && n1_ !== nothing && ai_ !== nothing && (bi_ = n1_ .- ai_)
    di_ === nothing && n2_ !== nothing && ci_ !== nothing && (di_ = n2_ .- ci_)
    (ai_ === nothing || bi_ === nothing || ci_ === nothing || di_ === nothing || isempty(ai_) || isempty(bi_) || isempty(ci_) || isempty(di_)) &&
        throw(ArgumentError("Must specify arguments ai, bi, ci, di (or ai, ci, n1i, n2i)."))
    ni = ai_ .+ bi_ .+ ci_ .+ di_
    k = length(ai_); k_all = k
    ids = collect(1:k)
    slabv, slab_null = _slab_setup(slab, k)
    subs = _chksubset(subset, k)
    if subs !== nothing
        ix = findall(subs)
        ai_ = ai_[ix]; bi_ = bi_[ix]; ci_ = ci_[ix]; di_ = di_[ix]; ni = ni[ix]; slabv = slabv[ix]; ids = ids[ix]
        k = length(ix)
    end
    allunique(slabv) || (slabv = _make_unique(slabv))
    dat = escalc("PETO"; ai=ai_, bi=bi_, ci=ci_, di=di_, add=pr.add1, to=pr.to1, drop00=pr.d1)
    yi = Float64[ismissing(v) ? NaN : v for v in dat.yi]; vi = Float64[ismissing(v) ? NaN : v for v in dat.vi]
    if pr.d2
        id00 = ((ai_ .== 0) .& (ci_ .== 0)) .| ((bi_ .== 0) .& (di_ .== 0))
        ai_ = copy(ai_); bi_ = copy(bi_); ci_ = copy(ci_); di_ = copy(di_)
        ai_[id00] .= NaN; bi_[id00] .= NaN; ci_[id00] .= NaN; di_[id00] .= NaN
    end
    outdat_f = (ai=copy(ai_), bi=copy(bi_), ci=copy(ci_), di=copy(di_))
    yi_f = copy(yi); vi_f = copy(vi); ni_f = copy(ni); k_f = k
    has_na = isnan.(ai_) .| isnan.(bi_) .| isnan.(ci_) .| isnan.(di_)
    not_na = .!has_na
    if any(has_na)
        na_action == "na.fail" && throw(ArgumentError("Missing values in tables."))
        n = sum(has_na)
        ai_ = ai_[not_na]; bi_ = bi_[not_na]; ci_ = ci_[not_na]; di_ = di_[not_na]
        k = length(ai_)
        @warn "$n $(n > 1 ? "studies" : "study") with NAs omitted from model fitting."
    end
    k < 1 && throw(ArgumentError("Processing terminated since k = 0."))
    yivi_na = isnan.(yi) .| isnan.(vi)
    not_na_yivi = .!yivi_na
    if any(yivi_na)
        na_action == "na.fail" && throw(ArgumentError("Missing yi/vi values."))
        yi = yi[not_na_yivi]; vi = vi[not_na_yivi]; ni = ni[not_na_yivi]
        @warn "Some yi/vi values are NA."
    end
    k_yi = length(yi)
    ai, bi, ci, di = _mh_cc(ai_, bi_, ci_, di_, pr.to2, pr.add2)
    n1 = ai .+ bi; n2 = ci .+ di; Ni = ai .+ bi .+ ci .+ di
    alpha = _level(level)
    xt = ai .+ ci; yt = bi .+ di
    Ei = xt .* n1 ./ Ni
    Vi = xt .* yt .* (n1 ./ Ni) .* (n2 ./ Ni) ./ (Ni .- 1)
    sumVi = sum(Vi)
    sumVi == 0 && throw(ArgumentError("One of the two outcomes never occurred in any of the tables. Peto's method cannot be used."))
    beta = sum(ai .- Ei) / sumVi
    se = sqrt(1 / sumVi)
    zval = beta / se; pval = _pnorm_two_sided(zval)
    zc = _qnorm_upper(alpha / 2)
    k_pos = sum(Vi .> 0)
    keep = Vi .!= 0
    QE = max(0.0, sum((ai[keep] .- Ei[keep]) .^ 2 ./ Vi[keep]) - sum(ai[keep] .- Ei[keep])^2 / sum(Vi[keep]))
    if k_pos > 1
        QEp = _pchisq_upper(QE, k_yi - 1)
        I2 = max(0.0, 100 * (QE - (k_yi - 1)) / QE)
        H2 = QE / (k_yi - 1)
    else
        QEp = 1.0; I2 = 0.0; H2 = 1.0
    end
    wi = 1 ./ vi
    RSS = sum(wi .* (yi .- beta) .^ 2)
    res = RmaPeto(beta, se, zval, pval, beta - zc * se, beta + zc * se, fill(se^2, 1, 1), 0.0, QE, QEp, I2, H2,
                   k, k_f, k_yi, k_pos, 1, 1, "PETO", "FE", alpha, yi, vi, _fixed_fitstats(yi, vi, RSS, k_yi),
                   k_all, yi_f, vi_f, ni, ni_f, Bool.(not_na), Bool.(not_na_yivi), ids, slabv, slab_null, addv, tov, dropv, outdat_f, (ai=ai, bi=bi, ci=ci, di=di))
    _set_fit_digits!(res, digits)                      # R: x$digits
    return res
end

include("print_rma.jl")   # R-faithful printing (rtext)
