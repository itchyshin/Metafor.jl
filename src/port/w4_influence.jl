# SPDX-License-Identifier: GPL-2.0-or-later
#
# W4 group "influence" (submodule W4Influence): leave1out / cumul / hatvalues / weights / rstandard /
# rstudent / influence / cooks_distance / dfbetas for rma.uni, rma.mh, rma.peto and rma.mv, ported from
# metafor 5.3-4 (pinned commit 0031b3e): leave1out.rma.{uni,mh,peto}.r, cumul.rma.{uni,mh,peto}.r,
# hatvalues.rma.{uni,mv}.r, weights.rma.uni.r, rstandard.rma.{uni,mh,peto,mv}.r,
# rstudent.rma.{uni,mh,peto,mv}.r, influence.rma.uni.r, cooks.distance.rma.{uni,mv}.r,
# dfbetas.rma.{uni,mv}.r and .rstudent/.cooks.distance/.dfbetas.rma.mv (misc.func.hidden.rma.mv.r).
# Original R code Copyright (C) Wolfgang Viechtbauer; distributed here under GPL-2.0-or-later.
#
# Results are Dict{String,Any} keyed by R's names ("ci.lb", "cook.d", ...), like R's list.rma objects.
# R's options(na.action=) is the keyword `na_action` ("na.omit" default, "na.exclude", "na.pass", "na.fail").
# The pilot RmaMh / RmaPeto / RmaMv structs do not keep the data that these methods refit on, so fit with
# rma_mh_w4 / rma_peto_w4 / rma_mv_w4 (they call the pilot functions and keep R's outdat.f / mf.r).
# Include inside Metafor (`include("w4_influence.jl")`) or after it in Main; both resolve `..Metafor`.

module W4Influence

using LinearAlgebra, Logging, Distributions
using ..Metafor
import ..Metafor: leave1out, hatvalues, weights, rstandard, rstudent, influence, cooks_distance, dfbetas
# These are the package generics: the W4 methods (RmaUni, RmaMv, W4 wrappers) are more specific than the W2 methods for Rma
# (which keep serving rma.ls, rma.mh, rma.peto). Decision 2026-11-27: W4 influence versions are the public ones for rma.uni.
using ..Metafor: RmaUni, RmaMh, RmaPeto, RmaMv, rma_uni, rma_mh, rma_peto, rma_mv, escalc,
                     _invcalc, _set_btt, _mh_cc, _pair

export leave1out, cumul, hatvalues, weights, rstandard, rstudent, influence, cooks_distance, dfbetas,
       rma_mh_w4, rma_peto_w4, rma_mv_w4, W4Mh, W4Mv

const EPS = eps(Float64)

# Result container: a Dict with R's element names as keys that also answers x.name (as the pilot and W3 code expects).
# Keys with dots are reached with underscores (x.cook_d for "cook.d").
struct PropDict <: AbstractDict{String,Any}
    d::Dict{String,Any}
    ord::Vector{String}      # key order for iteration and propertynames (R's element order); empty = Dict order
end
PropDict(d::Dict{String,Any}) = PropDict(d, String[])
_ordkeys(p::PropDict) = (o = getfield(p, :ord); isempty(o) ? collect(keys(getfield(p, :d))) : [k for k in o if haskey(getfield(p, :d), k)])
Base.length(p::PropDict) = length(getfield(p, :d))
Base.iterate(p::PropDict, st...) = iterate([k => getfield(p, :d)[k] for k in _ordkeys(p)], st...)
Base.getindex(p::PropDict, k) = getfield(p, :d)[k]
Base.setindex!(p::PropDict, v, k) = (getfield(p, :d)[k] = v)
Base.haskey(p::PropDict, k) = haskey(getfield(p, :d), k)
Base.get(p::PropDict, k, default) = get(getfield(p, :d), k, default)
Base.delete!(p::PropDict, k) = (delete!(getfield(p, :d), k); p)
Base.copy(p::PropDict) = PropDict(copy(getfield(p, :d)), copy(getfield(p, :ord)))
function Base.getproperty(p::PropDict, f::Symbol)
    d = getfield(p, :d)
    k = String(f)
    haskey(d, k) && return _pd(d[k])
    k2 = replace(k, "_" => ".")
    haskey(d, k2) && return _pd(d[k2])
    throw(FieldError(PropDict, f))
end
Base.propertynames(p::PropDict, private::Bool=false) = Tuple(Symbol(replace(k, "." => "_")) for k in _ordkeys(p))
_pd(x::Dict{String,Any}) = PropDict(x)
_pd(x::Dict{String,Any}, ord) = PropDict(x, String.(ord))
_pd(x) = x

# Printing: a leave1out() result prints like R's print.list.rma (through the pilot's Leave1outRma printer).
function Base.show(io::IO, m::MIME"text/plain", p::PropDict)
    if haskey(p, "estimate") && haskey(p, "H2") && haskey(p, "Qp") && haskey(p, "slab") && (haskey(p, "zval") || haskey(p, "tval"))
        t = haskey(p, "tval")
        est = Float64.(p["estimate"])
        obj = Metafor.Leave1outRma(est, Float64.(p["se"]), Float64.(t ? p["tval"] : p["zval"]), Float64.(p["pval"]),
                                       Float64.(p["ci.lb"]), Float64.(p["ci.ub"]), Float64.(p["Q"]), Float64.(p["Qp"]),
                                       haskey(p, "tau2") ? Float64.(p["tau2"]) : nothing, Float64.(p["I2"]), Float64.(p["H2"]),
                                       String.(p["slab"]), "", t ? "t" : "z")
        Metafor._L1O_EXTRA[est] = (transf = get(p, "transf", false) === true,)
        return show(io, m, obj)
    end
    return show(io, m, getfield(p, :d))
end

function _na(a)
    s = string(a)
    startswith(s, "na.") || (s = "na." * s)
    s in ("na.omit", "na.exclude", "na.fail", "na.pass") || throw(ArgumentError("Unknown 'na.action' specified under options()."))
    return s
end

_digits(d) = d === nothing ? fill(4.0, 9) : (d isa Number ? fill(float(d), 9) : float.(collect(d)))
_quiet(f) = with_logger(f, NullLogger())

function _psort(lb, ub)
    lb = copy(lb); ub = copy(ub)
    for i in eachindex(lb)
        if !isnan(lb[i]) && !isnan(ub[i]) && lb[i] > ub[i]
            lb[i], ub[i] = ub[i], lb[i]
        end
    end
    return lb, ub
end

_chol2inv(A) = (L = cholesky(Symmetric(Matrix(A))); inv(L))
_chkpd(A) = all(eigvals(Symmetric((A + A') / 2)) .>= EPS)

_isna(z) = z === nothing || z === missing || (z isa AbstractFloat && isnan(z))
# R: base::order(v, decreasing=, na.last=NA): stable, NAs dropped
function _r_order(v; decreasing=false)
    idx = [i for i in eachindex(v) if !_isna(v[i])]
    return sort(idx; by=i -> v[i], rev=decreasing, alg=MergeSort)
end
_unique(v) = unique(collect(v))
_str(z) = z isa AbstractFloat && isinteger(z) ? string(Int(z)) : string(z)

function _expandna!(out, not_na, keys)
    for k in keys
        f = fill(NaN, length(not_na)); f[not_na] = out[k]; out[k] = f
    end
end

# ---------------------------------------------------------------- wrappers keeping the refit data

struct W4Mh
    fit::Union{RmaMh,RmaPeto}
    peto::Bool
    measure::String
    add::Any; to::Any; drop00::Any; correct::Bool; level::Float64
    outdat_f::Dict{String,Vector{Float64}}
    outdat::Dict{String,Vector{Float64}}
    yi_f::Vector{Float64}; vi_f::Vector{Float64}
    not_na::Vector{Bool}; not_na_yivi::Vector{Bool}
    k::Int; k_f::Int; k_all::Int
    slab::Vector{String}; ids::Vector{Int}
end

function _w4mh(fit, peto, measure, ai, bi, ci, di, add, to, drop00, correct, level)
    ai, bi, ci, di = (Float64[_isna(z) ? NaN : z for z in v] for v in (ai, bi, ci, di))
    add1, add2 = _pair(add, "add"); to1, to2 = _pair(to, "to"); d1, d2 = _pair(drop00, "drop00")
    dat = _quiet(() -> escalc(peto ? "PETO" : measure; ai=ai, bi=bi, ci=ci, di=di, add=add1, to=to1, drop00=d1))
    yi = Float64[ismissing(v) ? NaN : v for v in dat.yi]; vi = Float64[ismissing(v) ? NaN : v for v in dat.vi]
    if d2
        id00 = ((ai .== 0) .& (ci .== 0)) .| ((bi .== 0) .& (di .== 0))
        ai = copy(ai); bi = copy(bi); ci = copy(ci); di = copy(di)
        ai[id00] .= NaN; bi[id00] .= NaN; ci[id00] .= NaN; di[id00] .= NaN
    end
    nn = .!(isnan.(ai) .| isnan.(bi) .| isnan.(ci) .| isnan.(di))
    of = Dict("ai" => ai, "bi" => bi, "ci" => ci, "di" => di)
    a, b, c, d = _mh_cc(ai[nn], bi[nn], ci[nn], di[nn], to2, add2)   # R: x$outdat holds the cells after to[2]
    kf = length(ai)
    return W4Mh(fit, peto, peto ? "PETO" : measure, add, to, drop00, correct, float(level), of,
                Dict("ai" => a, "bi" => b, "ci" => c, "di" => d), yi, vi, nn, .!(isnan.(yi) .| isnan.(vi)),
                sum(nn), kf, kf, string.(1:kf), collect(1:kf))
end

"""Pilot `rma_mh` plus the table data R keeps (outdat.f / outdat)."""
function rma_mh_w4(; ai, bi, ci, di, measure="OR", add=1 / 2, to="only0", drop00=true, correct=true, level=95)
    fit = _quiet(() -> rma_mh(; ai=ai, bi=bi, ci=ci, di=di, measure=measure, add=add, to=to, drop00=drop00,
                                correct=correct, level=level))
    return _w4mh(fit, false, String(measure), ai, bi, ci, di, add, to, drop00, correct, level)
end

"""Pilot `rma_peto` plus the table data R keeps (outdat.f / outdat)."""
function rma_peto_w4(; ai, bi, ci, di, add=1 / 2, to="only0", drop00=true, level=95)
    fit = _quiet(() -> rma_peto(; ai=ai, bi=bi, ci=ci, di=di, add=add, to=to, drop00=drop00, level=level))
    return _w4mh(fit, true, "PETO", ai, bi, ci, di, add, to, drop00, false, level)
end

# Under na.fail R's refit stops on NA tables or NA yi/vi, so the refit counts as failed.
function _mh_refit(x::W4Mh, cells, keep, na="na.omit")
    r = _mh_refit0(x, Dict(k => v[keep] for (k, v) in cells))
    (na == "na.fail" && (r.k != r.k_f || r.k_yi != r.k_f)) && throw(ArgumentError("Missing values in tables or yi/vi."))
    return r
end

function _mh_refit0(x::W4Mh, a)
    if x.peto
        return _quiet(() -> rma_peto(; ai=a["ai"], bi=a["bi"], ci=a["ci"], di=a["di"], add=x.add, to=x.to,
                                       drop00=x.drop00, level=x.level))
    end
    return _quiet(() -> rma_mh(; ai=a["ai"], bi=a["bi"], ci=a["ci"], di=a["di"], measure=x.measure, add=x.add,
                                 to=x.to, drop00=x.drop00, correct=x.correct, level=x.level))
end

struct W4Mv
    fit::RmaMv
    data::Any                 # columns aligned with fit.yi (R: mf.r)
    random::Any
    control::Any
    level::Float64
end

"""Pilot `rma_mv(yi, V; kw...)` plus what the refits of rstudent / cooks_distance / dfbetas need."""
function rma_mv_w4(yi, V; data=nothing, random=nothing, control=nothing, level=95, kw...)
    fit = _quiet(() -> rma_mv(yi, V; data=data, random=random, control=control, level=level, kw...))
    nn = fit.not_na
    d = data === nothing ? nothing : Dict{Symbol,Any}(Symbol(k) => collect(v)[nn] for (k, v) in pairs(data)
                                                          if v isa AbstractVector && length(v) == length(nn))
    return W4Mv(fit, d, random, control, float(level))
end

# ---------------------------------------------------------------- leave1out

function _clusters(cluster, k_all, not_na)
    miss = cluster === nothing
    clf = miss ? collect(1:k_all) : collect(cluster)
    length(clf) == k_all || throw(ArgumentError("Length of the variable specified via 'cluster' ($(length(clf))) does not match the length of the data ($k_all)."))
    return miss, clf, clf[not_na]
end

function _uni_refit_l1o(x::RmaUni, yi, vi, w, keep; cumul=false)
    return _quiet(() -> rma_uni(yi, vi; weights=w, intercept=true, method=x.method, weighted=x.weighted, test=x.test,
                                  level=x.level, tau2=x.tau2_fix ? x.tau2 : nothing, control=x.user_control,
                                  subset=keep, skipr2=!cumul))
end

_isFE(m) = m in ("FE", "EE", "CE")

function _store!(cols, i, r, mhp)
    cols["beta"][i] = first(r.beta); cols["se"][i] = first(r.se); cols["zval"][i] = first(r.zval)
    cols["pval"][i] = first(r.pval); cols["ci.lb"][i] = first(r.ci_lb); cols["ci.ub"][i] = first(r.ci_ub)
    cols["QE"][i] = coalesce(r.QE, NaN); cols["QEp"][i] = coalesce(r.QEp, NaN)
    mhp || (cols["tau2"][i] = first(r.tau2))
    cols["I2"][i] = coalesce(first(r.I2), NaN); cols["H2"][i] = coalesce(first(r.H2), NaN)
end

function _transf!(cols, transf, targs, n, mhp, measure)
    tflag = false
    if mhp && transf === true && measure in ("OR", "RR", "IRR", "PETO")
        transf = exp
    end
    beta, se, lb, ub = cols["beta"], cols["se"], cols["ci.lb"], cols["ci.ub"]
    if transf isa Function
        f = targs === nothing ? transf : (z -> transf(z, targs))
        beta = f.(beta); lb = f.(lb); ub = f.(ub); se = fill(NaN, n); tflag = true
    elseif transf === true
        tflag = true
    end
    lb, ub = _psort(lb, ub)
    return beta, se, lb, ub, tflag
end

"""
    leave1out(x; cluster=nothing, digits=nothing, transf=nothing, targs=nothing, na_action="na.omit")

R: leave1out.rma.uni (x::RmaUni) and leave1out.rma.mh / .rma.peto (x::W4Mh).
"""
leave1out(x::RmaUni; kw...) = _pd(_leave1out_u(x; kw...))
leave1out(x::W4Mh; kw...) = _pd(_leave1out_u(x; kw...))
function _leave1out_u(x; cluster=nothing, digits=nothing, transf=nothing, targs=nothing,
                   na_action="na.omit")
    na = _na(na_action)
    mhp = x isa W4Mh
    mhp || x.int_only || throw(ArgumentError("Method only applicable to models without moderators."))
    x.k == 1 && throw(ArgumentError("Stopped because k = 1."))
    miss, clf, cl = _clusters(cluster, length(x.not_na), x.not_na)   # subset fits: k.all counts the data before subsetting, not_na the rows kept
    ids = _unique(cl)
    miss || (ids = sort(ids))
    n = length(ids)
    cols = Dict(c => fill(NaN, n) for c in ("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "QE", "QEp", "tau2", "I2", "H2"))
    for i in 1:n
        keep = [z != ids[i] for z in cl]
        r = try
            mhp ? _mh_refit(x, x.outdat, keep, na) : _uni_refit_l1o(x, x.yi, x.vi, x.weights, keep)
        catch
            continue
        end
        _store!(cols, i, r, mhp)
    end
    beta, se, lb, ub, tflag = _transf!(cols, transf, targs, n, mhp, mhp ? x.measure : "")
    out = Dict{String,Any}("estimate" => beta, "se" => se, "zval" => cols["zval"], "pval" => cols["pval"],
                           "ci.lb" => lb, "ci.ub" => ub, "Q" => cols["QE"], "Qp" => cols["QEp"], "I2" => cols["I2"],
                           "H2" => cols["H2"])
    mhp || (out["tau2"] = cols["tau2"])
    if na == "na.omit"
        out["slab"] = miss ? ["-" * s for s in x.slab[x.not_na]] : ["-" * _str(s) for s in ids]
    elseif na != "na.fail"     # na.fail: R sets no slab and does not expand (quirk reproduced)
        if miss
            _expandna!(out, x.not_na, [k for k in keys(out)])
            out["slab"] = ["-" * s for s in x.slab]
        else
            out["slab"] = ["-" * _str(s) for s in ids]
        end
    end
    if !mhp && x.test in ("knha", "adhoc", "t")
        out["tval"] = pop!(out, "zval")
    end
    (!mhp && _isFE(x.method)) && delete!(out, "tau2")
    out["digits"] = _digits(digits); out["transf"] = tflag
    return out
end

# ---------------------------------------------------------------- cumul

"""
    cumul(x; order=nothing, digits=nothing, transf=nothing, targs=nothing, collapse=false, decreasing=false,
          na_action="na.omit")

R: cumul.rma.uni / cumul.rma.mh / cumul.rma.peto (`order` is a vector of length k.all).
"""
function cumul(x::Union{RmaUni,W4Mh}; order=nothing, digits=nothing, transf=nothing, targs=nothing, collapse=false,
               decreasing=false, na_action="na.omit")
    na = _na(na_action)
    mhp = x isa W4Mh
    (na == "na.fail" && !all(x.not_na)) && throw(ArgumentError("Missing values in data."))
    mhp || x.int_only || throw(ArgumentError("Method only applicable to models without moderators."))
    if order === nothing
        orvar = collect(1:x.k_all); collapse = false
    else
        orvar = collect(order)
        length(orvar) == x.k_all || throw(ArgumentError("Length of the 'order' argument ($(length(orvar))) does not correspond to the size of the original dataset ($(x.k_all))."))
    end
    o = _r_order(orvar; decreasing=decreasing)
    not_na = x.not_na[o]; slab = x.slab[o]; ids = x.ids[o]; orvar = orvar[o]
    if mhp
        cells = Dict(k => v[o] for (k, v) in x.outdat_f)
    else
        yi = x.yi_f[o]; vi = x.vi_f[o]; w = x.weights_f === nothing ? nothing : x.weights_f[o]
    end
    uorvar = collapse ? _unique(orvar) : orvar
    ko = length(uorvar)
    cols = Dict(c => fill(NaN, ko) for c in ("k", "beta", "se", "zval", "pval", "ci.lb", "ci.ub", "QE", "QEp", "tau2", "I2", "H2"))
    show = trues(ko)
    for i in 1:ko
        if collapse
            here = [z == uorvar[i] for z in orvar]
            if !any(not_na[here])
                na == "na.omit" && (show[i] = false); continue
            end
            incl = [z in uorvar[1:i] for z in orvar]
        else
            if !not_na[i]
                na == "na.omit" && (show[i] = false); continue
            end
            incl = [j <= i for j in eachindex(orvar)]
        end
        r = try
            mhp ? _mh_refit(x, cells, incl, na) : _uni_refit_l1o(x, yi, vi, w, incl; cumul=true)
        catch
            continue
        end
        cols["k"][i] = r.k
        _store!(cols, i, r, mhp)
    end
    beta, se, lb, ub, tflag = _transf!(cols, transf, targs, ko, mhp, mhp ? x.measure : "")
    s = show
    out = Dict{String,Any}("k" => cols["k"][s], "estimate" => beta[s], "se" => se[s], "zval" => cols["zval"][s],
                           "pval" => cols["pval"][s], "ci.lb" => lb[s], "ci.ub" => ub[s], "Q" => cols["QE"][s],
                           "Qp" => cols["QEp"][s], "I2" => cols["I2"][s], "H2" => cols["H2"][s])
    mhp || (out["tau2"] = cols["tau2"][s])
    if collapse
        out["slab"] = _str.(uorvar[s]); out["slab.null"] = false
    else
        out["slab"] = slab[s]; out["ids"] = ids[s]; out["slab.null"] = true
    end
    out["order"] = _str.(uorvar[s])
    if !mhp && x.test in ("knha", "adhoc", "t")
        out["tval"] = pop!(out, "zval")
    end
    (!mhp && _isFE(x.method)) && delete!(out, "tau2")
    out["digits"] = _digits(digits); out["transf"] = tflag
    out["level"] = mhp ? x.fit.level : x.level
    out["test"] = mhp ? "z" : x.test
    tflag || (out["measure"] = mhp ? (x.peto ? "PETO" : x.measure) : x.measure)
    return out
end

# ---------------------------------------------------------------- hatvalues / weights / rstandard (rma.uni, rma.mv)

function _hat_uni(x::RmaUni)
    if x.weighted
        W = x.weights === nothing ? Diagonal(1 ./ (x.vi .+ x.tau2)) : Diagonal(x.weights)
        return x.X * _invcalc(x.X, diag(W)) * x.X' * W
    end
    return x.X * _invcalc(x.X, ones(x.k)) * x.X'
end

function _hat_mv(x::RmaMv)
    W = _chol2inv(x.M)
    st = _chol2inv(x.X' * W * x.X)
    return x.X * st * x.X' * W
end

_mvfit(x) = x isa W4Mv ? x.fit : x

function _padmat(H, nn, na)
    n = length(nn); F = fill(NaN, n, n); F[nn, nn] = H
    (na == "na.fail" && !all(nn)) && throw(ArgumentError("Missing values in results."))
    return na == "na.omit" ? F[nn, nn] : F
end
function _padvec(v, nn, na; msg="Missing values in results.")
    F = fill(NaN, length(nn)); F[nn] = v
    (na == "na.fail" && !all(nn)) && throw(ArgumentError(msg))
    return na == "na.omit" ? F[nn] : F
end

"""R: hatvalues.rma.uni / hatvalues.rma.mv (`type` = "diagonal" or "matrix")."""
hatvalues(x::RmaUni; kw...) = _hatvalues_u(x; kw...)
hatvalues(x::RmaMv; kw...) = _hatvalues_u(x; kw...)
hatvalues(x::W4Mv; kw...) = _hatvalues_u(x; kw...)
function _hatvalues_u(x; type="diagonal", na_action="na.omit")
    na = _na(na_action)
    f = _mvfit(x)
    H = f isa RmaMv ? _hat_mv(f) : _hat_uni(f)
    if string(type) == "diagonal"
        h = [z > 1 - 10 * EPS ? 1.0 : z for z in diag(H)]
        return _padvec(h, f.not_na, na)
    end
    string(type) == "matrix" || throw(ArgumentError("'arg' should be one of 'diagonal', 'matrix'"))
    return _padmat(H, f.not_na, na)
end

"""R: weights.rma.uni (`type` = "diagonal" or "matrix")."""
function weights(x::RmaUni; type="diagonal", na_action="na.omit")
    na = _na(na_action)
    string(type) in ("diagonal", "matrix") || throw(ArgumentError("'arg' should be one of 'diagonal', 'matrix'"))
    wi = x.weighted ? (x.weights === nothing ? 1 ./ (x.vi .+ x.tau2) : x.weights) : fill(1 / x.k, x.k)
    if string(type) == "diagonal"
        return _padvec(wi ./ sum(wi) .* 100, x.not_na, na; msg="Missing values in weights.")
    end
    return _padmat(Matrix(Diagonal(wi)), x.not_na, na)
end

function _out3(resid, se, z, slab, nn, na, digits)
    (na == "na.fail" && !all(nn)) && throw(ArgumentError("Missing values in results."))
    sel = na == "na.omit" ? nn : trues(length(nn))
    return Dict{String,Any}("resid" => resid[sel], "se" => se[sel], "z" => z[sel], "slab" => slab[sel],
                            "digits" => _digits(digits))
end

"""R: rstandard.rma.uni / .rma.mh / .rma.peto / .rma.mv (`cluster` for rma.mv)."""
rstandard(x::RmaUni; kw...) = _pd(_rstandard_uni(x; kw...))
function _rstandard_uni(x::RmaUni; type="marginal", digits=nothing, na_action="na.omit")
    na = _na(na_action)
    type = string(type)
    type in ("marginal", "conditional") || throw(ArgumentError("'arg' should be one of 'marginal', 'conditional'"))
    (type == "conditional" && (x.weights !== nothing || !x.weighted)) &&
        throw(ArgumentError("Extraction of conditional residuals not available for models with non-standard weights."))
    H = _hat_uni(x)
    ImH = Matrix(1.0I, x.k, x.k) - H
    if type == "marginal"
        ei = x.yi .- x.X * x.beta
        ei = [abs(e) < 100 * EPS ? 0.0 : e for e in ei]
        sei = sqrt.(diag(ImH * x.M * ImH'))
    else
        li = x.tau2 ./ (x.tau2 .+ x.vi)
        pred = [li[i] * x.yi[i] + (1 - li[i]) * dot(x.X[i, :], x.beta) for i in 1:x.k]
        ei = x.yi .- pred
        sei = sqrt.(x.vi .^ 2 .* 1 ./ (x.vi .+ x.tau2) .* (1 .- diag(H)))
    end
    nn = x.not_na
    r = fill(NaN, x.k_f); s = fill(NaN, x.k_f); z = fill(NaN, x.k_f)
    r[nn] = ei; s[nn] = sei; z[nn] = ei ./ sei
    return _out3(r, s, z, x.slab, nn, na, digits)
end

function rstandard(x::W4Mh; digits=nothing, na_action="na.omit")
    na = _na(na_action)
    resid = x.yi_f .- x.fit.beta
    resid = [abs(e) < 100 * EPS ? 0.0 : e for e in resid]
    se = sqrt.(x.vi_f)
    return _out3(resid, se, resid ./ se, x.slab, x.not_na_yivi, na, digits)
end

# ---------------------------------------------------------------- influence (rma.uni)

"""
    influence(x::RmaUni; btt=nothing, digits=nothing, measure="all", na_action="na.omit")

R: influence.rma.uni.  Returns Dict with "inf" (rstudent, dffits, cook.d, cov.r, tau2.del, QE.del, hat, weight,
inf, slab), "dfbs", "ids", "not.na", "is.infl" (NaN = R's NA), "tau2", "QE", "k", "p", "m".
"""
influence(x::RmaUni; kw...) = _pd(_influence_uni(x; kw...))
function _influence_uni(x::RmaUni; btt=nothing, digits=nothing, measure="all", na_action="na.omit")
    na = _na(na_action)
    x.k == 1 && throw(ArgumentError("Stopped because k = 1."))
    k, p = x.k, x.p
    bt = _set_btt(btt, p, false, x.coefnames)
    m = length(bt)
    tau2_del, delpred, vdelpred, s2w_del, QE_del, dffits, cook_d, cov_r = (fill(NaN, k) for _ in 1:8)
    dfbs = fill(NaN, k, p)
    pred_full = x.X * x.beta
    svb = _chol2inv(x.vb[bt, bt])
    A = stXAX = stXX = H = nothing
    if x.weighted
        if x.weights !== nothing
            A = Diagonal(x.weights); stXAX = _invcalc(x.X, x.weights); H = x.X * stXAX * x.X' * A
        end
    else
        stXX = _invcalc(x.X, ones(k)); H = x.X * stXX * x.X'
    end
    hat = [z > 1 - 10 * EPS ? 1.0 : z for z in diag(_hat_uni(x))]
    for i in 1:k
        res = try
            _quiet(() -> rma_uni(x.yi, x.vi; weights=x.weights, mods=x.X, intercept=false, method=x.method,
                                   weighted=x.weighted, test=x.test, level=x.level, tau2=x.tau2_fix ? x.tau2 : nothing,
                                   control=x.user_control, subset=[j != i for j in 1:k], skipr2=true))
        catch
            continue
        end
        any(res.coef_na) && continue
        tau2_del[i] = first(res.tau2); QE_del[i] = coalesce(res.QE, NaN)
        Xi = x.X[i, :]
        delpred[i] = dot(Xi, res.beta); vdelpred[i] = Xi' * res.vb * Xi; s2w_del[i] = res.s2w
        if x.weighted && x.weights === nothing
            dffits[i] = (pred_full[i] - delpred[i]) / sqrt(res.s2w * hat[i] * (tau2_del[i] + x.vi[i]))
        else
            dffits[i] = (pred_full[i] - delpred[i]) / sqrt(res.s2w * diag(H * Diagonal(tau2_del[i] .+ x.vi) * H')[i])
        end
        if x.weighted
            vb_del = x.weights === nothing ? _invcalc(x.X, 1 ./ (x.vi .+ tau2_del[i])) :
                     (stXAX * x.X') * A * Diagonal(x.vi .+ tau2_del[i]) * A * x.X * stXAX
        else
            vb_del = (stXX * x.X') * Diagonal(x.vi .+ tau2_del[i]) * x.X * stXX
        end
        dfbs[i, :] = (x.beta .- res.beta) ./ sqrt.(res.s2w .* diag(vb_del))
        dfb = x.beta[bt] .- res.beta[bt]
        cook_d[i] = dfb' * svb * dfb
        cov_r[i] = det(res.vb[bt, bt]) / det(x.vb[bt, bt])
    end
    resid = x.yi .- delpred
    resid = [abs(r) < 100 * EPS ? 0.0 : r for r in resid]
    seresid = sqrt.(x.vi .* s2w_del .+ vdelpred .+ tau2_del .* s2w_del)
    stresid = resid ./ seresid
    wi = x.weighted ? (x.weights === nothing ? 1 ./ (x.vi .+ x.tau2) : x.weights) : fill(1 / k, k)
    weight = wi ./ sum(wi) .* 100
    nn = x.not_na; kf = x.k_f
    names = ["rstudent", "dffits", "cook.d", "cov.r", "tau2.del", "QE.del", "hat", "weight"]
    vals = [stresid, dffits, cook_d, cov_r, tau2_del, QE_del, hat, weight]
    inf = Dict{String,Any}()
    for (nm, v) in zip(names, vals)
        f = fill(NaN, kf); f[nn] = v; inf[nm] = f
    end
    dfbs_f = fill(NaN, kf, p); dfbs_f[nn, :] = dfbs
    # R's three-valued logic: NA | TRUE = TRUE, NA | FALSE = NA
    isinfl = fill(NaN, kf)
    for i in 1:kf
        parts = Any[abs(inf["dffits"][i]) > 3 * sqrt(p / (k - p)), cdf(Chisq(m), inf["cook.d"][i]) > 0.5,
                    inf["hat"][i] > 3 * p / k]
        anyna = isnan(inf["dffits"][i]) || isnan(inf["cook.d"][i]) || isnan(inf["hat"][i]) || any(isnan, dfbs_f[i, :])
        t = any(parts) || any(z -> !isnan(z) && abs(z) > 1, dfbs_f[i, :])
        isinfl[i] = t ? 1.0 : (anyna ? NaN : 0.0)
    end
    (na == "na.fail" && !all(nn)) && throw(ArgumentError("Missing values in results."))
    sel = na == "na.omit" ? nn : trues(kf)
    infd = Dict{String,Any}(nm => inf[nm][sel] for nm in names)
    infd["inf"] = [z == 1.0 ? "*" : "" for z in isinfl[sel]]
    infd["slab"] = x.slab[sel]; infd["digits"] = _digits(digits)
    dfbsd = Dict{String,Any}(n => dfbs_f[sel, j] for (j, n) in enumerate(x.coefnames))
    dfbsd["slab"] = x.slab[sel]; dfbsd["digits"] = _digits(digits)
    infd = _pd(infd, vcat(names, ["inf", "slab", "digits"])); dfbsd = _pd(dfbsd, vcat(string.(x.coefnames), ["slab", "digits"]))
    out = Dict{String,Any}("inf" => infd, "dfbs" => dfbsd, "ids" => x.ids[sel], "not.na" => nn[sel],
                           "is.infl" => isinfl[sel], "tau2" => x.tau2, "QE" => x.QE, "k" => k, "p" => p, "m" => m,
                           "digits" => _digits(digits))
    measure == "cooks.distance" && return infd["cook.d"]
    measure == "dfbetas" && return dfbsd
    if measure == "rstudent"
        rf, sf, zf = (fill(NaN, kf) for _ in 1:3)
        rf[nn] = resid; sf[nn] = seresid; zf[nn] = stresid
        return _pd(Dict{String,Any}("resid" => rf[sel], "se" => sf[sel], "z" => zf[sel], "slab" => x.slab[sel],
                                    "digits" => _digits(digits)), ["resid", "se", "z", "slab", "digits"])
    end
    return _pd(out, ["inf", "dfbs", "ids", "not.na", "is.infl", "tau2", "QE", "k", "p", "m", "digits"])
end

rstudent(x::RmaUni; digits=nothing, na_action="na.omit") = influence(x; digits=digits, measure="rstudent", na_action=na_action)
cooks_distance(x::RmaUni; btt=nothing, na_action="na.omit") = influence(x; btt=btt, measure="cooks.distance", na_action=na_action)
dfbetas(x::RmaUni; na_action="na.omit") = influence(x; measure="dfbetas", na_action=na_action)

function rstudent(x::W4Mh; digits=nothing, na_action="na.omit")
    na = _na(na_action)
    kf = x.k_f
    delpred = fill(NaN, kf); vdelpred = fill(NaN, kf)
    for i in 1:kf
        x.not_na[i] || continue
        r = try
            _mh_refit(x, x.outdat_f, [j != i for j in 1:kf], na)
        catch
            continue
        end
        delpred[i] = first(r.beta); vdelpred[i] = first(r.vb)
    end
    resid = x.yi_f .- delpred
    resid = [abs(e) < 100 * EPS ? 0.0 : e for e in resid]
    se = sqrt.(x.vi_f .+ vdelpred)
    return _out3(resid, se, resid ./ se, x.slab, x.not_na_yivi, na, digits)
end

# ---------------------------------------------------------------- rma.mv

_vcnan(fix, v) = isempty(fix) ? nothing : [fix[j] ? v[min(j, length(v))] : NaN for j in eachindex(fix)]

function _mvrefit(x::W4Mv, keep, sigma2, tau2, rho, control)
    f = x.fit
    d = x.data === nothing ? nothing : (; (k => v[keep] for (k, v) in x.data)...)
    return _quiet(() -> rma_mv(f.yi[keep], f.V[keep, keep]; mods=f.X[keep, :], intercept=false, random=x.random,
                                 struct_=f.struct_, data=d, method=f.method, test=f.test, dfs=f.dfs, level=x.level,
                                 sigma2=f.withS ? sigma2 : nothing, tau2=f.withG ? tau2 : nothing,
                                 rho=f.withG ? rho : nothing, control=control))
end

function _mvdel(x::W4Mv, incl, reestimate)
    f = x.fit
    keep = .!incl
    if reestimate
        con = x.control === nothing ? Dict{Symbol,Any}() : Dict{Symbol,Any}(Symbol(replace(string(k), "." => "_")) => v for (k, v) in pairs(x.control))
        f.withS && (con[:sigma2_init] = f.sigma2)
        if f.withG
            con[:tau2_init] = f.tau2; con[:rho_init] = f.rho
        end
        return _mvrefit(x, keep, _vcnan(f.vc_fix.sigma2, f.sigma2), _vcnan(f.vc_fix.tau2, f.tau2),
                        _vcnan(f.vc_fix.rho, f.rho), con)
    end
    return _mvrefit(x, keep, f.sigma2, f.tau2, f.rho, x.control)
end

function _mvfinish(f::RmaMv, ei, sei, miss, clf, ids, X2, kid, na, digits)
    nn = f.not_na
    r = fill(NaN, f.k_f); s = fill(NaN, f.k_f); r[nn] = ei; s[nn] = sei; z = r ./ s
    (na == "na.fail" && !all(nn)) && throw(ArgumentError("Missing values in results."))
    sel = na == "na.omit" ? nn : trues(f.k_f)
    out = Dict{String,Any}("resid" => r[sel], "se" => s[sel], "z" => z[sel])
    miss || (out["cluster"] = _str.(clf[sel]))
    out["slab"] = f.slab[sel]; out["digits"] = _digits(digits)
    miss && return out
    if na == "na.omit"
        o = _r_order(ids)
        cl2 = Dict{String,Any}("X2" => X2[o], "k" => kid[o], "slab" => _str.(ids[o]), "digits" => _digits(digits))
    else
        idsf = _unique(clf)
        X2f = fill(NaN, length(idsf))
        for (j, idv) in enumerate(ids)
            X2f[findfirst(==(idv), idsf)] = X2[j]
        end
        kf = [sum((clf .== idv) .& nn) for idv in idsf]
        o = _r_order(idsf)
        cl2 = Dict{String,Any}("X2" => X2f[o], "k" => float.(kf[o]), "slab" => _str.(idsf[o]), "digits" => _digits(digits))
    end
    return Dict{String,Any}("obs" => out, "cluster" => cl2)
end

rstandard(x::RmaMv; kw...) = _rstandard_u(x; kw...)
rstandard(x::W4Mv; kw...) = _rstandard_u(x; kw...)
function _rstandard_u(x; cluster=nothing, digits=nothing, na_action="na.omit")
    na = _na(na_action)
    f = _mvfit(x)
    miss, clf, cl = _clusters(cluster, f.k_all, f.not_na)
    ids = _unique(cl)
    H = _hat_mv(f)
    ImH = Matrix(1.0I, f.k, f.k) - H
    ei = f.yi .- f.X * f.beta
    ei = [abs(e) < 100 * EPS ? 0.0 : e for e in ei]
    ve = ImH * f.M * ImH'
    sei = sqrt.(diag(ve))
    X2 = fill(NaN, length(ids)); kid = zeros(length(ids))
    if !miss
        for (i, idv) in enumerate(ids)
            incl = cl .== idv
            kid[i] = sum(incl)
            vei = ve[incl, incl]
            _chkpd(vei' * vei) || continue
            sve = try
                _chol2inv(vei)
            catch
                continue
            end
            X2[i] = ei[incl]' * sve * ei[incl]
        end
    end
    return _mvfinish(f, ei, sei, miss, clf, ids, X2, kid, na, digits)
end

"""R: rstudent.rma.mv (`cluster`, `reestimate`); x must come from rma_mv_w4."""
function rstudent(x::W4Mv; cluster=nothing, reestimate=true, digits=nothing, na_action="na.omit")
    na = _na(na_action)
    f = x.fit
    miss, clf, cl = _clusters(cluster, f.k_all, f.not_na)
    ids = _unique(cl)
    n = length(ids)
    dr = fill(NaN, f.k); sdr = fill(NaN, f.k); X2 = fill(NaN, n); kid = fill(NaN, n)
    for (i, idv) in enumerate(ids)
        incl = cl .== idv
        res = try
            _mvdel(x, incl, reestimate)
        catch
            continue
        end
        any(res.coef_na) && continue
        kid[i] = sum(incl)
        tmp = _mvrefit(x, trues(f.k), res.sigma2, res.tau2, res.rho, x.control)
        Xi = f.X[incl, :]
        d = f.yi[incl] .- Xi * res.beta
        Mi = tmp.M[incl, incl] + Xi * res.vb * Xi'
        dr[incl] = d; sdr[incl] = sqrt.(diag(Mi))
        sve = try
            _chol2inv(Mi)
        catch
            continue
        end
        X2[i] = d' * sve * d
    end
    dr = [abs(e) < 100 * EPS ? 0.0 : e for e in dr]
    return _mvfinish(f, dr, sdr, miss, clf, ids, X2, kid, na, digits)
end

function _mvnamed(f, vals, miss, clf, ids, na)
    nn = f.not_na
    (na == "na.fail" && !all(nn)) && throw(ArgumentError("Missing values in results."))
    if na == "na.omit"
        miss && return vals, f.slab[nn]
        o = _r_order(ids)
        return vals[o, :], _str.(ids[o])
    end
    idsf = _unique(clf)
    full = fill(NaN, length(idsf), size(vals, 2))
    for (j, idv) in enumerate(ids)
        full[findfirst(==(idv), idsf), :] = vals[j, :]
    end
    miss && return full, f.slab
    o = _r_order(idsf)
    return full[o, :], _str.(idsf[o])
end

"""R: cooks.distance.rma.mv (`cluster`, `reestimate`, `btt`); returns the vector (R names in a second value)."""
function cooks_distance(x::W4Mv; cluster=nothing, reestimate=true, btt=nothing, na_action="na.omit")
    na = _na(na_action)
    f = x.fit
    miss, clf, cl = _clusters(cluster, f.k_all, f.not_na)
    ids = _unique(cl)
    bt = _set_btt(btt, f.p, false, f.coefnames)
    svb = _chol2inv(f.vb[bt, bt])
    vals = fill(NaN, length(ids), 1)
    for (i, idv) in enumerate(ids)
        res = try
            _mvdel(x, cl .== idv, reestimate)
        catch
            continue
        end
        any(res.coef_na) && continue
        dfb = f.beta[bt] .- res.beta[bt]
        vals[i, 1] = dfb' * svb * dfb
    end
    v, _ = _mvnamed(f, vals, miss, clf, ids, na)
    return v[:, 1]
end

"""R: dfbetas.rma.mv (`cluster`, `reestimate`); Dict coefficient name => values."""
function dfbetas(x::W4Mv; cluster=nothing, reestimate=true, na_action="na.omit")
    na = _na(na_action)
    f = x.fit
    miss, clf, cl = _clusters(cluster, f.k_all, f.not_na)
    ids = _unique(cl)
    vals = fill(NaN, length(ids), f.p)
    for (i, idv) in enumerate(ids)
        res = try
            _mvdel(x, cl .== idv, reestimate)
        catch
            continue
        end
        any(res.coef_na) && continue
        tmp = _mvrefit(x, trues(f.k), res.sigma2, res.tau2, res.rho, x.control)
        vals[i, :] = (f.beta .- res.beta) ./ sqrt.(diag(tmp.vb))
    end
    v, names = _mvnamed(f, vals, miss, clf, ids, na)
    out = Dict{String,Any}(n => v[:, j] for (j, n) in enumerate(f.coefnames))
    out["rownames"] = names
    return out
end

end # module W4Influence
