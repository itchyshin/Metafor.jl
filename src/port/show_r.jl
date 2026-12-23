# SPDX-License-Identifier: GPL-2.0-only
#
# Default display of fitted models and of the results of the bias, influence and robust methods: what the REPL shows
# (show(io, MIME"text/plain"(), x)) is the text R's print() writes for the same object (metafor 5.3-4,
# Copyright (C) Wolfgang Viechtbauer; GPL-2.0-or-later). The renderers live in print_s5.jl, print_rma.jl,
# tr_print_rma_mv.jl, tr_r_style_printing_of_bias_heterogeneity_influence_results.jl and
# tr_Printing_of_permutest_gosh_profile_selmodel_objects.jl; this file chooses the renderer for each type and adds the
# typed result containers (R's classes "rma.uni.trimfill", "robust.rma", "regtest", "ranktest", "fsn", "tes", "hc.rma.uni",
# "hettest", "cumul.rma", "infl.rma.uni").
#
# Digits follow R's .get.digits(): the object's own digits, then setmfopt(digits = ...), then the digits of an IOContext
# (`show(IOContext(stdout, :digits => 2), MIME"text/plain"(), res)` is R's print(res, digits = 2)).

# ---------------------------------------------------------------- digits

const _DIG_NAMES = (:est, :se, :test, :pval, :ci, :var, :sevar, :fit, :het)

# R's digits value (one number, nine numbers, or a named set) as a NamedTuple of the names that are given
function _dig_nt(d)
    d === nothing && return nothing
    d isa AbstractVector{<:Pair} && (d = Dict(string(p.first) => p.second for p in d))
    if d isa Real
        return NamedTuple{_DIG_NAMES}(ntuple(_ -> Int(round(d)), 9))
    elseif d isa AbstractVector
        isempty(d) && return nothing
        length(d) == 9 && return NamedTuple{_DIG_NAMES}(Tuple(Int(round(float(v))) for v in d))
        return _dig_nt(d[1])
    elseif d isa NamedTuple || d isa AbstractDict
        ks = Symbol[]; vs = Int[]
        for (k, v) in pairs(d)
            hit = findfirst(n -> startswith(String(n), String(k)), collect(_DIG_NAMES))     # R: pmatch()
            hit === nothing && continue
            push!(ks, _DIG_NAMES[hit]); push!(vs, Int(round(float(v))))
        end
        isempty(ks) && return nothing
        return NamedTuple{Tuple(ks)}(Tuple(vs))
    end
    return nothing
end

# digits registered for a fit by its fitter (R: x$digits); keyed by the identity of the fit's coefficient array, so
# another fit with equal coefficients is not affected
const _FIT_DIGITS = _IdWeakStore{Any}()

"""
    _set_fit_digits!(fit, digits) -> fit

Record the `digits` argument of a fitter for `fit` (R keeps it as `x\$digits`), so that the default display uses it.
"""
function _set_fit_digits!(fit, digits)
    digits === nothing && return fit
    key = _fit_digits_key(fit)
    key isa AbstractArray && (_FIT_DIGITS[key] = digits)
    return fit
end

# the coefficient array, or the matrix `vb` of a fit whose `beta` is one number (rma_mh, rma_peto)
function _fit_digits_key(fit)
    for f in (:beta, :vb)
        key = try
            getproperty(fit, f)
        catch
            nothing
        end
        key isa AbstractArray && return key
    end
    return nothing
end

function _fit_digits(x)
    key = _fit_digits_key(x)
    key isa AbstractArray || return nothing
    return get(_FIT_DIGITS, key, nothing)
end

# R: .get.digits(xdigits = x$digits, dmiss = TRUE), plus the digits of an IOContext (R's print(x, digits = ...))
function _show_digits(io::IO, xdigits=nothing)
    r = Dict{Symbol,Int}()
    for src in (_dig_nt(xdigits), _dig_nt(getmfopt("digits")), _dig_nt(get(io, :digits, nothing)))
        src === nothing && continue
        for (k, v) in pairs(src)
            r[k] = v
        end
    end
    isempty(r) && return nothing
    full = merge(_RDIGITS, NamedTuple{Tuple(keys(r))}(Tuple(values(r))))
    return full.pval <= 1 ? merge(full, (pval=2,)) : full
end
_show_digits(io::IO, x::Union{Rma,RmaMv,RmaUniSelmodel}) = _show_digits(io, _fit_digits(x))

# R: summary(x, digits=) keeps the digits given in the object; they win over those of the fit and over
# setmfopt(digits = ...). `d === nothing`: the digits of the fit.
function _summary_digits(io::IO, x, d)
    d === nothing && return _show_digits(io, x)
    full = merge(something(_show_digits(io, x), _RDIGITS), _dig_nt(d))
    return full.pval <= 1 ? merge(full, (pval=2,)) : full
end

# ---------------------------------------------------------------- fitted models

Base.show(io::IO, ::MIME"text/plain", x::RmaMv) = print(io, rtext_mv(x; digits=_show_digits(io, x)))
Base.show(io::IO, ::MIME"text/plain", x::Union{RmaLs,RmaMh,RmaPeto}) = print(io, rtext(x; digits=_show_digits(io, x)))
Base.show(io::IO, ::MIME"text/plain", x::RmaUniSelmodel) = print(io, rtext_selmodel(x; digits=_show_digits(io, x)))
Base.show(io::IO, ::MIME"text/plain", x::AnovaLRT) =
    print(io, rtext(x; digits=_show_digits(io, get(getfield(x, :extra), :digits, nothing))))

"""
    SummaryRmaMv

Result of `summary(x)` for an `rma_mv` fit (R: `summary.rma`): it displays the model with its fit statistics. The fields
of the fit are reached as `s.name`.
"""
struct SummaryRmaMv
    x::RmaMv
    digits::Any
end
SummaryRmaMv(x::RmaMv) = SummaryRmaMv(x, nothing)
Base.summary(x::RmaMv; digits=nothing) = SummaryRmaMv(x, digits)
"R: `coef(summary(x))` of an rma.mv fit (also after robust()): the coefficient table (tval and df instead of zval for t-tests)."
function coef(s::SummaryRmaMv; kwargs...)
    x = getfield(s, :x)
    return _coef_table(x.coefnames, x.beta, x.se, x.zval, x.pval, x.ci_lb, x.ci_ub, x.test, x.ddf)
end

"""
    SummarySelmodel

Result of `summary(x)` for a `selmodel` fit (R: `summary.rma`): it displays the model with its fit statistics.
"""
struct SummarySelmodel
    x::RmaUniSelmodel
    digits::Any
end
SummarySelmodel(x::RmaUniSelmodel) = SummarySelmodel(x, nothing)
Base.summary(x::RmaUniSelmodel; digits=nothing) = SummarySelmodel(x, digits)

"""
    coef(s::SummarySelmodel; type=nothing)

R: `coef(summary(x))` of a selmodel fit: the tables `beta` (model coefficients) and `delta` (selection parameters, rows
`delta` or `delta.1`, `delta.2`, ...) with the columns estimate, se, zval, pval, ci.lb, ci.ub; `type = "beta"` or
`"delta"` returns that table alone.
"""
function coef(s::SummarySelmodel; type=nothing, kwargs...)
    x = getfield(s, :x)
    tb = _coef_table(x.coefnames, x.beta, x.se, x.zval, x.pval, x.ci_lb, x.ci_ub, x.test, x.ddf)
    type == "beta" && return tb
    rn = length(x.delta) == 1 ? ["delta"] : ["delta.$i" for i in eachindex(x.delta)]
    td = _coef_table(rn, x.delta, x.se_delta, x.zval_delta, x.pval_delta, x.ci_lb_delta, x.ci_ub_delta, "z", missing)
    type == "delta" && return td
    return (beta=tb, delta=td)
end

for T in (:SummaryRmaMv, :SummarySelmodel)
    @eval begin
        Base.getproperty(s::$T, n::Symbol) = n === :x ? getfield(s, :x) : getproperty(getfield(s, :x), n)
        Base.propertynames(s::$T, private::Bool=false) = propertynames(getfield(s, :x), private)
        Base.show(io::IO, s::$T) = show(io, getfield(s, :x))
    end
end
Base.show(io::IO, ::MIME"text/plain", s::SummaryRmaMv) =
    print(io, rtext_mv(getfield(s, :x); showfit=true, digits=_summary_digits(io, getfield(s, :x), getfield(s, :digits))))
Base.show(io::IO, ::MIME"text/plain", s::SummarySelmodel) =
    print(io, rtext_selmodel(getfield(s, :x); showfit=true, digits=_summary_digits(io, getfield(s, :x), getfield(s, :digits))))

# list(...) results of blup / ranef and friends (R: print.list.rma)
function Base.show(io::IO, m::MIME"text/plain", x::RmaList)
    if getfield(x, :cls) in ("list.rma", "list.confint.rma", "list")
        nt = getfield(x, :nt)
        print(io, rtext(x; digits=_show_digits(io, get(nt, :digits, nothing))))
    else
        show(io, x)
    end
end

# R: print.list.rma(x, digits = x$digits) for predict() results, with the X./Z. columns of addx = TRUE
Base.show(io::IO, ::MIME"text/plain", x::PredictRma) =
    _print_listrma(io, x; digits=_show_digits(io, get(get(_PRED_EXTRA, getfield(x, :pred), (;)), :digits, nothing)))

# R: print(<numeric matrix>) of fitstats(): columns formatted with 7 significant digits, no trailing blanks
function Base.show(io::IO, ::MIME"text/plain", f::FitStats)
    M = getfield(f, :m)
    rn = ["logLik", "deviance", "AIC", "BIC", "AICc"][1:size(M, 1)]
    nm = getfield(f, :names)
    cn = !isempty(nm) ? nm : size(M, 2) == 1 ? [getfield(f, :reml) ? "REML" : "ML"] : string.(1:size(M, 2))
    cols = [_rformat_num(M[:, j]) for j in axes(M, 2)]
    rw = maximum(length, rn)
    w = [max(length(cn[j]), maximum(length, cols[j])) for j in eachindex(cols)]
    println(io, repeat(" ", rw), join(" " * lpad(cn[j], w[j]) for j in eachindex(cn)))
    for i in eachindex(rn)
        println(io, rpad(rn[i], rw), join(" " * lpad(cols[j][i], w[j]) for j in eachindex(cn)))
    end
end

# ---------------------------------------------------------------- typed results

"""
    RResult{C} <: AbstractDict{String,Any}

Result of a metafor method that R returns as a classed list: `C` names the class (`:trimfill`, `:robust`, `:regtest`,
`:ranktest`, `:fsn`, `:tes`, `:hc`, `:hettest`, `:cumul`, `:infl`). Elements carry R's names, as keys (`r["se.k0"]`) and
as properties with dots written as underscores (`r.se_k0`). When the result extends a fitted model (trimfill, robust),
the fields of that model are reached as properties too (`r.beta`). The REPL shows the text R's print() writes.
"""
struct RResult{C} <: AbstractDict{String,Any}
    d::Dict{String,Any}
    fit::Any                 # the fitted model the result extends (R's object inherits from it), or nothing
end
RResult{C}(d::Dict{String,Any}) where {C} = RResult{C}(d, nothing)
RResult{C}(d::AbstractDict) where {C} = RResult{C}(Dict{String,Any}(String(k) => v for (k, v) in d), nothing)

"Result of [`trimfill`](@ref) (R class `rma.uni.trimfill`)."
const TrimfillRma = RResult{:trimfill}
"Result of [`robust`](@ref) for an `rma_uni` fit (R class `robust.rma`)."
const RobustRma = RResult{:robust}
"Result of [`regtest`](@ref) (R class `regtest`)."
const RegtestResult = RResult{:regtest}
"Result of [`ranktest`](@ref) (R class `ranktest`)."
const RanktestResult = RResult{:ranktest}
"Result of [`fsn`](@ref) (R class `fsn`)."
const FsnResult = RResult{:fsn}
"Result of [`tes`](@ref) (R class `tes`)."
const TesResult = RResult{:tes}
"Result of [`hc`](@ref) (R class `hc.rma.uni`)."
const HcResult = RResult{:hc}
"Result of [`hettest`](@ref) (R class `hettest`)."
const HettestResult = RResult{:hettest}
"Result of [`cumul`](@ref) (R class `cumul.rma`)."
const CumulRma = RResult{:cumul}
"Result of [`influence`](@ref) for an `rma_uni` fit (R class `infl.rma.uni`)."
const InflRma = RResult{:infl}

_rr_d(x::RResult) = getfield(x, :d)
Base.length(x::RResult) = length(_rr_d(x))
Base.iterate(x::RResult, st...) = iterate(_rr_d(x), st...)
Base.getindex(x::RResult, k) = _rr_d(x)[k]
Base.setindex!(x::RResult, v, k) = (_rr_d(x)[k] = v)
Base.haskey(x::RResult, k) = haskey(_rr_d(x), k)
Base.get(x::RResult, k, default) = get(_rr_d(x), k, default)
Base.keys(x::RResult) = keys(_rr_d(x))
Base.values(x::RResult) = values(_rr_d(x))
Base.delete!(x::RResult, k) = (delete!(_rr_d(x), k); x)
Base.copy(x::RResult{C}) where {C} = RResult{C}(copy(_rr_d(x)), getfield(x, :fit))
function _rr_fit(x::RResult)
    fit = getfield(x, :fit)
    fit === nothing && haskey(_rr_d(x), "fit") && (fit = _rr_d(x)["fit"])
    return fit
end
function Base.getproperty(x::RResult, f::Symbol)
    d = _rr_d(x); k = String(f)
    haskey(d, k) && return d[k]
    k2 = replace(k, "_" => ".")
    haskey(d, k2) && return d[k2]
    fit = _rr_fit(x)
    fit !== nothing && hasproperty(fit, f) && return getproperty(fit, f)
    throw(_nofield_error(typeof(x), f))
end
function Base.propertynames(x::RResult, private::Bool=false)
    own = Tuple(Symbol(replace(k, "." => "_")) for k in keys(_rr_d(x)))
    fit = _rr_fit(x)
    fit === nothing ? own : (own..., propertynames(fit)...)
end
# robust() of an rma.uni fit lists the elements of the fit as its own (R's object is the fit with the tests replaced), so they
# are listed once, not again from the fit
Base.propertynames(x::RobustRma, private::Bool=false) = unique(invoke(propertynames, Tuple{RResult,Bool}, x, private))
Base.show(io::IO, x::RResult{C}) where {C} = print(io, "RResult{:", C, "} with ", length(x), " elements")

_rtext_of(x::RResult, d) = sprint(show, MIME"text/plain"(), _rr_d(x))
Base.show(io::IO, ::MIME"text/plain", x::RResult) = print(io, _rtext_of(x, _show_digits(io, get(x, "digits", nothing))))

"Result of [`profile`](@ref) (R class `profile.rma`): the profiled values and `ll`, as keys (`p[\"ll\"]`)."
const ProfileRma = RResult{:profile}
# R's object has no "warnings" element: the public result keeps it only when there is a warning to keep
_as_profile(p::AbstractDict) = ProfileRma(Dict{String,Any}(String(k) => v for (k, v) in p if !(String(k) == "warnings" && isempty(v))))
_as_profile(p) = p
# R: profile() of a model with several parameters (rma.ls, selection models, rma.mv) is a list of profiles; `x[i]`
# (R's `x[[i]]`) is the i-th profile
function Base.getindex(x::ProfileRma, i::Integer)
    d = _rr_d(x)
    haskey(d, "parts") || throw(BoundsError(x, i))
    return _as_profile(d["parts"][i])
end
function Base.getproperty(x::RResult{:profile}, f::Symbol)
    s = String(f)
    (!isempty(s) && all(isdigit, s) && haskey(_rr_d(x), "parts")) && return x[parse(Int, s)]
    f === :warnings && !haskey(_rr_d(x), s) && return String[]      # stored only when there are warnings
    return invoke(getproperty, Tuple{RResult,Symbol}, x, f)
end
_rtext_of(x::ProfileRma, d) = rtext_profile(x)

# R: print(x, digits = x$digits): the digits stored with these results win over a later setmfopt(digits = ...)
function Base.show(io::IO, ::MIME"text/plain", x::Union{RegtestResult,RanktestResult,FsnResult})
    own = _dig_nt(get(x, "digits", nothing))
    d = own === nothing ? _show_digits(io) : merge(own, something(_dig_nt(get(io, :digits, nothing)), (;)))
    print(io, _rtext_of(x, d))
end
_rtext_of(x::RegtestResult, d) = rtext_regtest(x; digits=d)
_rtext_of(x::RanktestResult, d) = rtext_ranktest(x; digits=d)
_rtext_of(x::FsnResult, d) = rtext_fsn(x; digits=d)
_rtext_of(x::TesResult, d) = rtext_tes(x; digits=d)
_rtext_of(x::HcResult, d) = rtext_hc(x; digits=d)
_rtext_of(x::HettestResult, d) = rtext_hettest(x; digits=d)
_rtext_of(x::InflRma, d) = rtext_infl(x; digits=d)
# vif(): R's print.vif.rma()
const VifRma = RResult{:vif}
_rtext_of(x::VifRma, d) = rtext_vif(x; digits=d)

# trimfill: R's rma.uni.trimfill object is the rma.uni refit plus fill, k0, se.k0, side, k0.est and p.k0. It has no element
# "fit", and the RmaUni fields user_control and coefnames are not elements of R's rma.uni object: the port keeps them for its
# own use (x["fit"], x.coefnames, x.user_control) but does not list them; propertynames(x, true) does. Names listed by both
# the result and the refit (ids, slab, slab.null, k.all) are listed once, as R's names are unique.
const _TF_HIDDEN = (:fit, :user_control, :coefnames)
function Base.propertynames(x::TrimfillRma, private::Bool=false)
    pn = unique(invoke(propertynames, Tuple{RResult,Bool}, x, private))
    return Tuple(private ? pn : filter(s -> !(s in _TF_HIDDEN), pn))
end
Base.hasproperty(x::TrimfillRma, s::Symbol) = s in propertynames(x, true)

# trimfill: R's print.rma.uni() of an rma.uni.trimfill object
function Base.show(io::IO, ::MIME"text/plain", x::TrimfillRma)
    fit = x["fit"]
    d = _show_digits(io, fit)
    dd = d === nothing ? _RDIGITS : d
    println(io)
    println(io, "Estimated number of missing studies on the ", x["side"], " side: ", x["k0"], " (SE = ",
            _rfmtx(x["se.k0"], dd.se), ")")
    if x["k0.est"] == "R0"
        println(io, "Test of H0: no missing studies on the ", x["side"], " side:     ", repeat(" ", length(string(x["k0"]))),
                "p-val ", _rfmtp(x["p.k0"], dd.pval; equal=true, sep=true))
    end
    _print_rma(io, fit; digits=d)
end

# cumul: R's print.list.rma() (the columns before 'slab', in R's order)
const _CUMUL_COLS = ("k", "estimate", "se", "zval", "tval", "pval", "ci.lb", "ci.ub", "Q", "Qp", "tau2", "I2", "H2")
function _rtext_of(x::CumulRma, d)
    ks = [k for k in _CUMUL_COLS if haskey(x, k)]
    nt = NamedTuple{Tuple(Symbol.(replace.(ks, "." => "_")))}(Tuple(Float64.(x[k]) for k in ks))
    nt = merge(nt, (slab=string.(x["slab"]), transf=get(x, "transf", false) === true))
    return rtext(RmaList(nt, "list.rma"); digits=d)
end

# robust() of an rma.uni fit: R's print.rma.uni() of a robust.rma object
_rtext_of(x::RobustRma, d) = sprint(_print_robust_uni, getfield(x, :fit), x, d)

# R: a robust.rma object inherits from the class of the fit, so coef(), vcov(), predict(), anova() and the other
# methods of the fit work on it, with the cluster-robust var-cov matrix and t / F tests on its degrees of freedom.
# The same here: the fit with its tests replaced by the robust ones. For clubSandwich=true the degrees of freedom
# differ between coefficients and are not whole numbers; coef(), vcov(), confint() and the other methods that read the stored
# tests do not cover that case.
# `cs = true` (anova() and predict(): they work out the tests and degrees of freedom afresh from the clubSandwich state, see
# robust_cs.jl) leaves the degrees of freedom of the fit missing; nothing reads them there.
function _robust_as_fit(r::RobustRma; cs::Bool=false)
    x = getfield(r, :fit)
    x isa RmaUni || throw(ArgumentError("Method not available for this robust() result."))
    dd = r["dfs"]
    cs && (dd = missing)
    (dd isa Missing || (dd isa Real && isinteger(dd))) ||
        throw(NotImplementedInPort("Methods for robust() results with clubSandwich=TRUE (Satterthwaite degrees of freedom) are not available; the results are in the fields of the object."))
    dfs = dd isa Missing ? missing : Int(dd)
    fl(v) = Float64[float(z) for z in (v isa AbstractArray ? vec(v) : [v])]
    qm = r["QM"]; qmp = r["QMp"]
    ov = Dict{Symbol,Any}(:se => fl(r["se"]), :zval => fl(r["zval"]), :pval => fl(r["pval"]), :ci_lb => fl(r["ci.lb"]), :ci_ub => fl(r["ci.ub"]),
                          :vb => Matrix{Float64}(r["vb"]), :QM => (qm === nothing ? missing : float(qm)), :QMdf => (x.m, dfs),
                          :QMp => (qmp === nothing ? missing : float(qmp)), :test => "t", :dfs => dfs, :s2w => 1.0)
    res = RmaUni((haskey(ov, f) ? ov[f] : getfield(x, f) for f in fieldnames(RmaUni))...)
    _set_fit_digits!(res, _fit_digits(x))
    return res
end
# R: robust() has methods for rma.uni and rma.mv fits only; the other classes stop
robust(x::RmaLs, cl=nothing; kw...) = throw(ArgumentError("Method not available for objects of class \"rma.ls\"."))
robust(x::RmaUniSelmodel, cl=nothing; kw...) = throw(ArgumentError("Method not available for objects of class \"rma.uni.selmodel\"."))
# rma.glmm has its own method (glmm_methods.jl, same R text); naming it here too made robust(::RmaGlmm) ambiguous
robust(x::Union{RmaMh,RmaPeto}, cl=nothing; kw...) = throw(ArgumentError(_r_nomethod_msg(x, "robust")))

# PARITY-PLAN work package 7 (5 Dec 2026): a sweep of R 5.3-4 over generic x model class found more calls where R stops with a fixed text and the
# port stopped with a Julia MethodError, KeyError or FieldError, or (leave1out on rma.glmm) returned a result. The texts are R's.
# R: UseMethod() finds no method for the class
permutest(x::Union{RmaMh,RmaPeto}; kwargs...) = throw(ArgumentError(_r_nomethod_msg(x, "permutest")))
profile(x::Union{RmaMh,RmaPeto}; kwargs...) = throw(ArgumentError(_r_nomethod_msg(x, "profile")))
selmodel(x::Union{RmaMh,RmaPeto,RmaMv,RmaGlmm}, args...; kwargs...) = throw(ArgumentError(_r_nomethod_msg(x, "selmodel")))
leave1out(x::RmaGlmm; kwargs...) = throw(ArgumentError(_r_nomethod_msg(x, "leave1out")))
influence(x::RmaGlmm; kwargs...) = throw(ArgumentError(_r_nomethod_msg(x, "influence")))
dfbetas(x::RmaGlmm; kwargs...) = throw(ArgumentError(_r_nomethod_msg(x, "dfbetas")))
hc(x::RmaGlmm; kwargs...) = throw(ArgumentError(_r_nomethod_msg(x, "hc")))
InfluenceFamily.cumul(x::RmaGlmm; kwargs...) = throw(ArgumentError(_r_nomethod_msg(x, "cumul")))
# R: .chkclass(class(x), notav = ...) in regtest(), tes(), fsn(), hettest()
_notavail_msg(cls) = "Method not available for objects of class \"$cls\"."
for f in (:regtest, :tes, :fsn, :hettest)
    @eval $f(x::RmaUniSelmodel, args...; kwargs...) = throw(ArgumentError(_notavail_msg("rma.uni.selmodel")))
    @eval $f(x::RobustRma, args...; kwargs...) = throw(ArgumentError(_notavail_msg("robust.rma")))
end
# the same in the methods that refuse a selection model or a location-scale model
for f in (:leave1out, :cumul, :influence, :dfbetas, :rstandard, :rstudent, :cooks_distance, :hatvalues, :weights, :blup, :ranef,
          :permutest, :baujat, :radial, :qqnorm, :trimfill, :hc, :gosh, :labbe)
    # typeof(f): cumul belongs to a submodule
    @eval (::typeof($f))(x::RmaUniSelmodel, args...; kwargs...) = throw(ArgumentError(_notavail_msg("rma.uni.selmodel")))
end
for f in (:baujat, :radial, :labbe, :selmodel, :plot)
    @eval $f(x::RmaLs, args...; kwargs...) = throw(ArgumentError(_notavail_msg("rma.ls")))
end
regplot(x::RmaMh, args...; kwargs...) = throw(ArgumentError(_notavail_msg("rma.mh")))
regplot(x::RmaPeto, args...; kwargs...) = throw(ArgumentError(_notavail_msg("rma.peto")))
tes(x::RmaGlmm, args...; kwargs...) = throw(ArgumentError(_notavail_msg("rma.glmm")))
hettest(x::RmaGlmm, args...; kwargs...) = throw(ArgumentError(_notavail_msg("rma.glmm")))
# R: llplot() takes a measure; given a model object it stops in .chkclass(class(measure), notap = "rma", type = "Function")
_llplot_cls(x) = x isa RobustRma ? "robust.rma" : x isa RmaUniSelmodel ? "rma.uni.selmodel" : x isa RmaLs ? "rma.ls" : x isa RmaGlmm ? "rma.glmm" :
                 x isa RmaMv ? "rma.mv" : x isa RmaMh ? "rma.mh" : x isa RmaPeto ? "rma.peto" : "rma.uni"
llplot(x::Union{Rma,RobustRma}, args...; kwargs...) = throw(ArgumentError("Function not applicable to objects of class \"$(_llplot_cls(x))\"."))

# R: confint.rma.uni() on a robust.rma object: the random-effects part is that of the fit, `fixed = TRUE` gives the
# cluster-robust confidence intervals
confint(r::RobustRma; kw...) = confint(_robust_as_fit(r); kw...)
coef(r::RobustRma; kw...) = coef(_robust_as_fit(r); kw...)
vcov(r::RobustRma; kw...) = vcov(_robust_as_fit(r); kw...)
# R: for robust(clubSandwich = TRUE) fits anova() and predict() work out the tests and degrees of freedom afresh (robust_cs.jl)
predict(r::RobustRma; kw...) = (c = _cs_ctx(r); c === nothing ? predict(_robust_as_fit(r); kw...) : predict(_robust_as_fit(r; cs=true); kw..., _cs=c))
anova(r::RobustRma; kw...) = (c = _cs_ctx(r); _anova_setclass(c === nothing ? anova(_robust_as_fit(r); kw...) : anova(_robust_as_fit(r; cs=true); kw..., _cs=c), ["robust.rma", "rma", "rma.uni"]))   # R: class(x) is c("robust.rma", "rma", "rma.uni")

# R: summary(<robust.rma>) is summary.rma(), whose print adds the fit statistics to print.rma.uni()
"""
    SummaryRobust

Result of `summary(r::RobustRma)`; printing it (`show(io, MIME"text/plain"(), s)`) gives R's `print(summary(r))`.
"""
struct SummaryRobust
    r::RobustRma
    digits::Any
end
Base.summary(r::RobustRma; digits=nothing) = SummaryRobust(r, digits)
function Base.show(io::IO, ::MIME"text/plain", s::SummaryRobust)
    r = getfield(s, :r); fit = getfield(r, :fit)
    _print_robust_uni(io, fit, r, _summary_digits(io, fit, getfield(s, :digits)); showfit=true)
end
Base.show(io::IO, s::SummaryRobust) = show(io, getfield(s, :r))
# R: coef(summary(<robust.rma>)) is coef.summary.rma(): the coefficient table as a data frame (t-test columns, df per coefficient)
function coef(s::SummaryRobust; kwargs...)
    r = getfield(s, :r); x = getfield(r, :fit)
    fl(v) = Float64[float(z) for z in (v isa AbstractArray ? vec(v) : [v])]
    return _coef_table(x.coefnames, fl(x.beta), fl(r["se"]), fl(r["zval"]), fl(r["pval"]), fl(r["ci.lb"]), fl(r["ci.ub"]), "t", r["dfs"])
end

# trimfill(): R's rma.uni.trimfill object is the rma.uni fit of the data with the filled studies (class c("rma.uni.trimfill",
# "rma.uni", "rma")), so the methods of rma.uni fits work on it. Here they go to that fit (element "fit"). funnel(),
# forest() and print() have their own methods for the result.
for f in (:coef, :vcov, :predict, :confint, :fitted, :residuals, :rstandard, :rstudent, :hatvalues, :weights,
          :influence, :cooks_distance, :dfbetas, :leave1out, :cumul, :blup, :ranef, :fitstats, :logLik, :deviance, :AIC,
          :BIC, :nobs, :ranktest, :regtest, :baujat, :radial, :qqnorm, :model_matrix)
    isdefined(@__MODULE__, f) || continue
    fn = getfield(@__MODULE__, f)
    fn isa Function || continue
    @eval (::$(typeof(fn)))(x::TrimfillRma, args...; kw...) = $fn(x["fit"], args...; kw...)
end

# R: class(x) of a trimfill object is c("rma.uni.trimfill", "rma.uni", "rma"); the btt test stores it as the element 'class'
anova(x::TrimfillRma, args...; kw...) = _anova_setclass(anova(x["fit"], args...; kw...), ["rma.uni.trimfill", "rma.uni", "rma"])

# leave1out(): R's print.list.rma(), with the digits of the result and without the 'se' column after a transformation
Base.show(io::IO, ::MIME"text/plain", x::Leave1outRma) =
    _print_listrma(io, x; digits=_show_digits(io, get(get(_L1O_EXTRA, getfield(x, :estimate), (;)), :digits, nothing)))

function _print_robust_uni(io::IO, fit, r, digits; showfit::Bool=false)
    d = digits === nothing ? _RDIGITS : digits
    footsym = collect(_MV_FOOTSYM)
    # the text of the fit up to the moderator test or the model results, which change under robust inference
    base = sprint((io2) -> _print_rma(io2, fit; digits=digits, showfit=showfit))
    cut = something(findfirst("Test of Moderators", base), findfirst("Model Results:", base))
    print(io, base[1:prevind(base, first(cut))])
    tcl = Int.(r["tcl"]["counts"])
    println(io, "Number of estimates:   ", fit.k)
    println(io, "Number of clusters:    ", r["n"])
    print(io, "Estimates per cluster: ")
    if all(==(tcl[1]), tcl)
        print(io, tcl[1])
    else
        print(io, minimum(tcl), "-", maximum(tcl), " (mean: ", _rfmtx(sum(tcl) / length(tcl), 2), ", median: ",
              _rnum(round(_mv_median(tcl); digits=2)), ")")
    end
    println(io); println(io)
    beta = fit.beta; p = length(beta)
    QMdf = r["QMdf"]
    if p > 1 && !_isna(r["QM"])
        println(io, "Test of Moderators (coefficient", fit.m == 1 ? " " : "s ", _format_btt(fit.btt), "):", footsym[1])
        println(io, _rfmtt(r["QM"], "F"; df1=Int(QMdf[1]), df2=QMdf[2], pval=r["QMp"], digits=d))
        println(io)
    end
    se = Float64.(r["se"]); zval = Float64.(r["zval"]); pval = Float64.(r["pval"])
    cn = ["estimate", "se", "tval", "df", "pval", "ci.lb", "ci.ub"]
    dd = r["ddf"]; ddf = round.(dd isa Number ? fill(float(dd), p) : Float64.(dd); digits=2)
    cols = Vector{String}[_mv_fx(beta, d.est), _mv_fx(se, d.se), _mv_fx(zval, d.test), [_rnum(v) for v in ddf],
                          [_rfmtp(v, d.pval) for v in pval], _mv_fx(Float64.(r["ci.lb"]), d.ci), _mv_fx(Float64.(r["ci.ub"]), d.ci)]
    for j in 2:7                                                       # R: .addfootsym(res.table, 2:7, footsym[1])
        cn[j] = cn[j] * footsym[1]
        cols[j] = [c * " " for c in cols[j]]
    end
    push!(cn, ""); push!(cols, [_rsignif(v) for v in pval])
    println(io, "Model Results:")
    println(io)
    if fit.int_only
        _print_vector(io, cn, [c[1] for c in cols])
    else
        _print_matrix(io, String.(_rowdisp(fit.coefnames)), cn, cols; gap=2)
    end
    println(io)
    println(io, "---")
    println(io, "Signif. codes:  ", _SIGNIF_LEGEND)
    println(io)
    print(io, footsym[2], " results based on cluster-robust inference (var-cov estimator: ", r["vbest"])
    what = fit.int_only ? "t-test and confidence interval" : "t/F-tests and confidence intervals"
    if r["robumethod"] == "default"
        print(io, ",\n   approx ", what, ", df: residual method)")
    elseif get(r, "coef_test", "") == "Satterthwaite" && get(r, "conf_test", "") == "Satterthwaite" && get(r, "wald_test", "") == "HTZ"
        print(io, ",\n   approx ", what, ", df: Satterthwaite approx)")
    else
        print(io, ")")
    end
    println(io)
    println(io)
end


# ---- data frames (RFrame) and the confint() results of selection models --------------------------------------------

# R: print.data.frame(): columns formatted one by one, right-justified
function Base.show(io::IO, ::MIME"text/plain", x::RFrame)
    cols = Vector{String}[EscalcMethods._fmt_df_col(c isa Reshape.RFactor ? Reshape.labels(c) : c) for c in x.columns]
    EscalcMethods._print_df(io, String.(x.rownames), String.(x.names), cols; table=false)
end
Base.show(io::IO, x::RFrame) = show(io, MIME"text/plain"(), x)
# the conv_*() results: print.escalc() or print.data.frame()
Base.show(io::IO, m::MIME"text/plain", x::HelperFrame) =
    "escalc" in x.cls && haskey(x.attrs, "yi.names") ? show(io, m, _hf_escalc(x)) : show(io, m, Reshape._as_frame(x))
Base.show(io::IO, x::HelperFrame) = show(io, MIME"text/plain"(), x)

# R: print.confint.rma() and print.list.confint.rma() of confint(<selmodel fit>)
Base.show(io::IO, m::MIME"text/plain", x::SelmodelConfint) = _print_confint2(io, x; digits=_show_digits(io, x.digits))
Base.show(io::IO, x::ListSelmodelConfint) = show(io, MIME"text/plain"(), x)   # an AbstractVector subtype: keep R's text
function Base.show(io::IO, ::MIME"text/plain", x::ListSelmodelConfint)
    d = _rdigits(_show_digits(io, x.digits))
    println(io)
    for (j, c) in enumerate(x.parts)
        r = c.random
        cols = [[_rfmtx(v, d.var) for v in r[:, 1]], c.lb_sign .* [_rfmtx(v, d.var) for v in r[:, 2]],
                c.ub_sign .* [_rfmtx(v, d.var) for v in r[:, 3]]]
        _print_matrix(io, c.random_names, ["estimate", "ci.lb", "ci.ub"], cols; gap=1)
        j != length(x.parts) && println(io)
    end
    println(io)
end
