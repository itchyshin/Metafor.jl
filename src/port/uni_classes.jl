# SPDX-License-Identifier: GPL-2.0-only
# rma.uni methods on trimfill() and robust() results.
# R (trimfill.rma.uni.r, robust.rma.uni.r): both results ARE rma.uni fits with a class on top ("rma.uni.trimfill" or "robust.rma"),
# so every rma.uni method works on them and reads the elements that were replaced (slab, ids and k.all; or vb, se, the tests and
# the degrees of freedom), except where .chkclass(notav = "robust.rma") refuses them.
# Here TrimfillRma and RobustRma are containers around an RmaUni. _as_uni() gives the RmaUni that R's object is: the fit with
# those elements replaced and with the container itself in the field `rx`, from which _uni_rclass() reads R's class vector.
# The loop at the end sends the generics to that fit. A new method for RmaUni needs only its name in _UNI_GENERICS.

const UniWrap = Union{TrimfillRma,RobustRma}

# R: class(x) of an rma.uni fit. trimfill() puts its class before that of its fit; robust() sets all three (in this order)
_uni_rclass(x::RmaUni) = (r = getfield(x, :rx); r === nothing ? ["rma.uni", "rma"] : _uni_rclass(r))
_uni_rclass(x::TrimfillRma) = ["rma.uni.trimfill"; _uni_rclass(x["fit"])]
_uni_rclass(::RobustRma) = ["robust.rma", "rma", "rma.uni"]
_is_robust_uni(x) = x isa RmaUni && getfield(x, :rx) isa RobustRma
_chk_notrobust_uni(x) = _is_robust_uni(x) && throw(ArgumentError(_notavail_msg("robust.rma")))

_as_uni(x) = x
# R copies on assignment: the new fit gets its own arrays, so that changing a result never changes the fit it was made from
_own(v) = v
_own(v::Union{AbstractArray,Dict}) = copy(v)
_own(v::NamedTuple) = map(_own, v)
# the fit with the fields in `new` replaced; the call and the digits of a fit are registered under the identity of `beta`
function _uni_replace(x::RmaUni, new=(;))
    res = RmaUni((haskey(new, f) ? new[f] : _own(getfield(x, f)) for f in fieldnames(RmaUni))...)
    call0 = rcall(x)
    call0 === nothing || (_FIT_CALLS[getfield(res, :beta)] = call0)
    return _set_fit_digits!(res, _fit_digits(x))
end
function _as_uni(x::TrimfillRma)
    slab = x["slab"]
    return _uni_replace(x["fit"], (ids=collect(Int, x["ids"]), slab=slab isa AbstractVector{<:Integer} ? collect(Int, slab) : String.(slab),
                                   slab_null=x["slab.null"], k_all=x["k.all"], rx=x))
end
function _as_uni(r::RobustRma)
    x = getfield(r, :fit)
    fl(v) = Float64[float(z) for z in (v isa AbstractArray ? vec(v) : [v])]
    na(v) = v === nothing ? missing : float(v)
    dd = r["dfs"]
    # R: one whole number, unless clubSandwich = TRUE (_rx_df)
    dfs = r["robumethod"] == "clubSandwich" || !(dd isa Real && isinteger(dd)) ? missing : Int(dd)
    res = _uni_replace(x, (se=fl(r["se"]), zval=fl(r["zval"]), pval=fl(r["pval"]), ci_lb=fl(r["ci.lb"]), ci_ub=fl(r["ci.ub"]),
                           vb=Matrix{Float64}(r["vb"]), QM=na(r["QM"]), QMdf=(x.m, dfs), QMp=na(r["QMp"]), test="t", dfs=dfs, s2w=1.0, rx=r))
    dig = _dig_nt(r["digits"])
    (_fit_digits(x) === nothing && all(==(4), dig)) || _set_fit_digits!(res, dig)
    return res
end

# x$ddf, x$dfs and x$QMdf of a fit with a class on top. After robust(clubSandwich = TRUE) there is one value per coefficient, not a
# whole number (coef_test = "saddlepoint": a single NA)
function _rx_df(x::RmaUni, s::Symbol)::Union{Missing,Int,Vector{Float64},Tuple{Int,Union{Missing,Int}},Tuple{Real,Float64}}
    r = getfield(x, :rx)
    (r isa RobustRma && r["robumethod"] == "clubSandwich") || return getfield(x, s === :ddf ? :dfs : s)
    if s === :QMdf
        q = r["QMdf"]
        return (isfinite(q[1]) ? Int(q[1]) : NaN, float(q[2]))
    end
    d = r["dfs"]
    return d isa Number ? [float(d)] : Float64.(vec(d))
end

# R: qt(a, df, lower.tail = FALSE) for one or several degrees of freedom
_qt_ddf(a, d) = _qt_upper(a, d)
_qt_ddf(a, d::AbstractVector) = [isnan(v) ? NaN : isinf(v) ? _qnorm_upper(a) : _qt_upper(a, v) for v in d]
# R: a vector shorter than the other operand is recycled, with a warning when the length is not a multiple
function _recycle_r(v::AbstractVector, n::Integer)
    n % length(v) == 0 || @warn "longer object length is not a multiple of shorter object length"
    return [v[mod1(i, length(v))] for i in 1:n]
end

# generics whose first argument is a fit (anova, and AIC, BIC and fitstats, which take several, are below)
const _UNI_GENERICS = (:addpoly, :addpoly_rma, :anova_list, :baujat, :blup, :coef, :confint, :cooks_distance, :cumul,
    :deltamethod, :deviance, :df_residual, :dfbetas, :emmprep, :emmprep_args, :fit_ni, :fitted, :forest, :forest_trace,
    :formula, :formula_rma, :fsn, :funnel, :funnel_trace, :gosh, :gosh_data, :hatvalues, :hc, :hettest, :influence, :labbe, :leave1out, :llplot,
    :logLik, :model_matrix, :model_matrix_rma, :nobs, :pairmat, :permutest, :plot, :plot_rma, :predict, :profile, :profile_rma_uni,
    :qqnorm, :radial, :ranef, :ranktest, :rcall, :regplot, :regtest, :reporter, :residuals, :robust, :rstandard, :rstudent,
    :se_rma, :selmodel, :selmodel_rma_uni, :simulate, :simulate_rma, :tes, :trimfill, :update, :update_rma, :vcov, :vif, :weights)
# (se() is not in the list: its default method already gives sqrt(diag(vcov(x))) for these results, as a plain vector)
# R: .chkclass(class(x), notav = c("robust.rma", ...)) at the top of the method
const _ROBUST_NOTAV = (:baujat, :cumul, :fsn, :gosh, :gosh_data, :hettest, :leave1out, :permutest, :plot, :plot_rma, :radial, :regtest, :reporter,
    :rstandard, :selmodel, :selmodel_rma_uni, :tes, :trimfill, :update, :update_rma)

for f in _UNI_GENERICS
    # typeof(f): cumul and profile_rma_uni belong to submodules
    # R: funnel() of a trimfill() result draws the filled-in studies apart (its own method, tr_Missing_plot_methods_and_plot_family_exports.jl)
    f in (:funnel, :funnel_trace) || @eval (::typeof($f))(x::TrimfillRma, args...; kw...) = $f(_as_uni(x), args...; kw...)
    if f in _ROBUST_NOTAV
        @eval (::typeof($f))(x::RobustRma, args...; kw...) = throw(ArgumentError(_notavail_msg("robust.rma")))
    else
        @eval (::typeof($f))(x::RobustRma, args...; kw...) = $f(_as_uni(x), args...; kw...)
    end
end
funnel_trace(x::TrimfillRma; draw::Bool=false, kw...) = funnel(x; draw=draw, kw...)

# several fits: any of them may be one of these results
for f in (:AIC, :BIC, :fitstats)
    @eval $f(x::Union{RmaAny,UniWrap}, others::Union{RmaAny,UniWrap}...; kw...) = $f(_as_uni(x), map(_as_uni, others)...; kw...)
end
anova(x::UniWrap; kw...) = anova(_as_uni(x); kw...)
anova(x::UniWrap, y, more...; kw...) = anova(_as_uni(x), _as_uni(y), map(_as_uni, more)...; kw...)
anova(x::Rma, y::UniWrap, more...; kw...) = anova(x, _as_uni(y), map(_as_uni, more)...; kw...)

# R: summary.rma() keeps every element of the object
Base.summary(x::TrimfillRma; digits=nothing) = SummaryRma(_as_uni(x), digits)

# R: summary() of a summary object is a summary object again; the digits stay unless new ones are given
for T in (:SummaryRma, :SummaryRmaMv, :SummarySelmodel, :SummaryRmaX)
    @eval Base.summary(s::$T; digits=nothing) = digits === nothing ? s : $T(getfield(s, :x), digits)
end
Base.summary(s::SummaryRobust; digits=nothing) = digits === nothing ? s : SummaryRobust(getfield(s, :r), digits)
Base.summary(s::SummaryGlmm; digits=nothing) = digits === nothing ? s : summary(getfield(s, :x); digits=digits)
