# SPDX-License-Identifier: GPL-2.0-only
#
# Methods for the "rma.glmm" class (RmaGlmm): print/summary text, predict, residuals, accessors and the
# methods that R does NOT provide for rma.glmm objects (they raise R's error message here too).
# Translated from metafor R/print.rma.glmm.r, print.summary.rma.r, residuals.rma.r, confint.rma.glmm.r, anova.rma.r,
# weights.rma.glmm.r, simulate.rma.r, qqnorm.rma.glmm.r, plot.rma.glmm.r, fsn.r, regtest.rma.r (5.3-4, pinned
# commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# Included INSIDE the Metafor module, after print_s5.jl, uni_methods.jl, bias.jl, influence.jl and rma_glmm.jl.
# See PROVENANCE-glmm-datasets-util.md for what is not translated (update(), labels(), emmprep() beyond the class check).

# ---------------------------------------------------------------- errors that R raises for rma.glmm

const _GLMM_NOMETHOD = "Method not available for objects of class \"rma.glmm\"."
_glmm_nomethod_err() = throw(ArgumentError(_GLMM_NOMETHOD))
# R: UseMethod() on an object of class c("rma.glmm", "rma") without a method
_glmm_noapplicable(fn::AbstractString) =
    throw(ArgumentError("no applicable method for '$fn' applied to an object of class \"c('rma.glmm', 'rma')\""))

# make sure each generic exists in this module (extended by the methods below); a later definition of the same
# function by another file extends the same generic
for nm in (:formula, :model_matrix, :se, :update, :emmprep, :simulate, :plot, :profile, :ranef, :blup, :rstandard,
           :rstudent, :hatvalues, :cooks_distance, :permutest, :robust, :trimfill, :fsn, :regtest, :qqnorm, :weights,
           :confint, :anova, :vif, :labels)
    isdefined(@__MODULE__, nm) || @eval function $nm end
end

# methods R does not have for rma.glmm: "Method not available for objects of class "rma.glmm"."
confint(x::RmaGlmm, args...; kwargs...) = _glmm_nomethod_err()
anova(x::RmaGlmm; kwargs...) = _glmm_nomethod_err()
anova(x::RmaGlmm, y::Rma; kwargs...) = _glmm_nomethod_err()
anova(x::Rma, y::RmaGlmm; kwargs...) = _glmm_nomethod_err()
anova(x::RmaGlmm, y::RmaGlmm; kwargs...) = _glmm_nomethod_err()
weights(x::RmaGlmm; kwargs...) = _glmm_nomethod_err()
simulate(x::RmaGlmm, args...; kwargs...) = _glmm_nomethod_err()
qqnorm(x::RmaGlmm, args...; kwargs...) = _glmm_nomethod_err()
plot(x::RmaGlmm, args...; kwargs...) = _glmm_nomethod_err()
fsn(x::RmaGlmm, args...; kwargs...) = _glmm_nomethod_err()
regtest(x::RmaGlmm, args...; kwargs...) = _glmm_nomethod_err()

# methods that exist only for rma.uni (UseMethod fails for rma.glmm)
ranef(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("ranef")
blup(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("blup")
rstandard(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("rstandard")
rstudent(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("rstudent")
hatvalues(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("hatvalues")
cooks_distance(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("cooks.distance")
profile(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("profile")
permutest(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("permutest")
robust(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("robust")
trimfill(x::RmaGlmm, args...; kwargs...) = _glmm_noapplicable("trimfill")

"""
    update(x::RmaGlmm, formula_=nothing; evaluate=true, kwargs...)

R's `update.rma`: re-evaluates the call that `rma_glmm()` recorded, with `formula_` updating the `mods` formula and the
keyword arguments replacing or adding arguments.
"""
update(x::RmaGlmm, args...; kwargs...) = update_rma(x, args...; kwargs...)

# emmprep(x::RmaGlmm; ...): the reference grid (EmmGrid) is built in emmprep.jl, together with rma.uni, rma.ls and rma.mv fits.

# ---------------------------------------------------------------- simple accessors

"""
    vif(x::RmaGlmm; btt, table=false, fixed=false, intercept=false)

Variance inflation factors of the moderator coefficients (R: `vif.rma`), as the same printable object as for the other
model classes (`"vifs"`, `"names"`, `"vif"`). `btt` gives a generalized VIF for a set of coefficients. As in R, `sim` and
`reestimate=true` stop with an error for this class. Intercept-only models raise R's error.
"""
function vif(x::RmaGlmm; btt=nothing, table::Bool=false, reestimate::Bool=false, sim=false, fixed::Bool=false,
             intercept::Bool=false, kwargs...)
    x.int_only && throw(ErrorException("VIFs not applicable to intercept-only models."))
    (sim === true || (!(sim isa Bool) && sim >= 2)) && throw(ErrorException("Cannot use 'sim' with models of class 'rma.glmm'."))
    reestimate && throw(ErrorException("Cannot use 'restimate=TRUE' with models of class 'rma.glmm'."))
    bttmiss = btt === nothing
    items, _ = _diag_vifblock(x, btt, bttmiss, x.p, x.int_incl, x.coefnames, x.intercept, x.vb, "beta", fixed, intercept,
                              false, x.X, nothing)
    res = Dict{String,Any}("class" => ["vif.rma"], "vif" => items, "vifs" => [i["vif"] for i in items],
                           "names" => bttmiss ? [i["coefname"] for i in items] : [i["coefs"] for i in items], "bttspec" => !bttmiss)
    xdig = _diag_resdigits(x, nothing)
    xdig === nothing || (res["digits"] = xdig)
    table && bttmiss && (res["table"] = _diag_coeftable(x, "beta"); res["test"] = x.test)
    return RResult{:vif}(res)
end

formula(x::RmaGlmm) = x.formula_mods === nothing ? nothing : deparse_formula(x.formula_mods)    # R: the deparsed formula, "~ablat"
model_matrix(x::RmaGlmm) = copy(x.X)     # changing the result must not change the fit
se(x::RmaGlmm; type=nothing) = NamedVec(copy(x.coefnames), copy(x.se))   # R: named by the coefficient names

# R: residuals.rma(); only type = "response" exists for rma.glmm
function residuals(x::RmaGlmm; type="response", na_action="na.omit")
    type = _matcharg(type, ("response", "rstandard", "rstudent", "pearson", "cholesky"))
    na = _naact(na_action)
    type in ("rstandard", "rstudent") && _glmm_noapplicable(type)
    type == "pearson" && throw(ArgumentError("Extraction of Pearson residuals not available for objects of class \"rma.glmm\"."))
    type == "cholesky" && throw(ArgumentError("Extraction of Cholesky residuals not available for objects of class \"rma.mh\", \"rma.peto\", or \"rma.glmm\"."))
    out = x.yi_f .- x.X_f * x.beta
    out = [abs(o) < 100 * eps(Float64) ? 0.0 : o for o in out]
    return _select_f(out, x, na)
end

# ---------------------------------------------------------------- print.rma.glmm

_glmm_istest(x::RmaGlmm) = x.test in ("knha", "adhoc", "t")

"""
    print_rma_glmm(io, x::RmaGlmm; digits, showfit=false, signif_stars=true, signif_legend=signif_stars, num=false)

Console output of `print(x)` for an `rma.glmm` object (R: `print.rma.glmm`), character for character (without styling).
"""
function print_rma_glmm(io::IO, x::RmaGlmm; digits=nothing, showfit::Bool=false, signif_stars::Bool=true,
                        signif_legend::Bool=signif_stars, num::Bool=false)
    d = _util_getdigits(x.digits, digits)
    fe = x.method in ("FE", "EE", "CE")
    _util_space() && println(io)                                           # .space()
    if fe
        print(io, x.int_only ? (x.method == "FE" ? "Fixed-Effects Model" : x.method == "EE" ? "Equal-Effects Model" : "Common-Effects Model") :
                  "Fixed-Effects with Moderators Model")
        print(io, " (k = ", x.k, ")")
    else
        print(io, x.int_only ? "Random-Effects Model" : "Mixed-Effects Model")
        print(io, " (k = ", x.k, "; ")
        print(io, "tau^2 estimator: ", x.method, ")")
    end
    if x.measure in ("OR", "IRR")
        print(io, "\n")
        x.model == "UM.FS" && print(io, "Model Type: Unconditional Model with Fixed Study Effects")
        x.model == "UM.RS" && print(io, "Model Type: Unconditional Model with Random Study Effects")
        x.model == "CM.AL" && print(io, "Model Type: Conditional Model with Approximate Likelihood")
        x.model == "CM.EL" && print(io, "Model Type: Conditional Model with Exact Likelihood")
    end
    if showfit
        print(io, "\n")
        fs = [_rfmtx(v, d.fit) for v in x.fit_stats.ML]
        print(io, "\n")
        _print_named(io, ["logLik", "deviance", "AIC", "BIC", "AICc"], fs)
        print(io, "\n")
    else
        print(io, "\n\n")
    end
    thr = eps(Float64) * 10
    if !fe
        tau2s = _rfmtx(x.tau2, d.var; thresh=thr) * (_isna(x.se_tau2) ? "" : string(" (SE = ", _rfmtx(x.se_tau2, d.sevar), ")"))
        tau = _rfmtx(x.tau2 < 0 ? NaN : sqrt(x.tau2), d.var; thresh=thr)
        if x.int_only
            println(io, "tau^2 (estimated amount of total heterogeneity): ", tau2s)
            println(io, "tau (square root of estimated tau^2 value):      ", tau)
            println(io, "I^2 (total heterogeneity / total variability):   ", _rfmtx(x.I2, 2; postfix="%"))
            print(io, "H^2 (total variability / sampling variability):  ", _rfmtx(x.H2, 2))
        else
            println(io, "tau^2 (estimated amount of residual heterogeneity):     ", tau2s)
            println(io, "tau (square root of estimated tau^2 value):             ", tau)
            println(io, "I^2 (residual heterogeneity / unaccounted variability): ", _rfmtx(x.I2, 2; postfix="%"))
            print(io, "H^2 (unaccounted variability / sampling variability):   ", _rfmtx(x.H2, 2))
        end
        print(io, "\n\n")
    end
    if !_isna(x.sigma2)
        println(io, "sigma^2 (estimated amount of study level variability): ", _rfmtx(x.sigma2, d.var; thresh=thr))
        println(io, "sigma (square root of estimated sigma^2 value):        ", _rfmtx(x.sigma2 < 0 ? NaN : sqrt(x.sigma2), d.var; thresh=thr))
        print(io, "\n")
    end
    if !_isna(x.QE_Wld) || !_isna(x.QE_LRT)
        println(io, x.int_only ? "Tests for Heterogeneity:" : "Tests for Residual Heterogeneity:")
        println(io, _rfmtt(x.QE_Wld, "Wld"; df=x.QE_df, pval=x.QEp_Wld, digits=d))
        println(io, _rfmtt(x.QE_LRT, "LRT"; df=x.QE_df, pval=x.QEp_LRT, digits=d))
        print(io, "\n")
    end
    if x.p > 1 && !_isna(x.QM)
        println(io, "Test of Moderators (coefficient", x.m == 1 ? " " : "s ", _format_btt(x.btt), "):")
        println(io, _glmm_istest(x) ? _rfmtt(x.QM, "F"; df1=x.QMdf[1], df2=x.QMdf[2], pval=x.QMp, digits=d) :
                                    _rfmtt(x.QM, "QM"; df=x.QMdf[1], pval=x.QMp, digits=d))
        print(io, "\n")
    end
    t = _glmm_istest(x)
    cn = ["estimate", "se", t ? "tval" : "zval"]
    cols = [[_rfmtx(v, d.est) for v in x.beta], [_rfmtx(v, d.se) for v in x.se], [_rfmtx(v, d.test) for v in x.zval]]
    if t
        push!(cn, "df"); push!(cols, [_rnum(round(float(x.dfs isa Missing ? NaN : x.dfs); digits=2)) for _ in x.beta])
    end
    push!(cn, "pval"); push!(cols, [_rfmtp(v, d.pval) for v in x.pval])
    push!(cn, "ci.lb"); push!(cols, [_rfmtx(v, d.ci) for v in x.ci_lb])
    push!(cn, "ci.ub"); push!(cols, [_rfmtx(v, d.ci) for v in x.ci_ub])
    if signif_stars
        push!(cn, ""); push!(cols, [_rsignif(v) for v in x.pval])
    end
    rn = copy(x.coefnames)
    if num
        w = length(string(length(rn)))
        rn = [string(lpad(i, w), ") ", r) for (i, r) in enumerate(rn)]
    end
    println(io, "Model Results:")
    println(io)
    if x.int_only
        _print_vector(io, cn, [c[1] for c in cols])
    else
        _print_matrix(io, rn, cn, cols; gap=2)
    end
    if signif_legend
        println(io)
        println(io, "---")
        println(io, "Signif. codes: ", " ", _SIGNIF_LEGEND)
    end
    _util_space() && println(io)                                           # .space()
    nothing
end

print_rma_glmm(io::IO, x; kw...) = throw(ArgumentError("Argument 'x' must be an object of class \"rma.glmm\"."))
# R: print(x, digits = ...) is show() with IOContext(:digits) (as for the other fit classes); without it, digits is missing
Base.show(io::IO, ::MIME"text/plain", x::RmaGlmm) = print_rma_glmm(io, x; digits=get(io, :digits, nothing))

"""
    SummaryGlmm

Result of `summary(x::RmaGlmm)` (R: `summary.rma`): the fitted object with `showfit = TRUE` when printed.
Fields of the model are forwarded.
"""
struct SummaryGlmm
    x::RmaGlmm
end
# R: summary.rma() stores the digits in force at the time (.get.digits() with the metafor option `digits`) in the object
function Base.summary(x::RmaGlmm; digits=nothing)
    d = _util_getdigits(x.digits, digits)
    flds = Dict{Symbol,Any}(n => getfield(x, n) for n in fieldnames(RmaGlmm))
    flds[:digits] = d
    return SummaryGlmm(RmaGlmm(; flds...))
end
Base.getproperty(s::SummaryGlmm, n::Symbol) = getproperty(getfield(s, :x), n)
Base.propertynames(s::SummaryGlmm, private::Bool=false) = propertynames(getfield(s, :x), private)
# R: print.summary.rma(x, digits = x$digits): .get.digits(digits, xdigits = x$digits, dmiss = FALSE), so the digits stored
# by summary() win over a later setmfopt(digits = ), and print(s, digits = ...) (IOContext(:digits)) wins over both
function Base.show(io::IO, ::MIME"text/plain", s::SummaryGlmm)
    x = getfield(s, :x)
    d = _util_getdigits(x.digits, something(get(io, :digits, nothing), x.digits))
    print_rma_glmm(io, x; showfit=true, digits=d)
end
Base.show(io::IO, s::SummaryGlmm) = show(io, getfield(s, :x))

"""
    coeftable_glmm(s) -> NamedTuple

`coef(summary(x))`: a table with columns `estimate, se, zval (tval), pval, ci_lb, ci_ub` (and `rownames`).
"""
function coef(s::SummaryGlmm)
    x = getfield(s, :x)
    return (rownames=copy(x.coefnames), estimate=copy(x.beta), se=copy(x.se), zval=copy(x.zval), pval=copy(x.pval),
            ci_lb=copy(x.ci_lb), ci_ub=copy(x.ci_ub))
end

# text of print(x, ...) as a vector of lines (what the oracle stores in `stdout`)
function _glmm_print_lines(x::RmaGlmm; kwargs...)
    io = IOBuffer(); print_rma_glmm(io, x; kwargs...)
    return split(String(take!(io)), '\n')[1:end-1]
end
