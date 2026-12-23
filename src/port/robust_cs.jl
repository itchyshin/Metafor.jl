# SPDX-License-Identifier: GPL-2.0-only
# anova() and predict() of fits made by robust(..., clubSandwich = TRUE).
# R (anova.rma.r, predict.rma.r): for a "robust.rma" object with x$robumethod == "clubSandwich" the tests and the degrees of
# freedom are worked out afresh at every call, by clubSandwich::Wald_test() (btt, and the omnibus test for X) and
# clubSandwich::linear_contrast() (one test, with its own degrees of freedom, per row of X or of the new moderator values),
# with vcov = x$vb, the stored vcovCR object. The stored degrees of freedom of the coefficients are not used.
# The port rebuilds that object (RobustCore.cs_state() on the original fit, the cluster variable and x$vbest) and calls
# RobustCore.cs_contrast() and RobustCore.cs_wald(). Fits without clubSandwich never get here (the context is `nothing`).

# What anova() and predict() need of a robust(clubSandwich = TRUE) fit: the clubSandwich state and R's x$coef_test, x$wald_test
struct CSCtx
    cs::RobustCore.CSState
    coef_test::String
    wald_test::String
end

# R: x$test, as predict.rma sets it before the intervals ("z" for coef_test = "z", else "t"; "saddlepoint" stops earlier)
_cs_test(c::CSCtx) = c.coef_test == "z" ? "z" : "t"

# the warnings of vcovCR() belong to the robust() call; R reads the stored object, so building it again is silent
_cs_state_quiet(F, cluster, vbest) = with_logger(() -> RobustCore.cs_state(F, cluster, vbest), NullLogger())

function _cs_ctx(r::RobustRma)
    r["robumethod"] == "clubSandwich" || return nothing
    F = RobustCore.fit_dict(getfield(r, :fit))
    return CSCtx(_cs_state_quiet(F, r["cluster"], r["vbest"]), String(r["coef_test"]), String(r["wald_test"]))
end

_cs_ctx(x) = nothing
_cs_ctx(x::RmaUni) = (r = getfield(x, :rx); r isa RobustRma ? _cs_ctx(r) : nothing)

function _cs_ctx(x::RmaMv)
    rb = x.robust
    (rb === nothing || rb.robumethod != "clubSandwich" || !hasproperty(rb, :csfit)) && return nothing
    return CSCtx(_cs_state_quiet(rb.csfit, rb.cluster, rb.vbest), String(rb.wrapfit["coef_test"]), String(rb.wrapfit["wald_test"]))
end

# R: try(<clubSandwich call>, silent = !isTRUE(verbose)) and then stop(<message>); any error of the call is replaced by the message
function _cs_try(f, msg::AbstractString)
    try
        return f()
    catch e
        e isa InterruptException && rethrow()
        throw(ErrorException(String(msg)))
    end
end

_cs_msg_wald_btt = "Could not obtain the cluster-robust Wald test (use verbose=TRUE for more details)."
_cs_msg_lc_anova = "Could not obtain the cluster-robust test(s) (use verbose=TRUE for more details)."
_cs_msg_wald_X = "Could not obtain the cluster-robust omnibus Wald test (use verbose=TRUE for more details)."
_cs_msg_lc_predict = "Could not obtain the linear contrast(s) (use verbose=TRUE for more details)."

_cs_dfnum(d) = (isinteger(d) && isfinite(d)) ? Int(d) : d

# R, anova.rma(btt = ): x$beta[btt] has already had 'rhs' taken off; QM, QMdf, QMp come from Wald_test(constraints = constrain_zero(btt))
function _cs_anova_btt(c::CSCtx, beta, btt)
    p = length(beta)
    w = _cs_try(() -> RobustCore.cs_wald(c.cs, beta, Matrix{Float64}(I, p, p)[btt, :], c.wald_test), _cs_msg_wald_btt)
    QM = isnan(w["Fstat"]) ? NaN : max(0.0, w["Fstat"])
    dn = Int(w["df_num"]); dd = float(w["df_denom"])
    return QM, (dn, _cs_dfnum(dd)), float(w["p_val"])
end

# R, anova.rma(X = ): one test per row by linear_contrast(), the omnibus test by Wald_test() when X has full row rank
function _cs_anova_X(x, c::CSCtx, Xm, beta, rhs, adj, dg, abbrev)
    m = size(Xm, 1)
    lc = _cs_try(() -> RobustCore.cs_contrast(c.cs, beta, Xm, c.coef_test), _cs_msg_lc_anova)
    rhs === nothing || @warn "Cannot use 'rhs' argument for 'robust.rma' objects based on 'clubSandwich'."
    rh = zeros(m)
    Xb = Vector{Float64}(lc["Est"]); se = Vector{Float64}(lc["SE"]); ddf = Vector{Float64}(lc["df"])
    zval = Xb ./ se
    pval = Vector{Float64}(lc["p_val"])
    QM = NaN; QMp = NaN; QMdf = missing
    if rank(Xm) == m
        w = _cs_try(() -> RobustCore.cs_wald(c.cs, beta, Xm, c.wald_test), _cs_msg_wald_X)
        QM = isnan(w["Fstat"]) ? NaN : max(0.0, w["Fstat"])
        QMdf = (Int(w["df_num"]), _cs_dfnum(float(w["df_denom"])))
        QMp = float(w["p_val"])
    end
    hyp = _hyp(Xm, rh, x.coefnames, dg.est)
    abbrev && (hyp = RmaList(NamedTuple{(Symbol("1"),)}((replace.(replace.(hyp[Symbol("1")], "factor(" => ""), ")" => ""),)), "data.frame"))
    adj === nothing || (pval = _padjust(pval, adj))
    return AnovaWald(_na(QM), QMdf, _na(QMp), Xb, se, zval, pval, nothing, m, "Wald.Xb",
                     (hyp=hyp, k=x.k, p=x.p, test=x.test, ddf=ddf, QMdf_na=QMdf === missing, digits=dg, cs=true))
end

# R, predict.rma(): linear_contrast(x, vcov = x$vb, test = x$coef_test, contrasts = X.new, p_values = FALSE, level = 1 - level)
# gives the predicted values, their standard errors and the degrees of freedom of each (Inf for coef_test = "z"). `alpha` is R's
# `level` there (after .level()); linear_contrast() stops for level = 0 and level = 100.
function _cs_predict_lc(c::CSCtx, beta, X_new, alpha)
    c.coef_test == "saddlepoint" && throw(ErrorException("Cannot use method when saddlepoint correction was used."))
    lc = _cs_try(() -> RobustCore.cs_contrast(c.cs, beta, X_new, c.coef_test; p_values=false, level=1 - alpha), _cs_msg_lc_predict)
    return Vector{Float64}(lc["Est"]), Vector{Float64}(lc["SE"]), Vector{Float64}(lc["df"])
end

# R: crit <- sapply(ddf, function(j) if (ddf[j] > 0) qt(...) else NA); an NA degrees of freedom stops at the if()
function _cs_crit(a, ddf)
    any(isnan, ddf) && throw(ErrorException("missing value where TRUE/FALSE needed"))
    return [d > 0 ? (isinf(d) ? _qnorm_upper(a) : _qt_upper(a, d)) : NaN for d in ddf]
end
