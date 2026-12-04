# SPDX-License-Identifier: GPL-3.0-or-later
#
# MetaforEstmeansd: the methods "qe", "bc" and "mln" of conv.fivenum(), a Julia translation of functions of the R
# package estmeansd 1.0.1 (Sean McGrath, XiaoFei Zhao, Russell Steele, Andrea Benedetti; licence GPL (>= 3)).
# See NOTICE and LICENSE in the folder above. The code below is the code that was in src/port/conv_fivenum_ext.jl of
# Metafor (JLFIX15), moved here without change to the numerics; `MP` is the Metafor module.
#
# Sources, translated function by function (read from the installed packages, R 4.6.0 library used for the oracles):
#   * estmeansd 1.0.1: qe.mean.sd, qe.fit, set.qe.fit.control, get.mean.sd, bc.mean.sd, get.location.scale.shape,
#     find.lambda, smooth.bc.transform, inv.smooth.bc.transform, sign_pow, round_lambda, mln.mean.sd, get.scenario,
#     check_errors.
#   * The Luo and Wan formulas come from Metafor (metaBLUE 1.0.0, see conv_blue.jl in Metafor).
#   * The optimisers they call: stats::optim(method = "L-BFGS-B") (optim_lbfgsb.jl of Metafor, a translation of R's
#     lbfgsb.c), stats::optim(method = "Nelder-Mead") (_sel_optim_nm in Metafor, R's nmmin), stats::optimize()
#     (_optimize_fma in Metafor, R's Brent_fmin), stats::rnorm() (RRngCore in Metafor: Mersenne-Twister and
#     inversion, as R's defaults).
#
# Deliberate stand-ins (COMPATIBILITY.md of Metafor):
#   * set.qe.fit.control() gets the Weibull starting shape from nlminb(start, obj, lower = 0.001), whose bounded PORT
#     driver (DRMNFB) is not translated; the unbounded DRMNF (nlminb_drmnf.jl of Metafor) is used, and its result is
#     accepted only if it is >= 0.001 and no NaN evaluation occurred (as R's tryCatch(warning=) would reject), else
#     start.val.
#   * R's qbeta() warns ("qbeta(a, *) =: x0 with |pbeta(x0,*) - alpha| = ... is not accurate") far in the tails, and
#     qe.fit() then drops the beta fit (tryCatch(warning = no.fit)). Distributions.jl's quantile does not warn; the
#     beta fit is dropped here when a quantile evaluated during the fit rounds to 1 (within 2 eps) or is not finite,
#     the corner (shape2 near its bound 0.001) in which R's warnings occur.

using Logging: with_logger, NullLogger
using Distributions: Normal, Beta, Gamma, quantile, cdf, logpdf
import Distributions
using Distributions.SpecialFunctions: gamma

# Metafor's own helpers that this code calls (MP is defined by the file that includes this one)
const RRngCore = MP.RRngCore
const NlminbDrmnf = MP.NlminbDrmnf
const OptimLbfgsb = MP.OptimLbfgsb
const _optimize_fma = MP._optimize_fma
const _sel_optim_nm = MP._sel_optim_nm
const _r_sd = MP._r_sd
const _mb_luo_mean = MP._mb_luo_mean
const _mb_wan_std = MP._mb_wan_std

# ---------------------------------------------------------------- estmeansd helpers

function _em_scenario(mn, q1, md, q3, mx)
    !any(isnan, (mn, q1, md, q3, mx)) && return "S3"
    !any(isnan, (q1, md, q3)) && return "S2"
    !any(isnan, (mn, md, mx)) && return "S1"
    error("Summary measures not in appropriate form. See documentation for\n       appropriate forms.")
end

function _em_quants(mn, q1, md, q3, mx, sc)
    sc == "S1" ? [mn, md, mx] : sc == "S2" ? [q1, md, q3] : [mn, q1, md, q3, mx]
end

# check_errors() (its warning about tied quantiles is muffled by conv.fivenum, so it is not raised here)
function _em_check(q, n)
    (isnan(n) || n < 3 || n > 1e6) && error("Value of n must be between 3 and 1,000,000")
    any(i -> q[i] > q[i + 1], 1:length(q)-1) && error("The quantiles are not in increasing order.")
    nothing
end

_em_round_lambda(l; min_lambda=0.0) = abs(l) < 1e-8 ? 0.0 : Base.max(min_lambda, l)
_em_sign_pow(a, b) = sign(a) * abs(a)^b
_em_bc(v, l) = abs(l) < 1e-8 ? log.(v) : (_em_sign_pow.(v, l) .- 1) ./ l
_em_invbc(v, l) = abs(l) < 1e-8 ? exp.(v) : _em_sign_pow.(v .* l .+ 1, 1 / l)

# R's rnorm(n, mu, sigma) with the default generators
function _em_rnorm(n, mu, sigma)
    nn = Int(trunc(n))
    out = Vector{Float64}(undef, nn)
    for i in 1:nn
        if isnan(mu) || !isfinite(sigma) || sigma < 0
            out[i] = NaN
        elseif sigma == 0 || !isfinite(mu)
            out[i] = mu
        else
            out[i] = fma(sigma, RRngCore.norm_rand(), mu)
        end
    end
    out
end

# R's mean(): sum / n, refined by a second pass
function _em_mean(v)
    n = length(v)
    n == 0 && return NaN
    s = 0.0
    for z in v; s += z; end
    s /= n
    if isfinite(s)
        t = 0.0
        for z in v; t += z - s; end
        s += t / n
    end
    s
end
_em_sd(v) = length(v) < 2 ? NaN : _r_sd(collect(Float64, v))

# R's optimize(f, c(lo, hi), tol, maximum): the argument of the minimum / maximum
function _em_optimize(f, lo, hi; tol=eps(Float64)^0.25, maximum=false)
    with_logger(NullLogger()) do
        maximum ? _optimize_fma(x -> -f(x), lo, hi; tol=tol) : _optimize_fma(f, lo, hi; tol=tol)
    end
end

# ---------------------------------------------------------------- bc.mean.sd (preserve.tail = FALSE, avoid.mc = FALSE)

function _em_find_lambda(q, sc)
    lg = log.(q)
    rd = sc == "S3" ? ((lg[4] - lg[3]) / (lg[3] - lg[2]) - 1)^2 + ((lg[5] - lg[3]) / (lg[3] - lg[1]) - 1)^2 :
                      ((lg[3] - lg[2]) / (lg[2] - lg[1]) - 1)^2
    abs(rd) < 1e-8 && return 0.0
    function err(l)
        t = _em_bc(q, l)
        sc == "S3" ? ((t[4] - t[3]) / (t[3] - t[2]) - 1)^2 + ((t[5] - t[3]) / (t[3] - t[1]) - 1)^2 :
                     ((t[3] - t[2]) / (t[2] - t[1]) - 1)^2
    end
    _em_optimize(err, -2.0, 3.0)
end

function _em_bc_mean_sd(mn, q1, md, q3, mx, n)
    sc = _em_scenario(mn, q1, md, q3, mx)
    q = _em_quants(mn, q1, md, q3, mx, sc)
    _em_check(q, n)
    lam = _em_round_lambda(_em_find_lambda(q, sc))
    t = _em_bc(q, lam)
    loc = _mb_luo_mean(t, n, sc); sc_ = _mb_wan_std(t, n, sc); shape = lam
    rv = _em_rnorm(n + 1000, loc, sc_)
    if shape >= 1e-8
        rv = rv[(rv .>= -1 / shape) .& (rv .<= 2 * loc + 1 / shape)]
    elseif shape <= -1e-8
        rv = rv[(rv .<= -1 / shape) .& (rv .>= 2 * loc + 1 / shape)]
    end
    b = _em_invbc(rv, shape)
    (est_mean=_em_mean(b), est_sd=_em_sd(b), location=loc, scale=sc_, shape=shape)
end

# ---------------------------------------------------------------- mln.mean.sd

function _em_mln_logl(v, mu, sigma, n, h, j, k, sc)
    d = Normal(mu, sigma)
    lpdf(x) = logpdf(d, x)
    P(x) = cdf(d, x)
    if sc == "S1"
        return lpdf(v[1]) + lpdf(v[2]) + lpdf(v[3]) + (j - 2) * log(P(v[2]) - P(v[1])) + (n - j - 1) * log(P(v[3]) - P(v[2]))
    elseif sc == "S2"
        return lpdf(v[1]) + lpdf(v[2]) + lpdf(v[3]) + (h - 1) * Distributions.logcdf(d, v[1]) + (j - h - 1) * log(P(v[2]) - P(v[1])) +
               (k - j - 1) * log(P(v[3]) - P(v[2])) + (n - k) * Distributions.logccdf(d, v[3])
    else
        return lpdf(v[1]) + lpdf(v[2]) + lpdf(v[3]) + lpdf(v[4]) + lpdf(v[5]) + (h - 2) * log(P(v[2]) - P(v[1])) +
               (j - h - 1) * log(P(v[3]) - P(v[2])) + (k - j - 1) * log(P(v[4]) - P(v[3])) + (n - k - 1) * log(P(v[5]) - P(v[4]))
    end
end

function _em_mln_mean_sd(mn, q1, md, q3, mx, n)
    sc = _em_scenario(mn, q1, md, q3, mx)
    q = _em_quants(mn, q1, md, q3, mx, sc)
    _em_check(q, n)
    h = floor(0.25 * n + 1); j = floor(0.5 * n + 1); k = floor(0.75 * n + 1)
    bct(l, x) = l == 0 ? log(x) : (x^l - 1) / l
    function logl_lambda(l)
        v = [bct(l, z) for z in q]
        mu = _mb_luo_mean(v, n, sc); sigma = _mb_wan_std(v, n, sc)
        (isnan(sigma) || sigma <= 0) && return NaN          # R: dnorm(sd <= 0) is NaN (sd = 0: -Inf / NaN terms)
        _em_mln_logl(v, mu, sigma, n, h, j, k, sc)
    end
    lam = _em_round_lambda(_em_optimize(logl_lambda, 0.0, 10.0; tol=0.001, maximum=true))
    v = [bct(lam, z) for z in q]
    m0 = _mb_luo_mean(v, n, sc); s0 = _mb_wan_std(v, n, sc)
    nll(th) = (th[2] < 0 || isnan(th[2])) ? NaN : th[2] == 0 ? NaN : -_em_mln_logl(v, th[1], th[2], n, h, j, k, sc)
    est = _sel_optim_nm(nll, [m0, s0])
    mu_l, s_l = est.par[1], est.par[2]
    dl = _em_rnorm(10000, mu_l, s_l)
    lam != 0 && (dl = dl[(dl .> -1 / lam) .& (dl .< 2 * mu_l + 1 / lam)])
    rv = lam == 0 ? exp.(dl) : (lam .* dl .+ 1) .^ (1 / lam)
    (est_mean=_em_mean(rv), est_sd=_em_sd(rv), location=mu_l, scale=s_l, shape=lam)
end

# ---------------------------------------------------------------- qe.mean.sd

# R's q-functions used by qe.fit()
_em_qnorm(p, m, s) = m + s * RRngCore.qnorm(p)
_em_qlnorm(p, m, s) = exp(_em_qnorm(p, m, s))
_em_qgamma(p, a, r) = quantile(Gamma(a, 1 / r; check_args=false), p)
_em_qweibull(p, k, s) = (k <= 0 || s <= 0) ? NaN : s * (-log1p(-p))^(1 / k)
# R's qbeta() warns "... is not accurate" where its iteration cannot resolve the quantile; here that is taken to be a
# quantile that rounds to 1 within 2 eps (or is not finite) for p < 1 (stand-in, see the header)
const _EM_QBETA_WARN = Ref(false)
function _em_qbeta(p, a, b)
    x = quantile(Beta(a, b; check_args=false), p)
    (!isfinite(x) || (p < 1 && x >= 1 - 2 * eps(Float64))) && (_EM_QBETA_WARN[] = true)
    x
end

# R arithmetic: log() of a negative number and a negative number to a non-integer power are NaN (with a warning that
# estmeansd's callers muffle), not an error
_em_rlog(x) = x < 0 ? NaN : log(x)
_em_rpow(x, y) = (x < 0 && !isinteger(y)) ? NaN : x^y
_em_rgamma(x) = (x <= 0 && isinteger(x)) || isnan(x) ? NaN : gamma(x)

# set.qe.fit.control(quants, n, scenario, twosample_default = FALSE)
function _em_qe_control(q, n, sc)
    con = Dict{String,Any}()
    if sc in ("S1", "S2")
        con["norm.mu.bounds"] = [q[1], q[3]]; med = q[2]
        minimum(q) > 0 && (con["lnorm.mu.bounds"] = [log(q[1]), log(q[3])])
    else
        con["norm.mu.bounds"] = [q[2], q[4]]; med = q[3]
        minimum(q) > 0 && (con["lnorm.mu.bounds"] = [log(q[2]), log(q[4])])
    end
    con["norm.sigma.bounds"] = [0.001, 50.0]; con["lnorm.sigma.bounds"] = [0.001, 10.0]
    mh = _mb_luo_mean(q, n, sc); sh = _mb_wan_std(q, n, sc)
    con["norm.mu.start"] = mh; con["norm.sigma.start"] = sh
    con["lnorm.mu.start"] = _em_rlog(mh / sqrt(1 + (sh / mh)^2)); con["lnorm.sigma.start"] = sqrt(log(1 + (sh / mh)^2))
    con["gamma.shape.start"] = mh^2 / sh^2; con["gamma.rate.start"] = mh / sh^2
    con["beta.shape1.start"] = mh * (((mh * (1 - mh)) / (sh^2)) - 1)
    con["beta.shape2.start"] = con["beta.shape1.start"] * (1 - mh) / mh
    sv = _em_rpow(mh / sh, 1.086)
    obj(kv) = (k = kv[1]; t1 = _em_rgamma((k + 2) / k); t2 = _em_rgamma((k + 1) / k); t3 = t1 / (t2^2) - 1;
               t3 = t3 < 0 ? NaN : sqrt(t3); ((sh / mh) - t3)^2)
    ws = NaN
    if isfinite(sv)
        r = try
            NlminbDrmnf.nlminb([sv], kv -> (v = obj(kv); v), control=nothing, trace_io=devnull)
        catch
            nothing
        end
        if r !== nothing && r.nan_warnings == 0 && r.par[1] >= 0.001
            ws = r.par[1]
        end
    end
    con["weibull.shape.start"] = isnan(ws) ? sv : ws
    con["weibull.scale.start"] = mh / _em_rgamma((con["weibull.shape.start"] + 1) / con["weibull.shape.start"])
    for nm in ("gamma.shape", "gamma.rate", "weibull.shape", "weibull.scale")
        con[nm * ".bounds"] = [0.001, 100.0]
    end
    con["beta.shape1.bounds"] = [1e-3, 40.0]; con["beta.shape2.bounds"] = [1e-3, 40.0]
    con
end

# qe.fit() and qe.mean.sd(): (est_mean, est_sd, selected_dist, values, pars)
function _em_qe_mean_sd(mn, q1, md, q3, mx, n)
    sc = _em_scenario(mn, q1, md, q3, mx)
    q = _em_quants(mn, q1, md, q3, mx, sc)
    _em_check(q, n)
    probs = sc == "S1" ? [1 / n, 0.5, 1 - 1 / n] : sc == "S2" ? [0.25, 0.5, 0.75] : [1 / n, 0.25, 0.5, 0.75, 1 - 1 / n]
    all(==(0), q) && (q = fill(1e-2, length(q)))      # R: if (min(quants == 0)), true only when all are 0
    con = _em_qe_control(q, n, sc)
    # R's con$<name>.bound partially matches <name>.bounds; a missing entry is NULL, so c(NULL[1], x) has length 1
    bnd(nm1, nm2, i) = (b1 = get(con, nm1 * ".bounds", nothing); b2 = con[nm2 * ".bounds"];
                        b1 === nothing ? [b2[i]] : [b1[i], b2[i]])
    function fit(qf, s1, s2, n1, n2)
        f(th) = (z = 0.0; for i in eachindex(probs); z += (qf(probs[i], th[1], th[2]) - q[i])^2; end; z)
        try
            r = OptimLbfgsb.optim_lbfgsb(f, [Float64(con[s1]), Float64(con[s2])]; lower=bnd(n1, n2, 1), upper=bnd(n1, n2, 2))
            (r.par, r.value)
        catch
            (nothing, NaN)
        end
    end
    fn = fit(_em_qnorm, "norm.mu.start", "norm.sigma.start", "norm.mu", "norm.sigma")
    fl = fg = fw = fb = (nothing, NaN)
    if minimum(q) >= 0
        fl = fit(_em_qlnorm, "lnorm.mu.start", "lnorm.sigma.start", "lnorm.mu", "lnorm.sigma")
        fg = fit(_em_qgamma, "gamma.shape.start", "gamma.rate.start", "gamma.shape", "gamma.rate")
        fw = fit(_em_qweibull, "weibull.shape.start", "weibull.scale.start", "weibull.shape", "weibull.scale")
        _EM_QBETA_WARN[] = false
        fb = fit(_em_qbeta, "beta.shape1.start", "beta.shape2.start", "beta.shape1", "beta.shape2")
        _EM_QBETA_WARN[] && (fb = (nothing, NaN))     # R: tryCatch(warning = no.fit); stand-in for qbeta's warning
    end
    names_ = ["normal", "log-normal", "gamma", "weibull", "beta"]
    fits = [fn, fl, fg, fw, fb]
    values = [f[2] for f in fits]
    ok = findall(!isnan, values)
    isempty(ok) && error("argument is of length zero")
    sel = ok[argmin(values[ok])]
    function ms(i)
        p = fits[i][1]
        p === nothing && return (NaN, NaN)
        i == 1 ? (p[1], p[2]) :
        i == 2 ? (exp(p[1] + p[2]^2 / 2), sqrt((exp(p[2]^2) - 1) * exp(2 * p[1] + p[2]^2))) :
        i == 3 ? (p[1] / p[2], sqrt(p[1] / (p[2]^2))) :
        i == 4 ? (p[2] * gamma(1 + 1 / p[1]), sqrt(p[2]^2 * (gamma(1 + 2 / p[1]) - (gamma(1 + 1 / p[1]))^2))) :
                 (p[1] / (p[1] + p[2]), sqrt(p[1] * p[2] / ((p[1] + p[2])^2 * (p[1] + p[2] + 1))))
    end
    m, s = ms(sel)
    (est_mean=m, est_sd=s, selected_dist=names_[sel], values=values, pars=[f[1] for f in fits],
     means=[ms(i)[1] for i in 1:5], sds=[ms(i)[2] for i in 1:5], con=con)
end

# Tell Metafor that the methods are available (called when the add-on is loaded).
function _register()
    MP._register_estmeansd!((qe=_em_qe_mean_sd, bc=_em_bc_mean_sd, mln=_em_mln_mean_sd))
    nothing
end
