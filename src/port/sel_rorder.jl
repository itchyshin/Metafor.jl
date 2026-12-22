# SPDX-License-Identifier: GPL-2.0-only
#
# selmodel() in R's arithmetic on macOS arm64 (default ON there when vecLib is found, OFF elsewhere; R's LAPACK routines are those of libRlapack when R is installed and their Julia translations otherwise, see mv_rorder.jl;
# METAFOR_SEL_VECLIB=0 opts out, =1 forces; `Metafor.sel_rorder!(on)`).
#
# R's optim(method = "BFGS") with a finite-difference gradient takes a different path when one objective value or one
# starting value differs by one unit in the last place, and the likelihood of a selection model is often flat in delta
# (logistic model on the BCG data: delta 0.042 with a standard error of 6.1). Measured with R itself: changing the start
# value of beta or tau^2 by one unit in the last place moves R's standard errors by up to 1.2e-5 relative. So the port
# can only reproduce R's standard errors when the whole chain is R's to the last bit. This file evaluates that chain as
# R 4.6.0 (CRAN build for macOS arm64) does:
#   * the start fit: rma.uni(method = "ML") by Fisher scoring from the HE start, .invcalc = tcrossprod(qr.solve()) by
#     LINPACK dqrdc2 / dqrsl with vecLib's ddot / dnrm2 (R's allocator alignment emulated), %*% / crossprod / tcrossprod
#     by vecLib (R's matprod rule), sum() sequential;
#   * .selmodel.ll.cont: pnorm() and dnorm() are translations of R's nmath pnorm.c / dnorm.c with the fused
#     multiply-adds of the compiled library (dnorm: 0.5 x x + M_LN_SQRT_2PI in the log form, -0.5 x2 - x1 in the split
#     form), exp / log / pow from the system libm, `^` by R's rule (x^2 = x * x), plogis() as 1 / (1 + exp(-x));
#   * integrate(): QUADPACK dqagie / dqk15i (quadpack_qagi.jl) with the fused multiply-adds clang puts into the
#     Gauss-Kronrod sums of dqk15i (resg, resk, resabs, resasc) and libm pow in the error estimate;
#   * optim(method = "BFGS"): vmmin() with the fused multiply-adds of the compiled routine (selmodel.jl, `fused`);
#   * numDeriv::hessian (numderiv.jl; R code, no contraction) and chol2inv(chol()) of the Hessian by R's libRlapack.
# Where the fused operations are was read from the disassembly of libR.dylib (functions Rf_dnorm4, Rf_pnorm_both,
# rdqk15i, Rdqagi, rdqelg, vmmin) of R 4.6.0 arm64; pnorm_both (non-log), rdqagie, rdqelg and rdqpsrt have none.
#
# Reach: selection models whose likelihood is .selmodel.ll.cont (beta, halfnorm, negexp, logistic, power, negexppow and
# their "1" and "2" variants) fitted with the default optimizer (optim, BFGS) and Hessian (numDeriv). The start fit is
# R's when the input model is intercept-only or has moderators, has no user weights, no fixed tau^2 and default
# control. Not covered (portable arithmetic as before): the step-function and truncation models (.selmodel.ll.stepfun,
# .selmodel.ll.trunc), other optimizers (their compiled loops were not read), the rescaling of moderators (scaleX).
# Translated from R 4.6.0 (src/nmath/pnorm.c, dnorm.c, plogis.c, src/main/arithmetic.c, src/appl/integrate.c, optim.c,
# dqrdc2.f, dqrsl.f, src/library/base/R/qr.R) and metafor 5.3-4 (R/selmodel.rma.uni.r, R/misc.func.hidden.selmodel.r,
# R/rma.uni.r); Copyright R Core Team, Wolfgang Viechtbauer (GPL-2 or later). The LINPACK translation is the one of the
# location-scale path (same algorithm, kept here under its own names so that this file stands alone).

module SelROrder

const ON = Ref(false)
const WHY = Ref("")
const _LIBM = "libSystem.B.dylib"

_platform_ok() = Sys.isapple() && Sys.ARCH === :aarch64

function _load(mvload::Function)
    if !_platform_ok()
        WHY[] = "R's order of arithmetic for selmodel (METAFOR_SEL_VECLIB) needs macOS on arm64 (Apple vecLib, libm and R's libRlapack)"
        return false
    end
    ok = try
        mvload()
    catch e
        WHY[] = sprint(showerror, e); false
    end
    ok || (isempty(WHY[]) && (WHY[] = "R's libRlapack.dylib or vecLib could not be loaded"); return false)
    WHY[] = ""
    return true
end

# Default resolution (same rule as METAFOR_MV_VECLIB and METAFOR_GLMM_VECLIB): =0 off; =1 forced on (one @info line, no
# error, when it cannot be honored); unset or any other value: ON only on macOS arm64 when the libraries load, OFF elsewhere.
function resolve_default(envval::AbstractString, apple_arm64::Bool, loader::Function)
    envval == "0" && return (false, "")
    if envval == "1"
        ok = loader()
        return (ok, ok ? "" : "METAFOR_SEL_VECLIB=1 cannot be honored, selmodel stays in its default arithmetic: $(WHY[])")
    end
    apple_arm64 || return (false, "")
    return (loader(), "")
end

"""set!(on) -> Bool: switch R's order of arithmetic in selmodel() on or off; false if it cannot be used here."""
function set!(on::Bool, mvload::Function)
    if on && !_load(mvload)
        ON[] = false
        @warn "selmodel stays in its default arithmetic: $(WHY[])"
        return false
    end
    ON[] = on
    return on
end

lexp(x::Float64) = ccall((:exp, _LIBM), Float64, (Float64,), x)
llog(x::Float64) = ccall((:log, _LIBM), Float64, (Float64,), x)
lpow(x::Float64, y::Float64) = ccall((:pow, _LIBM), Float64, (Float64, Float64), x, y)

_mvload() = parentmodule(@__MODULE__).MvROrder.available()

function __init__()
    ev = get(ENV, "METAFOR_SEL_VECLIB", "")
    on, msg = try
        resolve_default(ev, _platform_ok(), () -> _load(_mvload))
    catch e
        WHY[] = sprint(showerror, e)
        (false, ev == "1" ? "METAFOR_SEL_VECLIB=1 cannot be honored, selmodel stays in its default arithmetic: $(WHY[])" : "")
    end
    ON[] = on
    isempty(msg) || @info msg
end

end # module SelROrder

"`sel_rorder!(on)`: switch selmodel()'s R-order arithmetic on or off (macOS arm64 only); returns the new state."
sel_rorder!(on::Bool) = SelROrder.set!(on, MvROrder.available)

_selr_on() = SelROrder.ON[]

# Every objective evaluation of a selmodel() fit, in call order, when set to a function (par, value) -> nothing
# (used by test/port/runtests_sel_rorder.jl to compare the evaluation sequence with R's; `nothing` otherwise).
const _SEL_TRACE = Ref{Any}(nothing)

# The R-order start fit supports the default weighting and variance controls, with
# configurable Fisher-scoring threshold and iteration limit.
function _selr_supported_start(x)
    con = getfield(x, :control)
    threshold = get(con, :threshold, NaN)
    maxiter = get(con, :maxiter, -1)
    x.weights === nothing && x.weighted && !x.tau2_fix && isfinite(threshold) && threshold > 0 && maxiter > 0 &&
        get(con, :tau2_init, 0) === nothing && get(con, :stepadj, NaN) == 1.0 && get(con, :tau2_min, NaN) == 0.0 &&
        get(con, :tau2_max, NaN) == 100.0 && get(con, :ll0check, false) === true
end

# qnorm() and qchisq() of R itself: nmath's routines in libR.dylib, the library that R's libRlapack (opened by MvROrder) already
# links, so no new library enters the process. Used for the two constants of profile() and confint() of a selection model
# (qnorm(0.995) of the grid limits, qchisq(level, 1) of the likelihood-ratio bound); Distributions' values differ from R's in the
# last bits (qchisq(0.95, 1): 4 ulps), and a bound of a flat profile moves by 1e-12 with them, or is not found at all. `nothing` when libR is not found
# (no R on this machine: both are then RNmath's, see below).
# nmath reads R's constants R_PosInf, R_NegInf, R_NaN and R_NaReal, which R sets when it starts (arithmetic.c: InitArithmetic) and
# which are zero in a libR that was only loaded; they are set here to R's values when they are still zero. A value that is not
# within 1e-10 (relative) of Distributions' is not used.
const _SELR_NMATH = Ref{Any}(missing)
function _selr_nmath()
    if _SELR_NMATH[] === missing
        _SELR_NMATH[] = try
            rl = MvROrder._find_rlapack()
            h = isempty(rl) ? nothing : Base.Libc.Libdl.dlopen(joinpath(dirname(rl), "libR.dylib"); throw_error=false)
            qn = h === nothing ? nothing : Base.Libc.Libdl.dlsym(h, :Rf_qnorm5; throw_error=false)
            qc = h === nothing ? nothing : Base.Libc.Libdl.dlsym(h, :Rf_qchisq; throw_error=false)
            if qn !== nothing && qc !== nothing
                for (sym, v) in ((:R_PosInf, Inf), (:R_NegInf, -Inf), (:R_NaN, NaN), (:R_NaReal, reinterpret(Float64, 0x7ff00000000007a2)))
                    g = Base.Libc.Libdl.dlsym(h, sym; throw_error=false)
                    g === nothing && error("libR: $sym not found")
                    unsafe_load(Ptr{Float64}(g)) === 0.0 && unsafe_store!(Ptr{Float64}(g), v)
                end
                (qn, qc)
            else
                nothing
            end
        catch
            nothing
        end
    end
    _SELR_NMATH[]
end
# Without libR (no R on this machine) both come from the port's own translation of nmath (module RNmath, rmath_nmath.jl), which
# returns libR's bits on this platform (measured: qnorm on 20 million p, qchisq(p, 1) on 600,000 p; PROVENANCE-rlapack-pure.md).
# upper = false: the lower-tail quantile at p. Outside 0 < p < 1 (where nmath may raise an R warning) the caller's value is kept.
function _selr_qnorm(p::Float64, fallback::Float64)
    (_selr_on() && 0 < p < 1) || return fallback
    nm = _selr_nmath()
    v = nm === nothing ? RNmath._qnorm(p, true, false) : ccall(nm[1], Float64, (Float64, Float64, Float64, Cint, Cint), p, 0.0, 1.0, 1, 0)
    abs(v - fallback) <= 1e-10 * abs(fallback) ? v : fallback
end
function _selr_qchisq(p::Float64, df::Float64, fallback::Float64)
    (_selr_on() && 0 < p < 1 && df > 0) || return fallback
    nm = _selr_nmath()
    v = nm === nothing ? RNmath.qchisq(p, df) : ccall(nm[2], Float64, (Float64, Float64, Cint, Cint), p, df, 1, 0)
    abs(v - fallback) <= 1e-10 * abs(fallback) ? v : fallback
end

# ---------------------------------------------------------------- R's arithmetic helpers

_selr_exp(x::Float64) = SelROrder.lexp(x)
# R's exp() of a vector, and of any value in code that is not byte-compiled (arithmetic.c: Rexp, reached through do_math1): 1 + x for
# |x| <= 2^-26, libm exp otherwise. A byte-compiled exp() of a single number calls libm exp directly, so R itself gives two answers for
# such an x (exp(-1.17e-8) is 0x1.ffffffa20de83p-1 as a vector element and 0x1.ffffffa20de84p-1 as a compiled scalar; R 4.6.0, arm64).
_selr_rexp(x::Float64) = abs(x) <= 0x1p-26 ? 1.0 + x : SelROrder.lexp(x)
_selr_log(x::Float64) = SelROrder.llog(x)

# R's `^` (arithmetic.c: R_pow, as compiled in R 4.6.0): x^2 is x * x; 1 for x == 1 or y == 0; for |x| <= 11, x^4 is ((x * x) * x) * x
# and x^3 is (x * x) * x; otherwise libm pow for finite arguments
function _selr_pow(x::Float64, y::Float64)
    y == 2.0 && return x * x
    (x == 1.0 || y == 0.0) && return 1.0
    if x == 0.0
        y > 0.0 && return 0.0
        y < 0.0 && return Inf
        return y
    end
    if abs(x) <= 11.0
        y == 4.0 && return ((x * x) * x) * x
        y == 3.0 && return (x * x) * x
    end
    (isfinite(x) && isfinite(y)) && return SelROrder.lpow(x, y)
    return x^y
end
_selr_pow(x, y) = _selr_pow(Float64(x), Float64(y))

# R's sum(): sequential (long double is double on arm64)
function _selr_sum(v)
    s = 0.0
    for z in v
        s += z
    end
    return s
end

# R: pnorm(x, 0, 1, lower.tail, log.p = FALSE), nmath pnorm_both() (Cody 1969) as in R 4.6.0 (ldexp form of do_del)
const _SELR_PN_A = (2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249, 0.065682337918207449113)
const _SELR_PN_B = (47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956)
const _SELR_PN_C = (0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979, 597.27027639480026226,
                    2494.5375852903726711, 6848.1904505362823326, 11602.651437647350124, 9842.7148383839780218,
                    1.0765576773720192317e-8)
const _SELR_PN_D = (22.266688044328115691, 235.38790178262499861, 1519.377599407554805, 6485.558298266760755,
                    18615.571640885098091, 34900.952721145977266, 38912.003286093271411, 19685.429676859990727)
const _SELR_PN_P = (0.21589853405795699, 0.1274011611602473639, 0.022235277870649807, 0.001421619193227893466,
                    2.9112874951168792e-5, 0.02307344176494017303)
const _SELR_PN_Q = (1.28426009614491121, 0.468238212480865118, 0.0659881378689285515, 0.00378239633202758244,
                    7.29751555083966205e-5)
const _SELR_M_1_SQRT_2PI = 0.398942280401432677939946059934
const _SELR_M_LN_SQRT_2PI = 0.918938533204672741780329736406

function _selr_pnorm(x::Float64, lower::Bool)
    isnan(x) && return NaN
    isfinite(x) || return (x < 0) == lower ? 0.0 : 1.0
    a = _SELR_PN_A; b = _SELR_PN_B; c = _SELR_PN_C; d = _SELR_PN_D; p = _SELR_PN_P; q = _SELR_PN_Q
    y = abs(x)
    cum = 0.0; ccum = 0.0
    if y <= 0.67448975
        if y > eps(Float64) * 0.5
            xsq = x * x
            xnum = a[5] * xsq; xden = xsq
            for i in 1:3
                xnum = (xnum + a[i]) * xsq
                xden = (xden + b[i]) * xsq
            end
        else
            xnum = 0.0; xden = 0.0
        end
        temp = x * (xnum + a[4]) / (xden + b[4])
        return lower ? 0.5 + temp : 0.5 - temp
    elseif y <= 5.656854249492380195206754896838      # M_SQRT_32
        xnum = c[9] * y; xden = y
        for i in 1:7
            xnum = (xnum + c[i]) * y
            xden = (xden + d[i]) * y
        end
        temp = (xnum + c[8]) / (xden + d[8])
        xsq = trunc(y * 16) / 16                            # ldexp(trunc(ldexp(y, 4)), -4)
        del = (y - xsq) * (y + xsq)
        cum = _selr_exp(-xsq * (xsq * 0.5)) * _selr_exp(-(del * 0.5)) * temp
        ccum = 1.0 - cum
    elseif (lower && -38.4674 < x < 8.2924) || (!lower && -8.2924 < x < 38.4674)          # the bounds of R 4.6.0 (37.5193 before R 4.3)
        xsq = 1.0 / (x * x)
        xnum = p[6] * xsq; xden = xsq
        for i in 1:4
            xnum = (xnum + p[i]) * xsq
            xden = (xden + q[i]) * xsq
        end
        temp = xsq * (xnum + p[5]) / (xden + q[5])
        temp = (_SELR_M_1_SQRT_2PI - temp) / y
        xsq = trunc(x * 16) / 16
        del = (x - xsq) * (x + xsq)
        cum = _selr_exp(-xsq * (xsq * 0.5)) * _selr_exp(-(del * 0.5)) * temp
        ccum = 1.0 - cum
    else
        return (x > 0) == lower ? 1.0 : 0.0
    end
    # swap_tail: for x > 0 the computed value is the upper tail
    if x > 0
        return lower ? ccum : cum
    end
    return lower ? cum : ccum
end

# R: dnorm(x, mu, sigma), nmath dnorm4() with the operations of the compiled library
function _selr_dnorm(x::Float64, mu::Float64, sigma::Float64)
    (isnan(x) || isnan(mu) || isnan(sigma)) && return x + mu + sigma
    sigma < 0 && return NaN
    isfinite(sigma) || return 0.0
    (!isfinite(x) && mu == x) && return NaN
    sigma == 0 && return x == mu ? Inf : 0.0
    z = (x - mu) / sigma
    isfinite(z) || return 0.0
    z = abs(z)
    z >= 2 * sqrt(floatmax(Float64)) && return 0.0
    z < 5 && return _selr_exp(z * (z * -0.5)) * _SELR_M_1_SQRT_2PI / sigma
    z > 38.56804181549334 && return 0.0          # sqrt(-2 * M_LN2 * (DBL_MIN_EXP + 1 - DBL_MANT_DIG)), the constant in libR
    x1 = round(z * 65536, RoundNearest) / 65536   # ldexp(R_forceint(ldexp(x, 16)), -16)
    x2 = z - x1
    e1 = _selr_exp(x1 * (x1 * -0.5))
    e2 = _selr_exp(x2 * fma(x2, -0.5, -x1))
    return (_SELR_M_1_SQRT_2PI / sigma) * (e1 * e2)
end
# R: dnorm(x, mu, sigma, log = TRUE)
function _selr_dnorm_log(x::Float64, mu::Float64, sigma::Float64)
    (isnan(x) || isnan(mu) || isnan(sigma)) && return x + mu + sigma
    sigma < 0 && return NaN
    isfinite(sigma) || return -Inf
    (!isfinite(x) && mu == x) && return NaN
    sigma == 0 && return x == mu ? Inf : -Inf
    z = (x - mu) / sigma
    isfinite(z) || return -Inf
    z = abs(z)
    z >= 2 * sqrt(floatmax(Float64)) && return -Inf
    return -(_selr_log(sigma) + fma(z * 0.5, z, _SELR_M_LN_SQRT_2PI))
end

# R: .selmodel.pval()
function _selr_pval(y::Float64, sdv::Float64, alternative)
    z = y / sdv
    alternative == "two.sided" ? 2 * _selr_pnorm(abs(z), false) : _selr_pnorm(z, alternative == "less")
end

# R: .mapfun(x, lb, ub, fun)
function _selr_mapfun(x, lb, ub, fun)
    if fun === nothing
        return lb == 0 && ub == 1 ? 1 / (1 + _selr_exp(-x)) : lb + (ub - lb) / (1 + _selr_exp(-x))
    end
    v = fun == "exp" ? _selr_rexp(x) : fun == "I" ? x : 1 / (1 + _selr_exp(-x))      # sapply(x, fun): exp() through do_math1, plogis() is nmath
    min(max(v, lb), ub)
end

# the weight functions of selmodel.rma.uni (the same expressions as _wi_factory, with R's exp and `^`). R evaluates an exp() whose
# argument holds the vector of p-values through Rexp (above); an exp() of single numbers only (the terms with steps[1]) is a compiled
# scalar call (libm) inside integrate(), where preci is one number (`scalar_den = true`), and a vector call in the likelihood sum, where
# preci is the vector over the studies (`scalar_den = false`). (R compiles the closure at its second call; before that the scalar calls
# also go through Rexp, which differs only for a non-zero argument of at most 2^-26 in size: not reproduced.)
function _selr_wi_factory(type, scalar_den::Bool)
    E = _selr_rexp; D = scalar_den ? _selr_exp : _selr_rexp; P = _selr_pow
    if type == "beta"
        (x, d, pr, s) -> (c = min(max(s[1], x), s[2]); P(c, d[1] - 1) * P(1 - c, d[2] - 1))
    elseif type == "halfnorm"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : E(-d[1] * pr * (x * x)) / D(-d[1] * pr * (s[1] * s[1]))
    elseif type == "negexp"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : E(-d[1] * pr * x) / D(-d[1] * pr * s[1])
    elseif type == "logistic"
        (x, d, pr, s) -> x <= s[1] ? 1.0 :
            (2 * E(-d[1] * pr * x) / (1 + E(-d[1] * pr * x))) / (2 * D(-d[1] * pr * s[1]) / (1 + D(-d[1] * pr * s[1])))
    elseif type == "power"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : P(1 - x, pr * d[1]) / P(1 - s[1], pr * d[1])
    elseif type == "halfnorm1"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (u = (x - s[1]) / (1 - s[1]); E(-d[1] * pr * (u * u)))
    elseif type == "negexp1"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : E(-d[1] * pr * ((x - s[1]) / (1 - s[1])))
    elseif type == "logistic1"
        (x, d, pr, s) -> (x <= s[1] ? 1.0 : (u = E(-d[1] * pr * ((x - s[1]) / (1 - s[1]))); 2 * u / (1 + u)))
    elseif type == "power1"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : P(1 - ((x - s[1]) / (1 - s[1])), pr * d[1])
    elseif type == "negexppow"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : E(-d[1] * pr * P(x, 1 / d[2])) / D(-d[1] * pr * P(s[1], 1 / d[2]))
    elseif type == "halfnorm2"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (d[1] + E(-d[2] * pr * (x * x)) / D(-d[2] * pr * (s[1] * s[1]))) / (1 + d[1])
    elseif type == "negexp2"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (d[1] + E(-d[2] * pr * x) / D(-d[2] * pr * s[1])) / (1 + d[1])
    elseif type == "logistic2"
        (x, d, pr, s) -> x <= s[1] ? 1.0 :
            (d[1] + (2 * E(-d[2] * pr * x) / (1 + E(-d[2] * pr * x))) / (2 * D(-d[2] * pr * s[1]) / (1 + D(-d[2] * pr * s[1])))) / (1 + d[1])
    elseif type == "power2"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (d[1] + P(1 - x, pr * d[2]) / P(1 - s[1], pr * d[2])) / (1 + d[1])
    else
        nothing
    end
end

# parameters -> (beta, tau2, delta): the head of .selmodel.ll.cont (exp and .mapfun as R evaluates them)
function _selr_unpack(par, c, delta_transf, tau2_transf, tau2_arg, beta_arg, delta_arg)
    p = c.p
    beta = [isnan(beta_arg[j]) ? par[j] : beta_arg[j] for j in 1:p]
    tau2 = Float64(par[p + 1])
    tau2_transf && (tau2 = _selr_exp(tau2))
    isnan(tau2_arg) || (tau2 = tau2_arg)
    tau2 < eps(Float64) * 10 && (tau2 = 0.0)
    tau2 > c.tau2_max && (tau2 = c.tau2_max)
    delta = Float64.(par[p + 2:p + 1 + c.deltas])
    delta_transf && (delta = [_selr_mapfun(delta[j], c.delta_min[j], c.delta_max[j], c.mapfun[j]) for j in eachindex(delta)])
    delta = [isnan(delta_arg[j]) ? delta[j] : delta_arg[j] for j in eachindex(delta)]
    beta, tau2, delta
end

# R: .selmodel.ll.cont in R's operation order
function _selr_ll_cont(par, c, dt, tt, tau2_arg, beta_arg, delta_arg; dofit=false)
    beta, tau2, delta = _selr_unpack(par, c, dt, tt, tau2_arg, beta_arg, delta_arg)
    yi, vi, subset, k = c.yi, c.vi, c.subset, length(c.yi)
    yhat = vec(MvROrder.mm(c.XR, reshape(Float64.(beta), :, 1)))          # c(X %*% beta)
    Ai = fill(NaN, k)
    alt = c.alternative; pmin = c.pval_min; pmax = 1 - pmin; wi = c.wiR; wiv = c.wiRv; steps = c.steps
    for i in 1:k
        subset[i] || continue
        sdv = sqrt(vi[i]); sd = sqrt(vi[i] + tau2); yh = yhat[i]; pr = c.preci[i]
        f = function (y)
            pv = _selr_pval(y, sdv, alt)
            pv < pmin && (pv = pmin)
            pv > pmax && (pv = pmax)
            v = wi(pv, delta, pr, steps) * _selr_dnorm(y, yh, sd)
            isfinite(v) || error("non-finite function value")          # R's integrate() stops
            v
        end
        val, _, ier = _qagi(f; epsabs=c.rel_tol, epsrel=c.rel_tol, limit=c.subdivisions, fused=true)
        ier != 0 && error("Could not integrate over density in study $i.")
        Ai[i] = val
    end
    ll0 = 0.0; ll1 = 0.0
    for i in 1:k
        if subset[i]
            ll1 += _selr_log(wiv(c.pvals[i], delta, c.preci[i], steps)) + _selr_dnorm_log(yi[i], yhat[i], sqrt(vi[i] + tau2)) - _selr_log(Ai[i])
        else
            ll0 += _selr_dnorm_log(yi[i], yhat[i], sqrt(vi[i] + tau2))
        end
    end
    llval = ll0 + ll1
    dofit && return (ll=llval, beta=beta, tau2=tau2, delta=delta)
    -llval
end

# R: .selmodel.ll.trunc in R's operation order (R's pnorm and dnorm, sum() of each part, then the two sums added)
function _selr_ll_trunc(par, c, dt, tt, tau2_arg, beta_arg, delta_arg; dofit=false)
    beta, tau2, delta = _selr_unpack(par, c, dt, tt, tau2_arg, beta_arg, delta_arg)
    yi, vi, subset, k = c.yi, c.vi, c.subset, length(c.yi)
    yhat = vec(MvROrder.mm(c.XR, reshape(Float64.(beta), :, 1)))          # c(X %*% beta)
    st = isnan(c.steps[1]) ? delta[2] : c.steps[1]
    greater = c.alternative == "greater"
    ll0 = 0.0; ll1 = 0.0
    for i in 1:k
        sei = sqrt(vi[i] + tau2)
        if !subset[i]
            ll0 += _selr_dnorm_log(yi[i], yhat[i], sei)
        else
            a = (greater ? (yi[i] > st ? 0.0 : _selr_log(delta[1])) : (yi[i] < st ? 0.0 : _selr_log(delta[1]))) +
                _selr_dnorm_log(yi[i], yhat[i], sei)
            pn = _selr_pnorm((st - yhat[i]) / sei, greater)
            ll1 += a - _selr_log(1 - (1 - delta[1]) * pn)
        end
    end
    llval = ll0 + ll1
    dofit && return (ll=llval, beta=beta, tau2=tau2, delta=delta)
    -llval
end

# ---------------------------------------------------------------- the start fit: rma.uni() in R's order

_selr_ddot(x, y) = MvROrder.ddot(length(x), x, y)
_selr_dnrm2(x) = MvROrder.dnrm2(length(x), x)

# ALIGNMENT: vecLib's ddot and dnrm2 return different last bits depending on the address of the data modulo 16. R's matrices are 16-byte
# aligned (malloc) when they hold more than 128 bytes and sit 8 modulo 16 in R's small-vector pool otherwise (measured in the
# location-scale path); copy a matrix into a buffer with that alignment
function _selr_amat(M::AbstractMatrix{Float64})
    n = length(M)
    off = 8 * n <= 128 ? 8 : 0
    buf = Vector{Float64}(undef, n + 2); s = 1
    while Int(UInt(pointer(buf, s)) % 16) != off; s += 1; end
    v = view(buf, s:(s + n - 1)); copyto!(v, vec(M))
    return reshape(v, size(M))
end

# LINPACK dqrdc2 (R's qr(), tol = 1e-7), BLAS calls through vecLib, daxpy as fused multiply-add
function _selr_dqrdc2!(x::AbstractMatrix{Float64}; tol::Float64=1e-7)
    n, p = size(x)
    qraux = zeros(p); work1 = zeros(p); work2 = zeros(p); jpvt = collect(1:p)
    for j in 1:p
        qraux[j] = _selr_dnrm2(view(x, :, j)); work1[j] = qraux[j]; work2[j] = qraux[j] == 0 ? 1.0 : qraux[j]
    end
    k = p + 1
    for l in 1:min(n, p)
        while !(l >= k || qraux[l] >= work2[l] * tol)
            for i in 1:n
                t = x[i, l]
                for j in (l + 1):p
                    x[i, j - 1] = x[i, j]
                end
                x[i, p] = t
            end
            i = jpvt[l]; t = qraux[l]; tt = work1[l]; ttt = work2[l]
            for j in (l + 1):p
                jpvt[j - 1] = jpvt[j]; qraux[j - 1] = qraux[j]; work1[j - 1] = work1[j]; work2[j - 1] = work2[j]
            end
            jpvt[p] = i; qraux[p] = t; work1[p] = tt; work2[p] = ttt
            k -= 1
        end
        l == n && break
        nrmxl = _selr_dnrm2(view(x, l:n, l))
        nrmxl == 0 && continue
        x[l, l] != 0 && (nrmxl = copysign(nrmxl, x[l, l]))
        sc = 1.0 / nrmxl
        for i in l:n
            x[i, l] *= sc
        end
        x[l, l] = 1.0 + x[l, l]
        for j in (l + 1):p
            t = -_selr_ddot(view(x, l:n, l), view(x, l:n, j)) / x[l, l]
            for i in l:n
                x[i, j] = fma(t, x[i, l], x[i, j])
            end
            if qraux[j] != 0
                tt = max(1.0 - (abs(x[l, j]) / qraux[j])^2, 0.0)
                if abs(tt) < 1e-6
                    qraux[j] = _selr_dnrm2(view(x, (l + 1):n, j)); work1[j] = qraux[j]
                else
                    qraux[j] *= sqrt(tt)
                end
            end
        end
        qraux[l] = x[l, l]; x[l, l] = -nrmxl
    end
    return qraux, jpvt, min(k - 1, n)
end

# qr.coef() for the LINPACK QR (dqrcf: dqrsl job 100 per column of B)
function _selr_qrcoef(x::AbstractMatrix{Float64}, qraux, jpvt, rank::Int, B::Matrix{Float64})
    n, p = size(x); ny = size(B, 2); k = rank
    Yq = _selr_amat(B)
    out = fill(NaN, p, ny)
    ju = min(k, n - 1)
    for c in 1:ny
        qty = view(Yq, :, c)
        b = zeros(k)
        if ju == 0
            b[1] = qty[1] / x[1, 1]
        else
            for j in 1:ju
                qraux[j] == 0 && continue
                temp = x[j, j]; x[j, j] = qraux[j]
                t = -_selr_ddot(view(x, j:n, j), view(qty, j:n)) / x[j, j]
                for i in j:n
                    qty[i] = fma(t, x[i, j], qty[i])
                end
                x[j, j] = temp
            end
            b[1:k] = qty[1:k]
            for j in k:-1:1
                x[j, j] == 0 && throw(ErrorException("exact singularity in 'qr.coef'"))
                b[j] /= x[j, j]
                if j != 1
                    t = -b[j]
                    for i in 1:(j - 1)
                        b[i] = fma(t, x[i, j], b[i])
                    end
                end
            end
        end
        for j in 1:k
            out[jpvt[j], c] = b[j]
        end
    end
    return out
end

# R: .invcalc(X, W, k) = tcrossprod(qr.solve(sqrt(W) %*% X, diag(k))), W = diag(wi)
function _selr_invcalc(X::AbstractMatrix{Float64}, wi::AbstractVector{Float64})
    k, p = size(X)
    sW = zeros(k, k)
    for i in 1:k
        sW[i, i] = sqrt(wi[i])
    end
    sWX = MvROrder.mm(sW, Matrix{Float64}(X))
    all(isfinite, sWX) || throw(ErrorException("NA/NaN/Inf in foreign function call (arg 1)"))
    q = _selr_amat(sWX)
    qraux, jpvt, rank = _selr_dqrdc2!(q)
    rank == min(k, p) || throw(ErrorException("singular matrix 'a' in solve"))
    res = _selr_qrcoef(q, qraux, jpvt, rank, Matrix{Float64}(I, k, k))
    return MvROrder.tcrossprod(res)
end

_selr_diag(v) = (k = length(v); M = zeros(k, k); for i in 1:k; M[i, i] = v[i]; end; M)
_selr_col(v) = reshape(Float64.(v), :, 1)

# R: beta <- stXWX %*% crossprod(X, W) %*% Y for the weights wi (evaluated from the left)
function _selr_beta(X::Matrix{Float64}, wi::Vector{Float64}, y::Vector{Float64})
    stXWX = _selr_invcalc(X, wi)
    return vec(MvROrder.mm(MvROrder.mm(stXWX, MvROrder.crossprod(X, _selr_diag(wi))), _selr_col(y)))
end

"""
    _selr_start_fit(yi, vi, X, method; threshold=1e-5, maxiter=100) -> (beta, tau2) or nothing

beta and tau^2 of R's `rma.uni(yi, vi, mods = X, intercept = FALSE, method = method)` for `method` "ML" (Fisher scoring
from the HE start with stepadj 1, tau2.min 0 and ll0check) or "FE" / "EE" / "CE"
(tau^2 = 0), in R's order of operations. `nothing` when the scoring does not converge or a step cannot be evaluated (the
caller then keeps the portable fit).
"""
function _selr_start_fit(yi::Vector{Float64}, vi::Vector{Float64}, X::Matrix{Float64}, method::AbstractString;
                         threshold=1e-5, maxiter=100)
    k, p = size(X)
    try
        method in ("FE", "EE", "CE") && return (_selr_beta(X, 1 ./ vi, yi), 0.0)
        method == "ML" || return nothing
        k > p || return nothing
        ymci = yi .- (_selr_sum(yi) / k)                         # scale(yi, center = TRUE, scale = FALSE): colMeans
        Ymc = _selr_col(ymci)
        # HE start
        stXX = _selr_invcalc(X, ones(k))
        P = Matrix{Float64}(I, k, k) .- MvROrder.mm(X, MvROrder.tcrossprod(stXX, X))
        RSS = MvROrder.mm(MvROrder.crossprod(Ymc, P), Ymc)[1, 1]
        PV = MvROrder.mm(P, _selr_diag(vi))
        trPV = _selr_sum(PV[i, i] for i in 1:k)
        tau2 = (RSS - trPV) / (k - p)
        tau2 = max(0.0, tau2, 0.0)
        change = threshold + 1; iter = 0
        while change > threshold
            iter += 1
            old2 = tau2
            wi = 1 ./ (vi .+ tau2)
            (any(<(0), tau2 .+ vi) || any(isinf, wi)) && return nothing
            W = _selr_diag(wi)
            stXWX = _selr_invcalc(X, wi)
            P = W .- MvROrder.mm(MvROrder.mm(MvROrder.mm(W, X), stXWX), MvROrder.crossprod(X, W))
            PP = MvROrder.mm(P, P)
            adj = (MvROrder.mm(MvROrder.crossprod(Ymc, PP), Ymc)[1, 1] - _selr_sum(wi)) / _selr_sum(w * w for w in wi)
            adj = adj * 1.0
            isnan(adj) && (adj = 0.0)
            while tau2 + adj < 0.0
                adj = adj / 2
            end
            tau2 = tau2 + adj
            change = abs(old2 - tau2)
            iter > maxiter && return nothing
        end
        if all(>(0), vi)                                         # ll0check
            w0 = 1 ./ vi
            b0 = _selr_beta(X, w0, ymci)
            r0 = ymci .- vec(MvROrder.mm(X, _selr_col(b0)))
            RSS0 = _selr_sum(w0[i] * (r0[i] * r0[i]) for i in 1:k)
            ll0 = -1 / 2 * k * _selr_log(2 * pi) - 1 / 2 * _selr_sum(_selr_log(v) for v in vi) - 1 / 2 * RSS0
            w1 = 1 ./ (vi .+ tau2)
            b1 = _selr_beta(X, w1, ymci)
            r1 = ymci .- vec(MvROrder.mm(X, _selr_col(b1)))
            RSS1 = _selr_sum(w1[i] * (r1[i] * r1[i]) for i in 1:k)
            ll = -1 / 2 * k * _selr_log(2 * pi) - 1 / 2 * _selr_sum(_selr_log(v + tau2) for v in vi) - 1 / 2 * RSS1
            (ll0 - ll > eps(Float64)^0.25 && tau2 > threshold) && (tau2 = 0.0)
        end
        tau2 = max(0.0, tau2)
        return (_selr_beta(X, 1 ./ (vi .+ tau2), yi), tau2)
    catch
        return nothing
    end
end

# chol2inv(chol(A)) with R's libRlapack; nothing on failure
function _selr_chol2inv(A::AbstractMatrix{Float64})
    try
        return MvROrder.chol2inv(MvROrder.chol(Matrix{Float64}(A)))
    catch
        return nothing
    end
end
