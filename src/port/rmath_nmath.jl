# SPDX-License-Identifier: GPL-2.0-only
#
# R's qgamma() / qchisq() and what they call, translated from R's nmath (R 4.6.0): qgamma.c (AS 91 starting value qchisq_appr, the
# seven-term Taylor steps, the final Newton steps in log scale), pgamma.c (Morten Welinder's pgamma_raw with pgamma_smallx, pd_upper_series,
# pd_lower_cf, pd_lower_series, ppois_asymp, dpnorm, lgamma1p, log1pmx, logcf), dgamma.c, dpois.c (dpois_raw with ebd0), stirlerr.c, bd0.c
# (ebd0 and its table), gamma.c, lgamma.c, lgammacor.c, chebyshev.c, qnorm.c (AS 241 with Maechler's asymptotic tail formulas), pnorm.c and
# dnorm.c.  Copyright R Core Team (nmath, GPL >= 2); Wichura (AS 241); Best and Roberts (AS 91); Welinder (pgamma, ebd0).  No R code is called.
#
# Why: rma.ls scale CIs by refit take their first interior point from the objective qchisq(1 - level, 1), and the refit is chaotic in the last
# bits of that number.  R's qgamma stops at its own tolerances (EPS2 = 5e-7 for the Taylor phase, then 1 to 7 Newton steps), so R's value
# differs from the exact quantile by 1 to 3 bits; this file reproduces R's value for any p, df and tail (a table of seven levels did before).
#
# Order of arithmetic: exp, log, log1p, expm1, pow and lgamma are the system libm's (as R calls them; Julia's own can differ in the last
# bit).  On macOS arm64 R is compiled by clang with floating-point contraction on, so a C expression of the form a*b + c is a fused
# multiply-add there; `_fma_on` is true on that platform only (Apple, aarch64) and the same expressions are fused here, following clang's
# rule (an addition or subtraction whose left operand is a product fuses that product; otherwise a product on the right is fused).  On any
# other platform the products and sums are rounded separately, as gcc without FMA does.  Bit equality with R is therefore a claim for macOS
# arm64 (tested against live R in test/port/runtests_rmath_qgamma.jl); elsewhere the result is R's algorithm in plain double arithmetic.
#
# Not translated (never reached with a positive shape): the reflection formulae of gammafn and lgammafn for x < 0.

module RNmath

# "libm" alone is not loadable on glibc Linux (libm.so there is a linker script, "invalid ELF header"), so name the
# runtime library itself, as r_rng.jl, transf.jl and nlminb_drmnf.jl do.  macOS is unchanged.
const _LIBM = Sys.isapple() ? "libSystem.B.dylib" : Sys.islinux() ? "libm.so.6" : Sys.iswindows() ? "ucrtbase" : "libm"
const _fma_on = Sys.isapple() && Sys.ARCH === :aarch64

_exp(x::Float64) = ccall((:exp, _LIBM), Float64, (Float64,), x)
_log(x::Float64) = ccall((:log, _LIBM), Float64, (Float64,), x)
_log1p(x::Float64) = ccall((:log1p, _LIBM), Float64, (Float64,), x)
_expm1(x::Float64) = ccall((:expm1, _LIBM), Float64, (Float64,), x)
_pow(x::Float64, y::Float64) = ccall((:pow, _LIBM), Float64, (Float64, Float64), x, y)
_lgamma(x::Float64) = ccall((:lgamma, _LIBM), Float64, (Float64,), x)

# a*b + c as clang emits it for one C expression
@inline _fm(a::Float64, b::Float64, c::Float64) = _fma_on ? fma(a, b, c) : a * b + c

const DBL_EPSILON = 2.220446049250313e-16
const DBL_MIN = 2.2250738585072014e-308
const DBL_MAX = floatmax(Float64)
const M_LN2 = 0.693147180559945309417232121458
const M_LN_SQRT_2PI = 0.918938533204672741780329736406
const M_LN_2PI = 1.837877066409345483560659472811
const M_2PI = 6.283185307179586476925286766559
const M_1_SQRT_2PI = 0.398942280401432677939946059934
const M_SQRT_32 = 5.656854249492380195206754896838
const M_SQRT2 = 1.414213562373095048801688724210

# ---------------------------------------------------------------- dpq.h
_dt_0(lt, lg) = lt ? (lg ? -Inf : 0.0) : (lg ? 0.0 : 1.0)
_dt_1(lt, lg) = lt ? (lg ? 0.0 : 1.0) : (lg ? -Inf : 0.0)
_d__0(lg) = lg ? -Inf : 0.0
_d__1(lg) = lg ? 0.0 : 1.0
_log1_exp(x::Float64) = x > -M_LN2 ? _log(-_expm1(x)) : _log1p(-_exp(x))
_d_lval(p, lt) = lt ? p : (0.5 - p + 0.5)
_dt_qiv(p, lt, lg) = lg ? (lt ? _exp(p) : -_expm1(p)) : _d_lval(p, lt)
_dt_civ(p, lt, lg) = lg ? (lt ? -_expm1(p) : _exp(p)) : (lt ? (0.5 - p + 0.5) : p)
_d_log(p, lg) = lg ? p : _log(p)
_d_lexp(x, lg) = lg ? _log1_exp(x) : _log1p(-x)
_d_clog(p, lg) = lg ? _log1p(-p) : (0.5 - p + 0.5)
_dt_log(p, lt, lg) = lt ? _d_log(p, lg) : _d_lexp(p, lg)
_dt_clog(p, lt, lg) = lt ? _d_lexp(p, lg) : _d_log(p, lg)

# ---------------------------------------------------------------- chebyshev.c, gamma.c, lgammacor.c, lgamma.c, stirlerr.c
function _chebyshev_eval(x::Float64, a, n::Int)
    (n < 1 || n > 1000) && return NaN
    (x < -1.1 || x > 1.1) && return NaN
    twox = x * 2
    b2 = 0.0; b1 = 0.0; b0 = 0.0
    for i in 1:n
        b2 = b1
        b1 = b0
        b0 = _fm(twox, b1, -b2) + a[n - i + 1]
    end
    return (b0 - b2) * 0.5
end

const _ALGMCS = (+.1666389480451863247205729650822e+0, -.1384948176067563840732986059135e-4, +.9810825646924729426157171547487e-8,
                 -.1809129475572494194263306266719e-10, +.6221098041892605227126015543416e-13)   # nalgm = 5 of the 15 stored

function _lgammacor(x::Float64)
    x < 10 && return NaN
    if x < 94906265.62425156
        tmp = 10 / x
        return _chebyshev_eval(_fm(tmp * tmp, 2.0, -1.0), _ALGMCS, 5) / x
    end
    return 1 / (x * 12)
end

const _GAMCS = (
    +.8571195590989331421920062399942e-2, +.4415381324841006757191315771652e-2, +.5685043681599363378632664588789e-1,
    -.4219835396418560501012500186624e-2, +.1326808181212460220584006796352e-2, -.1893024529798880432523947023886e-3,
    +.3606925327441245256578082217225e-4, -.6056761904460864218485548290365e-5, +.1055829546302283344731823509093e-5,
    -.1811967365542384048291855891166e-6, +.3117724964715322277790254593169e-7, -.5354219639019687140874081024347e-8,
    +.9193275519859588946887786825940e-9, -.1577941280288339761767423273953e-9, +.2707980622934954543266540433089e-10,
    -.4646818653825730144081661058933e-11, +.7973350192007419656460767175359e-12, -.1368078209830916025799499172309e-12,
    +.2347319486563800657233471771688e-13, -.4027432614949066932766570534699e-14, +.6910051747372100912138336975257e-15,
    -.1185584500221992907052387126192e-15)   # ngam = 22 of the 42 stored

function _gammafn(x::Float64)
    isnan(x) && return x
    (x == 0 || (x < 0 && x == round(x))) && return NaN
    x < 0 && throw(ArgumentError("RNmath.gammafn: x < 0 is not translated (never reached with a positive shape)"))
    y = abs(x)
    if y <= 10
        n = trunc(Int, x)
        y = x - n                     # n = floor(x): y in [0, 1)
        n -= 1
        value = _chebyshev_eval(_fm(y, 2.0, -1.0), _GAMCS, 22) + .9375
        n == 0 && return value
        if n < 0
            y < 2.2474362225598545e-308 && return Inf
            n = -n
            for i in 0:(n - 1)
                value /= (x + i)
            end
            return value
        else
            for i in 1:n
                value *= (y + i)
            end
            return value
        end
    else
        x > 171.61447887182298 && return Inf
        if y <= 50 && y == trunc(Int, y)
            value = 1.0
            for i in 2:(trunc(Int, y) - 1)   # for (i = 2; i < y; i++)
                value *= i
            end
        else
            # C: ((2*y == (int)2*y) ? stirlerr(y) : lgammacor(y)), and (int)2*y is 2*y, so the test is always true
            value = _exp(_fm(y - 0.5, _log(y), -y) + M_LN_SQRT_2PI + _stirlerr(y))
        end
        return value
    end
end

function _lgammafn(x::Float64)
    isnan(x) && return x
    (x <= 0 && x == trunc(x)) && return Inf
    x < 0 && throw(ArgumentError("RNmath.lgammafn: x < 0 is not translated (never reached with a positive shape)"))
    y = abs(x)
    y < 1e-306 && return -_log(y)
    y <= 10 && return _log(abs(_gammafn(x)))
    y > 2.5327372760800758e+305 && return Inf
    if x > 1e17
        return x * (_log(x) - 1.0)
    elseif x > 4934720.0
        return _fm(x - 0.5, _log(x), M_LN_SQRT_2PI) - x
    end
    return _fm(x - 0.5, _log(x), M_LN_SQRT_2PI) - x + _lgammacor(x)
end

const _S = (0.083333333333333333333, 0.00277777777777777777778, 0.00079365079365079365079365, 0.000595238095238095238095238,
            0.0008417508417508417508417508, 0.0019175269175269175269175262, 0.0064102564102564102564102561, 0.029550653594771241830065352,
            0.17964437236883057316493850, 1.3924322169059011164274315, 13.402864044168391994478957, 156.84828462600201730636509,
            2193.1033333333333333333333, 36108.771253724989357173269, 691472.26885131306710839498, 15238221.539407416192283370,
            382900751.39141414141414141)   # S0 .. S16
const _SFERR_HALVES = (
    0.0, 0.1534264097200273452913848, 0.0810614667953272582196702, 0.0548141210519176538961390,
    0.0413406959554092940938221, 0.03316287351993628748511048, 0.02767792568499833914878929,
    0.02374616365629749597132920, 0.02079067210376509311152277, 0.01848845053267318523077934,
    0.01664469118982119216319487, 0.01513497322191737887351255, 0.01387612882307074799874573,
    0.01281046524292022692424986, 0.01189670994589177009505572, 0.01110455975820691732662991,
    0.010411265261972096497478567, 0.009799416126158803298389475, 0.009255462182712732917728637,
    0.008768700134139385462952823, 0.008330563433362871256469318, 0.007934114564314020547248100,
    0.007573675487951840794972024, 0.007244554301320383179543912, 0.006942840107209529865664152,
    0.006665247032707682442354394, 0.006408994188004207068439631, 0.006171712263039457647532867,
    0.005951370112758847735624416, 0.005746216513010115682023589, 0.005554733551962801371038690)

# (S0 - (S1 - (... (S[k-1] - S[k] / nn) / nn ...) / nn) / nn) / n   (S 0-based as in R; k = index of the last term)
function _stirl_series(n::Float64, nn::Float64, k::Int)
    v = _S[k + 1]
    for j in (k - 1):-1:0
        v = _S[j + 1] - v / nn
    end
    return v / n
end

function _stirlerr(n::Float64)
    if n <= 23.5
        nn = n + n
        (n <= 15.0 && nn == trunc(Int, nn)) && return _SFERR_HALVES[trunc(Int, nn) + 1]
        if n <= 5.25
            if n >= 1.0
                l_n = _log(n)
                return _fm(n, 1 - l_n, _lgamma(n)) + ldexp(l_n - M_LN_2PI, -1)
            else
                return _fm(-(n + 0.5), _log(n), _lgamma1p(n)) + n - M_LN_SQRT_2PI
            end
        end
        nn = n * n
        n > 12.8 && return _stirl_series(n, nn, 6)
        n > 12.3 && return _stirl_series(n, nn, 7)
        n > 8.9 && return _stirl_series(n, nn, 8)
        n > 7.3 && return _stirl_series(n, nn, 10)
        n > 6.6 && return _stirl_series(n, nn, 12)
        n > 6.1 && return _stirl_series(n, nn, 14)
        return _stirl_series(n, nn, 16)
    end
    nn = n * n
    n > 15.7e6 && return _S[1] / n
    n > 6180 && return _stirl_series(n, nn, 1)
    n > 205 && return _stirl_series(n, nn, 2)
    n > 86 && return _stirl_series(n, nn, 3)
    n > 27 && return _stirl_series(n, nn, 4)
    return _stirl_series(n, nn, 5)
end

# ---------------------------------------------------------------- pgamma.c: logcf, log1pmx, lgamma1p
const _SCALEFACTOR = 1.157920892373162e+77     # (2^32)^8

function _logcf(x::Float64, i::Float64, d::Float64, eps_::Float64)
    c1 = 2 * d
    c2 = i + d
    c4 = c2 + d
    a1 = c2
    b1 = i * _fm(-i, x, c2)
    b2 = d * d * x
    a2 = _fm(c4, c2, -b2)
    b2 = _fm(c4, b1, -(i * b2))
    while abs(_fm(a2, b1, -(a1 * b2))) > abs(eps_ * b1 * b2)
        c3 = c2 * c2 * x
        c2 += d
        c4 += d
        a1 = _fm(c4, a2, -(c3 * a1))
        b1 = _fm(c4, b2, -(c3 * b1))
        c3 = c1 * c1 * x
        c1 += d
        c4 += d
        a2 = _fm(c4, a1, -(c3 * a2))
        b2 = _fm(c4, b1, -(c3 * b2))
        if abs(b2) > _SCALEFACTOR
            a1 /= _SCALEFACTOR; b1 /= _SCALEFACTOR; a2 /= _SCALEFACTOR; b2 /= _SCALEFACTOR
        elseif abs(b2) < 1 / _SCALEFACTOR
            a1 *= _SCALEFACTOR; b1 *= _SCALEFACTOR; a2 *= _SCALEFACTOR; b2 *= _SCALEFACTOR
        end
    end
    return a2 / b2
end

function _log1pmx(x::Float64)
    (x > 1 || x < -0.79149064) && return _log1p(x) - x
    r = x / (2 + x)
    y = r * r
    if abs(x) < 1e-2
        two = 2.0
        return r * _fm(_fm(_fm(_fm(two / 9, y, two / 7), y, two / 5), y, two / 3), y, -x)
    end
    return r * _fm(2 * y, _logcf(y, 3.0, 2.0, 1e-14), -x)
end

const _LGAMMA1P_COEFFS = (
    0.3224670334241132182362075833230126e-0, 0.6735230105319809513324605383715000e-1, 0.2058080842778454787900092413529198e-1,
    0.7385551028673985266273097291406834e-2, 0.2890510330741523285752988298486755e-2, 0.1192753911703260977113935692828109e-2,
    0.5096695247430424223356548135815582e-3, 0.2231547584535793797614188036013401e-3, 0.9945751278180853371459589003190170e-4,
    0.4492623673813314170020750240635786e-4, 0.2050721277567069155316650397830591e-4, 0.9439488275268395903987425104415055e-5,
    0.4374866789907487804181793223952411e-5, 0.2039215753801366236781900709670839e-5, 0.9551412130407419832857179772951265e-6,
    0.4492469198764566043294290331193655e-6, 0.2120718480555466586923135901077628e-6, 0.1004322482396809960872083050053344e-6,
    0.4769810169363980565760193417246730e-7, 0.2271109460894316491031998116062124e-7, 0.1083865921489695409107491757968159e-7,
    0.5183475041970046655121248647057669e-8, 0.2483674543802478317185008663991718e-8, 0.1192140140586091207442548202774640e-8,
    0.5731367241678862013330194857961011e-9, 0.2759522885124233145178149692816341e-9, 0.1330476437424448948149715720858008e-9,
    0.6422964563838100022082448087644648e-10, 0.3104424774732227276239215783404066e-10, 0.1502138408075414217093301048780668e-10,
    0.7275974480239079662504549924814047e-11, 0.3527742476575915083615072228655483e-11, 0.1711991790559617908601084114443031e-11,
    0.8315385841420284819798357793954418e-12, 0.4042200525289440065536008957032895e-12, 0.1966475631096616490411045679010286e-12,
    0.9573630387838555763782200936508615e-13, 0.4664076026428374224576492565974577e-13, 0.2273736960065972320633279596737272e-13,
    0.1109139947083452201658320007192334e-13)

function _lgamma1p(a::Float64)
    abs(a) >= 0.5 && return _lgammafn(a + 1)
    eulers_const = 0.5772156649015328606065120900824024
    N = 40
    c = 0.2273736845824652515226821577978691e-12
    lgam = c * _logcf(-a / 2, Float64(N + 2), 1.0, 1e-14)
    for i in (N - 1):-1:0
        lgam = _fm(-a, lgam, _LGAMMA1P_COEFFS[i + 1])
    end
    return _fm(_fm(a, lgam, -eulers_const), a, -_log1pmx(a))
end

# ---------------------------------------------------------------- bd0.c (ebd0), dpois.c (dpois_raw)
include("glmm_lme4_exact_tables.jl")    # _L4X_BD0_SCALE: bd0_scale[128 + 1][4], generated from R's source

function _ebd0(x::Float64, M::Float64)
    Sb = 10; S = Float64(1 << Sb); N = 128
    yl = 0.0; yh = 0.0
    x == M && return (yh, yl)
    x == 0 && return (M, yl)
    M == 0 && return (Inf, yl)
    M / x == Inf && return (M, yl)
    r, e = frexp(M / x)
    M_LN2 * Float64(-e) > 1.0 + DBL_MAX / x && return (Inf, yl)
    i = trunc(Int, floor(_fm(r - 0.5, Float64(2 * N), 0.5)))
    f = floor(S / (0.5 + i / (2.0 * N)) + 0.5)
    fg = ldexp(f, -(e + Sb))
    fg == Inf && return (fg, yl)
    add1(d, yh, yl) = (d1 = floor(d + 0.5); d2 = d - d1; (yh + d1, yl + d2))
    yh, yl = add1(-x * _log1pmx(_fm(M, fg, -x) / x), yh, yl)
    fg == 1 && return (yh, yl)
    for j in 1:4
        yh, yl = add1(x * _L4X_BD0_SCALE[i + 1][j], yh, yl)
        yh, yl = add1(-x * _L4X_BD0_SCALE[1][j] * e, yh, yl)
        isfinite(yh) || return (Inf, 0.0)
    end
    yh, yl = add1(M, yh, yl)
    yh, yl = add1(-M * fg, yh, yl)
    return (yh, yl)
end

const _X_LRG = 2.86111748575702815380240589208115399625e+307
const _M_SQRT_2PI = 2.50662827463100050241576528481104525301

function _dpois_raw(x::Float64, lambda::Float64, give_log::Bool)
    lambda == 0 && return x == 0 ? _d__1(give_log) : _d__0(give_log)
    isfinite(lambda) || return _d__0(give_log)
    x < 0 && return _d__0(give_log)
    x <= lambda * DBL_MIN && return give_log ? -lambda : _exp(-lambda)
    if lambda < x * DBL_MIN
        isfinite(x) || return _d__0(give_log)
        v = _fm(x, _log(lambda), -lambda) - _lgammafn(x + 1)
        return give_log ? v : _exp(v)
    end
    yh, yl = _ebd0(x, lambda)
    yl += _stirlerr(x)
    lrg = x >= _X_LRG
    r = lrg ? _M_SQRT_2PI * sqrt(x) : M_2PI * x
    return give_log ? -yl - yh - (lrg ? _log(r) : 0.5 * _log(r)) :
                      _exp(-yl) * _exp(-yh) / (lrg ? r : sqrt(r))
end

# ---------------------------------------------------------------- bd0.c (bd0), dbinom.c (dbinom_raw), lbeta.c, dbeta.c, dnbeta.c, dnf.c
# The density of the noncentral F distribution as R's df(x, df1, df2, ncp) computes it (22 December 2026; used by
# escalc(measure = "R2F" / "ZR2F"), whose sampling variance integrates this density over 10^5 points).

function _bd0(x::Float64, np::Float64)
    (!isfinite(x) || !isfinite(np) || np == 0.0) && return NaN
    if abs(x - np) < 0.1 * (x + np)
        d = x - np
        v = d / (x + np)
        if d != 0.0 && v == 0.0
            x_ = ldexp(x, -2); n_ = ldexp(np, -2)
            v = (x_ - n_) / (x_ + n_)
        end
        s = ldexp(d, -1) * v
        abs(ldexp(s, 1)) < DBL_MIN && return ldexp(s, 1)
        ej = x * v
        v *= v
        for j in 1:999
            ej *= v
            s_ = s
            s += ej / ((j << 1) + 1)
            s == s_ && return ldexp(s, 1)
        end
    end
    lg = isfinite(x / np) ? _log(x / np) : (_log(x) - _log(np))
    return x > np ? _fm(x, lg - 1.0, np) : _fm(x, lg, np) - x
end

# dbinom_raw(x, n, p, q, give_log = TRUE)
function _dbinom_raw_log(x::Float64, n::Float64, p::Float64, q::Float64)
    p == 0 && return x == 0 ? 0.0 : -Inf
    q == 0 && return x == n ? 0.0 : -Inf
    if x == 0
        n == 0 && return 0.0
        return p > q ? n * _log(q) : n * _log1p(-p)
    end
    x == n && return p > q ? n * _log1p(-q) : n * _log(p)
    (x < 0 || x > n) && return -Inf
    if !isfinite(n)
        isfinite(x) && return -Inf
        n = DBL_MAX
    end
    lc = _stirlerr(n) - _stirlerr(x) - _stirlerr(n - x) - _bd0(x, n * p) - _bd0(n - x, n * q)
    lf = M_LN_2PI + _log(x) + _log1p(-x / n)
    return _fm(-0.5, lf, lc)
end

function _lbeta(a::Float64, b::Float64)
    (isnan(a) || isnan(b)) && return a + b
    p = min(a, b); q = max(a, b)
    p < 0 && return NaN
    p == 0 && return Inf
    isfinite(q) || return -Inf
    if p >= 10
        corr = _lgammacor(p) + _lgammacor(q) - _lgammacor(p + q)
        t = _fm(_log(q), -0.5, M_LN_SQRT_2PI) + corr
        t = _fm(p - 0.5, _log(p / (p + q)), t)
        return _fm(q, _log1p(-p / (p + q)), t)
    elseif q >= 10
        corr = _lgammacor(q) - _lgammacor(p + q)
        t = _lgammafn(p) + corr + p
        t = _fm(-p, _log(p + q), t)
        return _fm(q - 0.5, _log1p(-p / (p + q)), t)
    else
        p < 1e-306 && return _lgamma(p) + (_lgamma(q) - _lgamma(p + q))
        return _log(_gammafn(p) * (_gammafn(q) / _gammafn(p + q)))
    end
end

# dbeta(x, a, b, log = TRUE)
function _dbeta_log(x::Float64, a::Float64, b::Float64)
    (isnan(x) || isnan(a) || isnan(b)) && return x + a + b
    (a < 0 || b < 0) && return NaN
    (x < 0 || x > 1) && return -Inf
    if a == 0 || b == 0 || !isfinite(a) || !isfinite(b)
        (a == 0 && b == 0) && return (x == 0 || x == 1) ? Inf : -Inf
        (a == 0 || a / b == 0) && return x == 0 ? Inf : -Inf
        (b == 0 || b / a == 0) && return x == 1 ? Inf : -Inf
        return x == 0.5 ? Inf : -Inf
    end
    if x == 0
        a > 1 && return -Inf
        a < 1 && return Inf
        return _log(b)
    end
    if x == 1
        b > 1 && return -Inf
        b < 1 && return Inf
        return _log(a)
    end
    if a <= 2 || b <= 2
        return _fm(a - 1, _log(x), (b - 1) * _log1p(-x)) - _lbeta(a, b)
    end
    return _log(a + b - 1) + _dbinom_raw_log(a - 1, a + b - 2, x, 1 - x)
end

# dnbeta(x, a, b, ncp, give_log = FALSE)
function _dnbeta(x::Float64, a::Float64, b::Float64, ncp::Float64)
    (isnan(x) || isnan(a) || isnan(b) || isnan(ncp)) && return x + a + b + ncp
    (ncp < 0 || a <= 0 || b <= 0) && return NaN
    (!isfinite(a) || !isfinite(b) || !isfinite(ncp)) && return NaN
    (x < 0 || x > 1) && return 0.0
    ncp == 0 && return _exp(_dbeta_log(x, a, b))
    ncp2 = 0.5 * ncp
    dx2 = ncp2 * x
    d = (dx2 - a - 1) / 2
    D = _fm(d, d, dx2 * (a + b)) - a
    kMax = 0
    if D > 0
        D = ceil(d + sqrt(D))
        kMax = D > 0 ? trunc(Int, D) : 0
    end
    term = _dbeta_log(x, a + kMax, b)
    p_k = _dpois_raw(Float64(kMax), ncp2, true)
    (x == 0.0 || !isfinite(term) || !isfinite(p_k)) && return _exp(p_k + term)
    p_k += term
    sm = term = 1.0
    k = Float64(kMax)
    while k > 0 && term > sm * 1e-15
        k -= 1
        q = (k + 1) * (k + a) / (k + a + b) / dx2
        term *= q
        sm += term
    end
    term = 1.0
    k = Float64(kMax)
    while true
        q = dx2 * (k + a + b) / (k + a) / (k + 1)
        k += 1
        term *= q
        sm += term
        term > sm * 1e-15 || break
    end
    return _exp(p_k + _log(sm))
end

# dnf(x, df1, df2, ncp, give_log = FALSE) for finite df1 <= 1e14 and finite df2 (the cases escalc() reaches)
function _dnf(x::Float64, df1::Float64, df2::Float64, ncp::Float64)
    (isnan(x) || isnan(df1) || isnan(df2) || isnan(ncp)) && return x + df2 + df1 + ncp
    (df1 <= 0.0 || df2 <= 0.0 || ncp < 0) && return NaN
    x < 0.0 && return 0.0
    (isfinite(ncp) && isfinite(df1) && isfinite(df2) && df1 <= 1e14) ||
        throw(ArgumentError("RNmath.dnf: infinite ncp or df, or df1 > 1e14, is not translated"))
    y = (df1 / df2) * x
    z = _dnbeta(y / (1 + y), df1 / 2.0, df2 / 2.0, ncp)
    return z * (df1 / df2) / (1 + y) / (1 + y)
end

# ---------------------------------------------------------------- dnorm.c, pnorm.c, qnorm.c
function _dnorm(x::Float64, give_log::Bool)    # dnorm4(x, 0, 1, give_log)
    isnan(x) && return x
    isfinite(x) || return _d__0(give_log)
    x = abs(x)
    x >= 2 * sqrt(DBL_MAX) && return _d__0(give_log)
    give_log && return -(_fm(0.5 * x, x, M_LN_SQRT_2PI) + 0.0)    # + log(sigma), sigma = 1
    x < 5 && return M_1_SQRT_2PI * _exp(-0.5 * x * x) / 1.0
    x > sqrt(-2 * M_LN2 * (-1021 + 1 - 53)) && return 0.0
    x1 = ldexp(round(ldexp(x, 16), RoundNearest), -16)       # R_forceint = nearbyint (round half even)
    x2 = x - x1
    return M_1_SQRT_2PI / 1.0 * (_exp(-0.5 * x1 * x1) * _exp(_fm(-0.5, x2, -x1) * x2))
end

const _PN_A = (2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249, 0.065682337918207449113)
const _PN_B = (47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956)
const _PN_C = (0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979, 597.27027639480026226, 2494.5375852903726711,
               6848.1904505362823326, 11602.651437647350124, 9842.7148383839780218, 1.0765576773720192317e-8)
const _PN_D = (22.266688044328115691, 235.38790178262499861, 1519.377599407554805, 6485.558298266760755, 18615.571640885098091,
               34900.952721145977266, 38912.003286093271411, 19685.429676859990727)
const _PN_P = (0.21589853405795699, 0.1274011611602473639, 0.022235277870649807, 0.001421619193227893466, 2.9112874951168792e-5,
               0.02307344176494017303)
const _PN_Q = (1.28426009614491121, 0.468238212480865118, 0.0659881378689285515, 0.00378239633202758244, 7.29751555083966205e-5)

# pnorm_both(x, &cum, &ccum, i_tail, log_p); returns (cum, ccum)
function _pnorm_both(x::Float64, i_tail::Int, log_p::Bool)
    isnan(x) && return (x, x)
    cum = 0.0; ccum = 0.0
    eps_ = DBL_EPSILON * 0.5
    lower = i_tail != 1
    upper = i_tail != 0
    y = abs(x)
    d2(v) = ldexp(v, -1)
    if y <= 0.67448975
        if y > eps_
            xsq = x * x
            xnum = _PN_A[5] * xsq
            xden = xsq
            for i in 1:3
                xnum = (xnum + _PN_A[i]) * xsq
                xden = (xden + _PN_B[i]) * xsq
            end
        else
            xnum = 0.0; xden = 0.0
        end
        temp = x * (xnum + _PN_A[4]) / (xden + _PN_B[4])
        lower && (cum = 0.5 + temp)
        upper && (ccum = 0.5 - temp)
        if log_p
            lower && (cum = _log(cum))
            upper && (ccum = _log(ccum))
        end
    elseif y <= M_SQRT_32
        xnum = _PN_C[9] * y
        xden = y
        for i in 1:7
            xnum = (xnum + _PN_C[i]) * y
            xden = (xden + _PN_D[i]) * y
        end
        temp = (xnum + _PN_C[8]) / (xden + _PN_D[8])
        cum, ccum = _pn_do_del(y, x, temp, lower, upper, log_p, cum, ccum)
        if x > 0.0
            t = cum; lower && (cum = ccum); ccum = t
        end
    elseif (log_p && y < 1e170) || (lower && -38.4674 < x && x < 8.2924) || (upper && -8.2924 < x && x < 38.4674)
        xsq = 1.0 / (x * x)
        xnum = _PN_P[6] * xsq
        xden = xsq
        for i in 1:4
            xnum = (xnum + _PN_P[i]) * xsq
            xden = (xden + _PN_Q[i]) * xsq
        end
        temp = xsq * (xnum + _PN_P[5]) / (xden + _PN_Q[5])
        temp = (M_1_SQRT_2PI - temp) / y
        cum, ccum = _pn_do_del(x, x, temp, lower, upper, log_p, cum, ccum)
        if x > 0.0
            t = cum; lower && (cum = ccum); ccum = t
        end
    else
        if x > 0
            cum = _d__1(log_p); ccum = _d__0(log_p)
        else
            cum = _d__0(log_p); ccum = _d__1(log_p)
        end
    end
    return (cum, ccum)
end

# the do_del(X) macro of pnorm.c (X is y in the middle branch and x in the tail branch; x is the argument itself)
function _pn_do_del(X::Float64, x::Float64, temp::Float64, lower::Bool, upper::Bool, log_p::Bool, cum::Float64, ccum::Float64)
    xsq = ldexp(trunc(ldexp(X, 4)), -4)
    del = (X - xsq) * (X + xsq)
    if log_p
        cum = _fm(-xsq, ldexp(xsq, -1), -ldexp(del, -1)) + _log(temp)
        if (lower && x > 0.0) || (upper && x <= 0.0)
            ccum = _log1p(-_exp(-xsq * ldexp(xsq, -1)) * _exp(-ldexp(del, -1)) * temp)
        end
    else
        cum = _exp(-xsq * ldexp(xsq, -1)) * _exp(-ldexp(del, -1)) * temp
        ccum = 1.0 - cum
    end
    return (cum, ccum)
end

function _pnorm(x::Float64, lower_tail::Bool, log_p::Bool)     # pnorm5(x, 0, 1, lower_tail, log_p)
    isnan(x) && return x
    (!isfinite(x) && 0.0 == x) && return NaN
    !isfinite(x) && return (x < 0.0) ? _dt_0(lower_tail, log_p) : _dt_1(lower_tail, log_p)
    cum, ccum = _pnorm_both(x, lower_tail ? 0 : 1, log_p)
    return lower_tail ? cum : ccum
end

function _qnorm(p::Float64, lower_tail::Bool, log_p::Bool)    # qnorm5(p, 0, 1, lower_tail, log_p)
    isnan(p) && return p
    if log_p
        p > 0 && return NaN
        p == 0 && return lower_tail ? Inf : -Inf
        p == -Inf && return lower_tail ? -Inf : Inf
    else
        (p < 0 || p > 1) && return NaN
        p == 0 && return lower_tail ? -Inf : Inf
        p == 1 && return lower_tail ? Inf : -Inf
    end
    p_ = _dt_qiv(p, lower_tail, log_p)
    q = p_ - 0.5
    if abs(q) <= .425
        r = _fm(-q, q, .180625)
        num = _fm(r, 2509.0809287301226727, 33430.575583588128105)
        num = _fm(num, r, 67265.770927008700853)
        num = _fm(num, r, 45921.953931549871457)
        num = _fm(num, r, 13731.693765509461125)
        num = _fm(num, r, 1971.5909503065514427)
        num = _fm(num, r, 133.14166789178437745)
        num = _fm(num, r, 3.387132872796366608)
        den = _fm(r, 5226.495278852854561, 28729.085735721942674)
        den = _fm(den, r, 39307.89580009271061)
        den = _fm(den, r, 21213.794301586595867)
        den = _fm(den, r, 5394.1960214247511077)
        den = _fm(den, r, 687.1870074920579083)
        den = _fm(den, r, 42.313330701600911252)
        den = _fm(den, r, 1.0)
        val = q * num / den
        return 0.0 + 1.0 * val
    end
    if log_p && ((lower_tail && q <= 0) || (!lower_tail && q > 0))
        lp = p
    else
        lp = _log((q > 0) ? _dt_civ(p, lower_tail, log_p) : p_)
    end
    r = sqrt(-lp)
    if r <= 5.0
        r += -1.6
        num = _fm(r, 7.7454501427834140764e-4, .0227238449892691845833)
        num = _fm(num, r, .24178072517745061177)
        num = _fm(num, r, 1.27045825245236838258)
        num = _fm(num, r, 3.64784832476320460504)
        num = _fm(num, r, 5.7694972214606914055)
        num = _fm(num, r, 4.6303378461565452959)
        num = _fm(num, r, 1.42343711074968357734)
        den = _fm(r, 1.05075007164441684324e-9, 5.475938084995344946e-4)
        den = _fm(den, r, .0151986665636164571966)
        den = _fm(den, r, .14810397642748007459)
        den = _fm(den, r, .68976733498510000455)
        den = _fm(den, r, 1.6763848301838038494)
        den = _fm(den, r, 2.05319162663775882187)
        den = _fm(den, r, 1.0)
        val = num / den
    elseif r <= 27
        r += -5.0
        num = _fm(r, 2.01033439929228813265e-7, 2.71155556874348757815e-5)
        num = _fm(num, r, .0012426609473880784386)
        num = _fm(num, r, .026532189526576123093)
        num = _fm(num, r, .29656057182850489123)
        num = _fm(num, r, 1.7848265399172913358)
        num = _fm(num, r, 5.4637849111641143699)
        num = _fm(num, r, 6.6579046435011037772)
        den = _fm(r, 2.04426310338993978564e-15, 1.4215117583164458887e-7)
        den = _fm(den, r, 1.8463183175100546818e-5)
        den = _fm(den, r, 7.868691311456132591e-4)
        den = _fm(den, r, .0148753612908506148525)
        den = _fm(den, r, .13692988092273580531)
        den = _fm(den, r, .59983220655588793769)
        den = _fm(den, r, 1.0)
        val = num / den
    else
        if r >= 6.4e8
            val = r * M_SQRT2
        else
            s2 = -ldexp(lp, 1)
            x2 = s2 - _log(M_2PI * s2)
            if r < 36000.0
                x2 = s2 - _log(M_2PI * x2) - 2.0 / (2.0 + x2)
                if r < 840.0
                    x2 = _fm(2.0, _log1p(-(1 - 1 / (4 + x2)) / (2.0 + x2)), s2 - _log(M_2PI * x2))
                    if r < 109.0
                        x2 = _fm(2.0, _log1p(-(1 - (1 - 5 / (6 + x2)) / (4.0 + x2)) / (2.0 + x2)), s2 - _log(M_2PI * x2))
                        if r < 55.0
                            x2 = _fm(2.0, _log1p(-(1 - (1 - (5 - 9 / (8.0 + x2)) / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2)),
                                     s2 - _log(M_2PI * x2))
                        end
                    end
                end
            end
            val = sqrt(x2)
        end
    end
    q < 0.0 && (val = -val)
    return 0.0 + 1.0 * val
end

# ---------------------------------------------------------------- pgamma.c
const _M_CUTOFF = M_LN2 * 1024 / DBL_EPSILON

function _dpois_wrap(x_plus_1::Float64, lambda::Float64, give_log::Bool)
    isfinite(lambda) || return _d__0(give_log)
    x_plus_1 > 1 && return _dpois_raw(x_plus_1 - 1, lambda, give_log)
    if lambda > abs(x_plus_1 - 1) * _M_CUTOFF
        v = -lambda - _lgammafn(x_plus_1)
        return give_log ? v : _exp(v)
    end
    d = _dpois_raw(x_plus_1, lambda, give_log)
    return give_log ? d + _log(x_plus_1 / lambda) : d * (x_plus_1 / lambda)
end

function _pgamma_smallx(x::Float64, alph::Float64, lower_tail::Bool, log_p::Bool)
    sum = 0.0; c = alph; n = 0.0; term = 0.0
    while true
        n += 1
        c *= -x / n
        term = c / (alph + n)
        sum += term
        abs(term) > DBL_EPSILON * abs(sum) || break
    end
    if lower_tail
        f1 = log_p ? _log1p(sum) : 1 + sum
        if alph > 1
            f2 = _dpois_raw(alph, x, log_p)
            f2 = log_p ? f2 + x : f2 * _exp(x)
        elseif log_p
            f2 = _fm(alph, _log(x), -_lgamma1p(alph))
        else
            f2 = _pow(x, alph) / _exp(_lgamma1p(alph))
        end
        return log_p ? f1 + f2 : f1 * f2
    else
        lf2 = _fm(alph, _log(x), -_lgamma1p(alph))
        if log_p
            return _log1_exp(_log1p(sum) + lf2)
        else
            f1m1 = sum
            f2m1 = _expm1(lf2)
            return -_fm(f1m1, f2m1, f1m1 + f2m1)
        end
    end
end

function _pd_upper_series(x::Float64, y::Float64, log_p::Bool)
    term = x / y
    sum = term
    while true
        y += 1
        term *= x / y
        sum += term
        term > sum * DBL_EPSILON || break
    end
    return log_p ? _log(sum) : sum
end

function _pd_lower_cf(y::Float64, d::Float64)
    f = 0.0
    y == 0 && return 0.0
    f0 = y / d
    abs(y - 1) < abs(d) * DBL_EPSILON && return f0
    f0 > 1.0 && (f0 = 1.0)
    c2 = y
    c4 = d
    a1 = 0.0; b1 = 1.0
    a2 = y; b2 = d
    while b2 > _SCALEFACTOR
        a1 /= _SCALEFACTOR; b1 /= _SCALEFACTOR; a2 /= _SCALEFACTOR; b2 /= _SCALEFACTOR
    end
    i = 0.0; of = -1.0
    while i < 200000
        i += 1; c2 -= 1; c3 = i * c2; c4 += 2
        a1 = _fm(c4, a2, c3 * a1)
        b1 = _fm(c4, b2, c3 * b1)
        i += 1; c2 -= 1; c3 = i * c2; c4 += 2
        a2 = _fm(c4, a1, c3 * a2)
        b2 = _fm(c4, b1, c3 * b2)
        if b2 > _SCALEFACTOR
            a1 /= _SCALEFACTOR; b1 /= _SCALEFACTOR; a2 /= _SCALEFACTOR; b2 /= _SCALEFACTOR
        end
        if b2 != 0
            f = a2 / b2
            abs(f - of) <= DBL_EPSILON * max(f0, abs(f)) && return f
            of = f
        end
    end
    return f
end

function _pd_lower_series(lambda::Float64, y::Float64)
    term = 1.0; sum = 0.0
    while y >= 1 && term > sum * DBL_EPSILON
        term *= y / lambda
        sum += term
        y -= 1
    end
    if y != floor(y)
        f = _pd_lower_cf(y, lambda + 1 - y)
        sum = _fm(term, f, sum)
    end
    return sum
end

function _dpnorm(x::Float64, lower_tail::Bool, lp::Float64)
    if x < 0
        x = -x
        lower_tail = !lower_tail
    end
    if x > 10 && !lower_tail
        term = 1 / x
        sum = term
        x2 = x * x
        i = 1.0
        while true
            term *= -i / x2
            sum += term
            i += 2
            abs(term) > DBL_EPSILON * sum || break
        end
        return 1 / sum
    else
        d = _dnorm(x, false)
        return d / _exp(lp)
    end
end

const _COEFS_A = (-1e99, 2 / 3.0, -4 / 135.0, 8 / 2835.0, 16 / 8505.0, -8992 / 12629925.0, -334144 / 492567075.0, 698752 / 1477701225.0)
const _COEFS_B = (-1e99, 1 / 12.0, 1 / 288.0, -139 / 51840.0, -571 / 2488320.0, 163879 / 209018880.0, 5246819 / 75246796800.0,
                  -534703531 / 902961561600.0)

function _ppois_asymp(x::Float64, lambda::Float64, lower_tail::Bool, log_p::Bool)
    dfm = lambda - x
    pt_ = -_log1pmx(dfm / x)
    s2pt = sqrt(2 * x * pt_)
    dfm < 0 && (s2pt = -s2pt)
    res12 = 0.0
    res1_ig = res1_term = sqrt(x)
    res2_ig = res2_term = s2pt
    for i in 1:7
        res12 = _fm(res1_ig, _COEFS_A[i + 1], res12)
        res12 = _fm(res2_ig, _COEFS_B[i + 1], res12)
        res1_term *= pt_ / i
        res2_term *= 2 * pt_ / (2 * i + 1)
        res1_ig = res1_ig / x + res1_term
        res2_ig = res2_ig / x + res2_term
    end
    elfb = x
    elfb_term = 1.0
    for i in 1:7
        elfb = _fm(elfb_term, _COEFS_B[i + 1], elfb)
        elfb_term /= x
    end
    !lower_tail && (elfb = -elfb)
    f = res12 / elfb
    np = _pnorm(s2pt, !lower_tail, log_p)
    if log_p
        n_d_over_p = _dpnorm(s2pt, !lower_tail, np)
        return np + _log1p(f * n_d_over_p)
    else
        nd = _dnorm(s2pt, log_p)
        return _fm(f, nd, np)
    end
end

function _pgamma_raw(x::Float64, alph::Float64, lower_tail::Bool, log_p::Bool)
    x <= 0.0 && return _dt_0(lower_tail, log_p)
    x >= Inf && return _dt_1(lower_tail, log_p)
    if x < 1
        res = _pgamma_smallx(x, alph, lower_tail, log_p)
    elseif x <= alph - 1 && x < 0.8 * (alph + 50)
        sum = _pd_upper_series(x, alph, log_p)
        d = _dpois_wrap(alph, x, log_p)
        if !lower_tail
            res = log_p ? _log1_exp(d + sum) : _fm(-d, sum, 1.0)
        else
            res = log_p ? sum + d : sum * d
        end
    elseif alph - 1 < x && alph < 0.8 * (x + 50)
        d = _dpois_wrap(alph, x, log_p)
        if alph < 1
            if x * DBL_EPSILON > 1 - alph
                sum = _d__1(log_p)
            else
                f = _pd_lower_cf(alph, x - (alph - 1)) * x / alph
                sum = log_p ? _log(f) : f
            end
        else
            sum = _pd_lower_series(x, alph - 1)
            sum = log_p ? _log1p(sum) : 1 + sum
        end
        if !lower_tail
            res = log_p ? sum + d : sum * d
        else
            res = log_p ? _log1_exp(d + sum) : _fm(-d, sum, 1.0)
        end
    else
        res = _ppois_asymp(alph - 1, x, !lower_tail, log_p)
    end
    if !log_p && res < DBL_MIN / DBL_EPSILON
        return _exp(_pgamma_raw(x, alph, lower_tail, true))
    end
    return res
end

function pgamma(x::Float64, alph::Float64, scale::Float64, lower_tail::Bool, log_p::Bool)
    (isnan(x) || isnan(alph) || isnan(scale)) && return x + alph + scale
    (alph < 0.0 || scale <= 0.0) && return NaN
    x /= scale
    isnan(x) && return x
    alph == 0.0 && return x <= 0 ? _dt_0(lower_tail, log_p) : _dt_1(lower_tail, log_p)
    return _pgamma_raw(x, alph, lower_tail, log_p)
end

# ---------------------------------------------------------------- dgamma.c
function dgamma(x::Float64, shape::Float64, scale::Float64, give_log::Bool)
    (isnan(x) || isnan(shape) || isnan(scale)) && return x + shape + scale
    (shape < 0 || scale <= 0) && return NaN
    x < 0 && return _d__0(give_log)
    shape == 0 && return x == 0 ? Inf : _d__0(give_log)
    if x == 0
        shape < 1 && return Inf
        shape > 1 && return _d__0(give_log)
        return give_log ? -_log(scale) : 1 / scale
    end
    if shape < 1
        pr = _dpois_raw(shape, x / scale, give_log)
        return give_log ? pr + (isfinite(shape / x) ? _log(shape / x) : _log(shape) - _log(x)) : pr * shape / x
    end
    pr = _dpois_raw(shape - 1, x / scale, give_log)
    return give_log ? pr - _log(scale) : pr / scale
end

# ---------------------------------------------------------------- qgamma.c
function _qchisq_appr(p::Float64, nu::Float64, g::Float64, lower_tail::Bool, log_p::Bool, tol::Float64)
    (isnan(p) || isnan(nu)) && return p + nu
    if (log_p && p > 0) || (!log_p && (p < 0 || p > 1))
        return NaN
    end
    nu <= 0 && return NaN
    alpha = 0.5 * nu
    c = alpha - 1
    p1 = _dt_log(p, lower_tail, log_p)
    if nu < (-1.24) * p1
        lgam1pa = (alpha < 0.5) ? _lgamma1p(alpha) : (_log(alpha) + g)
        ch = _exp((lgam1pa + p1) / alpha + M_LN2)
    elseif nu > 0.32
        x = _qnorm(p, lower_tail, log_p)
        p1 = 2.0 / (9 * nu)
        ch = nu * _pow(_fm(x, sqrt(p1), 1.0) - p1, 3.0)
        if ch > _fm(2.2, nu, 6.0)
            ch = -2 * (_fm(-c, _log(0.5 * ch), _dt_clog(p, lower_tail, log_p)) + g)
        end
    else
        ch = 0.4
        a = _fm(c, M_LN2, _dt_clog(p, lower_tail, log_p) + g)
        while true
            q = ch
            p1 = 1.0 / _fm(ch, 4.67 + ch, 1.0)
            p2 = ch * _fm(ch, 6.66 + ch, 6.73)
            t = _fm(_fm(2.0, ch, 4.67), p1, -0.5) - _fm(ch, _fm(3.0, ch, 13.32), 6.73) / p2
            ch -= (_fm(-(_exp(_fm(0.5, ch, a)) * p2), p1, 1.0)) / t
            abs(q - ch) > tol * abs(ch) || break
        end
    end
    return ch
end

function qgamma(p::Float64, alpha::Float64, scale::Float64, lower_tail::Bool, log_p::Bool)
    EPS1 = 1e-2; EPS2 = 5e-7; EPS_N = 1e-15; MAXIT = 1000
    pMIN = 1e-100; pMAX = (1 - 1e-14)
    i420 = 1.0 / 420.0; i2520 = 1.0 / 2520.0; i5040 = 1.0 / 5040
    max_it_Newton = 1
    (isnan(p) || isnan(alpha) || isnan(scale)) && return p + alpha + scale
    if log_p
        p > 0 && return NaN
        p == 0 && return lower_tail ? Inf : 0.0
        p == -Inf && return lower_tail ? 0.0 : Inf
    else
        (p < 0 || p > 1) && return NaN
        p == 0 && return lower_tail ? 0.0 : Inf
        p == 1 && return lower_tail ? Inf : 0.0
    end
    (alpha < 0 || scale <= 0) && return NaN
    alpha == 0 && return 0.0
    alpha < 1e-10 && (max_it_Newton = 7)
    p_ = _dt_qiv(p, lower_tail, log_p)
    g = _lgammafn(alpha)
    ch = _qchisq_appr(p, 2 * alpha, g, lower_tail, log_p, EPS1)
    do_phase2 = true
    if !isfinite(ch)
        max_it_Newton = 0; do_phase2 = false
    elseif ch < EPS2
        max_it_Newton = 20; do_phase2 = false
    elseif p_ > pMAX || p_ < pMIN
        max_it_Newton = 20; do_phase2 = false
    end
    if do_phase2
        c = alpha - 1
        s6 = _fm(c, _fm(127.0, c, 346.0), 120.0) * i5040
        ch0 = ch
        for i in 1:MAXIT
            q = ch
            p1 = 0.5 * ch
            p2 = p_ - _pgamma_raw(p1, alpha, true, false)
            if !isfinite(p2) || ch <= 0
                ch = ch0; max_it_Newton = 27; break
            end
            t = p2 * _exp(_fm(-c, _log(ch), _fm(alpha, M_LN2, g) + p1))
            b = t / ch
            a = _fm(0.5, t, -(b * c))
            s1 = _fm(a, _fm(a, _fm(a, _fm(a, _fm(60.0, a, 70.0), 84.0), 105.0), 140.0), 210.0) * i420
            s2 = _fm(a, _fm(a, _fm(a, _fm(1278.0, a, 1141.0), 966.0), 735.0), 420.0) * i2520
            s3 = _fm(a, _fm(a, _fm(932.0, a, 707.0), 462.0), 210.0) * i2520
            s4 = _fm(c, _fm(a, _fm(1740.0, a, 889.0), 294.0), _fm(a, _fm(1182.0, a, 672.0), 252.0)) * i5040
            s5 = _fm(c, _fm(606.0, a, 1175.0), _fm(2264.0, a, 84.0)) * i2520
            inner = _fm(-b, s6, s5)
            inner = _fm(-b, inner, s4)
            inner = _fm(-b, inner, s3)
            inner = _fm(-b, inner, s2)
            inner = _fm(-b, inner, s1)
            ch = _fm(t, _fm(-(b * c), inner, _fm(0.5 * t, s1, 1.0)), ch)
            abs(q - ch) < EPS2 * ch && break
            if abs(q - ch) > 0.1 * ch
                ch = ch < q ? 0.9 * q : 1.1 * q
            end
        end
    end
    # END: final Newton steps, always in log scale
    x = 0.5 * scale * ch
    if max_it_Newton != 0
        if !log_p
            p = _log(p)
            log_p = true
        end
        if x == 0
            _1_p = 1.0 + 1e-7
            _1_m = 1.0 - 1e-7
            x = DBL_MIN
            p_ = pgamma(x, alpha, scale, lower_tail, log_p)
            if (lower_tail && p_ > p * _1_p) || (!lower_tail && p_ < p * _1_m)
                return 0.0
            end
        else
            p_ = pgamma(x, alpha, scale, lower_tail, log_p)
        end
        p_ == -Inf && return 0.0
        for i in 1:max_it_Newton
            p1 = p_ - p
            abs(p1) < abs(EPS_N * p) && break
            g = dgamma(x, alpha, scale, log_p)
            g == _d__0(log_p) && break
            t = log_p ? p1 * _exp(p_ - g) : p1 / g
            t = lower_tail ? x - t : x + t
            p_ = pgamma(t, alpha, scale, lower_tail, log_p)
            if abs(p_ - p) > abs(p1) || (i > 1 && abs(p_ - p) == abs(p1))
                break
            end
            x = t
        end
    end
    return x
end

# R: qchisq(p, df, lower.tail, log.p) = qgamma(p, 0.5 * df, 2.0, lower_tail, log_p); central chi-squared only
function qchisq(p::Real, df::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(p) || isnan(df)) && return Float64(p) + Float64(df)
    df < 0 && return NaN
    return qgamma(Float64(p), 0.5 * Float64(df), 2.0, lower_tail, log_p)
end

end # module RNmath
