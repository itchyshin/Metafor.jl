# SPDX-License-Identifier: GPL-2.0-only
# Translated from metafor R/transf.r (Wolfgang Viechtbauer), R 5.3-4, pinned commit 0031b3e.
# All 58 transf.* functions ('.' becomes '_'). See PROVENANCE-helpers.md.
#
# Conventions:
#  * NA is `missing`, NaN is NaN (the distinction is kept); out-of-domain inputs give NaN as in R.
#  * Scalar input gives scalar output, an array gives a `Vector{Union{Missing,Float64}}`.
#  * Extra arguments of R (`ni`, `ti`, `n1i`, `n2i`, `pi`, `pc`, `targs`) are keywords.
#  * `targs` is `nothing` (R NULL / missing), a list (`Dict{String,Any}` or `NamedTuple`),
#    a scalar, an unnamed vector, or a `NamedVec` (R named atomic vector).
#  * `.int` back-transformations use a translation of R's integrate() (QUADPACK dqagse, `_qags` below;
#    dqagie from quadpack_qagi.jl for infinite ranges); `.mode` use `_optimize` (Brent_fmin,
#    tetrachoric.jl) and `_uniroot` (zeroin2, optim_s2.jl). All of these live in the same module.

# libm versions of the elementary functions: R calls the C library, and Julia's own exp/log/sin/cos/tanh/atanh
# differ from it in the last bit for a few percent of arguments, which matters for optimize()/uniroot() paths.
# The functions are taken from the platform's C math library by name (a bare symbol would find the copy of openlibm that
# Julia loads on Linux, which is not what R calls there). Where that library cannot be opened, Julia's own functions are used.
# Effect of calling by name, checked against the older bare-symbol form: bit-identical on arm64 macOS; on x86-64 Linux with
# Julia 1.13 the last bit differs from the older form for some arguments (identical with Julia 1.12). Equality with R on
# Linux was not checked. The rounded tanh label of `forest()` does not depend on this change (see `_plot_libm`, forest_trace.jl).
const _CLIBM = Sys.isapple() ? "libSystem.B.dylib" : Sys.iswindows() ? "ucrtbase" : "libm.so.6"
const _CLIBM_STATE = Ref{Int}(-1)       # -1 not looked up yet, 0 not available, 1 available
function _clibm_ok()
    s = _CLIBM_STATE[]
    s >= 0 && return s == 1
    ok = Base.Libc.Libdl.dlopen(_CLIBM; throw_error=false) !== nothing
    _CLIBM_STATE[] = ok ? 1 : 0
    ok
end
_cexp(x::Real) = _clibm_ok() ? ccall((:exp, _CLIBM), Float64, (Float64,), Float64(x)) : exp(Float64(x))
_clog(x::Real) = _clibm_ok() ? ccall((:log, _CLIBM), Float64, (Float64,), Float64(x)) : (x < 0 ? NaN : log(Float64(x)))
_ctanh(x::Real) = _clibm_ok() ? ccall((:tanh, _CLIBM), Float64, (Float64,), Float64(x)) : tanh(Float64(x))
_catanh(x::Real) = _clibm_ok() ? ccall((:atanh, _CLIBM), Float64, (Float64,), Float64(x)) : (abs(x) > 1 ? NaN : atanh(Float64(x)))
_csin(x::Real) = _clibm_ok() ? ccall((:sin, _CLIBM), Float64, (Float64,), Float64(x)) : sin(Float64(x))
_ccos(x::Real) = _clibm_ok() ? ccall((:cos, _CLIBM), Float64, (Float64,), Float64(x)) : cos(Float64(x))
_casin(x::Real) = _clibm_ok() ? ccall((:asin, _CLIBM), Float64, (Float64,), Float64(x)) : (abs(x) > 1 ? NaN : asin(Float64(x)))
_cexp(x::AbstractArray) = _cexp.(x)
for f in (:_cexp, :_clog, :_ctanh, :_catanh, :_csin, :_ccos, :_casin)
    @eval $f(::Missing) = missing
end

"""
    NamedVec(names, values)

An R named atomic vector (used for the `targs` argument of the `.int` / `.mode` functions).
"""
struct NamedVec{T}
    names::Vector{String}
    values::Vector{T}
end
# values of another vector type are stored as a Vector: in Julia 1.10 `vec` of a Matrix{Union{Missing,Float64}} gives
# a Base.ReshapedArray, not a Vector (from 1.11 on it gives a Vector). `Vector(values)` is a Vector, for which the
# struct's own constructor is the more specific method, so this one cannot call itself.
NamedVec(names::Vector{String}, values::AbstractVector) = NamedVec(names, Vector(values))

# ------------------------------------------------------------------------------------------------
# R-like scalar numerics (NaN instead of DomainError; `missing` propagates)

_tn(x) = x isa Missing ? missing : float(x)
_tsqrt(x) = ismissing(x) ? missing : (x < 0 ? (@warn("NaNs produced"); NaN) : sqrt(x))
_tlog(x) = ismissing(x) ? missing : (x < 0 ? NaN : _clog(x))
_tasin(x) = ismissing(x) ? missing : ((x < -1 || x > 1) ? NaN : _casin(x))
_tpow(b, e) = (ismissing(b) || ismissing(e)) ? missing : (b < 0 && e != round(e) ? NaN : b^e)
_tqlogis(p) = ismissing(p) ? missing : ((isnan(p) || p < 0 || p > 1) ? NaN : _clog(p / (1 - p)))
_tplogis(x) = ismissing(x) ? missing : (isnan(x) ? NaN : inv(1 + _cexp(-x)))
_tqnorm(p) = ismissing(p) ? missing : ((isnan(p) || p < 0 || p > 1) ? NaN : quantile(Normal(), p))
function _tpnorm(x)
    ismissing(x) && return missing
    isnan(x) && return NaN
    x == Inf && return 1.0
    x == -Inf && return 0.0
    return cdf(Normal(), x)
end
# dnorm(x, mean, sd) as in R's dnorm4 (non-log)
function _tdnorm(x, mu=0.0, sd=1.0)
    (ismissing(x) || ismissing(mu) || ismissing(sd)) && return missing
    (isnan(x) || isnan(mu) || isnan(sd)) && return NaN
    sd < 0 && return NaN
    isfinite(sd) || return 0.0
    (!isfinite(x) && mu == x) && return NaN
    sd <= 0 && return x == mu ? Inf : 0.0
    z = (x - mu) / sd
    isfinite(z) || return 0.0
    ax = abs(z)
    ax >= 2 * sqrt(floatmax(Float64)) && return 0.0
    ax < 5 && return 0.398942280401432677939946059934 * _cexp(-0.5 * ax * ax) / sd
    ax > sqrt(-2 * _clog(2.0) * (-1021 + 1 - 53)) && return 0.0
    x1 = ldexp(round(ldexp(ax, 16)), -16)
    x2 = ax - x1
    return 0.398942280401432677939946059934 / sd * (_cexp(-0.5 * x1 * x1) * _cexp(fma(-0.5, x2, -x1) * x2))
end

# `ifelse(is.nan(zi), NA_real_, zi)`
_nan2na(z) = (!ismissing(z) && isnan(z)) ? missing : z

_asvec(x) = x isa AbstractArray ? x : [x]
_rlength(x) = x === nothing ? 0 : (x isa Union{Real,Missing,AbstractString} ? 1 : x isa NamedVec ? length(x.values) : length(x))
_islist(x) = x isa AbstractDict || x isa NamedTuple
_scal(x) = x isa AbstractArray ? (length(x) == 1 ? x[1] : x) : x

# `$` on a list: exact match, else a unique partial match
function _dollar(lst, name::AbstractString)
    lst === nothing && return nothing
    ks = String[String(k) for k in keys(lst)]
    getv(k) = lst isa NamedTuple ? lst[Symbol(k)] : lst[k]
    i = findfirst(==(name), ks)
    i !== nothing && return getv(ks[i])
    cand = [k for k in ks if startswith(k, name)]
    return length(cand) == 1 ? getv(cand[1]) : nothing
end

# recycle to length n (R arithmetic recycling for the cases that arise here)
_rcy(x, n) = x isa AbstractArray ? (length(x) == n ? x : [x[mod1(i, length(x))] for i in 1:n]) : fill(x, n)

# ------------------------------------------------------------------------------------------------
# integrate(): QUADPACK dqagse (21-point Gauss-Kronrod), as in R's integrate() for finite ranges

const _QK21_XGK = (0.995657163025808080735527280689003, 0.973906528517171720077964012084452,
                   0.930157491355708226001207180059508, 0.865063366688984510732096688423493,
                   0.780817726586416897063717578345042, 0.679409568299024406234327365114874,
                   0.562757134668604683339000099272694, 0.433395394129247190799265943165784,
                   0.294392862701460198131126603103866, 0.148874338981631210884826001129720, 0.0)
const _QK21_WGK = (0.011694638867371874278064396062192, 0.032558162307964727478818972459390,
                   0.054755896574351996031381300244580, 0.075039674810919952767043140916190,
                   0.093125454583697605535065465083366, 0.109387158802297641899210590325805,
                   0.123491976262065851077958109831074, 0.134709217311473325928054001771707,
                   0.142775938577060080797094273138717, 0.147739104901338491374841515972068,
                   0.149445554002916905664936468389821)
const _QK21_WG = (0.066671344308688137593568809893332, 0.149451349150580593145776339657697,
                  0.219086362515982043995534934228163, 0.269266719309996355091226921569469,
                  0.295524224714752870173892994651338)

# R's integrand wrapper: all values must be finite
function _fchk(f, x)
    v = f(x)
    (ismissing(v) || !isfinite(v)) && error("non-finite function value")
    return v
end

function _dqk21(f, a, b)
    epmach = eps(Float64); uflow = floatmin(Float64)
    centr = (a + b) / 2; hlgth = (b - a) / 2; dhlgth = abs(hlgth)
    resg = 0.0
    fc = _fchk(f, centr)
    resk = _QK21_WGK[11] * fc
    resabs = abs(resk)
    fv1 = zeros(10); fv2 = zeros(10)
    for j in 1:5
        jtw = 2j
        absc = hlgth * _QK21_XGK[jtw]
        v1 = _fchk(f, centr - absc); v2 = _fchk(f, centr + absc)
        fv1[jtw] = v1; fv2[jtw] = v2
        fsum = v1 + v2
        resg += _QK21_WG[j] * fsum
        resk += _QK21_WGK[jtw] * fsum
        resabs += _QK21_WGK[jtw] * (abs(v1) + abs(v2))
    end
    for j in 1:5
        jtwm1 = 2j - 1
        absc = hlgth * _QK21_XGK[jtwm1]
        v1 = _fchk(f, centr - absc); v2 = _fchk(f, centr + absc)
        fv1[jtwm1] = v1; fv2[jtwm1] = v2
        fsum = v1 + v2
        resk += _QK21_WGK[jtwm1] * fsum
        resabs += _QK21_WGK[jtwm1] * (abs(v1) + abs(v2))
    end
    reskh = resk * 0.5
    resasc = _QK21_WGK[11] * abs(fc - reskh)
    for j in 1:10
        resasc += _QK21_WGK[j] * (abs(fv1[j] - reskh) + abs(fv2[j] - reskh))
    end
    result = resk * hlgth
    resabs *= dhlgth; resasc *= dhlgth
    abserr = abs((resk - resg) * hlgth)
    if resasc != 0 && abserr != 0
        abserr = resasc * min(1.0, (abserr * 200 / resasc)^1.5)
    end
    if resabs > uflow / (epmach * 50)
        abserr = max(epmach * 50 * resabs, abserr)
    end
    return result, abserr, resabs, resasc
end

"""
    _qags(f, a, b; epsabs, epsrel, limit=100) -> (value, abserr, ier)

R's `integrate(f, a, b)` for finite `a`, `b` (QUADPACK dqagse; `ier != 0` corresponds to a non-zero
error code of R's integrate(), which R turns into an error). Uses `_dqpsrt!` and `_dqelg!` from
quadpack_qagi.jl.
"""
function _qags(f, a, b; epsabs=eps(Float64)^0.25, epsrel=eps(Float64)^0.25, limit::Int=100)
    epmach = eps(Float64); uflow = floatmin(Float64); oflow = floatmax(Float64)
    alist = zeros(limit + 1); blist = zeros(limit + 1); rlist = zeros(limit + 1); elist = zeros(limit + 1)
    iord = zeros(Int, limit + 1)
    rlist2 = zeros(52); res3la = zeros(3)
    alist[1] = a; blist[1] = b
    (epsabs <= 0 && epsrel < max(epmach * 50, 5e-29)) && return 0.0, 0.0, 6
    ier = 0; ierro = 0
    result, abserr, defabs, resabs = _dqk21(f, a, b)
    dres = abs(result)
    errbnd = max(epsabs, epsrel * dres)
    last = 1
    rlist[1] = result; elist[1] = abserr; iord[1] = 1
    abserr <= epmach * 100 * defabs && abserr > errbnd && (ier = 2)
    limit == 1 && (ier = 1)
    if ier != 0 || (abserr <= errbnd && abserr != resabs) || abserr == 0
        return result, abserr, ier > 2 ? ier - 1 : ier
    end
    rlist2[1] = result
    errmax = abserr; maxerr = 1; area = result; errsum = abserr; abserr = oflow
    nrmax = 1; nres = 0; numrl2 = 2; ktmin = 0
    extrap = false; noext = false
    iroff1 = iroff2 = iroff3 = 0
    ksgn = (dres >= (1 - 50 * epmach) * defabs) ? 1 : -1
    small = 0.0; erlarg = 0.0; ertest = 0.0; correc = 0.0
    goto_115 = false
    for l in 2:limit
        last = l
        a1 = alist[maxerr]; b1 = (alist[maxerr] + blist[maxerr]) * 0.5
        a2 = b1; b2 = blist[maxerr]
        erlast = errmax
        area1, error1, _, defab1 = _dqk21(f, a1, b1)
        area2, error2, _, defab2 = _dqk21(f, a2, b2)
        area12 = area1 + area2; erro12 = error1 + error2
        errsum = errsum + erro12 - errmax
        area = area + area12 - rlist[maxerr]
        if !(defab1 == error1 || defab2 == error2)
            if abs(rlist[maxerr] - area12) <= abs(area12) * 1e-5 && erro12 >= errmax * 0.99
                extrap ? (iroff2 += 1) : (iroff1 += 1)
            end
            last > 10 && erro12 > errmax && (iroff3 += 1)
        end
        rlist[maxerr] = area1; rlist[last] = area2
        errbnd = max(epsabs, epsrel * abs(area))
        (iroff1 + iroff2 >= 10 || iroff3 >= 20) && (ier = 2)
        iroff2 >= 5 && (ierro = 3)
        last == limit && (ier = 1)
        max(abs(a1), abs(b2)) <= (epmach * 100 + 1) * (abs(a2) + uflow * 1000) && (ier = 4)
        if error2 > error1
            alist[maxerr] = a2; alist[last] = a1; blist[last] = b1
            rlist[maxerr] = area2; rlist[last] = area1
            elist[maxerr] = error2; elist[last] = error1
        else
            alist[last] = a2; blist[maxerr] = b1; blist[last] = b2
            elist[maxerr] = error1; elist[last] = error2
        end
        maxerr, errmax, nrmax = _dqpsrt!(limit, last, maxerr, elist, iord, nrmax)
        if errsum <= errbnd
            goto_115 = true
            break
        end
        ier != 0 && break
        if last == 2
            small = abs(b - a) * 0.375; erlarg = errsum; ertest = errbnd; rlist2[2] = area
            continue
        end
        noext && continue
        erlarg -= erlast
        abs(b1 - a1) > small && (erlarg += erro12)
        if !extrap
            abs(blist[maxerr] - alist[maxerr]) > small && continue
            extrap = true
            nrmax = 2
        end
        skip = false
        if ierro != 3 && erlarg > ertest
            id = nrmax
            jupbnd = last > 2 + limit ÷ 2 ? limit + 3 - last : last
            for _ in id:jupbnd
                maxerr = iord[nrmax]; errmax = elist[maxerr]
                if abs(blist[maxerr] - alist[maxerr]) > small
                    skip = true
                    break
                end
                nrmax += 1
            end
        end
        skip && continue
        numrl2 += 1
        rlist2[numrl2] = area
        numrl2, reseps, abseps, nres = _dqelg!(numrl2, rlist2, res3la, nres)
        ktmin += 1
        ktmin > 5 && abserr < errsum * 1e-3 && (ier = 5)
        if abseps < abserr
            ktmin = 0; abserr = abseps; result = reseps; correc = erlarg
            ertest = max(epsabs, epsrel * abs(reseps))
            abserr <= ertest && break
        end
        numrl2 == 1 && (noext = true)
        ier == 5 && break
        maxerr = iord[1]; errmax = elist[maxerr]; nrmax = 1; extrap = false
        small *= 0.5; erlarg = errsum
    end
    if !goto_115
        if abserr == oflow
            goto_115 = true
        else
            if ier + ierro != 0
                ierro == 3 && (abserr += correc)
                ier == 0 && (ier = 3)
                if result == 0 || area == 0
                    if abserr > errsum
                        goto_115 = true
                    elseif area == 0
                        return result, abserr, ier > 2 ? ier - 1 : ier
                    end
                elseif abserr / abs(result) > errsum / abs(area)
                    goto_115 = true
                end
            end
            if !goto_115
                if !(ksgn == -1 && max(abs(result), abs(area)) <= defabs * 0.01)
                    if 0.01 > result / area || result / area > 100 || errsum > abs(area)
                        ier = 6
                    end
                end
                return result, abserr, ier > 2 ? ier - 1 : ier
            end
        end
    end
    result = 0.0
    for i in 1:last
        result += rlist[i]
    end
    abserr = errsum
    return result, abserr, ier > 2 ? ier - 1 : ier
end

"""
    _rintegrate(f, lower, upper) -> Float64

`integrate(f, lower, upper)\$value` with R's default tolerances; throws where R's integrate() stops
(NA limit, non-finite function value, any non-zero error code).
"""
function _rintegrate(f, lower, upper)
    (ismissing(lower) || ismissing(upper) || isnan(lower) || isnan(upper)) && error("a limit is NA or NaN")
    if isfinite(lower) && isfinite(upper)
        val, _, ier = _qags(f, float(lower), float(upper))
    elseif !isfinite(lower) && !isfinite(upper)
        val, _, ier = _qagi(f)      # integrate(): both limits infinite -> inf = 2
    else
        throw(NotImplementedInPort("integrate() over a half-infinite range"))
    end
    ier == 6 && error("the integral is probably divergent")
    ier > 0 && error("integrate() failed with error code $ier")
    return val
end

# ------------------------------------------------------------------------------------------------
# simple (vectorised) transformations

macro _tfun(name, kernel)
    quote
        $(esc(name))(x::Real) = _warnnan1($(esc(kernel))(float(x)), x)
        $(esc(name))(::Missing) = missing
        $(esc(name))(x::AbstractArray) =
            _warnnan(Union{Missing,Float64}[ismissing(v) ? missing : $(esc(kernel))(float(v)) for v in x], x)
    end
end

# R: "NaNs produced" when a math function turns a non-NaN input into NaN
_warnnan1(r, x) = (r isa Float64 && isnan(r) && !isnan(x) && @warn("NaNs produced"); r)
function _warnnan(out, x)
    for i in eachindex(out)
        (!ismissing(out[i]) && isnan(out[i]) && !ismissing(x[i]) && !isnan(x[i])) && (@warn("NaNs produced"); break)
    end
    out
end

_k_rtoz(x) = _catanh(x > 1 ? 1.0 : x < -1 ? -1.0 : x)
_k_ztor(x) = _ctanh(x)
_k_r2toz(x) = _catanh(sqrt(x > 1 ? 1.0 : x < 0 ? 0.0 : x))
_k_ztor2(x) = _ctanh(x)^2
_k_logit(x) = _tqlogis(x)
_k_ilogit(x) = _tplogis(x)
_k_probit(x) = _tqnorm(x)
_k_iprobit(x) = _tpnorm(x)
_k_arcsin(x) = _tasin(_tsqrt(x))
function _k_iarcsin(x)
    isnan(x) && return NaN
    isinf(x) && @warn("NaNs produced")       # R: sin(Inf)
    x < 0 && return 0.0
    x > π / 2 && return 1.0
    return _csin(x)^2
end
_k_isqrt(x) = x < 0 ? 0.0 : x * x
_k_ahw(x) = 1 - _tpow(1 - x, 1 / 3)
function _k_iahw(x)
    zi = _nan2na(1 - (1 - x)^3)
    x > 1 && return 1.0
    x < 0 && return 0.0
    return zi
end
_k_abt(x) = -_tlog(1 - x)
function _k_iabt(x)
    zi = _nan2na(1 - _cexp(-x))
    x < 0 && return 0.0
    return zi
end
_k_dtou1(x) = (u2 = _tpnorm(abs(x) / 2); (2 * u2 - 1) / u2)
_k_dtou2(x) = _tpnorm(x / 2)
_k_dtou3(x) = _tpnorm(x)
_k_dtoovl(x) = 2 * _tpnorm(-abs(x) / 2)
_k_dtocles(x) = _tpnorm(x / sqrt(2.0))
_k_clestod(x) = _tqnorm(x) * sqrt(2.0)
_k_dtocliffd(x) = 2 * _tpnorm(x / sqrt(2.0)) - 1
_k_dtobesd(x) = (rpbi = x / sqrt(x^2 + 4); 0.5 + rpbi / 2)
_k_lnortod_norm(x) = x / 1.65
_k_lnortod_logis(x) = sqrt(3.0) / π * x
_k_dtolnor_norm(x) = x * 1.65
_k_dtolnor_logis(x) = x / sqrt(3.0) * π
_k_lnortortet_pearson(x) = _ccos(π / (1 + sqrt(_cexp(x))))
_k_lnortortet_digby(x) = (_cexp(x)^(3 / 4) - 1) / (_cexp(x)^(3 / 4) + 1)

@_tfun transf_rtoz _k_rtoz
@_tfun transf_ztor _k_ztor
@_tfun transf_r2toz _k_r2toz
@_tfun transf_ztor2 _k_ztor2
@_tfun transf_logit _k_logit
@_tfun transf_ilogit _k_ilogit
@_tfun transf_probit _k_probit
@_tfun transf_iprobit _k_iprobit
@_tfun transf_arcsin _k_arcsin
@_tfun transf_iarcsin _k_iarcsin
@_tfun transf_isqrt _k_isqrt
@_tfun transf_ahw _k_ahw
@_tfun transf_iahw _k_iahw
@_tfun transf_abt _k_abt
@_tfun transf_iabt _k_iabt
@_tfun transf_dtou1 _k_dtou1
@_tfun transf_dtou2 _k_dtou2
@_tfun transf_dtou3 _k_dtou3
@_tfun transf_dtoovl _k_dtoovl
@_tfun transf_dtocles _k_dtocles
@_tfun transf_clestod _k_clestod
@_tfun transf_dtocliffd _k_dtocliffd
@_tfun transf_dtobesd _k_dtobesd
@_tfun transf_lnortod_norm _k_lnortod_norm
@_tfun transf_lnortod_logis _k_lnortod_logis
@_tfun transf_dtolnor_norm _k_dtolnor_norm
@_tfun transf_dtolnor_logis _k_dtolnor_logis
@_tfun transf_lnortortet_pearson _k_lnortortet_pearson
@_tfun transf_lnortortet_digby _k_lnortortet_digby

"""
    transf_rtoz(xi)

Fisher's r-to-z transformation for correlation coefficients (the same as `atanh(r)`).

Adapted for Julia from the R function `transf.rtoz` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.1, 0.5, 0.9];   # made-up values

julia> transf_rtoz(xi)
3-element Vector{Union{Missing, Float64}}:
 0.10033534773107558
 0.5493061443340549
 1.4722194895832204
```
"""
transf_rtoz

"""
    transf_ztor(xi)

Inverse of `transf_rtoz`: converts Fisher's z values back to correlations (the same as `tanh(z)`).

Adapted for Julia from the R function `transf.ztor` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.1, 0.55, 1.47];   # made-up values

julia> transf_ztor(xi)
3-element Vector{Union{Missing, Float64}}:
 0.09966799462495582
 0.5005202111902353
 0.899577453619467
```
"""
transf_ztor

"""
    transf_r2toz(xi)

Variance-stabilizing transformation for the coefficient of determination R^2: z = 1/2 * log((1 + sqrt(R^2)) / (1 - sqrt(R^2))) (Olkin and Finn, 1995, with the extra 1/2 so it matches the usual r-to-z transformation). Values of R^2 outside [0, 1] are clamped.

Adapted for Julia from the R function `transf.r2toz` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.04, 0.25, 0.64];   # made-up values

julia> transf_r2toz(xi)
3-element Vector{Union{Missing, Float64}}:
 0.2027325540540822
 0.5493061443340549
 1.0986122886681098
```
"""
transf_r2toz

"""
    transf_ztor2(xi)

Inverse of `transf_r2toz`: converts z values back to R^2 (the same as `tanh(z)^2`).

Adapted for Julia from the R function `transf.ztor2` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.2, 0.55, 1.1];   # made-up values

julia> transf_ztor2(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0389570170338834
 0.2505204818099177
 0.6407986838397252
```
"""
transf_ztor2

"""
    transf_logit(xi)

Logit (log odds) transformation for proportions (the same as `qlogis(p)` in R).

Adapted for Julia from the R function `transf.logit` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.1, 0.5, 0.9];   # made-up values

julia> transf_logit(xi)
3-element Vector{Union{Missing, Float64}}:
 -2.197224577336219
  0.0
  2.1972245773362196
```
"""
transf_logit

"""
    transf_ilogit(xi)

Inverse logit transformation: turns log odds into proportions (the same as `plogis(x)` in R).

Adapted for Julia from the R function `transf.ilogit` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [-2.0, 0.0, 2.0];   # made-up values

julia> transf_ilogit(xi)
3-element Vector{Union{Missing, Float64}}:
 0.11920292202211755
 0.5
 0.8807970779778823
```
"""
transf_ilogit

"""
    transf_probit(xi)

Probit transformation for proportions (the same as `qnorm(p)` in R).

Adapted for Julia from the R function `transf.probit` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.1, 0.5, 0.9];   # made-up values

julia> transf_probit(xi)
3-element Vector{Union{Missing, Float64}}:
 -1.2815515655446004
  0.0
  1.2815515655446004
```
"""
transf_probit

"""
    transf_iprobit(xi)

Inverse probit transformation: turns probit values into proportions (the same as `pnorm(x)` in R).

Adapted for Julia from the R function `transf.iprobit` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [-1.0, 0.0, 1.0];   # made-up values

julia> transf_iprobit(xi)
3-element Vector{Union{Missing, Float64}}:
 0.15865525393145702
 0.5
 0.841344746068543
```
"""
transf_iprobit

"""
    transf_arcsin(xi)

Arcsine square-root transformation for proportions: asin(sqrt(p)).

Adapted for Julia from the R function `transf.arcsin` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.1, 0.5, 0.9];   # made-up values

julia> transf_arcsin(xi)
3-element Vector{Union{Missing, Float64}}:
 0.3217505543966422
 0.7853981633974484
 1.2490457723982544
```
"""
transf_arcsin

"""
    transf_iarcsin(xi)

Inverse of `transf_arcsin`: sin(x)^2. Values below 0 give 0 and values above pi/2 give 1.

Adapted for Julia from the R function `transf.iarcsin` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.3, 0.8, 1.2];   # made-up values

julia> transf_iarcsin(xi)
3-element Vector{Union{Missing, Float64}}:
 0.08733219254516084
 0.5145997611506444
 0.8686968577706227
```
"""
transf_iarcsin

"""
    transf_isqrt(xi)

Inverse of the square-root transformation, i.e. it squares each value (negative values give 0).

Adapted for Julia from the R function `transf.isqrt` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.5, 1.0, 2.0];   # made-up values

julia> transf_isqrt(xi)
3-element Vector{Union{Missing, Float64}}:
 0.25
 1.0
 4.0
```
"""
transf_isqrt

"""
    transf_ahw(xi)

Transformation of coefficient (Cronbach's) alpha after Hakstian and Whalen (1976), using 1 - (1 - alpha)^(1/3) so that the transformed values increase with alpha.

Adapted for Julia from the R function `transf.ahw` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.6, 0.8, 0.9];   # made-up values

julia> transf_ahw(xi)
3-element Vector{Union{Missing, Float64}}:
 0.2631937002719227
 0.41519645235742686
 0.5358411166387221
```
"""
transf_ahw

"""
    transf_iahw(xi)

Inverse of `transf_ahw`: 1 - (1 - x)^3. Values below 0 give 0 and values above 1 give 1.

Adapted for Julia from the R function `transf.iahw` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.26, 0.42, 0.54];   # made-up values

julia> transf_iahw(xi)
3-element Vector{Union{Missing, Float64}}:
 0.594776
 0.8048879999999999
 0.902664
```
"""
transf_iahw

"""
    transf_abt(xi)

Transformation of coefficient (Cronbach's) alpha after Bonett (2002), using -log(1 - alpha) so that the transformed values increase with alpha.

Adapted for Julia from the R function `transf.abt` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.6, 0.8, 0.9];   # made-up values

julia> transf_abt(xi)
3-element Vector{Union{Missing, Float64}}:
 0.916290731874155
 1.6094379124341005
 2.302585092994046
```
"""
transf_abt

"""
    transf_iabt(xi)

Inverse of `transf_abt`: 1 - exp(-x). Values below 0 give 0.

Adapted for Julia from the R function `transf.iabt` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.9, 1.6, 2.3];   # made-up values

julia> transf_iabt(xi)
3-element Vector{Union{Missing, Float64}}:
 0.5934303402594009
 0.7981034820053446
 0.8997411562771962
```
"""
transf_iabt

"""
    transf_dtou1(xi)

Converts standardized mean differences (d) to Cohen's U1, the proportion of non-overlap of two normal distributions with equal variances (Cohen, 1988). It is 0 when d = 0 and goes to 1 as |d| grows.

Adapted for Julia from the R function `transf.dtou1` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_dtou1(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0
 0.32973202870483387
 0.553789893152682
```
"""
transf_dtou1

"""
    transf_dtou2(xi)

Converts standardized mean differences (d) to Cohen's U2 (Cohen, 1988): the proportion in the first group that exceeds the same proportion in the second group, assuming normal distributions with equal variances. It is 0.5 when d = 0.

Adapted for Julia from the R function `transf.dtou2` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_dtou2(xi)
3-element Vector{Union{Missing, Float64}}:
 0.5
 0.5987063256829237
 0.6914624612740131
```
"""
transf_dtou2

"""
    transf_dtou3(xi)

Converts standardized mean differences (d) to Cohen's U3 (Cohen, 1988): the proportion of individuals in the first group above the mean of the second group, assuming normal distributions with equal variances. It is 0.5 when d = 0.

Adapted for Julia from the R function `transf.dtou3` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_dtou3(xi)
3-element Vector{Union{Missing, Float64}}:
 0.5
 0.6914624612740131
 0.841344746068543
```
"""
transf_dtou3

"""
    transf_dtoovl(xi)

Converts standardized mean differences (d) to the overlapping coefficient of two normal distributions with equal variances (Inman and Bradley, 1989). Note that 1 - U1 is not the same as the overlapping coefficient (Grice and Barrett, 2014).

Adapted for Julia from the R function `transf.dtoovl` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_dtoovl(xi)
3-element Vector{Union{Missing, Float64}}:
 1.0
 0.8025873486341526
 0.6170750774519738
```
"""
transf_dtoovl

"""
    transf_dtocles(xi)

Converts standardized mean differences (d) to the common language effect size (CLES, also called the probability of superiority; McGraw and Wong, 1992): the probability that a random person from the first group scores higher than a random person from the second. It is 0.5 when d = 0.

Adapted for Julia from the R function `transf.dtocles` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_dtocles(xi)
3-element Vector{Union{Missing, Float64}}:
 0.5
 0.6381631950841185
 0.7602499389065233
```
"""
transf_dtocles

"""
    transf_clestod(xi)

Inverse of `transf_dtocles`: converts a common language effect size (a probability between 0 and 1) back to a standardized mean difference.

Adapted for Julia from the R function `transf.clestod` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.5, 0.64, 0.76];   # made-up values

julia> transf_clestod(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0
 0.5069372869677314
 0.9988626635073271
```
"""
transf_clestod

"""
    transf_dtocliffd(xi)

Converts standardized mean differences (d) to Cliff's delta, assuming normal distributions with equal variances.

Adapted for Julia from the R function `transf.dtocliffd` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_dtocliffd(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0
 0.2763263901682369
 0.5204998778130465
```
"""
transf_dtocliffd

"""
    transf_dtobesd(xi)

Converts standardized mean differences (d) to the binomial effect size display (Rosenthal and Rubin, 1982). Only the proportion of the first group scoring above the median of the combined scores is returned; for the second group it is one minus this value.

Adapted for Julia from the R function `transf.dtobesd` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_dtobesd(xi)
3-element Vector{Union{Missing, Float64}}:
 0.5
 0.6212678125181665
 0.7236067977499789
```
"""
transf_dtobesd

"""
    transf_lnortod_norm(xi)

Converts log odds ratios to standardized mean differences, assuming normal distributions (Cox and Snell, 1989): d = lnOR / 1.65.

Adapted for Julia from the R function `transf.lnortod.norm` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_lnortod_norm(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0
 0.30303030303030304
 0.6060606060606061
```
"""
transf_lnortod_norm

"""
    transf_lnortod_logis(xi)

Converts log odds ratios to standardized mean differences, assuming logistic distributions (Chinn, 2000): d = lnOR * sqrt(3) / pi.

Adapted for Julia from the R function `transf.lnortod.logis` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_lnortod_logis(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0
 0.27566444771089604
 0.5513288954217921
```
"""
transf_lnortod_logis

"""
    transf_dtolnor_norm(xi)

Converts standardized mean differences to log odds ratios, assuming normal distributions (Cox and Snell, 1989): lnOR = d * 1.65.

Adapted for Julia from the R function `transf.dtolnor.norm` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.3, 0.6];   # made-up values

julia> transf_dtolnor_norm(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0
 0.49499999999999994
 0.9899999999999999
```
"""
transf_dtolnor_norm

"""
    transf_dtolnor_logis(xi)

Converts standardized mean differences to log odds ratios, assuming logistic distributions (Chinn, 2000): lnOR = d * pi / sqrt(3).

Adapted for Julia from the R function `transf.dtolnor.logis` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.3, 0.6];   # made-up values

julia> transf_dtolnor_logis(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0
 0.5441398092702653
 1.0882796185405306
```
"""
transf_dtolnor_logis

"""
    transf_lnortortet_pearson(xi)

Converts log odds ratios to tetrachoric correlations using the approximation of Pearson (1900): cos(pi / (1 + sqrt(OR))).

Adapted for Julia from the R function `transf.lnortortet.pearson` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_lnortortet_pearson(xi)
3-element Vector{Union{Missing, Float64}}:
 6.123233995736766e-17
 0.19409344696199535
 0.3752971485162542
```
"""
transf_lnortortet_pearson

"""
    transf_lnortortet_digby(xi)

Converts log odds ratios to tetrachoric correlations using the approximation of Digby (1983): (OR^(3/4) - 1) / (OR^(3/4) + 1).

Adapted for Julia from the R function `transf.lnortortet.digby` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform. A scalar gives a scalar; an array gives a `Vector{Union{Missing,Float64}}`. `missing` stays `missing`; a value outside the function's domain gives `NaN` (with a warning).

# Returns
The transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.0, 0.5, 1.0];   # made-up values

julia> transf_lnortortet_digby(xi)
3-element Vector{Union{Missing, Float64}}:
 0.0
 0.18533319990813954
 0.35835739835078595
```
"""
transf_lnortortet_digby


# ------------------------------------------------------------------------------------------------
# Freeman-Tukey (proportions, incidence rates)

_need(x, nm) = x === nothing ? throw(ArgumentError("argument \"$nm\" is missing, with no default")) : x

# R recycles the shorter of xi and ni/ti to the length of the longer one (with a warning when the longer length is not a multiple)
function _rbc(f, x, n)
    if x isa AbstractArray && n isa AbstractArray && length(x) != length(n) && length(x) != 1 && length(n) != 1
        a, b = length(x), length(n)
        (a == 0 || b == 0) && return Float64[]
        m = max(a, b)
        (m % a != 0 || m % b != 0) && @warn "longer object length is not a multiple of shorter object length"
        xv = vec(x); nv = vec(n)
        return [f(_tn(xv[mod1(i, a)]), _tn(nv[mod1(i, b)])) for i in 1:m]
    end
    return f.(_tn.(x), _tn.(n))
end

function _k_pft(x, n)
    (ismissing(x) || ismissing(n)) && return missing
    xs = x * n
    return 1 / 2 * (_tasin(_tsqrt(xs / (n + 1))) + _tasin(_tsqrt((xs + 1) / (n + 1))))
end
function _k_ipft(x, n)
    (ismissing(x) || ismissing(n)) && return missing
    s = _csin(2x)
    zi = _nan2na(1 / 2 * (1 - sign(_ccos(2x)) * _tsqrt(1 - (s + (s - 1 / s) / n)^2)))
    x > _k_pft(1.0, n) && return 1.0
    x < _k_pft(0.0, n) && return 0.0
    return zi
end
"""
    transf_pft(xi; ni=nothing)

Freeman-Tukey (double arcsine) transformation for proportions (Freeman and Tukey, 1950). `xi` holds the proportions and `ni` the corresponding sample sizes.

Adapted for Julia from the R function `transf.pft` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (proportions).
- `ni`: sample sizes, one per value of `xi` (or a single value). Required; leaving it out raises an `ArgumentError`.

# Returns
The transformed values.

# Example
```jldoctest
julia> xi = [0.10, 0.40, 0.75];   # made-up proportions

julia> ni = [20, 50, 100];

julia> transf_pft(xi; ni = ni)
3-element Vector{Float64}:
 0.350662286558388
 0.686699614220436
 1.0443625663123846
```
"""
transf_pft(xi; ni=nothing) = (_need(ni, "ni"); _rbc(_k_pft, xi, ni))
"""
    transf_ipft(xi; ni=nothing)

Inverse of the Freeman-Tukey (double arcsine) transformation for proportions (Miller, 1978). It needs the sample size behind each value. Values outside the possible range give 0 or 1.

Adapted for Julia from the R function `transf.ipft` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (Freeman-Tukey values).
- `ni`: sample sizes, one per value of `xi` (or a single value). Required; leaving it out raises an `ArgumentError`.

# Returns
The back-transformed proportions.

# Example
```jldoctest
julia> xi = [0.30, 0.60, 0.90];   # made-up transformed values

julia> ni = [20, 50, 100];

julia> transf_ipft(xi; ni = ni)
3-element Vector{Float64}:
 0.06824245097769138
 0.31523844464146433
 0.6147311277452973
```
"""
transf_ipft(xi; ni=nothing) = (_need(ni, "ni"); _rbc(_k_ipft, xi, ni))

"""
    transf_ipft_hm(xi; targs)

Inverse Freeman-Tukey transformation (Miller, 1978) that uses the harmonic mean of several sample sizes for the back-transformation, so one common sample size is applied to all values.

Adapted for Julia from the R function `transf.ipft.hm` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (Freeman-Tukey values).
- `targs`: required. A `NamedTuple` or `Dict` with the element `ni`, the vector of sample sizes (missing and NaN entries are ignored). Without it an `ArgumentError` is raised.

# Returns
The back-transformed proportions.

# Example
```jldoctest
julia> xi = [0.30, 0.60];   # made-up transformed values

julia> transf_ipft_hm(xi; targs = (ni = [20, 50, 100],))
2-element Vector{Float64}:
 0.07677621664292172
 0.3140619300156641
```
"""
struct _NoTargs end
function transf_ipft_hm(xi; targs=_NoTargs())
    targs isa _NoTargs && throw(ArgumentError("argument \"targs\" is missing, with no default"))   # R: `missing(targs)` is not tested first
    (targs === nothing || (_islist(targs) && _dollar(targs, "ni") === nothing)) &&
        throw(ArgumentError("Must specify the sample sizes via the 'targs' argument."))
    _islist(targs) || throw(ArgumentError("object 'ni' not found"))     # R: `ni <- ni`
    ni = _dollar(targs, "ni")
    nv = [float(v) for v in _asvec(ni) if !ismissing(v) && !isnan(v)]
    nhm = 1 / (sum(1 ./ nv) / length(nv))
    return transf_ipft(xi; ni=nhm)
end

_k_irft(x, t) = (ismissing(x) || ismissing(t)) ? missing : 1 / 2 * (_tsqrt(x) + _tsqrt(x + 1 / t))
"""
    transf_irft(xi; ti=nothing)

Freeman-Tukey transformation for incidence rates (Freeman and Tukey, 1950). `xi` holds the incidence rates and `ti` the corresponding person-times at risk.

Adapted for Julia from the R function `transf.irft` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (incidence rates).
- `ti`: person-times at risk, one per value of `xi` (or a single value). Required; leaving it out raises an `ArgumentError`.

# Returns
The transformed values.

# Example
```jldoctest
julia> xi = [0.02, 0.10];   # made-up rates

julia> ti = [150.0, 80.0];

julia> transf_irft(xi; ti = ti)
2-element Vector{Float64}:
 0.15236033621142736
 0.3258189813209032
```
"""
transf_irft(xi; ti=nothing) = (_need(ti, "ti"); _rbc(_k_irft, xi, ti))
function _k_iirft(x, t)
    (ismissing(x) || ismissing(t)) && return missing
    zi = _nan2na((1 / t - 8 * x^2 + 16 * t * x^4) / (16 * x^2 * t))
    x < _k_irft(0.0, t) && (zi = 0.0)
    !ismissing(zi) && zi <= eps(Float64) && (zi = 0.0)
    return zi
end
"""
    transf_iirft(xi; ti=nothing)

Inverse of `transf_irft`: back-transforms Freeman-Tukey values for incidence rates, given the person-times at risk. Results at or below machine precision are set to 0.

Adapted for Julia from the R function `transf.iirft` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (Freeman-Tukey values).
- `ti`: person-times at risk, one per value of `xi` (or a single value). Required; leaving it out raises an `ArgumentError`.

# Returns
The back-transformed incidence rates.

# Example
```jldoctest
julia> xi = [0.20, 0.40];   # made-up transformed values

julia> ti = [150.0, 80.0];

julia> transf_iirft(xi; ti = ti)
2-element Vector{Float64}:
 0.036736111111111115
 0.15381103515625
```
"""
transf_iirft(xi; ti=nothing) = (_need(ti, "ti"); _rbc(_k_iirft, xi, ti))

# ------------------------------------------------------------------------------------------------
# effect size conversions with extra arguments

"""
    transf_dtomd(xi; targs=nothing)

Converts standardized mean differences to raw mean differences, given a known standard deviation (d times the SD).

Adapted for Julia from the R function `transf.dtomd` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (standardized mean differences).
- `targs`: required. The standard deviation, as a single number or as a `NamedTuple` or `Dict` with the element `sd`. A single value only; otherwise an `ArgumentError` is raised.

# Returns
The mean differences.

# Example
```jldoctest
julia> transf_dtomd([0.2, 0.5]; targs = 15)   # SD of 15, made-up d values
2-element Vector{Float64}:
 3.0
 7.5
```
"""
function transf_dtomd(xi; targs=nothing)
    (targs === nothing || (_islist(targs) && _dollar(targs, "sd") === nothing)) &&
        throw(ArgumentError("Must specify a standard deviation value via the 'targs' argument."))
    sd = _islist(targs) ? _dollar(targs, "sd") : (targs isa NamedVec ? targs.values : targs)
    _rlength(sd) != 1 && throw(ArgumentError("Specify a single standard deviation value via the 'targs' argument."))
    return _tn.(xi) .* _tn(_scal(sd))
end

# hi = mi/n1i + mi/n2i with mi = n1i + n2i - 2 (R: missing n1i/n2i gives 4)
function _hi(xi, n1i, n2i, msg)
    _rlength(n1i) != _rlength(n2i) && throw(ArgumentError("Length of 'n1i' does not match the length of 'n2i'."))
    _rlength(n1i) != _rlength(xi) && throw(ArgumentError(msg))
    mi = n1i .+ n2i .- 2
    return mi ./ n1i .+ mi ./ n2i
end
_nomiss(n1i, n2i) = n1i === nothing || n2i === nothing

"""
    transf_dtorpb(xi; n1i=nothing, n2i=nothing)

Converts standardized mean differences (d) to point-biserial correlations. Without group sizes it uses r = d / sqrt(d^2 + 4) (equal groups). With `n1i` and `n2i` it uses the exact r = d / sqrt(d^2 + h), where h = m/n1 + m/n2 and m = n1 + n2 - 2 (Jacobs and Viechtbauer, 2017).

Adapted for Julia from the R function `transf.dtorpb` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (standardized mean differences).
- `n1i`, `n2i`: group sizes of the first and second group (vectors the same length as `xi`, or `nothing`). If either is `nothing`, equal group sizes are assumed and the approximate formula is used.

# Returns
The point-biserial correlations.

# Example
```jldoctest
julia> transf_dtorpb([0.2, 0.5])                                    # equal groups
2-element Vector{Float64}:
 0.09950371902099893
 0.24253562503633297

julia> transf_dtorpb([0.2, 0.5]; n1i = [30, 40], n2i = [20, 60])    # made-up group sizes
2-element Vector{Float64}:
 0.09950371902099893
 0.24019223070763066
```
"""
function transf_dtorpb(xi; n1i=nothing, n2i=nothing)
    hi = _nomiss(n1i, n2i) ? 4.0 :
         _hi(xi, _tn.(n1i), _tn.(n2i), "Length of 'n1i' and 'n2i' does not match the length of 'xi'.")
    x = _tn.(xi)
    return x ./ _tsqrt.(x .^ 2 .+ hi)
end

"""
    transf_dtorbis(xi; n1i=nothing, n2i=nothing)

Converts standardized mean differences (d) to biserial correlations. It first finds the point-biserial correlation as in `transf_dtorpb`, then converts it to a biserial correlation using the proportion p = n1 / (n1 + n2) in the first group (Jacobs and Viechtbauer, 2017). Without group sizes, p = 0.5.

Adapted for Julia from the R function `transf.dtorbis` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (standardized mean differences).
- `n1i`, `n2i`: group sizes of the first and second group (vectors the same length as `xi`, or `nothing`). If either is `nothing`, equal group sizes are assumed and the approximate formula is used.

# Returns
The biserial correlations.

# Example
```jldoctest
julia> transf_dtorbis([0.2, 0.5])
2-element Vector{Float64}:
 0.1247094177644872
 0.30397332766068724

julia> transf_dtorbis([0.2, 0.5]; n1i = [30, 40], n2i = [20, 60])   # made-up group sizes
2-element Vector{Float64}:
 0.12617473768918944
 0.3045734571802372
```
"""
function transf_dtorbis(xi; n1i=nothing, n2i=nothing)
    if _nomiss(n1i, n2i)
        hi = 4.0; n1 = 1.0; n2 = 1.0
    else
        n1 = _tn.(n1i); n2 = _tn.(n2i)
        hi = _hi(xi, n1, n2, "Lengths of 'n1i' and 'n2i' do not match the length of 'xi'.")
    end
    x = _tn.(xi)
    rpbi = x ./ _tsqrt.(x .^ 2 .+ hi)
    p = n1 ./ (n1 .+ n2)
    return _tsqrt.(p .* (1 .- p)) ./ _tdnorm.(_tqnorm.(p)) .* rpbi
end

function _chkpi(xi, pi_)
    p = _tn.(pi_); p isa Missing && (p = [p]); length(p) == 1 && (p = fill(p[1], _rlength(xi)))
    _rlength(xi) != length(p) && throw(ArgumentError("Length of 'xi' does not match the length of 'pi'."))
    any(v -> !ismissing(v) && (v < 0 || v > 1), p) && throw(ArgumentError("One or more 'pi' values are < 0 or > 1."))
    return p
end

"""
    transf_rpbtorbis(xi; pi=nothing)

Converts point-biserial correlations to biserial correlations (see `transf_dtorbis`).

Adapted for Julia from the R function `transf.rpbtorbis` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (point-biserial correlations).
- `pi`: proportion of individuals in the first of the two groups created by dichotomizing a variable (a single value or one per value of `xi`; values must be between 0 and 1). If `nothing`, 0.5 is used (a split at the median).

# Returns
The biserial correlations.

# Example
```jldoctest
julia> transf_rpbtorbis([0.2, 0.4]; pi = 0.3)   # made-up values
2-element Vector{Float64}:
 0.263599254502362
 0.527198509004724
```
"""
function transf_rpbtorbis(xi; pi=nothing)
    p = pi === nothing ? 0.5 : _chkpi(xi, pi)
    x = _tn.(xi)
    return _tsqrt.(p .* (1 .- p)) ./ _tdnorm.(_tqnorm.(p)) .* x
end

"""
    transf_rtorpb(xi; pi=nothing)

Converts Pearson correlations to the corresponding point-biserial correlations when one of the two variables is dichotomized. It is the inverse of `transf_rpbtorbis`.

Adapted for Julia from the R function `transf.rtorpb` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (Pearson correlations).
- `pi`: proportion of individuals in the first of the two groups created by dichotomizing a variable (a single value or one per value of `xi`; values must be between 0 and 1). If `nothing`, 0.5 is used (a split at the median).

# Returns
The point-biserial correlations.

# Example
```jldoctest
julia> transf_rtorpb([0.3, 0.5]; pi = 0.3)   # made-up values
2-element Vector{Float64}:
 0.2276182461641308
 0.3793637436068847
```
"""
function transf_rtorpb(xi; pi=nothing)
    p = pi === nothing ? 0.5 : _chkpi(xi, pi)
    x = _tn.(xi)
    return x .* _tdnorm.(_tqnorm.(p)) ./ _tsqrt.(p .* (1 .- p))
end

"""
    transf_rtod(xi; n1i=nothing, n2i=nothing)

Converts Pearson correlations to standardized mean differences when one of the two variables is dichotomized. It is the inverse of `transf_dtorbis`.

Adapted for Julia from the R function `transf.rtod` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (Pearson correlations).
- `n1i`, `n2i`: group sizes of the first and second group (vectors the same length as `xi`, or `nothing`). If either is `nothing`, equal group sizes are assumed and the approximate formula is used. Negative group sizes raise an `ArgumentError`.

# Returns
The standardized mean differences.

# Example
```jldoctest
julia> transf_rtod([0.3, 0.5])
2-element Vector{Float64}:
 0.49306433099151153
 0.8701258555126961

julia> transf_rtod([0.3, 0.5]; n1i = [30, 40], n2i = [20, 60])   # made-up group sizes
2-element Vector{Float64}:
 0.48699654242943263
 0.8670403086792143
```
"""
function transf_rtod(xi; n1i=nothing, n2i=nothing)
    if _nomiss(n1i, n2i)
        hi = 4.0; n1 = 1.0; n2 = 1.0
    else
        n1 = _tn.(n1i); n2 = _tn.(n2i)
        hi = _hi(xi, n1, n2, "Lengths of 'n1i' and 'n2i' do not match the length of 'xi'.")
    end
    (any(v -> !ismissing(v) && v < 0, _asvec(n1)) || any(v -> !ismissing(v) && v < 0, _asvec(n2))) &&
        throw(ArgumentError("One or more values specified via the 'n1i' or 'n2i' arguments are negative."))
    x = _tn.(xi)
    p = n1 ./ (n1 .+ n2)
    rpbi = x .* _tdnorm.(_tqnorm.(p)) ./ _tsqrt.(p .* (1 .- p))
    return _tsqrt.(hi) .* rpbi ./ _tsqrt.(1 .- rpbi .^ 2)
end

"""
    transf_rpbtod(xi; n1i=nothing, n2i=nothing)

Converts point-biserial correlations to standardized mean differences. It is the inverse of `transf_dtorpb`.

Adapted for Julia from the R function `transf.rpbtod` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (point-biserial correlations).
- `n1i`, `n2i`: group sizes of the first and second group (vectors the same length as `xi`, or `nothing`). If either is `nothing`, equal group sizes are assumed and the approximate formula is used.

# Returns
The standardized mean differences.

# Example
```jldoctest
julia> transf_rpbtod([0.2, 0.4])
2-element Vector{Float64}:
 0.4082482904638631
 0.8728715609439696

julia> transf_rpbtod([0.2, 0.4]; n1i = [30, 40], n2i = [20, 60])   # made-up group sizes
2-element Vector{Float64}:
 0.4082482904638631
 0.8819171036881969
```
"""
function transf_rpbtod(xi; n1i=nothing, n2i=nothing)
    hi = _nomiss(n1i, n2i) ? 4.0 :
         _hi(xi, _tn.(n1i), _tn.(n2i), "Lengths of 'n1i' and 'n2i' do not match the length of 'xi'.")
    x = _tn.(xi)
    return _tsqrt.(hi) .* x ./ _tsqrt.(1 .- x .^ 2)
end

# R: if (any(pc < 0) || any(pc > 1)) -- an NA gives the base-R error "missing value where TRUE/FALSE needed"
function _chkpc(xi, pc)
    pc === nothing && throw(ArgumentError("argument \"pc\" is missing, with no default"))
    p = _tn.(pc); p isa Missing && (p = [p]); length(p) == 1 && (p = fill(p[1], _rlength(xi)))
    length(p) != _rlength(xi) && throw(ArgumentError("Length of 'xi' does not match the length of 'pc'."))
    a = any(v -> v < 0, p); b = any(v -> v > 1, p)
    r = a | b
    ismissing(r) && throw(ArgumentError("missing value where TRUE/FALSE needed"))
    r && throw(ArgumentError("The control group risk 'pc' must be between 0 and 1."))
    return p
end
"""
    transf_lnortord(xi; pc=nothing)

Converts log odds ratios to risk differences, assuming a given control group risk.

Adapted for Julia from the R function `transf.lnortord` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (log odds ratios).
- `pc`: control group risk, a single value or one per value of `xi`, between 0 and 1. Required; leaving it out raises an `ArgumentError`.

# Returns
The risk differences.

# Example
```jldoctest
julia> transf_lnortord([0.2, 0.7]; pc = 0.25)   # made-up log odds ratios
2-element Vector{Float64}:
 0.03933575594016492
 0.15164579806060058
```
"""
function transf_lnortord(xi; pc=nothing)
    p = _chkpc(xi, pc); x = _tn.(xi)
    return _cexp.(x) .* p ./ (1 .- p .+ p .* _cexp.(x)) .- p
end
"""
    transf_lnortorr(xi; pc=nothing)

Converts log odds ratios to risk ratios (not log risk ratios), assuming a given control group risk.

Adapted for Julia from the R function `transf.lnortorr` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (log odds ratios).
- `pc`: control group risk, a single value or one per value of `xi`, between 0 and 1. Required; leaving it out raises an `ArgumentError`.

# Returns
The risk ratios.

# Example
```jldoctest
julia> transf_lnortorr([0.2, 0.7]; pc = 0.25)   # made-up log odds ratios
2-element Vector{Float64}:
 1.1573430237606597
 1.6065831922424023
```
"""
function transf_lnortorr(xi; pc=nothing)
    p = _chkpc(xi, pc); x = _tn.(xi)
    return _cexp.(x) ./ (p .* (_cexp.(x) .- 1) .+ 1)
end

# ------------------------------------------------------------------------------------------------
# targs handling for the .int / .mode functions

function _chktargsint(targs)
    _rlength(targs) > 3 && throw(ArgumentError("Length of the 'targs' argument must be <= 3."))
    lst = Dict{String,Any}()
    if targs isa NamedVec
        for (pref, nm) in (("t", "tau2"), ("l", "lower"), ("u", "upper"))
            idx = [i for i in eachindex(targs.names) if startswith(targs.names[i], pref)]
            isempty(idx) || (lst[nm] = targs.values[idx])
        end
    elseif targs isa Real || targs isa AbstractVector
        v = targs isa Real ? [targs] : collect(targs)
        for (i, nm) in enumerate(("tau2", "lower", "upper")[1:length(v)])
            lst[nm] = v[i]
        end
    elseif _islist(targs)
        for k in keys(targs)
            lst[String(k)] = targs[k]
        end
    end
    any(v -> _rlength(v) > 1, values(lst)) && throw(ArgumentError("Elements of the 'targs' arguments must be scalars."))
    tau2 = _dollar(lst, "tau2")
    tau2 === nothing && throw(ArgumentError("Must specify a 'tau2' value via the 'targs' argument."))
    _scal(tau2) < 0 && throw(ArgumentError("Value of 'tau2' must be >= 0 to use an integral transformation."))
    return lst
end

# R's max(0, v) / min(1, v) over a whole vector, NA/NaN propagating
function _rmaxmin(f, c, v)
    vv = _asvec(v)
    any(ismissing, vv) && return missing
    any(isnan, vv) && return NaN
    return f(c, (f === max ? maximum : minimum)(vv))
end

# mapply(xi, FUN=cfunc, tau=tau, lower=, upper=) with cfunc = try(integrate(...)) -> NA on error
function _int_core(xi, targs, zerofun, integrand, lowerdef, upperdef)
    t = _chktargsint(targs)
    tau2 = float(_scal(_dollar(t, "tau2")))
    tau2 < eps(Float64) && (tau2 = 0.0)
    tau = sqrt(tau2)
    x = _asvec(_tn.(xi))
    lower = _dollar(t, "lower"); upper = _dollar(t, "upper")
    lower === nothing && (lower = lowerdef(x, tau))
    upper === nothing && (upper = upperdef(x, tau))
    tau2 == 0 && return zerofun.(x)
    lo = _asvec(lower); up = _asvec(upper)
    n = max(length(x), length(lo), length(up))
    out = Vector{Union{Missing,Float64}}(undef, n)
    for i in 1:n
        xv = x[mod1(i, length(x))]; l = lo[mod1(i, length(lo))]; u = up[mod1(i, length(up))]
        out[i] = try
            ismissing(xv) ? error("NA") : _rintegrate(z -> integrand(z, xv, tau), l, u)
        catch err
            err isa NotImplementedInPort && rethrow()
            missing
        end
    end
    return out
end

_lo_d(x, tau) = x .- 10 * tau
_up_d(x, tau) = x .+ 10 * tau
_lo_pos(x, tau) = _rmaxmin(max, 0.0, x .- 10 * tau)
_up_one(x, tau) = _rmaxmin(min, 1.0, x .+ 10 * tau)
_up_pi2(x, tau) = _rmaxmin(min, π / 2, x .+ 10 * tau)

"""
    transf_ztor_int(xi; targs=nothing)

Integral back-transformation for the z-to-r transformation (correlations). Instead of applying the back-transformation to the average effect `xi` alone, it averages the back-transformation over a normal distribution with mean `xi` and variance `tau2` (Igelmann et al., in press, as cited in the R help). This gives an estimate of the mean on the original scale rather than the median.

Adapted for Julia from the R function `transf.ztor.int` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: extra settings for the integral. A `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, must be 0 or larger), and optionally `lower` and `upper` (integration limits; sensible defaults are used if omitted). A single number is taken as `tau2`, and an unnamed vector as `(tau2, lower, upper)` in that order. At most 3 elements, all single numbers. If `tau2` is 0 the plain back-transformation is returned. If the integral fails for a value, that value is `missing`.

# Returns
The back-transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_ztor_int(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.18126924692201815
 0.4300475440732489
```
"""
transf_ztor_int(xi; targs=nothing) =
    _int_core(xi, targs, transf_ztor, (z, x, tau) -> _ctanh(z) * _tdnorm(z, x, tau), _lo_d, _up_d)
"""
    transf_ilogit_int(xi; targs=nothing)

Integral back-transformation for the inverse logit transformation (proportions). Instead of applying the back-transformation to the average effect `xi` alone, it averages the back-transformation over a normal distribution with mean `xi` and variance `tau2` (Igelmann et al., in press, as cited in the R help). This gives an estimate of the mean on the original scale rather than the median.

Adapted for Julia from the R function `transf.ilogit.int` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: extra settings for the integral. A `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, must be 0 or larger), and optionally `lower` and `upper` (integration limits; sensible defaults are used if omitted). A single number is taken as `tau2`, and an unnamed vector as `(tau2, lower, upper)` in that order. At most 3 elements, all single numbers. If `tau2` is 0 the plain back-transformation is returned. If the integral fails for a value, that value is `missing`.

# Returns
The back-transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_ilogit_int(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.5486574001146457
 0.6197048768667375
```
"""
transf_ilogit_int(xi; targs=nothing) =
    _int_core(xi, targs, transf_ilogit, (z, x, tau) -> _tplogis(z) * _tdnorm(z, x, tau), _lo_d, _up_d)
"""
    transf_iprobit_int(xi; targs=nothing)

Integral back-transformation for the inverse probit transformation (proportions). Instead of applying the back-transformation to the average effect `xi` alone, it averages the back-transformation over a normal distribution with mean `xi` and variance `tau2` (Igelmann et al., in press, as cited in the R help). This gives an estimate of the mean on the original scale rather than the median.

Adapted for Julia from the R function `transf.iprobit.int` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: extra settings for the integral. A `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, must be 0 or larger), and optionally `lower` and `upper` (integration limits; sensible defaults are used if omitted). A single number is taken as `tau2`, and an unnamed vector as `(tau2, lower, upper)` in that order. At most 3 elements, all single numbers. If `tau2` is 0 the plain back-transformation is returned. If the integral fails for a value, that value is `missing`.

# Returns
The back-transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_iprobit_int(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.5756167494915723
 0.6832232623115834
```
"""
transf_iprobit_int(xi; targs=nothing) =
    _int_core(xi, targs, transf_iprobit, (z, x, tau) -> _tpnorm(z) * _tdnorm(z, x, tau), _lo_d, _up_d)
"""
    transf_dtocles_int(xi; targs=nothing)

Integral back-transformation for the d-to-CLES transformation (common language effect size). Instead of applying the back-transformation to the average effect `xi` alone, it averages the back-transformation over a normal distribution with mean `xi` and variance `tau2` (Igelmann et al., in press, as cited in the R help). This gives an estimate of the mean on the original scale rather than the median.

Adapted for Julia from the R function `transf.dtocles.int` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: extra settings for the integral. A `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, must be 0 or larger), and optionally `lower` and `upper` (integration limits; sensible defaults are used if omitted). A single number is taken as `tau2`, and an unnamed vector as `(tau2, lower, upper)` in that order. At most 3 elements, all single numbers. If `tau2` is 0 the plain back-transformation is returned. If the integral fails for a value, that value is `missing`.

# Returns
The back-transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_dtocles_int(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.5548849725292765
 0.6349651362105805
```
"""
transf_dtocles_int(xi; targs=nothing) =
    _int_core(xi, targs, transf_dtocles, (z, x, tau) -> _k_dtocles(z) * _tdnorm(z, x, tau), _lo_d, _up_d)
"""
    transf_iarcsin_int(xi; targs=nothing)

Integral back-transformation for the inverse arcsine square-root transformation (proportions). Instead of applying the back-transformation to the average effect `xi` alone, it averages the back-transformation over a normal distribution with mean `xi` and variance `tau2` (Igelmann et al., in press, as cited in the R help). This gives an estimate of the mean on the original scale rather than the median.

Adapted for Julia from the R function `transf.iarcsin.int` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: extra settings for the integral. A `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, must be 0 or larger), and optionally `lower` and `upper` (integration limits; sensible defaults are used if omitted). A single number is taken as `tau2`, and an unnamed vector as `(tau2, lower, upper)` in that order. At most 3 elements, all single numbers. If `tau2` is 0 the plain back-transformation is returned. If the integral fails for a value, that value is `missing`.

# Returns
The back-transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_iarcsin_int(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.14639517288672682
 0.29351001845883135
```
"""
transf_iarcsin_int(xi; targs=nothing) =
    _int_core(xi, targs, transf_iarcsin,
              (z, x, tau) -> _k_iarcsin(z) * _tdnorm(z, x, tau) / (_tpnorm((π / 2 - x) / tau) - _tpnorm(-x / tau)),
              _lo_pos, _up_pi2)
"""
    transf_iahw_int(xi; targs=nothing)

Integral back-transformation for the inverse `transf_ahw` transformation (coefficient alpha). Instead of applying the back-transformation to the average effect `xi` alone, it averages the back-transformation over a normal distribution with mean `xi` and variance `tau2` (Igelmann et al., in press, as cited in the R help). This gives an estimate of the mean on the original scale rather than the median.

Adapted for Julia from the R function `transf.iahw.int` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: extra settings for the integral. A `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, must be 0 or larger), and optionally `lower` and `upper` (integration limits; sensible defaults are used if omitted). A single number is taken as `tau2`, and an unnamed vector as `(tau2, lower, upper)` in that order. At most 3 elements, all single numbers. If `tau2` is 0 the plain back-transformation is returned. If the integral fails for a value, that value is `missing`.

# Returns
The back-transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_iahw_int(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.6152415189112795
 0.786182069971042
```
"""
transf_iahw_int(xi; targs=nothing) =
    _int_core(xi, targs, transf_iahw,
              (z, x, tau) -> _k_iahw(z) * _tdnorm(z, x, tau) / (_tpnorm((1 - x) / tau) - _tpnorm(-x / tau)),
              _lo_pos, _up_one)
"""
    transf_iabt_int(xi; targs=nothing)

Integral back-transformation for the inverse `transf_abt` transformation (coefficient alpha). Instead of applying the back-transformation to the average effect `xi` alone, it averages the back-transformation over a normal distribution with mean `xi` and variance `tau2` (Igelmann et al., in press, as cited in the R help). This gives an estimate of the mean on the original scale rather than the median.

Adapted for Julia from the R function `transf.iabt.int` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: extra settings for the integral. A `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, must be 0 or larger), and optionally `lower` and `upper` (integration limits; sensible defaults are used if omitted). A single number is taken as `tau2`, and an unnamed vector as `(tau2, lower, upper)` in that order. At most 3 elements, all single numbers. If `tau2` is 0 the plain back-transformation is returned. If the integral fails for a value, that value is `missing`.

# Returns
The back-transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_iabt_int(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.270620983028537
 0.3934923657798981
```
"""
transf_iabt_int(xi; targs=nothing) =
    _int_core(xi, targs, transf_iabt,
              (z, x, tau) -> _k_iabt(z) * _tdnorm(z, x, tau) / _tpnorm(x / tau),
              _lo_pos, _up_d)

"""
    transf_exp_int(xi; targs=nothing)

Integral back-transformation for the exponential transformation (for example, log risk ratios to risk ratios). It returns the mean of a log-normal variable, exp(xi + tau2 / 2), rather than the median exp(xi).

Adapted for Julia from the R function `transf.exp.int` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (for example, an average log risk ratio).
- `targs`: extra settings for the integral. A `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, must be 0 or larger), and optionally `lower` and `upper` (integration limits; sensible defaults are used if omitted). A single number is taken as `tau2`, and an unnamed vector as `(tau2, lower, upper)` in that order. At most 3 elements, all single numbers. If `tau2` is 0 the plain back-transformation is returned. If the integral fails for a value, that value is `missing`.

# Returns
The back-transformed values, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [-0.7, -0.3];   # made-up average log risk ratios

julia> transf_exp_int(xi; targs = (tau2 = 0.2,))
2-element Vector{Float64}:
 0.5488116360940264
 0.8187307530779818
```
"""
function transf_exp_int(xi; targs=nothing)
    t = _chktargsint(targs)
    tau2 = _scal(_dollar(t, "tau2"))
    return _cexp.(_tn.(xi) .+ tau2 / 2)
end

# ---- .mode

function _tau2mode(targs)
    (targs === nothing || (_islist(targs) && _dollar(targs, "tau2") === nothing)) &&
        throw(ArgumentError("Must specify a 'tau2' value via the 'targs' argument."))
    tau2 = _islist(targs) ? _dollar(targs, "tau2") : (targs isa NamedVec ? targs.values : targs)
    _rlength(tau2) > 1 && throw(ArgumentError("Value of 'tau2' argument must be a scalar."))
    tau2 = float(_scal(tau2))
    tau2 < 0 && throw(ArgumentError("Value of 'tau2' must be >= 0 to use this transformation function."))
    tau2 < eps(Float64) && (tau2 = 0.0)
    return tau2
end

"""
    transf_exp_mode(xi; targs=nothing)

Mode of a log-normal variable, exp(xi - tau2), given an average log effect `xi` and between-study variance `tau2`.

Adapted for Julia from the R function `transf.exp.mode` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (for example, an average log risk ratio).
- `targs`: a `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, a single number, 0 or larger); a single number is also taken as `tau2`. If `tau2` is 0 the plain back-transformation is returned.

# Returns
The modes, with the same shape as `xi`.

# Example
```jldoctest
julia> xi = [-0.7, -0.3];   # made-up average log risk ratios

julia> transf_exp_mode(xi; targs = (tau2 = 0.2,))
2-element Vector{Float64}:
 0.40656965974059917
 0.6065306597126334
```
"""
function transf_exp_mode(xi; targs=nothing)
    tau2 = _tau2mode(targs)
    return _cexp.(_tn.(xi) .- tau2)
end

# sapply(xi, function(x) {if (tau2 == 0) return(zerofun(xi)); ...}) flattened by c()
function _mode_core(xi, targs, zerofun, solve)
    tau2 = _tau2mode(targs)
    x = _asvec(_tn.(xi))
    n = length(x)
    if tau2 == 0
        # R quirk: every element returns the whole vector, sapply builds an n x n matrix, c() flattens it
        return repeat(zerofun.(x), n)
    end
    tau = sqrt(tau2)
    out = Vector{Union{Missing,Float64}}(undef, n)
    for i in 1:n
        xv = ismissing(x[i]) ? NaN : x[i]      # optimize() with an NA objective: values replaced by DBL_MAX
        out[i] = try
            solve(xv, tau)
        catch
            missing
        end
    end
    return out
end

# R's uniroot(f, c(lower, upper))$root: the end-point values are truncated to +-.Machine$double.xmax
# before they reach zeroin2 (the pilot _uniroot passes infinite values through, which changes the path)
function _runiroot(f, lower, upper; tol=eps(Float64)^0.25, maxiter=1000)
    flo = f(lower); fup = f(upper)
    isnan(flo) && error("f.lower = f(lower) is NA")
    isnan(fup) && error("f.upper = f(upper) is NA")
    sign(flo) * sign(fup) <= 0 || error("f() values at end points not of opposite sign")
    tr(x) = max(min(x, floatmax(Float64)), -floatmax(Float64))
    root, iter = _zeroin2(f, lower, upper, tr(flo), tr(fup), tol, maxiter)
    iter < 0 && @warn "_NOT_ converged in $maxiter iterations"
    return root
end

# R's optimize() (Brent_fmin, src/library/stats/src/optimize.c) as compiled on arm64 with clang's default
# -ffp-contract=on: the multiply-adds `a + c*(b-a)`, `eps*|x| + tol3` and `(x-v)*q - (x-w)*r` are fused.
# The pilot _optimize (tetrachoric.jl) rounds them separately, which moves the path by 1 ulp at the first
# step and is visible when the objective is flat at the optimum (e.g. transf.ztor.mode at xi = 0).
function _optimize_fma(f, ax, bx; tol=eps(Float64)^0.25)
    ff(x) = (val = f(x); isfinite(val) ? val : (@warn(isnan(val) ? "NA/NaN replaced by maximum positive value" : "Inf replaced by maximum positive value"); floatmax(Float64)))
    c = (3 - sqrt(5.0)) * 0.5
    epsr = sqrt(eps(Float64))
    a, b = float(ax), float(bx)
    v = fma(c, b - a, a); w = v; x = v
    d = 0.0; e = 0.0
    fx = ff(x); fv = fx; fw = fx
    tol3 = tol / 3
    while true
        xm = (a + b) * 0.5
        tol1 = fma(epsr, abs(x), tol3)
        t2 = tol1 * 2
        abs(x - xm) <= t2 - (b - a) * 0.5 && break
        p = 0.0; q = 0.0; r = 0.0
        if abs(e) > tol1
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = fma(x - v, q, -((x - w) * r))
            q = (q - r) * 2
            if q > 0; p = -p; else; q = -q; end
            r = e
            e = d
        end
        u = 0.0
        if abs(p) >= abs(q * 0.5 * r) || p <= q * (a - x) || p >= q * (b - x)
            e = x < xm ? b - x : a - x
            d = c * e
        else
            d = p / q
            u = x + d
            if u - a < t2 || b - u < t2
                d = tol1
                x >= xm && (d = -d)
            end
        end
        u = abs(d) >= tol1 ? x + d : d > 0 ? x + tol1 : x - tol1
        fu = ff(u)
        if fu <= fx
            u < x ? (b = x) : (a = x)
            v = w; w = x; x = u
            fv = fw; fw = fx; fx = fu
        else
            u < x ? (a = u) : (b = u)
            if fu <= fw || w == x
                v = w; fv = fw
                w = u; fw = fu
            elseif fu <= fv || v == x || v == w
                v = u; fv = fu
            end
        end
    end
    return x
end

_maxopt(dfun, lo, hi) = _optimize_fma(t -> -dfun(t), lo, hi)

"""
    transf_ztor_mode(xi; targs=nothing)

Finds the mode (the most likely value) on the original scale of an atanh-normal variable (correlations), given an average effect `xi` and between-study variance `tau2`. Compare with the median (the plain back-transformation) and the mean (the `_int` version).

Adapted for Julia from the R function `transf.ztor.mode` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: a `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, a single number, 0 or larger); a single number is also taken as `tau2`. If `tau2` is 0 the plain back-transformation is returned.

# Returns
The modes, with the same shape as `xi`. A value is `missing` if no mode could be found.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_ztor_mode(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.2437439331680968
 0.5431594900305101
```
"""
transf_ztor_mode(xi; targs=nothing) =
    _mode_core(xi, targs, transf_ztor,
               (x, tau) -> _maxopt(t -> _tdnorm(_catanh(t), x, tau) / (1 - t^2), -0.9999, 0.9999))
"""
    transf_iarcsin_mode(xi; targs=nothing)

Finds the mode (the most likely value) on the original scale of an arcsine-square-root-normal variable (proportions), given an average effect `xi` and between-study variance `tau2`. Compare with the median (the plain back-transformation) and the mean (the `_int` version).

Adapted for Julia from the R function `transf.iarcsin.mode` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: a `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, a single number, 0 or larger); a single number is also taken as `tau2`. If `tau2` is 0 the plain back-transformation is returned.

# Returns
The modes, with the same shape as `xi`. A value is `missing` if no mode could be found.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_iarcsin_mode(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 6.610696135189609e-5
 6.610696135189609e-5
```
"""
transf_iarcsin_mode(xi; targs=nothing) =
    _mode_core(xi, targs, transf_iarcsin,
               (x, tau) -> _maxopt(t -> _tdnorm(_k_arcsin(t), x, tau) /
                                        (2 * _tsqrt(t * (1 - t)) * (_tpnorm((π / 2 - x) / tau) - _tpnorm(-x / tau))), 0.0, 1.0))
"""
    transf_iprobit_mode(xi; targs=nothing)

Finds the mode (the most likely value) on the original scale of a probit-normal variable (proportions), given an average effect `xi` and between-study variance `tau2`. Compare with the median (the plain back-transformation) and the mean (the `_int` version).

Adapted for Julia from the R function `transf.iprobit.mode` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: a `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, a single number, 0 or larger); a single number is also taken as `tau2`. If `tau2` is 0 the plain back-transformation is returned.

# Returns
The modes, with the same shape as `xi`. A value is `missing` if no mode could be found.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_iprobit_mode(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.5879495650451163
 0.7107486412844551
```
"""
transf_iprobit_mode(xi; targs=nothing) =
    _mode_core(xi, targs, transf_iprobit,
               (x, tau) -> _maxopt(t -> _tdnorm(_tqnorm(t), x, tau) / _tdnorm(_tqnorm(t)), 0.0, 1.0))
"""
    transf_iahw_mode(xi; targs=nothing)

Finds the mode (the most likely value) on the original scale of a `transf_ahw`-normal variable (coefficient alpha), given an average effect `xi` and between-study variance `tau2`. Compare with the median (the plain back-transformation) and the mean (the `_int` version).

Adapted for Julia from the R function `transf.iahw.mode` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: a `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, a single number, 0 or larger); a single number is also taken as `tau2`. If `tau2` is 0 the plain back-transformation is returned.

# Returns
The modes, with the same shape as `xi`. A value is `missing` if no mode could be found.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_iahw_mode(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.9999338930386481
 0.9999338930386481
```
"""
transf_iahw_mode(xi; targs=nothing) =
    _mode_core(xi, targs, transf_iahw,
               (x, tau) -> _maxopt(t -> _tdnorm(_k_ahw(t), x, tau) /
                                        (3 * _tpow(1 - t, 2 / 3) * (_tpnorm((1 - x) / tau) - _tpnorm(-x / tau))), 0.0, 1.0))
"""
    transf_iabt_mode(xi; targs=nothing)

Finds the mode (the most likely value) on the original scale of a `transf_abt`-normal variable (coefficient alpha), given an average effect `xi` and between-study variance `tau2`. Compare with the median (the plain back-transformation) and the mean (the `_int` version).

Adapted for Julia from the R function `transf.iabt.mode` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: a `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, a single number, 0 or larger); a single number is also taken as `tau2`. If `tau2` is 0 the plain back-transformation is returned.

# Returns
The modes, with the same shape as `xi`. A value is `missing` if no mode could be found.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_iabt_mode(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.25917949527427636
 0.4511906165437254
```
"""
transf_iabt_mode(xi; targs=nothing) =
    _mode_core(xi, targs, transf_iabt,
               (x, tau) -> _maxopt(t -> _tdnorm(_k_abt(t), x, tau) / ((1 - t) * _tpnorm(x / tau)), 0.0, 1.0))

# seq(0, 1, length = 10^5) as in seq.default: c(from, from + seq_len(n1-1) * ((to-from)/n1), to)
const _XS_MODE = let n1 = 10^5 - 1
    by = 1.0 / n1
    vcat(0.0, (1:(n1 - 1)) .* by, 1.0)
end

"""
    transf_ilogit_mode(xi; targs=nothing)

Finds the mode (the most likely value) on the original scale of a logit-normal variable (proportions), given an average effect `xi` and between-study variance `tau2`. Compare with the median (the plain back-transformation) and the mean (the `_int` version).

Adapted for Julia from the R function `transf.ilogit.mode` (metafor help page "transf").

# Arguments
- `xi`: a number, `missing`, or an array of values to transform (the average effect on the transformed scale).
- `targs`: a `NamedTuple` or `Dict` with `tau2` (the between-study variance, required, a single number, 0 or larger); a single number is also taken as `tau2`. If `tau2` is 0 the plain back-transformation is returned.

# Returns
The modes, with the same shape as `xi`. A value is `missing` if no mode could be found.

# Example
```jldoctest
julia> xi = [0.2, 0.5];   # made-up average effects

julia> transf_ilogit_mode(xi; targs = (tau2 = 0.1,))
2-element Vector{Union{Missing, Float64}}:
 0.5524278984728233
 0.6284784161311651
```
"""
function transf_ilogit_mode(xi; targs=nothing)
    solve = function (x, tau)
        modefun(t) = tau^2 * (2t - 1) + x - _tqlogis(t)
        ys = modefun.(_XS_MODE)
        codes = Set{Int}()
        for j in 1:(length(ys) - 1)
            d = ys[j + 1] - ys[j]
            push!(codes, isnan(d) ? 2 : (d > 0 ? 1 : (d < 0 ? -1 : 0)))
        end
        length(codes) == 1 || return missing
        return _runiroot(modefun, 0.0, 1.0)
    end
    return _mode_core(xi, targs, transf_ilogit, solve)
end
