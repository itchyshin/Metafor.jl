# SPDX-License-Identifier: GPL-2.0-only (this translation; see the LICENCE line below for the original)
#
# R's nlminb() without bounds, gradient or Hessian: a line-by-line Julia translation of the PORT
# library routine DRMNF (quasi-Newton with a double dogleg trust region, gradient by finite
# differences) and of the nlminb call loop.
#
# Credits and sources
#   * David M. Gay, PORT mathematical subroutine library, AT&T Bell Laboratories (distributed through
#     netlib). The routines translated here (DRMNF, DRMNG, DA7SST, DPARCK, DS7GRD, DD7DOG, DL7UPD,
#     DW7ZBF, DV7DFL and the small DL7* and DV7* kernels) are his. Reference: Gay, D. M. (1990),
#     Usage Summary for Selected Optimization Routines, Computing Science Technical Report 153
#     (CSTR 153), AT&T Bell Laboratories.
#   * The Fortran text is the netlib PORT source as shipped in R 4.6.0
#     (src/library/stats/src/portsrc.f).
#   * The R interface nlminb() is by Douglas Bates and Deepayan Sarkar (src/library/stats/R/nlminb.R).
#   * The C glue (Rf_divset, the nlminb call loop, the trace output, and the BLAS-backed DD7TPR and
#     DV2NRM) is by the R Core Team (src/library/stats/src/port.c).
#
# LICENCE OF THE ORIGINAL PORT CODE: UNRESOLVED. portsrc.f carries no licence header; the netlib
# PORT readme calls these routines "publicly available" but states no redistribution terms. The
# owner of this package approved crediting David M. Gay on 2026-11-30; the licence question itself
# is still open. See NOTICE and PROVENANCE.md.
#
# Target of bitwise agreement: arm64 R 4.6.0 (whose compilers contract a*b+c into one fused
# multiply-add) linked to the reference BLAS (libRblas.0.dylib). ddot and dnrm2 are written in the
# operation order of the reference BLAS (LAPACK 3.12 dnrm2). `fma` is used exactly where the
# compiled code fuses (read from the disassembly of stats.so); no other expression may be
# contracted, so no @fastmath, @simd or muladd is used anywhere in this file. With Apple's vecLib
# BLAS the last bits of R's own results differ, and no pure translation can match that BLAS.
#
# Conventions: Fortran subscripts are kept (1-based); an actual argument V(K) is a view starting
# at K. Reverse communication and the goto structure of the Fortran are kept with labels of the
# same number, so the code can be compared with portsrc.f line by line.

module NlminbDrmnf

using Printf: @printf, @sprintf

export nlminb

# ---------------------------------------------------------------------------------------------
# floating point helpers
# ---------------------------------------------------------------------------------------------
@inline _sqrt(x::Float64) = Core.Intrinsics.sqrt_llvm(x)     # DSQRT: NaN for a negative argument

# FMAXNM (what gfortran emits for DMAX1 on arm64): a NaN operand is ignored
@inline function _fmaxnm(a::Float64, b::Float64)
    isnan(a) && return b
    isnan(b) && return a
    a == b && return signbit(a) ? b : a
    return a > b ? a : b
end

# C pow() of the system math library, as the compiled code calls it (Julia's own ^ can differ in the last
# bit); Julia's ^ is the fallback where that library cannot be opened
const _LIBM = Sys.isapple() ? "libSystem.B.dylib" : Sys.iswindows() ? "ucrtbase" : "libm.so.6"
const _HAVE_LIBM = Ref(false)
__init__() = (_HAVE_LIBM[] = Base.Libc.Libdl.dlopen(_LIBM; throw_error=false) !== nothing; nothing)
@inline _pow(a::Float64, b::Float64) =
    _HAVE_LIBM[] ? ccall((:pow, _LIBM), Float64, (Float64, Float64), a, b) : a^b

# machine constants (DR7MDC through D1MACH)
const _BIG = floatmax(Float64)
const _ETA = floatmin(Float64)
const _MACHEP = eps(Float64)
function dr7mdc(k::Int)
    k == 1 && return _ETA
    k == 2 && return sqrt(256.0 * _ETA) / 16.0
    k == 3 && return _MACHEP
    k == 4 && return sqrt(_MACHEP)
    k == 5 && return sqrt(_BIG / 256.0) * 16.0
    return _BIG
end

const VecF = AbstractVector{Float64}
@inline _at(v::VecF, k::Int) = @view v[k:end]

# ---------------------------------------------------------------------------------------------
# subscripts of iv and v (names as in portsrc.f and port.c)
# ---------------------------------------------------------------------------------------------
# iv
const ALGSAV = 51; const CNVCOD = 55; const COVPRT = 14; const COVREQ = 15; const DG = 37
const DTYPE = 16; const DTYPE0 = 54; const G = 28; const G0 = 48; const HC = 71; const IERR = 75
const INITH = 25; const INITS = 25; const IPIVOT = 76; const IRC = 29; const IVNEED = 3
const KAGQT = 33; const LASTIV = 44; const LASTV = 45; const LMAT = 42; const MLSTGD = 32
const MODE = 35; const MODEL = 5; const MXFCAL = 17; const MXITER = 18; const NEXTIV = 46
const NEXTV = 47; const NFCALL = 6; const NFCOV = 52; const NFGCAL = 7; const NGCALL = 30
const NGCOV = 53; const NITER = 31; const NVDFLT = 50; const NWTSTP = 34; const OLDN = 38
const OUTLEV = 19; const PARPRT = 20; const PARSAV = 49; const PERM = 58; const PRUNIT = 21
const QRTYP = 80; const RADINC = 8; const RDREQ = 57; const RESTOR = 9; const RMAT = 78
const SGIRC = 57; const SOLPRT = 22; const STAGE = 10; const STATPR = 23; const STEP = 40
const STGLIM = 11; const STLSTG = 41; const SWITCH = 12; const TOOBIG = 2; const VNEED = 4
const VSAVE = 60; const X0 = 43; const X0PRT = 24; const XIRC = 13
# v
const AFCTOL = 31; const BIAS = 43; const COSMIN = 47; const DECFAC = 22; const DELTA0 = 44
const DFAC = 41; const DGNORM = 1; const DINIT = 38; const DLTFDC = 42; const DLTFDJ = 43
const DSTNRM = 2; const DSTSAV = 18; const DST0 = 3; const DTINIT = 39; const D0INIT = 40
const EPSLON = 19; const ETA0 = 42; const F = 10; const FDIF = 11; const FLSTGD = 12; const F0 = 13
const FUZZ = 45; const GRDFAC = 45; const GTHG = 44; const GTSLST = 14; const GTSTEP = 4
const INCFAC = 23; const LMAX0 = 35; const LMAXS = 36; const NREDUC = 6; const NWTFAC = 46
const PHMNFC = 20; const PHMXFC = 21; const PLSTGD = 15; const PREDUC = 7; const RADFAC = 16
const RADIUS = 8; const RAD0 = 9; const RDFCMN = 24; const RDFCMX = 25; const RELDX = 17
const RFCTOL = 32; const RLIMIT = 46; const RSPTOL = 49; const SCTOL = 37; const SIGMIN = 50
const STPPAR = 5; const TUNER1 = 26; const TUNER2 = 27; const TUNER3 = 28; const TUNER4 = 29
const TUNER5 = 30; const XCTOL = 33; const XFTOL = 34

# ---------------------------------------------------------------------------------------------
# small kernels (R maps DD7TPR and DV2NRM to the BLAS routines ddot and dnrm2)
# ---------------------------------------------------------------------------------------------
const _MVR = isdefined(parentmodule(@__MODULE__), :MvROrder) ? parentmodule(@__MODULE__).MvROrder : nothing   # absent when this file is included on its own (the unit tests do)
function dd7tpr(p::Int, x::VecF, y::VecF)
    # opt-in prototype (METAFOR_MV_VECLIB=1): vecLib's ddot_, the BLAS the oracle's R loaded
    _MVR !== nothing && _MVR.NL_ON[] && return _MVR.NL_DDOT[](p, x, y)::Float64
    t = 0.0
    for i in 1:p
        t = fma(x[i], y[i], t)
    end
    return t
end

# dnrm2 of the reference BLAS (LAPACK 3.10 and later: Blue's algorithm with three accumulators)
function dv2nrm(n::Int, x::VecF)
    _MVR !== nothing && _MVR.NL_ON[] && return _MVR.NL_DNRM2[](n, x)::Float64
    tsml = 2.0^-511; tbig = 2.0^486; ssml = 2.0^537; sbig = 2.0^-538
    n <= 0 && return 0.0
    notbig = true
    asml = 0.0; amed = 0.0; abig = 0.0
    for i in 1:n
        ax = abs(x[i])
        if ax > tbig
            y = ax * sbig
            abig = fma(y, y, abig)
            notbig = false
        elseif ax < tsml
            if notbig
                y = ax * ssml
                asml = fma(y, y, asml)
            end
        else
            amed = fma(x[i], x[i], amed)     # the compiled code squares x, not abs(x)
        end
    end
    if abig > 0.0
        if amed > 0.0 || isnan(amed)
            abig = abig + (amed * sbig) * sbig
        end
        scl = 1.0 / sbig
        sumsq = abig
    elseif asml > 0.0
        if amed > 0.0 || isnan(amed)
            amed = _sqrt(amed)
            asml = _sqrt(asml) / ssml
            if asml > amed
                ymin = amed; ymax = asml
            else
                ymin = asml; ymax = amed
            end
            scl = 1.0
            sumsq = ymax * ymax * (1.0 + (ymin / ymax) * (ymin / ymax))
        else
            scl = 1.0 / ssml
            sumsq = asml
        end
    else
        scl = 1.0
        sumsq = amed
    end
    return scl * _sqrt(sumsq)
end

function dv7scp!(n::Int, dest::VecF, c::Float64)
    for i in 1:n
        dest[i] = c
    end
    return nothing
end

# memmove in port.c: correct for overlapping source and destination
function dv7cpy!(n::Int, dest::VecF, src::VecF)
    n > 0 && copyto!(dest, 1, src, 1, n)
    return nothing
end

# W = A*X + Y (C loop in port.c, compiled with a fused multiply-add)
function dv2axy!(n::Int, w::VecF, a::Float64, x::VecF, y::VecF)
    for i in 1:n
        w[i] = fma(a, x[i], y[i])
    end
    return nothing
end

function dv7vmp!(n::Int, x::VecF, y::VecF, z::VecF, k::Int)
    if k >= 0
        for i in 1:n
            x[i] = y[i] * z[i]
        end
    else
        for i in 1:n
            x[i] = y[i] / z[i]
        end
    end
    return nothing
end

# X = L**T * Y, L lower triangular stored compactly by rows
function dl7tvm!(n::Int, x::VecF, l::VecF, y::VecF)
    i0 = 0
    for i in 1:n
        yi = y[i]
        x[i] = 0.0
        for j in 1:i
            ij = i0 + j
            x[j] = fma(yi, l[ij], x[j])
        end
        i0 = i0 + i
    end
    return nothing
end

# solve L**T * X = Y
function dl7itv!(n::Int, x::VecF, l::VecF, y::VecF)
    for i in 1:n
        x[i] = y[i]
    end
    np1 = n + 1
    i0 = n * (n + 1) ÷ 2
    for ii in 1:n
        i = np1 - ii
        xi = x[i] / l[i0]
        x[i] = xi
        i <= 1 && return nothing
        i0 = i0 - i
        xi == 0.0 && continue
        im1 = i - 1
        for j in 1:im1
            ij = i0 + j
            x[j] = fma(-xi, l[ij], x[j])
        end
    end
    return nothing
end

# solve L * X = Y
function dl7ivm!(n::Int, x::VecF, l::VecF, y::VecF)
    k = 1
    while k <= n
        y[k] != 0.0 && break
        x[k] = 0.0
        k += 1
    end
    k > n && return nothing
    j = k * (k + 1) ÷ 2
    x[k] = y[k] / l[j]
    k >= n && return nothing
    k = k + 1
    for i in k:n
        t = dd7tpr(i - 1, _at(l, j + 1), x)
        j = j + i
        x[i] = (y[i] - t) / l[j]
    end
    return nothing
end

# X = L * Y
function dl7vml!(n::Int, x::VecF, l::VecF, y::VecF)
    np1 = n + 1
    i0 = n * (n + 1) ÷ 2
    for ii in 1:n
        i = np1 - ii
        i0 = i0 - i
        t = 0.0
        for j in 1:i
            ij = i0 + j
            t = fma(l[ij], y[j], t)
        end
        x[i] = t
    end
    return nothing
end

function drldst(p::Int, d::VecF, x::VecF, x0::VecF)
    emax = 0.0
    xmax = 0.0
    for i in 1:p
        t = abs(d[i] * (x[i] - x0[i]))
        emax < t && (emax = t)
        t = d[i] * (abs(x[i]) + abs(x0[i]))
        xmax < t && (xmax = t)
    end
    r = 0.0
    xmax > 0.0 && (r = emax / xmax)
    return r
end

# ---------------------------------------------------------------------------------------------
# DD7DOG: double dogleg step
# ---------------------------------------------------------------------------------------------
function dd7dog!(dig::VecF, lv::Int, n::Int, nwtstp::VecF, step::VecF, v::VecF)
    nwtnrm = v[DST0]
    rlambd = 1.0
    nwtnrm > 0.0 && (rlambd = v[RADIUS] / nwtnrm)
    gnorm = v[DGNORM]
    ghinvg = 2.0 * v[NREDUC]
    v[GRDFAC] = 0.0
    v[NWTFAC] = 0.0
    if !(rlambd < 1.0)
        # the Newton step is inside the trust region
        v[STPPAR] = 0.0
        v[DSTNRM] = nwtnrm
        v[GTSTEP] = -ghinvg
        v[PREDUC] = v[NREDUC]
        v[NWTFAC] = -1.0
        for i in 1:n
            step[i] = -nwtstp[i]
        end
        return nothing
    end
    v[DSTNRM] = v[RADIUS]
    cfact = gnorm / v[GTHG]
    cfact = cfact * cfact
    cnorm = gnorm * cfact
    relax = fma(-v[BIAS], 1.0 - gnorm * cnorm / ghinvg, 1.0)
    if !(rlambd < relax)
        # step along the Newton direction, between the relaxed and the full Newton step
        v[STPPAR] = 1.0 - (rlambd - relax) / (1.0 - relax)
        t = -rlambd
        v[GTSTEP] = t * ghinvg
        v[PREDUC] = rlambd * fma(-0.5, rlambd, 1.0) * ghinvg
        v[NWTFAC] = t
        for i in 1:n
            step[i] = t * nwtstp[i]
        end
        return nothing
    end
    if !(cnorm < v[RADIUS])
        # the Cauchy step is outside the trust region: scaled Cauchy step
        t = -v[RADIUS] / gnorm
        v[GRDFAC] = t
        v[STPPAR] = 1.0 + cnorm / v[RADIUS]
        v[GTSTEP] = -v[RADIUS] * gnorm
        q = v[GTHG] / gnorm
        q = q * q
        v[PREDUC] = v[RADIUS] * fma(-(0.5 * v[RADIUS]), q, gnorm)
        for i in 1:n
            step[i] = t * dig[i]
        end
        return nothing
    end
    # dogleg step between the Cauchy and the relaxed Newton step
    ctrnwt = cfact * relax * ghinvg / gnorm
    cf2 = cfact * cfact
    t1 = fma(-gnorm, cf2, ctrnwt)
    t2 = fma(-gnorm, cf2, v[RADIUS] * (v[RADIUS] / gnorm))
    t = relax * nwtnrm
    femnsq = fma(t / gnorm, t, -ctrnwt) - t1
    t = t2 / (t1 + _sqrt(fma(t1, t1, femnsq * t2)))
    t1 = (t - 1.0) * cfact
    v[GRDFAC] = t1
    t2 = -t * relax
    v[NWTFAC] = t2
    v[STPPAR] = 2.0 - t
    v[GTSTEP] = fma(t1, gnorm * gnorm, t2 * ghinvg)
    a = t1 * gnorm
    b = fma(0.5, t2, 1.0)
    c = (t2 * b) * ghinvg
    g1 = v[GTHG] * t1
    p = fma(-a, (t2 + 1.0) * gnorm, -c)
    v[PREDUC] = fma(-(g1 * g1), 0.5, p)
    for i in 1:n
        step[i] = fma(t1, dig[i], t2 * nwtstp[i])
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DL7UPD: secant update of a Cholesky factor (Goldfarb's recurrence 3); LPLUS may be L itself
# ---------------------------------------------------------------------------------------------
function dl7upd!(beta::VecF, gamma::VecF, l::VecF, lambda::VecF, lplus::VecF, n::Int, w::VecF, z::VecF)
    nu = 1.0
    eta = 0.0
    if n > 1
        nm1 = n - 1
        s = 0.0
        for i in 1:nm1
            j = n - i
            s = fma(w[j + 1], w[j + 1], s)
            lambda[j] = s
        end
        for j in 1:nm1
            wj = w[j]
            a = fma(z[j], nu, -(eta * wj))
            theta = fma(a, wj, 1.0)
            s = a * lambda[j]
            lj = _sqrt(fma(theta, theta, a * s))
            theta > 0.0 && (lj = -lj)
            lambda[j] = lj
            b = fma(theta, wj, s)
            gamma[j] = b * nu / lj
            beta[j] = fma(-b, eta, a) / lj
            nu = -nu / lj
            eta = -(eta + (a * a) / (theta - lj)) / lj
        end
    end
    lambda[n] = fma(fma(z[n], nu, -(eta * w[n])), w[n], 1.0)
    np1 = n + 1
    jj = n * (n + 1) ÷ 2
    for k in 1:n
        j = np1 - k
        lj = lambda[j]
        ljj = l[jj]
        lplus[jj] = lj * ljj
        wj = w[j]
        w[j] = ljj * wj
        zj = z[j]
        z[j] = ljj * zj
        if k != 1
            bj = beta[j]
            gj = gamma[j]
            ij = jj + j
            jp1 = j + 1
            for i in jp1:n
                lij = l[ij]
                lplus[ij] = fma(gj, z[i], fma(lj, lij, bj * w[i]))
                w[i] = fma(lij, wj, w[i])
                z[i] = fma(lij, zj, z[i])
                ij = ij + i
            end
        end
        jj = jj - j
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DW7ZBF: W and Z for the BFGS update of the Cholesky factor
# ---------------------------------------------------------------------------------------------
function dw7zbf!(l::VecF, n::Int, s::VecF, w::VecF, y::VecF, z::VecF)
    EPS = 0.1
    dl7tvm!(n, w, l, s)
    shs = dd7tpr(n, w, w)
    ys = dd7tpr(n, y, s)
    if !(ys >= EPS * shs)
        theta = (1.0 - EPS) * shs / (shs - ys)
        epsrt = sqrt(EPS)
        cy = theta / (shs * epsrt)
        cs = (1.0 + (theta - 1.0) / epsrt) / shs
    else
        cy = 1.0 / (_sqrt(ys) * _sqrt(shs))
        cs = 1.0 / shs
    end
    dl7ivm!(n, z, l, y)
    for i in 1:n
        z[i] = fma(z[i], cy, -(cs * w[i]))
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DV7DFL: default values of v
# ---------------------------------------------------------------------------------------------
function dv7dfl!(alg::Int, lv::Int, v::VecF)
    machep = dr7mdc(3)
    v[AFCTOL] = 1.0e-20
    machep > 1.0e-10 && (v[AFCTOL] = machep * machep)
    v[DECFAC] = 0.5
    sqteps = dr7mdc(4)
    v[DFAC] = 0.6
    v[DTINIT] = 1.0e-6
    mepcrt = _pow(machep, 1.0 / 3.0)
    v[D0INIT] = 1.0
    v[EPSLON] = 0.1
    v[INCFAC] = 2.0
    v[LMAX0] = 1.0
    v[LMAXS] = 1.0
    v[PHMNFC] = -0.1
    v[PHMXFC] = 0.1
    v[RDFCMN] = 0.1
    v[RDFCMX] = 4.0
    v[RFCTOL] = max(1.0e-10, mepcrt * mepcrt)
    v[SCTOL] = v[RFCTOL]
    v[TUNER1] = 0.1
    v[TUNER2] = 1.0e-4
    v[TUNER3] = 0.75
    v[TUNER4] = 0.5
    v[TUNER5] = 0.75
    v[XCTOL] = sqteps
    v[XFTOL] = 1.0e2 * machep
    if alg == 1
        # regression constants
        v[COSMIN] = max(1.0e-6, 1.0e2 * machep)
        v[DINIT] = 0.0
        v[DELTA0] = sqteps
        v[DLTFDC] = mepcrt
        v[DLTFDJ] = sqteps
        v[FUZZ] = 1.5
        v[RLIMIT] = dr7mdc(5)
        v[RSPTOL] = 1.0e-3
        v[SIGMIN] = 1.0e-4
    else
        # general optimization constants
        v[BIAS] = 0.8
        v[DINIT] = -1.0
        v[ETA0] = 1.0e3 * machep
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DIVSET (Rf_divset in port.c): default iv and v
# ---------------------------------------------------------------------------------------------
const _MINIV = (82, 59, 103, 103)
const _MINV = (98, 71, 101, 85)

function divset!(alg::Int, iv::Vector{Int}, liv::Int, lv::Int, v::VecF)
    PRUNIT <= liv && (iv[PRUNIT] = 0)
    ALGSAV <= liv && (iv[ALGSAV] = alg)
    (alg < 1 || alg > 4) && error("Rf_divset: alg = $alg must be 1, 2, 3, or 4")
    miv = _MINIV[alg]
    if liv < miv
        iv[1] = 15
        return nothing
    end
    mv = _MINV[alg]
    if lv < mv
        iv[1] = 16
        return nothing
    end
    alg1 = (alg - 1) % 2 + 1
    dv7dfl!(alg1, lv, v)
    iv[1] = 12
    alg > 2 && error("algorithms 3 or higher are not supported")
    iv[IVNEED] = 0
    iv[LASTIV] = miv
    iv[LASTV] = mv
    iv[LMAT] = mv + 1
    iv[MXFCAL] = 200
    iv[MXITER] = 150
    iv[OUTLEV] = 0
    iv[PARPRT] = 1
    iv[PERM] = miv + 1
    iv[SOLPRT] = 0
    iv[STATPR] = 0
    iv[VNEED] = 0
    iv[X0PRT] = 1
    if alg1 >= 2
        # general optimization values
        iv[DTYPE] = 0
        iv[INITS] = 1
        iv[NFCOV] = 0
        iv[NGCOV] = 0
        iv[NVDFLT] = 25
        iv[PARSAV] = alg > 2 ? 61 : 47
        v[AFCTOL] = 0.0
    else
        # regression values
        iv[COVPRT] = 3
        iv[COVREQ] = 1
        iv[DTYPE] = 1
        iv[HC] = 0
        iv[IERR] = 0
        iv[INITH] = 0
        iv[IPIVOT] = 0
        iv[NVDFLT] = 32
        iv[VSAVE] = alg > 2 ? 61 : 58
        iv[PARSAV] = iv[VSAVE] + 9
        iv[QRTYP] = 1
        iv[RDREQ] = 3
        iv[RMAT] = 0
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DS7GRD: finite difference gradient by Stewart's scheme (reverse communication)
# returns (fx, irc); alpha, g, w, x are modified in place (w has 6 entries in use)
# ---------------------------------------------------------------------------------------------
function ds7grd!(alpha::VecF, d::VecF, eta0::Float64, fx::Float64, g::VecF, irc::Int, n::Int, w::VecF, x::VecF)
    C2000 = 2.0e3; FOUR = 4.0; HMAX0 = 0.02; HMIN0 = 5.0e1
    ONE = 1.0; P002 = 0.002; THREE = 3.0; TWO = 2.0; ZERO = 0.0
    FH = 3; FX0 = 4; HSAVE = 5; XISAVE = 6
    h = 0.0; i = 0
    afx = 0.0; machep = 0.0; h0 = 0.0; hmin = 0.0; axi = 0.0; axibar = 0.0; gi = 0.0; agi = 0.0
    eta = 0.0; alphai = 0.0; afxeta = 0.0; aai = 0.0; discon = 0.0

    irc < 0 && @goto L140
    irc > 0 && @goto L210
    # fresh start: get machine-dependent constants
    w[1] = dr7mdc(3)
    w[2] = _sqrt(w[1])
    w[FX0] = fx

    # pick the next component of X
    @label L110
    i = abs(irc) + 1
    i > n && @goto L300
    irc = i
    afx = abs(w[FX0])
    machep = w[1]
    h0 = w[2]
    hmin = HMIN0 * machep
    w[XISAVE] = x[i]
    axi = abs(x[i])
    axibar = _fmaxnm(axi, ONE / d[i])
    gi = g[i]
    agi = abs(gi)
    eta = abs(eta0)
    afx > ZERO && (eta = _fmaxnm(eta, agi * axi * machep / afx))
    alphai = alpha[i]
    alphai == ZERO && @goto L170
    (gi == ZERO || fx == ZERO) && @goto L180
    afxeta = afx * eta
    aai = abs(alphai)
    # compute H = Stewart's forward-difference step size
    gi * gi <= afxeta * aai && @goto L120
    h = TWO * _sqrt(afxeta / aai)
    h = h * (ONE - aai * h / fma(h, THREE * aai, FOUR * agi))       # fused in the compiled code
    @goto L130

    @label L120
    h = TWO * _pow(afxeta * agi, ONE / THREE) * _pow(aai, -TWO / THREE)
    h = h * (ONE - TWO * agi / fma(h, THREE * aai, FOUR * agi))     # fused in the compiled code

    # ensure that H is not insignificantly small
    @label L130
    h = _fmaxnm(h, hmin * axibar)
    # use forward difference if the bound on the truncation error is at most 1e-3
    aai * h <= P002 * agi && @goto L160
    # compute H = Stewart's step for a central difference
    discon = C2000 * afxeta
    h = discon / (agi + _sqrt(fma(aai, discon, gi * gi)))           # fused in the compiled code
    h = _fmaxnm(h, hmin * axibar)
    h >= HMAX0 * axibar && (h = axibar * _pow(h0, TWO / THREE))
    irc = -i
    @goto L200

    @label L140
    h = -w[HSAVE]
    i = abs(irc)
    h > ZERO && @goto L150
    w[FH] = fx
    @goto L200

    @label L150
    g[i] = (w[FH] - fx) / (TWO * h)
    x[i] = w[XISAVE]
    @goto L110

    # compute forward differences in various cases
    @label L160
    h >= HMAX0 * axibar && (h = h0 * axibar)
    alphai * gi < ZERO && (h = -h)
    @goto L200

    @label L170
    h = axibar
    @goto L200

    @label L180
    h = h0 * axibar

    @label L200
    x[i] = w[XISAVE] + h
    w[HSAVE] = h
    return fx, irc

    # compute the actual forward difference
    @label L210
    g[irc] = (fx - w[FX0]) / w[HSAVE]
    x[irc] = w[XISAVE]
    @goto L110

    # restore FX and indicate that G has been computed
    @label L300
    fx = w[FX0]
    irc = 0
    return fx, irc
end

# ---------------------------------------------------------------------------------------------
# DPARCK: check iv and v
# ---------------------------------------------------------------------------------------------
const _VM = fill(NaN, 34)       # lower limits (a NaN entry rejects every value, as an unset entry would not be used)
const _VX = fill(NaN, 34)       # upper limits
let
    for (k, val) in ((1, 1.0e-3), (2, -0.99), (3, 1.0e-3), (4, 1.0e-2), (5, 1.2), (6, 1.0e-2), (7, 1.2),
                     (8, 0.0), (9, 0.0), (10, 1.0e-3), (11, -1.0), (13, 0.0), (15, 0.0), (16, 0.0),
                     (19, 0.0), (20, -10.0), (21, 0.0), (22, 0.0), (23, 0.0), (27, 1.01), (28, 1.0e10),
                     (30, 0.0), (31, 0.0), (32, 0.0), (34, 0.0))
        _VM[k] = val
    end
    for (k, val) in ((1, 0.9), (2, -1.0e-3), (3, 1.0e1), (4, 0.8), (5, 1.0e2), (6, 0.8), (7, 1.0e2),
                     (8, 0.5), (9, 0.5), (10, 1.0), (11, 1.0), (14, 0.1), (15, 1.0), (16, 1.0), (19, 1.0),
                     (23, 1.0), (24, 1.0), (25, 1.0), (26, 1.0), (27, 1.0e10), (29, 1.0), (31, 1.0),
                     (32, 1.0), (33, 1.0), (34, 1.0))
        _VX[k] = val
    end
    tiny = dr7mdc(1); machep = dr7mdc(3); big = dr7mdc(6)
    _VM[12] = machep; _VX[12] = big; _VX[13] = big; _VM[14] = machep; _VM[17] = tiny; _VX[17] = big
    _VM[18] = tiny; _VX[18] = big; _VX[20] = big; _VX[21] = big; _VX[22] = big; _VM[24] = machep
    _VM[25] = machep; _VM[26] = machep; _VX[28] = dr7mdc(5); _VM[29] = machep; _VX[30] = big
    _VM[33] = machep
end

function dparck!(alg::Int, d::VecF, iv::Vector{Int}, liv::Int, lv::Int, n::Int, v::VecF)
    IJMP = 33
    JLIM = (0, 24, 0, 24)
    NDFLT = (32, 25, 32, 25)
    pu = 0
    PRUNIT <= liv && (pu = iv[PRUNIT])
    if ALGSAV <= liv && alg != iv[ALGSAV]
        iv[1] = 67
        return nothing
    end
    # label 20
    if alg < 1 || alg > 4
        iv[1] = 67                                  # label 340
        return nothing
    end
    miv1 = _MINIV[alg]
    if iv[1] == 15                                  # label 360
        LASTIV <= liv && (iv[LASTIV] = miv1)
        LASTV <= liv && (iv[LASTV] = 0)
        return nothing
    end
    alg1 = (alg - 1) % 2 + 1
    iv[1] == 0 && divset!(alg, iv, liv, lv, v)
    iv1 = iv[1]
    miv2 = 0
    if iv1 == 13 || iv1 == 12
        PERM <= liv && (miv1 = max(miv1, iv[PERM] - 1))
        IVNEED <= liv && (miv2 = miv1 + max(iv[IVNEED], 0))
        LASTIV <= liv && (iv[LASTIV] = miv2)
        if liv < miv1
            iv[1] = 15                              # label 300
            return nothing
        end
        iv[IVNEED] = 0
        iv[LASTV] = max(iv[VNEED], 0) + iv[LMAT] - 1
        iv[VNEED] = 0
        if liv < miv2
            iv[1] = 15                              # label 300
            return nothing
        end
        if lv < iv[LASTV]
            iv[1] = 16                              # label 320
            return nothing
        end
    end
    # label 30
    if 12 <= iv1 <= 14
        if n < 1
            iv[1] = 81
            return nothing
        end
        iv1 != 14 && (iv[NEXTIV] = iv[PERM])        # label 50
        iv1 != 14 && (iv[NEXTV] = iv[LMAT])
        iv1 == 13 && return nothing
        k = iv[PARSAV] - EPSLON
        dv7dfl!(alg1, lv - k, _at(v, k + 1))
        iv[DTYPE0] = 2 - alg1
        iv[OLDN] = n
    else
        # label 60
        if n != iv[OLDN]
            iv[1] = 17
            return nothing
        end
        if !(iv1 <= 11 && iv1 >= 1)                 # label 80
            iv[1] = 80
            return nothing
        end
    end
    # label 110
    iv1 == 14 && (iv1 = 12)
    m = 0                                           # label 120
    i = 1
    j = JLIM[alg1]
    k = EPSLON
    ndfalt = NDFLT[alg1]
    for _ in 1:ndfalt
        vk = v[k]
        if !(vk >= _VM[i] && vk <= _VX[i])
            m = k
        end
        k = k + 1
        i = i + 1
        i == j && (i = IJMP)
    end
    if iv[NVDFLT] != ndfalt
        iv[1] = 51
        return nothing
    end
    # label 170
    if !((iv[DTYPE] > 0 || v[DINIT] > 0.0) && iv1 == 12)
        for ii in 1:n
            d[ii] > 0.0 && continue
            m = 18
        end
    end
    # label 200
    if m != 0
        iv[1] = m
        return nothing
    end
    # label 210
    (pu == 0 || iv[PARPRT] == 0) && return nothing
    # Labels 230 to 290 compare the settings with the saved defaults (for printing only, which the R
    # sources removed) and save them. pu is IV(PRUNIT), which divset sets to 0, so this is not reached.
    iv[DTYPE0] = iv[DTYPE]
    parsv1 = iv[PARSAV]
    dv7cpy!(iv[NVDFLT], _at(v, parsv1), _at(v, EPSLON))
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DA7SST: assess a candidate step
# ---------------------------------------------------------------------------------------------
function da7sst!(iv::Vector{Int}, liv::Int, lv::Int, v::VecF)
    HALF = 0.5; ONE = 1.0; ONEP2 = 1.2; TWO = 2.0; ZERO = 0.0
    emax = 0.0; emaxs = 0.0; gts = 0.0; xmax = 0.0
    nfc = iv[NFCALL]
    iv[SWITCH] = 0
    iv[RESTOR] = 0
    rfac1 = ONE
    goodx = true
    i = iv[IRC]
    if i >= 1 && i <= 12
        i == 1 && @goto L20
        i == 2 && @goto L30
        (i == 3 || i == 4) && @goto L10
        i == 5 && @goto L40
        i == 6 && @goto L280
        (7 <= i <= 11) && @goto L220
        @goto L170
    end
    iv[IRC] = 13
    return nothing

    # initialize for a new iteration
    @label L10
    iv[STAGE] = 1
    iv[RADINC] = 0
    v[FLSTGD] = v[F0]
    iv[TOOBIG] == 0 && @goto L110
    iv[STAGE] = -1
    iv[XIRC] = i
    @goto L60

    # step was recomputed with a new model or a smaller radius: first decide which
    @label L20
    iv[MODEL] != iv[MLSTGD] && @goto L30
    # old model retained, smaller radius tried: do not consider any more new models this iteration
    iv[STAGE] = iv[STGLIM]
    iv[RADINC] = -1
    @goto L110

    # a new model is being tried: decide whether to keep it
    @label L30
    iv[STAGE] = iv[STAGE] + 1

    # now we add the possibility that the step was recomputed with the same model, perhaps
    # because of an oversized step
    @label L40
    iv[STAGE] > 0 && @goto L50
    # step was recomputed because it was too big
    iv[TOOBIG] != 0 && @goto L60
    # restore IV(STAGE) and pick up where we left off
    iv[STAGE] = -iv[STAGE]
    i = iv[XIRC]
    i == 1 && @goto L20
    i == 2 && @goto L30
    (i == 3 || i == 4) && @goto L110
    i == 5 && @goto L70
    # no case selected: fall through to label 50

    @label L50
    iv[TOOBIG] == 0 && @goto L70
    # handle oversize step
    iv[TOOBIG] = 0
    iv[RADINC] > 0 && @goto L80
    iv[STAGE] = -iv[STAGE]
    iv[XIRC] = iv[IRC]

    @label L60
    iv[TOOBIG] = 0
    v[RADFAC] = v[DECFAC]
    iv[RADINC] = iv[RADINC] - 1
    iv[IRC] = 5
    iv[RESTOR] = 1
    v[F] = v[FLSTGD]
    return nothing

    @label L70
    v[F] < v[FLSTGD] && @goto L110
    # the new step is a loser: restore the old model
    iv[MODEL] == iv[MLSTGD] && @goto L80
    iv[MODEL] = iv[MLSTGD]
    iv[SWITCH] = 1

    # restore the step etc. only if a previous step decreased V(F)
    @label L80
    v[FLSTGD] >= v[F0] && @goto L110
    if iv[STAGE] < iv[STGLIM]
        goodx = false
    elseif nfc < iv[NFGCAL] + iv[STGLIM] + 2
        goodx = false
    elseif iv[SWITCH] != 0
        goodx = false
    end
    iv[RESTOR] = 3
    v[F] = v[FLSTGD]
    v[PREDUC] = v[PLSTGD]
    v[GTSTEP] = v[GTSLST]
    iv[SWITCH] == 0 && (rfac1 = v[DSTNRM] / v[DSTSAV])
    v[DSTNRM] = v[DSTSAV]
    if goodx
        # accept the previous F-decreasing step unless X-convergence is likely
        v[FDIF] = v[F0] - v[F]
        iv[IRC] = 4
        v[RADFAC] = rfac1
        return nothing
    end
    nfc = iv[NFGCAL]

    @label L110
    v[FDIF] = v[F0] - v[F]
    v[FDIF] > v[TUNER2] * v[PREDUC] && @goto L140
    iv[RADINC] > 0 && @goto L140
    # no (or only a trivial) function decrease: try a new model or a smaller radius
    v[F] < v[F0] && @goto L120
    iv[MLSTGD] = iv[MODEL]
    v[FLSTGD] = v[F]
    v[F] = v[F0]
    iv[RESTOR] = 1
    @goto L130

    @label L120
    iv[NFGCAL] = nfc

    @label L130
    iv[IRC] = 1
    iv[STAGE] < iv[STGLIM] && @goto L160
    iv[IRC] = 5
    iv[RADINC] = iv[RADINC] - 1
    @goto L160

    # nontrivial function decrease achieved
    @label L140
    iv[NFGCAL] = nfc
    rfac1 = ONE
    v[DSTSAV] = v[DSTNRM]
    v[FDIF] > v[PREDUC] * v[TUNER1] && @goto L190
    # decrease was much less than predicted: either change models or accept the step with a
    # decreased radius
    iv[STAGE] >= iv[STGLIM] && @goto L150
    # consider switching models
    iv[IRC] = 2
    @goto L160

    # accept the step with a decreased radius
    @label L150
    iv[IRC] = 4

    # set V(RADFAC) to Fletcher's decrease factor
    @label L160
    iv[XIRC] = iv[IRC]
    emax = v[GTSTEP] + v[FDIF]
    v[RADFAC] = HALF * rfac1
    emax < v[GTSTEP] && (v[RADFAC] = rfac1 * _fmaxnm(v[RDFCMN], HALF * v[GTSTEP] / emax))

    # do the false convergence test
    @label L170
    v[RELDX] <= v[XFTOL] && @goto L180
    iv[IRC] = iv[XIRC]
    v[F] < v[F0] && @goto L200
    @goto L230

    @label L180
    iv[IRC] = 12
    @goto L240

    # handle a good function decrease
    @label L190
    v[FDIF] < (-v[TUNER3] * v[GTSTEP]) && @goto L210
    # increasing the radius looks worthwhile: see if we just recomputed the step with a decreased
    # radius or restored the step after recomputing it with a larger radius
    iv[RADINC] < 0 && @goto L210
    iv[RESTOR] == 1 && @goto L210
    iv[RESTOR] == 3 && @goto L210
    # we did not: try a longer step unless this was a Newton step
    v[RADFAC] = v[RDFCMX]
    gts = v[GTSTEP]
    v[FDIF] < (HALF / v[RADFAC] - ONE) * gts && (v[RADFAC] = _fmaxnm(v[INCFAC], HALF * gts / (gts + v[FDIF])))
    iv[IRC] = 4
    v[STPPAR] == ZERO && @goto L230
    (v[DST0] >= ZERO && (v[DST0] < TWO * v[DSTNRM] || v[NREDUC] < ONEP2 * v[FDIF])) && @goto L230
    # step was not a Newton step: recompute it with a larger radius
    iv[IRC] = 5
    iv[RADINC] = iv[RADINC] + 1

    # save values corresponding to the good step
    @label L200
    v[FLSTGD] = v[F]
    iv[MLSTGD] = iv[MODEL]
    iv[RESTOR] == 0 && (iv[RESTOR] = 2)
    v[DSTSAV] = v[DSTNRM]
    iv[NFGCAL] = nfc
    v[PLSTGD] = v[PREDUC]
    v[GTSLST] = v[GTSTEP]
    @goto L230

    # accept the step with the radius unchanged
    @label L210
    v[RADFAC] = ONE
    iv[IRC] = 3
    @goto L230

    # come here for a restart after convergence
    @label L220
    iv[IRC] = iv[XIRC]
    v[DSTSAV] >= ZERO && @goto L240
    iv[IRC] = 12
    @goto L240

    # perform the convergence tests
    @label L230
    iv[XIRC] = iv[IRC]

    @label L240
    (iv[RESTOR] == 1 && v[FLSTGD] < v[F0]) && (iv[RESTOR] = 3)
    abs(v[F]) < v[AFCTOL] && (iv[IRC] = 10)
    HALF * v[FDIF] > v[PREDUC] && return nothing
    emax = v[RFCTOL] * abs(v[F0])
    emaxs = v[SCTOL] * abs(v[F0])
    (v[PREDUC] <= emaxs && (v[DSTNRM] > v[LMAXS] || v[STPPAR] == ZERO)) && (iv[IRC] = 11)
    v[DST0] < ZERO && @goto L250
    i = 0
    ((v[NREDUC] > ZERO && v[NREDUC] <= emax) || (v[NREDUC] == ZERO && v[PREDUC] == ZERO)) && (i = 2)
    (v[STPPAR] == ZERO && v[RELDX] <= v[XCTOL] && goodx) && (i = i + 1)
    i > 0 && (iv[IRC] = i + 6)

    # consider recomputing the step of length V(LMAXS) for the singular convergence test
    @label L250
    (iv[IRC] > 5 && iv[IRC] != 12) && return nothing
    v[STPPAR] == ZERO && return nothing
    v[DSTNRM] > v[LMAXS] && @goto L260
    v[PREDUC] >= emaxs && return nothing
    v[DST0] <= ZERO && @goto L270
    HALF * v[DST0] <= v[LMAXS] && return nothing
    @goto L270

    @label L260
    HALF * v[DSTNRM] <= v[LMAXS] && return nothing
    xmax = v[LMAXS] / v[DSTNRM]
    xmax * (TWO - xmax) * v[PREDUC] >= emaxs && return nothing

    @label L270
    v[NREDUC] < ZERO && @goto L290
    # recompute V(PREDUC) for use in the singular convergence test
    v[GTSLST] = v[GTSTEP]
    v[DSTSAV] = v[DSTNRM]
    iv[IRC] == 12 && (v[DSTSAV] = -v[DSTSAV])
    v[PLSTGD] = v[PREDUC]
    i = iv[RESTOR]
    iv[RESTOR] = 2
    i == 3 && (iv[RESTOR] = 0)
    iv[IRC] = 6
    return nothing

    # perform the singular convergence test with the recomputed V(PREDUC)
    @label L280
    v[GTSTEP] = v[GTSLST]
    v[DSTNRM] = abs(v[DSTSAV])
    iv[IRC] = iv[XIRC]
    v[DSTSAV] <= ZERO && (iv[IRC] = 12)
    v[NREDUC] = -v[PREDUC]
    v[PREDUC] = v[PLSTGD]
    iv[RESTOR] = 3

    @label L290
    -v[NREDUC] <= v[SCTOL] * abs(v[F0]) && (iv[IRC] = 11)
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DITSUM (the trace output of the R sources, port.c)
# ---------------------------------------------------------------------------------------------
function ditsum(io::IO, iv::Vector{Int}, v::VecF, x::VecF, n::Int)
    outlev = iv[OUTLEV]
    outlev == 0 && return nothing
    niter = iv[NITER]
    if rem(niter, outlev) == 0
        @printf(io, "%3d:%#14.8g:", niter, v[F])
        for i in 1:n
            @printf(io, " %#8g", x[i])
        end
        print(io, "\n")
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DRMNG: quasi-Newton minimiser with a supplied gradient (reverse communication)
# ---------------------------------------------------------------------------------------------
function drmng!(d::VecF, fx::Float64, g::VecF, iv::Vector{Int}, liv::Int, lv::Int, n::Int, v::VecF, x::VecF, io::IO)
    HALF = 0.5; NEGONE = -1.0; ONE = 1.0; ONEP2 = 1.2; ZERO = 0.0
    rstrst = 0; k = 0; l = 0; dg1 = 0; g01 = 0; x01 = 0; step1 = 0; nwtst1 = 0; lstgst = 0; temp1 = 0
    w = 0; z = 0; t = 0.0

    i = iv[1]
    i == 1 && @goto L50
    i == 2 && @goto L60
    # check validity of iv and v input values
    iv[1] == 0 && divset!(2, iv, liv, lv, v)
    (iv[1] == 12 || iv[1] == 13) && (iv[VNEED] = iv[VNEED] + n * (n + 13) ÷ 2)
    dparck!(2, d, iv, liv, lv, n, v)
    i = iv[1] - 2
    i > 12 && return nothing
    (1 <= i <= 6) && @goto L190
    (i == 7 || i == 9) && @goto L120
    i == 8 && @goto L90
    i == 12 && @goto L20
    # cases 10 and 11, and no case selected: label 10

    # storage allocation
    @label L10
    l = iv[LMAT]
    iv[X0] = l + n * (n + 1) ÷ 2
    iv[STEP] = iv[X0] + n
    iv[STLSTG] = iv[STEP] + n
    iv[G0] = iv[STLSTG] + n
    iv[NWTSTP] = iv[G0] + n
    iv[DG] = iv[NWTSTP] + n
    iv[NEXTV] = iv[DG] + n
    iv[1] != 13 && @goto L20
    iv[1] = 14
    return nothing

    # initialization
    @label L20
    iv[NITER] = 0
    iv[NFCALL] = 1
    iv[NGCALL] = 1
    iv[NFGCAL] = 1
    iv[MODE] = -1
    iv[MODEL] = 1
    iv[STGLIM] = 1
    iv[TOOBIG] = 0
    iv[CNVCOD] = 0
    iv[RADINC] = 0
    v[RAD0] = ZERO
    v[DINIT] >= ZERO && dv7scp!(n, d, v[DINIT])
    iv[INITH] != 1 && @goto L40
    # set the initial Hessian approximation to diag(D)**-2
    l = iv[LMAT]
    dv7scp!(n * (n + 1) ÷ 2, _at(v, l), ZERO)
    k = l - 1
    for ii in 1:n
        k = k + ii
        t = d[ii]
        t <= ZERO && (t = ONE)
        v[k] = t
    end

    # compute the initial function value
    @label L40
    iv[1] = 1
    return nothing

    @label L50
    v[F] = fx
    iv[MODE] >= 0 && @goto L190
    v[F0] = fx
    iv[1] = 2
    iv[TOOBIG] == 0 && return nothing
    iv[1] = 63
    @goto L350

    # make sure the gradient could be computed
    @label L60
    iv[TOOBIG] == 0 && @goto L70
    iv[1] = 65
    @goto L350

    @label L70
    dg1 = iv[DG]
    dv7vmp!(n, _at(v, dg1), g, d, -1)
    v[DGNORM] = dv2nrm(n, _at(v, dg1))
    iv[CNVCOD] != 0 && @goto L340
    iv[MODE] == 0 && @goto L300
    # allow the first step to have scaled 2-norm at most V(LMAX0)
    v[RADIUS] = v[LMAX0]
    iv[MODE] = 0

    # main loop: print the iteration summary and check the iteration limit
    @label L80
    ditsum(io, iv, v, x, n)

    @label L90
    k = iv[NITER]
    k < iv[MXITER] && @goto L100
    iv[1] = 10
    @goto L350

    # update the radius
    @label L100
    iv[NITER] = k + 1
    k > 0 && (v[RADIUS] = v[RADFAC] * v[DSTNRM])
    # initialize for the start of the next iteration
    g01 = iv[G0]
    x01 = iv[X0]
    v[F0] = v[F]
    iv[IRC] = 4
    iv[KAGQT] = -1
    # copy X to X0 and G to G0
    dv7cpy!(n, _at(v, x01), x)
    dv7cpy!(n, _at(v, g01), g)

    # check STOPX (the constant .FALSE. in the R sources) and the function evaluation limit
    @label L110
    @goto L130

    # come here when restarting after function evaluation limit or STOPX
    @label L120
    v[F] >= v[F0] && @goto L130
    v[RADFAC] = ONE
    k = iv[NITER]
    @goto L100

    @label L130
    iv[NFCALL] < iv[MXFCAL] && @goto L150
    iv[1] = 9

    @label L140
    v[F] >= v[F0] && @goto L350
    # in case of STOPX or the function evaluation limit with an improved V(F), evaluate the
    # gradient at X
    iv[CNVCOD] = iv[1]
    @goto L290

    # compute the candidate step
    @label L150
    step1 = iv[STEP]
    dg1 = iv[DG]
    nwtst1 = iv[NWTSTP]
    iv[KAGQT] >= 0 && @goto L160
    l = iv[LMAT]
    dl7ivm!(n, _at(v, nwtst1), _at(v, l), g)
    v[NREDUC] = HALF * dd7tpr(n, _at(v, nwtst1), _at(v, nwtst1))
    dl7itv!(n, _at(v, nwtst1), _at(v, l), _at(v, nwtst1))
    dv7vmp!(n, _at(v, step1), _at(v, nwtst1), d, 1)
    v[DST0] = dv2nrm(n, _at(v, step1))
    dv7vmp!(n, _at(v, dg1), _at(v, dg1), d, -1)
    dl7tvm!(n, _at(v, step1), _at(v, l), _at(v, dg1))
    v[GTHG] = dv2nrm(n, _at(v, step1))
    iv[KAGQT] = 0

    @label L160
    dd7dog!(_at(v, dg1), lv, n, _at(v, nwtst1), _at(v, step1), v)
    iv[IRC] != 6 && @goto L170
    iv[RESTOR] != 2 && @goto L190
    rstrst = 2
    @goto L200

    # check whether evaluating F(X0 + STEP) looks worthwhile
    @label L170
    iv[TOOBIG] = 0
    v[DSTNRM] <= ZERO && @goto L190
    iv[IRC] != 5 && @goto L180
    v[RADFAC] <= ONE && @goto L180
    v[PREDUC] > ONEP2 * v[FDIF] && @goto L180
    iv[RESTOR] != 2 && @goto L190
    rstrst = 0
    @goto L200

    # compute F(X0 + STEP)
    @label L180
    x01 = iv[X0]
    step1 = iv[STEP]
    dv2axy!(n, x, ONE, _at(v, step1), _at(v, x01))
    iv[NFCALL] = iv[NFCALL] + 1
    iv[1] = 1
    return nothing

    # assess the candidate step
    @label L190
    rstrst = 3

    @label L200
    x01 = iv[X0]
    v[RELDX] = drldst(n, d, x, _at(v, x01))
    da7sst!(iv, liv, lv, v)
    step1 = iv[STEP]
    lstgst = iv[STLSTG]
    i = iv[RESTOR] + 1
    i == 1 && @goto L240
    i == 2 && @goto L210
    i == 3 && @goto L220
    i == 4 && @goto L230
    # no case selected: label 210

    @label L210
    dv7cpy!(n, x, _at(v, x01))
    @goto L240

    @label L220
    dv7cpy!(n, _at(v, lstgst), _at(v, step1))
    @goto L240

    @label L230
    dv7cpy!(n, _at(v, step1), _at(v, lstgst))
    dv2axy!(n, x, ONE, _at(v, step1), _at(v, x01))
    v[RELDX] = drldst(n, d, x, _at(v, x01))
    iv[RESTOR] = rstrst

    @label L240
    k = iv[IRC]
    (k == 1 || k == 5) && @goto L250
    (2 <= k <= 4) && @goto L280
    k == 6 && @goto L260
    (7 <= k <= 12) && @goto L270
    k == 13 && @goto L330
    k == 14 && @goto L300
    # no case selected: label 250

    # recompute the step with a changed radius
    @label L250
    v[RADIUS] = v[RADFAC] * v[DSTNRM]
    @goto L110

    # compute a step of length V(LMAXS) for the singular convergence test
    @label L260
    v[RADIUS] = v[LMAXS]
    @goto L150

    # convergence or false convergence
    @label L270
    iv[CNVCOD] = k - 4
    v[F] >= v[F0] && @goto L340
    iv[XIRC] == 14 && @goto L340
    iv[XIRC] = 14

    # process an acceptable step
    @label L280
    iv[IRC] != 3 && @goto L290
    step1 = iv[STEP]
    temp1 = iv[STLSTG]
    # set TEMP1 = Hessian * STEP for use in the gradient tests
    l = iv[LMAT]
    dl7tvm!(n, _at(v, temp1), _at(v, l), _at(v, step1))
    dl7vml!(n, _at(v, temp1), _at(v, l), _at(v, temp1))

    # compute the gradient
    @label L290
    iv[NGCALL] = iv[NGCALL] + 1
    iv[1] = 2
    return nothing

    # initializations: G0 = G - G0, etc.
    @label L300
    g01 = iv[G0]
    dv2axy!(n, _at(v, g01), NEGONE, _at(v, g01), g)
    step1 = iv[STEP]
    temp1 = iv[STLSTG]
    iv[IRC] != 3 && @goto L320
    # set V(RADFAC) by the gradient tests: TEMP1 = DIAG(D)**-1 * (Hessian*STEP + (G(X0) - G(X)))
    dv2axy!(n, _at(v, temp1), NEGONE, _at(v, g01), _at(v, temp1))
    dv7vmp!(n, _at(v, temp1), _at(v, temp1), d, -1)
    # do the gradient tests
    dv2nrm(n, _at(v, temp1)) <= v[DGNORM] * v[TUNER4] && @goto L310
    dd7tpr(n, g, _at(v, step1)) >= v[GTSTEP] * v[TUNER5] && @goto L320

    @label L310
    v[RADFAC] = v[INCFAC]

    # update H, loop
    @label L320
    w = iv[NWTSTP]
    z = iv[X0]
    l = iv[LMAT]
    dw7zbf!(_at(v, l), n, _at(v, step1), _at(v, w), _at(v, g01), _at(v, z))
    # use the N-vectors starting at V(STEP1) and V(G01) for scratch
    dl7upd!(_at(v, temp1), _at(v, step1), _at(v, l), _at(v, g01), _at(v, l), n, _at(v, w), _at(v, z))
    iv[1] = 2
    @goto L80

    # misc. details: bad parameters to ASSESS
    @label L330
    iv[1] = 64
    @goto L350

    # print the summary of the final iteration and other requested items
    @label L340
    iv[1] = iv[CNVCOD]
    iv[CNVCOD] = 0

    @label L350
    ditsum(io, iv, v, x, n)
    return nothing
end

# ---------------------------------------------------------------------------------------------
# DRMNF: quasi-Newton minimiser, gradient by finite differences (reverse communication)
# returns fx (the caller's objective value, which DS7GRD may restore)
# ---------------------------------------------------------------------------------------------
function drmnf!(d::VecF, fx::Float64, iv::Vector{Int}, liv::Int, lv::Int, n::Int, v::VecF, x::VecF, io::IO)
    g1 = 0; j = 0; k = 0; alpha = 0; w = 0; irc = 0
    iv1 = iv[1]
    iv1 == 1 && @goto L10
    iv1 == 2 && @goto L50
    iv[1] == 0 && divset!(2, iv, liv, lv, v)
    iv1 = iv[1]
    (iv1 == 12 || iv1 == 13) && (iv[VNEED] = iv[VNEED] + 2 * n + 6)
    iv1 == 14 && @goto L10
    (iv1 > 2 && iv1 < 12) && @goto L10
    g1 = 1
    iv1 == 12 && (iv[1] = 13)
    @goto L20

    @label L10
    g1 = iv[G]

    @label L20
    drmng!(d, fx, _at(v, g1), iv, liv, lv, n, v, x, io)
    iv[1] < 2 && return fx
    iv[1] > 2 && @goto L70
    # compute the gradient
    iv[NITER] == 0 && dv7scp!(n, _at(v, g1), 0.0)
    j = iv[LMAT]
    k = g1 - n
    for i in 1:n
        v[k] = dd7tpr(i, _at(v, j), _at(v, j))
        k = k + 1
        j = j + i
    end
    # undo the increment of IV(NGCALL) done by DRMNG
    iv[NGCALL] = iv[NGCALL] - 1
    # store the return code from DS7GRD in IV(SGIRC)
    iv[SGIRC] = 0
    # X may have been restored: copy back FX
    fx = v[F]
    @goto L60

    # gradient loop
    @label L50
    iv[TOOBIG] != 0 && @goto L10

    @label L60
    g1 = iv[G]
    alpha = g1 - n
    w = alpha - 6
    fx, irc = ds7grd!(_at(v, alpha), d, v[ETA0], fx, _at(v, g1), iv[SGIRC], n, _at(v, w), x)
    iv[SGIRC] = irc
    iv[SGIRC] == 0 && @goto L10
    iv[NGCALL] = iv[NGCALL] + 1
    return fx

    @label L70
    iv[1] != 14 && return fx
    # storage allocation
    iv[G] = iv[NEXTV] + n + 6
    iv[NEXTV] = iv[G] + n
    iv1 != 13 && @goto L10
    return fx
end

# ---------------------------------------------------------------------------------------------
# R level: nlminb() without gradient, Hessian or bounds (stats/R/nlminb.R and the call loop of port.c)
# ---------------------------------------------------------------------------------------------
# names(port_cpos) of nlminb.R with their positions; the first four are integer controls (iv), the rest go to v
const _CPOS = (("eval.max", 17), ("iter.max", 18), ("trace", 19), ("maxiter", 18), ("abs.tol", 31),
               ("rel.tol", 32), ("x.tol", 33), ("xf.tol", 34), ("step.min", 35), ("step.max", 36),
               ("sing.tol", 37), ("scale.init", 38), ("diff.g", 42))

const _MSG = Dict{Int,String}(
    3 => "X-convergence (3)", 4 => "relative convergence (4)",
    5 => "both X-convergence and relative convergence (5)", 6 => "absolute function convergence (6)",
    7 => "singular convergence (7)", 8 => "false convergence (8)",
    9 => "function evaluation limit reached without convergence (9)",
    10 => "iteration limit reached without convergence (10)",
    14 => "storage only has been allocated (14)", 15 => "LIV too small (15)", 16 => "LV too small (16)",
    63 => "fn cannot be computed at initial par (63)", 65 => "gr cannot be computed at initial par (65)",
    300 => "initial par violates constraints")

# R's pmatch(names, table): exact matches first, then unique partial matches; 0 for no match
function _pmatch(names::Vector{String}, table)
    res = zeros(Int, length(names))
    used = falses(length(table))
    for (i, nm) in enumerate(names)
        nm == "" && continue
        for (j, t) in enumerate(table)
            if !used[j] && t == nm
                res[i] = j; used[j] = true
                break
            end
        end
    end
    for (i, nm) in enumerate(names)
        (res[i] != 0 || nm == "") && continue
        cand = [j for (j, t) in enumerate(table) if !used[j] && startswith(t, nm)]
        if length(cand) == 1
            res[i] = cand[1]; used[cand[1]] = true
        end
    end
    return res
end

# the message component of R's nlminb() value (a vector of two strings where R also returns two)
function _message_for(iv1::Int, v::VecF)
    if 19 <= iv1 <= 43
        hits = [nm for (nm, pos) in _CPOS if pos == iv1]
        if !isempty(hits)
            msgs = [@sprintf("'control' component '%s' = %g, is out of range", nm, v[iv1]) for nm in hits]
            return length(msgs) > 1 ? msgs : msgs[1]
        end
        return @sprintf("V[IV[1]] = V[%d] = %g is out of range (see PORT docu.)", iv1, v[iv1])
    end
    return get(_MSG, iv1, @sprintf("See PORT documentation.  Code (%d)", iv1))
end

# R's warning for control names nlminb() does not know. R picks singular or plural with ngettext(length(nap), ...) where
# `nap` has one entry per control element (known or not), so one unknown name among two control elements already reads
# "elements"; only a control list of length one gives "element".
function _unrecognized_control_msg(nms::AbstractVector{<:AbstractString})
    pos = _pmatch(String[String(n) for n in nms], [c[1] for c in _CPOS])
    bad = String[String(n) for (n, p) in zip(nms, pos) if p == 0]
    isempty(bad) && return nothing
    return (length(nms) == 1 ? "unrecognized control element named " : "unrecognized control elements named ") *
           join(["‘" * b * "’" for b in bad], ", ") * " ignored"
end

# what nlminb.R does before the call loop: iv, v, d and the control list
function _setup(start, scale, control)
    par = collect(Float64, start)
    n = length(par)
    n < 1 && throw(ArgumentError("'d' must be a nonempty numeric (double) vector"))
    iv = zeros(Int, 78 + 3 * n)
    v = zeros(Float64, 130 + (n * (n + 27)) ÷ 2)
    divset!(2, iv, length(iv), length(v), v)
    if control !== nothing && !isempty(control)
        prs = control isa Union{AbstractDict,NamedTuple} ? collect(pairs(control)) : collect(control)
        nms = String[String(first(p)) for p in prs]
        pos = _pmatch(nms, [c[1] for c in _CPOS])
        msg = _unrecognized_control_msg(nms)
        msg === nothing || @warn msg
        for (p, pr) in zip(pos, prs)
            p == 0 && continue
            idx = _CPOS[p][2]
            val = Float64(last(pr))
            if p <= 4
                (isfinite(val) && abs(val) < 2.0^31) || throw(ArgumentError("control component '$(_CPOS[p][1])' is not a valid integer"))
                iv[idx] = trunc(Int, val)          # R: as.integer()
            else
                v[idx] = val
            end
        end
    end
    sc = scale isa Real ? Float64[scale] : collect(Float64, scale)
    isempty(sc) && throw(ArgumentError("'scale' must not be empty"))
    d = Float64[sc[mod1(i, length(sc))] for i in 1:n]   # R: rep_len(as.double(scale), length(par))
    return par, d, iv, v
end

"""
    nlminb(start, objective; scale=1.0, control=nothing, trace_io=stdout, hook=nothing)

R's `nlminb(start, objective, scale=, control=)` for an objective `f(par::Vector{Float64}) -> Real`,
without gradient, Hessian or bounds (the form metafor uses): the PORT routine DRMNF.

`control` is a collection of `name => value` pairs (a `Dict`, a `NamedTuple` or a vector of pairs) with
R's names (`"eval.max"`, `"iter.max"`, `"trace"`, `"maxiter"`, `"abs.tol"`, `"rel.tol"`, `"x.tol"`,
`"xf.tol"`, `"step.min"`, `"step.max"`, `"sing.tol"`, `"scale.init"`, `"diff.g"`); names are matched
partially as R's `pmatch()` does and an unknown name is ignored with a warning.

Returns a named tuple with R's components `par`, `objective`, `convergence` (0 or 1), `iterations`,
`evaluations` (`function`, `gradient`) and `message`, plus `nan_warnings` (the number of NaN objective
values replaced by `Inf`; R warns "NA/NaN function evaluation" for each), `objective_calls` and `iv1`
(the PORT return code). `hook(iv, v, x, fx)`, if given, is called after each objective evaluation.

Results are bitwise equal to arm64 R linked to the reference BLAS when the objective returns the same
values; see the header of this file.
"""
function nlminb(start, objective; scale=1.0, control=nothing, trace_io::IO=stdout, hook=nothing)
    x, d, iv, v = _setup(start, scale, control)
    n = length(x)
    liv = length(iv); lv = length(v)
    fx = Inf
    nan_warnings = 0
    calls = 0
    while true
        fx = drmnf!(d, fx, iv, liv, lv, n, v, x, trace_io)
        fx = Float64(objective(copy(x)))          # R also evaluates the objective once after the final call
        calls += 1
        if isnan(fx)
            nan_warnings += 1
            fx = Inf
        end
        hook === nothing || hook(iv, v, x, fx)
        iv[1] >= 3 && break
    end
    iv1 = iv[1]
    return (par=x, objective=v[F], convergence=(iv1 in (3, 4, 5, 6) ? 0 : 1), iterations=iv[NITER],
            evaluations=(var"function"=iv[NFCALL], gradient=iv[NGCALL]), message=_message_for(iv1, v),
            nan_warnings=nan_warnings, objective_calls=calls, iv1=iv1)
end

end # module NlminbDrmnf
