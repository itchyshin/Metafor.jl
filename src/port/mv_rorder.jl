# SPDX-License-Identifier: GPL-2.0-only
#
# rma_mv() in R's arithmetic on macOS arm64 (default ON there when the libraries are found, OFF elsewhere; METAFOR_MV_VECLIB=0 opts out, =1 forces).
#
# The oracle's R 4.6.0 runs rma.mv() on Apple's vecLib BLAS (libRblas.dylib is a symlink to libRblas.vecLib.dylib)
# and on R's own bundled reference LAPACK (libRlapack.dylib, which calls that BLAS). This module calls exactly those
# two libraries by ccall (LP64 Fortran symbols; Julia's libblastrampoline cannot be switched to vecLib, see
# planning/w5/julia-parity-16dec/blas-facts.txt):
#   chol()      -> DPOTRF('U')          chol2inv()  -> DPOTRI('U') + mirror
#   determinant -> DGETRF + sum log|u_ii|   solve() -> DGESV
#   %*%         -> DGEMV or DGEMM (R's matprod rule), crossprod -> DGEMM('T','N') / DSYRK('U','T'), tcrossprod -> DSYRK('U','N')
# and, inside nlminb (PORT), DD7TPR = ddot_ and DV2NRM = dnrm2_ of vecLib.
# Switch: default on macOS arm64 (see resolve_default), ENV METAFOR_MV_VECLIB=0/1, or `Metafor.MvROrder.set!(on)`. When off nothing here is called.

module MvROrder

using Base.Libc.Libdl: dlopen, dlsym

const _ACCEL = "/System/Library/Frameworks/Accelerate.framework/Accelerate"

const ON = Ref(false)
const _P = Dict{Symbol,Ptr{Cvoid}}()      # symbol -> address
const _LOADED = Ref(false)
const WHY = Ref("")                         # why the R-order path is unavailable (empty when it is available)

# libRlapack.dylib of the R whose results are to be matched: ENV METAFOR_RLAPACK (file or lib directory), $R_HOME/lib,
# R.framework/Resources/lib, then the newest R.framework/Versions/*/Resources/lib
function _find_rlapack()
    cands = String[]
    e = get(ENV, "METAFOR_RLAPACK", "")
    if !isempty(e)
        push!(cands, isdir(e) ? joinpath(e, "libRlapack.dylib") : e)
    end
    rh = get(ENV, "R_HOME", "")
    isempty(rh) || push!(cands, joinpath(rh, "lib", "libRlapack.dylib"))
    fw = "/Library/Frameworks/R.framework"
    push!(cands, joinpath(fw, "Resources", "lib", "libRlapack.dylib"))
    if isdir(joinpath(fw, "Versions"))
        for v in sort(readdir(joinpath(fw, "Versions")); rev=true)
            push!(cands, joinpath(fw, "Versions", v, "Resources", "lib", "libRlapack.dylib"))
        end
    end
    for c in cands
        isfile(c) && return c
    end
    return ""
end

function _load()
    _LOADED[] && return true
    if !(Sys.isapple() && Sys.ARCH === :aarch64)
        WHY[] = "the R-order path (METAFOR_MV_VECLIB) needs macOS on arm64 (Apple vecLib and R's libRlapack)"
        return false
    end
    rl = _find_rlapack()
    if isempty(rl)
        WHY[] = "R's libRlapack.dylib was not found (set R_HOME or METAFOR_RLAPACK)"
        return false
    end
    ha = dlopen(_ACCEL; throw_error=false)
    hl = dlopen(rl; throw_error=false)
    if ha === nothing || hl === nothing
        WHY[] = ha === nothing ? "Accelerate (vecLib) could not be opened" : "could not open $rl"
        return false
    end
    for s in (:dgemm_, :dgemv_, :dsyrk_, :ddot_, :dnrm2_)
        p = dlsym(ha, s; throw_error=false)
        if p === nothing
            WHY[] = "symbol $s not found in Accelerate"; return false
        end
        _P[s] = p
    end
    for s in (:dpotrf_, :dpotri_, :dgetrf_, :dgesv_, :dsyevr_)
        p = dlsym(hl, s; throw_error=false)
        if p === nothing
            WHY[] = "symbol $s not found in $rl"; return false
        end
        _P[s] = p
    end
    WHY[] = ""
    _LOADED[] = true
end

available() = _load()

"""set!(on) -> Bool: switch the R-order path (and nlminb's vecLib ddot/dnrm2) on or off; false if the libraries cannot be loaded."""
function set!(on::Bool)
    if on && !_load()
        ON[] = false
        _setnl(false)
        @warn "rma_mv stays in its default arithmetic: $(WHY[])"
        return false
    end
    ON[] = on
    _setnl(on)
    return on
end

# nlminb's two BLAS kernels (NlminbDrmnf is included after this module; it reads these references)
const NL_ON = Ref(false)
const NL_DDOT = Ref{Any}(nothing)
const NL_DNRM2 = Ref{Any}(nothing)
function _setnl(on::Bool)
    NL_DDOT[] = on ? ddot : nothing
    NL_DNRM2[] = on ? dnrm2 : nothing
    NL_ON[] = false          # the kernels are used only inside `with_nlminb_hook` (rma_mv fits); rma.glmm, rma.ls, selmodel keep the default
end
# runs f with nlminb's ddot/dnrm2 routed to vecLib when the switch is on; restored afterwards
function with_nlminb_hook(f)
    old = NL_ON[]
    NL_ON[] = ON[]
    try
        return f()
    finally
        NL_ON[] = old
    end
end

# the same, independent of MvROrder.ON[] (rma.ls fits, whose own switch is LsROrder.ON): vecLib's ddot / dnrm2 inside nlminb for the duration of f only
function with_nlminb_hook_forced(f)
    od, on_, oldon = NL_DDOT[], NL_DNRM2[], NL_ON[]
    NL_DDOT[] = ddot; NL_DNRM2[] = dnrm2; NL_ON[] = true
    try
        return f()
    finally
        NL_DDOT[] = od; NL_DNRM2[] = on_; NL_ON[] = oldon
    end
end

# Default resolution (owner ruling of 16 Dec 2026): ON by default only on macOS arm64 when vecLib and R's libRlapack are found, OFF everywhere else;
# METAFOR_MV_VECLIB=0 opts out, =1 forces it on (a one-line @info, no error, when it cannot be honored); any other value (or unset) means the default.
# Pure function so the logic can be tested: returns (on, message), message is empty unless an explicit =1 could not be honored.
function resolve_default(envval::AbstractString, apple_arm64::Bool, loader::Function)
    envval == "0" && return (false, "")
    if envval == "1"
        ok = loader()
        return (ok, ok ? "" : "METAFOR_MV_VECLIB=1 cannot be honored, rma_mv stays in its default arithmetic: $(WHY[])")
    end
    apple_arm64 || return (false, "")
    return (loader(), "")
end

function __init__()
    ev = get(ENV, "METAFOR_MV_VECLIB", "")
    on, msg = try
        resolve_default(ev, Sys.isapple() && Sys.ARCH === :aarch64, _load)
    catch e
        WHY[] = sprint(showerror, e)
        (false, ev == "1" ? "METAFOR_MV_VECLIB=1 cannot be honored, rma_mv stays in its default arithmetic: $(WHY[])" : "")
    end
    ON[] = on
    _setnl(on)
    isempty(msg) || @info msg
end

# ---- the ddot / dnrm2 of vecLib for nlminb (called from NlminbDrmnf with contiguous vectors)
function ddot(n::Int, x::AbstractVector{Float64}, y::AbstractVector{Float64})
    n <= 0 && return 0.0
    GC.@preserve x y begin
        return ccall(_P[:ddot_], Float64, (Ref{Cint}, Ptr{Float64}, Ref{Cint}, Ptr{Float64}, Ref{Cint}),
                     Cint(n), pointer(x), Cint(1), pointer(y), Cint(1))
    end
end
function dnrm2(n::Int, x::AbstractVector{Float64})
    n <= 0 && return 0.0
    GC.@preserve x begin
        return ccall(_P[:dnrm2_], Float64, (Ref{Cint}, Ptr{Float64}, Ref{Cint}), Cint(n), pointer(x), Cint(1))
    end
end

struct RLinAlgError <: Exception
    msg::String
end

# ---- libm of the system (R calls these; Julia's own exp/log/tanh/atanh can differ in the last bit)
lexp(x::Float64) = ccall((:exp, "libSystem.B.dylib"), Float64, (Float64,), x)
llog(x::Float64) = ccall((:log, "libSystem.B.dylib"), Float64, (Float64,), x)
ltanh(x::Float64) = ccall((:tanh, "libSystem.B.dylib"), Float64, (Float64,), x)
latanh(x::Float64) = ccall((:atanh, "libSystem.B.dylib"), Float64, (Float64,), x)
# switch-aware forms used by rma_mv
mexp(x) = ON[] ? lexp(Float64(x)) : exp(x)
mlog(x) = ON[] ? llog(Float64(x)) : log(x)
mtanh(x) = ON[] ? ltanh(Float64(x)) : tanh(x)
matanh(x) = ON[] ? latanh(Float64(x)) : atanh(x)

# ---- LAPACK of R
function chol(A::AbstractMatrix{Float64})
    n = size(A, 1)
    size(A, 2) == n || throw(RLinAlgError("'a' must be a square matrix"))
    b = Matrix{Float64}(undef, n, n)
    for j in 1:n, i in 1:n
        b[i, j] = i <= j ? A[i, j] : 0.0
    end
    info = Ref{Cint}(0)
    ccall(_P[:dpotrf_], Cvoid, (Ref{UInt8}, Ref{Cint}, Ptr{Float64}, Ref{Cint}, Ref{Cint}),
          UInt8('U'), Cint(n), b, Cint(n), info)
    info[] == 0 || throw(RLinAlgError("the leading minor of order $(info[]) is not positive"))
    return b
end

function chol2inv(R::AbstractMatrix{Float64})
    n = size(R, 2)
    b = Matrix{Float64}(undef, n, n)
    for j in 1:n, i in 1:n
        b[i, j] = i <= j ? R[i, j] : 0.0
    end
    info = Ref{Cint}(0)
    ccall(_P[:dpotri_], Cvoid, (Ref{UInt8}, Ref{Cint}, Ptr{Float64}, Ref{Cint}, Ref{Cint}),
          UInt8('U'), Cint(n), b, Cint(n), info)
    info[] == 0 || throw(RLinAlgError("element ($(info[]), $(info[])) is zero, so the inverse cannot be computed"))
    for j in 1:n, i in (j + 1):n
        b[i, j] = b[j, i]
    end
    return b
end

# determinant(A, logarithm = TRUE)$modulus (det_ge_real)
function detmod(A::AbstractMatrix{Float64})
    n = size(A, 1)
    a = Matrix{Float64}(A)
    ipiv = Vector{Cint}(undef, n)
    info = Ref{Cint}(0)
    ccall(_P[:dgetrf_], Cvoid, (Ref{Cint}, Ref{Cint}, Ptr{Float64}, Ref{Cint}, Ptr{Cint}, Ref{Cint}),
          Cint(n), Cint(n), a, Cint(n), ipiv, info)
    info[] > 0 && return -Inf
    s = 0.0
    for i in 1:n
        d = a[i, i]
        s += llog(d < 0 ? -d : d)
    end
    return s
end

# solve(A, B) (La_solve: DGESV)
function solve(A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64})
    n = size(A, 1)
    a = Matrix{Float64}(A); b = Matrix{Float64}(B)
    ipiv = Vector{Cint}(undef, n)
    info = Ref{Cint}(0)
    ccall(_P[:dgesv_], Cvoid, (Ref{Cint}, Ref{Cint}, Ptr{Float64}, Ref{Cint}, Ptr{Cint}, Ptr{Float64}, Ref{Cint}, Ref{Cint}),
          Cint(n), Cint(size(b, 2)), a, Cint(n), ipiv, b, Cint(n), info)
    info[] == 0 || throw(RLinAlgError("Lapack routine dgesv: system is exactly singular: U[$(info[]),$(info[])] = 0"))
    return b
end

# ---- BLAS of R (vecLib)
_fin(x) = all(isfinite, x)

function _simple(x::AbstractMatrix{Float64}, y::AbstractMatrix{Float64})    # R's simple_matprod
    n, k = size(x); m = size(y, 2)
    z = Matrix{Float64}(undef, n, m)
    for i in 1:n, j in 1:m
        s = 0.0
        for kk in 1:k
            s += x[i, kk] * y[kk, j]
        end
        z[i, j] = s
    end
    return z
end

function _gemm!(ta, tb, m, n, k, A, lda, B, ldb, C, ldc)
    ccall(_P[:dgemm_], Cvoid, (Ref{UInt8}, Ref{UInt8}, Ref{Cint}, Ref{Cint}, Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint},
                               Ptr{Float64}, Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint}),
          UInt8(ta), UInt8(tb), Cint(m), Cint(n), Cint(k), 1.0, A, Cint(lda), B, Cint(ldb), 0.0, C, Cint(ldc))
end
function _gemv!(t, m, n, A, lda, x, y)
    ccall(_P[:dgemv_], Cvoid, (Ref{UInt8}, Ref{Cint}, Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint}, Ptr{Float64}, Ref{Cint},
                               Ref{Float64}, Ptr{Float64}, Ref{Cint}),
          UInt8(t), Cint(m), Cint(n), 1.0, A, Cint(lda), x, Cint(1), 0.0, y, Cint(1))
end
function _syrk!(uplo, trans, n, k, A, lda, C, ldc)
    ccall(_P[:dsyrk_], Cvoid, (Ref{UInt8}, Ref{UInt8}, Ref{Cint}, Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint},
                               Ref{Float64}, Ptr{Float64}, Ref{Cint}),
          UInt8(uplo), UInt8(trans), Cint(n), Cint(k), 1.0, A, Cint(lda), 0.0, C, Cint(ldc))
end
function _mirror!(z)
    n = size(z, 1)
    for j in 1:n, i in (j + 1):n
        z[i, j] = z[j, i]
    end
    z
end

# x %*% y (R matprod): DGEMV for a one-column y or one-row x, DGEMM otherwise
function mm(x::AbstractMatrix{Float64}, y::AbstractMatrix{Float64})
    nrx, ncx = size(x); nry, ncy = size(y)
    ncx == nry || throw(DimensionMismatch("non-conformable arguments"))
    (nrx == 0 || ncx == 0 || ncy == 0) && return zeros(nrx, ncy)
    _fin(x) && _fin(y) || return _simple(x, y)
    xx = Matrix{Float64}(x); yy = Matrix{Float64}(y)
    z = zeros(nrx, ncy)
    if ncy == 1
        _gemv!('N', nrx, ncx, xx, nrx, yy, z)
    elseif nrx == 1
        _gemv!('T', nry, ncy, yy, nry, xx, z)
    else
        _gemm!('N', 'N', nrx, ncy, ncx, xx, nrx, yy, nry, z, nrx)
    end
    return z
end

# crossprod(x, y) = t(x) %*% y;  crossprod(x) = DSYRK('U','T') mirrored
function crossprod(x::AbstractMatrix{Float64})
    nrx, ncx = size(x)
    _fin(x) || return _simple(Matrix(transpose(x)), Matrix{Float64}(x))
    xx = Matrix{Float64}(x)
    z = zeros(ncx, ncx)
    _syrk!('U', 'T', ncx, nrx, xx, nrx, z, ncx)
    return _mirror!(z)
end
function crossprod(x::AbstractMatrix{Float64}, y::AbstractMatrix{Float64})
    nrx, ncx = size(x); nry, ncy = size(y)
    nrx == nry || throw(DimensionMismatch("non-conformable arguments"))
    _fin(x) && _fin(y) || return _simple(Matrix(transpose(x)), Matrix{Float64}(y))
    xx = Matrix{Float64}(x); yy = Matrix{Float64}(y)
    z = zeros(ncx, ncy)
    if ncy == 1
        _gemv!('T', nrx, ncx, xx, nrx, yy, z)
    elseif ncx == 1
        _gemv!('T', nry, ncy, yy, nry, xx, z)
    else
        _gemm!('T', 'N', ncx, ncy, nrx, xx, nrx, yy, nry, z, ncx)
    end
    return z
end

# tcrossprod(x) = DSYRK('U','N') mirrored
function tcrossprod(x::AbstractMatrix{Float64})
    nr, nc = size(x)
    _fin(x) || return _simple(Matrix{Float64}(x), Matrix(transpose(x)))
    xx = Matrix{Float64}(x)
    z = zeros(nr, nr)
    _syrk!('U', 'N', nr, nc, xx, nr, z, nr)
    return _mirror!(z)
end

# ---- R's `^` as measured on this machine's R: x^0 and 1^y are 1; x^2, x^3, x^4 repeated products; otherwise libm pow
function rpow(x::Float64, y::Float64)
    (x == 1.0 || y == 0.0) && return 1.0
    y == 2.0 && return x * x
    y == 3.0 && return x * x * x                 # checked against R 4.6.0 on arm64 (300 random bases each): R's x^3 and x^4 are repeated products,
    y == 4.0 && return x * x * x * x             # not libm pow; every other exponent tried (0.5, 1.5, 5, 6, 7, 8, 9, 10, 12) is libm pow
    return ccall((:pow, "libSystem.B.dylib"), Float64, (Float64, Float64), x, y)
end
mpow(x, y) = ON[] ? rpow(Float64(x), Float64(y)) : x^y

# stats::ARMAacf(ar = r, lag.max = n - 1) for one AR coefficient: acf[0] = 1, acf[1] = r, then filter(0, r, "recursive",
# init = rev(Acf)): acf[h] = 0 + r * acf[h-1]
function armaacf1(r::Float64, n::Int)
    a = ones(n)
    n >= 2 && (a[2] = r)
    for h in 3:n
        a[h] = 0.0 + r * a[h - 1]
    end
    return a
end

# eigen(A, symmetric = TRUE) of R (La_rs: DSYEVR('V', 'A', 'L'), values decreasing)
function symeig(A::AbstractMatrix{Float64})
    n = size(A, 1)
    a = Matrix{Float64}(A)
    vals = Vector{Float64}(undef, n); z = Matrix{Float64}(undef, n, n)
    isuppz = Vector{Cint}(undef, 2n); m = Ref{Cint}(0); info = Ref{Cint}(0)
    work = Vector{Float64}(undef, 1); iwork = Vector{Cint}(undef, 1)
    zero = Ref{Float64}(0.0); izero = Ref{Cint}(0)
    function call(lwork, liwork)
        ccall(_P[:dsyevr_], Cvoid, (Ref{UInt8}, Ref{UInt8}, Ref{UInt8}, Ref{Cint}, Ptr{Float64}, Ref{Cint}, Ref{Float64}, Ref{Float64},
                                    Ref{Cint}, Ref{Cint}, Ref{Float64}, Ptr{Cint}, Ptr{Float64}, Ptr{Float64}, Ref{Cint}, Ptr{Cint},
                                    Ptr{Float64}, Ref{Cint}, Ptr{Cint}, Ref{Cint}, Ref{Cint}),
              UInt8('V'), UInt8('A'), UInt8('L'), Cint(n), a, Cint(n), 0.0, 0.0, Cint(0), Cint(0), 0.0, m, vals, z, Cint(n), isuppz,
              work, Cint(lwork), iwork, Cint(liwork), info)
    end
    call(-1, -1)
    lw = Int(work[1]); liw = Int(iwork[1])
    work = Vector{Float64}(undef, lw); iwork = Vector{Cint}(undef, liw)
    call(lw, liw)
    info[] == 0 || throw(RLinAlgError("error code $(info[]) from Lapack routine 'dsyevr'"))
    return reverse(vals), z[:, end:-1:1]
end

# tcrossprod(x, y) = x %*% t(y): DGEMM('N', 'T') (matrix arguments with more than one row and column)
function tcrossprod(x::AbstractMatrix{Float64}, y::AbstractMatrix{Float64})
    nrx, ncx = size(x); nry, ncy = size(y)
    ncx == ncy || throw(DimensionMismatch("non-conformable arguments"))
    (_fin(x) && _fin(y)) || return _simple(Matrix{Float64}(x), Matrix(transpose(y)))
    xx = Matrix{Float64}(x); yy = Matrix{Float64}(y)
    z = zeros(nrx, nry)
    _gemm!('N', 'T', nrx, nry, ncx, xx, nrx, yy, nry, z, nrx)
    return z
end

end # module MvROrder
