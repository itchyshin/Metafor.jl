# SPDX-License-Identifier: GPL-2.0-only (this translation; see the LICENCE lines below for the original)
#
# The routines of R's bundled reference LAPACK that MvROrder reaches, in Julia, so that the R-order paths do not need an
# installed R: DPOTRF (chol), DPOTRI (chol2inv), DGETRF (determinant) and DGESV (solve). Included by mv_rorder.jl inside
# module MvROrder; used when R's libRlapack.dylib is not found (see `PURE` there). When the library is found it is still
# the one that is called.
#
# Credits and sources
#   * LAPACK 3.12.1 (the version R 4.6.0 bundles as src/modules/lapack/dlapack.f, built as libRlapack.dylib), by
#     Univ. of Tennessee, Univ. of California Berkeley, Univ. of Colorado Denver and NAG Ltd. Routines translated here,
#     statement by statement, for the arguments MvROrder passes (UPLO = 'U', DIAG = 'N', TRANS = 'N', INCX = 1):
#       DPOTRF, DPOTRF2                      Cholesky factorisation (blocked loop above the block size, recursive below)
#       DPOTRI = DTRTRI, DTRTI2, DLAUUM, DLAUU2   inverse from the Cholesky factor
#       DGETRF, DGETRF2, DLASWP              LU factorisation with partial pivoting
#       DGESV = DGETRF + DGETRS              solve
#     ILAENV returns the block size 64 for DPOTRF, DTRTRI, DLAUUM and DGETRF; DLAMCH('S') is floatmin(Float64).
#   * The sibling Python port has the same translation (metafor-py, src/metafor/_mvlinalg.py); this file was written from
#     the LAPACK text and checked against that one.
#
# LICENCE OF THE ORIGINAL: LAPACK is under the modified BSD licence:
#   Copyright (c) 1992-2013 The University of Tennessee and The University of Tennessee Research Foundation.
#   Copyright (c) 2000-2013 The University of California Berkeley. Copyright (c) 2006-2013 The University of Colorado Denver.
#   All rights reserved. Redistribution and use in source and binary forms, with or without modification, are permitted
#   provided that the following conditions are met: redistributions of source code must retain the above copyright notice,
#   this list of conditions and the following disclaimer; redistributions in binary form must reproduce the above copyright
#   notice, this list of conditions and the following disclaimer listed in this license in the documentation and/or other
#   materials provided with the distribution; neither the name of the copyright holders nor the names of its contributors
#   may be used to endorse or promote products derived from this software without specific prior written permission.
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES,
#   INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
#   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#   SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
#   WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
#   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# Target of bitwise agreement: libRlapack.dylib of arm64 R 4.6.0 with R's BLAS set to Apple's vecLib. In these routines
# every floating-point operation except a square root, a reciprocal, a negation and a division is inside a BLAS routine,
# so the translation makes the same BLAS calls, with the same arguments, on the same column-major memory, to the same
# vecLib symbols R's library reaches. No expression of the form a*b+c is left in the LAPACK text of these routines, so
# the fused multiply-add that R's compiler would form has no place here; no @fastmath, @simd or muladd is used.
# Not translated: DSYEVR (eigen() of a symmetric matrix, used only by Matrix::nearPD in rma_mv), see `symeig`.
# Measured agreement and the list of what is left: src/port/PROVENANCE-rlapack-pure.md.

const _PL_NB = 64                         # ILAENV(1, ...) for DPOTRF, DTRTRI, DLAUUM, DGETRF
const _PL_SFMIN = floatmin(Float64)       # DLAMCH('S')

# element (i, j), 0-based, of the column-major matrix that starts at `a` with leading dimension `ld`
@inline _pl_at(a::Ptr{Float64}, ld::Int, i::Int, j::Int) = a + 8 * (i + j * ld)
@inline _pl_get(a::Ptr{Float64}, ld::Int, i::Int, j::Int) = unsafe_load(_pl_at(a, ld, i, j))
@inline _pl_set(a::Ptr{Float64}, ld::Int, i::Int, j::Int, v::Float64) = unsafe_store!(_pl_at(a, ld, i, j), v)

# ---- the BLAS of vecLib, Fortran interface (the symbols libRblas.vecLib.dylib re-exports)
_pl_dgemm(ta, tb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc) =
    ccall(_P[:dgemm_], Cvoid, (Ref{UInt8}, Ref{UInt8}, Ref{Cint}, Ref{Cint}, Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint},
                               Ptr{Float64}, Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint}),
          UInt8(ta), UInt8(tb), Cint(m), Cint(n), Cint(k), alpha, A, Cint(lda), B, Cint(ldb), beta, C, Cint(ldc))
_pl_dgemv(t, m, n, alpha, A, lda, x, incx, beta, y, incy) =
    ccall(_P[:dgemv_], Cvoid, (Ref{UInt8}, Ref{Cint}, Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint}, Ptr{Float64}, Ref{Cint},
                               Ref{Float64}, Ptr{Float64}, Ref{Cint}),
          UInt8(t), Cint(m), Cint(n), alpha, A, Cint(lda), x, Cint(incx), beta, y, Cint(incy))
_pl_dsyrk(uplo, trans, n, k, alpha, A, lda, beta, C, ldc) =
    ccall(_P[:dsyrk_], Cvoid, (Ref{UInt8}, Ref{UInt8}, Ref{Cint}, Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint},
                               Ref{Float64}, Ptr{Float64}, Ref{Cint}),
          UInt8(uplo), UInt8(trans), Cint(n), Cint(k), alpha, A, Cint(lda), beta, C, Cint(ldc))
_pl_dtrsm(side, uplo, ta, diag, m, n, alpha, A, lda, B, ldb) =
    ccall(_P[:dtrsm_], Cvoid, (Ref{UInt8}, Ref{UInt8}, Ref{UInt8}, Ref{UInt8}, Ref{Cint}, Ref{Cint}, Ref{Float64},
                               Ptr{Float64}, Ref{Cint}, Ptr{Float64}, Ref{Cint}),
          UInt8(side), UInt8(uplo), UInt8(ta), UInt8(diag), Cint(m), Cint(n), alpha, A, Cint(lda), B, Cint(ldb))
_pl_dtrmm(side, uplo, ta, diag, m, n, alpha, A, lda, B, ldb) =
    ccall(_P[:dtrmm_], Cvoid, (Ref{UInt8}, Ref{UInt8}, Ref{UInt8}, Ref{UInt8}, Ref{Cint}, Ref{Cint}, Ref{Float64},
                               Ptr{Float64}, Ref{Cint}, Ptr{Float64}, Ref{Cint}),
          UInt8(side), UInt8(uplo), UInt8(ta), UInt8(diag), Cint(m), Cint(n), alpha, A, Cint(lda), B, Cint(ldb))
_pl_dtrmv(uplo, t, diag, n, A, lda, x, incx) =
    ccall(_P[:dtrmv_], Cvoid, (Ref{UInt8}, Ref{UInt8}, Ref{UInt8}, Ref{Cint}, Ptr{Float64}, Ref{Cint}, Ptr{Float64}, Ref{Cint}),
          UInt8(uplo), UInt8(t), UInt8(diag), Cint(n), A, Cint(lda), x, Cint(incx))
_pl_ddot(n, x, incx, y, incy) =
    ccall(_P[:ddot_], Float64, (Ref{Cint}, Ptr{Float64}, Ref{Cint}, Ptr{Float64}, Ref{Cint}), Cint(n), x, Cint(incx), y, Cint(incy))
_pl_dscal(n, alpha, x, incx) =
    ccall(_P[:dscal_], Cvoid, (Ref{Cint}, Ref{Float64}, Ptr{Float64}, Ref{Cint}), Cint(n), alpha, x, Cint(incx))
_pl_idamax(n, x, incx) = Int(ccall(_P[:idamax_], Cint, (Ref{Cint}, Ptr{Float64}, Ref{Cint}), Cint(n), x, Cint(incx)))

# ---- DPOTRF2('U'): recursive Cholesky. Returns INFO (0, or the order of the leading minor that is not positive).
function _pl_dpotrf2(n::Int, a::Ptr{Float64}, ld::Int)
    n == 0 && return 0
    if n == 1
        v = unsafe_load(a)
        (v <= 0.0 || isnan(v)) && return 1
        unsafe_store!(a, sqrt(v))
        return 0
    end
    n1 = n ÷ 2
    n2 = n - n1
    iinfo = _pl_dpotrf2(n1, a, ld)                                   # [A11] = U11' U11
    iinfo != 0 && return iinfo
    a12 = _pl_at(a, ld, 0, n1); a22 = _pl_at(a, ld, n1, n1)
    _pl_dtrsm('L', 'U', 'T', 'N', n1, n2, 1.0, a, ld, a12, ld)       # U12 = U11'^-1 A12
    _pl_dsyrk('U', 'T', n2, n1, -1.0, a12, ld, 1.0, a22, ld)         # A22 := A22 - U12' U12
    iinfo = _pl_dpotrf2(n2, a22, ld)
    return iinfo != 0 ? iinfo + n1 : 0
end

# ---- DPOTRF('U')
function _pl_dpotrf(n::Int, a::Ptr{Float64}, ld::Int)
    n == 0 && return 0
    nb = _PL_NB
    (nb <= 1 || nb >= n) && return _pl_dpotrf2(n, a, ld)
    for j in 0:nb:(n - 1)                                            # J = j + 1 of the Fortran
        jb = min(nb, n - j)
        ajj = _pl_at(a, ld, j, j); a1j = _pl_at(a, ld, 0, j)
        _pl_dsyrk('U', 'T', jb, j, -1.0, a1j, ld, 1.0, ajj, ld)
        iinfo = _pl_dpotrf2(jb, ajj, ld)
        iinfo != 0 && return iinfo + j
        if j + jb < n
            _pl_dgemm('T', 'N', jb, n - j - jb, j, -1.0, a1j, ld, _pl_at(a, ld, 0, j + jb), ld, 1.0, _pl_at(a, ld, j, j + jb), ld)
            _pl_dtrsm('L', 'U', 'T', 'N', jb, n - j - jb, 1.0, ajj, ld, _pl_at(a, ld, j, j + jb), ld)
        end
    end
    return 0
end

# ---- DTRTI2('U', 'N'): inverse of an upper triangular matrix, unblocked
function _pl_dtrti2(n::Int, a::Ptr{Float64}, ld::Int)
    for j in 0:(n - 1)
        _pl_set(a, ld, j, j, 1.0 / _pl_get(a, ld, j, j))
        ajj = -_pl_get(a, ld, j, j)
        _pl_dtrmv('U', 'N', 'N', j, a, ld, _pl_at(a, ld, 0, j), 1)
        _pl_dscal(j, ajj, _pl_at(a, ld, 0, j), 1)
    end
    return 0
end

# ---- DTRTRI('U', 'N'). Returns INFO (0, or i when the i-th diagonal element is exactly zero).
function _pl_dtrtri(n::Int, a::Ptr{Float64}, ld::Int)
    n == 0 && return 0
    for i in 0:(n - 1)
        _pl_get(a, ld, i, i) == 0.0 && return i + 1
    end
    nb = _PL_NB
    (nb <= 1 || nb >= n) && return _pl_dtrti2(n, a, ld)
    for j in 0:nb:(n - 1)
        jb = min(nb, n - j)
        _pl_dtrmm('L', 'U', 'N', 'N', j, jb, 1.0, a, ld, _pl_at(a, ld, 0, j), ld)
        _pl_dtrsm('R', 'U', 'N', 'N', j, jb, -1.0, _pl_at(a, ld, j, j), ld, _pl_at(a, ld, 0, j), ld)
        _pl_dtrti2(jb, _pl_at(a, ld, j, j), ld)
    end
    return 0
end

# ---- DLAUU2('U'): the product U U', unblocked
function _pl_dlauu2(n::Int, a::Ptr{Float64}, ld::Int)
    for i in 0:(n - 1)
        aii = _pl_get(a, ld, i, i)
        if i < n - 1
            _pl_set(a, ld, i, i, _pl_ddot(n - i, _pl_at(a, ld, i, i), ld, _pl_at(a, ld, i, i), ld))
            _pl_dgemv('N', i, n - i - 1, 1.0, _pl_at(a, ld, 0, i + 1), ld, _pl_at(a, ld, i, i + 1), ld, aii, _pl_at(a, ld, 0, i), 1)
        else
            _pl_dscal(i + 1, aii, _pl_at(a, ld, 0, i), 1)
        end
    end
    return 0
end

# ---- DLAUUM('U')
function _pl_dlauum(n::Int, a::Ptr{Float64}, ld::Int)
    n == 0 && return 0
    nb = _PL_NB
    (nb <= 1 || nb >= n) && return _pl_dlauu2(n, a, ld)
    for i in 0:nb:(n - 1)
        ib = min(nb, n - i)
        _pl_dtrmm('R', 'U', 'T', 'N', i, ib, 1.0, _pl_at(a, ld, i, i), ld, _pl_at(a, ld, 0, i), ld)
        _pl_dlauu2(ib, _pl_at(a, ld, i, i), ld)
        if i + ib < n
            _pl_dgemm('N', 'T', i, ib, n - i - ib, 1.0, _pl_at(a, ld, 0, i + ib), ld, _pl_at(a, ld, i, i + ib), ld, 1.0, _pl_at(a, ld, 0, i), ld)
            _pl_dsyrk('U', 'N', ib, n - i - ib, 1.0, _pl_at(a, ld, i, i + ib), ld, 1.0, _pl_at(a, ld, i, i), ld)
        end
    end
    return 0
end

# ---- DPOTRI('U') = DTRTRI, then DLAUUM
function _pl_dpotri(n::Int, a::Ptr{Float64}, ld::Int)
    n == 0 && return 0
    info = _pl_dtrtri(n, a, ld)
    info > 0 && return info
    _pl_dlauum(n, a, ld)
    return 0
end

# ---- DLASWP with INCX = 1: row interchanges k1..k2 (1-based, as in the Fortran) on n columns; no arithmetic
function _pl_dlaswp(n::Int, a::Ptr{Float64}, ld::Int, k1::Int, k2::Int, ipiv::Ptr{Cint})
    for i in k1:k2
        ip = Int(unsafe_load(ipiv, i))
        if ip != i
            for k in 0:(n - 1)
                t = _pl_get(a, ld, i - 1, k)
                _pl_set(a, ld, i - 1, k, _pl_get(a, ld, ip - 1, k))
                _pl_set(a, ld, ip - 1, k, t)
            end
        end
    end
    return nothing
end

# ---- DGETRF2: recursive LU with partial pivoting. ipiv holds 1-based row numbers. Returns INFO.
function _pl_dgetrf2(m::Int, n::Int, a::Ptr{Float64}, ld::Int, ipiv::Ptr{Cint})
    (m == 0 || n == 0) && return 0
    info = 0
    if m == 1
        unsafe_store!(ipiv, Cint(1), 1)
        unsafe_load(a) == 0.0 && (info = 1)
    elseif n == 1
        i = _pl_idamax(m, a, 1)
        unsafe_store!(ipiv, Cint(i), 1)
        if _pl_get(a, ld, i - 1, 0) != 0.0
            if i != 1
                t = unsafe_load(a)
                unsafe_store!(a, _pl_get(a, ld, i - 1, 0))
                _pl_set(a, ld, i - 1, 0, t)
            end
            if abs(unsafe_load(a)) >= _PL_SFMIN
                _pl_dscal(m - 1, 1.0 / unsafe_load(a), _pl_at(a, ld, 1, 0), 1)
            else
                for ii in 1:(m - 1)
                    _pl_set(a, ld, ii, 0, _pl_get(a, ld, ii, 0) / unsafe_load(a))
                end
            end
        else
            info = 1
        end
    else
        mn = min(m, n)
        n1 = mn ÷ 2
        n2 = n - n1
        iinfo = _pl_dgetrf2(m, n1, a, ld, ipiv)                       # [A11; A21] = P [L11; L21] U11
        (info == 0 && iinfo > 0) && (info = iinfo)
        a12 = _pl_at(a, ld, 0, n1); a22 = _pl_at(a, ld, n1, n1)
        _pl_dlaswp(n2, a12, ld, 1, n1, ipiv)
        _pl_dtrsm('L', 'L', 'N', 'U', n1, n2, 1.0, a, ld, a12, ld)   # A12 := L11^-1 A12
        _pl_dgemm('N', 'N', m - n1, n2, n1, -1.0, _pl_at(a, ld, n1, 0), ld, a12, ld, 1.0, a22, ld)   # A22 := A22 - A21 A12
        iinfo = _pl_dgetrf2(m - n1, n2, a22, ld, ipiv + 4 * n1)
        (info == 0 && iinfo > 0) && (info = iinfo + n1)
        for i in (n1 + 1):mn
            unsafe_store!(ipiv, Cint(unsafe_load(ipiv, i) + n1), i)
        end
        _pl_dlaswp(n1, a, ld, n1 + 1, mn, ipiv)
    end
    return info
end

# ---- DGETRF
function _pl_dgetrf(m::Int, n::Int, a::Ptr{Float64}, ld::Int, ipiv::Ptr{Cint})
    (m == 0 || n == 0) && return 0
    mn = min(m, n)
    nb = _PL_NB
    (nb <= 1 || nb >= mn) && return _pl_dgetrf2(m, n, a, ld, ipiv)
    info = 0
    for j in 0:nb:(mn - 1)                                           # J = j + 1 of the Fortran
        jb = min(mn - j, nb)
        iinfo = _pl_dgetrf2(m - j, jb, _pl_at(a, ld, j, j), ld, ipiv + 4 * j)
        (info == 0 && iinfo > 0) && (info = iinfo + j)
        for i in (j + 1):min(m, j + jb)
            unsafe_store!(ipiv, Cint(j + unsafe_load(ipiv, i)), i)
        end
        _pl_dlaswp(j, a, ld, j + 1, j + jb, ipiv)
        if j + jb < n
            _pl_dlaswp(n - j - jb, _pl_at(a, ld, 0, j + jb), ld, j + 1, j + jb, ipiv)
            _pl_dtrsm('L', 'L', 'N', 'U', jb, n - j - jb, 1.0, _pl_at(a, ld, j, j), ld, _pl_at(a, ld, j, j + jb), ld)
            if j + jb < m
                _pl_dgemm('N', 'N', m - j - jb, n - j - jb, jb, -1.0, _pl_at(a, ld, j + jb, j), ld, _pl_at(a, ld, j, j + jb), ld,
                          1.0, _pl_at(a, ld, j + jb, j + jb), ld)
            end
        end
    end
    return info
end

# ---- DGESV = DGETRF, then DGETRS('N'): row interchanges of B, L^-1 (unit lower), U^-1
function _pl_dgesv(n::Int, nrhs::Int, a::Ptr{Float64}, lda::Int, ipiv::Ptr{Cint}, b::Ptr{Float64}, ldb::Int)
    info = _pl_dgetrf(n, n, a, lda, ipiv)
    if info == 0 && n > 0 && nrhs > 0
        _pl_dlaswp(nrhs, b, ldb, 1, n, ipiv)
        _pl_dtrsm('L', 'L', 'N', 'U', n, nrhs, 1.0, a, lda, b, ldb)
        _pl_dtrsm('L', 'U', 'N', 'N', n, nrhs, 1.0, a, lda, b, ldb)
    end
    return info
end
