# SPDX-License-Identifier: GPL-2.0-only
#
# rma_glmm()'s glmer() fits in lme4's own order of arithmetic (macOS arm64; default ON there when R's libraries are found,
# OFF elsewhere; METAFOR_GLMM_VECLIB=0 opts out, =1 forces).
#
# R's glmer() is a sequence of floating-point operations whose result depends on the last bit of every intermediate
# value: its first optimiser (bobyqa) and its second (lme4's Nelder-Mead) take different steps when one deviance value
# differs by one unit in the last place. This file computes the deviance functions of glmer() operation for operation
# as the CRAN arm64 macOS binary of lme4 2.0-1 for R 4.6.0 computes them, so that the deviance at a given parameter
# vector is lme4's bit for bit on that platform:
#   * merPredD and glmResp (lme4 src/predModule.cpp, src/respModule.cpp, src/glmFamily.cpp, src/external.cpp: PIRLS,
#     glmerLaplace, glmerAGQ), with Eigen 3.4.0's scalar kernels (left-to-right sums of rounded products; fused
#     multiply-adds where clang contracts one C++ expression) and CHOLMOD's simplicial LL' factorisation;
#   * the family's aic() through R 4.6.0's dbinom() / dpois() (nmath: stirlerr, bd0, ebd0, log1pmx; dbinom.c, dpois.c);
#   * exp, log, log1p from the system libm that R calls (Julia's own can differ in the last bit);
#   * lme4::GHrule() as stored in lme4 (table recorded from R);
#   * solve() of the finite-difference Hessian (vcov.merMod) by R's own libRlapack (DGESV), or by the Julia translation of
#     that routine when R is not installed (rlapack_pure.jl; the same bits).
# Specification: the operation order was taken from the disassembly of lme4.so and the Eigen 3.4.0 headers by the
# Python port of this package (metafor._lme4_exact, metafor._nmath_gamma, metafor.r_sample); this file is a translation
# of that specification. Copyright of the translated algorithms: lme4 authors (GPL >= 2), R Core Team (nmath, GPL >= 2),
# Eigen (MPL 2), CHOLMOD (T. A. Davis, LGPL >= 2.1). No lme4 code is called.
#
# Supported: binomial (logit, log, identity links) and Poisson (log link); one scalar random-effects term,
# (group || study) as two scalar terms, or the correlated term (group | study) of model = "UM.RS" with cor = TRUE
# (Lambdat with one 2 x 2 upper-triangular block per study). Other structures keep the default path.

module GlmmROrder

const ON = parentmodule(@__MODULE__).MvROrder.TaskSwitch(:metafor_glmm_rorder)
const WHY = Ref("")
const _LIBM = "libSystem.B.dylib"

_platform_ok() = Sys.isapple() && Sys.ARCH === :aarch64

# the libraries: the system libm (exp, log, log1p) and R's libRlapack (solve of the Hessian; found by MvROrder's search)
function _load(mvload::Function)
    if !_platform_ok()
        WHY[] = "lme4's order of arithmetic (METAFOR_GLMM_VECLIB) needs macOS on arm64 (Apple libm and R's libRlapack)"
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

# Default resolution (same rule as METAFOR_MV_VECLIB): =0 off; =1 forced on (one @info line, no error, when it cannot be
# honored); unset or any other value: ON only on macOS arm64 when the libraries load, silently OFF elsewhere.
function resolve_default(envval::AbstractString, apple_arm64::Bool, loader::Function)
    envval == "0" && return (false, "")
    if envval == "1"
        ok = loader()
        return (ok, ok ? "" : "METAFOR_GLMM_VECLIB=1 cannot be honored, rma_glmm stays in its default arithmetic: $(WHY[])")
    end
    apple_arm64 || return (false, "")
    return (loader(), "")
end

"""set!(on) -> Bool: switch lme4's order of arithmetic in rma_glmm() on or off; false if it cannot be used here."""
function set!(on::Bool, mvload::Function)
    if on && !_load(mvload)
        ON[] = false
        @warn "rma_glmm stays in its default arithmetic: $(WHY[])"
        return false
    end
    ON[] = on
    return on
end

# runs f with the path off, for this task only; used where a glmer() fit only seeds a computation that is not in R's arithmetic
without(f) = parentmodule(@__MODULE__).MvROrder.with_switch(f, ON, false)

lexp(x::Float64) = ccall((:exp, _LIBM), Float64, (Float64,), x)
llog(x::Float64) = ccall((:log, _LIBM), Float64, (Float64,), x)
llog1p(x::Float64) = ccall((:log1p, _LIBM), Float64, (Float64,), x)

# MvROrder (mv_rorder.jl, included before this file) finds and opens R's libRlapack and vecLib
_mvload() = parentmodule(@__MODULE__).MvROrder.available()

function __init__()
    ev = get(ENV, "METAFOR_GLMM_VECLIB", "")
    on, msg = try
        resolve_default(ev, _platform_ok(), () -> _load(_mvload))
    catch e
        WHY[] = sprint(showerror, e)
        (false, ev == "1" ? "METAFOR_GLMM_VECLIB=1 cannot be honored, rma_glmm stays in its default arithmetic: $(WHY[])" : "")
    end
    ON[] = on
    isempty(msg) || @info msg
end

end # module GlmmROrder

"`glmm_rorder!(on)`: switch rma_glmm()'s lme4-order arithmetic on or off (see COMPATIBILITY.md); returns the new state."
glmm_rorder!(on::Bool) = GlmmROrder.set!(on, MvROrder.available)

const _L4X_EPS = 2.220446049250313e-16
const _L4X_DBL_MIN = 2.2250738585072014e-308
const _L4X_M_LN_2PI = 1.837877066409345483560659472811
const _L4X_M_2PI = 6.283185307179586476925286766559
const _L4X_M_LN2 = 0.693147180559945309417232121458
const _L4X_SQRT2PI = sqrt(2.0 * 3.141592653589793)       # lme4: static sqrt2pi = std::sqrt(2. * PI)

_l4x_exp(x::Float64) = GlmmROrder.lexp(x)
_l4x_log(x::Float64) = GlmmROrder.llog(x)
_l4x_log1p(x::Float64) = GlmmROrder.llog1p(x)

include("glmm_lme4_exact_tables.jl")

# ---------------------------------------------------------------- R 4.6.0 nmath (stirlerr.c, bd0.c, pgamma.c, dbinom.c, dpois.c)

const _L4X_S = (0.083333333333333333333, 0.00277777777777777777778, 0.00079365079365079365079365,
    0.000595238095238095238095238, 0.0008417508417508417508417508, 0.0019175269175269175269175262,
    0.0064102564102564102564102561, 0.029550653594771241830065352, 0.17964437236883057316493850,
    1.3924322169059011164274315, 13.402864044168391994478957, 156.84828462600201730636509,
    2193.1033333333333333333333, 36108.771253724989357173269, 691472.26885131306710839498,
    15238221.539407416192283370, 382900751.39141414141414141)
const _L4X_SFERR_HALVES = (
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

# (S0 - (S1 - (... (S[k-1] - S[k] / nn) / nn ...) / nn) / n, S 0-based as in R
function _l4x_series(n::Float64, nn::Float64, k::Int)
    v = _L4X_S[k] - _L4X_S[k + 1] / nn
    for j in (k - 1):-1:1
        v = _L4X_S[j] - v / nn
    end
    return v / n
end

# R: stirlerr(n) for n > 0 with 2n an integer when n <= 15 (all that dbinom() and dpois() of whole numbers need)
function _l4x_stirlerr(n::Float64)
    if n <= 23.5
        nn = n + n
        n <= 15.0 && nn == trunc(nn) && return _L4X_SFERR_HALVES[Int(nn) + 1]
        n <= 5.25 && throw(ErrorException("stirlerr(n) for non-half-integer n <= 5.25 is not needed here"))
        nn = n * n
        n > 12.8 && return _l4x_series(n, nn, 6)
        n > 12.3 && return _l4x_series(n, nn, 7)
        n > 8.9 && return _l4x_series(n, nn, 8)
        n > 7.3 && return _l4x_series(n, nn, 10)
        n > 6.6 && return _l4x_series(n, nn, 12)
        n > 6.1 && return _l4x_series(n, nn, 14)
        return _l4x_series(n, nn, 16)
    end
    nn = n * n
    n > 15.7e6 && return _L4X_S[1] / n
    n > 6180 && return _l4x_series(n, nn, 1)
    n > 205 && return _l4x_series(n, nn, 2)
    n > 86 && return _l4x_series(n, nn, 3)
    n > 27 && return _l4x_series(n, nn, 4)
    return _l4x_series(n, nn, 5)
end

# R: bd0(x, np) = x log(x / np) + np - x (bd0.c), with the fused operations of the arm64 build
function _l4x_bd0(x::Float64, np::Float64)
    if abs(x - np) < 0.1 * (x + np)
        d = x - np
        v = d / (x + np)
        s = ldexp(d, -1) * v
        abs(ldexp(s, 1)) < _L4X_DBL_MIN && return ldexp(s, 1)
        ej = x * v
        v *= v
        for j in 1:999
            ej *= v
            s_ = s
            s += ej / ((j << 1) + 1)
            s == s_ && return ldexp(s, 1)
        end
    end
    lg = _l4x_log(x / np)
    return x > np ? fma(x, lg - 1.0, np) : fma(x, lg, np) - x
end

const _L4X_SCALEFACTOR = 1.157920892373162e+77

function _l4x_logcf(x::Float64, i::Float64, d::Float64, eps_::Float64)
    c1 = 2 * d
    c2 = i + d
    c4 = c2 + d
    a1 = c2
    b1 = i * fma(-i, x, c2)
    b2 = d * d * x
    a2 = fma(c4, c2, -b2)
    b2 = fma(c4, b1, -(i * b2))
    while abs(fma(a2, b1, -(a1 * b2))) > abs(eps_ * b1 * b2)
        c3 = c2 * c2 * x
        c2 += d
        c4 += d
        a1 = fma(c4, a2, -(c3 * a1))
        b1 = fma(c4, b2, -(c3 * b1))
        c3 = c1 * c1 * x
        c1 += d
        c4 += d
        a2 = fma(c4, a1, -(c3 * a2))
        b2 = fma(c4, b1, -(c3 * b2))
        if abs(b2) > _L4X_SCALEFACTOR
            a1 /= _L4X_SCALEFACTOR; b1 /= _L4X_SCALEFACTOR; a2 /= _L4X_SCALEFACTOR; b2 /= _L4X_SCALEFACTOR
        elseif abs(b2) < 1 / _L4X_SCALEFACTOR
            a1 *= _L4X_SCALEFACTOR; b1 *= _L4X_SCALEFACTOR; a2 *= _L4X_SCALEFACTOR; b2 *= _L4X_SCALEFACTOR
        end
    end
    return a2 / b2
end

# R: log1pmx(x) = log(1 + x) - x (pgamma.c)
function _l4x_log1pmx(x::Float64)
    (x > 1 || x < -0.79149064) && return _l4x_log1p(x) - x
    r = x / (2 + x)
    y = r * r
    if abs(x) < 1e-2
        two = 2.0
        return r * fma(fma(fma(fma(two / 9, y, two / 7), y, two / 5), y, two / 3), y, -x)
    end
    return r * fma(2 * y, _l4x_logcf(y, 3.0, 2.0, 1e-14), -x)
end

# R: ebd0(x, M, &yh, &yl) (bd0.c): x log(x / M) + M - x as the pair (yh, yl)
function _l4x_ebd0(x::Float64, M::Float64)
    Sb = 10; S = Float64(1 << Sb); N = 128
    yl = 0.0; yh = 0.0
    x == M && return (yh, yl)
    x == 0 && return (M, yl)
    M == 0 && return (Inf, yl)
    M / x == Inf && return (M, yl)
    r, e = frexp(M / x)
    _L4X_M_LN2 * Float64(-e) > 1.0 + floatmax(Float64) / x && return (Inf, yl)
    i = trunc(Int, floor(fma(r - 0.5, Float64(2 * N), 0.5)))
    f = floor(S / (0.5 + i / (2.0 * N)) + 0.5)
    fg = ldexp(f, -(e + Sb))
    fg == Inf && return (fg, yl)
    add1(d, yh, yl) = (d1 = floor(d + 0.5); d2 = d - d1; (yh + d1, yl + d2))
    yh, yl = add1(-x * _l4x_log1pmx(fma(M, fg, -x) / x), yh, yl)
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

# R: dpois_raw(x, lambda, give_log = TRUE) for whole x >= 0
function _l4x_dpois_raw_log(x::Float64, lam::Float64)
    lam == 0 && return x == 0 ? 0.0 : -Inf
    isfinite(lam) || return -Inf
    x < 0 && return -Inf
    x <= lam * _L4X_DBL_MIN && return -lam
    lam < x * _L4X_DBL_MIN && throw(ErrorException("dpois_raw: lambda below x * DBL_MIN is not needed here"))
    yh, yl = _l4x_ebd0(x, lam)
    yl += _l4x_stirlerr(x)
    return -yl - yh - 0.5 * _l4x_log(_L4X_M_2PI * x)
end

# ---------------------------------------------------------------- Eigen 3.4 scalar kernels (packet size 1)

# dot product / GEMV row: ((a1 b1 + a2 b2) + a3 b3) + ..., products rounded, started from the first product
@inline function _l4x_dot(a::AbstractVector{Float64}, b::AbstractVector{Float64})
    n = length(a)
    n == 0 && return 0.0
    s = 0.0 + a[1] * b[1]
    @inbounds for i in 2:n
        s = s + a[i] * b[i]
    end
    return s
end

# for every row r of A: _l4x_dot(A[r, :], x)
function _l4x_rowdot(A::AbstractMatrix{Float64}, x::AbstractVector{Float64})
    m, n = size(A)
    out = zeros(m)
    n == 0 && return out
    @inbounds for r in 1:m
        s = A[r, 1] * x[1]
        for c in 2:n
            s = s + A[r, c] * x[c]
        end
        out[r] = s
    end
    return out
end

# accumulator of Eigen's scalar gebp kernel over the depth k of the rounded products a[k] b[k]: with `split` (1pX4 micro
# kernel) even and odd k of the depth peeled by 8 go to two accumulators that are added before the remaining k
function _l4x_acc(a::AbstractVector{Float64}, b::AbstractVector{Float64}, split::Bool)
    d = length(a)
    d == 0 && return 0.0
    pk = (d ÷ 8) * 8
    if !split || pk == 0
        s = a[1] * b[1]
        @inbounds for k in 2:d
            s = s + a[k] * b[k]
        end
        return s
    end
    C = a[1] * b[1]
    @inbounds for k in 3:2:pk
        C = C + a[k] * b[k]
    end
    D = a[2] * b[2]
    @inbounds for k in 4:2:pk
        D = D + a[k] * b[k]
    end
    C = C + D
    @inbounds for k in (pk + 1):d
        C = C + a[k] * b[k]
    end
    return C
end

# which entries (i <= j) of Eigen 3.4's triangular rank update come from a 1pX4 kernel call (mr = 1, nr = 4)
const _L4X_SPLIT = Dict{Int,Matrix{Bool}}()
function _l4x_split_cols(size_::Int)
    get!(_L4X_SPLIT, size_) do
        S = falses(size_, size_)
        mc = size_
        mc > 4 && (mc = (mc ÷ 4) * 4)
        for i2 in 0:mc:(size_ - 1)
            amc = min(i2 + mc, size_) - i2
            for j in 0:4:(amc - 1)
                bs = min(4, amc - j)
                full = bs == 4
                for c in 0:(bs - 1), r in 0:(j - 1)
                    S[i2 + r + 1, i2 + j + c + 1] = full
                end
                for c in 0:(bs - 1), r in 0:c
                    S[i2 + j + r + 1, i2 + j + c + 1] = full
                end
            end
            ncols = size_ - (i2 + amc)
            for c in 0:(ncols - 1)
                full = c < (ncols ÷ 4) * 4
                for r in 0:(amc - 1)
                    S[i2 + r + 1, i2 + amc + c + 1] = full
                end
            end
        end
        Matrix{Bool}(S)
    end
end

# selfadjointView<Upper>().rankUpdate(A'): G(i, j) = sum_k A(k, i) A(k, j) as Eigen accumulates it (full symmetric)
function _l4x_gram_upper(A::AbstractMatrix{Float64})
    d, n = size(A)
    S = _l4x_split_cols(n)
    G = zeros(n, n)
    for j in 1:n, i in 1:j
        G[i, j] = _l4x_acc(view(A, :, i), view(A, :, j), S[i, j])
        G[j, i] = G[i, j]
    end
    return G
end

# ---------------------------------------------------------------- merPredD + glmResp

mutable struct _L4XModel
    fam::Symbol; link::Symbol
    N::Int; p::Int; q::Int
    y::Vector{Float64}; weights::Vector{Float64}
    baseoff::Vector{Float64}; offset::Vector{Float64}
    X::Matrix{Float64}
    zt_p::Vector{Int}; zt_i::Vector{Int}; zt_x::Vector{Float64}   # CSC of Zt (q x N), 1-based pointers
    lam_p::Vector{Int}; lam_i::Vector{Int}                        # CSC pattern of Lambdat (q x q), 1-based
    lind::Vector{Int}                                             # theta index of each stored entry of Lambdat
    lam_x::Vector{Float64}
    theta::Vector{Float64}
    perm::Vector{Int}; iperm::Vector{Int}
    lut_rows::Vector{Vector{Int}}; lut_x::Vector{Vector{Float64}}; ut_x::Vector{Float64}
    a1_col::Vector{Vector{Tuple{Int,Int}}}; a1_row::Vector{Vector{Tuple{Int,Int}}}
    lpat::Vector{Vector{Int}}; lcol::Vector{Vector{Int}}
    L::Matrix{Float64}; ldL2::Float64
    V::Matrix{Float64}; VtV::Matrix{Float64}; RZX::Matrix{Float64}; RX::Matrix{Float64}; rx_valid::Bool
    Utr::Vector{Float64}; Vtr::Vector{Float64}
    delu::Vector{Float64}; delb::Vector{Float64}; u0::Vector{Float64}; beta0::Vector{Float64}
    eta::Vector{Float64}; mu::Vector{Float64}
    # dbinom constants
    bm::Vector{Float64}; byy::Vector{Float64}; bwm::Vector{Float64}; blc0::Vector{Float64}; blf::Vector{Float64}
    lp0::Vector{Float64}
    nAGQ::Int; fac::Vector{Int}; GQ::Matrix{Float64}
end

"""
    _L4XModel(fam, link, y, weights, offset, X, Z, lind, perm; lam_p, lam_i)

lme4's merPredD / glmResp for glmer(y ~ 0 + X + (terms), weights, offset): `Z` the dense N x q random-effects
design (the CSC of Zt keeps its non-zero entries row by row), `lam_p`, `lam_i` the CSC pattern of Lambdat (default:
diagonal), `lind` the theta index of each stored entry of Lambdat, `perm` CHOLMOD's fill-reducing permutation (row k
of L is row perm[k] of LamtUt).
"""
function _L4XModel(fam::Symbol, link::Symbol, y::Vector{Float64}, weights::Vector{Float64}, offset::Vector{Float64},
                   X::Matrix{Float64}, Z::Matrix{Float64}, lind::Vector{Int}, perm::Vector{Int};
                   lam_p::Vector{Int}=collect(1:(size(Z, 2) + 1)), lam_i::Vector{Int}=collect(1:size(Z, 2)))
    N, p = size(X); q = size(Z, 2)
    (length(lam_p) == q + 1 && length(lam_i) == length(lind) == lam_p[end] - 1) ||
        throw(ArgumentError("Lambdat: pattern and Lind do not fit"))
    zt_p = [1]; zt_i = Int[]; zt_x = Float64[]
    for r in 1:N
        for c in 1:q
            if Z[r, c] != 0
                push!(zt_i, c); push!(zt_x, Z[r, c])
            end
        end
        push!(zt_p, length(zt_i) + 1)
    end
    iperm = zeros(Int, q)
    for (k, v) in enumerate(perm)
        iperm[v] = k
    end
    # LamtUt = Lambdat * Ut: the pattern of column j is the union over the rows k of Ut(:, j) of Lambdat(:, k), sorted
    lut_rows = [sort(unique([lam_i[pl] for pz in zt_p[j]:(zt_p[j + 1] - 1) for pl in lam_p[zt_i[pz]]:(lam_p[zt_i[pz] + 1] - 1)]))
                for j in 1:N]
    a1_col = [sort([(iperm[i], idx) for (idx, i) in enumerate(lut_rows[j])]) for j in 1:N]
    a1_row = [Tuple{Int,Int}[] for _ in 1:q]
    for j in 1:N, (kp, idx) in a1_col[j]
        push!(a1_row[kp], (j, idx))
    end
    pat = [Set{Int}() for _ in 1:q]
    for k in 1:q, (t, _) in a1_row[k], (i, _) in a1_col[t]
        i < k && push!(pat[k], i)
    end
    for k in 1:q
        changed = true
        while changed
            changed = false
            for i in sort(collect(pat[k])), j in (i + 1):(k - 1)
                if i in pat[j] && !(j in pat[k])
                    push!(pat[k], j); changed = true
                end
            end
        end
    end
    lpat = [sort(collect(s)) for s in pat]
    any(length(s) > 1 for s in lpat) &&
        throw(ArgumentError("random-effects structure with more than one off-diagonal entry per row of L"))
    lcol = [Int[] for _ in 1:q]
    for k in 1:q, i in lpat[k]
        push!(lcol[i], k)
    end
    m = _L4XModel(fam, link, N, p, q, copy(y), copy(weights), copy(offset), copy(offset), X, zt_p, zt_i, zt_x, lam_p, lam_i,
                  lind, zeros(length(lind)), ones(maximum(lind; init=1)), perm, iperm, lut_rows, [zeros(length(r)) for r in lut_rows],
                  copy(zt_x), a1_col, a1_row, lpat, lcol, zeros(q, q), 0.0, zeros(N, p), zeros(p, p), zeros(q, p),
                  zeros(p, p), false, zeros(q), zeros(p), zeros(q), zeros(p), zeros(q), zeros(p), zeros(N), zeros(N),
                  Float64[], Float64[], Float64[], Float64[], Float64[], zeros(N), 0, Int[], zeros(0, 3))
    _l4x_set_lam!(m)
    _l4x_dens_init!(m)
    _l4x_update_lamtut!(m)
    return m
end

function _l4x_dens_init!(m::_L4XModel)
    m.fam === :binom || return m
    # glmResp: n (here the trials, as the weights) is used when any n > 1
    mm = [round(v, RoundNearest) for v in m.weights]            # glm::Round (ties to even)
    m.bm = mm
    m.byy = [round(mm[i] * m.y[i], RoundNearest) for i in 1:m.N]
    m.bwm = [mm[i] <= 0 ? 0.0 : m.weights[i] / mm[i] for i in 1:m.N]
    m.blc0 = fill(NaN, m.N); m.blf = fill(NaN, m.N)
    for i in 1:m.N
        x = m.byy[i]; nn = mm[i]
        if 0 < x < nn
            m.blc0[i] = _l4x_stirlerr(nn) - _l4x_stirlerr(x) - _l4x_stirlerr(nn - x)
            m.blf[i] = _L4X_M_LN_2PI + _l4x_log(x) + _l4x_log1p(-x / nn)
        end
    end
    return m
end

# family functions (lme4 glmFamily.cpp, with lme4's clamps at DBL_EPSILON)
function _l4x_linkinv(link::Symbol, eta::Float64)
    link === :logit && return max(min(1.0 / (1.0 + _l4x_exp(-eta)), 1.0 - _L4X_EPS), _L4X_EPS)
    link === :log && return max(_l4x_exp(eta), _L4X_EPS)
    return eta
end
function _l4x_linkfun(link::Symbol, mu::Float64)
    link === :logit && return _l4x_log(mu / (1.0 - mu))
    link === :log && return _l4x_log(mu)
    return mu
end
function _l4x_mueta(link::Symbol, eta::Float64)
    if link === :logit
        e = _l4x_exp(-abs(eta))
        f = 1.0 + e
        return max(e / (f * f), _L4X_EPS)
    end
    link === :log && return max(_l4x_exp(eta), _L4X_EPS)
    return 1.0
end
_l4x_variance(m::_L4XModel, mu::Float64) = m.fam === :binom ? max(mu * (1.0 - mu), _L4X_EPS) : mu

function _l4x_update_mu!(m::_L4XModel, gamma::AbstractVector{Float64})
    @inbounds for i in 1:m.N
        m.eta[i] = m.offset[i] + gamma[i]
        m.mu[i] = _l4x_linkinv(m.link, m.eta[i])
    end
    return m
end

_l4x_sqrtwrkwt(m::_L4XModel) = [sqrt(m.weights[i] / _l4x_variance(m, m.mu[i])) * _l4x_mueta(m.link, m.eta[i]) for i in 1:m.N]

function _l4x_wtwrkresp(m::_L4XModel)
    out = zeros(m.N)
    for i in 1:m.N
        me = _l4x_mueta(m.link, m.eta[i])
        wr = (m.y[i] - m.mu[i]) / me
        sw = sqrt(m.weights[i] / _l4x_variance(m, m.mu[i])) * me
        out[i] = ((m.eta[i] - m.offset[i]) + wr) * sw
    end
    return out
end

function _l4x_devresid(m::_L4XModel)
    out = zeros(m.N)
    for i in 1:m.N
        y = m.y[i]; mu = m.mu[i]; w = m.weights[i]
        a = y == 0 ? 0.0 : y * _l4x_log(y / mu)
        if m.fam === :binom
            omy = 1.0 - y; omm = 1.0 - mu
            b = omy == 0 ? 0.0 : omy * _l4x_log(omy / omm)
            out[i] = (w + w) * (a + b)
        else
            out[i] = (w + w) * (a - (y - mu))
        end
    end
    return out
end

function _l4x_seqsum(a::AbstractVector{Float64})
    isempty(a) && return 0.0
    s = a[1]
    for i in 2:length(a)
        s = s + a[i]
    end
    return s
end

_l4x_resdev(m::_L4XModel) = _l4x_seqsum(_l4x_devresid(m))

function _l4x_dbinom_log(m::_L4XModel, i::Int, p::Float64)
    x = m.byy[i]; n = m.bm[i]
    (isnan(p) || p < 0 || p > 1) && return NaN
    q = 1.0 - p
    p == 0 && return x == 0 ? 0.0 : -Inf
    q == 0 && return x == n ? 0.0 : -Inf
    if x == 0
        n == 0 && return 0.0
        return p > q ? n * _l4x_log(q) : n * _l4x_log1p(-p)
    end
    x == n && return p > q ? n * _l4x_log1p(-q) : n * _l4x_log(p)
    (x < 0 || x > n) && return -Inf
    lc = m.blc0[i] - _l4x_bd0(x, n * p) - _l4x_bd0(n - x, n * q)
    return fma(-0.5, m.blf[i], lc)               # lc - 0.5 * lf (dbinom.c, one fused operation)
end

function _l4x_aic(m::_L4XModel)
    ans = 0.0
    if m.fam === :binom
        for i in 1:m.N
            ans = fma(m.bwm[i], _l4x_dbinom_log(m, i, m.mu[i]), ans)
        end
    else
        for i in 1:m.N
            d = m.y[i] >= 0 ? _l4x_dpois_raw_log(m.y[i], m.mu[i]) : -Inf
            ans = fma(d, m.weights[i], ans)
        end
    end
    return -2.0 * ans
end

function _l4x_set_lam!(m::_L4XModel)
    for k in eachindex(m.lind)
        m.lam_x[k] = m.theta[m.lind[k]]
    end
    return m
end
_l4x_set_theta!(m::_L4XModel, theta) = (m.theta = Float64.(collect(theta)); _l4x_set_lam!(m))

# LamtUt(i, j) = sum_k Lambdat(i, k) Ut(k, j), one fused multiply-add per step (merPredD::updateLamtUt: for each
# stored Ut(k, j) in order, the stored entries of column k of Lambdat in order)
function _l4x_update_lamtut!(m::_L4XModel)
    for j in 1:m.N
        rows = m.lut_rows[j]
        vals = zeros(length(rows))
        for pz in m.zt_p[j]:(m.zt_p[j + 1] - 1)
            kk = m.zt_i[pz]
            yv = m.ut_x[pz]
            for pl in m.lam_p[kk]:(m.lam_p[kk + 1] - 1)
                idx = findfirst(==(m.lam_i[pl]), rows)
                vals[idx] = fma(m.lam_x[pl], yv, vals[idx])
            end
        end
        m.lut_x[j] = vals
    end
    return m
end

# CHOLMOD simplicial LL' of LamtUt LamtUt' + I in permuted order (cholmod_rowfac)
function _l4x_factorize!(m::_L4XModel)
    q = m.q
    L = zeros(q, q)
    for k in 1:q
        X = Dict{Int,Float64}()
        for (t, idxk) in m.a1_row[k]
            fx = m.lut_x[t][idxk]
            for (i, idxi) in m.a1_col[t]
                i <= k && (X[i] = fma(m.lut_x[t][idxi], fx, get(X, i, 0.0)))
            end
        end
        dk = get(X, k, 0.0) + 1.0
        for i in m.lpat[k]
            yv = get(X, i, 0.0) / L[i, i]
            for r in m.lcol[i]
                (r < k && haskey(X, r)) && (X[r] = fma(-L[r, i], yv, X[r]))
            end
            dk = fma(-yv, yv, dk)
            L[k, i] = yv
        end
        dk > 0 || throw(ErrorException("CHOLMOD factorization failed (not positive definite)"))
        L[k, k] = sqrt(dk)
    end
    m.L = L
    s = 0.0
    for k in 1:q
        s = s + _l4x_log(L[k, k] * L[k, k])
    end
    m.ldL2 = s
    return m
end

function _l4x_update_xwts!(m::_L4XModel, w::Vector{Float64})
    m.V = w .* m.X
    for j in 1:m.N, pz in m.zt_p[j]:(m.zt_p[j + 1] - 1)
        m.ut_x[pz] = m.zt_x[pz] * w[j]
    end
    m.rx_valid = false
    _l4x_update_lamtut!(m)
    _l4x_factorize!(m)
    return m
end

function _l4x_lsolve!(m::_L4XModel, x::Vector{Float64})
    L = m.L
    for j in 1:m.q
        yv = x[j] / L[j, j]
        x[j] = yv
        for r in m.lcol[j]
            x[r] = fma(-L[r, j], yv, x[r])
        end
    end
    return x
end
function _l4x_ltsolve!(m::_L4XModel, x::Vector{Float64})
    L = m.L
    for j in m.q:-1:1
        yv = x[j]
        for r in m.lcol[j]
            yv = fma(-L[r, j], x[r], yv)
        end
        x[j] = yv / L[j, j]
    end
    return x
end

# Eigen 3.4 llt_inplace<Lower>::unblocked on the square block M[o+1:o+n, o+1:o+n], in place
function _l4x_llt_unblocked!(M::Matrix{Float64}, o::Int, n::Int)
    for k in 1:n
        rs = n - k
        x = M[o + k, o + k]
        k > 1 && (x = x - _l4x_dot(view(M, o + k, (o + 1):(o + k - 1)), view(M, o + k, (o + 1):(o + k - 1))))
        x > 0 || throw(ErrorException("Downdated VtV is not positive definite"))
        x = sqrt(x)
        M[o + k, o + k] = x
        if k > 1 && rs > 0
            upd = _l4x_rowdot(M[(o + k + 1):(o + n), (o + 1):(o + k - 1)], M[o + k, (o + 1):(o + k - 1)])
            for r in 1:rs
                M[o + k + r, o + k] = M[o + k + r, o + k] - upd[r]
            end
        end
        if rs > 0
            for r in (o + k + 1):(o + n)
                M[r, o + k] = M[r, o + k] / x
            end
        end
    end
    return M
end

# Eigen 3.4 llt_inplace<Lower>: unblocked below 32 columns, blocked from 32 on. The blocked branch takes blocks of
# (n / 8 rounded down to a multiple of 16, at least 8, at most 128) columns; per block: the unblocked factor of A11;
# A21 <- A21 A11^-T (triangular_solve_matrix, OnTheRight, Upper: panels of 4 columns, each first updated from the
# columns already solved by the product kernel, then solved column by column with fused multiply-adds and a
# multiplication by the reciprocal of the diagonal); A22 <- A22 - A21 A21' on the lower triangle (rankUpdate; the
# columns inside the leading multiple of 4 come from the 4-column product kernel, the rest from the 1-column kernel).
# Read against R: 19 UM.FS fits with 31 to 141 columns, every deviance of two of them (6344 and 6861 evaluations).
function _l4x_llt(A::Matrix{Float64})
    M = copy(A)
    n = size(M, 1)
    if n < 32
        _l4x_llt_unblocked!(M, 0, n)
        return LowerTriangular(M) |> Matrix
    end
    bsz = min(max(((n ÷ 8) ÷ 16) * 16, 8), 128)
    k = 0
    while k < n
        bs = min(bsz, n - k)
        rs = n - k - bs
        _l4x_llt_unblocked!(M, k, bs)
        if rs > 0
            rows = (k + bs + 1):n
            for j2 in 0:4:(bs - 1)
                pw = min(bs - j2, 4)
                if j2 > 0
                    for c in 0:(pw - 1), r in rows
                        acc = _l4x_acc(view(M, r, (k + 1):(k + j2)), view(M, k + j2 + c + 1, (k + 1):(k + j2)), pw == 4)
                        M[r, k + j2 + c + 1] = M[r, k + j2 + c + 1] - acc
                    end
                end
                for kk in 0:(pw - 1)
                    j = k + j2 + kk + 1
                    for k3 in 0:(kk - 1)
                        b = M[j, k + j2 + k3 + 1]
                        for r in rows
                            M[r, j] = fma(-M[r, k + j2 + k3 + 1], b, M[r, j])
                        end
                    end
                    inv = 1.0 / M[j, j]
                    for r in rows
                        M[r, j] = M[r, j] * inv
                    end
                end
            end
            mc = rs > 4 ? (rs ÷ 4) * 4 : rs
            for c in 1:rs
                full = rs <= 4 ? rs == 4 : c <= mc
                for r in c:rs
                    acc = _l4x_acc(view(M, k + bs + r, (k + 1):(k + bs)), view(M, k + bs + c, (k + 1):(k + bs)), full)
                    M[k + bs + r, k + bs + c] = M[k + bs + r, k + bs + c] - acc
                end
            end
        end
        k += bsz
    end
    return LowerTriangular(M) |> Matrix
end

function _l4x_decomp_rx!(m::_L4XModel)
    q, p, N = m.q, m.p, m.N
    if p > 0
        V = m.V
        rows_of = [Tuple{Int,Float64}[] for _ in 1:q]
        for j in 1:N, (idx, i) in enumerate(m.lut_rows[j])
            push!(rows_of[i], (j, m.lut_x[j][idx]))
        end
        C = zeros(q, p)
        for i in 1:q
            isempty(rows_of[i]) && continue
            (j0, v0) = rows_of[i][1]
            t = [v0 * V[j0, c] for c in 1:p]
            for (j, v) in rows_of[i][2:end], c in 1:p
                t[c] = fma(v, V[j, c], t[c])
            end
            C[i, :] = t
        end
        Xp = [C[m.perm[k], :] for k in 1:q]
        L = m.L
        for j in 1:q
            Xp[j] = Xp[j] ./ L[j, j]
            for r in m.lcol[j]
                Xp[r] = fma.(-L[r, j], Xp[j], Xp[r])
            end
        end
        RZX = zeros(q, p)
        for k in 1:q
            RZX[k, :] = Xp[k]
        end
        m.RZX = RZX
        m.VtV = _l4x_gram_upper(V)
        m.RX = _l4x_llt(m.VtV .- _l4x_gram_upper(RZX))
    else
        m.RZX = zeros(q, 0); m.VtV = zeros(0, 0); m.RX = zeros(0, 0)
    end
    m.rx_valid = true
    return m
end
_l4x_ensure_rx!(m::_L4XModel) = (m.rx_valid || _l4x_decomp_rx!(m); m)

function _l4x_update_res!(m::_L4XModel, wt::Vector{Float64}, utr_only::Bool)
    utr_only || (m.Vtr = m.p > 0 ? _l4x_rowdot(permutedims(m.V), wt) : zeros(0))
    utr = zeros(m.q)
    for j in 1:m.N
        rows = m.lut_rows[j]; vals = m.lut_x[j]; wj = wt[j]
        for idx in eachindex(rows)
            i = rows[idx]
            utr[i] = fma(vals[idx], wj, utr[i])
        end
    end
    m.Utr = utr
    return m
end

# Eigen triangular_solve_vector<OnTheLeft, Lower, ColMajor> (panels of 8)
function _l4x_lower_solve(Lm::Matrix{Float64}, b::Vector{Float64})
    x = copy(b); n = length(x); PW = 8
    for pi in 0:PW:(n - 1)
        apw = min(n - pi, PW)
        for k in 0:(apw - 1)
            i = pi + k + 1
            if x[i] != 0.0
                x[i] = x[i] / Lm[i, i]
                for s in (i + 1):(pi + apw)
                    x[s] = x[s] - x[i] * Lm[s, i]
                end
            end
        end
        if pi + apw < n
            upd = _l4x_rowdot(Lm[(pi + apw + 1):n, (pi + 1):(pi + apw)], x[(pi + 1):(pi + apw)])
            for (r, s) in enumerate((pi + apw + 1):n)
                x[s] = x[s] - upd[r]
            end
        end
    end
    return x
end

# Eigen triangular_solve_vector<OnTheLeft, Upper, RowMajor> with U = L' (panels of 8 from the bottom)
function _l4x_upper_solve(Lm::Matrix{Float64}, b::Vector{Float64})
    x = copy(b); n = length(x); PW = 8
    pi = n
    while pi > 0
        apw = min(pi, PW)
        if n - pi > 0
            upd = _l4x_rowdot(permutedims(Lm[(pi + 1):n, (pi - apw + 1):pi]), x[(pi + 1):n])
            for (r, s) in enumerate((pi - apw + 1):pi)
                x[s] = x[s] - upd[r]
            end
        end
        for k in 0:(apw - 1)
            i = pi - k            # 1-based
            s = i + 1
            k > 0 && (x[i] = x[i] - _l4x_dot(view(Lm, s:(s + k - 1), i), view(x, s:(s + k - 1))))
            x[i] != 0.0 && (x[i] = x[i] / Lm[i, i])
        end
        pi -= PW
    end
    return x
end

function _l4x_solve!(m::_L4XModel)
    q, p = m.q, m.p
    d = m.Utr .- m.u0
    x = [d[m.perm[k]] for k in 1:q]
    _l4x_lsolve!(m, x)
    if p > 0
        t = m.Vtr .- _l4x_rowdot(permutedims(m.RZX), x)
        t = _l4x_lower_solve(m.RX, t)
        t = _l4x_upper_solve(m.RX, t)
        m.delb = t
        x = x .- _l4x_rowdot(m.RZX, t)
    end
    _l4x_ltsolve!(m, x)
    out = zeros(q)
    for k in 1:q
        out[m.perm[k]] = x[k]
    end
    m.delu = out
    return m
end

function _l4x_psolve_full(m::_L4XModel, b::Vector{Float64})
    x = [b[m.perm[k]] for k in 1:m.q]
    _l4x_lsolve!(m, x)
    _l4x_ltsolve!(m, x)
    out = zeros(m.q)
    for k in 1:m.q
        out[m.perm[k]] = x[k]
    end
    return out
end

function _l4x_solve_u!(m::_L4XModel)
    m.delb = zeros(m.p)
    m.delu = _l4x_psolve_full(m, m.Utr .- m.u0)
    return m
end

_l4x_u(m::_L4XModel) = m.u0 .+ 1.0 .* m.delu
_l4x_beta(m::_L4XModel) = m.beta0 .+ 1.0 .* m.delb

function _l4x_linpred(m::_L4XModel)
    bb = _l4x_beta(m)
    res = m.p > 0 ? _l4x_rowdot(m.X, bb) : zeros(m.N)
    res = 0.0 .+ res
    uu = _l4x_u(m)
    bv = zeros(m.q)                                            # Lambdat' u: row k of Lambdat' is column k of Lambdat
    for k in 1:m.q
        tmp = 0.0
        for pl in m.lam_p[k]:(m.lam_p[k + 1] - 1)
            tmp = fma(m.lam_x[pl], uu[m.lam_i[pl]], tmp)
        end
        bv[k] = tmp
    end
    out = copy(res)
    for j in 1:m.N
        tmp = 0.0
        for pz in m.zt_p[j]:(m.zt_p[j + 1] - 1)
            tmp = fma(m.zt_x[pz], bv[m.zt_i[pz]], tmp)
        end
        out[j] = out[j] + tmp
    end
    return out
end

_l4x_sqrl(m::_L4XModel) = (uu = _l4x_u(m); _l4x_dot(uu, uu))

# RXi = RX^-T: Eigen triangular_solve_matrix<OnTheLeft, Upper, RowMajor> of the identity
function _l4x_rxi(m::_L4XModel)
    _l4x_ensure_rx!(m)
    p = m.p; Lm = m.RX
    O = Matrix{Float64}(I, p, p)
    SPW = 4; size_ = p; k1 = 0
    while k1 < size_
        apw = min(size_ - k1, SPW)
        for k in 0:(apw - 1)
            i = size_ - k1 - k          # 1-based row
            s = i + 1
            a = 1.0 / Lm[i, i]
            for j in 1:p
                bb = 0.0
                for i3 in 0:(k - 1)
                    bb = fma(Lm[s + i3, i], O[s + i3, j], bb)
                end
                O[i, j] = (O[i, j] - bb) * a
            end
        end
        start_block = size_ - k1 - apw
        if start_block > 0
            for r in 1:start_block, j in 1:p
                acc = _l4x_dot(view(Lm, (start_block + 1):(start_block + apw), r), view(O, (start_block + 1):(start_block + apw), j))
                O[r, j] = O[r, j] + (-1.0) * acc
            end
        end
        k1 += SPW
    end
    return O
end

# pp$unsc(): the diagonal bit for bit (optwrap's betaSD), off-diagonal entries as the Upper rank update sums them
function _l4x_unsc(m::_L4XModel; full::Bool=true)
    p = m.p
    U = _l4x_rxi(m)
    S = _l4x_split_cols(p)
    Ut = permutedims(U)                        # rank update of U': products U[i, k] U[j, k] over k
    out = full ? _l4x_gram_upper(Ut) : zeros(p, p)
    for i in 1:p
        out[i, i] = _l4x_acc(view(Ut, :, i), view(Ut, :, i), S[i, i])
    end
    return out
end

# ---------------------------------------------------------------- external.cpp

function _l4x_wrkiter!(m::_L4XModel, uonly::Bool)
    _l4x_update_xwts!(m, _l4x_sqrtwrkwt(m))
    uonly || _l4x_decomp_rx!(m)
    _l4x_update_res!(m, _l4x_wtwrkresp(m), uonly)
    uonly ? _l4x_solve_u!(m) : _l4x_solve!(m)
    _l4x_update_mu!(m, _l4x_linpred(m))
    return _l4x_resdev(m) + _l4x_sqrl(m)
end

function _l4x_pwrss!(m::_L4XModel, uonly::Bool; tol::Float64=1e-7, maxit::Int=100)
    oldpdev = floatmax(Float64)
    cvgd = false
    for _ in 1:maxit
        olddelu = copy(m.delu); olddelb = copy(m.delb)
        pdev = _l4x_wrkiter!(m, uonly)
        if abs((oldpdev - pdev) / pdev) < tol
            cvgd = true
            break
        end
        if isnan(pdev) || pdev > oldpdev
            k = 0
            while k < 20 && (isnan(pdev) || pdev > oldpdev)
                m.delu = (olddelu .+ m.delu) .* 0.5
                uonly || (m.delb = (olddelb .+ m.delb) .* 0.5)
                _l4x_update_mu!(m, _l4x_linpred(m))
                pdev = _l4x_resdev(m) + _l4x_sqrl(m)
                k += 1
            end
            (isnan(pdev) || (pdev - oldpdev) > tol) &&
                throw(ErrorException("(maxstephalfit) PIRLS step-halvings failed to reduce deviance in pwrssUpdate"))
        end
        oldpdev = pdev
    end
    cvgd || throw(ErrorException("pwrssUpdate did not converge in (maxit) iterations"))
    return nothing
end

_l4x_laplace(m::_L4XModel) = (m.ldL2 + _l4x_sqrl(m)) + _l4x_aic(m)

function _l4x_agq(m::_L4XModel, tol::Float64)
    _l4x_pwrss!(m, true; tol)
    function devc(uu, dres)
        ans = uu .* uu
        for (i, f) in enumerate(m.fac)
            ans[f] = dres[i] + ans[f]
        end
        return ans
    end
    devc0 = devc(_l4x_u(m), _l4x_devresid(m))
    q = m.q
    sd = [1.0 / m.L[j, j] for j in 1:q]
    mult = zeros(q)
    for r in axes(m.GQ, 1)
        z = m.GQ[r, 1]; w = m.GQ[r, 2]; ld = m.GQ[r, 3]
        if z == 0
            mult = mult .+ w
        else
            m.u0 = sd .* z
            _l4x_update_mu!(m, _l4x_linpred(m))
            dk = devc(_l4x_u(m), _l4x_devresid(m))
            for i in 1:q
                mult[i] = mult[i] + (_l4x_exp((dk[i] - devc0[i]) * -0.5 - ld) * w) / _L4X_SQRT2PI
            end
        end
    end
    m.u0 = zeros(q)
    _l4x_update_mu!(m, _l4x_linpred(m))
    pr = mult[1]
    for i in 2:q
        pr = pr * mult[i]
    end
    s = _l4x_seqsum(devc0) + m.ldL2
    return fma(_l4x_log(pr), -2.0, s)
end

# mkRespMod (updateMu(linkfun(mustart))) and mkGlmerDevfun's glmerLaplace; sets lp0
function _l4x_init!(m::_L4XModel, mustart::Vector{Float64}; tol::Float64=1e-7)
    _l4x_update_mu!(m, [_l4x_linkfun(m.link, v) for v in mustart])
    _l4x_pwrss!(m, false; tol)
    m.lp0 = _l4x_linpred(m)
    return m
end

function _l4x_dev0(m::_L4XModel, theta; tol::Float64=1e-7)
    _l4x_update_mu!(m, m.lp0)
    _l4x_set_theta!(m, theta)
    _l4x_pwrss!(m, false; tol)
    return _l4x_laplace(m)
end

# updateGlmerDevfun(): lp0 <- pp$linPred(1), baseOffset <- offset, GHrule, fac
function _l4x_set_stage2!(m::_L4XModel, nAGQ::Int, fac::Vector{Int})
    m.lp0 = _l4x_linpred(m)
    m.baseoff = copy(m.offset)
    m.nAGQ = nAGQ; m.fac = fac
    m.GQ = nAGQ >= 1 ? _L4X_GHRULE[nAGQ] : zeros(0, 3)
    return m
end

# R's pp$X %*% spars (vecLib DGEMV): per row, the columns in order, one fused multiply-add per column
function _l4x_xoff(X::Matrix{Float64}, s::AbstractVector{Float64})
    N, p = size(X)
    out = zeros(N)
    for r in 1:N
        t = 0.0
        for c in 1:p
            t = fma(X[r, c], s[c], t)
        end
        out[r] = t
    end
    return out
end

function _l4x_devn(m::_L4XModel, pars::AbstractVector{Float64}, nth::Int; tol::Float64=1e-7)
    m.offset = copy(m.baseoff)
    _l4x_update_mu!(m, m.lp0)
    _l4x_set_theta!(m, pars[1:nth])
    spars = pars[(nth + 1):end]
    m.offset = isempty(spars) ? copy(m.baseoff) : m.baseoff .+ _l4x_xoff(m.X, spars)
    m.nAGQ < 2 && (_l4x_pwrss!(m, true; tol); return _l4x_laplace(m))
    return _l4x_agq(m, tol)
end

# deviance(): sum of the squared deviance residuals (residuals.glmResp: sign * sqrt(devResid)), R's sum
function _l4x_devcond(m::_L4XModel)
    d = sqrt.(max.(_l4x_devresid(m), 0.0))
    s = 0.0
    for v in d .* d
        s = s + v
    end
    return s
end

# lme4's Lambdat (CSC pattern `lam_p`, `lam_i`; `lind`: theta index of each stored entry) and CHOLMOD's ordering `perm`
# for the three structures of rma.glmm(): lamfn(theta) diagonal with one theta per column, as one scalar term (nth = 1)
# or as (group || study) (nth = 2, intercepts in the first half); or (group | study) (nth = 3: per study the lower
# triangle [theta1 0; theta2 theta3] of Lambda, columns interleaved by study, so Lambdat has theta1 in column 2i - 1
# and theta2, theta3 in column 2i; CHOLMOD keeps the natural order of these 2 x 2 blocks). `nothing` for any other
# structure.
function _l4x_re_structure(Z::AbstractMatrix, lamfn::Function, nth::Int)
    q = size(Z, 2)
    Ls = Matrix{Float64}[]
    for t in 1:nth
        e = zeros(nth); e[t] = 1.0
        Lm = try
            Float64.(lamfn(e))
        catch
            return nothing
        end
        size(Lm) == (q, q) || return nothing
        push!(Ls, Lm)
    end
    if nth == 3 && iseven(q) && q >= 2
        k = q ÷ 2
        E = [zeros(q, q) for _ in 1:3]
        for i in 1:k
            E[1][2i - 1, 2i - 1] = 1.0; E[2][2i, 2i - 1] = 1.0; E[3][2i, 2i] = 1.0
        end
        Ls == E || return nothing
        return (lind=repeat([1, 2, 3], k), perm=collect(1:q), lam_p=vcat([v for i in 0:(k - 1) for v in (3i + 1, 3i + 2)], 3k + 1),
                lam_i=[v for i in 1:k for v in (2i - 1, 2i - 1, 2i)])
    end
    D = zeros(nth, q)
    for t in 1:nth
        Ls[t] == Diagonal(diag(Ls[t])) || return nothing
        D[t, :] = diag(Ls[t])
    end
    (all(v -> v == 0 || v == 1, D) && all(==(1.0), vec(sum(D; dims=1)))) || return nothing
    lind = [argmax(D[:, c]) for c in 1:q]
    diagpat = (lam_p=collect(1:(q + 1)), lam_i=collect(1:q))
    nth == 1 && return (; lind, perm=collect(1:q), diagpat...)
    if nth == 2 && iseven(q) && lind == vcat(fill(1, q ÷ 2), fill(2, q ÷ 2))
        k = q ÷ 2
        return (; lind, perm=[v for i in 1:k for v in (i, k + i)], diagpat...)
    end
    return nothing
end

# ---------------------------------------------------------------- glmer() on lme4's arithmetic

# Test hook: when set to a vector, the exact path pushes [par..., deviance] of every stage-2 evaluation into it
# (stage 1 uses `_L4_STAGE1_LOG` of glmm_lme4.jl).
const _L4_STAGE2_LOG = Ref{Any}(nothing)
const _L4X_CALL_START = Ref{Any}(nothing)

"""
    _l4x_glmer(fam, link, x, n, X, Z, lamfn, theta0, lower, grp, off, re; nAGQ, start, calc_derivs, check_conv, maxfun,
               boundary_tol, opt1, opt2, tol) -> NamedTuple

`_l4_glmer` on lme4's own arithmetic (`_L4XModel`): R's optimizer sequence (optwrap("bobyqa") or lme4's Nelder_Mead
on the nAGQ = 0 deviance, then lme4's Nelder_Mead on the Laplace / adaptive Gauss-Hermite deviance), deriv12,
check.boundary, vcov.merMod (solve() of the Hessian by R's DGESV, or unsc()). Same return value as `_l4_glmer`.
"""
function _l4x_glmer(fam::Symbol, link::Symbol, x, n, X, Z, lamfn, theta0, lower, grp, off, re; nAGQ::Int=1, start=nothing,
                    calc_derivs::Bool=true, check_conv::Bool=calc_derivs, maxfun::Int=10000, boundary_tol::Float64=1e-5, opt1::String="bobyqa",
                    opt2::String="Nelder_Mead", tol::Float64=1e-7)
    N = length(x)
    if fam === :binom
        wt = Float64.(n)
        y = [wt[i] == 0 ? 0.0 : x[i] / wt[i] for i in 1:N]
        mustart = [(wt[i] * y[i] + 0.5) / (wt[i] + 1.0) for i in 1:N]
    else
        wt = ones(N); y = Float64.(x)
        mustart = y .+ 0.1
    end
    Xm = Matrix{Float64}(X); p = size(Xm, 2)
    m = _L4XModel(fam, link, y, wt, Float64.(collect(off)), Xm, Matrix{Float64}(Z), re.lind, re.perm; lam_p=re.lam_p, lam_i=re.lam_i)
    nth = length(theta0)
    _l4x_set_theta!(m, Float64.(theta0))               # mkReTrms: theta of the model before any fit (1 on the diagonal of a term, 0 below it)
    lo = Float64.(lower)
    warns = String[]
    nfev = Ref(0)
    # test hooks: the stage-2 log gets an empty entry at the start of each glmer() call; `_L4X_CALL_START` gets the length
    # of the stage-1 log at that moment (the stage-1 log itself keeps its format: one entry per evaluation)
    (lg = _L4_STAGE2_LOG[]) === nothing || push!(lg, Float64[])
    (cs = _L4X_CALL_START[]) === nothing || push!(cs, (lg1 = _L4_STAGE1_LOG[]) === nothing ? 0 : length(lg1))
    _l4x_init!(m, mustart; tol)
    dev0(th) = (nfev[] += 1; _l4x_dev0(m, th; tol))
    th0 = start === nothing ? Float64.(theta0) : Float64.(start)
    if opt1 == "Nelder_Mead"                           # optwrap(adj = FALSE): xst = 0.02, xt = xst * 5e-4
        xs1 = fill(0.02, nth)
        th1, _, _, c1 = _l4_nelder_mead(dev0, th0, lo, fill(Inf, nth), xs1, xs1 .* 5e-4; maxfun)
        c1 == 4 && push!(warns, "failure to converge in $maxfun evaluations", "convergence code 4 from Nelder_Mead: failure to converge in $maxfun evaluations")
    else                                               # minqa::bobyqa (optwrap), all fits
        par = copy(th0)
        all(==(0.0), par) && (par .= 0.001)
        lg = _L4_STAGE1_LOG[]
        f1log(th) = (v = dev0(th); lg === nothing || push!(lg, vcat(th, v)); v)
        r = try
            _bq_bobyqa(f1log, par; lower=lo, upper=fill(Inf, nth), maxfun)
        catch e
            e isa BobyqaRescueNotPorted || rethrow()
            throw(NotImplementedInPort("glmer() stage 1: bobyqa needs subroutine RESCUE, which is not ported"))
        end
        r.ierr != 0 && push!(warns, "convergence code $(r.ierr) from bobyqa: $(r.msg)")
        th1 = r.par
    end
    th1 = Float64.(copy(th1))
    f1 = dev0(th1)                                     # optwrap(): fn(opt$par), the state at the stage-1 result
    beta1 = copy(m.delb)
    betaSD = p > 0 ? sqrt.(diag(_l4x_unsc(m; full=false))) : Float64[]
    _l4x_set_stage2!(m, nAGQ, Int.(collect(grp)))
    lower2 = vcat(lo, fill(-Inf, p)); upper2 = fill(Inf, nth + p)
    xst = 0.2 .* vcat(fill(0.1, nth), min.(betaSD, 10.0))
    xt = xst .* 5e-4
    lg2 = _L4_STAGE2_LOG[]
    fn(par) = (nfev[] += 1; v = _l4x_devn(m, par, nth; tol); lg2 === nothing || push!(lg2, vcat(par, v)); v)
    nev0 = nfev[]
    par0 = vcat(th1, beta1)
    if opt2 == "Nelder_Mead"
        par, fval, _, code = _l4_nelder_mead(fn, par0, lower2, upper2, xst, xt; maxfun)
        if code == 4
            push!(warns, "failure to converge in $maxfun evaluations")
            push!(warns, "convergence code 4 from Nelder_Mead: failure to converge in $maxfun evaluations")
        end
    else
        throw(ArgumentError("_l4x_glmer: stage 2 must be Nelder_Mead (other optimizers use the default path, see _l4_fit)"))
    end
    singular = minimum(par .- lower2) < 1e-4
    g = nothing; H = nothing
    if calc_derivs && !singular
        g, H = _l4_deriv12(fn, par)                    # R's own Hessian (the deviance is R's bit for bit): no rule for flat entries
    end
    fn(par)                                            # optwrap(): fn(opt$par)
    par_b = copy(par); changed = false
    for i in 1:nth                                     # check.boundary
        dl = par[i] - lower2[i]
        if 0 < dl < boundary_tol
            changed = true
            pp = copy(par); pp[i] = lower2[i]
            fn(pp) < fval && (par_b[i] = lower2[i])
        end
    end
    if changed
        par = par_b
        fval = fn(par)
    end
    calc_derivs && check_conv && H !== nothing && append!(warns, _l4_checkconv(g, H, par, lower2, nth))
    beta = par[(nth + 1):end]
    theta = copy(m.theta)
    dev_cond = _l4x_devcond(m)
    V = p > 0 ? _l4x_unsc(m) : zeros(0, 0)
    if H !== nothing && p > 0
        Vh = try
            Hi = MvROrder.solve(H, Matrix{Float64}(I, nth + p, nth + p))[(nth + 1):end, (nth + 1):end]   # R: solve(h)
            S = Hi .+ permutedims(Hi)
            Matrix(Symmetric(S, :U))
        catch
            fill(NaN, p, p)
        end
        bad = any(isnan, Vh) || !all(isfinite, Vh) || minimum(eigvals(Symmetric(Vh))) <= 0
        if bad
            push!(warns, "variance-covariance matrix computed from finite-difference Hessian is\nnot positive definite or contains NA values: falling back to var-cov estimated from RX")
        else
            V = Vh
        end
    end
    return (beta=beta, theta=theta, vcov=V, fval=fval, dev_cond=dev_cond, warnings=warns, feval=nfev[] - nev0, nm_code=code,
            hessian=H)
end
