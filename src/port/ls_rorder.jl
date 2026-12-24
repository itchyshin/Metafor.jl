# SPDX-License-Identifier: GPL-2.0-only
#
# rma.ls (location-scale models of rma_uni, log link, beta from the weighted fit) in R's order of arithmetic on macOS arm64
# (default ON there when vecLib is found, OFF elsewhere; METAFOR_LS_VECLIB=0 opts out, =1 forces; R's LAPACK routines are those of libRlapack when R is installed and their Julia translations otherwise, see mv_rorder.jl).
#
# R's nlminb() takes a different step when one objective value differs by one unit in the last place, and the likelihood of a
# location-scale model is often flat, so a port that evaluates .ll.rma.ls() in another order of operations can stop at another point
# (relative differences 1e-6 to 1e-3 in the scale coefficients, up to 0.9 for k = 8 fits with the scale coefficient near -20). This file
# evaluates the objective, the start chain and the post-fit products as R 4.6.0 does on this platform, with the libraries R calls
# (the same as MvROrder: Apple's vecLib BLAS, R's own libRlapack, the system libm for exp and log):
#   * .ll.rma.ls: tcrossprod / crossprod / %*% by vecLib, exp and log by libm, sum() sequential, determinant by libRlapack (DGETRF);
#   * .invcalc = qr.solve(sqrt(W) %*% X, diag(k)): LINPACK dqrdc2 / dqrcf / dqrsl translated line by line (R's qr() default), whose two BLAS
#     calls (ddot, dnrm2) go to vecLib; daxpy is a fused multiply-add as in the vecLib build;
#   * the start chain (HE fit, rstandard(), regression of the log squared residuals), scale(), chol2inv(chol()), the Wald form of QS,
#     tau2 = exp(Z %*% alpha), and nlminb with vecLib's ddot / dnrm2 (scoped to this fit: MvROrder.with_nlminb_hook_forced).
#
# Allocator alignment: vecLib's ddot and dnrm2 return different last bits depending on the address of the data modulo 16. LINPACK reads
# columns of a work matrix (and of the identity matrix it solves against); in R those matrices are 16-byte aligned (malloc) when they hold
# more than 128 bytes (16 doubles) and sit 8 modulo 16 in R's small-vector pool when they hold 128 bytes or less. A Julia Matrix of that size
# has no such guarantee, so `_lsr_amat` copies each LINPACK matrix into a buffer with R's alignment. The rule rests on measurements (k = 8 and
# k = 9 fits with two columns, 16 and 18 doubles in the work matrix); R's allocator size classes were inferred, not read from R's allocator.
# `runtests_ls_rorder.jl` has a canary (an 8 x 2 and a 13 x 2 model against stored R values) that fails if vecLib or the emulation changes.
#
# Switch: default on macOS arm64 (see LsROrder.resolve_default), ENV METAFOR_LS_VECLIB=0/1, or `Metafor.ls_rorder!(on)`. Independent of
# METAFOR_MV_VECLIB. When off nothing in this file is called and rma.ls runs in the arithmetic of the portable path, unchanged.
# Reach: log-link rma.ls fits, including optbeta and randhet with residual degrees of freedom. The identity link
# (rma_ls_extras.jl) keeps the portable arithmetic. Translated from R 4.6.0 (src/appl/dqrdc2.f, dqrsl.f, src/library/base/R/qr.R, scale.R)
# and metafor 5.3-4 (R/misc.func.hidden.rma.ls.r, R/rma.uni.r); Copyright R Core Team, Wolfgang Viechtbauer (GPL-2 or later).

module LsROrder

const ON = Ref(false)
const WHY = Ref("")

_platform_ok() = Sys.isapple() && Sys.ARCH === :aarch64

# the libraries are those of MvROrder (found and opened by its search)
function _load(mvload::Function)
    if !_platform_ok()
        WHY[] = "the R-order path of rma.ls (METAFOR_LS_VECLIB) needs macOS on arm64 (Apple vecLib and R's libRlapack)"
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

# Default resolution (same rule as METAFOR_MV_VECLIB and METAFOR_GLMM_VECLIB; owner ruling of 17 Dec 2026): =0 off; =1 forced on (one @info
# line, no error, when it cannot be honored); unset or any other value: ON only on macOS arm64 when the libraries load, silently OFF elsewhere.
function resolve_default(envval::AbstractString, apple_arm64::Bool, loader::Function)
    envval == "0" && return (false, "")
    if envval == "1"
        ok = loader()
        return (ok, ok ? "" : "METAFOR_LS_VECLIB=1 cannot be honored, rma.ls stays in its default arithmetic: $(WHY[])")
    end
    apple_arm64 || return (false, "")
    return (loader(), "")
end

"""set!(on, mvload) -> Bool: switch the R-order path of rma.ls on or off; false if it cannot be used here."""
function set!(on::Bool, mvload::Function)
    if on && !_load(mvload)
        ON[] = false
        @warn "rma.ls stays in its default arithmetic: $(WHY[])"
        return false
    end
    ON[] = on
    return on
end

# MvROrder (mv_rorder.jl, included before this file) finds and opens R's libRlapack and vecLib
_mvload() = parentmodule(@__MODULE__).MvROrder.available()

function __init__()
    ev = get(ENV, "METAFOR_LS_VECLIB", "")
    on, msg = try
        resolve_default(ev, _platform_ok(), () -> _load(_mvload))
    catch e
        WHY[] = sprint(showerror, e)
        (false, ev == "1" ? "METAFOR_LS_VECLIB=1 cannot be honored, rma.ls stays in its default arithmetic: $(WHY[])" : "")
    end
    ON[] = on
    isempty(msg) || @info msg
end

end # module LsROrder

"`ls_rorder!(on)`: switch the R-order arithmetic of rma.ls (log link) on or off (see COMPATIBILITY.md); returns the new state."
ls_rorder!(on::Bool) = LsROrder.set!(on, MvROrder.available)

_lsr_on() = LsROrder.ON[]
# nlminb with vecLib's ddot / dnrm2 for the duration of f when the path is on (independent of the rma_mv switch); plain f() otherwise
_lsr_with_nlminb(f) = _lsr_on() ? MvROrder.with_nlminb_hook_forced(f) : f()
# vecLib's ddot / dnrm2 where they exist (macOS arm64), else Julia's own (R's own BLAS differs there in the last bit anyway)
_lsr_ddot(a, b) = MvROrder.available() ? MvROrder.ddot(length(a), a, b) : dot(a, b)
_lsr_dnrm2(x) = MvROrder.available() ? MvROrder.dnrm2(length(x), x) : norm(x)

# R's sum(): sequential in long double = double on arm64
function _lsr_sum(v)
    s = 0.0
    for z in v
        s += z
    end
    return s
end

# ALIGNMENT (see the header): copy a matrix into a buffer whose data address is 8 mod 16 when it holds 16 doubles or fewer, else 0 mod 16
function _lsr_amat(M::AbstractMatrix{Float64})
    n = length(M)
    off = 8 * n <= 128 ? 8 : 0
    buf = Vector{Float64}(undef, n + 2); s = 1
    while Int(UInt(pointer(buf, s)) % 16) != off; s += 1; end
    v = view(buf, s:(s + n - 1)); copyto!(v, vec(M))
    return reshape(v, size(M))
end

# objective of the rma.ls fit: R's order when the path is on, the portable one otherwise
_ll_rma_ls_sel(alpha, yi, vi, X, Z, reml, REMLf, tau2_min, tau2_max) = _lsr_on() ?
    _ll_rma_ls_ro(alpha, yi, vi, X, Z, reml, REMLf, tau2_min, tau2_max) : _ll_rma_ls(alpha, yi, vi, X, Z, reml, REMLf, tau2_min, tau2_max)

# LINPACK dqrdc2 (R's qr(), tol = 1e-7), BLAS calls through _lsr_ddot / _lsr_dnrm2 (vecLib), daxpy as fused multiply-add
function _lsr_dqrdc2!(x::AbstractMatrix{Float64}; tol::Float64=1e-7)
    n, p = size(x)
    qraux = zeros(p); work1 = zeros(p); work2 = zeros(p); jpvt = collect(1:p)
    for j in 1:p
        qraux[j] = _lsr_dnrm2(view(x, :, j)); work1[j] = qraux[j]; work2[j] = qraux[j] == 0 ? 1.0 : qraux[j]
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
        nrmxl = _lsr_dnrm2(view(x, l:n, l))
        nrmxl == 0 && continue
        x[l, l] != 0 && (nrmxl = copysign(nrmxl, x[l, l]))
        sc = 1.0 / nrmxl
        for i in l:n
            x[i, l] *= sc
        end
        x[l, l] = 1.0 + x[l, l]
        for j in (l + 1):p
            t = -_lsr_ddot(view(x, l:n, l), view(x, l:n, j)) / x[l, l]
            for i in l:n
                x[i, j] = fma(t, x[i, l], x[i, j])
            end
            if qraux[j] != 0
                tt = max(1.0 - (abs(x[l, j]) / qraux[j])^2, 0.0)
                if abs(tt) < 1e-6
                    qraux[j] = _lsr_dnrm2(view(x, (l + 1):n, j)); work1[j] = qraux[j]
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
function _lsr_qrcoef(x::AbstractMatrix{Float64}, qraux, jpvt, rank::Int, B::Matrix{Float64})
    n, p = size(x); ny = size(B, 2); k = rank
    Yq = _lsr_amat(B)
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
                t = -_lsr_ddot(view(x, j:n, j), view(qty, j:n)) / x[j, j]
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
function _lsr_invcalc(X::AbstractMatrix{Float64}, wi::AbstractVector{Float64})
    k, p = size(X)
    sW = zeros(k, k)
    for i in 1:k
        sW[i, i] = sqrt(wi[i])
    end
    sWX = MvROrder.mm(sW, Matrix{Float64}(X))
    all(isfinite, sWX) || throw(ErrorException("NA/NaN/Inf in foreign function call (arg 1)"))
    q = _lsr_amat(sWX)
    qraux, jpvt, rank = _lsr_dqrdc2!(q)
    rank == min(k, p) || throw(ErrorException("singular matrix 'a' in solve"))
    res = _lsr_qrcoef(q, qraux, jpvt, rank, Matrix{Float64}(I, k, k))
    return MvROrder.tcrossprod(res)
end

_lsr_col(v) = reshape(Float64.(v), :, 1)
_lsr_sq(x) = x * x

# R: .ll.rma.ls (log link, no randhet). With optbeta, use the supplied beta at each evaluation.
function _ll_rma_ls_ro(alpha, yi, vi, X, Z, reml, REMLf, tau2_min, tau2_max; beta=nothing)
    k, p = size(X)
    za = vec(MvROrder.mm(Matrix{Float64}(Z), _lsr_col(alpha)))
    tau2 = MvROrder.lexp.(za)
    if any(isnan, tau2) || any(<(tau2_min), tau2) || any(>(tau2_max), tau2) || any(<(0), tau2)
        return Inf
    end
    wi = 1 ./ (vi .+ tau2)
    W = zeros(k, k)
    for i in 1:k
        W[i, i] = wi[i]
    end
    Xm = Matrix{Float64}(X)
    beta_col = if beta === nothing
        stXWX = try
            _lsr_invcalc(X, wi)
        catch
            return Inf
        end
        MvROrder.mm(MvROrder.mm(stXWX, MvROrder.crossprod(Xm, W)), _lsr_col(yi))
    else
        _lsr_col(beta)
    end
    Xb = vec(MvROrder.mm(Xm, beta_col))
    RSS = _lsr_sum(wi .* _lsr_sq.(yi .- Xb))
    slog = _lsr_sum(MvROrder.llog.(vi .+ tau2))
    l2pi = MvROrder.llog(2 * pi)
    if !reml
        ll = -1 / 2 * k * l2pi - 1 / 2 * slog - 1 / 2 * RSS
    else
        d1 = REMLf ? 1 / 2 * MvROrder.detmod(MvROrder.crossprod(Xm)) : 0.0
        d2 = MvROrder.detmod(MvROrder.mm(MvROrder.crossprod(Xm, W), Xm))
        ll = -1 / 2 * (k - p) * l2pi + d1 + -1 / 2 * slog - 1 / 2 * d2 - 1 / 2 * RSS
    end
    return -ll
end

# R: scale(v) of one column: colMeans, then sqrt(sum(v^2)/max(1, n - 1))
function _lsr_scale(v::AbstractVector{Float64})
    n = length(v)
    c = _r_colmean(v)
    xc = v .- c
    s = sqrt(_lsr_sum(_lsr_sq.(xc)) / max(1, n - 1))
    return xc ./ s
end

# R: rma.uni(yi, vi, mods = X, intercept = FALSE, method = "HE") followed by rstandard(): resid and se (marginal), R order
function _lsr_he_rstandard(yi, vi, X::Matrix{Float64})
    k, p = size(X)
    Ik = Matrix{Float64}(I, k, k)
    ymc = yi .- _r_colmean(yi)
    stXX = _lsr_invcalc(X, ones(k))
    P = Ik .- MvROrder.mm(X, MvROrder.tcrossprod(stXX, X))
    Ymc = _lsr_col(ymc)
    RSS = MvROrder.mm(MvROrder.crossprod(Ymc, P), Ymc)[1, 1]
    V = zeros(k, k); for i in 1:k; V[i, i] = vi[i]; end
    PV = MvROrder.mm(P, V)
    trPV = _lsr_sum([PV[i, i] for i in 1:k])
    tau2 = (RSS - trPV) / (k - p)
    tau2 = max(0.0, tau2)
    wi = 1 ./ (vi .+ tau2)
    W = zeros(k, k); for i in 1:k; W[i, i] = wi[i]; end
    stXWX = _lsr_invcalc(X, wi)
    cpXW = MvROrder.crossprod(X, W)
    beta = MvROrder.mm(MvROrder.mm(stXWX, cpXW), _lsr_col(yi))
    M = zeros(k, k); for i in 1:k; M[i, i] = vi[i] + tau2; end
    H = MvROrder.mm(MvROrder.mm(X, stXWX), cpXW)
    ImH = Ik .- H
    ei = yi .- vec(MvROrder.mm(X, beta))
    ei = [abs(e) < 100 * eps(Float64) ? 0.0 : e for e in ei]
    ve = MvROrder.mm(ImH, MvROrder.tcrossprod(M, ImH))
    sei = sqrt.([ve[i, i] for i in 1:k])
    return ei, sei, tau2, vec(beta)
end

# R: rma.uni(log(r^2), 4/r^2 * se^2, mods = Zopt, intercept = FALSE, method = "FE"), coef()
function _lsr_alpha_init(yi, vi, X::Matrix{Float64}, Zopt::Matrix{Float64})
    r, se = _lsr_he_rstandard(yi, vi, X)
    return _lsr_alpha_init(r, se, Zopt)
end

function _lsr_alpha_init(r, se, Zopt::Matrix{Float64})
    y2 = MvROrder.llog.(_lsr_sq.(r))
    v2 = [4 / _lsr_sq(r[i]) * _lsr_sq(se[i]) for i in eachindex(r)]
    k = length(y2)
    wi = 1 ./ v2
    W = zeros(k, k); for i in 1:k; W[i, i] = wi[i]; end
    stXWX = _lsr_invcalc(Zopt, wi)
    b = MvROrder.mm(MvROrder.mm(stXWX, MvROrder.crossprod(Zopt, W)), _lsr_col(y2))
    return vec(b)
end

# chol2inv(chol(A)) with R's libRlapack; nothing on failure
function _lsr_chol2inv(A)
    try
        return MvROrder.chol2inv(MvROrder.chol(Matrix{Float64}(A)))
    catch
        return nothing
    end
end

# t(alpha)[att] %*% chol2inv(chol(va[att, att])) %*% alpha[att]
function _lsr_wald(b, A)
    iA = _lsr_chol2inv(A)
    iA === nothing && return NaN
    bm = _lsr_col(b)
    return MvROrder.mm(MvROrder.mm(Matrix{Float64}(transpose(bm)), iA), bm)[1, 1]
end

# R: beta <- stXWX %*% crossprod(X, W) %*% as.matrix(yi), W = diag(wi), evaluated from the left
function _lsr_beta(stXWX, X, wi, Y)
    k = length(wi)
    W = zeros(k, k)
    for i in 1:k
        W[i, i] = wi[i]
    end
    return vec(MvROrder.mm(MvROrder.mm(Matrix{Float64}(stXWX), MvROrder.crossprod(Matrix{Float64}(X), W)), _lsr_col(Y)))
end

# R: RSS.f <- sum(wi * c(yi - X %*% beta)^2)
_lsr_rss(yi, X, beta, wi) = _lsr_sum(wi .* _lsr_sq.(yi .- vec(MvROrder.mm(Matrix{Float64}(X), _lsr_col(beta)))))

# R: ll.ML and ll.REML after the fit, in R's operation order
function _lsr_fit_ll(vi, X, tauk, wi, RSS, REMLf)
    k, p = size(X)
    Xm = Matrix{Float64}(X)
    W = zeros(k, k)
    for i in 1:k
        W[i, i] = wi[i]
    end
    slog = _lsr_sum(MvROrder.llog.(vi .+ tauk))
    l2pi = MvROrder.llog(2 * pi)
    llML = -1 / 2 * k * l2pi - 1 / 2 * slog - 1 / 2 * RSS
    d1 = REMLf ? 1 / 2 * MvROrder.detmod(MvROrder.crossprod(Xm)) : 0.0
    d2 = MvROrder.detmod(MvROrder.mm(MvROrder.crossprod(Xm, W), Xm))
    llREML = -1 / 2 * (k - p) * l2pi + d1 + -1 / 2 * slog - 1 / 2 * d2 - 1 / 2 * RSS
    return llML, llREML
end

# R: imZ <- solve(mZ), the inverse of the rescaling matrix (La_solve, DGESV against diag(q))
_lsr_imZ(mZ) = MvROrder.solve(Matrix{Float64}(mZ), Matrix{Float64}(I, size(mZ, 1), size(mZ, 1)))

# R: qchisq(1 - level, df = 1) differs from the exact quantile in the last 1 to 12 bits (R's qgamma stops at its own tolerances: AS 91 start, Taylor
# steps to 5e-7, then Newton steps). The refit profile of rma.ls is chaotic in those bits (the root search takes its first interior point from the
# objective), so the value is R's own: RNmath.qchisq is a translation of R's nmath qgamma.c / pgamma.c (bit for bit against live R on macOS arm64
# for any level, df and tail; test/port/runtests_rmath_qgamma.jl). A table of seven levels did this before; any other level used the exact quantile.
_lsr_qchisq1(alp::Real) = RNmath.qchisq(1 - Float64(alp), 1.0)
