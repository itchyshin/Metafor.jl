# SPDX-License-Identifier: GPL-2.0-or-later
#
# Slice S2: numerical building blocks shared by rma_uni and its methods.
# Ported from R (base/stats C sources, numDeriv) and metafor R/misc.func.hidden*.r
# (5.3-4), Copyright (C) Wolfgang Viechtbauer and the R Core Team. See PROVENANCE.md.

using LinearAlgebra
using Statistics: median, mean
using Distributions: Chisq, TDist, FDist, ccdf

# ---------------------------------------------------------------- errors

"""
Raised for options of the R function that this port does not implement.
"""
struct NotImplementedInPort <: Exception
    msg::String
end
Base.showerror(io::IO, e::NotImplementedInPort) = print(io, "NotImplementedInPort: ", e.msg)

# ---------------------------------------------------------------- R distribution helpers

_pchisq_upper(q, df) = ccdf(Chisq(df), q)
_pf_upper(q, df1, df2) = ccdf(FDist(df1, df2), q)
_pt_two_sided(z, df) = 2 * ccdf(TDist(df), abs(z))
_qt_upper(a, df) = -quantile(TDist(df), a)          # qt(a, df, lower.tail = FALSE) for a <= 0.5
_qnorm_upper(a) = -quantile(Normal(), a)            # qnorm(a, lower.tail = FALSE) for a <= 0.5
_pnorm_two_sided(z) = 2 * ccdf(Normal(), abs(z))

# R's .level(): confidence level in percent -> alpha
function _level(level)
    (level > 100 || level < 0) && throw(ArgumentError("Argument 'level' must be between 0 and 100."))
    level == 0 ? 1.0 : level >= 1 ? (100 - level) / 100 : level > 0.5 ? 1 - level : float(level)
end

# R's mad(): constant 1.4826
_mad(x) = 1.4826 * median(abs.(x .- median(x)))

# ---------------------------------------------------------------- uniroot (R's zeroin2 from src/library/stats/src/zeroin.c)

"""
    _zeroin2(f, ax, bx, fa, fb, tol, maxit) -> (root, iter)

Brent's root finder exactly as in R's `R_zeroin2`. `iter < 0` signals non-convergence.
"""
function _zeroin2(f, ax, bx, fa, fb, tol, maxit)
    EPS = eps(Float64)
    a = float(ax); b = float(bx); c = a; fc = fa
    maxit_left = maxit + 1
    if fa == 0.0
        return a, 0
    end
    if fb == 0.0
        return b, 0
    end
    while maxit_left > 0
        maxit_left -= 1
        prev_step = b - a
        if abs(fc) < abs(fb)
            a = b; b = c; c = a
            fa = fb; fb = fc; fc = fa
        end
        tol_act = 2 * EPS * abs(b) + tol / 2
        new_step = (c - b) / 2
        if abs(new_step) <= tol_act || fb == 0.0
            return b, maxit - maxit_left
        end
        if abs(prev_step) >= tol_act && abs(fa) > abs(fb)
            cb = c - b
            if a == c
                t1 = fb / fa
                p = cb * t1
                q = 1.0 - t1
            else
                q = fa / fc; t1 = fb / fc; t2 = fb / fa
                p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0))
                q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0)
            end
            if p > 0.0
                q = -q
            else
                p = -p
            end
            if p < (0.75 * cb * q - abs(tol_act * q) / 2) && p < abs(prev_step * q / 2)
                new_step = p / q
            end
        end
        if abs(new_step) < tol_act
            new_step = new_step > 0.0 ? tol_act : -tol_act
        end
        a = b; fa = fb
        b += new_step; fb = f(b)
        if (fb > 0 && fc > 0) || (fb < 0 && fc < 0)
            c = a; fc = fa
        end
    end
    return b, -1
end

"""
    _uniroot(f, lower, upper; tol, maxiter) -> Float64

R's `uniroot(f, c(lower, upper), tol=, maxiter=)\$root` (no interval extension).
"""
function _uniroot(f, lower, upper; tol=eps(Float64)^0.25, maxiter=1000)
    flo = f(lower); fup = f(upper)
    (isnan(flo)) && error("f.lower = f(lower) is NA")
    (isnan(fup)) && error("f.upper = f(upper) is NA")
    flo * fup > 0 && error("f() values at end points not of opposite sign")
    root, iter = _zeroin2(f, lower, upper, flo, fup, tol, maxiter)
    iter < 0 && @warn "_NOT_ converged in $maxiter iterations"
    return root
end

# ---------------------------------------------------------------- linear algebra helpers (.invcalc etc.)

"""
    _invcalc(X, w)

`solve(t(X) %*% diag(w) %*% X)` via the QR decomposition of `sqrt(W) X` (metafor's `.invcalc()`).
"""
function _invcalc(X::AbstractMatrix, w::AbstractVector)
    sWX = sqrt.(w) .* X
    R = qr(sWX).R
    Ri = inv(UpperTriangular(R))
    return Matrix(Ri * Ri')
end

_tr(A) = sum(A[i, i] for i in 1:size(A, 1))

# columns of X that lm(y ~ 0 + X) would report as NA (LINPACK dqrdc2 rule: tol 1e-7)
function _redundant(X::AbstractMatrix; tol=1e-7)
    n, p = size(X)
    Q = zeros(n, 0)
    na = falses(p)
    for j in 1:p
        v = float.(X[:, j])
        n0 = norm(v)
        r = copy(v)
        for _ in 1:2   # re-orthogonalise for stability
            if size(Q, 2) > 0
                r .-= Q * (Q' * r)
            end
        end
        if n0 == 0 || norm(r) < tol * n0
            na[j] = true
        else
            Q = hcat(Q, r ./ norm(r))
        end
    end
    return na
end

# .chkpd(): all eigenvalues of symmetric x above tol
_chkpd(x; tol=eps(Float64)) = !any(eigvals(Symmetric(x)) .<= tol)

_is_intercept(x; eps=1e-8) = all(abs.(x .- 1) .< eps)
_is_dummy(x; eps=1e-8) = all((abs.(x) .< eps) .| (abs.(x .- 1) .< eps))

# chol2inv(chol(A)); `nothing` when A is not positive definite
function _chol2inv(A)
    try
        C = cholesky(Symmetric(Matrix(A)))
        return inv(C)
    catch
        return nothing
    end
end

# quadratic form b' A^-1 b via chol; NaN when it fails (as the R try() fallbacks)
function _wald_form(b, A)
    iA = _chol2inv(A)
    iA === nothing && return NaN
    return dot(b, iA * b)
end

# ---------------------------------------------------------------- R's .make.unique

function _make_unique(x::Vector{String})
    x = copy(x)
    for u in unique(x)
        idx = findall(==(u), x)
        length(idx) == 1 && continue
        for (j, i) in enumerate(idx)
            x[i] = string(u, ".", j)
        end
    end
    return x
end

# ---------------------------------------------------------------- numDeriv::hessian (Richardson, scalar function)

"""
    _numderiv_hessian(f, x; r=4, d=0.1, eps=1e-4, v=2)

Port of `numDeriv::hessian(func, x, method="Richardson", method.args=list(r=r))` (genD) for a
scalar-valued function.
"""
function _numderiv_hessian(f, x::AbstractVector; r=4, d=0.1, eps_=1e-4, v=2)
    zero_tol = sqrt(eps(Float64) / 7e-7)
    p = length(x)
    f0 = f(x)
    h0 = abs.(d .* x) .+ eps_ .* (abs.(x) .< zero_tol)
    Hdiag = zeros(p)
    D = zeros(p, p)
    ei(i) = [j == i ? 1.0 : 0.0 for j in 1:p]
    for i in 1:p
        h = copy(h0)
        Haprox = zeros(r)
        for k in 1:r
            f1 = f(x .+ ei(i) .* h)
            f2 = f(x .- ei(i) .* h)
            Haprox[k] = (f1 - 2 * f0 + f2) / h[i]^2
            h = h ./ v
        end
        for m in 1:(r - 1), k in 1:(r - m)
            Haprox[k] = (Haprox[k + 1] * 4.0^m - Haprox[k]) / (4.0^m - 1)
        end
        Hdiag[i] = Haprox[1]
        D[i, i] = Haprox[1]
    end
    for i in 1:p, j in 1:(i - 1)
        h = copy(h0)
        Daprox = zeros(r)
        for k in 1:r
            f1 = f(x .+ ei(i) .* h .+ ei(j) .* h)
            f2 = f(x .- ei(i) .* h .- ei(j) .* h)
            Daprox[k] = (f1 - 2 * f0 + f2 - Hdiag[i] * h[i]^2 - Hdiag[j] * h[j]^2) / (2 * h[i] * h[j])
            h = h ./ v
        end
        for m in 1:(r - 1), k in 1:(r - m)
            Daprox[k] = (Daprox[k + 1] * 4.0^m - Daprox[k]) / (4.0^m - 1)
        end
        D[i, j] = Daprox[1]
        D[j, i] = Daprox[1]
    end
    return D
end

# ---------------------------------------------------------------- minimiser for location-scale models

"""
    _minimize_bfgs(f, g, x0; gtol, maxiter) -> x

BFGS with backtracking line search and an analytic gradient `g`, followed by Newton polishing
steps (finite-difference Hessian of `g`). This stands in for R's `nlminb()` (PORT library),
which is not ported; see PROVENANCE.md.
"""
function _minimize_bfgs(f, g, x0::Vector{Float64}; gtol=1e-11, maxiter=5000)
    x = copy(x0); n = length(x)
    fx = f(x); gx = g(x)
    B = Matrix{Float64}(I, n, n)       # inverse Hessian approximation
    for it in 1:maxiter
        norm(gx, Inf) < gtol && break
        dir = -B * gx
        if dot(dir, gx) >= 0
            B = Matrix{Float64}(I, n, n); dir = -gx
        end
        t = 1.0; ok = false
        while t > 1e-20
            xn = x .+ t .* dir
            fn = f(xn)
            if isfinite(fn) && fn <= fx + 1e-4 * t * dot(gx, dir)
                ok = true; break
            end
            t /= 2
        end
        ok || break
        xn = x .+ t .* dir; gn = g(xn)
        s = xn .- x; y = gn .- gx
        sy = dot(s, y)
        if sy > 1e-14
            rho = 1 / sy
            B = (I - rho * s * y') * B * (I - rho * y * s') + rho * s * s'
        end
        x, fx, gx = xn, f(xn), gn
    end
    # Newton polishing
    for _ in 1:20
        norm(gx, Inf) < 1e-13 && break
        H = zeros(n, n)
        for j in 1:n
            h = 1e-6 * max(abs(x[j]), 1.0)
            xp = copy(x); xp[j] += h; xm = copy(x); xm[j] -= h
            H[:, j] = (g(xp) .- g(xm)) ./ (2h)
        end
        H = (H .+ H') ./ 2
        step = try
            -(H \ gx)
        catch
            break
        end
        xn = x .+ step; fn = f(xn)
        (isfinite(fn) && fn <= fx + 1e-12 * abs(fx)) || break
        x, fx, gx = xn, fn, g(xn)
    end
    return x
end
