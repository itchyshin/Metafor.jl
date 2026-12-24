# SPDX-License-Identifier: GPL-2.0-only
#
# Conditional model with the exact likelihood for odds ratios (rma.glmm(measure = "OR", model = "CM.EL")).
# Translated from metafor R/rma.glmm.r and R/misc.func.hidden.rma.glmm.r (5.3-4, pinned commit 0031b3e),
# Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
#
# The density of the conditional distribution of the number of events in group 1, given the total number of events,
# is the noncentral hypergeometric distribution (Fisher's). R takes it from BiasedUrn::dFNCHypergeo() (or from
# its own Liao-Rosen routine `.dnoncenhypergeom`); both are exact up to the requested precision, so this version
# evaluates the same probability mass function exactly (a stable log-sum-exp over the support).
# For the random-effects model the density is integrated against dnorm(logOR; mu_i, tau2) with the QUADPACK
# routine behind R's integrate() (`_qagi`, see quadpack_qagi.jl), i.e. the same quadrature nodes and error control.
# What is replaced: R's choice among 13 numerical optimisers (nlminb, optim, ...) by one optimiser (exact Newton for
# the models without tau^2; BFGS with the same objective for ML; where that BFGS stalls and the optimizer is
# nlminb, R's own nlminb() call is run through the translated PORT routine of nlminb_drmnf.jl, see `_glmm_fit_cmel`
# in rma_glmm.jl), and numDeriv::hessian() by a translation of its Richardson scheme (`_glmm_numderiv_hessian`).
# See PROVENANCE-glmm-datasets-util.md for the measured gaps.

using LinearAlgebra

# ---------------------------------------------------------------- noncentral hypergeometric mass function

struct CmelStudy
    a::Int            # observed count in cell a
    lo::Int           # support: lo:hi
    hi::Int
    lw0::Vector{Float64}   # log C(m1, x) + log C(m2, n - x) over the support
    # typed inner constructor: replaces the default untyped one, which would share its
    # signature with CmelStudy(ai, bi, ci, di) below (method overwriting breaks precompilation)
    CmelStudy(a::Int, lo::Int, hi::Int, lw0::Vector{Float64}) = new(a, lo, hi, lw0)
end

function CmelStudy(ai, bi, ci, di)
    m1 = round(Int, ai + bi); m2 = round(Int, ci + di); n = round(Int, ai + ci); a = round(Int, ai)
    lo = max(0, n - m2); hi = min(n, m1)
    lc(nn, kk) = loggamma(nn + 1) - loggamma(kk + 1) - loggamma(nn - kk + 1)
    lw0 = [lc(m1, x) + lc(m2, n - x) for x in lo:hi]
    return CmelStudy(a, lo, hi, lw0)
end

const _GLMM_POW = 12.0
_glmm_clamp_logor(t) = clamp(t, -_GLMM_POW * log(10), _GLMM_POW * log(10))

# log of P(X = a | odds ratio exp(t)), mean and variance of X
function _glmm_lpmf(s::CmelStudy, t::Real)
    t = _glmm_clamp_logor(t)
    mx = -Inf
    @inbounds for (j, x) in enumerate(s.lo:s.hi)
        v = s.lw0[j] + x * t
        v > mx && (mx = v)
    end
    z = 0.0
    @inbounds for (j, x) in enumerate(s.lo:s.hi)
        z += exp(s.lw0[j] + x * t - mx)
    end
    return s.lw0[s.a - s.lo + 1] + s.a * t - mx - log(z)
end

# R: .dnoncenhypergeom(x, n1, n2, m1, psi) (misc.func.hidden.rma.glmm.r; the routine of Liao and Rosen): the mass at x of
# Fisher's noncentral hypergeometric distribution, computed as R does (ratios from the mode outwards, then normalised).
# Used for control = list(dnchgcalc = "dnoncenhypergeom"), where the fit follows R's own steps (see `_glmm_fit_cmel`).
function _glmm_dnoncenhypergeom(x::Int, n1::Int, n2::Int, m1::Int, psi::Float64)
    ll = max(0, m1 - n2); uu = min(n1, m1)
    a = psi - 1
    b = -((m1 + n1 + 2) * psi + n2 - m1)
    c = psi * (n1 + 1) * (m1 + 1)
    q = b + sign(b) * sqrt(b * b - 4 * a * c)
    q = -q / 2
    md = trunc(c / q)
    (uu >= md && md >= ll) || (md = trunc(q / a))
    mode = Int(md)
    rf(i) = (n1 - i + 1) * (m1 - i + 1) / i / (n2 - m1 + i) * psi
    pv = ones(uu - ll + 1); shift = 1 - ll
    if mode < uu
        acc = 1.0
        for i in (mode + 1):uu
            acc *= rf(i); pv[i + shift] = acc
        end
    end
    if mode > ll
        acc = 1.0
        for i in mode:-1:(ll + 1)
            acc *= 1 / rf(i); pv[i - 1 + shift] = acc
        end
    end
    tot = 0.0
    for v in pv
        tot += v
    end
    pv[x + shift] / tot
end

function _glmm_mean_var(s::CmelStudy, t::Real)
    t = _glmm_clamp_logor(t)
    mx = -Inf
    @inbounds for (j, x) in enumerate(s.lo:s.hi)
        v = s.lw0[j] + x * t
        v > mx && (mx = v)
    end
    z = 0.0; m1 = 0.0; m2 = 0.0
    @inbounds for (j, x) in enumerate(s.lo:s.hi)
        w = exp(s.lw0[j] + x * t - mx)
        z += w; m1 += w * x; m2 += w * x * x
    end
    mu = m1 / z
    return mu, max(m2 / z - mu^2, 0.0)
end

# ---------------------------------------------------------------- objective functions (negative log likelihoods)

"-log likelihood of the FE conditional model at beta (X.fit beta = log odds ratios)."
function _glmm_nll_fe(st::Vector{CmelStudy}, X::AbstractMatrix, beta::AbstractVector)
    mu = X * beta
    return -sum(_glmm_lpmf(st[i], mu[i]) for i in eachindex(st))
end

# analytic gradient and Hessian of the FE objective (d/dt log pmf = a - E[X]; d2/dt2 = -Var[X])
function _glmm_fe_derivs(st::Vector{CmelStudy}, X::AbstractMatrix, beta::AbstractVector)
    mu = X * beta
    g = zeros(length(beta)); H = zeros(length(beta), length(beta))
    for i in eachindex(st)
        m, v = _glmm_mean_var(st[i], mu[i])
        xi = view(X, i, :)
        g .-= (st[i].a - m) .* xi
        H .+= v .* (xi * xi')
    end
    return g, H
end

# Exact Hessian of the FE objective: sum_i Var_i[X] x_i x_i' at the log odds ratios X beta (the observed information of the
# conditional likelihood; the variance is enumerated over the support). A log odds ratio outside R's clamp (+-12 log(10),
# `_glmm_clamp_logor`) adds nothing, as the clamped objective is flat there. Used in place of R's numDeriv Hessian with
# 16 Richardson steps, whose value is dominated by rounding noise (JLFIX13.md).
function _glmm_fe_hessian(st::Vector{CmelStudy}, X::AbstractMatrix, beta::AbstractVector)
    mu = X * beta
    H = zeros(length(beta), length(beta))
    lim = _GLMM_POW * log(10)
    for i in eachindex(st)
        abs(mu[i]) > lim && continue
        _, v = _glmm_mean_var(st[i], mu[i])
        xi = view(X, i, :)
        H .+= v .* (xi * xi')
    end
    return H
end

"-log likelihood of the RE conditional model at (beta, log tau2); the integral is R's integrate()."
function _glmm_nll_re(st::Vector{CmelStudy}, X::AbstractMatrix, par::AbstractVector; rel_tol=eps(Float64)^0.25,
                    subdivisions=100)
    p = size(X, 2)
    beta = par[1:p]; tau2 = exp(par[p + 1]); sd = sqrt(tau2)
    mu = X * beta
    s = 0.0
    for i in eachindex(st)
        f = t -> exp(_glmm_lpmf(st[i], t)) * exp(-0.5 * ((t - mu[i]) / sd)^2) / (sd * sqrt(2pi))
        val, abserr, ier = _qagi(f; epsabs=rel_tol, epsrel=rel_tol, limit=subdivisions)
        s += val > 0 ? log(val) : -Inf
    end
    return -s
end

# ---------------------------------------------------------------- numDeriv::hessian (Richardson) and pracma::hessian

"""
    _glmm_numderiv_hessian(f, x; d=0.1, eps=1e-4, r=16, v=2, zero_tol=sqrt(eps()/7e-7)) -> Matrix

Translation of `numDeriv::hessian(f, x, method.args = list(...))` (method "Richardson", genD.default).
"""
function _glmm_numderiv_hessian(f, x::AbstractVector; d=0.1, eps_=1e-4, r=16, v=2.0, zero_tol=sqrt(eps(Float64) / 7e-7))
    p = length(x)
    f0 = f(x)
    h0 = abs.(d .* x) .+ eps_ .* (abs.(x) .< zero_tol)
    Hdiag = zeros(p)
    D2 = zeros(p, p)
    function richardson(vals)
        a = copy(vals)
        for m in 1:(r - 1)
            a = (a[2:(r + 1 - m)] .* 4.0^m .- a[1:(r - m)]) ./ (4.0^m - 1)
        end
        return a[1]
    end
    unit(i, h) = (z = zeros(p); z[i] = h; z)
    for i in 1:p
        h = copy(h0)
        Haprox = zeros(r)
        for k in 1:r
            f1 = f(x .+ unit(i, h[i])); f2 = f(x .- unit(i, h[i]))
            Haprox[k] = (f1 - 2 * f0 + f2) / h[i]^2
            h = h ./ v
        end
        Hdiag[i] = richardson(Haprox)
    end
    for i in 1:p
        D2[i, i] = Hdiag[i]
        for j in 1:(i - 1)
            h = copy(h0)
            Daprox = zeros(r)
            for k in 1:r
                f1 = f(x .+ unit(i, h[i]) .+ unit(j, h[j])); f2 = f(x .- unit(i, h[i]) .- unit(j, h[j]))
                Daprox[k] = (f1 - 2 * f0 + f2 - Hdiag[i] * h[i]^2 - Hdiag[j] * h[j]^2) / (2 * h[i] * h[j])
                h = h ./ v
            end
            D2[i, j] = D2[j, i] = richardson(Daprox)
        end
    end
    return D2
end

# pracma::hessian(f, x0, h): central differences with step h (the second differences of pracma, via hessian()
# = Taylor quotient of f at x0 +- h e_i and x0 +- h e_i +- h e_j; here h is multiplied by 1 as in pracma)
function _glmm_pracma_hessian(f, x::AbstractVector; h=eps(Float64)^(1 / 4))
    p = length(x)
    H = zeros(p, p)
    f0 = f(x)
    e(i) = (z = zeros(p); z[i] = h; z)
    for i in 1:p
        H[i, i] = (f(x .+ e(i)) - 2 * f0 + f(x .- e(i))) / h^2
        for j in 1:(i - 1)
            H[i, j] = H[j, i] = (f(x .+ e(i) .+ e(j)) - f(x .+ e(i) .- e(j)) - f(x .- e(i) .+ e(j)) + f(x .- e(i) .- e(j))) / (4h^2)
        end
    end
    return H
end

# ---------------------------------------------------------------- optimisation

# damped Newton on the FE objective (exact derivatives); returns (par, nll, iterations, evaluations, converged)
function _glmm_fit_fe(st::Vector{CmelStudy}, X::AbstractMatrix, start::AbstractVector; maxit=200, tol=1e-10)
    beta = Float64.(start)
    f = _glmm_nll_fe(st, X, beta)
    evals = 1
    for it in 1:maxit
        g, H = _glmm_fe_derivs(st, X, beta)
        norm(g, Inf) < tol && return beta, f, it - 1, evals, true
        step = try
            H \ g
        catch
            g
        end
        t = 1.0
        newbeta = beta .- step
        fn = _glmm_nll_fe(st, X, newbeta); evals += 1
        while !(isfinite(fn) && fn <= f + 1e-12 * abs(f)) && t > 1e-10
            t /= 2
            newbeta = beta .- t .* step
            fn = _glmm_nll_fe(st, X, newbeta); evals += 1
        end
        beta = newbeta; f = fn
    end
    return beta, f, maxit, evals, false
end

# BFGS on a smooth objective with central-difference gradient (unconstrained); returns (par, f, evals, converged)
function _glmm_minimize(fun, x0::Vector{Float64}; maxiter=300, gtol=1e-7, h=1e-5)
    n = length(x0)
    evals = Ref(0)
    ff(x) = (evals[] += 1; fun(x))
    function fg(x)
        f0 = ff(x)
        g = zeros(n)
        for i in 1:n
            e = zeros(n); e[i] = h * max(1.0, abs(x[i]))
            g[i] = (ff(x .+ e) - ff(x .- e)) / (2 * e[i])
        end
        return f0, g
    end
    x = copy(x0); f, g = fg(x)
    B = Matrix{Float64}(I, n, n)
    conv = false
    for _ in 1:maxiter
        norm(g, Inf) < gtol && (conv = true; break)
        d = -B * g
        dot(d, g) >= 0 && (B = Matrix{Float64}(I, n, n); d = -g)
        t = 1.0; ok = false; xn = x; fn = f; gn = g
        while t > 1e-14
            xn = x .+ t .* d
            fn = ff(xn)
            if isfinite(fn) && fn <= f + 1e-4 * t * dot(g, d)
                ok = true; break
            end
            t /= 2
        end
        ok || break
        _, gn = fg(xn)
        s = xn .- x; y = gn .- g; sy = dot(s, y)
        if sy > 1e-14
            rho = 1 / sy
            B = (I - rho * s * y') * B * (I - rho * y * s') + rho * s * s'
        end
        fprev = f
        x, f, g = xn, fn, gn
        abs(fprev - f) <= 1e-15 * (1 + abs(f)) && norm(g, Inf) < 1e-4 && (conv = true; break)
    end
    return x, f, evals[], conv
end
