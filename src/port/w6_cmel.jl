# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W6: conditional model with the exact likelihood for odds ratios (rma.glmm(measure = "OR", model = "CM.EL")).
# Ported from metafor R/rma.glmm.r and R/misc.func.hidden.rma.glmm.r (5.3-4, pinned commit 0031b3e),
# Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
#
# The density of the conditional distribution of the number of events in group 1, given the total number of events,
# is the noncentral hypergeometric distribution (Fisher's). R takes it from BiasedUrn::dFNCHypergeo() (or from
# its own Liao-Rosen routine `.dnoncenhypergeom`); both are exact up to the requested precision, so the port
# evaluates the same probability mass function exactly (a stable log-sum-exp over the support).
# For the random-effects model the density is integrated against dnorm(logOR; mu_i, tau2) with the QUADPACK
# routine behind R's integrate() (`_qagi`, see quadpack_qagi.jl), i.e. the same quadrature nodes and error control.
# What is replaced: R's choice among 13 numerical optimisers (nlminb, optim, ...) by one optimiser (exact Newton for
# the models without tau^2; BFGS with the same objective for ML), and numDeriv::hessian() by a port of its
# Richardson scheme (`_w6_numderiv_hessian`). See PROVENANCE-W6-julia.md for the measured gaps.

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

const _W6_POW = 12.0
_w6_clamp_logor(t) = clamp(t, -_W6_POW * log(10), _W6_POW * log(10))

# log of P(X = a | odds ratio exp(t)), mean and variance of X
function _w6_lpmf(s::CmelStudy, t::Real)
    t = _w6_clamp_logor(t)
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

function _w6_mean_var(s::CmelStudy, t::Real)
    t = _w6_clamp_logor(t)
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
function _w6_nll_fe(st::Vector{CmelStudy}, X::AbstractMatrix, beta::AbstractVector)
    mu = X * beta
    return -sum(_w6_lpmf(st[i], mu[i]) for i in eachindex(st))
end

# analytic gradient and Hessian of the FE objective (d/dt log pmf = a - E[X]; d2/dt2 = -Var[X])
function _w6_fe_derivs(st::Vector{CmelStudy}, X::AbstractMatrix, beta::AbstractVector)
    mu = X * beta
    g = zeros(length(beta)); H = zeros(length(beta), length(beta))
    for i in eachindex(st)
        m, v = _w6_mean_var(st[i], mu[i])
        xi = view(X, i, :)
        g .-= (st[i].a - m) .* xi
        H .+= v .* (xi * xi')
    end
    return g, H
end

"-log likelihood of the RE conditional model at (beta, log tau2); the integral is R's integrate()."
function _w6_nll_re(st::Vector{CmelStudy}, X::AbstractMatrix, par::AbstractVector; rel_tol=eps(Float64)^0.25,
                    subdivisions=100)
    p = size(X, 2)
    beta = par[1:p]; tau2 = exp(par[p + 1]); sd = sqrt(tau2)
    mu = X * beta
    s = 0.0
    for i in eachindex(st)
        f = t -> exp(_w6_lpmf(st[i], t)) * exp(-0.5 * ((t - mu[i]) / sd)^2) / (sd * sqrt(2pi))
        val, abserr, ier = _qagi(f; epsabs=rel_tol, epsrel=rel_tol, limit=subdivisions)
        s += val > 0 ? log(val) : -Inf
    end
    return -s
end

# ---------------------------------------------------------------- numDeriv::hessian (Richardson) and pracma::hessian

"""
    _w6_numderiv_hessian(f, x; d=0.1, eps=1e-4, r=16, v=2, zero_tol=sqrt(eps()/7e-7)) -> Matrix

Port of `numDeriv::hessian(f, x, method.args = list(...))` (method "Richardson", genD.default).
"""
function _w6_numderiv_hessian(f, x::AbstractVector; d=0.1, eps_=1e-4, r=16, v=2.0, zero_tol=sqrt(eps(Float64) / 7e-7))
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
function _w6_pracma_hessian(f, x::AbstractVector; h=eps(Float64)^(1 / 4))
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
function _w6_fit_fe(st::Vector{CmelStudy}, X::AbstractMatrix, start::AbstractVector; maxit=200, tol=1e-10)
    beta = Float64.(start)
    f = _w6_nll_fe(st, X, beta)
    evals = 1
    for it in 1:maxit
        g, H = _w6_fe_derivs(st, X, beta)
        norm(g, Inf) < tol && return beta, f, it - 1, evals, true
        step = try
            H \ g
        catch
            g
        end
        t = 1.0
        newbeta = beta .- step
        fn = _w6_nll_fe(st, X, newbeta); evals += 1
        while !(isfinite(fn) && fn <= f + 1e-12 * abs(f)) && t > 1e-10
            t /= 2
            newbeta = beta .- t .* step
            fn = _w6_nll_fe(st, X, newbeta); evals += 1
        end
        beta = newbeta; f = fn
    end
    return beta, f, maxit, evals, false
end

# BFGS on a smooth objective with central-difference gradient (unconstrained); returns (par, f, evals, converged)
function _w6_minimize(fun, x0::Vector{Float64}; maxiter=300, gtol=1e-7, h=1e-5)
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
