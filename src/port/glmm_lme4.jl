# SPDX-License-Identifier: GPL-2.0-only
#
# The mixed-model fits of rma_glmm() as lme4::glmer() (lme4 2.0-1) computes them, so that the estimates agree
# with R where R's optimiser stops and not only at the exact maximum:
#   * penalised iteratively reweighted least squares (PIRLS) with lme4's step halving and stopping rule,
#   * the Laplace and the adaptive Gauss-Hermite deviance in lme4's form (Fisher weights, also for the
#     log and identity links of the measures RR, RD, PR, PLN),
#   * stage 1 (nAGQ = 0: theta only, beta profiled by PIRLS), stage 2 (Nelder-Mead over theta and beta),
#   * the central-difference Hessian (deriv12), the convergence checks and vcov() with its fallback.
#
# Provenance. The Nelder-Mead routine is a translation of lme4's src/optimizer.cpp, which is based on the
# files nldrmd.c and stop.c of NLopt 2.2.4 (Steven G. Johnson; Copyright (C) 2007-2011 Massachusetts Institute
# of Technology, MIT licence), with modifications Copyright (C) 2011 Douglas Bates, Martin Maechler and Ben
# Bolker. PIRLS, the deviance, the family functions and the surrounding logic follow lme4's src/external.cpp,
# src/predModule.cpp, src/respModule.cpp, src/glmFamily.cpp, R/modular.R, R/utilities.R, R/deriv.R, R/lmer.R
# (Copyright (C) Douglas Bates, Martin Maechler, Ben Bolker, Steve Walker; GPL >= 2).
# Stage 1 of glmer() uses minqa::bobyqa. For UM.FS and UM.RS it is the translation in src/port/bobyqa.jl
# (`_l4_stage1_bobyqa`, lanes jl-bobyqa-r2-13dec and jl-glmm-14dec); for the other routes a derivative-free search with the same start and bounds finds the
# same minimum of the same objective (see `_l4_stage1`).

using LinearAlgebra
using Printf: @sprintf

const _L4_EPS = eps(Float64)

"State of one glmer() fit: data, random-effects template and the PIRLS working quantities (lme4: merPredD + glmResp)."
mutable struct _L4Model
    fam::Symbol                 # :binom, :pois
    link::Symbol                # :logit, :log, :identity
    y::Vector{Float64}          # response (binomial: proportion)
    wt::Vector{Float64}         # prior weights (binomial: number of trials)
    X::Matrix{Float64}          # N x p
    Z::Matrix{Float64}          # N x q
    lamfn::Function             # theta -> Lambda (q x q)
    nth::Int
    lower::Vector{Float64}      # lower bounds of theta
    theta0::Vector{Float64}     # start of theta
    grp::Vector{Int}            # level of each observation (scalar random-effects term; used by nAGQ > 1)
    baseoff::Vector{Float64}
    tol::Float64                # tolPwrss
    maxit::Int
    # working state
    theta::Vector{Float64}
    ZL::Matrix{Float64}
    offset::Vector{Float64}
    eta::Vector{Float64}
    mu::Vector{Float64}
    u0::Vector{Float64}
    delu::Vector{Float64}
    delb::Vector{Float64}
    Lfac::Any
    ldL2::Float64
    RZX::Matrix{Float64}
    RX::Matrix{Float64}         # upper Cholesky factor of the downdated X'WX
    lp0::Vector{Float64}
    nAGQ::Int
    gq::Matrix{Float64}         # GHrule(nAGQ): z, w, ldnorm
    nfev::Int
end

function _L4Model(fam::Symbol, link::Symbol, x::AbstractVector, n::AbstractVector, X::AbstractMatrix, Z::AbstractMatrix,
                  lamfn::Function, theta0::Vector{Float64}, lower::Vector{Float64}, grp::Vector{Int}, off::AbstractVector;
                  tol::Float64=1e-7, maxit::Int=100)
    N = length(x)
    if fam === :binom
        wt = Float64.(n)
        y = [wt[i] == 0 ? 0.0 : x[i] / wt[i] for i in 1:N]
    else
        wt = ones(N); y = Float64.(x)
    end
    q = size(Z, 2); p = size(X, 2)
    return _L4Model(fam, link, y, wt, Matrix{Float64}(X), Matrix{Float64}(Z), lamfn, length(theta0), lower, copy(theta0), grp,
                    Float64.(off), tol, maxit, copy(theta0), Z * lamfn(theta0), Float64.(off), zeros(N), zeros(N), zeros(q),
                    zeros(q), zeros(p), nothing, NaN, zeros(q, p), zeros(p, p), zeros(N), 0, zeros(0, 3), 0)
end

# ---------------------------------------------------------------- family functions (lme4 src/glmFamily.cpp)

function _l4_linkfun(link::Symbol, mu)
    link === :logit && return log(mu / (1 - mu))
    link === :log && return log(mu)
    return mu
end
function _l4_linkinv(link::Symbol, eta)
    link === :logit && return max(_L4_EPS, min(1 - _L4_EPS, _gl_expit(eta)))
    link === :log && return max(exp(eta), _L4_EPS)
    return eta
end
function _l4_mueta(link::Symbol, eta)
    if link === :logit
        e = exp(-abs(eta))
        return max(e / (1 + e)^2, _L4_EPS)
    end
    link === :log && return max(exp(eta), _L4_EPS)
    return 1.0
end
_l4_variance(fam::Symbol, mu) = fam === :binom ? max(mu * (1 - mu), _L4_EPS) : mu

@inline function _l4_ylogy(y, mu)
    r = y / mu
    return y * (r == 0 ? 0.0 : (r < 0 ? NaN : log(r)))
end
function _l4_devresid(fam::Symbol, y, mu, wt)
    fam === :binom && return 2 * wt * (_l4_ylogy(y, mu) + _l4_ylogy(1 - y, 1 - mu))
    return 2 * wt * (_l4_ylogy(y, mu) - (y - mu))
end

# -2 * log density (the family's aic()); NaN outside the support of the mean, as dbinom() / dpois()
function _l4_aic(m::_L4Model)
    s = 0.0
    if m.fam === :binom
        for i in eachindex(m.y)
            n = round(m.wt[i]); n > 0 || continue
            x = round(m.wt[i] * m.y[i]); mu = m.mu[i]
            (mu < 0 || mu > 1 || isnan(mu)) && return NaN
            s += loggamma(n + 1) - loggamma(x + 1) - loggamma(n - x + 1) +
                 (x == 0 ? 0.0 : x * log(mu)) + (n - x == 0 ? 0.0 : (n - x) * log1p(-mu))
        end
    else
        for i in eachindex(m.y)
            mu = m.mu[i]; x = m.y[i]
            (mu < 0 || isnan(mu)) && return NaN
            s += m.wt[i] * ((x == 0 ? 0.0 : x * log(mu)) - mu - loggamma(x + 1))
        end
    end
    return -2s
end

_l4_resdev(m::_L4Model) = sum(_l4_devresid(m.fam, m.y[i], m.mu[i], m.wt[i]) for i in eachindex(m.y))

function _l4_update_mu!(m::_L4Model, gamma::AbstractVector)
    @inbounds for i in eachindex(m.eta)
        m.eta[i] = m.offset[i] + gamma[i]
        m.mu[i] = _l4_linkinv(m.link, m.eta[i])
    end
    return m
end
_l4_linpred(m::_L4Model) = m.X * m.delb .+ m.ZL * (m.u0 .+ m.delu)
_l4_sqrl(m::_L4Model) = sum(abs2, m.u0 .+ m.delu)
function _l4_set_theta!(m::_L4Model, theta)
    m.theta = Float64.(theta)
    m.ZL = m.Z * m.lamfn(m.theta)
    return m
end

# ---------------------------------------------------------------- PIRLS (lme4 src/external.cpp)

# The factor RX of the downdated V'V when its Cholesky factorisation in double precision fails. With a cell without
# events the search of glmer() visits points where a mean is at lme4's lower bound (2.2e-16) and V'V - RZX'RZX is
# positive definite by about one unit of rounding of its diagonal; a pivot is then zero or negative by rounding only,
# and lme4's error "Downdated VtV is not positive definite" would end a fit that R completes (22 December 2026:
# R gave that error in none of 2676 fits, lme4 2.0-1 on macOS arm64 and lme4 2.0-6 on x86-64 Linux; this file gave
# it in 1 of 892 on macOS arm64, table d26-t4, measure IRR, model UM.RS, and in none on x86-64 Linux). The matrix
# is formed and factored again from the same V and RZX in 256-bit arithmetic; `nothing` when it is not positive
# definite there either (lme4's error then stands). Not in lme4; no fit whose factorisation succeeds in double
# precision is touched.
function _l4_rx_wide(V::AbstractMatrix{Float64}, RZX::AbstractMatrix{Float64})
    Vb = BigFloat.(V); Rb = BigFloat.(RZX)
    F = cholesky(Hermitian(Vb' * Vb - Rb' * Rb); check=false)
    issuccess(F) || return nothing
    RX = Matrix{Float64}(F.U)
    return all(isfinite, RX) ? RX : nothing
end

# one working iteration; returns the penalised deviance at the updated mean
function _l4_wrkiter!(m::_L4Model, uonly::Bool)
    N = length(m.y); p = size(m.X, 2)
    me = [_l4_mueta(m.link, m.eta[i]) for i in 1:N]
    sw = [me[i] * sqrt(m.wt[i] / _l4_variance(m.fam, m.mu[i])) for i in 1:N]
    V = sw .* m.X
    M = sw .* m.ZL
    A = M' * M
    for j in axes(A, 1)
        A[j, j] += 1.0
    end
    all(isfinite, A) || throw(ErrorException("Cholesky factorisation of the random-effects system failed (non-finite weights)"))
    F = cholesky(Symmetric(A); check=false)
    issuccess(F) || throw(ErrorException("Cholesky factorisation of the random-effects system failed"))
    m.Lfac = F
    m.ldL2 = logdet(F)
    if p > 0
        m.RZX = F.L \ (M' * V)
        D = V' * V - m.RZX' * m.RZX
        G = all(isfinite, D) ? cholesky(Symmetric(D); check=false) : nothing
        if G !== nothing && issuccess(G)
            m.RX = Matrix(G.U)
        else
            RX = G === nothing ? nothing : _l4_rx_wide(V, m.RZX)
            RX === nothing && throw(ErrorException("Downdated VtV is not positive definite"))
            m.RX = RX
        end
    end
    wtres = [sw[i] * ((m.eta[i] - m.offset[i]) + (m.y[i] - m.mu[i]) / me[i]) for i in 1:N]
    Utr = M' * wtres
    cu = F.L \ (Utr .- m.u0)
    if uonly || p == 0
        fill!(m.delb, 0.0)
        m.delu = F.U \ cu
    else
        Vtr = V' * wtres
        m.delb = UpperTriangular(m.RX) \ (UpperTriangular(m.RX)' \ (Vtr .- m.RZX' * cu))
        m.delu = F.U \ (cu .- m.RZX * m.delb)
    end
    _l4_update_mu!(m, _l4_linpred(m))
    return _l4_resdev(m) + _l4_sqrl(m)
end

function _l4_pwrss!(m::_L4Model, uonly::Bool)
    oldpdev = floatmax(Float64)
    cvgd = false
    maxstephalfit = 20
    for _ in 1:m.maxit
        olddelu = copy(m.delu); olddelb = copy(m.delb)
        pdev = _l4_wrkiter!(m, uonly)
        if abs((oldpdev - pdev) / pdev) < m.tol
            cvgd = true
            break
        end
        if isnan(pdev) || pdev > oldpdev
            k = 0
            while k < maxstephalfit && (isnan(pdev) || pdev > oldpdev)
                m.delu = (olddelu .+ m.delu) ./ 2
                uonly || (m.delb = (olddelb .+ m.delb) ./ 2)
                _l4_update_mu!(m, _l4_linpred(m))
                pdev = _l4_resdev(m) + _l4_sqrl(m)
                k += 1
            end
            isnan(pdev) && throw(ErrorException("PIRLS loop resulted in NaN value"))
            (pdev - oldpdev) > m.tol &&
                throw(ErrorException("(maxstephalfit) PIRLS step-halvings failed to reduce deviance in pwrssUpdate"))
        end
        oldpdev = pdev
    end
    cvgd || throw(ErrorException("pwrssUpdate did not converge in (maxit) iterations"))
    return nothing
end

_l4_laplace(m::_L4Model) = m.ldL2 + _l4_sqrl(m) + _l4_aic(m)

# squared conditional modes plus the deviance residuals of each level
function _l4_devccol(m::_L4Model)
    u = m.u0 .+ m.delu
    ans = u .^ 2
    for i in eachindex(m.y)
        ans[m.grp[i]] += _l4_devresid(m.fam, m.y[i], m.mu[i], m.wt[i])
    end
    return ans
end

# adaptive Gauss-Hermite deviance (lme4: glmerAGQ); the saturated-model constants are not part of it
function _l4_agq(m::_L4Model)
    _l4_pwrss!(m, true)
    devc0 = _l4_devccol(m)
    q = length(m.u0)
    A = m.Lfac.L
    sd = [1 / A[j, j] for j in 1:q]
    mult = zeros(q)
    for r in axes(m.gq, 1)
        z = m.gq[r, 1]
        if z == 0
            mult .+= m.gq[r, 2]
        else
            m.u0 = z .* sd
            _l4_update_mu!(m, _l4_linpred(m))
            mult .+= exp.(-0.5 .* (_l4_devccol(m) .- devc0) .- m.gq[r, 3]) .* (m.gq[r, 2] / sqrt(2pi))
        end
    end
    m.u0 = zeros(q)
    _l4_update_mu!(m, _l4_linpred(m))
    return sum(devc0) + m.ldL2 - 2 * log(prod(mult))
end

# lme4::GHrule(): nodes, weights (summing to 1) and log normal density at the nodes
function _l4_ghrule(ord::Int)
    z, w = _gl_hermegauss(ord)
    z = [abs(v) < 1e-14 ? 0.0 : v for v in z]
    return hcat(z, w ./ sqrt(2pi), [-0.5 * log(2pi) - 0.5 * v^2 for v in z])
end

# ---------------------------------------------------------------- deviance functions (lme4: mkdevfun)

# first PIRLS run from the family's starting values (mkGlmerDevfun); sets lp0
function _l4_init!(m::_L4Model)
    N = length(m.y)
    mustart = m.fam === :binom ? [(m.wt[i] * m.y[i] + 0.5) / (m.wt[i] + 1) for i in 1:N] : m.y .+ 0.1
    m.offset = copy(m.baseoff)
    _l4_set_theta!(m, m.theta0)
    _l4_update_mu!(m, [_l4_linkfun(m.link, v) for v in mustart])
    _l4_pwrss!(m, false)
    m.lp0 = _l4_linpred(m)
    return m
end

function _l4_dev0(m::_L4Model, theta)
    m.nfev += 1
    _l4_update_mu!(m, m.lp0)
    _l4_set_theta!(m, theta)
    _l4_pwrss!(m, false)
    return _l4_laplace(m)
end

function _l4_devn(m::_L4Model, pars)
    m.nfev += 1
    m.offset = copy(m.baseoff)
    _l4_update_mu!(m, m.lp0)
    _l4_set_theta!(m, pars[1:m.nth])
    spars = pars[(m.nth + 1):end]
    m.offset = isempty(spars) ? copy(m.baseoff) : m.baseoff .+ m.X * spars
    if m.nAGQ < 2
        _l4_pwrss!(m, true)
        return _l4_laplace(m)
    end
    return _l4_agq(m)
end

# ---------------------------------------------------------------- stage 1: minimum over theta (R: minqa::bobyqa)

# one-dimensional minimum of f on [lo, Inf) near x0: bracketing by steps of `step`, then Brent's method
function _l4_min1d(f, x0::Float64, lo::Float64, step::Float64; xtol=1e-9)
    a = x0; fa = f(a)
    b = max(lo, x0 - step); fb = b == a ? fa : f(b)
    c = x0 + step; fc = f(c)
    # order so that the middle point is the lowest
    if fb <= fa && b < a
        while true                               # move down
            b == lo && break
            nb = max(lo, b - 2 * (a - b))
            fnb = f(nb)
            if fnb < fb
                c, fc = a, fa; a, fa = b, fb; b, fb = nb, fnb
            else
                c, fc = a, fa; a, fa = b, fb; b, fb = nb, fnb
                break
            end
        end
        if b == lo && fb <= fa
            # minimum may be at the bound: bracket [lo, a]
            c, fc = a, fa
            a, fa = b, fb
        end
    elseif fc < fa
        while true                               # move up
            nc = c + 2 * (c - a)
            fnc = f(nc)
            b, fb = a, fa; a, fa = c, fc; c, fc = nc, fnc
            fnc < fa || break
            c > 1e6 && break
        end
    end
    lo_, hi_ = min(b, c), max(b, c)
    # Brent's method on [lo_, hi_] started at the best point
    gold = 0.3819660112501051
    x = w = v = a; fx = fw = fv = fa
    d = e = 0.0
    for _ in 1:200
        xm = 0.5 * (lo_ + hi_)
        tol1 = xtol * abs(x) + 1e-12; tol2 = 2 * tol1
        abs(x - xm) <= tol2 - 0.5 * (hi_ - lo_) && break
        usegold = true
        if abs(e) > tol1
            r = (x - w) * (fx - fv); q_ = (x - v) * (fx - fw); p_ = (x - v) * q_ - (x - w) * r
            q_ = 2 * (q_ - r)
            q_ > 0 && (p_ = -p_)
            q_ = abs(q_)
            etemp = e; e = d
            if !(abs(p_) >= abs(0.5 * q_ * etemp) || p_ <= q_ * (lo_ - x) || p_ >= q_ * (hi_ - x))
                d = p_ / q_
                u = x + d
                (u - lo_ < tol2 || hi_ - u < tol2) && (d = xm >= x ? tol1 : -tol1)
                usegold = false
            end
        end
        if usegold
            e = x >= xm ? lo_ - x : hi_ - x
            d = gold * e
        end
        u = abs(d) >= tol1 ? x + d : x + (d >= 0 ? tol1 : -tol1)
        fu = f(u)
        if fu <= fx
            u >= x ? (lo_ = x) : (hi_ = x)
            v, fv = w, fw; w, fw = x, fx; x, fx = u, fu
        else
            u < x ? (lo_ = u) : (hi_ = u)
            if fu <= fw || w == x
                v, fv = w, fw; w, fw = u, fu
            elseif fu <= fv || v == x || v == w
                v, fv = u, fu
            end
        end
    end
    if lo > -Inf && x - lo < 1e-7 && x != lo        # at the bound
        flo = f(lo)
        flo <= fx && ((x, fx) = (lo, flo))
    end
    return x, fx
end

# R: optimizeGlmer(devfun, "bobyqa", start = theta0, nAGQ = 0). The minimum of the nAGQ = 0 deviance over theta;
# bobyqa's own path is not followed, its end point (rhoend = 2e-7) is the same minimum.
function _l4_stage1(m::_L4Model, start::Vector{Float64})
    f(th) = _l4_dev0(m, th)
    all(==(0.0), start) && (start = fill(0.001, length(start)))      # optwrap(): bobyqa cannot start at zero
    if m.nth == 1
        x, fx = _l4_min1d(t -> f([t]), start[1], m.lower[1], 0.2 * max(abs(start[1]), 1e-3))
        return [x], fx
    end
    x = copy(start)
    fx = f(x)
    for sweep in 1:60                              # cyclic coordinate search with a quasi-Newton step in between
        xold = copy(x); fold = fx
        for j in 1:m.nth
            step = sweep == 1 ? 0.2 * max(maximum(abs.(start)), 1e-3) : max(1e-3 * abs(x[j]), 1e-4)
            xj, fj = _l4_min1d(t -> (y = copy(x); y[j] = t; f(y)), x[j], m.lower[j], step)
            if fj <= fx
                x[j] = xj; fx = fj
            end
        end
        d = x .- xold
        if norm(d) > 0                             # line search along the sweep direction
            tmax = Inf
            for j in 1:m.nth
                d[j] < 0 && isfinite(m.lower[j]) && (tmax = min(tmax, (m.lower[j] - x[j]) / d[j]))
            end
            g(t) = f(max.(x .+ min(t, tmax) .* d, m.lower))
            t, ft = _l4_min1d(g, 0.0, -1.0, 0.5)
            if ft < fx
                x = max.(x .+ min(t, tmax) .* d, m.lower); fx = ft
            end
        end
        (norm(x .- xold) <= 1e-9 * (1 + norm(x)) && fold - fx <= 1e-12 * (1 + abs(fx))) && break
    end
    return x, fx
end

# Test hook (lane jl-bobyqa-r2-13dec): when set to a vector, `_l4_stage1_bobyqa` pushes [theta..., deviance] of every
# evaluation into it.
const _L4_STAGE1_LOG = Ref{Any}(nothing)

# R: optimizeGlmer(devfun, "bobyqa", start = theta0, nAGQ = 0) with glmer()'s stage-1 settings (boundary.tol = 0,
# calc.derivs = FALSE), i.e. lme4:::optwrap("bobyqa", devfun, start, lower, upper = Inf, adj = FALSE) and so
# minqa::bobyqa with its defaults (src/port/bobyqa.jl). The evaluation sequence is R's: minqa's checkObj, Powell's
# CALFUN calls, minqa's final fval, then optwrap's fn(opt$par) (done by the caller). Returns (theta, warnings).
# If BOBYQB would call Powell's RESCUE (not ported), the stage falls back to `_l4_stage1` and says so in a warning
# of the port.
function _l4_stage1_bobyqa(m::_L4Model, start::Vector{Float64})
    par = copy(start)
    all(==(0.0), par) && (par .= 0.001)                # optwrap(): if (all(par == 0)) par[] <- 0.001
    log = _L4_STAGE1_LOG[]
    f(th) = (v = _l4_dev0(m, th); log === nothing || push!(log, vcat(th, v)); v)
    r = try
        _bq_bobyqa(f, par; lower=m.lower, upper=fill(Inf, m.nth))
    catch e
        e isa BobyqaRescueNotPorted || rethrow()
        th, _ = _l4_stage1(m, start)
        return th, ["stage 1: bobyqa needed subroutine RESCUE, which is not ported; a one-dimensional search was used instead (port)"]
    end
    warns = String[]
    r.ierr != 0 && push!(warns, "convergence code $(r.ierr) from bobyqa: $(r.msg)")   # optwrap()
    return r.par, warns
end

# ---------------------------------------------------------------- stage 2: Nelder-Mead (lme4 src/optimizer.cpp)

_l4_close(a, b) = abs(a - b) <= 1e-13 * (abs(a) + abs(b))

function _l4_reflectpt!(xnew::Vector{Float64}, c::AbstractVector, scale::Float64, xold::AbstractVector, lb, ub)
    n = length(c)
    tmp = c .+ scale .* (c .- xold)
    equalc = true; equalold = true
    for i in 1:n
        newx = min(max(tmp[i], lb[i]), ub[i])
        equalc = equalc && _l4_close(newx, c[i])
        equalold = equalold && _l4_close(newx, xold[i])
        tmp[i] = newx
    end
    copyto!(xnew, tmp)
    return !(equalc || equalold)
end

"""
    _l4_nelder_mead(fn, x0, lb, ub, xst, xt; maxfun=10000) -> (par, fval, feval, code)

lme4's `Nelder_Mead()` (R/lmer.R and src/optimizer.cpp): reflection 1, expansion 2, contraction 0.5, shrink 0.5,
points pinned to the bounds, stop when every coordinate of the simplex lies within `xt` of the centroid.
`code` is lme4's `NM.result` (3: parameter values converged, 4: evaluation limit).
"""
function _l4_nelder_mead(fn, x0::Vector{Float64}, lb::Vector{Float64}, ub::Vector{Float64}, xst::Vector{Float64},
                         xt::Vector{Float64}; maxfun::Int=10000)
    n = length(x0)
    alpha = 1.0; beta = 0.5; gamm = 2.0; delta = 0.5
    (any(x0 .< lb) || any(x0 .> ub)) && throw(ErrorException("initial x is not a feasible point"))
    pts = repeat(x0, 1, n + 1)
    for i in 1:n
        j = i + 1
        pts[i, j] += xst[i]
        if pts[i, j] > ub[i]
            pts[i, j] = (ub[i] - x0[i] > abs(xst[i]) * 0.1) ? ub[i] : x0[i] - abs(xst[i])
        end
        if pts[i, j] < lb[i]
            if x0[i] - lb[i] > abs(xst[i]) * 0.1
                pts[i, j] = lb[i]
            else
                pts[i, j] = x0[i] + abs(xst[i])
                pts[i, j] > ub[i] && (pts[i, j] = 0.5 * ((ub[i] - x0[i] > x0[i] - lb[i] ? ub[i] : lb[i]) + x0[i]))
            end
        end
        _l4_close(pts[i, j], x0[i]) && throw(ErrorException("cannot generate feasible simplex"))
    end
    vals = fill(floatmin(Float64), n + 1)
    c = zeros(n); xcur = zeros(n); xeval = copy(x0); xbest = copy(x0)
    minf = Inf; fl = fh = 0.0; il = ih = 1; f_old = 0.0
    init_pos = 0
    stage = :restart
    nev = 0
    # status: 0 active, 3 xcvg, -4 evals
    function restart()
        il = 1; ih = 1; fl = vals[1]; fh = vals[1]
        for i in 2:(n + 1)
            vals[i] < fl && (fl = vals[i]; il = i)
            vals[i] > fh && (fh = vals[i]; ih = i)
        end
        c .= (vec(sum(pts; dims=2)) .- pts[:, ih]) ./ n
        conv = true
        for i in 1:n
            dev = maximum(abs(pts[i, j] - c[i]) for j in 1:(n + 1))
            ok = !isinf(dev) && (abs(dev) < xt[i] || abs(dev) < 1e-7 * abs(dev) * 0.5 || dev == 0.0)
            ok || (conv = false; break)
        end
        conv && return 3
        _l4_reflectpt!(xcur, c, alpha, pts[:, ih], lb, ub) || return 3
        xeval = copy(xcur)
        stage = :postreflect
        return 0
    end
    function newf(f)
        nev += 1
        if f < minf
            minf = f; xbest = copy(xeval)
        end
        nev > maxfun && return -4
        if init_pos <= n
            vals[init_pos + 1] = f
            init_pos += 1
            init_pos > n && return restart()
            xeval = pts[:, init_pos + 1]
            return 0
        end
        if stage === :restart
            return restart()
        elseif stage === :postreflect
            if f < fl
                _l4_reflectpt!(xeval, c, gamm, pts[:, ih], lb, ub) || return 3
                stage = :postexpand
                f_old = f
                return 0
            end
            if f < fh
                vals[ih] = f
                pts[:, ih] = xeval
                return restart()
            end
            _l4_reflectpt!(xcur, c, fh <= f ? -beta : beta, pts[:, ih], lb, ub) || return 3
            f_old = f
            xeval = copy(xcur)
            stage = :postcontract
            return 0
        elseif stage === :postexpand
            if f < vals[ih]
                pts[:, ih] = xeval
                vals[ih] = f
            else
                pts[:, ih] = xcur
                vals[ih] = f_old
            end
            return restart()
        else
            if f < f_old && f < fh
                pts[:, ih] = xeval
                vals[ih] = f
                return restart()
            end
            for i in 1:(n + 1)
                if i != il
                    _l4_reflectpt!(xeval, pts[:, il], -delta, pts[:, i], lb, ub) || return 3
                    pts[:, i] = xeval
                end
            end
            init_pos = 0
            xeval = pts[:, 1]
            return 0
        end
    end
    code = 0
    while code == 0
        code = newf(fn(copy(xeval)))
    end
    code == -4 && (code = 4)
    return xbest, minf, nev, code
end

# ---------------------------------------------------------------- derivatives and checks (lme4 R/deriv.R, R/checkConv.R)

function _l4_deriv12(fun, x::Vector{Float64}; delta=1e-4)
    nx = length(x)
    fx = fun(x)
    H = fill(NaN, nx, nx); g = zeros(nx)
    for j in 1:nx
        xa = copy(x); xa[j] += delta
        xs = copy(x); xs[j] -= delta
        fadd = fun(xa); fsub = fun(xs)
        H[j, j] = fadd / delta^2 - 2 * fx / (delta * delta) + fsub / delta^2
        g[j] = (fadd - fsub) / (delta + delta)
        for i in 1:(j - 1)
            xaa = copy(x); xaa[i] += delta; xaa[j] += delta
            xas = copy(x); xas[i] += delta; xas[j] -= delta
            xsa = copy(x); xsa[i] -= delta; xsa[j] += delta
            xss = copy(x); xss[i] -= delta; xss[j] -= delta
            H[i, j] = H[j, i] = fun(xaa) / (delta + delta)^2 - fun(xas) / (delta + delta)^2 - fun(xsa) / (delta + delta)^2 +
                                fun(xss) / (delta + delta)^2
        end
    end
    return g, H
end

# A diagonal entry of the finite-difference Hessian whose second difference is below the rounding error of the
# deviance (a fixed effect that has run off to -Inf: a cell without events) is rounding noise of either sign. Its
# sign decides between two branches of lme4: vcov from this Hessian (warning "large eigenvalue ratio"), or
# "degenerate Hessian" and the fallback to RX. Which one R takes is R's draw of that noise.
#   lme4-order path (glmm_lme4_exact.jl): the deviance is R's bit for bit, so the Hessian and the branch are R's.
#     Nothing is done there.
#   default path (this file): the draw cannot be reproduced. This is NOT in lme4:
#     1. An entry is suspect when its second difference is below 64 ulp of the deviance (`_l4_flat_hess(H, fx)`).
#        The deviance of glmer() is not smooth at that scale: PIRLS stops at a relative change of 1e-7 and starts
#        from the conditional modes of the previous evaluation, and second differences of pure noise of 60 ulp and
#        more were measured (22 December 2026).
#     2. A suspect entry is resolved when the same second difference taken with a step 16 times wider, divided by
#        256, is at least 4 ulp of the deviance (`_l4_flat_hess(H, fx, fun, x)`). A real curvature grows with the
#        square of the step, so this is the second difference that lme4's own step would show without the noise;
#        4 ulp is what an error of one ulp in each of the three deviance values (weights 1, 2, 1) can add up to.
#        Measured on 22 December 2026 against the rule of 21 December: the result changed in 29 of 1338 fits on
#        x86-64 Linux (measures OR, IRR, RR) and in 24 of 892 on macOS arm64 (OR, IRR), and every one of them
#        moved closer to R on macOS arm64 and to R on x86-64 Linux alike.
#     3. A Hessian with a suspect entry that is not resolved is not used for vcov and RX is returned (the branch R
#        takes when its draw is negative). Otherwise lme4's own logic runs on H as it is.
#     H itself, and the convergence messages computed from it, are left as lme4 would have them.
# Until 21 December 2026 a different rule ran on both paths (a negative noise entry was made positive when a wider
# step showed positive curvature at any step up to 1). It made the Hessian usable where R had fallen back to RX, and
# QE.Wld of model = "UM.RS" then differed from R by up to five orders of magnitude (COMPATIBILITY.md). From 21 to
# 22 December every suspect entry sent vcov to RX; the standard error of model = "UM.FS" then differed from R by up
# to 1 percent on tables where the entry was a real curvature of 8 to 64 ulp.
function _l4_flat_hess(H::Matrix{Float64}, fx::Float64; delta=1e-4)
    noise = 64 * eps(Float64) * abs(fx)
    return any(j -> abs(H[j, j]) * delta^2 < noise, axes(H, 1))
end

function _l4_flat_hess(H::Matrix{Float64}, fx::Float64, fun, x::Vector{Float64}; delta=1e-4)
    noise = 64 * eps(Float64) * abs(fx)
    f0 = NaN
    for j in axes(H, 1)
        abs(H[j, j]) * delta^2 < noise || continue
        isnan(f0) && (f0 = fun(x))
        h = 16 * delta
        xa = copy(x); xa[j] += h
        xs = copy(x); xs[j] -= h
        d2 = fun(xa) - 2 * f0 + fun(xs)
        d2 / 256 >= 4 * eps(Float64) * abs(f0) || return true
    end
    return false
end

# The rule used until 21 December 2026 (see above). No fit calls it any more; it is kept because the unit test of
# test/port/runtests_rma_glmm.jl still exercises it.
function _l4_flat_diag!(H::Matrix{Float64}, fun, x::Vector{Float64}; delta=1e-4)
    fx = fun(x)
    noise = 64 * eps(Float64) * abs(fx)
    for j in eachindex(x)
        (H[j, j] < 0 && abs(H[j, j]) * delta^2 < noise) || continue
        h = delta
        while h < 1.0
            h = min(10 * h, 1.0)
            xa = copy(x); xa[j] += h
            xs = copy(x); xs[j] -= h
            d2 = fun(xa) - 2 * fx + fun(xs)
            if abs(d2) > noise
                d2 > 0 && (H[j, j] = abs(H[j, j]))
                break
            end
        end
    end
    return H
end

const _L4_HELP = "\n  See ?lme4::convergence and ?lme4::troubleshooting."

function _l4_checkhess(H, tol, hesstype)
    msgs = String[]
    evd = try
        eigvals(Symmetric(H))
    catch
        return ["Problem with Hessian check (infinite or missing values?)"]
    end
    any(isnan, evd) && return ["Problem with Hessian check (infinite or missing values?)"]
    negative = count(<(-tol), evd)
    if negative > 0
        push!(msgs, "Model failed to converge: degenerate " * hesstype * " Hessian with $negative negative eigenvalues" * _L4_HELP)
    else
        zero = count(v -> abs(v) < tol, evd)
        if zero > 0 || !isposdef(Symmetric(H))
            push!(msgs, hesstype * " Hessian is numerically singular: parameters are not uniquely determined")
        else
            maximum(evd) * tol > 1 && push!(msgs, "Model is nearly unidentifiable: very large eigenvalue\n - Rescale variables?")
            minimum(evd) / maximum(evd) < tol && push!(msgs, "Model is nearly unidentifiable: large eigenvalue ratio\n - Rescale variables?")
        end
    end
    return msgs
end

# warnings of lme4's checkConv() (gradient tolerance 0.002, Hessian tolerance 1e-6)
function _l4_checkconv(g, H, coefs, lower, nth)
    warns = String[]
    minimum(coefs .- lower) < 1e-4 && return warns
    any(isnan, g) && return warns
    scgrad = try
        U = cholesky(Symmetric(H)).U
        U \ g
    catch
        nothing
    end
    if scgrad === nothing || any(isnan, scgrad)
        push!(warns, "unable to evaluate scaled gradient")
    else
        mm = maximum(min.(abs.(scgrad), abs.(g)))
        mm > 0.002 && push!(warns, "Model failed to converge with max|grad| = " * @sprintf("%g", mm) * " (tol = 0.002, component 1)" * _L4_HELP)
    end
    if length(coefs) > nth
        r = _l4_checkhess(H[(nth + 1):end, (nth + 1):end], 1e-6, "fixed-effect")
        isempty(r) || push!(warns, join(r, ";"))
    end
    r = _l4_checkhess(H, 1e-6, "")
    isempty(r) || push!(warns, join(r, ";"))
    return warns
end

# ---------------------------------------------------------------- glmer()

"""
    _l4_glmer(m::_L4Model; nAGQ=1, start=nothing, calc_derivs=true, check_conv=calc_derivs, maxfun=10000, boundary_tol=1e-5)

`lme4::glmer(..., nAGQ = nAGQ)` for the model held in `m` (`opt1`, `opt2`: the optimizers of the two stages,
"bobyqa" or "Nelder_Mead"; the other keywords are the `glmerControl()` entries of the same name). Returns a named tuple:
`beta`, `theta`, `vcov` (as `vcov.merMod`), `fval` (the deviance at the optimum, `-2 * logLik`), `dev_cond`
(`deviance()`, the sum of the deviance residuals at the conditional modes), `warnings`, `feval`, `nm_code`.
Errors of lme4 (PIRLS failures) are raised as `ErrorException`.
"""
function _l4_glmer(m::_L4Model; nAGQ::Int=1, start=nothing, calc_derivs::Bool=true, check_conv::Bool=calc_derivs, maxfun::Int=10000,
                   boundary_tol::Float64=1e-5, opt1::String="bobyqa", opt2::String="Nelder_Mead", stage1::Symbol=:search)
    warns = String[]
    p = size(m.X, 2)
    _l4_init!(m)
    th0 = start === nothing ? copy(m.theta0) : Float64.(start)
    if opt1 == "Nelder_Mead"                           # optwrap(adj = FALSE): xst = 0.02, xt = xst * 5e-4
        xs1 = fill(0.02, m.nth)
        th1, f1, _, c1 = _l4_nelder_mead(th -> _l4_dev0(m, th), th0, m.lower, fill(Inf, m.nth), xs1, xs1 .* 5e-4; maxfun)
        c1 == 4 && push!(warns, "failure to converge in $maxfun evaluations", "convergence code 4 from Nelder_Mead: failure to converge in $maxfun evaluations")
    elseif stage1 === :bobyqa                          # minqa::bobyqa, as R (used for UM.FS; see _l4_um_fs)
        th1, w1 = _l4_stage1_bobyqa(m, th0)
        append!(warns, w1)
    else
        th1, f1 = _l4_stage1(m, th0)
    end
    f1 = _l4_dev0(m, th1)                              # state at the optimum (optwrap's final call)
    unsc() = (Ri = inv(UpperTriangular(m.RX)); Ri * Ri')
    if nAGQ == 0
        for i in 1:m.nth                               # check.boundary
            dl = th1[i] - m.lower[i]
            if 0 < dl < boundary_tol
                par = copy(th1); par[i] = m.lower[i]
                _l4_dev0(m, par) < f1 && (th1[i] = m.lower[i])
            end
        end
        f1 = _l4_dev0(m, th1)
        return (beta=copy(m.delb), theta=copy(m.theta), vcov=p > 0 ? unsc() : zeros(0, 0), fval=f1, dev_cond=_l4_resdev(m),
                warnings=warns, feval=m.nfev, nm_code=0, hessian=nothing)
    end
    # ---- stage 2
    par0 = vcat(th1, m.delb)
    betaSD = p > 0 ? sqrt.(diag(unsc())) : Float64[]
    m.nAGQ = nAGQ
    m.gq = nAGQ > 1 ? _l4_ghrule(nAGQ) : zeros(1, 3)
    m.lp0 = _l4_linpred(m)
    lower = vcat(m.lower, fill(-Inf, p)); upper = fill(Inf, m.nth + p)
    xst = 0.2 .* vcat(fill(0.1, m.nth), min.(betaSD, 10.0))
    xt = xst .* 5e-4
    fn(x) = _l4_devn(m, x)
    nev0 = m.nfev
    if opt2 == "Nelder_Mead"
        par, fval, feval, code = _l4_nelder_mead(fn, par0, lower, upper, xst, xt; maxfun)
        if code == 4
            push!(warns, "failure to converge in $maxfun evaluations")
            push!(warns, "convergence code 4 from Nelder_Mead: failure to converge in $maxfun evaluations")
        end
    else
        par, fval = _l4_tightmin(fn, par0, lower)
        code = 0
    end
    singular = minimum(par .- lower) < 1e-4
    g = nothing; H = nothing; flat = false
    if calc_derivs && !singular
        g, H = _l4_deriv12(fn, par)
        if _l4_flat_hess(H, fval)                      # the wider steps run on a copy: they must not move the state of m
            mc = deepcopy(m)
            flat = _l4_flat_hess(H, fval, x -> _l4_devn(mc, x), par)
        end
    end
    fn(par)
    # check.boundary
    par_b = copy(par); changed = false
    for i in 1:m.nth
        dl = par[i] - lower[i]
        if 0 < dl < boundary_tol
            changed = true
            pp = copy(par); pp[i] = lower[i]
            fn(pp) < fval && (par_b[i] = lower[i])
        end
    end
    if changed
        par = par_b
        fval = fn(par)
    end
    calc_derivs && check_conv && H !== nothing && append!(warns, _l4_checkconv(g, H, par, lower, m.nth))
    beta = par[(m.nth + 1):end]
    theta = copy(m.theta)
    dev_cond = _l4_resdev(m)
    V = p > 0 ? unsc() : zeros(0, 0)
    if H !== nothing && p > 0
        Vh = try
            Hi = inv(H)[(m.nth + 1):end, (m.nth + 1):end]
            S = Hi .+ Hi'
            Matrix(Symmetric(S, :U))
        catch
            fill(NaN, p, p)
        end
        bad = flat || any(isnan, Vh) || minimum(eigvals(Symmetric(Vh))) <= 0   # flat: see _l4_flat_hess
        if bad
            push!(warns, "variance-covariance matrix computed from finite-difference Hessian is\nnot positive definite or contains NA values: falling back to var-cov estimated from RX")
        else
            V = Vh
        end
    end
    return (beta=beta, theta=theta, vcov=V, fval=fval, dev_cond=dev_cond, warnings=warns, feval=m.nfev - nev0, nm_code=code,
            hessian=H)
end

# ---------------------------------------------------------------- random-effects templates

# (1 | study) or (0 + group | study): one scalar term, q = number of studies
_l4_lam_scalar(q::Int) = th -> Matrix{Float64}(th[1] * I, q, q)
# (group || study): independent intercept and slope, q = 2k (intercepts first)
_l4_lam_diag2(k::Int) = th -> Matrix(Diagonal(vcat(fill(th[1], k), fill(th[2], k))))
# (group | study): correlated intercept and slope, q = 2k interleaved by study
function _l4_lam_us2(k::Int)
    return function (th)
        L = zeros(2k, 2k)
        for i in 1:k
            L[2i - 1, 2i - 1] = th[1]; L[2i, 2i - 1] = th[2]; L[2i, 2i] = th[3]
        end
        return L
    end
end

# ---------------------------------------------------------------- glmerControl() entries that rma_glmm() passes on

"""
The entries of `control\$glmerCtrl` that change the fit: optimizers of the two stages, `calc.derivs` (`nothing`: not given,
lme4's rule decides, see `_l4_derivs_rule`), `tolPwrss`, `optCtrl\$maxfun`, `boundary.tol`, `check.conv.nobsmax`, `check.conv.nparmax`.
"""
struct _L4Ctrl
    opt1::String
    opt2::String
    calc_derivs::Union{Nothing,Bool}
    tol::Float64
    maxfun::Int
    boundary_tol::Float64
    nobsmax::Float64
    nparmax::Float64
end
_L4Ctrl() = _L4Ctrl("bobyqa", "Nelder_Mead", nothing, 1e-7, 10000, 1e-5, 10000.0, 20.0)

"""
    _l4_derivs_rule(ctrl, nobs, npar) -> (calc_derivs, check_conv)

lme4 2.0-1, glmer(): `calc.derivs <- control\$calc.derivs %||% (nobs < check.conv.nobsmax && npar < check.conv.nparmax)` with
`nobs` the rows of the model frame and `npar` the number of second-stage parameters (theta and beta). Without the
derivatives there is no finite-difference Hessian (vcov() comes from RX) and no convergence check. checkConv() itself
skips the gradient and Hessian checks when `npar > check.conv.nparmax` (derivatives forced by `calc.derivs = TRUE`).
"""
function _l4_derivs_rule(ctrl::_L4Ctrl, nobs::Integer, npar::Integer)
    cd = ctrl.calc_derivs === nothing ? (nobs < ctrl.nobsmax && npar < ctrl.nparmax) : ctrl.calc_derivs
    return (cd, cd && !(npar > ctrl.nparmax))
end

function _l4_ctrl(d::AbstractDict)
    c = _L4Ctrl()
    opt1, opt2 = c.opt1, c.opt2
    if haskey(d, "optimizer")
        o = d["optimizer"]
        if o isa AbstractString
            opt1 = opt2 = String(o)
        else
            v = String.(collect(o))
            opt1 = v[1]; opt2 = length(v) > 1 ? v[2] : v[1]
        end
        for o_ in (opt1, opt2)
            o_ in ("bobyqa", "Nelder_Mead") ||
                throw(NotImplementedInPort("glmerCtrl optimizer '$o_' (available: \"bobyqa\", \"Nelder_Mead\")"))
        end
    end
    cd_ = get(d, "calc.derivs", nothing)
    oc = get(d, "optCtrl", nothing)
    maxfun = c.maxfun
    if oc !== nothing
        ocd = Dict{String,Any}(String(k) => v for (k, v) in (oc isa NamedTuple ? pairs(oc) : oc))
        haskey(ocd, "maxfun") && (maxfun = Int(ocd["maxfun"]))
    end
    return _L4Ctrl(opt1, opt2, cd_ === nothing ? nothing : cd_ === true, Float64(get(d, "tolPwrss", c.tol)), maxfun,
                   Float64(get(d, "boundary.tol", c.boundary_tol)), Float64(get(d, "check.conv.nobsmax", c.nobsmax)),
                   Float64(get(d, "check.conv.nparmax", c.nparmax)))
end

# tight minimum of `fn` from `x0` under lower bounds (stands for minqa::bobyqa with rhoend = 2e-7 in stage 2)
function _l4_tightmin(fn, x0::Vector{Float64}, lower::Vector{Float64})
    fg(x) = (fn(x), _gl_numgrad(fn, x, lower; eps=1e-5))
    x, f, _ = _gl_boxmin(fg, x0, lower; maxiter=500, gtol=1e-7)
    for _ in 1:3
        x2, f2, _ = _gl_boxmin(fg, x, lower; maxiter=500, gtol=1e-7)
        f2 < f - 1e-12 || break
        x, f = x2, f2
    end
    return x, f
end

"""
    _l4_fit(fam, link, x, n, X, Z, lamfn, theta0, lower, grp, off; nAGQ, ctrl, start) -> NamedTuple

One `glmer()` fit as rma_glmm() requests it (see `_l4_glmer`); `ctrl` is a `_L4Ctrl`.
"""
function _l4_fit(fam, link, x, n, X, Z, lamfn, theta0, lower, grp, off; nAGQ::Int=1, ctrl::_L4Ctrl=_L4Ctrl(), start=nothing,
                 stage1::Symbol=:search)
    calc_derivs, check_conv = _l4_derivs_rule(ctrl, length(x), length(theta0) + size(X, 2))
    if GlmmROrder.ON[] && nAGQ >= 1 && ctrl.opt2 == "Nelder_Mead"   # lme4's own arithmetic (glmm_lme4_exact.jl); stage 2 with bobyqa keeps the default path
        re = _l4x_re_structure(Z, lamfn, length(theta0))
        re === nothing ||
            return _l4x_glmer(fam, link, x, n, X, Z, lamfn, theta0, lower, grp, off, re; nAGQ, start,
                              calc_derivs, check_conv, maxfun=ctrl.maxfun, boundary_tol=ctrl.boundary_tol,
                              opt1=ctrl.opt1, opt2=ctrl.opt2, tol=ctrl.tol)
    end
    m = _L4Model(fam, link, x, n, X, Z, lamfn, theta0, lower, grp, off; tol=ctrl.tol)
    return _l4_glmer(m; nAGQ, start, calc_derivs, check_conv, maxfun=ctrl.maxfun, boundary_tol=ctrl.boundary_tol,
                     opt1=ctrl.opt1, opt2=ctrl.opt2, stage1)
end

# ---------------------------------------------------------------- the glmer() calls of rma.glmm()

_l4_out(r) = (converged=r.nm_code != 4, warnings=r.warnings)

# UM.FS: glmer(dat.grp ~ 0 + X.fit + study + (0 + group | study), nAGQ = nAGQ)
function _l4_um_fs(fam, link, Xfit, study_d, Zg, x_flat, n_flat, off_flat, k, p, nagq, ctrl)
    Z = study_d .* repeat(Float64.(Zg), k)
    r = _l4_fit(fam, link, x_flat, n_flat, hcat(Xfit, study_d), Z, _l4_lam_scalar(k), [1.0], [0.0], repeat(1:k; inner=2),
                off_flat; nAGQ=nagq, ctrl, stage1=:bobyqa)
    return (; beta=r.beta[1:p], vb=r.vcov[1:p, 1:p], tau2=r.theta[1]^2, dev_cond=r.dev_cond, ll=-r.fval / 2, _l4_out(r)...)
end

# UM.RS, fixed effects: glmer(dat.grp ~ 0 + X.fit + const + (1 | study), nAGQ = nAGQ)
function _l4_um_rs_fe(fam, link, Xfit, const_, study_d, x_flat, n_flat, off_flat, k, p, nagq, ctrl)
    r = _l4_fit(fam, link, x_flat, n_flat, hcat(Xfit, const_), study_d, _l4_lam_scalar(k), [1.0], [0.0],
                repeat(1:k; inner=2), off_flat; nAGQ=nagq, ctrl, stage1=:bobyqa)
    return (; beta=r.beta[1:p], vb=r.vcov[1:p, 1:p], sigma2=r.theta[1]^2, theta=r.theta[1], ll=-r.fval / 2, _l4_out(r)...)
end

# UM.RS, saturated model: glmer(dat.grp ~ 0 + X.QE + (1 | study), start = theta of the fixed-effects fit)
function _l4_um_rs_sat(fam, link, XQEk, study_d, x_flat, n_flat, off_flat, k, p, nagq, theta_fe, ctrl)
    r = _l4_fit(fam, link, x_flat, n_flat, XQEk, study_d, _l4_lam_scalar(k), [1.0], [0.0], repeat(1:k; inner=2), off_flat;
                nAGQ=nagq, ctrl, start=[theta_fe], stage1=:bobyqa)
    return (; ll=-r.fval / 2, b2=r.beta[(p + 2):end], vb2=r.vcov[(p + 2):end, (p + 2):end], _l4_out(r)...)
end

# UM.RS, ML: glmer(dat.grp ~ 0 + X.fit + const + (group || study))  or  (group | study) when cor = TRUE; Laplace
function _l4_um_rs_ml(fam, link, Xfit, const_, study_d, Zg, x_flat, n_flat, off_flat, k, p, cor, ctrl)
    if cor
        Z = zeros(2k, 2k)
        for i in 1:k, j in 1:2
            Z[2(i - 1) + j, 2i - 1] = 1.0
            Z[2(i - 1) + j, 2i] = Zg[j]
        end
        r = _l4_fit(fam, link, x_flat, n_flat, hcat(Xfit, const_), Z, _l4_lam_us2(k), [1.0, 0.0, 1.0], [0.0, -Inf, 0.0],
                    repeat(1:k; inner=2), off_flat; nAGQ=1, ctrl, stage1=:bobyqa)
        sigma2 = r.theta[1]^2
        # R: VarCorr() takes tcrossprod(Lambda) of the 2 x 2 block; vecLib's dsyrk fuses the second product of entry [2, 2]
        # (3000 of 3000 random blocks, lane jl-port-glmm). On lme4's arithmetic the same; the default path keeps the plain sum.
        tau2 = GlmmROrder.ON[] ? fma(r.theta[3], r.theta[3], r.theta[2] * r.theta[2]) : r.theta[2]^2 + r.theta[3]^2
        rho = r.theta[1] * r.theta[2] / sqrt(tau2 * sigma2)
    else
        Z = hcat(study_d, study_d .* repeat(Float64.(Zg), k))
        r = _l4_fit(fam, link, x_flat, n_flat, hcat(Xfit, const_), Z, _l4_lam_diag2(k), [1.0, 1.0], [0.0, 0.0],
                    repeat(1:k; inner=2), off_flat; nAGQ=1, ctrl, stage1=:bobyqa)
        sigma2 = r.theta[1]^2; tau2 = r.theta[2]^2; rho = missing
    end
    return (; beta=r.beta[1:p], vb=r.vcov[1:p, 1:p], tau2, sigma2, rho, ll=-r.fval / 2, _l4_out(r)...)
end

# conditional and one-group models: glmer(dat.grp ~ 0 + X.fit + (1 | study), offset, nAGQ = nAGQ)
function _l4_cond_ml(fam, link, X, x1, n1, off1, k, p, nagq, ctrl)
    r = _l4_fit(fam, link, x1, n1, X, Matrix{Float64}(I, k, k), _l4_lam_scalar(k), [1.0], [0.0], collect(1:k), off1;
                nAGQ=nagq, ctrl)
    return (; beta=r.beta, vb=r.vcov, tau2=r.theta[1]^2, theta=r.theta[1], dev_cond=r.dev_cond, ll=-r.fval / 2, _l4_out(r)...)
end
