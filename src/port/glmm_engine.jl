# SPDX-License-Identifier: GPL-2.0-only
#
# Likelihood engine for rma_glmm(). It replaces the R calls glm() and lme4::glmer() used by rma.glmm() in
# metafor 5.3-4 (pinned commit 0031b3e). See PROVENANCE-S6.md (slice S6) and PROVENANCE-glmm-datasets-util.md .
#
# Every study i is a cluster of `m` cells (m = 2: group 1 and group 2 of the unconditional two-group models;
# m = 1: conditional and one-group models). Conditional on the random effects u_i ~ N(0, I_d) (scaled as in
# lme4: b_i = L u_i), the cell counts are
#
#     x_ij ~ Binomial(n_ij, expit(eta0_ij + off_ij + (ZL u_i)_j))    (family :binom)
#     x_ij ~ Poisson(exp(eta0_ij + off_ij + (ZL u_i)_j))              (family :pois),   ZL = Z * L   (m x d),
#
# and each cluster likelihood is integrated by adaptive Gauss-Hermite quadrature (d = 1, nAGQ > 1) or by the
# Laplace approximation (nAGQ = 1, any d): the two integrators glmer() offers. The log likelihood includes the
# cell constants (binomial coefficient / log x!), i.e. it is on the scale of logLik(glm()).
# The plain GLMs follow R's glm.fit() iteration by iteration (same start values, stopping rule, link clamping).

using LinearAlgebra

# ---------------------------------------------------------------- small numerics

_gl_expit(x) = x >= 0 ? inv(1 + exp(-x)) : (e = exp(x); e / (1 + e))
_gl_log1pexp(x) = x > 0 ? x + log1p(exp(-x)) : log1p(exp(x))
_gl_xlogy(x, y) = x == 0 ? 0.0 : x * log(y)

# Gauss-Hermite nodes/weights for the weight function exp(-z^2/2) (numpy's hermegauss; weights sum to sqrt(2 pi))
function _gl_hermegauss(m::Int)
    m == 1 && return [0.0], [sqrt(2pi)]
    J = SymTridiagonal(zeros(m), [sqrt(i) for i in 1:(m - 1)])
    F = eigen(J)
    return F.values, sqrt(2pi) .* F.vectors[1, :] .^ 2
end

# ---------------------------------------------------------------- cell functions

# log likelihood of one cell without its constant
@inline _gl_cell(fam::Symbol, x, n, eta) =
    fam === :binom ? x * eta - n * _gl_log1pexp(eta) : x * eta - exp(min(eta, 700.0))

# mean and weight (variance) of one cell
@inline function _gl_mean_w(fam::Symbol, n, eta)
    if fam === :binom
        p = _gl_expit(eta)
        return n * p, n * p * (1 - p)
    end
    e = exp(min(eta, 700.0))
    return e, e
end

# constant of one cell's log likelihood
_gl_const(fam::Symbol, x, n) =
    fam === :binom ? loggamma(n + 1) - loggamma(x + 1) - loggamma(n - x + 1) : -loggamma(x + 1)

# deviance contribution of one cell at linear predictor eta
function _gl_dev_cell(fam::Symbol, x, n, eta)
    if fam === :binom
        mu = _gl_expit(eta)
        s = 0.0
        x > 0 && (s += x * log(x / (n * mu)))
        n - x > 0 && (s += (n - x) * log((n - x) / (n * (1 - mu))))
        return 2s
    end
    mu = exp(min(eta, 700.0))
    return x > 0 ? 2 * (x * log(x / mu) - (x - mu)) : 2mu
end

_gl_deviance(x, n, eta) = sum(_gl_dev_cell(:binom, x[i], n[i], eta[i]) for i in eachindex(x))   # binomial (pilot name)

# ---------------------------------------------------------------- plain GLM = R's glm.fit()

const _GL_THRESH = 30.0
const _GL_INVEPS = 1 / eps(Float64)

function _gl_family(fam::Symbol, link::Symbol=(fam === :binom ? :logit : :log))
    if fam === :binom
        if link === :logit
            linkfun = mu -> log(mu / (1 - mu))
            linkinv = function (eta)
                t = eta < -_GL_THRESH ? eps(Float64) : (eta > _GL_THRESH ? _GL_INVEPS : exp(eta))
                return t / (1 + t)
            end
            mueta = function (eta)
                (eta > _GL_THRESH || eta < -_GL_THRESH) && return eps(Float64)
                o = 1 + exp(eta)
                return exp(eta) / (o * o)
            end
        elseif link === :log                      # R: make.link("log")
            linkfun = mu -> log(mu)
            linkinv = eta -> max(exp(eta), eps(Float64))
            mueta = eta -> max(exp(eta), eps(Float64))
        else                                      # R: make.link("identity")
            linkfun = mu -> mu
            linkinv = eta -> eta
            mueta = eta -> 1.0
        end
        variance = mu -> mu * (1 - mu)
        validmu = mu -> isfinite(mu) && mu > 0 && mu < 1
        devres = function (y, mu, wt)             # R: binomial_dev_resids (NaN for a mean outside [0, 1])
            ylogy(a, b) = a != 0 ? (a / b < 0 ? NaN : a * log(a / b)) : 0.0
            return 2 * wt * (ylogy(y, mu) + ylogy(1 - y, 1 - mu))
        end
        return (; linkfun, linkinv, mueta, variance, validmu, devres)
    end
    linkfun = mu -> log(mu)
    linkinv = eta -> max(exp(eta), eps(Float64))
    mueta = eta -> max(exp(eta), eps(Float64))
    variance = mu -> mu
    validmu = mu -> isfinite(mu) && mu > 0
    devres = (y, mu, wt) -> 2 * wt * ((y == 0 ? 0.0 : y * log(y / mu)) - (y - mu))
    return (; linkfun, linkinv, mueta, variance, validmu, devres)
end

# ---------------------------------------------------------------- R's least-squares step of glm.fit()

# glm.fit() solves each IRLS step with .Call(C_Cdqrls, x * w, z * w, min(1e-7, epsilon / 1000)): LINPACK dqrdc2
# (Householder QR with R's limited column pivoting) and dqrsl, on top of the BLAS routines dnrm2, ddot and daxpy, and
# then forms eta <- x %*% start (dgemv). Translated here with the arithmetic of R's reference BLAS (R 4.6.0,
# libRblas.0.dylib: dnrm2 is LAPACK 3.10's dnrm2.f90 with Blue's scaling; products are accumulated with fused
# multiply-add, as gfortran compiles them on arm64). With this, the fitted probabilities of a saturated identity- or
# log-link binomial model, which equal 0 or 1 exactly in exact arithmetic, carry the same rounding (sign and size) as
# R with its reference BLAS, and so R's validity check (0 < mu < 1) gives the same verdict; checked bit for bit on
# dat.egger2001, dat.laopaiboon2015 and dat.li2007 (JLFIX13.md). R with Apple's vecLib BLAS rounds differently.
function _ref_dnrm2(x::AbstractVector{Float64})
    tsml = 2.0^-511; tbig = 2.0^486; ssml = 2.0^537; sbig = 2.0^-538
    notbig = true; asml = 0.0; amed = 0.0; abig = 0.0
    @inbounds for v in x
        ax = abs(v)
        if ax > tbig
            abig = fma(ax * sbig, ax * sbig, abig); notbig = false
        elseif ax < tsml
            notbig && (asml = fma(ax * ssml, ax * ssml, asml))
        else
            amed = fma(ax, ax, amed)
        end
    end
    if abig > 0
        (amed > 0 || isnan(amed)) && (abig = fma(amed * sbig, sbig, abig))
        return (1 / sbig) * sqrt(abig)
    elseif asml > 0
        if amed > 0 || isnan(amed)
            amed = sqrt(amed); asml = sqrt(asml) / ssml
            ymin, ymax = asml > amed ? (amed, asml) : (asml, amed)
            return sqrt(ymax^2 * (1 + (ymin / ymax)^2))
        end
        return (1 / ssml) * sqrt(asml)
    end
    return sqrt(amed)
end
function _ref_ddot(a::AbstractVector{Float64}, b::AbstractVector{Float64})
    s = 0.0
    @inbounds for i in eachindex(a, b)
        s = fma(a[i], b[i], s)
    end
    return s
end

# Cdqrls(x, y, tol): coefficients (0 for the columns dqrdc2 pivots out) and the rank
function _gl_dqrls(A::AbstractMatrix, y::AbstractVector; tol::Float64=1e-11)
    x = Matrix{Float64}(A); n, p = size(x)
    qraux = zeros(p); work1 = zeros(p); work2 = zeros(p); jpvt = collect(1:p)
    for j in 1:p
        qraux[j] = _ref_dnrm2(view(x, :, j)); work1[j] = qraux[j]; work2[j] = qraux[j] == 0 ? 1.0 : qraux[j]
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
        nrmxl = _ref_dnrm2(view(x, l:n, l))
        nrmxl == 0 && continue
        x[l, l] != 0 && (nrmxl = copysign(nrmxl, x[l, l]))
        sc = 1.0 / nrmxl
        for i in l:n
            x[i, l] *= sc
        end
        x[l, l] = 1.0 + x[l, l]
        for j in (l + 1):p
            t = -_ref_ddot(view(x, l:n, l), view(x, l:n, j)) / x[l, l]
            for i in l:n
                x[i, j] = fma(t, x[i, l], x[i, j])
            end
            if qraux[j] != 0
                tt = max(1.0 - (abs(x[l, j]) / qraux[j])^2, 0.0)
                if abs(tt) < 1e-6
                    qraux[j] = _ref_dnrm2(view(x, (l + 1):n, j)); work1[j] = qraux[j]
                else
                    qraux[j] *= sqrt(tt)
                end
            end
        end
        qraux[l] = x[l, l]; x[l, l] = -nrmxl
    end
    k = min(k - 1, n)
    qty = Vector{Float64}(y)
    for j in 1:min(k, n - 1)
        qraux[j] == 0 && continue
        temp = x[j, j]; x[j, j] = qraux[j]
        t = -_ref_ddot(view(x, j:n, j), view(qty, j:n)) / x[j, j]
        for i in j:n
            qty[i] = fma(t, x[i, j], qty[i])
        end
        x[j, j] = temp
    end
    b = qty[1:k]
    for j in k:-1:1
        b[j] /= x[j, j]
        t = -b[j]
        for i in 1:(j - 1)
            b[i] = fma(t, x[i, j], b[i])
        end
    end
    coef = zeros(p); coef[jpvt[1:k]] = b
    return coef, k
end

# x %*% b with the reference dgemv (column by column, fused multiply-add)
function _ref_dgemv(X::AbstractMatrix, b::AbstractVector)
    y = zeros(size(X, 1))
    for j in axes(X, 2)
        t = b[j]
        @inbounds for i in axes(X, 1)
            y[i] = fma(t, X[i, j], y[i])
        end
    end
    return y
end

"""
    _gl_glm(fam, X, x, n, off=nothing; epsilon=1e-8, maxit=25, link) -> NamedTuple

R's `glm(cbind(x, n - x) ~ 0 + X, family = binomial(link))` (`fam = :binom`; `link` is `:logit` (default), `:log` or
`:identity`) or `glm(x ~ 0 + X + offset(off), family = poisson)` (`fam = :pois`; `n` ignored), reproduced iteration by
iteration (glm.fit: starting values `mustart`, IRLS, stopping rule `|dev - devold| / (|dev| + 0.1) < epsilon`, step
halving, link clamping). Aliased columns (LINPACK dqrdc2 rule) are dropped and reported as NaN. Returns
`(coef, vcov, ll, dev, kept, converged, iter, mu, warnings)`; `vcov` is q x q with NaN rows/columns for aliased terms,
from the weights of the last IRLS step (as `vcov.glm`); `warnings` holds the messages glm.fit() would give.
"""
function _gl_glm(fam::Symbol, X::AbstractMatrix, x::AbstractVector, n::AbstractVector, off=nothing; epsilon=1e-8, maxit=25,
                 link::Symbol=(fam === :binom ? :logit : :log))
    N, q = size(X)
    off === nothing && (off = zeros(N))
    F = _gl_family(fam, link)
    gwarn = String[]
    if fam === :binom
        wts = Float64.(n); y = [wts[i] > 0 ? x[i] / wts[i] : 0.0 for i in 1:N]
        mustart = (wts .* y .+ 0.5) ./ (wts .+ 1)
    else
        wts = ones(N); y = Float64.(x); mustart = y .+ 0.1
    end
    # R: the QR decomposition (and so the aliased columns) uses only the rows with positive weight (`good`)
    pos = wts .> 0
    al = all(pos) ? _redundant(X) : _redundant(X[pos, :])
    kept = findall(.!al)
    Xk = Matrix{Float64}(X[:, kept])
    eta = F.linkfun.(mustart)
    mu = F.linkinv.(eta)
    all(F.validmu, mu) || throw(ErrorException("cannot find valid starting values: please specify some"))
    devfun(mu) = sum(F.devres(y[i], mu[i], wts[i]) for i in 1:N)
    boundary = false
    devold = devfun(mu)
    start = zeros(length(kept)); coefold = nothing
    wlast = zeros(N)
    conv = false; iter = 0
    for it in 1:maxit
        iter = it
        me = F.mueta.(eta); varmu = F.variance.(mu)
        any(isnan, varmu[wts .> 0]) && throw(ErrorException("NAs in V(mu)"))
        any(==(0), varmu[wts .> 0]) && throw(ErrorException("0s in V(mu)"))
        good = (wts .> 0) .& (me .!= 0)
        z = (eta .- off)[good] .+ (y .- mu)[good] ./ me[good]
        w = sqrt.(wts[good] .* me[good] .^ 2 ./ varmu[good])
        # identity / log link binomial: R's own least-squares step (see _gl_dqrls), as the validity check 0 < mu < 1
        # of a saturated fit turns on the rounding of fitted values that are 0 or 1 in exact arithmetic
        rls = fam === :binom && link in (:identity, :log)
        start = rls ? _gl_dqrls(Xk[good, :] .* w, z .* w; tol=min(1e-7, epsilon / 1000))[1] : (Xk[good, :] .* w) \ (z .* w)
        wl = zeros(N); wl[good] = w .^ 2; wlast = wl
        eta = rls ? _ref_dgemv(Xk, start) .+ off : Xk * start .+ off
        mu = F.linkinv.(eta)
        dev = devfun(mu)
        boundary = false
        if !isfinite(dev)
            coefold === nothing && throw(ErrorException("no valid set of coefficients has been found: please supply starting values"))
            push!(gwarn, "step size truncated due to divergence")
            boundary = true
            ii = 1
            while !isfinite(dev)
                ii > maxit && throw(ErrorException("inner loop 1; cannot correct step size"))
                ii += 1
                start = (start .+ coefold) ./ 2
                eta = (rls ? _ref_dgemv(Xk, start) : Xk * start) .+ off; mu = F.linkinv.(eta); dev = devfun(mu)
            end
        end
        if !all(F.validmu.(mu))
            coefold === nothing && throw(ErrorException("no valid set of coefficients has been found: please supply starting values"))
            push!(gwarn, "step size truncated: out of bounds")
            boundary = true
            ii = 1
            while !all(F.validmu.(mu))
                ii > maxit && throw(ErrorException("inner loop 2; cannot correct step size"))
                ii += 1
                start = (start .+ coefold) ./ 2
                eta = (rls ? _ref_dgemv(Xk, start) : Xk * start) .+ off; mu = F.linkinv.(eta); dev = devfun(mu)
            end
        end
        if abs(dev - devold) / (abs(dev) + 0.1) < epsilon
            conv = true
            devold = dev
            break
        end
        devold = dev
        coefold = copy(start)
    end
    dev = devold
    conv || push!(gwarn, "glm.fit: algorithm did not converge")
    boundary && push!(gwarn, "glm.fit: algorithm stopped at boundary value")
    if fam === :binom
        e10 = 10 * eps(Float64)
        any(v -> v > 1 - e10 || v < e10, mu) && push!(gwarn, "glm.fit: fitted probabilities numerically 0 or 1 occurred")
    else
        any(v -> v < 10 * eps(Float64), mu) && push!(gwarn, "glm.fit: fitted rates numerically 0 occurred")
    end
    A = Xk' * (wlast .* Xk)
    Vk = inv(Symmetric(A))
    coef = fill(NaN, q); coef[kept] = start
    V = fill(NaN, q, q); V[kept, kept] = Vk
    ll = 0.0
    if fam === :binom
        for i in 1:N
            wts[i] > 0 || continue
            ll += _gl_const(:binom, x[i], wts[i]) + x[i] * log(mu[i]) + (wts[i] - x[i]) * log1p(-mu[i])
        end
    else
        for i in 1:N
            ll += x[i] * log(mu[i]) - mu[i] - loggamma(x[i] + 1)
        end
    end
    return (coef=coef, vcov=V, ll=ll, dev=dev, kept=kept, converged=conv, iter=iter, mu=mu, warnings=gwarn)
end

# pilot name: logit-binomial glm, standard glm.fit settings
_gl_glm_binomial(X::AbstractMatrix, x::AbstractVector, n::AbstractVector; kw...) = _gl_glm(:binom, X, x, n, nothing; kw...)

# ---------------------------------------------------------------- clustered mixed model

struct GlmmClusters
    x::Matrix{Float64}      # k x m counts
    n::Matrix{Float64}      # k x m sizes (binomial; zeros for Poisson)
    off::Matrix{Float64}    # k x m offsets (added to every linear predictor)
    fam::Symbol
    k::Int
    m::Int
    choose::Matrix{Float64}
    choose_sum::Vector{Float64}
end
function GlmmClusters(x::AbstractMatrix, n::AbstractMatrix; off=nothing, fam::Symbol=:binom)
    x = Float64.(x); n = Float64.(n)
    o = off === nothing ? zeros(size(x)) : Float64.(off)
    ch = [_gl_const(fam, x[i, j], n[i, j]) for i in 1:size(x, 1), j in 1:size(x, 2)]
    return GlmmClusters(x, n, o, fam, size(x, 1), size(x, 2), ch, vec(sum(ch; dims=2)))
end

# log likelihood of the saturated cell model, including the cell constants (binomial: p = x/n; Poisson: mu = x)
function _gl_cell_saturated_ll(cl::GlmmClusters)
    s = sum(cl.choose)
    if cl.fam === :binom
        return s + sum(_gl_xlogy(cl.x[i], cl.x[i] / cl.n[i]) + _gl_xlogy(cl.n[i] - cl.x[i], (cl.n[i] - cl.x[i]) / cl.n[i])
                       for i in eachindex(cl.x))
    end
    return s + sum(_gl_xlogy(cl.x[i], cl.x[i]) - cl.x[i] for i in eachindex(cl.x))
end

# cell log likelihoods of cluster i at the base predictors e (length m; offsets are added here)
@inline function _gl_cells_v(cl::GlmmClusters, i::Int, eta)
    s = 0.0
    @inbounds for j in 1:cl.m
        s += _gl_cell(cl.fam, cl.x[i, j], cl.n[i, j], eta[j] + cl.off[i, j])
    end
    return s
end
# pilot form for two cells
_gl_cells(cl::GlmmClusters, i, a, b) = _gl_cells_v(cl, i, (a, b))

# posterior mode u* of the random effects of cluster i (Newton with backtracking); returns (u, H) with H the
# penalised Hessian I + ZL' W ZL at the mode
function _gl_mode(cl::GlmmClusters, i::Int, e::AbstractVector, ZL::AbstractMatrix; maxit=200, tol=1e-13)
    m, d = size(ZL)
    u = zeros(d)
    etav = zeros(m)
    function lin!(u)
        @inbounds for j in 1:m
            s = e[j]
            for l in 1:d
                s += ZL[j, l] * u[l]
            end
            etav[j] = s
        end
        return etav
    end
    g(uu) = _gl_cells_v(cl, i, lin!(uu)) - 0.5 * dot(uu, uu)
    function gradH(u)
        lin!(u)
        grad = -copy(u); H = Matrix{Float64}(I, d, d)
        for j in 1:m
            mu, w = _gl_mean_w(cl.fam, cl.n[i, j], etav[j] + cl.off[i, j])
            r = cl.x[i, j] - mu
            for a in 1:d
                grad[a] += ZL[j, a] * r
                for b in 1:d
                    H[a, b] += w * ZL[j, a] * ZL[j, b]
                end
            end
        end
        return grad, H
    end
    cur = g(u)
    for _ in 1:maxit
        grad, H = gradH(u)
        step = H \ grad
        t = 1.0
        for _ in 1:40
            new = g(u .+ t .* step)
            (isfinite(new) && new >= cur - 1e-12 * (1 + abs(cur))) ? break : (t /= 2)
        end
        u = u .+ t .* step
        cur = g(u)
        maximum(abs.(t .* step)) < tol && break
    end
    _, H = gradH(u)
    return u, H
end
_gl_mode(cl::GlmmClusters, i::Int, e1::Real, e2::Real, ZL::AbstractMatrix; kw...) = _gl_mode(cl, i, [e1, e2], ZL; kw...)

# log marginal likelihood of cluster i: Laplace (nagq == 1 or d > 1) or adaptive Gauss-Hermite (d == 1, nagq > 1)
function _gl_cluster_ll(cl::GlmmClusters, i::Int, e::AbstractVector, ZL::AbstractMatrix, nagq::Int, gh)
    m, d = size(ZL)
    u, H = _gl_mode(cl, i, e, ZL)
    ldH = logdet(H)
    eta_at(uu) = [e[j] + dot(view(ZL, j, :), uu) for j in 1:m]
    if nagq == 1 || d > 1
        return cl.choose_sum[i] + _gl_cells_v(cl, i, eta_at(u)) - 0.5 * dot(u, u) - 0.5 * ldH
    end
    z, wt = gh
    h = H[1, 1]
    terms = similar(z)
    for q in eachindex(z)
        un = u[1] + z[q] / sqrt(h)
        l = _gl_cells_v(cl, i, eta_at([un]))
        terms[q] = l - 0.5 * un^2 - 0.5 * log(2pi) + 0.5 * z[q]^2 + log(wt[q])
    end
    mx = maximum(terms)
    return cl.choose_sum[i] + mx + log(sum(exp.(terms .- mx))) - 0.5 * ldH
end
_gl_cluster_ll(cl::GlmmClusters, i::Int, e1::Real, e2::Real, ZL::AbstractMatrix, nagq::Int, gh) =
    _gl_cluster_ll(cl, i, [e1, e2], ZL, nagq, gh)

"Per-cluster log marginal likelihoods for base linear predictors `eta0` (k x m)."
function _gl_ll_vec(cl::GlmmClusters, eta0::AbstractMatrix, ZL::AbstractMatrix, nagq::Int, gh)
    return [_gl_cluster_ll(cl, i, eta0[i, :], ZL, nagq, gh) for i in 1:cl.k]
end

# conditional modes and the fitted (conditional) linear predictors (without offsets), for the lme4 deviance()
function _gl_conditional_eta(cl::GlmmClusters, eta0::AbstractMatrix, ZL::AbstractMatrix)
    eta = zeros(cl.k, cl.m)
    for i in 1:cl.k
        u, _ = _gl_mode(cl, i, eta0[i, :], ZL)
        for j in 1:cl.m
            eta[i, j] = eta0[i, j] + dot(view(ZL, j, :), u)
        end
    end
    return eta
end

# conditional deviance (sum of cell deviances) at linear predictors eta (k x m, offsets not included)
_gl_cond_deviance(cl::GlmmClusters, eta::AbstractMatrix) =
    sum(_gl_dev_cell(cl.fam, cl.x[i, j], cl.n[i, j], eta[i, j] + cl.off[i, j]) for i in 1:cl.k, j in 1:cl.m)

# Maximise each cluster's marginal likelihood over a shift nu_i (eta0 = base + nu_i * s): Newton with central
# differences, one cluster at a time (clusters are independent).
function _gl_profile_nuisance(cl::GlmmClusters, base::AbstractMatrix, s, ZL, nagq, gh, nu0; h=1e-4, maxit=60, tol=1e-12)
    k = cl.k
    nu = copy(nu0)
    f0v = zeros(k)
    sv = Float64.(s)
    for i in 1:k
        bi = base[i, :]
        f(v) = _gl_cluster_ll(cl, i, bi .+ v .* sv, ZL, nagq, gh)
        v = nu[i]; f0 = f(v)
        for _ in 1:maxit
            fp = f(v + h); fm = f(v - h)
            g = (fp - fm) / (2h)
            Hh = (fp - 2 * f0 + fm) / h^2
            step = Hh < -1e-10 ? -g / Hh : sign(g) * min(1.0, abs(g))
            step = clamp(step, -2, 2)
            t = 1.0
            for _ in 1:30
                new = f(v + t * step)
                new < f0 - 1e-13 * (1 + abs(f0)) ? (t /= 2) : break
            end
            v += t * step
            f0 = f(v)
            abs(t * step) < tol && break
        end
        nu[i] = v; f0v[i] = f0
    end
    return nu, f0v
end

# ---------------------------------------------------------------- optimiser (lower bounds only)

"""
    _gl_boxmin(fg, x0, lower; maxiter, gtol) -> (x, f, converged)

Projected BFGS for `fg(x) -> (f, grad)` under the box constraints `x >= lower` (stands in for the optimiser of
glmer(), BOBYQA; see PROVENANCE-S6.md).
"""
function _gl_boxmin(fg, x0::Vector{Float64}, lower::Vector{Float64}; maxiter=500, gtol=1e-8)
    n = length(x0)
    x = max.(x0, lower)
    f, g = fg(x)
    B = Matrix{Float64}(I, n, n)
    stag = 0
    converged = false
    for _ in 1:maxiter
        free = [!(x[i] <= lower[i] && g[i] > 0) for i in 1:n]
        pg = g .* free
        if norm(pg, Inf) < gtol
            converged = true; break
        end
        d = zeros(n)
        d[free] = -(B[free, free] * g[free])
        if dot(d, g) >= 0
            B = Matrix{Float64}(I, n, n); d = -pg
        end
        t = 1.0; ok = false
        xn = x; fn = f; gn = g
        while t > 1e-16
            xn = max.(x .+ t .* d, lower)
            fn, gn = fg(xn)
            if isfinite(fn) && fn <= f + 1e-4 * dot(g, xn .- x)
                ok = true; break
            end
            t /= 2
        end
        ok || break
        s = xn .- x; y = gn .- g; sy = dot(s, y)
        if sy > 1e-12
            rho = 1 / sy
            B = (I - rho * s * y') * B * (I - rho * y * s') + rho * s * s'
        end
        fprev = f
        x, f, g = xn, fn, gn
        stag = abs(fprev - f) <= 1e-14 * (1 + abs(f)) ? stag + 1 : 0
        if stag >= 3
            converged = true; break
        end
    end
    return x, f, converged
end

# central-difference derivative of a scalar function of the parameter vector (one-sided at a bound)
function _gl_numgrad(fun, par, lower; eps=1e-6)
    g = zeros(length(par))
    for i in eachindex(par)
        hi = copy(par); lo = copy(par)
        hi[i] += eps; lo[i] -= eps
        if lo[i] < lower[i]
            lo[i] = par[i]
            g[i] = (fun(hi) - fun(lo)) / eps
        else
            g[i] = (fun(hi) - fun(lo)) / (2eps)
        end
    end
    return g
end

"""
    _gl_outer(cl, base_fn, zl_fn, s, par0, lower, nagq, nu0, gh) -> (par, nu, ll_vec, converged)

Maximise the (profile) marginal log likelihood over `par`; per-cluster shifts nu_i (pattern `s`, or `nothing`) are
profiled out. The gradient is a central difference at fixed nu (envelope theorem).
"""
function _gl_outer(cl, base_fn, zl_fn, s, par0, lower, nagq, nu0, gh)
    cache = Ref{Any}(nu0)
    function ll_vec(par, nu)
        base = base_fn(par)
        nu === nothing || (base = base .+ nu .* reshape(Float64.(s), 1, :))
        return _gl_ll_vec(cl, base, zl_fn(par), nagq, gh)
    end
    function prof(par)
        s === nothing && return nothing, ll_vec(par, nothing)
        nu, ll = _gl_profile_nuisance(cl, base_fn(par), s, zl_fn(par), nagq, gh, cache[])
        cache[] = nu
        return nu, ll
    end
    function fg(par)
        nu, ll = prof(par)
        return -sum(ll), -_gl_numgrad(p -> sum(ll_vec(p, nu)), par, lower)
    end
    par, f, conv = _gl_boxmin(fg, Float64.(par0), Float64.(lower))
    for _ in 1:3     # polish: restart from the solution (the profile is smooth)
        par2, f2, c2 = _gl_boxmin(fg, par, Float64.(lower))
        if f2 < f - 1e-13
            par, f, conv = par2, f2, c2
        else
            break
        end
    end
    nu, ll = prof(par)
    return par, nu, ll, conv
end

"""
    _gl_observed_vcov(cl, base_fn, zl_fn, par, nu, s, nagq, gh; h=1e-3)

Inverse of the observed information (finite-difference Hessian of -log marginal likelihood) over (par, nu), as
lme4's vcov() of a glmer fit: the fixed-effects block of the returned (G + k) x (G + k) matrix.
"""
function _gl_observed_vcov(cl, base_fn, zl_fn, par, nu, s, nagq, gh; h=1e-3)
    par = Float64.(par)
    G = length(par); k = cl.k
    sv = s === nothing ? nothing : reshape(Float64.(s), 1, :)
    function f(pp, nn)
        base = base_fn(pp)
        nn === nothing || (base = base .+ nn .* sv)
        return _gl_ll_vec(cl, base, zl_fn(pp), nagq, gh)
    end
    nu_ = nu === nothing ? nothing : Float64.(nu)
    H = zeros(G + (nu === nothing ? 0 : k), G + (nu === nothing ? 0 : k))
    f0 = f(par, nu_)
    e = Matrix{Float64}(I, G, G) .* h
    fp = [sum(f(par .+ e[:, a], nu_)) for a in 1:G]
    fm = [sum(f(par .- e[:, a], nu_)) for a in 1:G]
    for a in 1:G
        H[a, a] = -(fp[a] - 2sum(f0) + fm[a]) / h^2
        for b in (a + 1):G
            v = (sum(f(par .+ e[:, a] .+ e[:, b], nu_)) - sum(f(par .+ e[:, a] .- e[:, b], nu_)) -
                 sum(f(par .- e[:, a] .+ e[:, b], nu_)) + sum(f(par .- e[:, a] .- e[:, b], nu_))) / (4h^2)
            H[a, b] = H[b, a] = -v
        end
    end
    if nu !== nothing
        fnp = f(par, nu_ .+ h); fnm = f(par, nu_ .- h)
        for i in 1:k
            H[G + i, G + i] = -(fnp[i] - 2 * f0[i] + fnm[i]) / h^2
        end
        for a in 1:G
            v = (f(par .+ e[:, a], nu_ .+ h) .- f(par .+ e[:, a], nu_ .- h) .-
                 f(par .- e[:, a], nu_ .+ h) .+ f(par .- e[:, a], nu_ .- h)) ./ (4h^2)
            for i in 1:k
                H[a, G + i] = H[G + i, a] = -v[i]
            end
        end
    end
    return inv(H)
end
