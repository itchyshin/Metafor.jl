# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S7: selmodel() for rma.uni objects (selection models: beta, half-normal, negative exponential,
# logistic, power and variants, step function, truncated normal).
# Translated from metafor R/selmodel.rma.uni.r and R/misc.func.hidden.selmodel.r (5.3-4, pinned commit
# 0031b3e), Copyright (C) Wolfgang Viechtbauer. optim(method="BFGS") is a translation of vmmin() from R
# (src/appl/optim.c, R Core Team, GPL-2+); integrate() is a translation of QUADPACK dqagie (quadpack_qagi.jl).
# See PROVENANCE-S4S7.md.
#
# The log-likelihood is evaluated with the same formulas, the same quadrature (and thus the same
# integration error) as R, and the optimiser follows R's iterates (R's finite-difference gradient with
# ndeps = 1e-3, reltol = sqrt(eps), maxit = 100). type = "stepcon" and optimizer = "solnp" use the translation of
# Rsolnp::solnp() in solnp.jl (JLFIX15). The nloptr option uses the NLopt COBYLA translation. Not translated: alabama,
# optimisers other than optim/BFGS, `verbose` plots, parallel evaluation, the pracma/calculus Hessians,
# `prec = "ninv"/"sqrtninv"` (RmaUni keeps no sample sizes).

using LinearAlgebra
import Printf
using Distributions: Normal, logpdf, ccdf, cdf, quantile, Chisq
using Distributions.SpecialFunctions: erfc

include("quadpack_qagi.jl")
include("nlopt_cobyla.jl")

"""
    RmaUniSelmodel

Result of [`selmodel`](@ref) (R class `rma.uni.selmodel`). Field names follow R's object with `.` -> `_`:
`beta`, `se`, `zval`, `pval`, `ci_lb`, `ci_ub`, `vb`, `tau2`, `se_tau2`, `ci_lb_tau2`, `ci_ub_tau2`,
`QM`, `QMp`, `delta`, `vd`, `se_delta`, `zval_delta`, `pval_delta`, `ci_lb_delta`, `ci_ub_delta`,
`hessian`, `ll`, `ll0`, `LRT`, `LRTdf`, `LRTp`, `LRT_tau2`, `LRTp_tau2`, `type`, `steps`, `ptable`,
`k`, `p`, `parms`, `fit_stats`, `opt`, ... NA values are `NaN`.
"""
Base.@kwdef struct RmaUniSelmodel <: Rma
    beta::Vector{Float64}
    se::Vector{Float64}
    zval::Vector{Float64}
    pval::Vector{Float64}
    ci_lb::Vector{Float64}
    ci_ub::Vector{Float64}
    vb::Matrix{Float64}
    tau2::Float64
    se_tau2::Float64
    ci_lb_tau2::Float64
    ci_ub_tau2::Float64
    QM::Float64
    QMp::Float64
    delta::Vector{Float64}
    vd::Matrix{Float64}
    se_delta::Vector{Float64}
    zval_delta::Vector{Float64}
    pval_delta::Vector{Float64}
    ci_lb_delta::Vector{Float64}
    ci_ub_delta::Vector{Float64}
    deltas::Int
    delta_fix::Vector{Bool}
    hessian::Matrix{Float64}
    hest::Vector{Bool}
    ll::Float64
    ll0::Float64
    LRT::Float64
    LRTdf::Int
    LRTp::Float64
    LRT_tau2::Float64
    LRTp_tau2::Float64
    type::String
    steps::Vector{Float64}
    stepsspec::Bool
    decreasing::Bool
    alternative::String
    pvals::Vector{Float64}
    pgrp::Union{Nothing,Vector{Int}}
    ptable::Union{Nothing,Vector{Pair{String,Int}}}
    k::Int
    k0::Int
    k1::Int
    p::Int
    parms::Int
    method::String
    model::String
    int_only::Bool
    int_incl::Bool
    btt::Vector{Int}
    m::Int
    level::Float64
    yi::Vector{Float64}
    vi::Vector{Float64}
    X::Matrix{Float64}
    fit_stats::NamedTuple{(:ML, :REML),Tuple{Vector{Float64},Vector{Float64}}}
    delta_lb::Vector{Float64}
    delta_ub::Vector{Float64}
    delta_min::Vector{Float64}
    delta_max::Vector{Float64}
    tau2_max::Float64
    pval_min::Float64
    opt::Any
    coefnames::Vector{String}
    # what profile()/confint() need to refit the model as R does (R keeps them in the object)
    uni::Any = nothing
    tau2_fix::Bool = false
    betaspec::Bool = false
    prec::Any = nothing
    scaleprec::Any = nothing
    control::Any = nothing
    defmap::Bool = false
    ni::Any = nothing
end

logLik(x::RmaUniSelmodel; REML=nothing) = LogLik(x.ll, x.k, x.k, x.parms)     # R: logLik.rma, method "ML"

# R builds the selmodel object as `res <- x` (the ML fit of the input model) and then overwrites some elements;
# every other element (X.f, yi.f, intercept, slab, not.na, k.eff, ...) is the input model's. The same here:
# names that are not fields come from `x.uni`, with R's overrides (test "z", dfs/ddf NA, s2w 1, QE/QEp/I2/H2/vt
# NA, M = diag(vi + tau2), tau2.f = tau2, R2 NULL).
function Base.getproperty(x::RmaUniSelmodel, s::Symbol)
    hasfield(RmaUniSelmodel, s) && return getfield(x, s)
    s === :test && return "z"
    (s === :dfs || s === :ddf) && return missing
    s === :s2w && return 1.0
    s in (:QE, :QEp, :I2, :H2, :vt) && return missing
    s === :R2 && return nothing
    s === :tau2_f && return getfield(x, :tau2)
    s === :M && return Matrix(Diagonal(getfield(x, :vi) .+ getfield(x, :tau2)))
    # the second element is the one the base fit left (k - p for test = "knha", "adhoc" or "t"): selmodel.rma.uni() resets only dfs, ddf and test
    s === :QMdf && return (getfield(x, :m), getfield(x, :uni) === nothing ? missing : getfield(x, :uni).QMdf[2])
    uni = getfield(x, :uni)
    uni === nothing && throw(ErrorException("type RmaUniSelmodel has no field $s"))
    return getproperty(uni, s)
end
function Base.propertynames(x::RmaUniSelmodel, private::Bool=false)
    uni = getfield(x, :uni)
    extra = (:test, :dfs, :ddf, :s2w, :QE, :QEp, :I2, :H2, :vt, :R2, :tau2_f, :M, :QMdf)
    base = (fieldnames(RmaUniSelmodel)..., extra...)
    uni === nothing && return base
    return Tuple(unique((base..., propertynames(uni)...)))
end

"""
    confint(x::RmaUniSelmodel; tau2, delta, fixed=false, level, digits, transf, targs, verbose, control)

R: `confint(x)` for a selection model (`confint.rma.uni.selmodel`): profile-likelihood CIs for tau^2 and the
delta parameters (see [`confint_selmodel`](@ref)).
"""
const _SEL_CONFINT_ARGS = (:parm, :level, :fixed, :tau2, :delta, :digits, :transf, :targs, :verbose, :control, :xlim, :extint)
function confint(x::RmaUniSelmodel; kwargs...)
    # R: an argument that confint.rma.uni.selmodel() does not have ('random', 'type', any other) lands in '...', and
    # .chkdots() warns about all of them in the order of the call; 'time', 'code1' and 'code2' are R's own '...'
    # arguments (accepted without effect here)
    extra = String[String(k) for k in keys(kwargs) if !(k in _SEL_CONFINT_ARGS) && !(k in (:time, :code1, :code2))]
    # the warning itself is given by confint_selmodel(), after the 'parm' warning and the stops that come first in R
    return confint_selmodel(x; (k => v for (k, v) in pairs(kwargs) if k in _SEL_CONFINT_ARGS)..., _dots=extra)
end

function Base.show(io::IO, x::RmaUniSelmodel)
    print(io, "RmaUniSelmodel(type=", x.type, ", k=", x.k, ", beta=", round.(x.beta; digits=4), ", tau2=", round(x.tau2; digits=4),
          ", delta=", round.(x.delta; digits=4), ", ll=", round(x.ll; digits=4), ")")
end

# ---------------------------------------------------------------- optim(method = "BFGS"): vmmin()

function _sel_optim_numgrad(fn, p, ndeps)
    n = length(p)
    df = zeros(n)
    x = copy(p)
    for i in 1:n
        nd = ndeps isa Number ? ndeps : ndeps[i]          # R: one value per parameter (a single value only when npar = 1)
        x[i] = p[i] + nd
        v1 = fn(x)
        x[i] = p[i] - nd
        v2 = fn(x)
        df[i] = (v1 - v2) / (2 * nd)
        isfinite(df[i]) || error("non-finite finite-difference value [$i]")
        x[i] = p[i]
    end
    df
end

"""
    _sel_optim_bfgs(fn, par; maxit=100, reltol=sqrt(eps()), abstol=-Inf, ndeps=1e-3, fused=false)

R's `optim(par, fn, method = "BFGS")` with numerical gradient (vmmin from R's src/appl/optim.c).
Returns `(par, value, counts, convergence)` as a NamedTuple (`convergence` 1 = maxit reached).
`fused = true` evaluates the sums of vmmin() as the compiled routine of R 4.6.0 on macOS arm64 does (clang contracts
`a * b + c` inside one C expression into a fused multiply-add; read from the disassembly of libR.dylib): the search
direction, its projection on the gradient, the trial point, the acceptance bound, D1, D2 and the update of B. In the
first inner sum of D2 the compiled loop adds the first 8 * floor(i / 8) rounded products one by one (a vector multiply)
and fuses the rest. Used by selmodel() when its R-order path is on (sel_rorder.jl).
"""
function _sel_optim_bfgs(fn, par; maxit::Int=100, reltol=sqrt(eps(Float64)), abstol=-Inf, ndeps=1e-3, fused::Bool=false)
    stepredn = 0.2; acctol = 1e-4; reltest = 10.0
    b = float.(collect(par)); n = length(b)
    f = fn(b)
    isfinite(f) || error("initial value in 'vmmin' is not finite")
    Fmin = f
    funcount = gradcount = 1
    g = _sel_optim_numgrad(fn, b, ndeps)
    iter = 1; ilast = gradcount
    B = zeros(n, n)
    count = 0
    fail = 0
    # loops in the order of vmmin() in R's src/appl/optim.c (B is the lower triangle, R's sums)
    t = zeros(n); X = zeros(n); c = zeros(n); Xv = zeros(n)
    while true
        if ilast == gradcount
            fill!(B, 0.0); for i in 1:n; B[i, i] = 1.0; end
        end
        X .= b; c .= g
        gradproj = 0.0
        for i in 1:n
            s = 0.0
            if fused
                for j in 1:i; s = fma(-B[i, j], g[j], s); end
                for j in i+1:n; s = fma(-B[j, i], g[j], s); end
                t[i] = s
                gradproj = fma(s, g[i], gradproj)
            else
                for j in 1:i; s -= B[i, j] * g[j]; end
                for j in i+1:n; s -= B[j, i] * g[j]; end
                t[i] = s
                gradproj += s * g[i]
            end
        end
        if gradproj < 0.0
            steplength = 1.0
            accpoint = false
            while true
                count = 0
                bn = zeros(n)
                for i in 1:n
                    bn[i] = fused ? fma(steplength, t[i], X[i]) : X[i] + steplength * t[i]
                    reltest + X[i] == reltest + bn[i] && (count += 1)
                end
                b = bn
                if count < n
                    f = fn(b)
                    funcount += 1
                    accpoint = isfinite(f) && (f <= (fused ? fma(gradproj * steplength, acctol, Fmin) : Fmin + gradproj * steplength * acctol))
                    accpoint || (steplength *= stepredn)
                end
                (count == n || accpoint) && break
            end
            enough = (f > abstol) && abs(f - Fmin) > reltol * (abs(Fmin) + reltol)
            if !enough
                count = n
                Fmin = f
            end
            if count < n
                Fmin = f
                g = _sel_optim_numgrad(fn, b, ndeps)
                gradcount += 1
                iter += 1
                D1 = 0.0
                for i in 1:n
                    t[i] = steplength * t[i]
                    c[i] = g[i] - c[i]
                    D1 = fused ? fma(t[i], c[i], D1) : D1 + t[i] * c[i]
                end
                if D1 > 0
                    D2 = 0.0
                    for i in 1:n
                        s = 0.0
                        if fused
                            nv = 8 * (i ÷ 8)
                            for j in 1:nv; s += B[i, j] * c[j]; end
                            for j in nv+1:i; s = fma(B[i, j], c[j], s); end
                            for j in i+1:n; s = fma(B[j, i], c[j], s); end
                            Xv[i] = s
                            D2 = fma(s, c[i], D2)
                        else
                            for j in 1:i; s += B[i, j] * c[j]; end
                            for j in i+1:n; s += B[j, i] * c[j]; end
                            Xv[i] = s
                            D2 += s * c[i]
                        end
                    end
                    D2 = 1.0 + D2 / D1
                    if fused
                        for i in 1:n, j in 1:i
                            u = fma(D2 * t[i], t[j], -(Xv[i] * t[j]))
                            u = fma(-t[i], Xv[j], u)
                            B[i, j] += u / D1
                        end
                    else
                        for i in 1:n, j in 1:i
                            B[i, j] += (D2 * t[i] * t[j] - Xv[i] * t[j] - t[i] * Xv[j]) / D1
                        end
                    end
                else
                    ilast = gradcount
                end
            else
                if ilast < gradcount
                    count = 0
                    ilast = gradcount
                end
            end
        else
            count = 0
            ilast == gradcount ? (count = n) : (ilast = gradcount)
        end
        if iter >= maxit
            fail = 1
            break
        end
        gradcount - ilast > 2n && (ilast = gradcount)
        (count != n || ilast != gradcount) || break
    end
    (par=b, value=Fmin, counts=(funcount, gradcount), convergence=fail)
end
count_eq(a, b) = count(i -> a[i] == b[i], eachindex(a))

# ---------------------------------------------------------------- optim(method = "Nelder-Mead"): nmmin()
# the same operation order as nmmin() in R's src/appl/optim.c (also translated, without the convergence code, as
# _nelder_mead in tetrachoric.jl, which is left as it is); this one returns R's `convergence` (1 = maxit reached,
# 10 = polytope degenerate) so that selmodel can raise R's error. R defaults: alpha=1, beta=0.5, gamma=2, maxit=500.
function _sel_optim_nm(fn, par; maxit::Int=500, reltol=sqrt(eps(Float64)), abstol=-Inf, alpha=1.0, beta=0.5, gamma=2.0)
    big = 1.0e35
    B = float.(collect(par)); n = length(B)
    f = fn(B)
    isfinite(f) || error("function cannot be evaluated at initial parameters")
    funcount = 1; fail = 0
    convtol = reltol * (abs(f) + reltol)
    n1 = n + 1; C = n + 2
    P = zeros(n1, C)
    P[n1, 1] = f; P[1:n, 1] = B
    L = 1; size = 0.0
    step = maximum(0.1 * abs(B[i]) for i in 1:n)
    step == 0.0 && (step = 0.1)
    for j in 2:n1
        P[1:n, j] = B
        trystep = step
        while P[j-1, j] == B[j-1]
            P[j-1, j] = B[j-1] + trystep
            trystep *= 10
        end
        size += trystep
    end
    oldsize = size
    calcvert = true
    while funcount <= maxit
        if calcvert
            for j in 1:n1
                if j != L
                    B = P[1:n, j]
                    f = fn(B); isfinite(f) || (f = big)
                    funcount += 1
                    P[n1, j] = f
                end
            end
            calcvert = false
        end
        VL = P[n1, L]; VH = VL; H = L
        for j in 1:n1
            if j != L
                f = P[n1, j]
                if f < VL; L = j; VL = f; end
                if f > VH; H = j; VH = f; end
            end
        end
        (VH <= VL + convtol || VL <= abstol) && break
        for i in 1:n
            temp = -P[i, H]
            for j in 1:n1
                temp += P[i, j]
            end
            P[i, C] = temp / n
        end
        B = [(1.0 + alpha) * P[i, C] - alpha * P[i, H] for i in 1:n]
        f = fn(B); isfinite(f) || (f = big)
        funcount += 1
        VR = f
        if VR < VL
            P[n1, C] = f
            for i in 1:n
                f = gamma * B[i] + (1 - gamma) * P[i, C]
                P[i, C] = B[i]
                B[i] = f
            end
            f = fn(B); isfinite(f) || (f = big)
            funcount += 1
            if f < VR
                P[1:n, H] = B; P[n1, H] = f
            else
                P[1:n, H] = P[1:n, C]; P[n1, H] = VR
            end
        else
            if VR < VH
                P[1:n, H] = B; P[n1, H] = VR
            end
            B = [(1 - beta) * P[i, H] + beta * P[i, C] for i in 1:n]
            f = fn(B); isfinite(f) || (f = big)
            funcount += 1
            if f < P[n1, H]
                P[1:n, H] = B; P[n1, H] = f
            elseif VR >= VH
                calcvert = true
                size = 0.0
                for j in 1:n1
                    if j != L
                        for i in 1:n
                            P[i, j] = beta * (P[i, j] - P[i, L]) + P[i, L]
                            size += abs(P[i, j] - P[i, L])
                        end
                    end
                end
                if size < oldsize
                    oldsize = size
                else
                    fail = 10
                    break
                end
            end
        end
    end
    funcount > maxit && (fail = 1)
    (par=P[1:n, L], value=P[n1, L], counts=(funcount, nothing), convergence=fail)
end

# ---------------------------------------------------------------- pracma::hessian
# Same order of evaluation as pracma 2.4.6: H[i, i] = (f(x - h) - 2 f(x) + f(x + h)) / h^2, mixed terms
# (f(x + hi + hj) - f(x + hi - hj) - f(x - hi + hj) + f(x - hi - hj)) / (4 h^2); f(x) is recomputed each time.
function _sel_pracma_hessian(f, x0, h::Float64)
    x0 = collect(Float64, x0); n = length(x0)
    n == 1 && throw(ArgumentError("one-parameter case is not needed for selmodel"))
    H = fill(NaN, n, n)
    hh(i) = (v = zeros(n); v[i] = h; v)
    for i in 1:(n - 1)
        hi = hh(i)
        H[i, i] = (f(x0 .- hi) - 2 * f(x0) + f(x0 .+ hi)) / h^2
        for j in (i + 1):n
            hj = hh(j)
            H[i, j] = (f(x0 .+ hi .+ hj) - f(x0 .+ hi .- hj) - f(x0 .- hi .+ hj) + f(x0 .- hi .- hj)) / (4 * h^2)
            H[j, i] = H[i, j]
        end
    end
    hi = hh(n)
    H[n, n] = (f(x0 .- hi) - 2 * f(x0) + f(x0 .+ hi)) / h^2
    H
end

# ---------------------------------------------------------------- optim(method = "CG"): cgmin()
# Conjugate gradients with R's finite-difference gradient; same operation order as cgmin() in R's src/appl/optim.c
# (R sets c = 0 at the start of each restart, returns convergence 1 when more than maxit gradients are needed, and
# returns X, the point of the last gradient, as the parameters). The multiplications that are added to something are
# fused (fma) because R 4.6.0 for arm64 macOS, compiled with clang, fuses them; other platforms may differ in the last bits.
function _sel_optim_cg(fn, par; maxit::Int=100, reltol=sqrt(eps(Float64)), abstol=-Inf, ndeps=1e-3, type::Int=1)
    stepredn = 0.2; acctol = 1e-4; reltest = 10.0
    Bv = float.(collect(par)); n = length(Bv)
    if maxit <= 0
        return (par=Bv, value=fn(Bv), counts=(0, 0), convergence=0)
    end
    (type in (1, 2, 3)) || error("unknown type in \"CG\" method of 'optim'")
    c = zeros(n); t = zeros(n); X = zeros(n)
    setstep = 1.7; cyclimit = n
    tol = reltol * n * sqrt(reltol)
    f = fn(Bv)
    isfinite(f) || error("function cannot be evaluated at initial parameters")
    Fmin = f
    funcount = 1; gradcount = 0
    count = 0; cycle = 0; G1 = 0.0; steplength = 1.0
    while true
        fill!(t, 0.0); fill!(c, 0.0)
        cycle = 0; oldstep = 1.0; count = 0
        while true
            cycle += 1
            gradcount += 1
            gradcount > maxit && return (par=copy(X), value=Fmin, counts=(funcount, gradcount), convergence=1)
            g = _sel_optim_numgrad(fn, Bv, ndeps)
            G1 = 0.0; G2 = 0.0
            for i in 1:n
                X[i] = Bv[i]
                if type == 1
                    G1 = fma(g[i], g[i], G1); G2 = fma(c[i], c[i], G2)
                elseif type == 2
                    G1 = fma(g[i], g[i] - c[i], G1); G2 = fma(c[i], c[i], G2)
                else
                    G1 = fma(g[i], g[i] - c[i], G1); G2 = fma(t[i], g[i] - c[i], G2)
                end
                c[i] = g[i]
            end
            if G1 > tol
                G3 = G2 > 0.0 ? G1 / G2 : 1.0
                gradproj = 0.0
                for i in 1:n
                    t[i] = fma(t[i], G3, -g[i])
                    gradproj = fma(t[i], g[i], gradproj)
                end
                steplength = oldstep
                accpoint = false
                while true
                    count = 0
                    for i in 1:n
                        Bv[i] = fma(steplength, t[i], X[i])
                        reltest + X[i] == reltest + Bv[i] && (count += 1)
                    end
                    if count < n
                        f = fn(Bv)
                        funcount += 1
                        accpoint = isfinite(f) && f <= fma(gradproj * steplength, acctol, Fmin)
                        if !accpoint
                            steplength *= stepredn
                        else
                            Fmin = f
                        end
                    end
                    (count == n || accpoint) && break
                end
                if count < n
                    newstep = 2 * fma(-gradproj, steplength, f - Fmin)
                    if newstep > 0
                        newstep = -(gradproj * steplength * steplength / newstep)
                        for i in 1:n; Bv[i] = fma(newstep, t[i], X[i]); end
                        Fmin = f
                        f = fn(Bv)
                        funcount += 1
                        if f < Fmin
                            Fmin = f
                        else
                            for i in 1:n; Bv[i] = fma(steplength, t[i], X[i]); end
                        end
                    end
                end
            end
            oldstep = setstep * steplength
            oldstep > 1.0 && (oldstep = 1.0)
            ((count != n) && (G1 > tol) && (cycle != cyclimit)) || break
        end
        ((cycle != 1) || ((count != n) && (G1 > tol) && Fmin > abstol)) || break
    end
    (par=copy(X), value=Fmin, counts=(funcount, gradcount), convergence=0)      # R returns X, the point of the last gradient
end

# R: optim(par, fn, method = optmethod, control = ...); the methods translated here (SANN needs R's random number
# stream inside optim and is not translated; Brent stops for more than one parameter, as in R)
function _sel_optim_dispatch(method, fn, par; kw...)
    # R: optim() stops when length(ndeps) is not the number of parameters
    haskey(kw, :ndeps) && length(kw[:ndeps]) != length(par) && error("'ndeps' is of the wrong length")
    method == "Nelder-Mead" && return _sel_optim_nm(fn, par; (k => v for (k, v) in kw if k in (:maxit, :reltol, :abstol))...)
    method == "CG" && return _sel_optim_cg(fn, par; (k => v for (k, v) in kw if k in (:maxit, :reltol, :abstol, :ndeps, :type))...)
    if method == "L-BFGS-B"
        r = OptimLbfgsb.optim_lbfgsb(fn, collect(Float64, par); (k => v for (k, v) in kw if k in (:maxit, :ndeps, :factr, :pgtol, :lmm))...)
        return (par=r.par, value=r.value, counts=r.counts, convergence=r.convergence, message=r.message)
    end
    method == "Brent" && error("method = \"Brent\" is only available for one-dimensional optimization")
    _sel_optim_bfgs(fn, par; (k => v for (k, v) in kw if k in (:maxit, :reltol, :abstol, :ndeps, :fused))...)
end

# ---------------------------------------------------------------- helpers (R: misc.func.hidden.selmodel.r)

function _selmodel_pval(yi, vi, alternative)
    zi = yi ./ sqrt.(vi)
    alternative == "two.sided" ? 2 .* ccdf.(Normal(), abs.(zi)) :
        alternative == "less" ? cdf.(Normal(), zi) : ccdf.(Normal(), zi)
end

# R: .mapfun / .mapinvfun with `fun` one of nothing (logistic map), "exp", "I", "plogis"
function _mapfun(x, lb, ub, fun)
    if fun === nothing
        return lb == 0 && ub == 1 ? 1 / (1 + exp(-x)) : lb + (ub - lb) / (1 + exp(-x))
    end
    v = fun == "exp" ? exp(x) : fun == "I" ? x : 1 / (1 + exp(-x))
    min(max(v, lb), ub)
end
function _mapinvfun(x, lb, ub, fun)
    if fun === nothing
        return lb == 0 && ub == 1 ? log(x / (1 - x)) : log((x - lb) / (ub - x))
    end
    fun == "log" ? log(x) : fun == "I" ? x : log(x / (1 - x))
end

# R as.character() of a double (15 significant digits)
function _rnum(v)
    isinf(v) && return v > 0 ? "Inf" : "-Inf"
    isnan(v) && return "NA"
    s = Printf.@sprintf("%.15g", v)
    s
end
# the optimizer names selmodel.rma.uni() of metafor 5.3-4 accepts, in R's order (the order of the error message)
const _SEL_R_OPTIMIZERS = ["optim", "nlminb", "uobyqa", "newuoa", "bobyqa", "nloptr", "nlm", "hjk", "nmk", "mads", "ucminf", "lbfgsb3c",
                           "subplex", "BBoptim", "optimParallel", "solnp", "alabama", "constrOptim.nl", "auglag", "Nelder-Mead",
                           "BFGS", "CG", "L-BFGS-B", "SANN", "Brent", "Rcgmin", "Rvmmin"]
# R match.arg() (exact, then unique partial match)
function _match_arg(val, choices)
    val in choices && return val
    hit = [c for c in choices if val isa AbstractString && !isempty(val) && startswith(c, val)]
    length(hit) == 1 && return hit[1]
    throw(ArgumentError("'arg' should be one of " * join(["\u201c$c\u201d" for c in choices], ", ")))
end

function _ptable_sel(pvals, steps, subset)
    pg = [ (subset[i] && !isnan(pvals[i])) ? (j = findfirst(s -> pvals[i] <= s, steps); j === nothing ? 0 : j) : 0 for i in eachindex(pvals)]
    left = [_rnum(v) for v in [0.0; steps[1:end-1]]]        # R's as.character() labels, left side padded
    w = maximum(length.(left))
    labels = ["$(rpad(left[j], w)) < p <= $(_rnum(steps[j]))" for j in eachindex(steps)]
    pg, [labels[j] => count(==(j), pg) for j in eachindex(steps)]
end

function _wi_factory(type)
    if type == "beta"
        (x, d, pr, s) -> (c = min(max(s[1], x), s[2]); c^(d[1] - 1) * (1 - c)^(d[2] - 1))
    elseif type == "halfnorm"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : exp(-d[1] * pr * x^2) / exp(-d[1] * pr * s[1]^2)
    elseif type == "negexp"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : exp(-d[1] * pr * x) / exp(-d[1] * pr * s[1])
    elseif type == "logistic"
        (x, d, pr, s) -> x <= s[1] ? 1.0 :
            (2 * exp(-d[1] * pr * x) / (1 + exp(-d[1] * pr * x))) / (2 * exp(-d[1] * pr * s[1]) / (1 + exp(-d[1] * pr * s[1])))
    elseif type == "power"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (1 - x)^(pr * d[1]) / (1 - s[1])^(pr * d[1])
    elseif type == "halfnorm1"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : exp(-d[1] * pr * ((x - s[1]) / (1 - s[1]))^2)
    elseif type == "negexp1"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : exp(-d[1] * pr * ((x - s[1]) / (1 - s[1])))
    elseif type == "logistic1"
        (x, d, pr, s) -> (x <= s[1] ? 1.0 : (u = exp(-d[1] * pr * ((x - s[1]) / (1 - s[1]))); 2 * u / (1 + u)))
    elseif type == "power1"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (1 - ((x - s[1]) / (1 - s[1])))^(pr * d[1])
    elseif type == "negexppow"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : exp(-d[1] * pr * x^(1 / d[2])) / exp(-d[1] * pr * s[1]^(1 / d[2]))
    elseif type == "halfnorm2"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (d[1] + exp(-d[2] * pr * x^2) / exp(-d[2] * pr * s[1]^2)) / (1 + d[1])
    elseif type == "negexp2"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (d[1] + exp(-d[2] * pr * x) / exp(-d[2] * pr * s[1])) / (1 + d[1])
    elseif type == "logistic2"
        (x, d, pr, s) -> x <= s[1] ? 1.0 :
            (d[1] + (2 * exp(-d[2] * pr * x) / (1 + exp(-d[2] * pr * x))) / (2 * exp(-d[2] * pr * s[1]) / (1 + exp(-d[2] * pr * s[1])))) / (1 + d[1])
    elseif type == "power2"
        (x, d, pr, s) -> x <= s[1] ? 1.0 : (d[1] + (1 - x)^(pr * d[2]) / (1 - s[1])^(pr * d[2])) / (1 + d[1])
    else
        nothing
    end
end

const _SQRT2 = sqrt(2.0)
const _LOG_SQRT2PI = 0.5 * log(2π)
_dnorm_log(y, m, s) = -0.5 * ((y - m) / s)^2 - _LOG_SQRT2PI - log(s)

# parameters -> (beta, tau2, delta) (R: the head of every .selmodel.ll.*)
function _sel_unpack(par, c, delta_transf, tau2_transf, tau2_arg, beta_arg, delta_arg)
    p = c.p
    beta = [isnan(beta_arg[j]) ? par[j] : beta_arg[j] for j in 1:p]
    tau2 = par[p + 1]
    tau2_transf && (tau2 = exp(tau2))
    isnan(tau2_arg) || (tau2 = tau2_arg)
    tau2 < eps(Float64) * 10 && (tau2 = 0.0)
    tau2 > c.tau2_max && (tau2 = c.tau2_max)
    delta = par[p + 2:p + 1 + c.deltas]
    if c.type == "stepfun" && c.decreasing
        if delta_transf
            delta = exp.(delta)
            delta = exp.(cumsum([0.0; -delta[2:end]]))
        end
    elseif delta_transf
        delta = [_mapfun(delta[j], c.delta_min[j], c.delta_max[j], c.mapfun[j]) for j in eachindex(delta)]
    end
    delta = [isnan(delta_arg[j]) ? delta[j] : delta_arg[j] for j in eachindex(delta)]
    if c.type == "stepfun" && c.decreasing && any(!isnan, delta_arg[2:end])
        delta = reverse(accumulate(max, reverse(delta)))
    end
    beta, tau2, delta
end

function _sel_ll_cont(par, c, dt, tt, tau2_arg, beta_arg, delta_arg; dofit=false)
    beta, tau2, delta = _sel_unpack(par, c, dt, tt, tau2_arg, beta_arg, delta_arg)
    yi, vi, subset, k = c.yi, c.vi, c.subset, length(c.yi)
    yhat = c.X * beta
    Ai = fill(NaN, k)
    alt = c.alternative; pmin = c.pval_min; wi = c.wi
    for i in 1:k
        subset[i] || continue
        sdv = sqrt(vi[i]); sd = sqrt(vi[i] + tau2); yh = yhat[i]; pr = c.preci[i]
        f = function (y)
            z = y / sdv
            pv = alt == "two.sided" ? erfc(abs(z) / _SQRT2) : alt == "less" ? 0.5 * erfc(-z / _SQRT2) : 0.5 * erfc(z / _SQRT2)
            pv < pmin && (pv = pmin)
            pv > 1 - pmin && (pv = 1 - pmin)
            wi(pv, delta, pr, c.steps) * exp(-0.5 * ((y - yh) / sd)^2 - _LOG_SQRT2PI) / sd
        end
        val, _, ier = _qagi(f; epsabs=c.rel_tol, epsrel=c.rel_tol, limit=c.subdivisions)
        ier != 0 && error("Could not integrate over density in study $i.")
        Ai[i] = val
    end
    sdi = sqrt.(vi .+ tau2)
    ll0 = 0.0; ll1 = 0.0
    for i in 1:k
        if subset[i]
            ll1 += log(wi(c.pvals[i], delta, c.preci[i], c.steps)) + _dnorm_log(yi[i], yhat[i], sdi[i]) - log(Ai[i])
        else
            ll0 += _dnorm_log(yi[i], yhat[i], sdi[i])
        end
    end
    llval = ll0 + ll1
    dofit && return (ll=llval, beta=beta, tau2=tau2, delta=delta)
    -llval
end

function _sel_ll_stepfun(par, c, dt, tt, tau2_arg, beta_arg, delta_arg; dofit=false, r_order=false, r_upper_tail=false)
    unpack = r_order ? _selr_unpack : _sel_unpack
    beta, tau2, delta = unpack(par, c, dt, tt, tau2_arg, beta_arg, delta_arg)
    yi, vi, subset, k, steps, alt = c.yi, c.vi, c.subset, length(c.yi), c.steps, c.alternative
    yhat = r_order ? vec(MvROrder.mm(c.XR, reshape(beta, :, 1))) : c.X * beta
    log_density = r_order ? _selr_dnorm_log : _dnorm_log
    log_value = r_order ? _selr_log : log
    sei = sqrt.(vi .+ tau2)
    N = length(steps)
    Ai = fill(NaN, k)
    for i in 1:k
        subset[i] || continue
        sv = sqrt(vi[i]); m = yhat[i]; sd = sei[i]; pr = c.preci[i]
        nm = Normal(m, sd); n0 = Normal(0.0, sv)
        lo(q) = r_order ? _selr_pnorm((q - m) / sd, true) : cdf(nm, q)
        up(q) = r_order ? _selr_pnorm((q - m) / sd, false) : ccdf(nm, q)
        quant(s) = r_order ? sv * _selr_qnorm(s, quantile(Normal(), s)) : quantile(n0, s)
        function quant_upper(s)
            # The R qnorm upper tail forms the complement before evaluating its
            # central rational approximation. Negating the lower quantile can
            # differ by a bit and change the COBYLA trajectory.
            r_upper_tail || return -quant(s)
            p = 0.5 - s + 0.5
            q = p - 0.5
            return abs(q) <= 0.425 || q < 0 ? quant(p) : -quant(s)
        end
        if alt == "greater"
            qg(s) = quant_upper(s)
            a = up(qg(steps[1]))
            for j in 2:N
                a += j < N ? delta[j] / pr * (up(qg(steps[j])) - up(qg(steps[j - 1]))) : delta[j] / pr * lo(qg(steps[j - 1]))
            end
        elseif alt == "less"
            a = lo(quant(steps[1]))
            for j in 2:N
                a += j < N ? delta[j] / pr * (lo(quant(steps[j])) - lo(quant(steps[j - 1]))) : delta[j] / pr * up(quant(steps[j - 1]))
            end
        else
            qu(s) = quant_upper(s / 2); ql(s) = quant(s / 2)
            a = up(qu(steps[1])) + lo(ql(steps[1]))
            for j in 2:N
                a += j < N ? delta[j] / pr * ((up(qu(steps[j])) - up(qu(steps[j - 1]))) + (lo(ql(steps[j])) - lo(ql(steps[j - 1])))) :
                             delta[j] / pr * (lo(qu(steps[j - 1])) - lo(ql(steps[j - 1])))
            end
        end
        Ai[i] = a
    end
    ll0 = 0.0; ll1 = 0.0
    for i in 1:k
        if subset[i]
            ll1 += log_value(delta[c.pgrp[i]] / c.preci[i]) + log_density(yi[i], yhat[i], sei[i]) - log_value(Ai[i])
        else
            ll0 += log_density(yi[i], yhat[i], sei[i])
        end
    end
    llval = ll0 + ll1
    dofit && return (ll=llval, beta=beta, tau2=tau2, delta=delta)
    -llval
end

function _sel_ll_trunc(par, c, dt, tt, tau2_arg, beta_arg, delta_arg; dofit=false)
    beta, tau2, delta = _sel_unpack(par, c, dt, tt, tau2_arg, beta_arg, delta_arg)
    yi, vi, subset = c.yi, c.vi, c.subset
    yhat = c.X * beta
    sei = sqrt.(vi .+ tau2)
    st = isnan(c.steps[1]) ? delta[2] : c.steps[1]
    llval = 0.0
    for i in eachindex(yi)
        if !subset[i]
            llval += _dnorm_log(yi[i], yhat[i], sei[i])
        elseif c.alternative == "greater"
            llval += (yi[i] > st ? 0.0 : log(delta[1])) + _dnorm_log(yi[i], yhat[i], sei[i]) -
                     log(1 - (1 - delta[1]) * cdf(Normal(yhat[i], sei[i]), st))
        else
            llval += (yi[i] < st ? 0.0 : log(delta[1])) + _dnorm_log(yi[i], yhat[i], sei[i]) -
                     log(1 - (1 - delta[1]) * ccdf(Normal(yhat[i], sei[i]), st))
        end
    end
    dofit && return (ll=llval, beta=beta, tau2=tau2, delta=delta)
    -llval
end

# ---------------------------------------------------------------- type definitions (R: the if-block in selmodel.rma.uni)

const _SEL_TYPES = ("beta", "halfnorm", "negexp", "logistic", "power", "negexppow", "halfnorm1", "negexp1", "logistic1",
                    "power1", "halfnorm2", "negexp2", "logistic2", "power2", "stepfun", "stepcon", "trunc", "truncest")

# R's seq(from, to, length.out = n) for doubles (seq.default of R 4.6): c(from, from + (1:(n-2)) * ((to - from)/(n-1)), to).
# Julia's range() computes the inner points in twice precision and differs from R in the last bit (for from = 1,
# to = 0.5 at n = 4, 7, 8, 10 to 15), and it throws for n = 1 where R returns `from`.
_r_seq_len(from::Float64, to::Float64, n::Int) = _plot_seq(from, to, n)      # the shared helper of plot_trace.jl

function _sel_typedef(type, steps, stepsspec, decreasing, yi, alternative)
    d = Dict{Symbol,Any}(:fun_t => nothing, :delta_max_check => true, :defmap => false)
    if type == "beta"
        if stepsspec
            length(steps) == 2 || throw(ArgumentError("The 'steps' argument for this type of selection model should be of length 2."))
        else
            steps = [0.0, 1.0]
        end
        merge!(d, Dict(:deltas => 2, :tf => ["exp", "exp"], :inv => ["log", "log"], :lb => [0.0, 0.0], :ub => [Inf, Inf],
                       :init => [1.0, 1.0], :dmin => [1e-5, 1e-5], :dmax => [100.0, 100.0], :H0 => [1.0, 1.0],
                       :LRT => [true, true], :pval_min => 1e-5, :ll => :cont))
    elseif type in ("halfnorm", "negexp", "logistic", "power", "halfnorm1", "negexp1", "logistic1", "power1")
        if stepsspec
            length(steps) == 2 || throw(ArgumentError("Can only specify a single value for the 'steps' argument for this type of selection model."))   # R checks length 2 (1 was appended)
        else
            steps = [0.0]
        end
        merge!(d, Dict(:deltas => 1, :tf => ["exp"], :inv => ["log"], :lb => [0.0], :ub => [Inf], :init => [1.0],
                       :dmin => [0.0], :dmax => [100.0], :H0 => [0.0], :LRT => [true],
                       :pval_min => (type == "power" ? 1e-5 : 0.0), :ll => :cont))
    elseif type in ("negexppow", "halfnorm2", "negexp2", "logistic2", "power2")
        if stepsspec
            length(steps) == 2 || throw(ArgumentError("Can only specify a single value for the 'steps' argument for this type of selection model."))   # R checks length 2 (1 was appended)
        else
            steps = [0.0]
        end
        merge!(d, Dict(:deltas => 2, :tf => ["exp", "exp"], :inv => ["log", "log"], :lb => [0.0, 0.0], :ub => [Inf, Inf],
                       :init => (type == "negexppow" ? [1.0, 1.0] : [1.0, 0.25]), :dmin => [0.0, 0.0], :dmax => [100.0, 100.0],
                       :H0 => [0.0, 0.0], :LRT => [true, true], :pval_min => 0.0, :ll => :cont))
    elseif type == "stepfun"
        stepsspec || throw(ArgumentError("Must specify the 'steps' argument for this type of selection model."))
        nd = length(steps)
        if decreasing
            merge!(d, Dict(:deltas => nd, :tf => fill("I", nd), :inv => fill("I", nd), :lb => [0.0; fill(-Inf, nd - 1)],
                           :ub => [1.0; fill(Inf, nd - 1)], :init => [1.0; fill(-2.0, nd - 1)], :dmin => zeros(nd),
                           :dmax => ones(nd), :delta_max_check => false, :defmap => true))
        else
            merge!(d, Dict(:deltas => nd, :tf => fill("exp", nd), :inv => fill("log", nd), :lb => zeros(nd),
                           :ub => fill(Inf, nd), :init => _r_seq_len(1.0, 0.8, nd), :dmin => zeros(nd),
                           :dmax => fill(100.0, nd)))
        end
        merge!(d, Dict(:H0 => ones(nd), :LRT => fill(true, nd), :pval_min => 0.0, :ll => :stepfun))
    elseif type == "stepcon"
        stepsspec || throw(ArgumentError("Must specify the 'steps' argument for this type of selection model."))
        nd = length(steps)
        merge!(d, Dict(:deltas => nd, :tf => fill("plogis", nd), :inv => fill("qlogis", nd), :lb => zeros(nd),
                       :ub => ones(nd), :init => _r_seq_len(1.0, 0.5, nd), :dmin => zeros(nd), :dmax => ones(nd),
                       :delta_max_check => false, :H0 => ones(nd), :LRT => fill(true, nd), :pval_min => 0.0,
                       :ll => :stepfun))
    elseif type == "trunc"
        length(steps) == 1 || throw(ArgumentError("Can only specify a single value for the 'steps' argument for this type of selection model."))
        merge!(d, Dict(:deltas => 1, :tf => ["exp"], :inv => ["log"], :lb => [0.0], :ub => [Inf], :init => [1.0], :dmin => [0.0],
                       :dmax => [100.0], :H0 => [1.0], :LRT => [true], :pval_min => 0.0, :ll => :trunc))
    elseif type == "truncest"
        sdy = std(yi)
        merge!(d, Dict(:deltas => 2, :tf => ["exp", "I"], :inv => ["log", "I"], :lb => [0.0, -Inf], :ub => [Inf, Inf],
                       :init => [1.0, mean(yi)],
                       :dmin => [0.0, alternative == "greater" ? minimum(yi) - sdy : minimum(yi)],
                       :dmax => [100.0, alternative == "greater" ? maximum(yi) : maximum(yi) + sdy],
                       :H0 => [1.0, 0.0], :LRT => [true, false], :pval_min => 0.0, :ll => :trunc))
    else
        throw(ArgumentError("Unknown 'type' specified."))
    end
    d, steps
end

# the control values in the order the user gave them (R lists unknown optim control names in that order)
_sel_ctrl(c) = c === nothing ? Pair{String,Any}[] :
               Pair{String,Any}[replace(String(k), "." => "_") => v for (k, v) in (c isa AbstractVector ? c : pairs(c))]

"""
    selmodel(x::RmaUni; type, alternative="greater", prec=nothing, subset=nothing, delta=nothing,
             steps=nothing, decreasing=false, control=nothing, tau2, beta, skiphes=false, skiphet=false,
             skipintcheck=false, scaleprec=true, defmap=false, ptable=false, retopt=false, digits=nothing) -> RmaUniSelmodel

Translation of R's `selmodel.rma.uni()`. `type` is one of `"beta"`, `"halfnorm"`, `"negexp"`, `"logistic"`,
`"power"`, `"negexppow"`, `"halfnorm1"`, `"negexp1"`, `"logistic1"`, `"power1"`, `"halfnorm2"`,
`"negexp2"`, `"logistic2"`, `"power2"`, `"stepfun"`, `"stepcon"`, `"trunc"`, `"truncest"` (R's
`grep()` on the list). `"stepcon"` (a step function with delta1 >= delta2 >= ...) is fitted, as in R, with
Rsolnp's `solnp()` (translated in solnp.jl); `control=(optimizer="solnp",)` uses it for the other types too.
The nloptr option for stepcon uses COBYLA. Optimizers constrOptim.nl and auglag are not available. A model
not fitted with ML/FE is first refitted with ML, as R does. `control` takes R's names
(`delta_init`, `beta_init`, `tau2_init`, `delta_min`, `delta_max`, `tau2_max`, `tau2tol`, `deltatol`,
`pval_min`, `hes_beta_fix`, `hes_tau2_fix`, `hes_delta_fix`, `htransf`, `hessianCtrl`, `scaleX`, `intCtrl`
and the `optim` options `maxit`, `reltol`, `abstol`, `ndeps`). `subset` (a logical vector or row numbers) and `pval` take
one value per row of the original data, before the fit's own `subset` and missing values, as in R; for a fit that is
refitted with ML (R refits from the studies used, as here) one value per study of the fit. If the optimiser does not converge an
error with R's message is thrown, as in R. `digits` (one number or a named set) sets the digits of the printed result;
by default those of `x`. Returns an [`RmaUniSelmodel`](@ref) (with `ptable=true`, only the table of p-value counts).
"""
function selmodel(x::RmaUni; kwargs...)
    res = _selmodel_fit(x; kwargs...)
    _record_fit_call!(res, selmodel, (x,), (; (k => v for (k, v) in kwargs if v !== nothing)...))   # R: x$call
    return res
end

# R: a selection model inherits from "rma.uni" and is accepted: its estimates, tau^2 and log-likelihood take the place of
# those of the fit
function selmodel(x::RmaUniSelmodel; ni=x.ni, kwargs...)
    obj = deepcopy(ProfileLikelihoodSel.selobj(x))
    _set_fit_digits!(obj, _fit_digits(x))
    res = _selmodel_fit(obj; ni=ni, kwargs...)
    _record_fit_call!(res, selmodel, (x,), (; (k => v for (k, v) in kwargs if v !== nothing)...))
    return res
end

function _selmodel_fit(x::RmaUni; type=nothing, alternative::AbstractString="greater", prec=nothing, subset=nothing,
                  delta=nothing, steps=nothing, decreasing::Bool=false, control=nothing, tau2=nothing, beta=nothing,
                  skiphes::Bool=false, skiphet::Bool=false, skipintcheck::Bool=false, scaleprec=nothing,
                  defmap::Bool=false, ptable::Bool=false, retopt::Bool=false, pval=nothing, verbose::Real=false,
                  ni=nothing, digits=nothing, kwargs...)
    # `ni` = R's x$ni (sample sizes; the Julia RmaUni does not keep them); other keywords = R's `...`
    # R: .get.digits(digits, xdigits=x$digits): the digits of the fit, with an explicit 'digits' on top (taken before
    # the fit may be replaced by an ML refit below)
    xdigits = digits === nothing ? _fit_digits(x) : _rdigits_arg(digits, x)
    alternative = _match_arg(String(alternative), ["two.sided", "greater", "less"])
    x.allvipos || throw(ArgumentError("Cannot fit selection model when one or more sampling variances are non-positive."))
    (!x.weighted || x.weights !== nothing) && throw(ArgumentError("Cannot fit selection model for unweighted models or models with custom weights."))
    type === nothing && throw(ArgumentError("Must choose a specific selection model via the 'type' argument (see 'help(selmodel)' for options)."))
    type = String(type)
    h = filter(t -> occursin(Regex(type), t), collect(_SEL_TYPES))     # R type.options[grep(type, type.options)[1]]
    type_ = isempty(h) ? nothing : h[1]
    type_ === nothing && throw(ArgumentError("Unknown 'type' specified (see 'help(selmodel)' for options)."))
    verbose != 0 && @info "fitting selection model (type=$type_) ..."
    if type_ in ("trunc", "truncest") && alternative == "two.sided"
        throw(ArgumentError("Cannot use alternative='two-sided' with this type of selection model."))
    end
    if type_ != "stepfun" && decreasing
        @warn "Argument 'decreasing' ignored (not applicable to this type of selection model)."
        decreasing = false
    end
    con_in = _sel_ctrl(control)
    if !isempty(kwargs)       # R .chkdots()
        nm = [String(a) for a in keys(kwargs)]
        @warn "Extra argument" * (length(nm) > 1 ? "s " : " ") * "(" * join(["'$a'" for a in nm], ", ") * ") disregarded."
    end

    meth = x.method
    # R: x$ni, the sample sizes of the fit (recovered from its recorded call), for prec = "ninv" / "sqrtninv"
    nifit = ni === nothing && prec !== nothing ? fit_ni(x) : nothing
    nifit !== nothing && (nifit = nifit[x.not_na])
    # The R-order path supports continuous models and the translated stepcon optimizers
    # when the base fit uses supported weighting and variance controls.
    rstart_ok = _selr_on() && !(type_ == "stepfun" && decreasing) && _selr_supported_start(x)
    if !(meth in ("FE", "EE", "CE", "ML"))
        # R: x$yi keeps its attributes measure and ni, and slab when no study was left out for missing values.
        # trimfill() puts its labels in x$slab only, so the refit of its result numbers the studies
        slab_ = !all(x.not_na) ? nothing : getfield(x, :rx) isa TrimfillRma ? collect(1:length(x.slab)) : x.slab
        ni_ = fit_ni(x); ni_ === nothing || (ni_ = ni_[x.not_na])
        x = try
            with_logger(NullLogger()) do
                # R passes x$X with its column names, so the refit keeps the names of the coefficients
                rma_uni(x.yi, x.vi; weights=x.weights,
                        mods=NamedTuple{Tuple(Symbol.(x.coefnames))}(Tuple(collect(c) for c in eachcol(x.X))),
                        intercept=false, method="ML", weighted=x.weighted,
                        test=x.test, level=x.level, tau2=(x.tau2_fix ? x.tau2 : nothing), control=_fullcontrol(x), skipr2=true,
                        measure=x.measure, slab=slab_, ni=ni_)
            end
        catch
            error("Could not refit input model using method='ML'.")
        end
        meth = "ML"
    end
    fe = meth in ("FE", "EE", "CE")
    tau2_arg = tau2 === nothing ? (fe ? 0.0 : (x.tau2_fix ? float(x.tau2) : NaN)) : float(tau2)
    tau2fix = x.tau2_fix || (tau2 !== nothing && !isnan(tau2_arg))
    p, k = x.p, x.k
    betaspec = beta !== nothing
    beta_arg = betaspec ? collect(Float64, beta) : fill(NaN, p)
    yi = copy(x.yi); vi = copy(x.vi); X = copy(x.X)

    precspec = prec !== nothing
    if precspec
        prec = _match_arg(String(prec), ["sei", "vi", "ninv", "sqrtninv"])     # R match.arg
        prec in ("ninv", "sqrtninv") && ni === nothing && (ni = nifit)
        if prec in ("ninv", "sqrtninv") && (ni === nothing || any(v -> ismissing(v) || isnan(v), ni))
            throw(ArgumentError("No sample size information stored in model object (or sample size information stored in model object contains NAs)."))
        end
        preci = prec == "sei" ? sqrt.(vi) : prec == "vi" ? copy(vi) : prec == "ninv" ? 1 ./ Float64.(ni) : 1 ./ sqrt.(Float64.(ni))
        (scaleprec === nothing || scaleprec) && (preci = preci ./ maximum(preci))
    else
        preci = ones(k)
    end
    if pval !== nothing      # R: the length is checked against x$k.all, then .getsubset(pvals, x$subset) and pvals[x$not.na]
        # (a `missing` value is R's NA, as NaN is)
        pvals = Float64[ismissing(v) ? NaN : Float64(v) for v in (pval isa Union{Number,Missing} ? [pval] : pval)]
        length(pvals) == x.k_all || throw(ArgumentError("Length of the 'pval' argument ($(length(pvals))) does not correspond to the size of the original dataset ($(x.k_all))."))
        pvals = _rsub(pvals, x)[x.not_na]
        any(isnan, pvals) && throw(ArgumentError("No missing values in 'pval' argument allowed."))
        any(v -> v <= 0 || v > 1, pvals) && throw(ArgumentError("One or more 'pval' values are <= 0 or > 1."))
    end

    stepsspec = false
    steps_v = [NaN]
    if steps !== nothing
        steps_raw = steps isa Union{Number,Missing} ? [steps] : steps
        # R treats a single NA or NaN cutoff as unspecified.
        cutoffs = Float64[ismissing(s) ? NaN : s for s in steps_raw]
        stepsspec = !(length(cutoffs) == 1 && isnan(only(cutoffs)))
    end
    if stepsspec
        any(isnan, cutoffs) && throw(ArgumentError("No missing values allowed in 'steps' argument."))
        steps_v = sort(unique(cutoffs))
        type_ != "trunc" && any(s -> s < 0 || s > 1, steps_v) && throw(ArgumentError("Value(s) specified for 'steps' argument must be between 0 and 1."))
        if !(type_ in ("trunc", "beta"))
            steps_v[1] == 0 && throw(ArgumentError("Lowest 'steps' value must be > 0."))
            steps_v[end] != 1 && push!(steps_v, 1.0)
        end
    end
    if type_ == "trunc" && !stepsspec
        stepsspec = true; steps_v = [0.0]
    end
    if subset === nothing
        subset_v = fill(true, k)
    else
        # R: .chksubset(subset, x$k.all), then .getsubset(subset, x$subset) and subset[x$not.na]: one value per row of
        # the original data (a logical vector, NA counting as FALSE, or row numbers, negative to leave rows out)
        subset_v = _es_chksubset(subset isa AbstractVector ? subset : [subset], x.k_all, "subset")
        subset_v = _rsub(subset_v, x)[x.not_na]
    end

    # ----- control
    con = Dict{String,Any}("delta_init" => nothing, "beta_init" => nothing, "tau2_init" => nothing, "delta_min" => nothing,
                           "delta_max" => nothing, "tau2_max" => Inf, "tau2tol" => min(minimum(vi ./ 10), 1e-4), "deltatol" => 1e-4,
                           "pval_min" => nothing, "hes_beta_fix" => false, "hes_tau2_fix" => false, "hes_delta_fix" => false,
                           "htransf" => false, "hessianCtrl" => nothing, "scaleX" => !betaspec, "optimizer" => "optim",
                           "optmethod" => "BFGS", "hesspack" => "numDeriv", "verbose" => false)
    optkw = Dict{Symbol,Any}(); optraw = Dict{String,Any}(); optorder = String[]
    intctrl = Dict{String,Any}("subdivisions" => 100, "rel_tol" => eps(Float64)^0.25)
    for (kn, v) in con_in
        if kn == "intCtrl"
            for (a, b) in pairs(v)
                intctrl[replace(String(a), "." => "_")] = b
            end
            continue
        end
        hits = [c for c in keys(con) if c == kn]
        isempty(hits) && (hits = [c for c in keys(con) if startswith(c, kn)])
        if length(hits) == 1
            con[hits[1]] = v
        else
            haskey(optraw, kn) || push!(optorder, kn)
            optraw[kn] = v          # R: every other name is a control argument of the optimizer
        end
    end
    # R: optimizer <- match.arg(con$optimizer, c("optim", "nlminb", ...)): an unknown or ambiguous name stops here, before
    # the reset for type = "stepcon" (it used to fit with solnp and a warning); a unique prefix is completed
    let o = con["optimizer"]
        (o isa AbstractString || (o isa AbstractVector && all(z -> z isa AbstractString, o))) ||
            throw(ArgumentError("'arg' must be NULL or a character vector"))
        o isa AbstractVector && length(o) > 1 && throw(ArgumentError("'arg' must be of length 1"))
        con["optimizer"] = _match_arg(o isa AbstractVector ? (isempty(o) ? "" : String(o[1])) : String(o), _SEL_R_OPTIMIZERS)
    end
    # R: optimizer = "Nelder-Mead" or "BFGS" is shorthand for optimizer = "optim" with that method
    if con["optimizer"] in ("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent")
        con["optmethod"] = con["optimizer"]; con["optimizer"] = "optim"
    end
    con["optimizer"] == "alabama" && (con["optimizer"] = "constrOptim.nl")
    # R: type = "stepcon" uses solnp by default; other optimizers than the constrained ones are reset (with a warning)
    stepcon_reset = false
    if type_ == "stepcon"
        if con["optimizer"] == "optim" && con["optmethod"] == "BFGS"
            con["optimizer"] = "solnp"
        elseif !(con["optimizer"] in ("solnp", "nloptr", "constrOptim.nl", "auglag"))
            con["optimizer"] = "solnp"
            stepcon_reset = true
            @warn "Can only use optimizers 'solnp', 'nloptr', 'constrOptim.nl', or 'auglag' when type='stepcon' (resetting to 'solnp')."
        end
    end
    if type_ != "stepcon" && con["optimizer"] == "constrOptim.nl"
        con["optimizer"] = "optim"
        @warn "Cannot use 'constrOptim.nl' optimizer to fit this model (resetting to 'optim')."
    end
    use_nloptr = con["optimizer"] == "nloptr"
    use_nloptr && (type_ != "stepcon" || get(optraw, "algorithm", "NLOPT_LN_COBYLA") != "NLOPT_LN_COBYLA") &&
        throw(NotImplementedInPort("selmodel(optimizer='nloptr') supports NLOPT_LN_COBYLA for type='stepcon'."))
    (use_nloptr || (con["optimizer"] == "optim" && con["optmethod"] in ("BFGS", "Nelder-Mead", "CG", "L-BFGS-B", "Brent")) || con["optimizer"] in ("nlminb", "solnp")) ||
        throw(NotImplementedInPort("Only the optimizers optim (method 'BFGS', 'Nelder-Mead', 'CG', 'L-BFGS-B' or 'Brent'), nlminb, solnp and nloptr (type 'stepcon' with algorithm 'NLOPT_LN_COBYLA') are available."))
    use_nlminb = con["optimizer"] == "nlminb"
    use_solnp = con["optimizer"] == "solnp"
    # Explicitly choosing SOLNP is equivalent to the default for stepcon.
    # Requests that require an optimizer reset keep their portable path.
    r_order_optimizer = if type_ == "stepcon"
        use_nloptr || (use_solnp && !stepcon_reset)
    else
        !any(kv -> startswith("optimizer", first(kv)) || startswith("optmethod", first(kv)), con_in)
    end
    ron = rstart_ok && r_order_optimizer
    # beta and tau^2 of the start fit as R's rma.uni() computes them (to the last bit on macOS arm64).
    # The start is the object's own beta and tau^2, as in R; R's rounding replaces them only when they are that fit (a profile or
    # confint refit passes the selection model's estimates in an object with method "ML", and those stay the start).
    rstart = nothing
    if ron
        start_control = _fullcontrol(x)
        rstart = _selr_start_fit(collect(Float64, x.yi), collect(Float64, x.vi), Matrix{Float64}(x.X), meth;
                                 threshold=start_control[:threshold], maxiter=start_control[:maxiter])
        if rstart !== nothing
            near(a, b) = abs(a - b) <= 1e-12 + 1e-8 * abs(b)
            (length(rstart[1]) == length(x.beta) && all(near.(vec(x.beta), rstart[1])) && near(x.tau2, rstart[2])) || (rstart = nothing)
        end
    end
    if pval === nothing
        pvals = ron ? [_selr_pval(yi[i], sqrt(vi[i]), alternative) for i in eachindex(yi)] : _selmodel_pval(yi, vi, alternative)
    end
    optname = use_nloptr ? "nloptr::nloptr" : use_solnp ? "Rsolnp::solnp" : con["optimizer"]       # R's name in the convergence message
    use_solnp && !any(k -> startswith(lowercase(k), "trace"), keys(optraw)) && (optraw["trace"] = false)   # R: .chkopt()
    optim_null = false
    unknown_optnames = String[]
    for kn in optorder
        (use_nlminb || use_solnp || use_nloptr) && break
        kn in ("trace", "fnscale", "parscale", "ndeps", "maxit", "abstol", "reltol", "alpha", "beta", "gamma", "REPORT",
               "warn_1d_NelderMead", "type", "lmm", "factr", "pgtol", "tmax", "temp") || push!(unknown_optnames, kn)
    end
    for (kn, v) in optraw
        (use_nlminb || use_solnp || use_nloptr) && continue      # nlminb() / solnp() match the names themselves
        # R: optim() stops for control 'trace' or 'maxit' set to NULL (here `nothing`); selmodel() then gives its own
        # optimization error
        if v === nothing && kn in ("trace", "maxit")
            optim_null = true; continue
        end
        okn = con["optmethod"] == "CG" ? ("maxit", "reltol", "abstol", "ndeps", "type") :
              con["optmethod"] == "L-BFGS-B" ? ("maxit", "reltol", "abstol", "ndeps", "factr", "pgtol", "lmm") :
              ("maxit", "reltol", "abstol", "ndeps")
        # R: optim() keeps only the names it knows (trace, fnscale, parscale, ndeps, maxit, abstol, reltol, alpha, beta,
        # gamma, REPORT, warn.1d.NelderMead, type, lmm, factr, pgtol, tmax, temp); any other name (for example lower or
        # upper, which are arguments of optim() and not control values) has no effect
        kn in ("trace", "fnscale", "parscale", "ndeps", "maxit", "abstol", "reltol", "alpha", "beta", "gamma", "REPORT",
               "warn_1d_NelderMead", "type", "lmm", "factr", "pgtol", "tmax", "temp") || continue
        # control values that belong to another method of optim() are read and not used there
        om = con["optmethod"]
        ((kn in ("alpha", "beta", "gamma", "warn_1d_NelderMead") && om != "Nelder-Mead") || (kn == "type" && om != "CG") ||
         (kn in ("lmm", "factr", "pgtol") && om != "L-BFGS-B") || (kn in ("tmax", "temp") && om != "SANN")) && continue
        kn in okn || throw(NotImplementedInPort("optim control argument '$kn' is not implemented."))
        optkw[Symbol(kn)] = v
    end
    # R: optim(par, fn, method = optmethod, control = optcontrol) or nlminb(start, fn, control = optcontrol)
    # ineqfun: R's .rma.selmodel.ineqfun.pos (type = "stepcon": delta1 - delta2, delta2 - delta3, ... in [0, 1]); the
    # LRT fits of R pass no inequality function, so solnp() runs unconstrained there
    function sel_optimize(fn, par; ineqfun=nothing, nineq=0, warn::Bool=false)
        optim_null && error("optim control set to NULL")
        if use_solnp
            r = SolnpPort.solnp(collect(Float64, par), fn; ineqfun=ineqfun,
                                ineqLB=(ineqfun === nothing ? nothing : zeros(nineq)),
                                ineqUB=(ineqfun === nothing ? nothing : ones(nineq)), control=optraw, warn=warn, r_order=ron)
            return (par=r.pars, value=r.values[end], counts=(r.nfuneval, nothing), convergence=r.convergence)
        end
        if use_nloptr
            # The selection likelihood uses the full transformed parameter vector.
            # COBYLA expects nonpositive inequalities, the reverse of SOLNP's.
            start = collect(Float64, par)
            isnan(fn(start)) && throw(ArgumentError("objective in x0 returns NA"))
            inequality = ineqfun === nothing ? (_ -> Float64[]) : (z -> -ineqfun(z))
            absolute = get(optraw, "xtol_abs", zeros(length(start)))
            if absolute isa Number || length(absolute) == 1
                absolute = fill(Float64(absolute isa Number ? absolute : only(absolute)), length(start))
            end
            tolerance = get(optraw, "tol_constraints_ineq", fill(1e-8, nineq))
            tolerance isa Number && (tolerance = [Float64(tolerance)])
            length(tolerance) == nineq || throw(DimensionMismatch("tol_constraints_ineq must have one value per inequality"))
            r = NativeCobyla.minimize(fn, start; inequality=inequality, constraint_tolerance=tolerance,
                maxeval=Int(get(optraw, "maxeval", 100)), xtol_rel=get(optraw, "xtol_rel", 1e-4),
                xtol_abs=absolute, ftol_rel=get(optraw, "ftol_rel", 1e-8),
                ftol_abs=get(optraw, "ftol_abs", 0.0), stopval=get(optraw, "stopval", -Inf),
                maxtime=get(optraw, "maxtime", 0.0))
            return (par=r.solution, value=r.objective, counts=(r.evaluations, nothing),
                    convergence=1 <= r.status <= 4 ? 0 : r.status, status=r.status)
        end
        # R: optim() warns about control names it does not know; the main fit runs under suppressWarnings, the
        # tau^2 = 0 fit (warn = true here) does not
        warn && !use_nlminb && !isempty(unknown_optnames) && @warn "unknown names in control: $(join(unknown_optnames, ", "))"
        use_nlminb || return _sel_optim_dispatch(con["optmethod"], fn, par; optkw..., fused=ron)
        # R: nlminb() warns about control names it does not know (the main fit runs under suppressWarnings, the tau^2 = 0
        # fit does not); the text is R's, singular or plural by the number of control elements
        if warn && !isempty(optraw)
            msg = NlminbDrmnf._unrecognized_control_msg([replace(k, "_" => ".") for k in optorder])
            msg === nothing || @warn msg
        end
        r = _nlminb_fit(fn, par, optraw; verbose=con["verbose"] != false && con["verbose"] != 0, check=false)
        (par=r.par, value=r.objective, counts=(r.evaluations.function, r.evaluations.gradient), convergence=r.convergence,
         message=r.message)
    end
    # R: match.arg(con$hesspack, c("numDeriv", "pracma", "calculus"))
    let hp = [h for h in ("numDeriv", "pracma", "calculus") if startswith(h, String(con["hesspack"]))]
        length(hp) == 1 || throw(ArgumentError("'arg' should be one of “numDeriv”, “pracma”, “calculus”"))
        con["hesspack"] = hp[1]
    end
    hessctrl = Dict{Symbol,Any}(:r => 6, :d => 0.1, :eps => 1e-4, :v => 2, :h => eps(Float64)^(1 / 4), :accuracy => 4, :stepsize => nothing)
    con["hessianCtrl"] === nothing || for (a, b) in pairs(con["hessianCtrl"]); hessctrl[Symbol(a)] = b; end
    # the Hessian of the log-likelihood `fh` at `xh` with the package chosen by control hesspack (R: hescall)
    function sel_hessian(fh, xh)
        if con["hesspack"] == "numDeriv"
            # R: numDeriv::hessian(.selmodel.ll, x, method.args = con$hessianCtrl), r = 6 unless given (numderiv.jl)
            return numderiv_hessian(fh, xh; method_args=numderiv_ctrl(con["hessianCtrl"], 6))
        elseif con["hesspack"] == "pracma"
            return _sel_pracma_hessian(fh, xh, Float64(hessctrl[:h]))
        else
            Hc = _dm_hessian(z -> [fh(z)], collect(Float64, xh), 1; acc=Int(hessctrl[:accuracy]), stepsize=hessctrl[:stepsize])
            return Hc[1, :, :]
        end
    end

    # ----- scale moderators (R: scaleX)
    int_only, int_incl = x.int_only, x.int_incl
    Xsave = nothing; mX = nothing
    if !int_only && int_incl && con["scaleX"]
        Xsave = copy(X)
        meanX = vec(mean(X[:, 2:end]; dims=1)); sdX = vec(std(X[:, 2:end]; dims=1))
        isd = [_is_dummy(X[:, j]) for j in 1:p]
        mX = zeros(p, p); mX[1, 1] = 1.0
        mX[1, 2:end] = -[isd[j + 1] ? 0.0 : meanX[j] / sdX[j] for j in 1:p-1]
        mX[2:end, 2:end] = Diagonal([isd[j + 1] ? 1.0 : 1 / sdX[j] for j in 1:p-1])
        for j in 1:p
            isd[j] || (X[:, j] = (X[:, j] .- mean(X[:, j])) ./ std(X[:, j]))
        end
    end
    beta_init = con["beta_init"] === nothing ? (rstart === nothing ? copy(x.beta) : copy(rstart[1])) : collect(Float64, con["beta_init"] isa Number ? [con["beta_init"]] : con["beta_init"])
    length(beta_init) == p || throw(ArgumentError("Length of the 'beta.init' argument ($(length(beta_init))) does not match the actual number of parameters ($p)."))
    mX === nothing || (beta_init = mX \ beta_init)
    tau2_max = float(con["tau2_max"])
    x.tau2 >= tau2_max && throw(ArgumentError("Value of 'tau2.max' must be > tau^2 value."))
    if con["tau2_init"] === nothing
        tau2_init = ron ? _selr_log((rstart === nothing ? x.tau2 : rstart[2]) + 1e-3) : log(x.tau2 + 1e-3)
    else
        t2i = collect(Float64, con["tau2_init"] isa Number ? [con["tau2_init"]] : con["tau2_init"])      # R's checks
        length(t2i) == 1 || throw(ArgumentError("Argument 'tau2.init' should specify a single value."))
        t2i[1] <= 0 && throw(ArgumentError("Value of 'tau2.init' must be > 0."))
        t2i[1] >= tau2_max && throw(ArgumentError("Value of 'tau2.init' must be < 'tau2.max'."))
        tau2_init = log(t2i[1])
    end

    td, steps_v = _sel_typedef(type_, steps_v, stepsspec, decreasing, yi, alternative)
    deltas = td[:deltas]
    if type_ == "stepfun" && precspec
        if decreasing
            @warn "Argument 'prec' ignored (not applicable to this type of selection model)."; preci = ones(k)
        else
            @warn "Adding a precision measure to this selection model is undocumented and experimental."
        end
    elseif type_ == "stepcon" && precspec
        @warn "Argument 'prec' ignored (not applicable to this type of selection model)."; preci = ones(k)
    elseif precspec && type_ in ("beta", "trunc", "truncest")
        @warn "Argument 'prec' ignored (not applicable to this type of selection model)."
    end
    if type_ == "truncest"
        stepsspec && @warn "Argument 'steps' ignored (not applicable to this type of selection model)."
        stepsspec = false; steps_v = [NaN]
    end
    delta_lb = Float64.(td[:lb]); delta_ub = Float64.(td[:ub])
    lb_excl = type_ == "beta" ? [true, true] : fill(false, deltas)
    ub_excl = fill(false, deltas)
    delta_max_check = td[:delta_max_check]
    (type_ == "stepfun" && decreasing && con["htransf"] == true) && throw(ArgumentError("Cannot use 'htransf=TRUE' for this type of selection model."))
    # R's checks on delta, delta.min, delta.max, delta.init (lower-bound loop, then upper-bound loop)
    function _bounds(v, nm, naok)
        for j in 1:deltas
            (naok && isnan(v[j])) && continue
            lb_excl[j] && v[j] <= delta_lb[j] && throw(ArgumentError("Value of '$nm[$j]' must be > $(_rnum(delta_lb[j])) for this type of selection model."))
            !lb_excl[j] && v[j] < delta_lb[j] && throw(ArgumentError("Value of '$nm[$j]' must be >= $(_rnum(delta_lb[j])) for this type of selection model."))
        end
        for j in 1:deltas
            (naok && isnan(v[j])) && continue
            ub_excl[j] && v[j] >= delta_ub[j] && throw(ArgumentError("Value of '$nm[$j]' must be < $(_rnum(delta_ub[j])) for this type of selection model."))
            !ub_excl[j] && v[j] > delta_ub[j] && throw(ArgumentError("Value of '$nm[$j]' must be <= $(_rnum(delta_ub[j])) for this type of selection model."))
        end
    end
    function _vec(v, nm)
        w = Float64[(z === nothing || z === missing) ? NaN : Float64(z) for z in (v isa Number ? [v] : v)]
        length(w) == 1 && (w = fill(w[1], deltas))
        length(w) == deltas || throw(ArgumentError("Argument '$nm' should be of length $deltas for this type of selection model."))
        w
    end
    if delta === nothing
        delta_arg = fill(NaN, deltas)
    else
        delta_arg = _vec(delta, "delta")
        _bounds(delta_arg, "delta", true)
    end
    if type_ == "stepfun"
        decreasing ? (delta_arg[1] = 1.0) : (isnan(delta_arg[1]) && (delta_arg[1] = 1.0))
    end
    type_ == "stepcon" && (delta_arg[1] = 1.0)
    delta_min = _vec(con["delta_min"] === nothing ? td[:dmin] : con["delta_min"], "delta.min")
    any(isnan, delta_min) && throw(ArgumentError("No missing values allowed in 'delta.min'."))
    _bounds(delta_min, "delta.min", false)
    delta_min = [!isnan(delta_arg[j]) && delta_min[j] > delta_arg[j] ? delta_arg[j] - eps(Float64)^0.2 : delta_min[j] for j in 1:deltas]
    delta_max = _vec(con["delta_max"] === nothing ? td[:dmax] : con["delta_max"], "delta.max")
    any(isnan, delta_max) && throw(ArgumentError("No missing values allowed in 'delta.max'."))
    _bounds(delta_max, "delta.max", false)
    any(delta_max .< delta_min) && throw(ArgumentError("Value(s) of 'delta.max' must be >= value(s) of 'delta.min'."))
    delta_max = [!isnan(delta_arg[j]) && delta_max[j] < delta_arg[j] ? delta_arg[j] + eps(Float64)^0.2 : delta_max[j] for j in 1:deltas]
    delta_init = _vec(con["delta_init"] === nothing ? td[:init] : con["delta_init"], "delta.init")
    any(isnan, delta_init) && throw(ArgumentError("No missing values allowed in 'delta.init'."))
    _bounds(delta_init, "delta.init", false)
    mapfun = Vector{Union{Nothing,String}}(fill(nothing, deltas)); mapinvfun = Vector{Union{Nothing,String}}(fill(nothing, deltas))
    if defmap || td[:defmap] || any(isinf, delta_max)
        mapfun = Vector{Union{Nothing,String}}(td[:tf]); mapinvfun = Vector{Union{Nothing,String}}(td[:inv])
    end
    type_ == "truncest" && (mapfun[2] = "I"; mapinvfun[2] = "I")
    delta_init_t = [_mapinvfun(delta_init[j], delta_min[j], delta_max[j], mapinvfun[j]) for j in 1:deltas]
    delta_init_t = [isnan(delta_arg[j]) ? delta_init_t[j] : delta_arg[j] for j in 1:deltas]
    pval_min = con["pval_min"] === nothing ? td[:pval_min] : float(con["pval_min"])

    nfree = (fe || tau2fix ? 0 : 1) + count(isnan, delta_arg)
    ksub = count(subset_v)
    ksub < p + nfree && throw(ArgumentError("Number of studies ($(subset === nothing ? "k" : "k_subset")=$ksub) is too small to fit the selection model."))
    pvals = [pv < pval_min ? pval_min : pv for pv in pvals]
    pvals = [pv > 1 - pval_min ? 1 - pval_min : pv for pv in pvals]

    pgrp = nothing; ptab = nothing
    if type_ != "trunc" && stepsspec
        pgrp, ptab = _ptable_sel(pvals, steps_v, subset_v)
        ptable && return ptab
        if any(last.(ptab) .== 0) && !skipintcheck
            type_ == "stepfun" && any(isnan, delta_arg[2:end]) && @warn "One or more intervals do not contain any observed p-values."
            type_ != "stepfun" && @warn "One of the intervals does not contain any observed p-values."
        end
    end
    ctx = (; yi, vi, X, preci, subset=subset_v, p, pvals, deltas, mapfun, delta_min, delta_max, decreasing, tau2_max,
           steps=steps_v, pgrp, alternative, pval_min, type=type_, wi=_wi_factory(type_), rel_tol=float(intctrl["rel_tol"]),
           subdivisions=Int(intctrl["subdivisions"]), XR=Matrix{Float64}(X), wiR=_selr_wi_factory(type_, true),
           wiRv=_selr_wi_factory(type_, false))
    llfun0 = if td[:ll] == :cont
        ron ? _selr_ll_cont : _sel_ll_cont
    elseif td[:ll] == :trunc && ron
        _selr_ll_trunc
    elseif td[:ll] == :stepfun && ron
        # R's upper-tail qnorm for every optimizer (22 December 2026). It was on for nloptr only, because the pinned case
        # mol3 of runtests_jlfix15.jl (dat.molloy2014, steps 0.05, 0.3, 1) leaves its 1e-5 tolerance with it (se 6.5e-5).
        # That pinned number is R's fit of its own doubles, and the test feeds the port the same data rounded to 15 digits.
        # R run on those rounded doubles is itself 6.5e-5 from the pinned number, and with the upper tail the port equals R
        # bit for bit on both forms of the data (test/port/runtests_sel_stepcon_fullprec.jl, oracle_stepcon_fullprec/).
        (par, args...; dofit=false) -> _sel_ll_stepfun(par, args...; dofit, r_order=true, r_upper_tail=true)
    else
        td[:ll] == :stepfun ? _sel_ll_stepfun : _sel_ll_trunc
    end
    # test hook: every evaluation (parameters, value; `nothing` for an error) goes to _SEL_TRACE[] when it is set
    llfun = _SEL_TRACE[] === nothing ? llfun0 : function (par, a...; dofit=false)
        dofit && return llfun0(par, a...; dofit=true)
        v = try
            llfun0(par, a...)
        catch e
            _SEL_TRACE[](collect(Float64, par), nothing)
            rethrow(e)
        end
        _SEL_TRACE[](collect(Float64, par), v)
        v
    end

    par0 = [beta_init; tau2_init; delta_init_t]
    opt = try
        if type_ == "stepcon"
            unpack = ron ? _selr_unpack : _sel_unpack
            ineq = par -> (d_ = unpack(par, ctx, true, true, tau2_arg, beta_arg, delta_arg)[3]; -diff(d_))
            sel_optimize(par -> llfun(par, ctx, true, true, tau2_arg, beta_arg, delta_arg), par0; ineqfun=ineq, nineq=deltas - 1)
        else
            sel_optimize(par -> llfun(par, ctx, true, true, tau2_arg, beta_arg, delta_arg), par0)
        end
    catch e
        error("Error during the optimization. Use verbose=TRUE and see\n       help(selmodel) for more details on the optimization routines.")
    end
    retopt && return opt
    if opt.convergence != 0
        reason = use_nloptr ? "status = $(opt.status)" : "convergence = $(opt.convergence)"
        error("Optimizer ($optname) did not achieve convergence ($reason).")
    end
    par_hat = opt.par
    tau2_transf = par_hat[p + 1]
    delta_transf = par_hat[p + 2:p + 1 + deltas]
    fit = llfun(par_hat, ctx, true, true, tau2_arg, beta_arg, delta_arg; dofit=true)
    ll = fit.ll; beta_hat = fit.beta; tau2_hat = fit.tau2; delta_hat = fit.delta
    if any(isnan(delta_arg[j]) && delta_hat[j] <= delta_min[j] + eps(Float64)^0.25 for j in 1:deltas) ||
       (delta_max_check && any(isnan(delta_arg[j]) && delta_hat[j] >= delta_max[j] - 100 * eps(Float64)^0.25 for j in 1:deltas))
        @warn "One or more 'delta' estimates are (almost) equal to their lower or upper bound.\nTreat results with caution (or consider adjusting 'delta.min' and/or 'delta.max')."
    end

    # ----- Hessian
    H = fill(NaN, p + 1 + deltas, p + 1 + deltas)
    vb = fill(NaN, p, p); se_tau2 = NaN; vd = fill(NaN, deltas, deltas)
    beta_hes = con["hes_beta_fix"] ? copy(beta_hat) : beta_arg
    tau2_hes = (con["hes_tau2_fix"] || tau2_hat < con["tau2tol"]) ? tau2_hat : tau2_arg
    delta_hes = con["hes_delta_fix"] ? copy(delta_hat) :
                type_ == "stepfun" ? [delta_hat[j] < con["deltatol"] ? delta_hat[j] : delta_arg[j] for j in 1:deltas] : delta_arg
    hest = [isnan.(beta_hes); isnan(tau2_hes); isnan.(delta_hes)]
    if any(hest) && !skiphes
        if con["htransf"]
            fh = z -> llfun(z, ctx, true, true, tau2_hes, beta_hes, delta_hes); xh = par_hat
        else
            fh = z -> llfun(z, ctx, false, false, tau2_hes, beta_hes, delta_hes); xh = [beta_hat; tau2_hat; delta_hat]
        end
        Hh = try
            H = sel_hessian(fh, xh)
            H[hest, hest]
        catch
            @warn "Error when trying to compute the Hessian."; nothing
        end
        if Hh !== nothing
            iH = if ron
                _selr_chol2inv(Hh)                       # R: chol2inv(chol(H[hest, hest])) by libRlapack
            else
                try
                    ch = cholesky(Hermitian(Hh)); inv(ch)
                catch
                    nothing
                end
            end
            if iH === nothing || !all(isfinite, iH)
                @warn "Error when trying to invert the Hessian."
            else
                full = zeros(length(hest), length(hest)); full[hest, hest] = iH
                nb = isnan.(beta_hes)
                any(nb) && (vb[nb, nb] = full[1:p, 1:p][nb, nb])
                isnan(tau2_hes) && (se_tau2 = sqrt(full[p + 1, p + 1]))
                nd = isnan.(delta_hes)
                any(nd) && (vd[nd, nd] = full[p + 2:end, p + 2:end][nd, nd])
            end
        end
    end

    # ----- Wald-type tests
    if mX !== nothing
        beta_hat = mX * beta_hat
        vb = mX * vb * mX'
        X = Xsave
    end
    btt = x.btt
    QM = try
        Vb = vb[btt, btt]
        ch = cholesky(Hermitian(Vb)); b = beta_hat[btt]
        dot(b, inv(ch) * b)
    catch
        NaN
    end
    QMp = isnan(QM) ? NaN : ccdf(Chisq(x.m), QM)
    se = sqrt.(diag(vb)); zv = beta_hat ./ se
    pv = 2 .* ccdf.(Normal(), abs.(zv))
    crit = _qnorm_upper(x.level / 2)
    ci_lb = beta_hat .- crit .* se; ci_ub = beta_hat .+ crit .* se
    se_delta = sqrt.(diag(vd))
    if con["htransf"]
        zval_delta = fill(NaN, deltas); pval_delta = fill(NaN, deltas)
        ci_lb_delta = [_mapfun(delta_transf[j] - crit * se_delta[j], delta_min[j], delta_max[j], mapfun[j]) for j in 1:deltas]
        ci_ub_delta = [_mapfun(delta_transf[j] + crit * se_delta[j], delta_min[j], delta_max[j], mapfun[j]) for j in 1:deltas]
        vd = fill(NaN, deltas, deltas); se_delta = fill(NaN, deltas)
    else
        zval_delta = (delta_hat .- td[:H0]) ./ se_delta
        pval_delta = 2 .* ccdf.(Normal(), abs.(zval_delta))
        ci_lb_delta = delta_hat .- crit .* se_delta; ci_ub_delta = delta_hat .+ crit .* se_delta
    end
    ci_lb_delta = max.(ci_lb_delta, delta_lb); ci_ub_delta = min.(ci_ub_delta, delta_ub)
    ci_lb_delta = max.(ci_lb_delta, delta_min); ci_ub_delta = min.(ci_ub_delta, delta_max)
    if con["htransf"]
        ci_lb_tau2 = exp(tau2_transf - crit * se_tau2); ci_ub_tau2 = exp(tau2_transf + crit * se_tau2)
        se_tau2 = se_tau2 * exp(tau2_transf)
    else
        ci_lb_tau2 = tau2_hat - crit * se_tau2; ci_ub_tau2 = tau2_hat + crit * se_tau2
    end
    !isnan(ci_lb_tau2) && ci_lb_tau2 < 0 && (ci_lb_tau2 = 0.0)

    # ----- LRT for tau^2 = 0
    LRT_tau2 = LRTp_tau2 = NaN
    if !tau2fix && !fe && !skiphet
        # (R quirk, reproduced): R has already put back the unscaled X (X <- Xsave) here, so the tau^2 = 0
        # fit uses the original moderators with starting values on the rescaled-X scale.
        ctx0 = merge(ctx, (X=X, XR=Matrix{Float64}(X)))
        try
            # (R evaluates this fit with try() but without suppressWarnings(): solnp's warnings show)
            opt0 = sel_optimize(par -> llfun(par, ctx0, true, false, 0.0, beta_arg, delta_arg), par0; warn=true)
            if true      # R does not check opt.res$convergence here
                fit0 = llfun(opt0.par, ctx0, true, false, 0.0, beta_arg, delta_arg; dofit=true)
                LRT_tau2 = max(0.0, -2 * (fit0.ll - ll))
                LRTp_tau2 = ccdf(Chisq(1), LRT_tau2)
            end
        catch
        end
    end

    # ----- LRT for the selection parameter(s)
    ll0 = x.fit_stats.ML[1]
    LRT = max(0.0, -2 * (ll0 - ll))
    LRTdf = count(j -> isnan(delta_arg[j]) && td[:LRT][j], 1:deltas)
    LRTp = LRTdf > 0 ? ccdf(Chisq(LRTdf), LRT) : NaN
    parms = p + (fe || tau2fix ? 0 : 1) + count(isnan, delta_arg)
    fs_ML = [ll, -2ll, -2ll + 2parms, -2ll + parms * log(k),
             -2ll + 2parms * max(k, parms + 2) / (max(k, parms + 2) - parms - 1)]
    fs = (ML=fs_ML, REML=fill(NaN, 5))
    res = RmaUniSelmodel(; beta=beta_hat, se, zval=zv, pval=pv, ci_lb, ci_ub, vb, tau2=tau2_hat, se_tau2, ci_lb_tau2, ci_ub_tau2,
                   QM, QMp, delta=delta_hat, vd, se_delta, zval_delta, pval_delta, ci_lb_delta, ci_ub_delta, deltas,
                   delta_fix=.!isnan.(delta_arg), hessian=H, hest, ll, ll0, LRT, LRTdf, LRTp, LRT_tau2, LRTp_tau2,
                   type=type_, steps=steps_v, stepsspec, decreasing, alternative, pvals, pgrp, ptable=ptab, k, k0=count(.!subset_v),
                   k1=count(subset_v), p, parms, method=x.method, model="rma.uni.selmodel", int_only, int_incl, btt=copy(btt), m=x.m,
                   level=x.level, yi=copy(x.yi), vi=copy(x.vi), X=copy(x.X), fit_stats=fs, delta_lb, delta_ub, delta_min, delta_max, tau2_max,
                   pval_min, opt, coefnames=copy(x.coefnames), uni=_uni_replace(x), tau2_fix=tau2fix, betaspec, prec, scaleprec, control,
                   defmap=(defmap || decreasing), ni)      # R: decreasing=TRUE sets ddd$defmap <- TRUE, kept in x$defmap
    _set_fit_digits!(res, xdigits)                     # R: digits default x$digits
    return res
end

