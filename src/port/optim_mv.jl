# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S3: minimiser for rma_mv() likelihoods.
#
# R's rma.mv() minimises -logLik over the transformed parameters (log variances, atanh correlations,
# Cholesky factors) with nlminb() (PORT library, quasi-Newton with a trust region). The default
# optimizer "nlminb" is R's own algorithm (`_nlminb_fit`, the translated PORT routine DRMNF), so the
# fit stops where R stops. For the optimizers that are not translated the same objective is minimised
# by BFGS with a fourth-order central finite-difference gradient, followed by Newton polishing (the
# stand-in below); see PROVENANCE.md (S3).

include("nlopt_bobyqa.jl")

"""
    _fd_grad(f, x; h0=1e-4) -> Vector

Five-point central finite-difference gradient, step `h0 * max(1, |x_i|)`.
"""
function _fd_grad(f, x::AbstractVector; h0=1e-4)
    n = length(x)
    g = zeros(n)
    for i in 1:n
        h = h0 * max(1.0, abs(x[i]))
        xp = Float64.(x); xm = Float64.(x); xp2 = Float64.(x); xm2 = Float64.(x)
        xp[i] += h; xm[i] -= h; xp2[i] += 2h; xm2[i] -= 2h
        g[i] = (-f(xp2) + 8 * f(xp) - 8 * f(xm) + f(xm2)) / (12h)
    end
    return g
end

"""
    _bfgs_tr(f, g, x0; maxstep, gtol, maxiter) -> x

BFGS with a cap on the step length (a crude trust region, in the spirit of nlminb's PORT trust region)
followed by Newton polishing with a finite-difference Hessian of the gradient.
"""
function _bfgs_tr(f, g, x0::Vector{Float64}; maxstep=1.0, gtol=1e-9, maxiter=1000)
    x = copy(x0); n = length(x)
    fx = f(x); gx = g(x)
    B = Matrix{Float64}(I, n, n)
    for it in 1:maxiter
        norm(gx, Inf) < gtol && break
        dir = -B * gx
        if dot(dir, gx) >= 0
            B = Matrix{Float64}(I, n, n); dir = -gx
        end
        nd = norm(dir)
        nd > maxstep && (dir .*= maxstep / nd)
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

"""
    _optimize_mv(f, x0; gtol=1e-9, maxiter=500) -> (x, fx, gnorm)

Minimise the scalar function `f` (which may return `Inf` outside its domain) from `x0`: step-capped BFGS
from the start; for problems with at most 8 parameters a Nelder-Mead run (R's `nmmin`) from the start,
polished by BFGS, is also tried and the lower value kept (guards against flat or saturated regions).
"""
function _optimize_mv(f, x0::Vector{Float64}; gtol=1e-9, maxiter=500)
    g = x -> _fd_grad(f, x)
    x = _bfgs_tr(f, g, copy(x0); gtol=gtol, maxiter=maxiter)
    fx = f(x)
    for ms in (0.25, 0.05)   # smaller trust steps follow the valley nlminb follows when the likelihood is multimodal
        xs = _bfgs_tr(f, g, copy(x0); maxstep=ms, gtol=gtol, maxiter=maxiter)
        fs = f(xs)
        if isfinite(fs) && fs < fx - 1e-10 * max(1.0, abs(fx))
            x, fx = xs, fs
        end
    end
    if length(x0) <= 8
        xn, fn, _ = _mv_optim_nm(f, x0; reltol=1e-12, maxit=4000)
        xn = _bfgs_tr(f, g, xn; gtol=gtol, maxiter=maxiter)
        fn = f(xn)
        if isfinite(fn) && fn < fx - 1e-10 * max(1.0, abs(fx))
            x, fx = xn, fn
        end
    end
    return x, fx, norm(g(x), Inf)
end

# ---------------------------------------------------------------- R's optim(): Nelder-Mead, BFGS (vmmin), CG (cgmin)
# Translated from R's src/appl/optim.c (nmmin, vmmin, cgmin) and the numerical gradient of src/library/stats/src/optim.c
# (central differences, ndeps = 1e-3). Copyright (C) R Core Team, GPL-2.

function _mv_optim_nm(f, b0; abstol=-Inf, reltol=sqrt(eps(Float64)), maxit=500, alpha=1.0, bet=0.5, gamm=2.0)
    big = 1.0e35
    n = length(b0); B = copy(b0)
    P = zeros(n + 1, n + 2)
    fv = f(B)
    isfinite(fv) || error("function cannot be evaluated at initial parameters")
    funcount = 1
    convtol = reltol * (abs(fv) + reltol)
    n1 = n + 1; C = n + 2
    P[n1, 1] = fv
    for i in 1:n; P[i, 1] = B[i]; end
    L = 1; size_ = 0.0; step = 0.0
    for i in 1:n
        0.1 * abs(B[i]) > step && (step = 0.1 * abs(B[i]))
    end
    step == 0.0 && (step = 0.1)
    for j in 2:n1
        for i in 1:n; P[i, j] = B[i]; end
        trystep = step
        while P[j - 1, j] == B[j - 1]
            P[j - 1, j] = B[j - 1] + trystep
            trystep *= 10
        end
        size_ += trystep
    end
    oldsize = size_
    calcvert = true
    fail = 0
    while true
        if calcvert
            for j in 1:n1
                if j != L
                    for i in 1:n; B[i] = P[i, j]; end
                    fv = f(B); isfinite(fv) || (fv = big)
                    funcount += 1
                    P[n1, j] = fv
                end
            end
            calcvert = false
        end
        VL = P[n1, L]; VH = VL; H = L
        for j in 1:n1
            if j != L
                fv = P[n1, j]
                fv < VL && (L = j; VL = fv)
                fv > VH && (H = j; VH = fv)
            end
        end
        (VH <= VL + convtol || VL <= abstol) && break
        for i in 1:n
            temp = -P[i, H]
            for j in 1:n1; temp += P[i, j]; end
            P[i, C] = temp / n
        end
        for i in 1:n; B[i] = (1.0 + alpha) * P[i, C] - alpha * P[i, H]; end
        fv = f(B); isfinite(fv) || (fv = big)
        funcount += 1
        VR = fv
        if VR < VL
            P[n1, C] = fv
            for i in 1:n
                fv = gamm * B[i] + (1 - gamm) * P[i, C]
                P[i, C] = B[i]
                B[i] = fv
            end
            fv = f(B); isfinite(fv) || (fv = big)
            funcount += 1
            if fv < VR
                for i in 1:n; P[i, H] = B[i]; end
                P[n1, H] = fv
            else
                for i in 1:n; P[i, H] = P[i, C]; end
                P[n1, H] = VR
            end
        else
            if VR < VH
                for i in 1:n; P[i, H] = B[i]; end
                P[n1, H] = VR
            end
            for i in 1:n; B[i] = (1 - bet) * P[i, H] + bet * P[i, C]; end
            fv = f(B); isfinite(fv) || (fv = big)
            funcount += 1
            if fv < P[n1, H]
                for i in 1:n; P[i, H] = B[i]; end
                P[n1, H] = fv
            elseif VR >= VH
                calcvert = true
                size_ = 0.0
                for j in 1:n1
                    if j != L
                        for i in 1:n
                            P[i, j] = bet * (P[i, j] - P[i, L]) + P[i, L]
                            size_ += abs(P[i, j] - P[i, L])
                        end
                    end
                end
                if size_ < oldsize
                    oldsize = size_
                else
                    fail = 10; break
                end
            end
        end
        funcount <= maxit || break
    end
    funcount > maxit && (fail = 1)
    return [P[i, L] for i in 1:n], P[n1, L], fail
end

function _mv_optim_numgrad(f, p; ndeps=1e-3)
    n = length(p); g = zeros(n); x = copy(p)
    for i in 1:n
        x[i] = p[i] + ndeps; v1 = f(x)
        x[i] = p[i] - ndeps; v2 = f(x)
        g[i] = (v1 - v2) / (2 * ndeps)
        isfinite(g[i]) || error("non-finite finite-difference value [$i]")
        x[i] = p[i]
    end
    return g
end

function _optim_vmmin(f, gr, b0; maxit=100, abstol=-Inf, reltol=sqrt(eps(Float64)))
    stepredn = 0.2; acctol = 1e-4; reltest = 10.0
    n = length(b0); b = copy(b0)
    fv = f(b)
    isfinite(fv) || error("initial value in 'vmmin' is not finite")
    Fmin = fv
    funcount = gradcount = 1
    g = gr(b)
    iter = 1
    ilast = gradcount
    B = zeros(n, n); t = zeros(n); X = zeros(n); c = zeros(n)
    count = 0
    while true
        if ilast == gradcount
            B .= 0.0
            for i in 1:n; B[i, i] = 1.0; end
        end
        for i in 1:n; X[i] = b[i]; c[i] = g[i]; end
        gradproj = 0.0
        for i in 1:n
            s = 0.0
            for j in 1:i; s -= B[i, j] * g[j]; end
            for j in (i + 1):n; s -= B[j, i] * g[j]; end
            t[i] = s
            gradproj += s * g[i]
        end
        if gradproj < 0.0
            steplength = 1.0
            accpoint = false
            while true
                count = 0
                for i in 1:n
                    b[i] = X[i] + steplength * t[i]
                    reltest + X[i] == reltest + b[i] && (count += 1)
                end
                if count < n
                    fv = f(b)
                    funcount += 1
                    accpoint = isfinite(fv) && (fv <= Fmin + gradproj * steplength * acctol)
                    accpoint || (steplength *= stepredn)
                end
                (count == n || accpoint) && break
            end
            enough = (fv > abstol) && abs(fv - Fmin) > reltol * (abs(Fmin) + reltol)
            if !enough
                count = n
                Fmin = fv
            end
            if count < n
                Fmin = fv
                g = gr(b)
                gradcount += 1
                iter += 1
                D1 = 0.0
                for i in 1:n
                    t[i] = steplength * t[i]
                    c[i] = g[i] - c[i]
                    D1 += t[i] * c[i]
                end
                if D1 > 0
                    D2 = 0.0
                    for i in 1:n
                        s = 0.0
                        for j in 1:i; s += B[i, j] * c[j]; end
                        for j in (i + 1):n; s += B[j, i] * c[j]; end
                        X[i] = s
                        D2 += s * c[i]
                    end
                    D2 = 1.0 + D2 / D1
                    for i in 1:n, j in 1:i
                        B[i, j] += (D2 * t[i] * t[j] - X[i] * t[j] - t[i] * X[j]) / D1    # R vmmin(): X[i] * t[j]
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
            if ilast == gradcount
                count = n
            else
                ilast = gradcount
            end
        end
        iter >= maxit && break
        gradcount - ilast > 2 * n && (ilast = gradcount)
        (count != n || ilast != gradcount) || break
    end
    return b, Fmin, iter < maxit ? 0 : 1
end

function _optim_cgmin(f, gr, b0; maxit=100, abstol=-Inf, intol=sqrt(eps(Float64)), type=1)
    stepredn = 0.2; acctol = 1e-4; reltest = 10.0
    n = length(b0); Bv = copy(b0); X = zeros(n)
    c = zeros(n); g = zeros(n); t = zeros(n)
    setstep = 1.7; cyclimit = n
    tol = intol * n * sqrt(intol)
    fv = f(Bv)
    isfinite(fv) || error("Function cannot be evaluated at initial parameters")
    Fmin = fv
    gradcount = 0
    count = 0; cycle = 0; G1 = 0.0; steplength = 1.0
    while true
        for i in 1:n; t[i] = 0.0; c[i] = Bv[i]; end
        cycle = 0; oldstep = 1.0; count = 0
        while true
            cycle += 1; count += 1; gradcount += 1
            gradcount > maxit && return Bv, Fmin, 1
            g = gr(Bv)
            G1 = 0.0; G2 = 0.0
            for i in 1:n
                X[i] = Bv[i]
                if type == 1
                    G1 += g[i] * g[i]; G2 += c[i] * c[i]
                elseif type == 2
                    G1 += g[i] * (g[i] - c[i]); G2 += c[i] * c[i]
                else
                    G1 += g[i] * (g[i] - c[i]); G2 += t[i] * (g[i] - c[i])
                end
                c[i] = g[i]
            end
            if G1 > tol
                G3 = G2 > 0.0 ? G1 / G2 : 1.0
                gradproj = 0.0
                for i in 1:n
                    t[i] = t[i] * G3 - g[i]
                    gradproj += t[i] * g[i]
                end
                steplength = oldstep
                accpoint = false
                while true
                    count = 0
                    for i in 1:n
                        Bv[i] = X[i] + steplength * t[i]
                        reltest + X[i] == reltest + Bv[i] && (count += 1)
                    end
                    if count < n
                        fv = f(Bv)
                        accpoint = isfinite(fv) && fv <= Fmin + gradproj * steplength * acctol
                        if !accpoint
                            steplength *= stepredn
                        else
                            Fmin = fv
                        end
                    end
                    (count == n || accpoint) && break
                end
                if count < n
                    newstep = 2 * (fv - Fmin - gradproj * steplength)
                    if newstep > 0
                        newstep = -(gradproj * steplength * steplength / newstep)
                        for i in 1:n; Bv[i] = X[i] + newstep * t[i]; end
                        Fmin = fv
                        fv = f(Bv)
                        if fv < Fmin
                            Fmin = fv
                        else
                            for i in 1:n; Bv[i] = X[i] + steplength * t[i]; end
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
    return Bv, Fmin, 0
end

# ---------------------------------------------------------------- optim() of R, shared by rma.uni (location-scale) and rma.mv
# R's optim(par, fn, method = optmethod, control = optcontrol) with the default numerical gradient: the translated
# Nelder-Mead, BFGS and CG of optim.c and L-BFGS-B of lbfgsb.c. Returns (par, value, fail) with R's convergence code.
const _OPTIM_TRANSLATED = ("Nelder-Mead", "BFGS", "CG", "L-BFGS-B")
function _optim_run(fobj, par0::AbstractVector{<:Real}, optmethod::AbstractString, optcontrol)
    oc(k, d) = get(optcontrol, k, d)
    p0 = Float64.(collect(par0))
    if optmethod == "L-BFGS-B"
        res = OptimLbfgsb.optim_lbfgsb(fobj, p0; maxit=Int(oc(:maxit, 100)), factr=Float64(oc(:factr, 1e7)),
                                       pgtol=Float64(oc(:pgtol, 0.0)), lmm=Int(oc(:lmm, 5)),
                                       ndeps=oc(:ndeps, 1e-3), parscale=oc(:parscale, 1.0), fnscale=oc(:fnscale, 1.0))
        return res.par, res.value, res.convergence
    end
    reltol = Float64(oc(:reltol, sqrt(eps(Float64)))); abstol = Float64(oc(:abstol, -Inf))
    if optmethod == "Nelder-Mead"
        return _mv_optim_nm(fobj, p0; reltol=reltol, abstol=abstol, maxit=Int(oc(:maxit, 500)))
    end
    gr = pp -> _mv_optim_numgrad(fobj, pp)
    return optmethod == "BFGS" ?
        _optim_vmmin(fobj, gr, p0; reltol=reltol, abstol=abstol, maxit=Int(oc(:maxit, 100))) :
        _optim_cgmin(fobj, gr, p0; intol=reltol, abstol=abstol, maxit=Int(oc(:maxit, 100)), type=Int(oc(:type, 1)))
end

# R's .chkopt(): an optimizer whose package is not installed stops with this message. dfoptim (hjk, nmk, mads),
# lbfgsb3c, BB (BBoptim) and optimx (Rcgmin, Rvmmin) are not installed on the machine that made the oracles, and their
# code is not available here, so the same error is raised.
function _chk_optimizer_pkgs(optimizer::AbstractString)
    pkg = optimizer in ("hjk", "nmk", "mads") ? "dfoptim" : optimizer == "lbfgsb3c" ? "lbfgsb3c" :
          optimizer == "BBoptim" ? "BB" : optimizer in ("Rcgmin", "Rvmmin") ? "optimx" : nothing
    pkg === nothing || throw(ErrorException("Please install the '$pkg' package to use this optimizer."))
    return nothing
end

# ---------------------------------------------------------------- dispatcher
# true inside `_mv_with_strict_nlminb(f)`: singular / false convergence of nlminb is an error, as in R (no stand-in retry)
_mv_nlminb_strict() = get(task_local_storage(), :metafor_mv_nlminb_strict, false)::Bool
_mv_with_strict_nlminb(f) = task_local_storage(f, :metafor_mv_nlminb_strict, true)
# negll_full: objective on R's full parameter vector; negll: objective on the free subset `fidx`.
function _mv_optimize(optimizer, optmethod, negll_full, negll, par0, fidx, optcontrol; explicit::Bool=false, verbose::Bool=false)
    oc(k, d) = get(optcontrol, k, d)
    after_nlminb = 0
    if optimizer == "nlminb"
        # R: nlminb(start = par, .ll.rma.mv, control = optcontrol) over the full parameter vector (a fixed component
        # stays in it and is overwritten inside the objective), then .chkconv(): the PORT routine DRMNF
        r = MvROrder.with_nlminb_hook() do
            _nlminb_fit(negll_full, par0, optcontrol; verbose=verbose, check=false, help="rma.mv")
        end
        r.convergence == 0 &&
            return (par=r.par, converged=true, value=r.objective, optimizer=optimizer, optmethod=optmethod, mapped=false,
                    algorithm="nlminb (PORT DRMNF)", gradnorm=NaN)
        # Singular (7) or false (8) convergence: on a flat likelihood (a variance component at zero, for example)
        # the last bits of the objective decide whether PORT returns one of these codes or a convergence code, so R
        # stops with an error in some such fits and not in others (measured: PROVENANCE-rma-mv.md). The stand-in
        # optimizer below decides instead. Any other code (iteration or evaluation limit, a control value out of
        # range) is an error, as in R.
        r.iv1 in (7, 8) ||
            throw(ErrorException("Optimizer (nlminb) did not achieve convergence (convergence = $(r.convergence))."))
        # Refits made by confint(): R's stop is part of the algorithm there (confint.rma.mv() shortens the search interval
        # when the refit at an end point stops), so the stand-in must not replace it (`_mv_nlminb_strict`).
        _mv_nlminb_strict() &&
            throw(ErrorException("Optimizer (nlminb) did not achieve convergence (convergence = $(r.convergence))."))
        after_nlminb = r.iv1
        # Deliberate difference from R (COMPATIBILITY.md): R may stop here; this package retries and says so.
        @warn "nlminb reported $(r.iv1 == 7 ? "singular convergence" : "false convergence") (code $(r.iv1)). R may stop with an error in this situation ('Optimizer (nlminb) did not achieve convergence'); this package retried with another optimizer (fallback BFGS + Newton, from the starting values) and warns. The fits where R stops and the fits where this warning appears are close but not identical. This often happens when a variance component is at or near zero. Check the estimates, or try another optimizer or starting values."
    end
    # R: optim() stops for control 'trace' or 'maxit' set to NULL, and rma.mv() gives its own message
    optimizer == "optim" && _optim_null_ctrl(optcontrol) &&
        throw(ErrorException("Error during the optimization. Use verbose=TRUE and see\n       help(rma.mv) for more details on the optimization routines."))
    if optimizer == "optim" && optmethod in _OPTIM_TRANSLATED
        x, fx, fail = _optim_run(negll_full, par0, optmethod, optcontrol)
        return (par=x, converged=fail == 0, value=fx, optimizer=optimizer, optmethod=optmethod, mapped=false, algorithm="optim-$optmethod", gradnorm=NaN, convergence=fail)
    end
    if optimizer == "nloptr"
        algorithm = oc(:algorithm, "NLOPT_LN_BOBYQA")
        algorithm == "NLOPT_LN_BOBYQA" ||
            throw(NotImplementedInPort("nloptr algorithm '$algorithm' is not implemented (only NLOPT_LN_BOBYQA)."))
        # Match R's nloptr controls and keep fixed components in the full vector.
        r = try
            NloptBobyqa.nloptr_bobyqa(par0, negll_full;
                                     xtol_rel=oc(:xtol_rel, 1e-4), ftol_rel=oc(:ftol_rel, 1e-8),
                                     ftol_abs=oc(:ftol_abs, 0.0), xtol_abs=oc(:xtol_abs, zeros(length(par0))),
                                     maxeval=oc(:maxeval, 100), stopval=oc(:stopval, -Inf),
                                     maxtime=oc(:maxtime, 0.0))
        catch err
            err isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
            throw(ErrorException("Error during the optimization. Use verbose=TRUE and see\n       help(rma.mv) for more details on the optimization routines."))
        end
        1 <= r.status <= 4 ||
            throw(ErrorException("Optimizer (nloptr::nloptr) did not achieve convergence (status = $(r.status))."))
        return (par=r.solution, converged=true, value=r.objective, optimizer=optimizer, optmethod=optmethod,
                mapped=false, algorithm="nloptr NLOPT_LN_BOBYQA", gradnorm=NaN, convergence=r.status,
                iterations=r.iterations)
    end
    _chk_optimizer_pkgs(optimizer)
    optimizer in ("optim", "nlminb", "nlm", "uobyqa", "newuoa", "bobyqa", "subplex", "ucminf") ||
        throw(NotImplementedInPort("Optimizer '$optimizer' needs a package that is not available (as in R: dfoptim, lbfgsb3c, BB, optimx) or is not implemented."))
    optimizer == "optim" && optmethod in ("SANN", "Brent") && throw(NotImplementedInPort("optim method '$optmethod' is not implemented."))
    # every other optimizer is replaced by a BFGS + Newton stand-in: say so when the user asked for one by name, and
    # name the optimizer controls that the stand-in cannot use (iter.max / maxit set its iteration limit)
    explicit && after_nlminb == 0 &&
        @warn "Optimizer '$(optimizer == "optim" ? optmethod : optimizer)' is not available; a BFGS + Newton stand-in is used (see the provenance notes)."
    maxiter = Int(oc(:iter_max, oc(:maxit, oc(:maxiter, 500))))
    ign = sort([replace(String(k), "_" => ".") for k in keys(optcontrol) if !(k in (:iter_max, :maxit, :maxiter))])
    (isempty(ign) || after_nlminb != 0) || @warn "Optimizer control argument(s) ignored by the stand-in optimizer: $(join(ign, ", "))."
    z, fz, gn = _optimize_mv(negll, par0[fidx]; maxiter=maxiter)
    par = copy(par0); par[fidx] = z
    return (par=par, converged=isfinite(fz) && gn < 1e-5, value=fz, optimizer=optimizer, optmethod=optmethod, mapped=true,
            algorithm=after_nlminb == 0 ? "BFGS+Newton (stand-in)" : "BFGS+Newton (stand-in, after nlminb code $after_nlminb)",
            gradnorm=gn)
end
