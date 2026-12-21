# SPDX-License-Identifier: GPL-2.0-only
# Location-scale models (rma.uni with scale=): the parts of R's metafor 5.3-4 needed for link = "identity",
# optbeta = TRUE and randhet = TRUE.
#
# Translated from metafor R/misc.func.hidden.rma.ls.r (.ll.rma.ls, .mapfun.alpha) and from R's stats::constrOptim()
# (src/library/stats/R/constrOptim.R) and stats::dnorm (src/nmath/dnorm.c). Copyright (C) Wolfgang Viechtbauer and
# R Core Team, GPL-2 or later. Round JLFIX12.

# R's dnorm(x, mean, sd) (src/nmath/dnorm.c, give_log = FALSE)
function _r_dnorm(x::Float64, mu::Float64, sigma::Float64)
    (isnan(x) || isnan(mu) || isnan(sigma)) && return x + mu + sigma
    sigma < 0 && return NaN
    !isfinite(sigma) && return 0.0
    (!isfinite(x) && mu == x) && return NaN
    sigma == 0 && return x == mu ? Inf : 0.0
    z = (x - mu) / sigma
    !isfinite(z) && return 0.0
    z = abs(z)
    z >= 2 * sqrt(floatmax(Float64)) && return 0.0
    z < 5 && return 0.398942280401432677939946059934 * exp(-0.5 * z * z) / sigma
    # R: underflow boundary sqrt(-2 * M_LN2 * (DBL_MIN_EXP + 1 - DBL_MANT_DIG))
    z > sqrt(-2 * log(2) * (-1021 + 1 - 53)) && return 0.0
    x1 = ldexp(round(ldexp(z, 16)), -16)
    x2 = z - x1
    return 0.398942280401432677939946059934 / sigma * (exp(-0.5 * x1 * x1) * exp((-0.5 * x2 - x1) * x2))
end

_ls_mapf(u, lb, ub, exponential=exp) = (isinf(lb) || isinf(ub)) ? u : lb + (ub - lb) / (1 + exponential(-u))

function _ll_rma_ls_randhet_ro(yi, vi, X, Z, beta, alpha, omega2, tau2_min, tau2_max)
    tau2 = MvROrder.lexp.(vec(MvROrder.mm(Matrix{Float64}(Z), _lsr_col(alpha))))
    if any(isnan, tau2) || any(<(tau2_min), tau2) || any(>(tau2_max), tau2) || any(<(0), tau2)
        return Inf
    end
    beta_col = _lsr_col(beta)
    alpha_col = _lsr_col(alpha)
    sdo = sqrt(omega2)
    loglik = 0.0
    for i in eachindex(yi)
        mu = only(MvROrder.mm(Matrix{Float64}(X[i:i, :]), beta_col))
        za = only(MvROrder.mm(Matrix{Float64}(Z[i:i, :]), alpha_col))
        integrand(h) = _selr_dnorm(yi[i], mu, sqrt(vi[i] + _selr_rexp(za + h))) *
                       _selr_dnorm(h, 0.0, sdo)
        value = _qagi(integrand; fused=true)[1]
        isfinite(value) && value >= 0 || return Inf
        loglik += MvROrder.llog(value)
    end
    return -loglik
end

# R: .ll.rma.ls(): -1 x the (restricted) log-likelihood of a location-scale model, all branches (log / identity link,
# optbeta, randhet). `alpha_arg`, `beta_arg` hold NaN for an estimated coefficient; `omega2_arg` is NaN when omega^2 is
# estimated. With randhet the likelihood of study i is R's integrate() (QUADPACK dqagi) of
# dnorm(yi, Xi beta, sqrt(vi + exp(Zi alpha + h))) * dnorm(h, 0, sqrt(omega2)) over h.
function _ll_rma_ls_r(par, yi, vi, X, Z, reml::Bool, alpha_arg, beta_arg, omega2_arg::Float64, REMLf::Bool,
                      link::String, amin, amax, alpha_transf::Bool, omega2_transf::Bool, tau2_min, tau2_max,
                      optbeta::Bool, randhet::Bool; r_order::Bool=false)
    k = length(yi); p = size(X, 2)
    par = collect(Float64, par)
    omega2 = 0.0
    exponential = r_order ? MvROrder.lexp : exp
    if randhet
        omega2 = par[end]
        omega2_transf && (omega2 = exponential(omega2))
        isnan(omega2_arg) || (omega2 = omega2_arg)
        omega2 < eps(Float64) * 10 && (omega2 = 0.0)
        par = par[1:(end - 1)]
    end
    local beta
    if optbeta
        beta = [isnan(beta_arg[j]) ? par[j] : beta_arg[j] for j in 1:p]
        alpha = par[(p + 1):end]
    else
        alpha = par
    end
    alpha_transf && (alpha = [_ls_mapf(alpha[j], amin[j], amax[j], exponential) for j in eachindex(alpha)])
    alpha = [isnan(alpha_arg[j]) ? alpha[j] : alpha_arg[j] for j in eachindex(alpha)]
    if r_order
        isnan(omega2) && return Inf
        if randhet && omega2 > sqrt(eps(Float64))
            return _ll_rma_ls_randhet_ro(yi, vi, X, Z, beta, alpha, omega2, tau2_min, tau2_max)
        end
        return _ll_rma_ls_ro(alpha, yi, vi, X, Z, reml, REMLf, tau2_min, tau2_max; beta)
    end
    tau2 = link == "log" ? exp.(Z * alpha) : Z * alpha
    llval = -Inf
    llcomp = false
    local wi
    if any(isnan, tau2) || any(<(tau2_min), tau2) || any(>(tau2_max), tau2) || isnan(omega2)
        llval = -Inf
    elseif any(<(0), tau2)
        llval = -Inf
    else
        rh = randhet && !(omega2 <= sqrt(eps(Float64)))
        if rh
            lli = fill(NaN, k)
            sdo = sqrt(omega2)
            for i in 1:k
                m_i = dot(X[i, :], beta)
                za = dot(Z[i, :], alpha)
                bad = false
                fi = h -> begin
                    v = _r_dnorm(yi[i], m_i, sqrt(vi[i] + exp(za + h))) * _r_dnorm(h, 0.0, sdo)
                    isfinite(v) || (bad = true)
                    v
                end
                val = try
                    r = _qagi(fi)
                    bad ? nothing : r[1]
                catch
                    nothing
                end
                if val === nothing          # R: try-error of integrate() ("non-finite function value")
                    lli[i] = Inf
                    break
                end
                lli[i] = val
            end
            s = 0.0
            for v in lli
                isnan(v) || (s += log(v))   # R: sum(log(lli), na.rm=TRUE)
            end
            llval = s
        else
            wi = 1 ./ (vi .+ tau2)
            llcomp = true
            if !optbeta
                stXWX = try
                    _invcalc(X, wi)
                catch
                    nothing
                end
                if stXWX === nothing
                    llval = -Inf; llcomp = false
                else
                    beta = stXWX * (X' * (wi .* yi))
                end
            end
        end
    end
    if llcomp
        # sums in R's order (left to right), determinants via LU as R's determinant()
        Xb = X * beta
        RSS = 0.0
        for i in 1:k
            RSS += wi[i] * (yi[i] - Xb[i])^2
        end
        sl = 0.0
        for i in 1:k
            sl += log(vi[i] + tau2[i])
        end
        if !reml
            llval = -1 / 2 * k * log(2 * pi) - 1 / 2 * sl - 1 / 2 * RSS
        else
            XtWX = zeros(p, p); XtX = zeros(p, p)
            for a in 1:p, b in 1:p
                s1 = 0.0; s2 = 0.0
                for i in 1:k
                    s1 += X[i, a] * wi[i] * X[i, b]
                    s2 += X[i, a] * X[i, b]
                end
                XtWX[a, b] = s1; XtX[a, b] = s2
            end
            llval = -1 / 2 * (k - p) * log(2 * pi) + (REMLf ? 1 / 2 * _ls_logdet(XtX) : 0.0) +
                    -1 / 2 * sl - 1 / 2 * _ls_logdet(XtWX) - 1 / 2 * RSS
        end
    end
    return -llval
end

# R: determinant(A, logarithm=TRUE)$modulus (LU based; NaN when A holds a non-finite value)
function _ls_logdet(A)
    all(isfinite, A) || return NaN
    size(A, 1) == 1 && return log(abs(A[1, 1]))
    F = lu(Matrix(A); check=false)
    s = 0.0
    for i in 1:size(A, 1)
        s += log(abs(F.U[i, i]))
    end
    return s
end

"""
    _constr_optim_nm(f, theta, ui, ci; mu=1e-4, outer_iterations=100, outer_eps=1e-5, reltol, abstol, maxit)

R's `constrOptim(theta, f, grad=NULL, ui, ci)`: the adaptive logarithmic barrier around `optim(method="Nelder-Mead")`
(R's nmmin, `_mv_optim_nm`). Returns `(par, value, convergence, outer_iterations)`, where `value` is `f(par)` and
`convergence` is 7 when the outer iterations ran out and 11 when the objective increased (as R).
"""
function _constr_optim_nm(f, theta::Vector{Float64}, ui::Matrix{Float64}, ci::Vector{Float64}; mu=1e-4,
                          outer_iterations::Int=100, outer_eps=1e-5, reltol=sqrt(eps(Float64)), abstol=-Inf, maxit::Int=500)
    any(ui * theta .- ci .<= 0) && throw(ErrorException("initial value is not in the interior of the feasible region"))
    function Rbar(th, thold)
        uith = ui * th
        gi = uith .- ci
        any(<(0), gi) && return NaN
        giold = ui * thold .- ci
        bar = 0.0
        for j in eachindex(gi)
            bar += giold[j] * log(gi[j]) - uith[j]
        end
        isfinite(bar) || (bar = -Inf)
        return f(th) - mu * bar
    end
    obj = f(theta)
    r = Rbar(theta, theta)
    obj_old = obj
    apar = copy(theta); aval = r; aconv = 0
    i = 0
    for it in 1:outer_iterations
        i = it
        obj_old = obj
        r_old = r
        theta_old = copy(theta)
        apar, aval, aconv = _mv_optim_nm(th -> Rbar(th, theta_old), theta_old; reltol=reltol, abstol=abstol, maxit=maxit)
        r = aval
        (isfinite(r) && isfinite(r_old) && abs(r - r_old) < (0.001 + abs(r)) * outer_eps) && break
        theta = apar
        obj = f(theta)
        mu > 0 && obj > obj_old && break
    end
    conv = aconv
    i == outer_iterations && (conv = 7)
    mu > 0 && obj > obj_old && (conv = 11)
    return (par=apar, value=f(apar), convergence=conv, outer_iterations=i)
end

# R: rma.uni(), location-scale branch, for link = "identity" and/or optbeta = TRUE (randhet = TRUE implies optbeta):
# starting values, the optimizer (nlminb for the log link, constrOptim for the identity link), the Hessian (numDeriv)
# and omega^2. Returns (a_hat, va, H, extra): a_hat and va on the scale of `Zopt` (rescaled Z when `mZ` is given; the
# caller scales back), H the Hessian block of the scale coefficients, and `extra` with beta / vb (optbeta), omega^2
# and the optimum (for randhet the log-likelihood is minus the optimum).
function _rma_ls_fit_general(yi, vi, X, Zm_, Zopt, mZ, afix, amin, amax, unbounded, con, optcontrol, method, link,
                             optbeta, randhet, beta_user, omega2_user, p, q, k, xnames, znames, skiphes, _alpha_at, alpha_level)
    _alpha_at === nothing || throw(NotImplementedInPort("'_alpha_at' is not available with link='identity' or optbeta=TRUE."))
    reml = method == "REML"
    r_order = _lsr_on() && optbeta && link == "log" && k > p
    logarithm = r_order ? MvROrder.llog : log
    exponential = r_order ? MvROrder.lexp : exp
    # R: checks on the 'beta' argument (optbeta only) and the 'omega2' argument
    beta_arg = fill(NaN, p)
    if optbeta && beta_user !== nothing
        bv = Float64[ismissing(b) ? NaN : float(b) for b in (beta_user isa AbstractVector ? beta_user : [beta_user])]
        if !all(isnan, bv)
            length(bv) == 1 && (bv = fill(bv[1], p))
            length(bv) == p || throw(ArgumentError("Length of the 'beta' argument ($(length(bv))) does not match the actual number of parameters ($p)."))
            beta_arg = bv
        end
    end
    omega2_arg = NaN
    if omega2_user !== nothing
        ov = Float64[ismissing(o) ? NaN : float(o) for o in (omega2_user isa AbstractVector ? omega2_user : [omega2_user])]
        if !all(isnan, ov)
            length(ov) == 1 || throw(ArgumentError("Length of the 'omega2' argument must be 1."))
            omega2_arg = ov[1]
        end
    end
    zint = [_is_intercept(Zopt[:, j]) for j in 1:q]
    Z_int_only = q == 1 && zint[1]
    alpha_init = con[:alpha_init]
    if k == 1 && Z_int_only
        alpha_init = link == "log" ? -10000.0 : 0.00001
    end
    local fit0
    hefit() = with_logger(NullLogger()) do
        rma_uni(yi, vi; mods=X, intercept=false, method="HE", skipr2=true)
    end
    if r_order && (alpha_init === nothing || con[:beta_init] === nothing)
        r, se, _, beta0 = _lsr_he_rstandard(yi, vi, Matrix{Float64}(X))
    end
    if alpha_init === nothing && r_order
        a0 = _lsr_alpha_init(r, se, Matrix{Float64}(Zopt))
    elseif alpha_init === nothing
        fit0 = hefit()
        rs = invoke(rstandard, Tuple{Rma}, fit0)
        if link == "log"
            init = with_logger(NullLogger()) do
                rma_uni(log.(rs.resid .^ 2), 4 ./ rs.resid .^ 2 .* rs.se .^ 2; mods=Zopt, intercept=false, method="FE")
            end
            a0 = copy(init.beta)
        else
            init = with_logger(NullLogger()) do
                rma_uni(rs.resid .^ 2, rs.se .^ 2; mods=Zopt, intercept=false, method="FE")
            end
            a0 = copy(init.beta)
            any(<(0), Zopt * a0) && (a0 = [zint[j] ? fit0.tau2 + 0.01 : 0.0 for j in 1:q])
            any(<(0), Zopt * a0) && throw(ArgumentError("Unable to find suitable starting values for the scale parameters."))
        end
    else
        a0 = Float64.(collect(alpha_init isa Number ? [alpha_init] : alpha_init))
        if mZ !== nothing
            length(a0) == q || throw(DimensionMismatch("non-conformable arguments"))
            a0 = mZ \ a0
        end
        link == "identity" && any(<(0), Zopt * a0) &&
            throw(ArgumentError("Starting values for the scale parameters lead to one or more negative tau^2 values."))
        optbeta && !r_order && (fit0 = hefit())
    end
    length(a0) == q || throw(ArgumentError("Length of the 'alpha.init' argument ($(length(a0))) does not match the actual number of parameters ($q)."))
    any(isnan, a0) && throw(ArgumentError("No missing values allowed in 'alpha.init'."))
    beta_init = Float64[]
    if optbeta
        if con[:beta_init] === nothing
            beta_init = r_order ? beta0 : copy(fit0.beta)
        else
            bi = con[:beta_init]
            beta_init = Float64.(collect(bi isa Number ? [bi] : bi))
            length(beta_init) == p || throw(ArgumentError("Length of the 'beta.init' argument ($(length(beta_init))) does not match the actual number of parameters ($p)."))
            any(isnan, beta_init) && throw(ArgumentError("No missing values allowed in 'beta.init'."))
        end
    end
    omega2_init = logarithm(0.1)
    if con[:omega2_init] !== nothing
        oi = con[:omega2_init]
        oi isa Number || length(oi) == 1 || throw(ArgumentError("Argument 'omega2.init' should specify a single value."))
        oi = oi isa Number ? float(oi) : float(oi[1])
        isnan(oi) && throw(ArgumentError("No missing value allowed in 'omega2.init'."))
        oi <= 0 && throw(ArgumentError("Value of 'omega2.init' must be > 0."))
        omega2_init = logarithm(oi)
    end
    (link == "identity" && (any(!=(-Inf), amin) || any(!=(Inf), amax))) &&
        throw(ArgumentError("Cannot use constraints on scale coefficients when using an identity link."))
    a0 = min.(max.(a0, amin), amax)
    mapinv(a, lb, ub) = (isinf(lb) || isinf(ub)) ? a : logarithm((a - lb) / (ub - a))
    a0u = mapinv.(a0, amin, amax)
    obj(par) = _ll_rma_ls_r(par, yi, vi, X, Zopt, reml, afix, beta_arg, omega2_arg, con[:REMLf], link, amin, amax,
                            true, true, con[:tau2_min], con[:tau2_max], optbeta, randhet; r_order)
    par0 = vcat(beta_init, a0u, randhet ? [omega2_init] : Float64[])
    optimizer = String(con[:optimizer])
    local opar, oval
    if link == "log"
        optmethod = String(get(con, :optmethod, "BFGS"))
        if optimizer == "optim" && optmethod in _OPTIM_TRANSLATED && !_optim_null_ctrl(optcontrol)
            # R: optim(par = c(beta.init, alpha.init, omega2.init), .ll.rma.ls, method = optmethod, control = optcontrol)
            # with the default numerical gradient, then .chkconv()
            ux, fx, fail = _optim_run(obj, par0, optmethod, optcontrol)
            fail == 0 || throw(ErrorException("Optimizer (optim) did not achieve convergence (convergence = $fail)."))
            opar = collect(Float64, ux); oval = fx
        else
            optimizer == "nlminb" ||
                throw(NotImplementedInPort("Optimizer '$optimizer' is not available with optbeta=TRUE; use the default 'nlminb' or 'optim' with method Nelder-Mead, BFGS, CG or L-BFGS-B."))
            res = if r_order
                _lsr_with_nlminb(() -> _nlminb_fit(obj, par0, optcontrol; help="rma"))
            else
                _nlminb_fit(obj, par0, optcontrol; help="rma")
            end
            opar = collect(Float64, res.par); oval = res.objective
        end
    elseif optimizer == "solnp"
        # R: Rsolnp::solnp(pars = c(beta.init, alpha.init), fun = .ll.rma.ls, ineqfun = .rma.ls.ineqfun.pos (Z %*% alpha),
        # ineqLB = rep(0, k), ineqUB = rep(Inf, k), control = optcontrol with trace = FALSE unless given), then .chkconv()
        nm = Dict{String,Any}(replace(String(kk), "_" => ".") => v for (kk, v) in pairs(optcontrol))
        any(kk -> startswith(lowercase(kk), "trace"), keys(nm)) || (nm["trace"] = false)
        off = optbeta ? p : 0
        ineq = par -> Zopt * Float64[isnan(afix[j]) ? par[off + j] : afix[j] for j in 1:q]
        res = try
            SolnpPort.solnp(par0, obj; ineqfun=ineq, ineqLB=zeros(k), ineqUB=fill(Inf, k), control=nm)
        catch e
            e isa InterruptException && rethrow()
            throw(ErrorException("Error during the optimization. Use verbose=TRUE and see\n       help(rma) for more details on the optimization routines."))
        end
        res.convergence == 0 ||
            throw(ErrorException("Optimizer (Rsolnp::solnp) did not achieve convergence (convergence = $(res.convergence))."))
        opar = collect(Float64, res.pars); oval = res.values[end]
    else
        ui = hcat(zeros(k, optbeta ? p : 0), Zopt)
        nm = Dict{String,Any}(replace(String(kk), "_" => ".") => v for (kk, v) in pairs(optcontrol))
        res = try
            _constr_optim_nm(obj, par0, ui, zeros(k);
                             reltol=Float64(get(nm, "reltol", sqrt(eps(Float64)))), abstol=Float64(get(nm, "abstol", -Inf)),
                             maxit=Int(get(nm, "maxit", 500)))
        catch e
            e isa InterruptException && rethrow()
            throw(ErrorException("Error during the optimization. Use verbose=TRUE and see\n       help(rma) for more details on the optimization routines."))
        end
        res.convergence == 0 ||
            throw(ErrorException("Optimizer (constrOptim) did not achieve convergence (convergence = $(res.convergence))."))
        opar = collect(Float64, res.par); oval = res.value
    end
    pos_beta = optbeta ? (1:p) : (1:0)
    pos_alpha = optbeta ? ((p + 1):(p + q)) : (1:q)
    pos_omega2 = randhet ? [p + q + 1] : Int[]
    opar[pos_alpha] = _ls_mapf.(opar[pos_alpha], amin, amax, Ref(exponential))
    opar[pos_beta] = [isnan(beta_arg[j]) ? opar[pos_beta][j] : beta_arg[j] for j in 1:length(pos_beta)]
    opar[pos_alpha] = [isnan(afix[j]) ? opar[pos_alpha][j] : afix[j] for j in 1:q]
    beta = opar[pos_beta]
    alpha = opar[pos_alpha]
    if randhet
        lnomega2 = isnan(omega2_arg) ? opar[pos_omega2[1]] : logarithm(omega2_arg)
        omega2 = isnan(omega2_arg) ? exponential(lnomega2) : omega2_arg
    else
        lnomega2 = NaN; omega2 = NaN
    end
    # Hessian (R: numDeriv::hessian of .ll.rma.ls at the estimates; fixed values and a tiny omega^2 held fixed)
    beta_hes = con[:hes_beta_fix] == true ? beta : beta_arg[1:length(pos_beta)]
    alpha_hes = con[:hes_alpha_fix] == true ? alpha : afix
    omega2_hes = (con[:hes_omega2_fix] == true || (randhet && omega2 < con[:omega2tol])) ? omega2 : omega2_arg
    npar = length(pos_beta) + q + (randhet ? 1 : 0)
    vcovmat = fill(NaN, npar, npar)
    hest = vcat(isnan.(beta_hes), isnan.(alpha_hes), randhet ? [isnan(omega2_hes)] : Bool[])
    htransf = con[:htransf] == true
    hesspars = vcat(beta, alpha, randhet ? [htransf ? lnomega2 : omega2] : Float64[])
    H = fill(NaN, q, q)
    if any(hest) && !skiphes
        String(con[:hesspack]) == "numDeriv" ||
            throw(NotImplementedInPort("hesspack='$(con[:hesspack])' is not available with link='identity' or optbeta=TRUE."))
        hc = con[:hessianCtrl]
        hfun(par) = _ll_rma_ls_r(par, yi, vi, X, Zopt, reml, alpha_hes, beta_hes, randhet ? omega2_hes : NaN,
                                 con[:REMLf], link, amin, amax, false, htransf, con[:tau2_min], con[:tau2_max], optbeta, randhet; r_order)
        idx = findall(hest)
        expand(u) = (x = copy(hesspars); x[idx] = u; x)
        # R: method.args = con$hessianCtrl (r = 8 unless given), numderiv.jl
        Hs = numderiv_hessian(u -> hfun(expand(u)), hesspars[idx]; method_args=numderiv_ctrl(hc, 8))
        Hfull = fill(NaN, npar, npar)
        Hfull[idx, idx] = Hs
        H = Hfull[pos_alpha, pos_alpha]
        iH = r_order ? _lsr_chol2inv(Hs) : _chol2inv(Hs)
        if iH === nothing || any(!isfinite, iH)
            @warn "Error when trying to invert the Hessian."
        else
            vcovmat[idx, idx] = Matrix(iH)
        end
    end
    vb = vcovmat[pos_beta, pos_beta]
    va = vcovmat[pos_alpha, pos_alpha]
    se_omega2 = NaN; ci_lb_omega2 = NaN; ci_ub_omega2 = NaN
    if randhet
        vo = vcovmat[pos_omega2[1], pos_omega2[1]]
        vo = isnan(vo) ? NaN : max(0.0, vo)
        crit = _qnorm_upper(alpha_level / 2)
        if htransf
            se_omega2 = sqrt(vo) * omega2
            ci_lb_omega2 = exponential(lnomega2 - crit * sqrt(vo))
            ci_ub_omega2 = exponential(lnomega2 + crit * sqrt(vo))
        else
            se_omega2 = sqrt(vo)
            ci_lb_omega2 = omega2 - crit * se_omega2
            ci_ub_omega2 = omega2 + crit * se_omega2
        end
        ci_lb_omega2 = isnan(ci_lb_omega2) ? NaN : max(0.0, ci_lb_omega2)
    end
    extra = (beta=beta, vb=vb, beta_arg=beta_arg, omega2_arg=omega2_arg, omega2=omega2, se_omega2=se_omega2,
             ci_lb_omega2=ci_lb_omega2, ci_ub_omega2=ci_ub_omega2, value=oval, vcovmat=vcovmat)
    return alpha, va, H, extra
end
