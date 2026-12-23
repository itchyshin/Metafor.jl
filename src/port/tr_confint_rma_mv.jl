# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of confint.rma.mv from the R package 'metafor' 5.3-4 (R/confint.rma.mv.r and .profile.rma.mv in
# R/misc.func.hidden.profile.r). Original R code Copyright (C) Wolfgang Viechtbauer; the original is
# GPL (>= 2); this file is distributed with the package under GPL-2.0-only.
#
# Profile-likelihood CIs for the variance/correlation components (sigma2, tau2, rho, gamma2, phi) of an rma.mv
# model (uniroot() on -2 (ll(component fixed at val) - ll(fit)) - qchisq(1 - level, 1)) and Wald CIs for beta.
# The Julia RmaMv keeps no 'random' / 'data', so (as in profile_rma_mv) the caller passes
# `refit(; sigma2, tau2, rho, gamma2, phi)` that refits the model with those arguments (NaN = estimate).
# Include inside Metafor after uni_methods.jl, optim_s2.jl and bias.jl (uses Confint, RmaList, _level,
# _zeroin2, _diag_uniroot, logLik). Export names (for the integrator): confint_rma_mv, ConfintMvError.

using Distributions: Chisq, Normal, TDist, quantile, cquantile
using Logging: with_logger, NullLogger

struct ConfintMvError <: Exception
    msg::String
end
Base.showerror(io::IO, e::ConfintMvError) = print(io, e.msg)

const _CMV_COMPS = ("sigma2", "tau2", "rho", "gamma2", "phi")
const _CMV_SPAT = ("SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH")
const _CMV_SPAT_PHY = (_CMV_SPAT..., "PHYPL", "PHYPD")

_cmv_fix(x::RmaMv, nm) = Bool.(collect(getfield(_vcfix(x), Symbol(nm))))
_cmv_cur(x::RmaMv, nm) = Float64.(collect(getfield(x, Symbol(nm))))

# R: .profile.rma.mv(val, obj, comp, ..., confint=TRUE, objective): LRT - objective (refit errors propagate)
function _cmv_profile(val, x::RmaMv, refit, comp, pos, objective, verbose)
    args = Dict{Symbol,Any}()
    for nm in _CMV_COMPS
        fx = _cmv_fix(x, nm)
        isempty(fx) && continue            # R: ifelse(NA, ., NA) -> NA, the argument is not used
        a = [fx[i] ? _cmv_cur(x, nm)[i] : NaN for i in eachindex(fx)]
        nm == comp && (a[pos] = val)
        args[Symbol(nm)] = a
    end
    res = try
        with_logger(NullLogger()) do
            _mv_with_strict_nlminb(() -> refit(; args...))    # a refit that R's nlminb gives up on stops here too
        end
    catch e
        verbose && println("val = $val  LRT - objective = NA")
        rethrow(e)
    end
    sav = -2 * (logLik(res) - logLik(x)) - objective
    verbose && println("val = $val  LRT - objective = $sav")
    return sav
end

# R: uniroot(..., check.conv=TRUE)$root (errors on non-convergence); extendInt via _diag_uniroot
function _cmv_uniroot(f, lower, upper, tol, maxiter, extint)
    if extint !== nothing
        return _diag_uniroot(f, lower, upper; extend=extint, tol=tol, maxiter=maxiter)
    end
    lower < upper || error("lower < upper  is not fulfilled")
    flo = Float64(f(lower)); fup = Float64(f(upper))
    isnan(flo) && error("f.lower = f(lower) is NA")
    isnan(fup) && error("f.upper = f(upper) is NA")
    sign(flo) * sign(fup) <= 0 || error("f() values at end points not of opposite sign")
    fcn(v) = (r = Float64(f(v)); isfinite(r) ? r : (r == -Inf ? -floatmax(Float64) : floatmax(Float64)))
    root, iter = _zeroin2(fcn, lower, upper, flo, fup, tol, maxiter)
    iter < 0 && error("_NOT_ converged in $maxiter iterations")
    return root
end

function _cmv_psort(a, b)
    lo = similar(a); hi = similar(b)
    for i in eachindex(a)
        if isnan(a[i]) || isnan(b[i])
            lo[i] = a[i]; hi[i] = b[i]
        else
            lo[i] = min(a[i], b[i]); hi[i] = max(a[i], b[i])
        end
    end
    return lo, hi
end

"""
    confint_rma_mv(x::RmaMv; refit, parm=nothing, level=nothing, fixed=false, sigma2=nothing, tau2=nothing,
                   rho=nothing, gamma2=nothing, phi=nothing, digits=nothing, transf=nothing, targs=nothing,
                   verbose=false, control=nothing, xlim=nothing, extint=false) -> Confint or RmaList

R's `confint.rma.mv()`. Profile-likelihood CI for one variance/correlation component (name its position, e.g.
`sigma2=1`), Wald CIs for the coefficients (`fixed=true`), or (neither) the CIs for every estimated component in
R's order, returned as a "list.confint.rma" `RmaList` (or the single result). `refit(; sigma2, tau2, rho, gamma2,
phi)` refits the model with those component values (NaN = estimate). `control` keys: tol, maxiter, verbose,
eptries, vc.min, vc.max (partial names allowed, as in R).
"""
function confint_rma_mv(x::RmaMv; refit, parm=nothing, level=nothing, fixed::Bool=false, sigma2=nothing,
                        tau2=nothing, rho=nothing, gamma2=nothing, phi=nothing, digits=nothing, transf=nothing,
                        targs=nothing, verbose::Bool=false, control=nothing, xlim=nothing, extint::Bool=false,
                        time::Bool=false)
    parm === nothing || @warn "Argument 'parm' (currently) ignored."
    lev = level === nothing ? x.level : level
    extint && lev == 100 && throw(ConfintMvError("Cannot set 'level' to 100."))
    alp = _level(lev)
    transf isa Function || (transf = nothing)
    con_user = Dict{String,Any}(control === nothing ? Dict{String,Any}() : Dict{String,Any}(string(k) => v for (k, v) in pairs(control)))
    if xlim !== nothing
        length(xlim) == 2 || throw(ConfintMvError("Argument 'xlim' should be a vector of length 2."))
        con_user["vc.min"] = Float64(xlim[1]); con_user["vc.max"] = Float64(xlim[2])
    end
    given = [(nm, v) for (nm, v) in zip(_CMV_COMPS, (sigma2, tau2, rho, gamma2, phi)) if v !== nothing]
    israndom = !isempty(given)
    on = Dict("sigma2" => x.withS, "tau2" => x.withG, "rho" => x.withG, "gamma2" => x.withH, "phi" => x.withH)

    if !fixed && !israndom
        comps = sum(on[nm] ? count(!, _cmv_fix(x, nm)) : 0 for nm in _CMV_COMPS)
        comps == 0 && throw(ConfintMvError("No components for which a CI can be obtained."))
        res = Any[]
        for nm in _CMV_COMPS
            on[nm] || continue
            for pos in findall(!, _cmv_fix(x, nm))
                verbose && println("\nObtaining CI for $nm = $pos ")
                kw = Dict{Symbol,Any}(Symbol(nm) => pos)
                push!(res, confint_rma_mv(x; refit=refit, level=level, fixed=false, digits=digits, transf=transf,
                                          targs=targs, verbose=verbose, control=control, xlim=xlim, extint=extint, kw...))
            end
        end
        length(res) == 1 && return res[1]
        return RmaList((; (Symbol(string(j)) => r for (j, r) in enumerate(res))..., digits=_digits9(digits, x)), "list.confint.rma")      # R: the digits of the fit are the default
    end

    res_random = nothing; rnames = String[]
    ci_null = false; lb_sign = ""; ub_sign = ""
    if israndom
        length(given) > 1 &&
            throw(ConfintMvError("Must specify only one of the arguments 'sigma2', 'tau2', 'rho', 'gamma2', or 'phi'."))
        comp, val = given[1]
        f_ = _cmv_fix(x, comp)
        (isempty(f_) || all(f_)) && throw(ConfintMvError("Model does not contain any (estimated) '$comp' components."))
        (val isa AbstractVector && length(val) > 1) && throw(ConfintMvError("Can only specify one '$comp' component."))
        v1 = val isa AbstractVector ? val[1] : val
        v1 isa Bool && throw(ConfintMvError("Must specify a number for the '$comp' component."))
        (v1 > length(f_) || v1 <= 0) && throw(ConfintMvError("No such '$comp' component in the model."))
        pos = trunc(Int, v1)               # R indexes with truncation
        f_[pos] && throw(ConfintMvError("Specified '$comp' component was fixed."))
        vc = _cmv_cur(x, comp)[pos]
        st = x.struct_; s1 = st[1]; s2 = length(st) >= 2 ? st[2] : st[1]

        con = Dict{String,Any}("tol" => eps(Float64)^0.25, "maxiter" => 1000, "verbose" => false, "eptries" => 10)
        if comp in ("sigma2", "tau2", "gamma2")
            con["vc.min"] = 0.0
            con["vc.max"] = max(vc <= eps(Float64)^0.5 ? 10.0 : max(10.0, vc * 100), con["vc.min"])
        end
        if comp in ("rho", "phi")
            s_ = comp == "rho" ? s1 : s2
            s_ in ("CS", "HCS") && (con["vc.min"] = -1.0)
            s_ in ("AR", "HAR", "CAR") && (con["vc.min"] = min(0.0, vc))
            s_ in ("UN", "UNR", "GEN") && (con["vc.min"] = -1.0)
            con["vc.max"] = 1.0
            if s_ in _CMV_SPAT
                con["vc.min"] = 0.0; con["vc.max"] = max(10.0, vc * 10)
            end
            if s_ in ("PHYPL", "PHYPD")
                con["vc.min"] = 0.0; con["vc.max"] = max(2.0, vc * 2)
            end
        end
        # R: pmatch(names(control), names(con))
        cnames = collect(keys(con))
        for (k_, v_) in con_user
            hit = k_ in cnames ? [k_] : [n for n in cnames if startswith(n, k_)]
            length(hit) == 1 && (con[hit[1]] = v_)
        end
        verbose && (con["verbose"] = verbose)
        verbose = con["verbose"]
        haskey(con, "vc.min") || throw(ConfintMvError("argument is of length zero"))
        vc_lb = NaN; vc_ub = NaN; lb_conv = false; ub_conv = false
        con["vc.min"] > vc && throw(ConfintMvError("Lower bound of interval to be searched must be <= estimated value of component."))
        con["vc.max"] < vc && throw(ConfintMvError("Upper bound of interval to be searched must be >= estimated value of component."))
        objective = RNmath.qchisq(1 - Float64(alp), 1.0)       # R: qchisq(1 - level, df = 1), its last bits included
        spat = (comp == "rho" && s1 in _CMV_SPAT_PHY) || (comp == "phi" && s2 in _CMV_SPAT_PHY)
        f(v) = _cmv_profile(v, x, refit, comp, pos, objective, verbose)
        tryf(v) = try
            f(v)
        catch
            NaN
        end

        vmin = Float64(con["vc.min"]); vmax = Float64(con["vc.max"]); ept = Int(con["eptries"])
        tol = Float64(con["tol"]); mit = Int(con["maxiter"])
        epdiff = abs(vmin - vc) / ept
        for _ in 1:ept
            r = tryf(vmin)
            if !isnan(r)
                if !extint && r < 0
                    vc_lb = vmin; lb_conv = true
                    comp in ("sigma2", "tau2", "gamma2") && vmin > 0 && (lb_sign = "<")
                    comp in ("rho", "phi") && vmin > -1 && (lb_sign = "<")
                    spat && vmin > 0 && (lb_sign = "<")
                else
                    try
                        vc_lb = _cmv_uniroot(f, vmin, vc, tol, mit, extint ? "downX" : nothing); lb_conv = true
                    catch
                    end
                end
                break
            end
            vmin += epdiff
        end
        verbose && println()
        epdiff = abs(vmax - vc) / ept
        for _ in 1:ept
            r = tryf(vmax)
            if !isnan(r)
                if !extint && r < 0
                    vc_ub = vmax; ub_conv = true
                    comp in ("sigma2", "tau2", "gamma2") && (ub_sign = ">")
                    comp in ("rho", "phi") && vmax < 1 && (ub_sign = ">")
                    spat && (ub_sign = ">")
                else
                    try
                        vc_ub = _cmv_uniroot(f, vc, vmax, tol, mit, extint ? "upX" : nothing); ub_conv = true
                    catch
                    end
                end
                break
            end
            vmax -= epdiff
        end
        lb_conv || @warn "Cannot obtain lower bound of profile likelihood CI due to convergence problems."
        ub_conv || @warn "Cannot obtain upper bound of profile likelihood CI due to convergence problems."
        v3 = [vc, vc_lb, vc_ub]
        ncomp = length(_cmv_cur(x, comp))
        if comp in ("sigma2", "tau2", "gamma2")
            res_random = vcat(v3', [z >= 0 ? sqrt(z) : NaN for z in v3]')
            base = comp == "sigma2" ? ("sigma^2", "sigma") : comp == "tau2" ? ("tau^2", "tau") : ("gamma^2", "gamma")
            rnames = ncomp == 1 ? collect(base) : ["$(b).$(pos)" for b in base]
        else
            res_random = reshape(v3, 1, 3)
            # R 5.3-4 labels multi-phi rows with rho.pos (NA when phi is profiled): kept as in R
            rnames = ncomp == 1 ? [comp] : comp == "rho" ? ["rho.$(pos)"] : ["phi.NA"]
        end
    end

    res_fixed = nothing
    if fixed
        if x.test in ("knha", "adhoc", "t")
            crit = [d > 0 ? cquantile(TDist(d), alp / 2) : NaN for d in x.ddf]
        else
            crit = cquantile(Normal(), alp / 2)
        end
        beta = copy(x.beta)
        lb = beta .- crit .* x.se; ub = beta .+ crit .* x.se
        if transf !== nothing
            tf = targs === nothing ? (v -> Float64[transf(z) for z in v]) : (v -> Float64[transf(z, targs) for z in v])
            beta = tf(beta); lb = tf(lb); ub = tf(ub)
        end
        lb, ub = _cmv_psort(lb, ub)
        res_fixed = hcat(beta, lb, ub)
    end
    return Confint(res_fixed, res_random, ci_null, lb_sign, ub_sign, NaN, copy(x.coefnames), _digits9(digits, x),
                   israndom ? rnames : String[])
end

# ---- R generics for rma.mv fits: confint(), profile(), rstudent() -------------------------------------------------
# R refits the model with update(obj, sigma2 = ..., ...). The Julia RmaMv keeps no call, so the default `refit`
# rebuilds the model from the stored design: the same yi, V, X and W, and grouping variables rebuilt from their
# stored integer codes (level order kept), as _tr_as_refit() does for cooks_distance() and anova(refit = TRUE).

"""
    _cmv_default_refit(x::RmaMv) -> refit(; sigma2, tau2, rho, gamma2, phi)

The refit closure that `confint(x)` and `profile(x)` use when the caller gives none.
"""
function _cmv_default_refit(x::RmaMv)
    wrapfit = _tr_as_refit(x)
    # R (.profile.rma.mv): the refit also passes x$R, x$Rscale, x$dist, x$vccon and x$control, read from the recorded call
    c = rcall(x)
    ex = _rd_fit_extras(x)
    if c !== nothing
        c[:vccon] === nothing || (ex = merge(ex, (vccon=c[:vccon],)))
        c[:control] === nothing || (ex = merge(ex, (control=c[:control],)))
    end
    return function (; sigma2=nothing, tau2=nothing, rho=nothing, gamma2=nothing, phi=nothing)
        rma_mv(x.yi, x.V; mods=x.X, intercept=false, random=wrapfit.random, struct_=x.struct_, data=wrapfit.data, W=x.W,
               method=x.method, test=x.test, dfs=x.dfs, level=x.level, sparse=x.sparse,
               sigma2=x.withS ? sigma2 : nothing, tau2=x.withG ? tau2 : nothing, rho=x.withG ? rho : nothing,
               gamma2=x.withH ? gamma2 : nothing, phi=x.withH ? phi : nothing, Rscale=x.Rscale, ex...)
    end
end

"""
    confint(x::RmaMv; sigma2, tau2, rho, gamma2, phi, fixed=false, level, digits, transf, targs, verbose, control,
            xlim, extint=false, refit=nothing)

R: `confint(x)` for an `rma.mv` fit (`confint.rma.mv`): profile-likelihood CIs for the variance and correlation
components, and Wald-type CIs for the coefficients with `fixed=true`. `refit` may supply the refitting function;
by default the model is refitted from the stored design.
"""
function confint(x::RmaMv; refit=nothing, random=nothing, type=nothing, kwargs...)
    # R: confint.rma.mv has no 'random' and no 'type'; they fall into '...' and are warned about (once here; R repeats the
    # warning for each component it then profiles). 'time', 'xlim', 'extint', 'code1' and 'code2' are R's hidden options.
    ex = String[]
    random === nothing || push!(ex, "random"); type === nothing || push!(ex, "type")
    append!(ex, [replace(string(k), "_" => ".") for k in keys(kwargs)
                 if !(k in (:time, :xlim, :extint, :code1, :code2, :parm, :level, :fixed, :sigma2, :tau2, :rho, :gamma2, :phi,
                            :digits, :transf, :targs, :verbose, :control))])
    _warn_extra(ex)
    fixed = get(kwargs, :fixed, false)
    named = any(k -> k in (:sigma2, :tau2, :rho, :gamma2, :phi), keys(kwargs))
    rf = refit === nothing ? ((fixed && !named) ? (; kw...) -> x : _cmv_default_refit(x)) : refit
    # only the arguments confint_rma_mv() knows are passed on; the rest was warned about above and is disregarded
    known = (:parm, :level, :fixed, :sigma2, :tau2, :rho, :gamma2, :phi, :digits, :transf, :targs, :verbose, :control,
             :xlim, :extint, :time)
    return confint_rma_mv(x; refit=rf, (k => v for (k, v) in kwargs if k in known)...)
end

"""
    profile(x::RmaMv; sigma2, tau2, rho, gamma2, phi, xlim, ylim, steps=20, lltol=1e-3, exp=false, refit=nothing)

R: `profile(x)` for an `rma.mv` fit (`profile.rma.mv`); `plot = true` draws as R does (see `profile`). By default the model is refitted from the
stored design; `refit` may supply the refitting function.
"""
function profile(x::RmaMv; refit=nothing, kwargs...)
    fitkw = _profile_fitkw(kwargs)
    _profile_done(profile_rma_mv(x; refit=refit === nothing ? _cmv_default_refit(x) : refit, fitkw...), get(kwargs, :plot, false), Dict{Symbol,Any}(k => v for (k, v) in kwargs if k in _PROFILE_PLOT_KW))
end

"""
    rstudent(x::RmaMv; cluster, reestimate=true, digits, na_action="na.omit")

R: `rstudent.rma.mv`: externally standardised residuals (refits with each study or cluster left out).
"""
rstudent(x::RmaMv; kwargs...) = (_chk_notrobust_mv(x); InfluenceFamily.rstudent(_tr_as_refit(x); kwargs...))

# ---- predict() for rma.mv fits with R's printable result ----------------------------------------------------------
# `_rd_predict_core` (rma_mv_diagnostics.jl) has the numerical core (pred, se, CI, PI, tau2.levels / gamma2.levels,
# newvi, hetvar). R's predict.rma also takes transf, targs, addx, vcov and digits, and returns a printable
# "list.rma"; `_predict_rma_mv_r` adds those, and is the method of predict() for RmaMv (defined at the end of this file).

function _pmv_design(x::RmaMv, newmods, intercept, kn)
    if newmods === nothing
        return x.int_only ? ones(kn, 1) : x.X_f
    end
    icpt = intercept === nothing ? x.intercept : intercept
    nm = newmods
    singlemod = (nm isa AbstractVector || nm isa Number || (nm isa AbstractMatrix && size(nm, 2) == 1)) &&
                ((!x.int_incl && x.p == 1) || (x.int_incl && x.p == 2))
    X = singlemod ? reshape(Float64.(vec(nm isa Number ? [nm] : nm)), :, 1) :
        nm isa AbstractVector ? reshape(Float64.(nm), 1, :) : Float64.(nm)
    if !(!singlemod && size(X, 2) == x.p) && x.int_incl
        X = hcat(fill(icpt ? 1.0 : 0.0, size(X, 1)), X)
    end
    return X
end

function _predict_rma_mv_r(x::RmaMv; newmods=nothing, intercept=nothing, tau2_levels=nothing, gamma2_levels=nothing,
                           level=nothing, adjust::Bool=false, transf=nothing, targs=nothing, vcov::Bool=false,
                           addx::Bool=false, digits=nothing, hetvar=nothing, pi_type=nothing, predtype=nothing,
                           newvi=nothing, na_action="na.omit", kwargs...)
    if hetvar !== nothing
        (hetvar isa Real || (hetvar isa AbstractArray && eltype(hetvar) <: Real)) ||
            throw(ArgumentError("Argument 'hetvar' must be a numeric vector."))
        if tau2_levels !== nothing || gamma2_levels !== nothing
            tau2_levels = nothing; gamma2_levels = nothing
            @warn "Arguments 'tau2.levels' and 'gamma2.levels' ignored when specifying the 'hetvar' argument."
        end
    end
    # R: predict.rma has no 'newscale' or 'addz' (and the other names it does not know), which are warned about; 'verbose' and 'prob' are its own
    _warn_extra([replace(string(k), "_" => ".") for k in keys(kwargs) if !(k in (:verbose, :prob))])
    pt = predtype === nothing ? (pi_type === nothing ? "default" : lowercase(String(pi_type))) : lowercase(String(predtype))
    core = _rd_predict_core(x; newmods=newmods, intercept=intercept, tau2_levels=tau2_levels, gamma2_levels=gamma2_levels,
                            level=level, adjust=adjust, pi_type=pt, newvi=newvi, hetvar=hetvar)
    pred = collect(core.pred); se = collect(core.se); ci_lb = collect(core.ci_lb); ci_ub = collect(core.ci_ub)
    pi_lb = collect(core.pi_lb); pi_ub = collect(core.pi_ub); pi_se = collect(core.pi_se)
    k_new = length(pred)
    X_new = core.X
    transf === false && (transf = nothing)
    tf_on = transf isa Function
    vcovpred = vcov ? (V = X_new * x.vb * X_new'; (V .+ V') ./ 2) : nothing
    if tf_on
        pred = _apptransf(transf, pred, targs); se = fill(NaN, k_new)
        ci_lb = _apptransf(transf, ci_lb, targs); ci_ub = _apptransf(transf, ci_ub, targs)
        pi_lb = _apptransf(transf, pi_lb, targs); pi_ub = _apptransf(transf, pi_ub, targs)
        ci_lb, ci_ub = _sortpairs(ci_lb, ci_ub); pi_lb, pi_ub = _sortpairs(pi_lb, pi_ub)
    end
    fromfit = newmods === nothing && !x.int_only
    slab = fromfit ? String.(_slabs(x)) : (k_new == 1 ? [""] : string.(1:k_new))
    # R: x$slab (whole numbers 1..k when no labels were given: slab.null) or seq_len(k.new); "" is text (read by getproperty(::PredictRma, :slab))
    slab_int = fromfit ? x.slab_null : k_new != 1
    na = _naact(na_action)
    # R: na.omit keeps the fitted rows when predicting from the fit, and otherwise (newmods) the rows whose predicted value is not NA
    keep = na != :omit ? trues(k_new) : fromfit ? Vector{Bool}(x.not_na) : Vector{Bool}(.!isnan.(pred))
    (na == :fail && fromfit && any(.!x.not_na)) && throw(ErrorException("Missing values in results."))
    sel(v) = v[keep]
    ex_ = Dict{Symbol,Any}(:digits => _digits9(digits, x), :pred_type => "location", :pi_se => pi_se)   # R: `out$pi.se <- pi.se` is not subset to the fitted rows (length k.new, NA for rows with a missing moderator)
    slab_int && (ex_[:slab_int] = true)
    # R: for a GEN or GDIAG structure the prediction and credibility interval bounds, pi.se and the level elements are removed
    gen_ = any(s -> s in ("GEN", "GDIAG"), x.struct_)
    if gen_
        delete!(ex_, :pi_se); ex_[:nopi] = true
    end
    intf_ = tf_on && _istargsfun(transf)      # R: the four bounds are removed for transf_*_int / transf_*_mode
    intf_ && (ex_[:nopi] = true)
    (_isFE(x.method) || gen_ || intf_) || (ex_[:cr_lb] = sel(pi_lb); ex_[:cr_ub] = sel(pi_ub))
    core.test != "z" && (ex_[:ddf] = collect(core.ddf))      # R: `out$ddf <- ddf`, not subset
    ex_[:pi_dist] = core.pi_dist
    core.pi_dist == "t" && (ex_[:pi_ddf] = collect(core.pi_ddf))   # R: `out$pi.ddf <- pi.ddf`, not subset
    (core.tau2_level === nothing || gen_) || (ex_[:tau2_level] = sel(core.tau2_level))
    (core.gamma2_level === nothing || gen_) || (ex_[:gamma2_level] = sel(core.gamma2_level))
    addx && (ex_[:X] = X_new[keep, :]; ex_[:Xnames] = x.coefnames)
    # R: under na.exclude the fitted values of rows left out of the fit are NA
    if na == :exclude && fromfit
        for v in (pred, se, ci_lb, ci_ub, pi_lb, pi_ub)
            v[.!x.not_na] .= NaN
        end
        haskey(ex_, :cr_lb) && (ex_[:cr_lb] = sel(pi_lb); ex_[:cr_ub] = sel(pi_ub))
    end
    out = PredictRma(sel(pred), sel(se), sel(ci_lb), sel(ci_ub), sel(pi_lb), sel(pi_ub), sel(slab), x.method, core.test, tf_on)
    _PRED_EXTRA[getfield(out, :pred)] = NamedTuple(ex_)
    (vcov && !tf_on) && return RmaList((pred=out, vcov=vcovpred[keep, keep]), "list")
    return out
end

# (predict(::Rma) in uni_methods.jl also covers RmaMv, so the test is for a method on RmaMv itself)
# (a string placed before a definition inside an `if` block is not a docstring; `@doc` attaches it)
if which(predict, Tuple{RmaMv}).sig != Tuple{typeof(predict),RmaMv}
    @doc """
        predict(x::RmaMv; newmods, intercept, tau2_levels, gamma2_levels, level, adjust=false, transf, targs, vcov=false,
                addx=false, digits, pi_type, predtype, newvi, hetvar)

    Predicted values with confidence and prediction intervals for an `rma_mv` fit (R: `predict.rma`). `tau2_levels`
    and `gamma2_levels` pick the `tau^2` / `gamma^2` component (a level label, or its index) for each predicted value
    when the model has several, and are used together for a model with two `~ inner | outer` terms; a single string
    is one level. `newvi` adds sampling variances to the prediction interval, `hetvar` replaces the heterogeneity
    variance in it. `pi_type` is `"default"`, `"simple"`, `"riley"`, `"t"` or `"tN"`. Returns a printable list.
    """ predict(x::RmaMv; kwargs...) = _predict_rma_mv_r(x; kwargs...)
end
