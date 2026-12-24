# SPDX-License-Identifier: GPL-2.0-only
#
# Group "robust" part b (submodule ProfileLikelihood): profile.rma.uni and profile.rma.mv, translated from metafor 5.3-4
# (pinned commit 0031b3e: profile.rma.uni.r, profile.rma.mv.r, misc.func.hidden.profile.r).
# Original R code Copyright (C) Wolfgang Viechtbauer; the original is GPL (>= 2); this file is distributed with the package under GPL-2.0-only.
# Results are Dict{String,Any} keyed by R's names. No plotting (plot.profile.rma belongs to the plot functions);
# parallel / ncpus are checked as R checks them (match.arg, the ncpus switches, ncpus >= 1); the fits run serially; progbar / cl are accepted and ignored. The Julia RmaMv keeps no 'random' / 'data', so
# profile_rma_mv needs `refit(; sigma2, tau2, rho, gamma2, phi)` that refits the model with those arguments.
# Include inside Metafor (`include("profile.jl")`) or after it in Main; both resolve `..Metafor`.

module ProfileLikelihood

using LinearAlgebra, Distributions
using Logging: with_logger, NullLogger
using ..Metafor
using ..Metafor: RmaUni, RmaMv, rma_uni, confint, logLik

export profile_rma_uni, profile_rma_mv, ProfileError

struct ProfileError <: Exception
    msg::String
end
Base.showerror(io::IO, e::ProfileError) = print(io, e.msg)

"""R's seq(a, b, length.out=n) (endpoints exact)."""
function seq_len_out(a, b, n)
    n = Int(n)
    if n > 2
        a == b && return fill(float(a), n)
        n1 = n - 1
        return vcat(float(a), [a + i * ((b - a) / n1) for i in 1:(n1 - 1)], float(b))
    end
    return Float64[a, b][1:n]
end

# R: the `xlab` and `title` that profile() stores in its result, written as the deparsed plotmath that plot_profile()
# puts into the recorded plot call. `pos === nothing` when the model has one component of that kind:
#   expression(paste(sigma^2, " Value"))   and   expression(paste("Profile Plot for ", sigma^2))
#   sigma[2]^2 ~ "Value"                   and   "Profile Plot for" ~ sigma[2]^2
function proflabels(sym::AbstractString, suffix::AbstractString, pos)
    pos === nothing && return ("expression(paste($sym$suffix, \" Value\"))", "expression(paste(\"Profile Plot for \", $sym$suffix))")
    ("$sym[$pos]$suffix ~ \"Value\"", "\"Profile Plot for\" ~ $sym[$pos]$suffix")
end

function _steps(steps)
    st = steps isa Number ? [float(steps)] : Float64[s === nothing || s === missing ? NaN : float(s) for s in steps]
    any(isnan, st) && throw(ProfileError("No missing values allowed in 'steps' argument."))
    length(st) >= 2 && return st, true
    st[1] < 2 && throw(ProfileError("Argument 'steps' must be >= 2."))
    return st, false
end

function _ylim(lls, maxll, xlim, vc, ylim, ex)
    if ylim === nothing
        fin = filter(isfinite, lls)
        if !isempty(fin)
            vals = (xlim[1] <= vc && xlim[2] >= vc) ? vcat(maxll, fin) : fin
            vals = filter(!isnan, vals)
            yl = [minimum(vals), maximum(vals)]
        else
            yl = [maxll, maxll]
        end
        ex || (yl = yl .+ [-0.1, 0.1])
        return yl
    end
    yl = ylim isa Number ? [float(ylim)] : Float64.(collect(ylim))
    length(yl) == 2 || throw(ProfileError("Argument 'ylim' should be a vector of length 2."))
    return sort(yl)
end

function _uni_one(val, x::RmaUni)
    p = length(x.beta)
    try
        # R: try(suppressWarnings(rma.uni(...))): the warnings of a refit are not given
        r = with_logger(NullLogger()) do
            rma_uni(x.yi, x.vi; weights=x.weights, mods=x.X, intercept=false, method=x.method, weighted=x.weighted,
                    test=x.test, level=x.level, tau2=val, skipr2=true)
        end
        na(v) = v === missing ? NaN : float(first(v))        # R: I^2 and H^2 are NA with a zero sampling variance
        return (ll=logLik(r), beta=copy(r.beta), ci_lb=copy(r.ci_lb), ci_ub=copy(r.ci_ub), I2=na(r.I2), H2=na(r.H2))
    catch e
        e isa InterruptException && rethrow()
        return (ll=NaN, beta=fill(NaN, p), ci_lb=fill(NaN, p), ci_ub=fill(NaN, p), I2=NaN, H2=NaN)
    end
end

"""
    profile_rma_uni(x::RmaUni; xlim=nothing, ylim=nothing, steps=20, lltol=1e-3, sqrt=false, exp=false) -> Dict

R's `profile.rma.uni(x, xlim, ylim, steps, lltol, plot=FALSE, sqrt=, exp=)`. Keys: "tau2" (or "tau"), "ll",
"beta" / "ci.lb" / "ci.ub" (grid x p matrices), "comps", "xlim", "ylim", "method", "vc", "maxll", "I2", "H2",
"warnings".
"""
function profile_rma_uni(x::RmaUni; xlim=nothing, ylim=nothing, steps=20, lltol=1e-3, progbar=true, parallel="no",
                         ncpus=1, cl=nothing, plot=false, sqrt::Bool=false, exp::Bool=false)
    wl = String[]
    x.method in ("FE", "EE", "CE") && throw(ProfileError("Cannot profile tau^2 parameter for equal/fixed-effects models."))
    st, stepseq = _steps(steps)
    Metafor.InfluenceFamily._chk_par_mv(parallel, ncpus, cl)   # R: match.arg(parallel), the ncpus switches and "Argument 'ncpus' must be >= 1." (after the steps checks, as in R); the fits run serially
    tau2 = float(first(x.tau2))
    if stepseq && xlim === nothing
        xlim = [minimum(st), maximum(st)]
    end
    if xlim === nothing
        vc_lb = NaN; vc_ub = NaN
        try
            ci = with_logger(NullLogger()) do; confint(x); end      # R: try(suppressWarnings(confint(x)))
            rnd = ci.random
            vc_lb = isnan(rnd[1, 2]) ? NaN : min(tau2, rnd[1, 2])
            vc_ub = isnan(rnd[1, 3]) ? NaN : max(0.1, tau2, rnd[1, 3])
        catch e
            e isa InterruptException && rethrow()
        end
        if isnan(vc_lb) || isnan(vc_ub)
            se = x.se_tau2 === missing ? NaN : float(x.se_tau2)
            vc_lb = max(0, tau2 - quantile(Normal(), 0.995) * se)
            vc_ub = max(0.1, tau2 + quantile(Normal(), 0.995) * se)
            isnan(se) && (vc_lb = NaN)
        end
        if isnan(vc_lb) || isnan(vc_ub)
            vc_lb = max(0, tau2 / 4); vc_ub = max(0.1, tau2 * 4)
        end
        xl = [vc_lb, vc_ub]
        sqrt && (xl = Base.sqrt.(xl))
    else
        xl = xlim isa Number ? [float(xlim)] : Float64.(collect(xlim))
        length(xl) == 2 || throw(ProfileError("Argument 'xlim' should be a vector of length 2."))
        xl = sort(xl)
    end
    vcs = stepseq ? copy(st) : seq_len_out(xl[1], xl[2], st[1])
    length(vcs) <= 1 && throw(ProfileError("Cannot set 'xlim' automatically. Please set this argument manually."))
    sqrt && (vcs = vcs .^ 2)
    res = [_uni_one(v, x) for v in vcs]
    if sqrt
        vcs = Base.sqrt.(vcs); vc = Base.sqrt(tau2)
    else
        vc = tau2
    end
    p = length(x.beta)
    lls = Float64[r.ll for r in res]
    beta = reduce(vcat, [reshape(r.beta, 1, p) for r in res])
    cil = reduce(vcat, [reshape(r.ci_lb, 1, p) for r in res])
    ciu = reduce(vcat, [reshape(r.ci_ub, 1, p) for r in res])
    maxll = logLik(x)
    if x.method in ("ML", "REML") && any(l -> !isnan(l) && l >= maxll + lltol, lls)
        push!(wl, "At least one profiled log-likelihood value is larger than the log-likelihood of the fitted model.")
    end
    all(isnan, lls) && push!(wl, "All model fits failed. Cannot draw profile likelihood plot.")
    if exp
        lls = Base.exp.(lls); maxll = Base.exp(maxll)
    end
    yl = _ylim(lls, maxll, xl, vc, ylim, exp)
    xlab, title = proflabels("tau", sqrt ? "" : "^2", nothing)
    return Dict{String,Any}((sqrt ? "tau" : "tau2") => vcs, "ll" => lls, "beta" => beta, "ci.lb" => cil, "ci.ub" => ciu,
        "comps" => 1, "xlim" => xl, "ylim" => yl, "method" => x.method, "vc" => vc, "maxll" => maxll,
        "xlab" => xlab, "title" => title, "exp" => exp, "sqrt" => sqrt,
        "I2" => Float64[r.I2 for r in res], "H2" => Float64[r.H2 for r in res], "warnings" => wl)
end

const SP = ("CAR", "SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH", "PHYPL", "PHYPD")
const SP2 = ("SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH", "PHYBM", "PHYPL", "PHYPD")
const COMPS = ("sigma2", "tau2", "rho", "gamma2", "phi")

_fix(x, nm) = Bool.(collect(getfield(Metafor._vcfix(x), Symbol(nm))))
_cur(x, nm) = Float64.(collect(getfield(x, Symbol(nm))))

"""
    profile_rma_mv(x::RmaMv; refit, sigma2=nothing, tau2=nothing, rho=nothing, gamma2=nothing, phi=nothing,
                   xlim=nothing, ylim=nothing, steps=20, lltol=1e-3, exp=false) -> Dict

R's `profile.rma.mv(...)` with plot=FALSE. `refit(; sigma2, tau2, rho, gamma2, phi)` must refit the model with
those variance-component arguments (NaN = estimate). With no component named, all estimated components are
profiled: Dict("parts" => [...], "comps" => n) (or the single part when n == 1).
"""
function profile_rma_mv(x::RmaMv; refit, sigma2=nothing, tau2=nothing, rho=nothing, gamma2=nothing, phi=nothing,
                        xlim=nothing, ylim=nothing, steps=20, lltol=1e-3, progbar=true, parallel="no", ncpus=1,
                        cl=nothing, plot=false, exp::Bool=false)
    st, stepseq = _steps(steps)
    Metafor.InfluenceFamily._chk_par_mv(parallel, ncpus, cl)   # R: match.arg(parallel), the ncpus switches and "Argument 'ncpus' must be >= 1." (after the steps checks, as in R); the fits run serially
    given = [(nm, v) for (nm, v) in zip(COMPS, (sigma2, tau2, rho, gamma2, phi)) if v !== nothing]
    on = Dict("sigma2" => x.withS, "tau2" => x.withG, "rho" => x.withG, "gamma2" => x.withH, "phi" => x.withH)
    if isempty(given)
        comps = sum(on[nm] ? count(!, _fix(x, nm)) : 0 for nm in COMPS)
        comps == 0 && throw(ProfileError("No components in the model for which a profile likelihood can be constructed."))
        parts = Any[]
        for nm in COMPS
            on[nm] || continue
            for pos in findall(!, _fix(x, nm))
                kw = Dict{Symbol,Any}(Symbol(nm) => pos)
                push!(parts, profile_rma_mv(x; refit=refit, xlim=xlim, ylim=ylim, steps=steps, lltol=lltol, exp=exp, kw...))
            end
        end
        if comps == 1
            parts[1]["comps"] = 1
            return parts[1]
        end
        return Dict{String,Any}("parts" => parts, "comps" => comps)
    end
    length(given) > 1 && throw(ProfileError("Must specify only one of the arguments 'sigma2', 'tau2', 'rho', 'gamma2', or 'phi'."))
    comp, posv = given[1]
    f = _fix(x, comp)
    (isempty(f) || all(f)) && throw(ProfileError("Model does not contain any (estimated) '$comp' components."))
    posv isa Bool && throw(ProfileError("Must specify a number for the '$comp' component."))
    pv = unique(round.(posv isa Number ? [posv] : collect(posv)))
    length(pv) > 1 && throw(ProfileError("Can only specify one '$comp' component."))
    pos = Int(pv[1])
    (pos > length(f) || pos <= 0) && throw(ProfileError("No such '$comp' component in the model."))
    f[pos] && throw(ProfileError("Specified '$comp' component was fixed."))
    vc = _cur(x, comp)[pos]
    struct_ = x.struct_
    s1 = struct_[1]; s2 = length(struct_) >= 2 ? struct_[2] : struct_[1]
    if stepseq && xlim === nothing
        xlim = [minimum(st), maximum(st)]
    end
    if xlim === nothing
        if comp == "sigma2"
            lb, ub = max(0, vc / 4), max(0.1, vc * 4)
        elseif comp in ("tau2", "gamma2")
            s_ = comp == "tau2" ? s1 : s2
            lb, ub = s_ in SP2 ? (max(0, vc / 2), max(0.1, vc * 2)) : (max(0, vc / 4), max(0.1, vc * 4))
        else
            s_ = comp == "rho" ? s1 : s2
            if s_ == "CAR"
                lb, ub = max(0, vc - 0.5), min(0.99999, vc + 0.5)
            elseif s_ in SP
                lb, ub = vc / 2, vc * 2
            else
                lb, ub = max(-0.99999, vc - 0.5), min(0.99999, vc + 0.5)
            end
        end
        (isnan(lb) || isnan(ub)) && throw(ProfileError("Cannot set 'xlim' automatically. Please set this argument manually."))
        xl = [lb, ub]
    else
        xl = xlim isa Number ? [float(xlim)] : Float64.(collect(xlim))
        length(xl) == 2 || throw(ProfileError("Argument 'xlim' should be a vector of length 2."))
        xl = sort(xl)
        comp in ("sigma2", "tau2", "gamma2") && xl[1] < 0 && throw(ProfileError("Lower bound for profiling must be >= 0."))
        if comp in ("rho", "phi")
            s_ = comp == "rho" ? s1 : s2
            s_ in SP && xl[1] < 0 && throw(ProfileError("Lower bound for profiling must be >= 0."))
            xl[1] < -1 && throw(ProfileError("Lower bound for profiling must be >= -1."))
            !(s_ in SP) && xl[2] > 1 && throw(ProfileError("Upper bound for profiling must be <= 1."))
        end
    end
    vcs = stepseq ? copy(st) : seq_len_out(xl[1], xl[2], st[1])
    length(vcs) <= 1 && throw(ProfileError("Cannot set 'xlim' automatically. Please set this argument manually."))
    p = length(x.beta)
    res = map(vcs) do val
        kw = Dict{Symbol,Any}()
        for nm in COMPS
            fx = _fix(x, nm)
            isempty(fx) && continue
            a = [fx[i] ? _cur(x, nm)[i] : NaN for i in eachindex(fx)]
            nm == comp && (a[pos] = val)
            kw[Symbol(nm)] = a
        end
        try
            # R: try(suppressWarnings(rma.mv(...))); a refit that nlminb gives up on is NA (no stand-in retry)
            r = with_logger(NullLogger()) do; Metafor._mv_with_strict_nlminb(() -> refit(; kw...)); end
            (ll=logLik(r), beta=copy(r.beta), ci_lb=copy(r.ci_lb), ci_ub=copy(r.ci_ub))
        catch e
            e isa InterruptException && rethrow()
            (ll=NaN, beta=fill(NaN, p), ci_lb=fill(NaN, p), ci_ub=fill(NaN, p))
        end
    end
    lls = Float64[r.ll for r in res]
    beta = reduce(vcat, [reshape(r.beta, 1, p) for r in res])
    cil = reduce(vcat, [reshape(r.ci_lb, 1, p) for r in res])
    ciu = reduce(vcat, [reshape(r.ci_ub, 1, p) for r in res])
    maxll = logLik(x)
    wl = String[]
    any(l -> !isnan(l) && l >= maxll + lltol, lls) &&
        push!(wl, "At least one profiled log-likelihood value is larger than the log-likelihood of the fitted model.")
    all(isnan, lls) && push!(wl, "All model fits failed. Cannot draw profile likelihood plot.")
    if exp
        lls = Base.exp.(lls); maxll = Base.exp(maxll)
    end
    yl = _ylim(lls, maxll, xl, vc, ylim, exp)
    # R: the position is part of the label when the model has more than one component of that kind (x$sigma2s etc.)
    ncomp = getfield(x, Symbol(comp, "s"))
    xlab, title = proflabels(replace(comp, "2" => ""), endswith(comp, "2") ? "^2" : "", ncomp == 1 ? nothing : pos)
    return Dict{String,Any}(comp => vcs, "ll" => lls, "beta" => beta, "ci.lb" => cil, "ci.ub" => ciu, "comps" => 1,
        "ylim" => yl, "method" => x.method, "vc" => vc, "maxll" => maxll, "xlab" => xlab, "title" => title, "exp" => exp,
        "warnings" => wl)
end

end # module ProfileLikelihood

# ---- the R generic profile() for rma.uni, rma.ls and selection models (rma.mv: tr_confint_rma_mv.jl) -----------
"""
    profile(x; ...)

R's `profile()` generic: routes to `profile_rma_uni`, `profile_rma_ls`, `profile_rma_mv` or `profile_selmodel` by
the class of the fit. With `plot = true` (default `false`, unlike R) the profile is also drawn as R's
`profile(..., plot = TRUE)` draws it: the keywords `pch`, `xlab`, `ylab`, `main`, `refline`, `cline` go to the plot,
the graphics calls are recorded in `rec` (a `Recorder`), and `draw = true` (with `file`) renders them.
"""
function profile end
# the result is a ProfileRma (R class "profile.rma"; show_r.jl), which displays as R's print.profile.rma()
# The keywords are passed on in a variable made from the method's own splat (`fitkw`), so the reference page lists the keywords of
# the profile_* function each method calls (docs-port/livesig.jl follows such a variable); the plot keywords are picked from the splat by
# name (`k in _PROFILE_PLOT_KW`, in the method itself, so the page shows them as keywords of profile).
function profile(x::RmaUni; kwargs...)
    fitkw = _profile_fitkw(kwargs)
    _profile_done(ProfileLikelihood.profile_rma_uni(x; fitkw...), get(kwargs, :plot, false), Dict{Symbol,Any}(k => v for (k, v) in kwargs if k in _PROFILE_PLOT_KW))
end
function profile(x::RmaLs; kwargs...)
    fitkw = _profile_fitkw(kwargs)
    _profile_done(profile_rma_ls(x; fitkw...), get(kwargs, :plot, false), Dict{Symbol,Any}(k => v for (k, v) in kwargs if k in _PROFILE_PLOT_KW))
end
function profile(x::RmaUniSelmodel; kwargs...)
    fitkw = _profile_fitkw(kwargs)
    _profile_done(profile_selmodel(x; fitkw...), get(kwargs, :plot, false), Dict{Symbol,Any}(k => v for (k, v) in kwargs if k in _PROFILE_PLOT_KW))
end

# R: `profile(x, ..., plot = TRUE, ...)` draws the profile; the `...` that R passes on to plot.profile.rma() are these
# keywords (with `rec` / `draw` / `file` of the port's plot functions). They are not passed to the profile computation.
const _PROFILE_PLOT_KW = (:pch, :xlab, :ylab, :main, :refline, :cline, :rec, :draw, :file)
# the keywords of the profile computation: all but `plot` and the plot keywords
_profile_fitkw(kwargs) = Dict{Symbol,Any}(k => v for (k, v) in kwargs if !(k in _PROFILE_PLOT_KW) && k != :plot)
# the result as a ProfileRma, drawn when `plot = true`
function _profile_done(res, doplot, plotkw)
    # R: warning() in every profile() method, once for each component
    for q in get(res, "parts", (res,)), w in get(q, "warnings", ())
        @warn w
    end
    p = _as_profile(res)
    doplot === true && _profile_plot!(p, plotkw)
    p
end
# The drawing of profile(plot = TRUE), as R makes it. One component: plot(sav, ...), i.e. plot_profile(p). Several
# components: R (profile.rma.mv, profile.rma.ls, profile.rma.uni.selmodel) sets par(mfrow = n2mfrow(comps)) and calls
# itself once per component with plot = TRUE, so every panel is drawn from that component's own object, which carries
# the method: a REML fit gets "Restricted Log-Likelihood" on each panel. (plot(profile(x)) on the whole object, i.e.
# plot_profile(p), has no method and draws "Log-Likelihood"; that is R's behaviour too and is left unchanged.)
# The graphics calls go to `rec` (a Recorder, created when not given); `draw = true` renders them (one figure, mfrow).
function _profile_plot!(p, pk)
    r = get(pk, :rec, nothing); r === nothing && (r = Recorder())
    draw = get(pk, :draw, false) === true; file = get(pk, :file, nothing)
    kw = Dict{Symbol,Any}(k => v for (k, v) in pk if !(k in (:rec, :draw, :file)))
    comps = Int(_plot_pf_get(p, "comps", 1))
    if comps > 1
        for q in _plot_pf_get(p, "parts")
            plot_profile(q; rec=r, kw...)
        end
        draw && render_trace(r.calls; file=file, mfrow=_plot_n2mfrow(comps))
    else
        plot_profile(p; rec=r, draw=draw, file=file, kw...)
    end
    r
end
