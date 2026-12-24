# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of profile.rma.uni.selmodel from the R package 'metafor' 5.3-4 (profile.rma.uni.selmodel.r,
# .profile.rma.uni.selmodel in misc.func.hidden.profile.r; pinned commit 0031b3e). Original R code Copyright
# (C) Wolfgang Viechtbauer.

"""
    ProfileLikelihoodSel

`profile_selmodel(f::RmaUniSelmodel; tau2=nothing, delta=nothing, xlim, ylim, steps=20, lltol=1e-3, exp=false)`:
profile log-likelihood over tau2 or one delta. As in R, every grid point refits the selection model starting
from the fitted selection model (R calls selmodel() on the rma.uni.selmodel object). Returns a `Dict` keyed
by R's names; with neither tau2 nor delta, all components (`Dict("comps", "parts")` when more than one).
"""
module ProfileLikelihoodSel

using Logging, Distributions
using ..Metafor
using ..Metafor: RmaUni, RmaUniSelmodel, selmodel, _rnum

export profile_selmodel, ProfileError

struct ProfileError <: Exception
    msg::String
end
Base.showerror(io::IO, e::ProfileError) = print(io, e.msg)

function seq_len_out(a, b, n)
    n = Int(n)
    if n > 2
        a == b && return fill(float(a), n)
        n1 = n - 1
        return vcat(float(a), [a + i * ((b - a) / n1) for i in 1:(n1 - 1)], float(b))
    end
    return Float64[a, b][1:n]
end
function steps_arg(steps)
    st = steps isa Number ? [float(steps)] : Float64.(collect(steps))
    any(isnan, st) && throw(ProfileError("No missing values allowed in 'steps' argument."))
    length(st) >= 2 && return st, true
    st[1] < 2 && throw(ProfileError("Argument 'steps' must be >= 2."))
    st, false
end
function ylim_arg(lls, maxll, xlim, vc, ylim, ex)
    if ylim === nothing
        fin = filter(isfinite, lls)
        yl = isempty(fin) ? [maxll, maxll] : (v = (xlim[1] <= vc && xlim[2] >= vc) ? vcat(maxll, fin) : fin; [minimum(v), maximum(v)])
        ex || (yl = yl .+ [-0.1, 0.1])
        return yl
    end
    yl = Float64.(collect(ylim))
    length(yl) == 2 || throw(ProfileError("Argument 'ylim' should be a vector of length 2."))
    sort(yl)
end

const FE = ("FE", "EE", "CE")

"The rma.uni object R refits on: the model behind f with the selection-model beta, tau2, logLik."
function selobj(f::RmaUniSelmodel)
    x = f.uni
    vals = map(fieldnames(RmaUni)) do fn
        fn === :beta ? copy(f.beta) : fn === :tau2 ? f.tau2 : fn === :tau2_fix ? f.tau2_fix :
        fn === :fit_stats ? f.fit_stats : fn === :rx ? nothing : getfield(x, fn)
    end
    RmaUni(vals...)
end

function _one(val, f, obj, comp, pos)
    tau2_arg = (f.method in FE || f.tau2_fix) ? f.tau2 : NaN
    darg = [f.delta_fix[j] ? f.delta[j] : NaN for j in eachindex(f.delta)]
    comp == "tau2" ? (tau2_arg = val) : (darg[pos] = val)
    p = length(f.beta)
    try
        r = with_logger(NullLogger()) do
            selmodel(obj; type=f.type, alternative=f.alternative, prec=f.prec, scaleprec=f.scaleprec, tau2=tau2_arg,
                     delta=darg, steps=(f.stepsspec ? f.steps : nothing), decreasing=f.decreasing, control=f.control,
                     skiphes=false, skiphet=true, defmap=f.defmap, ni=f.ni)
        end
        (ll=r.ll, beta=copy(r.beta), ci_lb=copy(r.ci_lb), ci_ub=copy(r.ci_ub))
    catch
        (ll=NaN, beta=fill(NaN, p), ci_lb=fill(NaN, p), ci_ub=fill(NaN, p))
    end
end

"""
    profile_selmodel(f::RmaUniSelmodel; tau2=nothing, delta=nothing, xlim=nothing, ylim=nothing,
                     steps=20, lltol=1e-3, exp=false, progbar=false, plot=false)

Profile the log-likelihood of a selection model fitted with `selmodel`. One parameter (the heterogeneity
`tau2`, or one selection parameter `delta`) is fixed at a grid of values, and the log-likelihood is
maximised over the remaining parameters at each value. A good profile has a single peak at the estimate.

# Arguments
- `f::RmaUniSelmodel`: a fitted selection model. Not available if any `beta` was fixed, for decreasing
  selection functions, or for `type="stepcon"`; these raise a `ProfileError`.
- `tau2`: set to `true` (or 1) to profile `tau2` only.
- `delta`: position (an integer) of the selection parameter to profile. Give only one of `tau2` and `delta`.
  If neither is given, `tau2` (when estimated) and every estimated `delta` are profiled; with more than one,
  a `Dict` with the keys `"comps"` and `"parts"` is returned.
- `xlim`: two numbers, the lower and upper limit of the grid. If omitted, limits are set from the estimate,
  its standard error and the parameter's allowed range.
- `ylim`: y-axis limits stored with the result for plotting; set automatically if omitted.
- `steps`: number of grid points between the limits (default 20). A vector of length 2 or more is used
  as the grid itself, and `xlim` then defaults to its range.
- `lltol`: tolerance for comparing profiled log-likelihoods with the fitted model's (default 1e-3).
- `exp`: if `true`, return the likelihood rather than the log-likelihood (default `false`).
- `progbar`: accepted for compatibility with R; not used in this version (default `false`).
- `plot`: accepted for compatibility with R; not used here (default `false`).

# Value
A `Dict{String,Any}` holding the grid, the profiled log-likelihood (`"ll"`), the location coefficients
and their interval limits at each grid point, the estimate and the fitted log-likelihood. Several
components give `"comps"` and `"parts"`.

# Example
```julia
using Metafor
# made-up data
yi = [0.12, 0.45, -0.20, 0.31, 0.58, 0.05, 0.40, -0.10, 0.22, 0.35, 0.60, 0.15, 0.28, 0.50]
vi = [0.04, 0.06, 0.03, 0.08, 0.05, 0.07, 0.04, 0.09, 0.05, 0.06, 0.03, 0.08, 0.05, 0.04]
res = rma_uni(yi, vi)
sel = selmodel(res; type="halfnorm")
prof = profile_selmodel(sel; tau2=true, steps=15)
prof["ll"]
```

Adapted from the R help page for `profile.rma` (metafor 5.3-4, pinned commit 0031b3e).
"""
function profile_selmodel(f::RmaUniSelmodel; tau2=nothing, delta=nothing, xlim=nothing, ylim=nothing, steps=20,
                          lltol=1e-3, exp::Bool=false, progbar::Bool=false, plot::Bool=false, parallel="no", ncpus=1, cl=nothing)
    f.betaspec && throw(ProfileError("Cannot profile when one or more beta values were fixed."))
    (f.decreasing || f.type == "stepcon") && throw(ProfileError("Method not currently implemented for this type of model."))
    st, stepseq = steps_arg(steps)
    Metafor.InfluenceFamily._chk_par_mv(parallel, ncpus, cl)   # R: match.arg(parallel), the ncpus switches and "Argument 'ncpus' must be >= 1." (after the steps checks, as in R); the fits run serially
    (stepseq && xlim === nothing) && (xlim = [minimum(st), maximum(st)])
    fe = f.method in FE
    if tau2 === nothing && delta === nothing
        comps = (fe || f.tau2_fix ? 0 : 1) + count(!, f.delta_fix)
        comps == 0 && throw(ProfileError("No components in the model for which a profile likelihood can be constructed."))
        parts = Any[]
        (fe || f.tau2_fix) || push!(parts, profile_selmodel(f; tau2=1, xlim, ylim, steps, lltol, exp))
        for j in 1:f.deltas
            f.delta_fix[j] || push!(parts, profile_selmodel(f; delta=j, xlim, ylim, steps, lltol, exp))
        end
        comps == 1 && return parts[1]
        return Dict{String,Any}("comps" => comps, "parts" => parts)
    end
    (delta !== nothing && !(delta isa Bool)) && (delta = unique(round.(delta isa Number ? [float(delta)] : Float64.(delta))))
    (tau2 !== nothing && !(tau2 isa Bool)) && (tau2 = unique(round.(tau2 isa Number ? [float(tau2)] : Float64.(tau2))))
    (tau2 !== nothing && delta !== nothing) && throw(ProfileError("Must specify only one of the 'tau2' or 'delta' arguments."))
    (tau2 !== nothing && (fe || f.tau2_fix)) && throw(ProfileError("Model does not contain an (estimated) 'tau2' component."))
    (delta !== nothing && all(f.delta_fix)) && throw(ProfileError("Model does not contain any estimated 'delta' components."))
    (tau2 !== nothing && !(tau2 isa Bool) && length(tau2) > 1) && throw(ProfileError("Can only specify one 'tau2' component."))
    (delta !== nothing && !(delta isa Bool) && length(delta) > 1) && throw(ProfileError("Can only specify one 'delta' component."))
    tau2 === true && (tau2 = [1.0])
    delta isa Bool && throw(ProfileError("Must specify a number for the 'delta' component."))
    (tau2 !== nothing && (tau2[1] > 1 || tau2[1] <= 0)) && throw(ProfileError("No such 'tau2' component in the model."))
    (delta !== nothing && (delta[1] > f.deltas || delta[1] <= 0)) && throw(ProfileError("No such 'delta' component in the model."))
    (delta !== nothing && f.delta_fix[Int(delta[1])]) && throw(ProfileError("Specified 'delta' component was fixed."))
    z = Metafor._selr_qnorm(0.995, quantile(Normal(), 0.995))
    if tau2 !== nothing
        comp = "tau2"; pos = 0; vc = f.tau2
    else
        comp = "delta"; pos = Int(delta[1]); vc = f.delta[pos]
    end
    if xlim === nothing
        if comp == "tau2"
            se = f.se_tau2
            lb, ub = isnan(se) ? (max(0.0, vc / 4), min(max(0.1, vc * 4), f.tau2_max)) :
                                 (max(0.0, vc - z * se), min(max(0.1, vc + z * se), f.tau2_max))
        else
            se = f.se_delta[pos]; dmin = f.delta_min[pos]; dmax = f.delta_max[pos]
            lb, ub = isnan(se) ? (max(0.0, vc / 4, dmin), min(max(0.1, vc * 4), dmax)) :
                                 (max(0.0, vc - z * se, dmin), min(max(0.1, vc + z * se), dmax))
        end
        (isnan(lb) || isnan(ub)) && throw(ProfileError("Cannot set 'xlim' automatically. Please set this argument manually."))
        xl = [lb, ub]
    else
        xl = Float64.(collect(xlim))
        length(xl) == 2 || throw(ProfileError("Argument 'xlim' should be a vector of length 2."))
        xl = sort(xl)
        (comp == "tau2" && xl[1] < 0) && throw(ProfileError("Lower bound for profiling must be >= 0."))
        if comp == "delta"
            xl[1] < f.delta_min[pos] && throw(ProfileError("Lower bound for profiling must be >= $(_rnum(f.delta_min[pos]))."))
            xl[2] > f.delta_max[pos] && throw(ProfileError("Upper bound for profiling must be <= $(_rnum(f.delta_max[pos]))."))
        end
    end
    vcs = stepseq ? st : seq_len_out(xl[1], xl[2], st[1])
    length(vcs) <= 1 && throw(ProfileError("Cannot set 'xlim' automatically. Please set this argument manually."))
    obj = selobj(f)
    res = [_one(v, f, obj, comp, pos) for v in vcs]
    p = length(f.beta)
    lls = [r.ll for r in res]
    beta = reduce(vcat, [reshape(r.beta, 1, p) for r in res])
    cil = reduce(vcat, [reshape(r.ci_lb, 1, p) for r in res])
    ciu = reduce(vcat, [reshape(r.ci_ub, 1, p) for r in res])
    maxll = f.ll
    any(l -> !isnan(l) && l >= maxll + lltol, lls) &&
        @warn "At least one profiled log-likelihood value is larger than the log-likelihood of the fitted model."
    all(isnan, lls) && @warn "All model fits failed. Cannot draw profile likelihood plot."
    if exp
        lls = Base.exp.(lls); maxll = Base.exp(maxll)
    end
    # R: tau^2 without a position; delta with its position when the model has more than one (x$deltas)
    xlab, title = comp == "tau2" ? Metafor.ProfileLikelihood.proflabels("tau", "^2", nothing) :
                                   Metafor.ProfileLikelihood.proflabels("delta", "", f.deltas == 1 ? nothing : pos)
    Dict{String,Any}(comp => vcs, "ll" => lls, "beta" => beta, "ci.lb" => cil, "ci.ub" => ciu, "comps" => 1,
                     "ylim" => ylim_arg(lls, maxll, xl, vc, ylim, exp), "method" => f.method, "vc" => vc, "maxll" => maxll,
                     "xlab" => xlab, "title" => title, "exp" => exp)
end

end # module
