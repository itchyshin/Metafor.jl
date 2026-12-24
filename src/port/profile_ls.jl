# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of profile.rma.ls from the R package 'metafor' 5.3-4 (profile.rma.ls.r, .profile.rma.ls in
# misc.func.hidden.profile.r; pinned commit 0031b3e). Original R code Copyright (C) Wolfgang Viechtbauer.

"""
    ProfileLikelihoodLs

`profile_rma_ls(x::RmaLs; alpha=nothing, xlim, ylim, steps=20, lltol=1e-3, exp=false)`: profile log-likelihood
over one alpha (scale) coefficient. Returns a `Dict` keyed by R's names (`alpha`, `ll`, `beta`, `ci.lb`, `ci.ub`,
`comps`, `ylim`, `method`, `vc`, `maxll`); with `alpha=nothing`, `Dict("comps"=>n, "parts"=>[...])` when n > 1.
R stop()s are `ProfileLikelihoodLs.ProfileError`. No plotting; progbar / parallel are not needed.
"""
module ProfileLikelihoodLs

using Logging, Distributions
using ..Metafor
using ..Metafor: RmaLs, rma_uni, logLik

export profile_rma_ls, ProfileError

struct ProfileError <: Exception
    msg::String
end
Base.showerror(io::IO, e::ProfileError) = print(io, e.msg)

"R: seq(a, b, length.out=n)."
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
        if !isempty(fin)
            vals = (xlim[1] <= vc && xlim[2] >= vc) ? vcat(maxll, fin) : fin
            yl = [minimum(vals), maximum(vals)]
        else
            yl = [maxll, maxll]
        end
        ex || (yl = yl .+ [-0.1, 0.1])
        return yl
    end
    yl = Float64.(collect(ylim))
    length(yl) == 2 || throw(ProfileError("Argument 'ylim' should be a vector of length 2."))
    sort(yl)
end
function collect_res(res, p)
    n = length(res)
    lls = [r.ll for r in res]
    beta = reduce(vcat, [reshape(r.beta, 1, p) for r in res]; init=zeros(0, p))
    cil = reduce(vcat, [reshape(r.ci_lb, 1, p) for r in res]; init=zeros(0, p))
    ciu = reduce(vcat, [reshape(r.ci_ub, 1, p) for r in res]; init=zeros(0, p))
    lls, beta, cil, ciu
end
function lltol_warn(lls, maxll, lltol)
    any(l -> !isnan(l) && l >= maxll + lltol, lls) &&
        @warn "At least one profiled log-likelihood value is larger than the log-likelihood of the fitted model."
    all(isnan, lls) && @warn "All model fits failed. Cannot draw profile likelihood plot."
end

"metafor:::.profile.rma.ls(val, obj, comp='alpha', alpha.pos, profile=TRUE)."
function _one(val, x, pos)
    aarg = [x.alpha_fix[j] ? x.alpha[j] : NaN for j in eachindex(x.alpha)]
    aarg[pos] = val
    p = length(x.beta)
    try
        r = with_logger(NullLogger()) do
            rma_uni(x.yi, x.vi; weights=x.weights, mods=x.X, intercept=false, scale=Matrix{Float64}(x.Z), link=x.link,
                    method=x.method, weighted=x.weighted, test=x.test, level=x.level, control=Metafor._fullcontrol(x), skiphes=true,
                    alpha=aarg)
        end
        (ll=logLik(r), beta=copy(r.beta), ci_lb=copy(r.ci_lb), ci_ub=copy(r.ci_ub))
    catch
        (ll=NaN, beta=fill(NaN, p), ci_lb=fill(NaN, p), ci_ub=fill(NaN, p))
    end
end

"""
    profile_rma_ls(x::RmaLs; alpha=nothing, xlim=nothing, ylim=nothing, steps=20, lltol=1e-3,
                   exp=false, progbar=false, plot=false)

Profile the (restricted) log-likelihood of a location-scale model fitted with `rma_uni(...; scale=...)`.
One scale-model coefficient (alpha) is fixed at a grid of values, and the log-likelihood is maximised over
all the other parameters at each value. A good profile has a single peak at the model's estimate.

# Arguments
- `x::RmaLs`: a fitted location-scale model.
- `alpha`: which scale coefficient to profile, given as its position (an integer). By default every
  estimated (non-fixed) coefficient is profiled; with more than one, a `Dict` with the keys `"comps"` and
  `"parts"` is returned, one profile per coefficient.
- `xlim`: two numbers, the lower and upper limit of the grid. If omitted, limits are set from the estimate
  and its standard error (roughly a 99% interval).
- `ylim`: y-axis limits stored with the result for plotting; set automatically if omitted.
- `steps`: number of grid points between the limits (default 20). A vector of length 2 or more is used
  as the grid itself, and `xlim` then defaults to its range.
- `lltol`: tolerance for comparing profiled log-likelihoods with the fitted model's (default 1e-3). A
  warning is given when a profiled value exceeds the fitted one by more than this.
- `exp`: if `true`, return the likelihood rather than the log-likelihood (default `false`).
- `progbar`: accepted for compatibility with R; not used in this version (default `false`).
- `plot`: accepted for compatibility with R; not used here (default `false`).

# Value
A `Dict{String,Any}` with the keys `"alpha"` (grid), `"ll"` (profiled log-likelihood), `"beta"`,
`"ci.lb"`, `"ci.ub"` (location coefficients and their intervals at each grid point), `"comps"`, `"ylim"`,
`"method"`, `"vc"` (the estimate) and `"maxll"` (the fitted log-likelihood).

# Example
```julia
using Metafor
# made-up data
yi = [0.12, 0.45, -0.20, 0.31, 0.58, 0.05, 0.40, -0.10, 0.22, 0.35, 0.60, 0.15]
vi = [0.04, 0.06, 0.03, 0.08, 0.05, 0.07, 0.04, 0.09, 0.05, 0.06, 0.03, 0.08]
x1 = [1.0, 2, 3, 1, 4, 2, 5, 3, 1, 4, 5, 2]
res = rma_uni(yi, vi; scale=(x1=x1,))
prof = profile_rma_ls(res; steps=15)
prof["ll"]
```

Adapted from the R help page for `profile.rma` (metafor 5.3-4, pinned commit 0031b3e).
"""
function profile_rma_ls(x::RmaLs; alpha=nothing, xlim=nothing, ylim=nothing, steps=20, lltol=1e-3, exp::Bool=false,
                        progbar::Bool=false, plot::Bool=false, parallel="no", ncpus=1, cl=nothing)
    x.optbeta && throw(ProfileError("Profiling not yet implemented for models fitted with 'optbeta=TRUE'."))
    st, stepseq = steps_arg(steps)
    Metafor.InfluenceFamily._chk_par_mv(parallel, ncpus, cl)   # R: match.arg(parallel), the ncpus switches and "Argument 'ncpus' must be >= 1." (after the steps checks, as in R); the fits run serially
    (stepseq && xlim === nothing) && (xlim = [minimum(st), maximum(st)])
    q = x.q
    if alpha === nothing
        free = [j for j in 1:q if !x.alpha_fix[j]]
        isempty(free) && throw(ProfileError("No components in the model for which a profile likelihood can be constructed."))
        parts = [profile_rma_ls(x; alpha=j, xlim, ylim, steps, lltol, exp) for j in free]
        length(parts) == 1 && return parts[1]
        return Dict{String,Any}("comps" => length(parts), "parts" => parts)
    end
    if alpha isa Bool
        all(x.alpha_fix) && throw(ProfileError("Model does not contain any estimated 'alpha' components."))
        throw(ProfileError("Must specify a number for the 'alpha' component."))
    end
    a = unique(round.(alpha isa Number ? [float(alpha)] : Float64.(alpha)))
    all(x.alpha_fix) && throw(ProfileError("Model does not contain any estimated 'alpha' components."))
    length(a) > 1 && throw(ProfileError("Can only specify one 'alpha' component."))
    pos = Int(a[1])
    (pos > q || pos <= 0) && throw(ProfileError("No such 'alpha' component in the model."))
    x.alpha_fix[pos] && throw(ProfileError("Specified 'alpha' component was fixed."))
    vc = x.alpha[pos]
    if xlim === nothing
        se = x.se_alpha[pos]
        z = quantile(Normal(), 0.995)
        lb, ub = isnan(se) ? (vc - 4 * abs(vc), vc + 4 * abs(vc)) : (vc - z * se, vc + z * se)
        (isnan(lb) || isnan(ub)) && throw(ProfileError("Cannot set 'xlim' automatically. Please set this argument manually."))
        xl = sort([lb, ub])
    else
        xl = Float64.(collect(xlim))
        length(xl) == 2 || throw(ProfileError("Argument 'xlim' should be a vector of length 2."))
        xl = sort(xl)
    end
    vcs = stepseq ? st : seq_len_out(xl[1], xl[2], st[1])
    length(vcs) <= 1 && throw(ProfileError("Cannot set 'xlim' automatically. Please set this argument manually."))
    res = [_one(v, x, pos) for v in vcs]
    lls, beta, cil, ciu = collect_res(res, length(x.beta))
    maxll = logLik(x)
    lltol_warn(lls, maxll, lltol)
    if exp
        lls = Base.exp.(lls); maxll = Base.exp(maxll)
    end
    xlab, title = Metafor.ProfileLikelihood.proflabels("alpha", "", q == 1 ? nothing : pos)     # R: x$q == 1L
    Dict{String,Any}("alpha" => vcs, "ll" => lls, "beta" => beta, "ci.lb" => cil, "ci.ub" => ciu, "comps" => 1,
                     "ylim" => ylim_arg(lls, maxll, xl, vc, ylim, exp), "method" => x.method, "vc" => vc, "maxll" => maxll,
                     "xlab" => xlab, "title" => title, "exp" => exp)
end

end # module
