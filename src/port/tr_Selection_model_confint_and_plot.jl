# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of confint.rma.uni.selmodel() and plot.rma.uni.selmodel() from the R package 'metafor' 5.3-4
# (confint.rma.uni.selmodel.r, plot.rma.uni.selmodel.r, and .profile.rma.uni.selmodel(confint=TRUE) of
# misc.func.hidden.profile.r). Original R code Copyright (C) Wolfgang Viechtbauer; the original is GPL (>= 2); this file is distributed with the package under GPL-2.0-only.
#
# Flat variant of src/port/tr_selmodel_confint_plot.jl: meant to be included directly into module Metafor
# (after selmodel.jl, w3 plot/render code and profile_sel.jl). Not yet included; the integrator adds
# `include("port/tr_Selection_model_confint_and_plot.jl")` and the exports
# `confint_selmodel, plot_selmodel, SelmodelCIError, SelmodelConfint, ListSelmodelConfint`.
# Include only one of the two variants: both define the same public names.
# Internal helpers carry the prefix `_selci_` to avoid clashes in the Metafor namespace.

import LinearAlgebra, Random, Statistics, Distributions
using Logging: with_logger, NullLogger

struct SelmodelCIError <: Exception
    msg::String
end
Base.showerror(io::IO, e::SelmodelCIError) = print(io, e.msg)

const _selci_FE = ("FE", "EE", "CE")
const _selci_EPS = eps(Float64)

"""
    SelmodelConfint

Result of [`confint_selmodel`](@ref) (R class `confint.rma`). `random`: rows tau^2 and tau, or one delta row,
columns estimate, ci.lb, ci.ub (`nothing` if not requested); `fixed`: one row per coefficient (`nothing` unless
`fixed=true`); `lb_sign`/`ub_sign`: "<" / ">" when a bound is the end of the searched interval.
"""
struct SelmodelConfint
    fixed::Union{Nothing,Matrix{Float64}}
    random::Union{Nothing,Matrix{Float64}}
    fixed_names::Vector{String}
    random_names::Vector{String}
    ci_null::Bool
    lb_sign::String
    ub_sign::String
    digits::Any
end

"Several profiled components (R class `list.confint.rma`)."
struct ListSelmodelConfint <: AbstractVector{SelmodelConfint}
    parts::Vector{SelmodelConfint}
    digits::Any
end
# an R list: x[[i]] is the i-th profiled component (the vector interface gives x[i] and length)
Base.size(x::ListSelmodelConfint) = size(x.parts)
Base.getindex(x::ListSelmodelConfint, i::Int) = x.parts[i]

function _selci_level_ci(level; stopon100::Bool=false)
    (level > 100 || level < 0) && throw(SelmodelCIError("Argument 'level' must be between 0 and 100."))
    (stopon100 && level == 100) && throw(SelmodelCIError("Argument 'level' cannot be equal to 100."))
    level == 0 && return 1.0
    level >= 1 && return (100 - level) / 100
    level > 0.5 && return 1 - level
    return float(level)
end

# R: .profile.rma.uni.selmodel(val, obj, comp, delta.pos, confint=TRUE, objective): LRT - objective (throws on failure)
function _selci_profile_ci(val, f, obj, comp, pos, objective)
    tau2_arg = (f.method in _selci_FE || f.tau2_fix) ? f.tau2 : NaN
    darg = [f.delta_fix[j] ? f.delta[j] : NaN for j in eachindex(f.delta)]
    comp == "tau2" ? (tau2_arg = val) : (darg[pos] = val)
    r = with_logger(NullLogger()) do
        selmodel(obj; type=f.type, alternative=f.alternative, prec=f.prec, scaleprec=f.scaleprec, tau2=tau2_arg,
                 delta=darg, steps=(f.stepsspec ? f.steps : nothing), decreasing=f.decreasing, control=f.control,
                 skiphes=true, skiphet=true, defmap=f.defmap, ni=f.ni)
    end
    return -2 * (r.ll - f.ll) - objective
end

# R: uniroot(..., check.conv = TRUE)$root (an error when not converged)
function _selci_uniroot_conv(f, lo, hi, tol, maxiter)
    lo < hi || error("lower < upper  is not fulfilled")
    flo = f(lo); fhi = f(hi)
    isnan(flo) && error("f.lower = f(lower) is NA")
    isnan(fhi) && error("f.upper = f(upper) is NA")
    sign(flo) * sign(fhi) <= 0 || error("f() values at end points not of opposite sign")
    fc(v) = (y = f(v); isfinite(y) ? y : (y == -Inf ? -floatmax(Float64) : floatmax(Float64)))
    root, it = _zeroin2(fc, lo, hi, flo, fhi, tol, maxiter)
    it < 0 && error("_NOT_ converged in $maxiter iterations")
    return root
end

const _selci_INT_TRANSF = (:transf_exp_int, :transf_ilogit_int, :transf_iprobit_int, :transf_ztor_int, :transf_iarcsin_int,
                     :transf_iahw_int, :transf_iabt_int, :transf_dtocles_int, :transf_exp_mode, :transf_ilogit_mode,
                     :transf_iprobit_mode, :transf_ztor_mode, :transf_iarcsin_mode, :transf_iahw_mode, :transf_iabt_mode)

"""
    confint_selmodel(f::RmaUniSelmodel; level, fixed=false, tau2=nothing, delta=nothing, digits=nothing,
                     transf=nothing, targs=nothing, control=nothing, xlim=nothing, extint=false, parm=nothing)

Confidence intervals for a selection model fitted with `selmodel`. The interval for tau^2 (`tau2=true`) or for
one selection parameter (`delta=j`) is a profile-likelihood interval: the bounds are where the likelihood-ratio
statistic, refitting the model with that parameter fixed, equals the chi-square(1) critical value. With neither
`tau2` nor `delta` (and `fixed=false`) every estimated component is done (a `ListSelmodelConfint` when there are
several). `fixed=true` adds Wald-type intervals for the model coefficients, optionally transformed by `transf`.

# Arguments
- `level`: confidence level (default: the model's).
- `control`: search settings `tol`, `maxiter`, `eptries`, `vc.min`, `vc.max` (R names; partial names allowed).
- `xlim`: two numbers, the interval searched (sets `vc.min` and `vc.max`).
- `extint`: if `true`, the search interval is extended when needed (R's undocumented `extint`).

Not available when a `beta` value was fixed, for decreasing selection functions, or for `type="stepcon"`.

# Example
```julia
using Metafor
yi = [0.12, 0.45, -0.20, 0.31, 0.58, 0.05, 0.40, -0.10, 0.22, 0.35, 0.60, 0.15, 0.28, 0.50]  # made-up data
vi = [0.04, 0.06, 0.03, 0.08, 0.05, 0.07, 0.04, 0.09, 0.05, 0.06, 0.03, 0.08, 0.05, 0.04]
sel = selmodel(rma_uni(yi, vi; method="ML"); type="stepfun", steps=[0.025, 1])
confint_selmodel(sel; delta=2).random
```

Adapted from the R help page for `confint.rma` (metafor 5.3-4, pinned commit 0031b3e).
"""
function confint_selmodel(f::RmaUniSelmodel; parm=nothing, level=nothing, fixed::Bool=false, tau2=nothing,
                          delta=nothing, digits=nothing, transf=nothing, targs=nothing, verbose::Bool=false,
                          control=nothing, xlim=nothing, extint::Bool=false, _dots::Vector{String}=String[])
    # R's order: the 'parm' warning, the two stops below, then .chkdots() on the arguments in '...' (`_dots`, the names
    # that confint() of a selection model does not have, in the order of the call; set by `confint`)
    parm === nothing || @warn "Argument 'parm' (currently) ignored."
    # R: digits <- .get.digits(digits = digits, xdigits = x$digits, dmiss = missing(digits)): the named vector of nine values
    # (est, se, test, pval, ci, var, sevar, fit, het); the components below get the argument as given and do the same
    digits_in = digits
    digits = _digits9(digits_in, f)
    f.betaspec && throw(SelmodelCIError("Cannot obtain confidence intervals when one or more beta values were fixed."))
    (f.decreasing || f.type == "stepcon") && throw(SelmodelCIError("Method not currently implemented for this type of model."))
    isempty(_dots) || @warn "Extra argument" * (length(_dots) > 1 ? "s " : " ") * "(" * join(["'$e'" for e in _dots], ", ") * ") disregarded."
    level_in = level === nothing ? f.level : level
    if targs === nothing && transf !== nothing && any(s -> isdefined(Metafor, s) && transf === getfield(Metafor, s), _selci_INT_TRANSF)
        targs = (tau2 = f.tau2,)
    end
    con_in = control === nothing ? Dict{String,Any}() : Dict{String,Any}(string(k) => v for (k, v) in pairs(control))
    lev = _selci_level_ci(level_in; stopon100=extint)
    if xlim !== nothing
        length(xlim) == 2 || throw(SelmodelCIError("Argument 'xlim' should be a vector of length 2."))
        con_in["vc.min"] = float(xlim[1]); con_in["vc.max"] = float(xlim[2])
    end
    random = tau2 !== nothing || delta !== nothing
    fe = f.method in _selci_FE

    if !fixed && !random
        comps = (fe || f.tau2_fix ? 0 : 1) + count(!, f.delta_fix)
        comps == 0 && throw(SelmodelCIError("No components for which a CI can be obtained."))
        parts = SelmodelConfint[]
        # R evaluates its own call again for each component, so the 'parm' and extra-argument warnings come again
        kw = (parm=parm, level=level_in, digits=digits_in, transf=transf, targs=targs, verbose=verbose, control=con_in,
              extint=extint, _dots=_dots)
        (fe || f.tau2_fix) || push!(parts, confint_selmodel(f; tau2=1, kw...))
        for j in 1:f.deltas
            f.delta_fix[j] || push!(parts, confint_selmodel(f; delta=j, kw...))
        end
        length(parts) == 1 && return parts[1]
        return ListSelmodelConfint(parts, digits)
    end

    res_random = nothing; random_names = String[]
    ci_null = false; lb_sign = ""; ub_sign = ""
    if random
        (tau2 !== nothing && delta !== nothing) && throw(SelmodelCIError("Must specify only one of the 'tau2' or 'delta' arguments."))
        (tau2 !== nothing && (fe || f.tau2_fix)) && throw(SelmodelCIError("Model does not contain an (estimated) 'tau2' component."))
        (delta !== nothing && all(f.delta_fix)) && throw(SelmodelCIError("Model does not contain any estimated 'delta' components."))
        (tau2 !== nothing && length(tau2) > 1) && throw(SelmodelCIError("Can only specify one 'tau2' component."))
        (delta !== nothing && length(delta) > 1) && throw(SelmodelCIError("Can only specify one 'delta' component."))
        tau2 === true && (tau2 = 1)
        delta isa Bool && throw(SelmodelCIError("Must specify a number for the 'delta' component."))
        (tau2 !== nothing && (tau2 > 1 || tau2 <= 0)) && throw(SelmodelCIError("No such 'tau2' component in the model."))
        (delta !== nothing && (delta > f.deltas || delta <= 0)) && throw(SelmodelCIError("No such 'delta' component in the model."))
        (tau2 !== nothing && f.tau2_fix) && throw(SelmodelCIError("Specified 'tau2' component was fixed."))
        (delta !== nothing && f.delta_fix[Int(delta)]) && throw(SelmodelCIError("Specified 'delta' component was fixed."))
        if tau2 !== nothing
            comp = "tau2"; pos = 0; vc = f.tau2
        else
            comp = "delta"; pos = Int(delta); vc = f.delta[pos]
        end
        con = Dict{String,Any}("tol" => _selci_EPS^0.25, "maxiter" => 1000, "verbose" => false, "eptries" => 10)
        if comp == "tau2"
            con["vc.min"] = 0.0
            con["vc.max"] = min(max(vc <= _selci_EPS^0.5 ? 10.0 : max(10.0, vc * 100), con["vc.min"]), f.tau2_max)
        else
            con["vc.min"] = max(0.0, f.delta_min[pos])
            con["vc.max"] = min(max(vc <= _selci_EPS^0.5 ? 10.0 : max(10.0, vc * 10), con["vc.min"]), f.delta_max[pos])
        end
        nms = collect(keys(con))
        for (k, v) in con_in                # R: pmatch(names(control), names(con))
            hit = k in nms ? [k] : filter(n -> startswith(n, k), nms)
            length(hit) == 1 && (con[hit[1]] = v)
        end
        vc_lb = NaN; vc_ub = NaN; lb_conv = false; ub_conv = false
        con["vc.min"] > vc && throw(SelmodelCIError("Lower bound of interval to be searched must be <= estimated value of component."))
        con["vc.max"] < vc && throw(SelmodelCIError("Upper bound of interval to be searched must be >= estimated value of component."))
        objective = Metafor._selr_qchisq(1 - lev, 1.0, Distributions.quantile(Distributions.Chisq(1), 1 - lev))
        obj = Metafor.ProfileLikelihoodSel.selobj(f)
        g(v) = _selci_profile_ci(v, f, obj, comp, pos, objective)
        tol = float(con["tol"]); maxit = Int(con["maxiter"])
        root(lo, hi, ext) = extint ? _diag_uniroot(g, lo, hi; extend=ext, tol=tol, maxiter=maxit) : _selci_uniroot_conv(g, lo, hi, tol, maxit)
        tryg(v) = try g(v) catch; NaN end
        vmin = float(con["vc.min"]); vmax = float(con["vc.max"]); ept = Int(con["eptries"])
        epdiff = abs(vmin - vc) / ept
        for _ in 1:ept
            r = tryg(vmin)
            if !isnan(r)
                if !extint && r < 0
                    vc_lb = vmin; lb_conv = true
                    vmin > 0 && (lb_sign = "<")
                else
                    try
                        vc_lb = root(vmin, vc, "downX"); lb_conv = true
                    catch
                    end
                end
                break
            end
            vmin += epdiff
        end
        epdiff = abs(vmax - vc) / ept
        for _ in 1:ept
            r = tryg(vmax)
            if !isnan(r)
                if !extint && r < 0
                    vc_ub = vmax; ub_conv = true; ub_sign = ">"
                else
                    try
                        vc_ub = root(vc, vmax, "upX"); ub_conv = true
                    catch
                    end
                end
                break
            end
            vmax -= epdiff
        end
        lb_conv || @warn "Cannot obtain lower bound of profile likelihood CI due to convergence problems."
        ub_conv || @warn "Cannot obtain upper bound of profile likelihood CI due to convergence problems."
        vcs = [vc, vc_lb, vc_ub]
        if comp == "tau2"
            res_random = vcat(reshape(vcs, 1, 3), reshape([v >= 0 ? sqrt(v) : NaN for v in vcs], 1, 3))
            random_names = ["tau^2", "tau"]
        else
            res_random = reshape(vcs, 1, 3)
            random_names = [f.deltas == 1 ? "delta" : "delta.$pos"]
        end
    end
    res_fixed = nothing
    if fixed
        crit = Distributions.quantile(Normal(), 1 - lev / 2)       # selection models use test = "z"
        beta = copy(f.beta); lb = f.beta .- crit .* f.se; ub = f.beta .+ crit .* f.se
        if transf !== nothing
            tf(v) = targs === nothing ? float(transf(v)) : float(transf(v; targs=targs))
            beta = tf.(beta); lb = tf.(lb); ub = tf.(ub)
        end
        flip = [!isnan(a) && !isnan(b) && a > b for (a, b) in zip(lb, ub)]
        lb2 = ifelse.(flip, ub, lb); ub2 = ifelse.(flip, lb, ub)
        res_fixed = hcat(beta, lb2, ub2)
    end
    return SelmodelConfint(res_fixed, res_random, fixed ? copy(f.coefnames) : String[], random_names, ci_null,
                           lb_sign, ub_sign, digits)
end

# ------------------------------------------------------------------------------------------- plot.rma.uni.selmodel

# x$wi.fun of selmodel.rma.uni, vectorised over the p-values
function _selci_wi(type, ps::AbstractVector, d::AbstractVector, preci::Real, s::AbstractVector)
    if type == "beta"
        return [(c = min(max(s[1], x), s[2]); c^(d[1] - 1) * (1 - c)^(d[2] - 1)) for x in ps]
    elseif type in ("stepfun", "stepcon")
        return [(j = findfirst(st -> x <= st, s); j === nothing ? NaN : d[j] / preci) for x in ps]
    end
    e = Base.exp
    h = if type == "halfnorm"
        x -> e(-d[1] * preci * x^2) / e(-d[1] * preci * s[1]^2)
    elseif type == "negexp"
        x -> e(-d[1] * preci * x) / e(-d[1] * preci * s[1])
    elseif type == "logistic"
        x -> (2 * e(-d[1] * preci * x) / (1 + e(-d[1] * preci * x))) / (2 * e(-d[1] * preci * s[1]) / (1 + e(-d[1] * preci * s[1])))
    elseif type == "power"
        x -> (1 - x)^(preci * d[1]) / (1 - s[1])^(preci * d[1])
    elseif type == "halfnorm1"
        x -> e(-d[1] * preci * ((x - s[1]) / (1 - s[1]))^2)
    elseif type == "negexp1"
        x -> e(-d[1] * preci * ((x - s[1]) / (1 - s[1])))
    elseif type == "logistic1"
        x -> (u = e(-d[1] * preci * ((x - s[1]) / (1 - s[1]))); 2 * u / (1 + u))
    elseif type == "power1"
        x -> (1 - ((x - s[1]) / (1 - s[1])))^(preci * d[1])
    elseif type == "negexppow"
        x -> e(-d[1] * preci * x^(1 / d[2])) / e(-d[1] * preci * s[1]^(1 / d[2]))
    elseif type == "halfnorm2"
        x -> (d[1] + e(-d[2] * preci * x^2) / e(-d[2] * preci * s[1]^2)) / (1 + d[1])
    elseif type == "negexp2"
        x -> (d[1] + e(-d[2] * preci * x) / e(-d[2] * preci * s[1])) / (1 + d[1])
    elseif type == "logistic2"
        x -> (d[1] + (2 * e(-d[2] * preci * x) / (1 + e(-d[2] * preci * x))) / (2 * e(-d[2] * preci * s[1]) / (1 + e(-d[2] * preci * s[1])))) / (1 + d[1])
    elseif type == "power2"
        x -> (d[1] + (1 - x)^(preci * d[2]) / (1 - s[1])^(preci * d[2])) / (1 + d[1])
    else
        throw(SelmodelCIError("Cannot draw the selection function for this type of selection model."))
    end
    return [x <= s[1] ? 1.0 : _selci_pw(h, x) for x in ps]
end
_selci_pw(h, x) = try h(x) catch err; err isa DomainError ? NaN : rethrow() end     # R: NaN for (negative)^fraction

# x$precis of selmodel.rma.uni (min / max / mean / median of the precision measure)
function _selci_precis(f)
    f.prec === nothing && return Dict("min" => 1.0, "max" => 1.0, "mean" => 1.0, "median" => 1.0)
    p = String(f.prec)
    pr = p == "sei" ? sqrt.(f.vi) : p == "vi" ? copy(f.vi) : p == "ninv" ? 1 ./ Float64.(f.ni) : 1 ./ sqrt.(Float64.(f.ni))
    (f.scaleprec === nothing || f.scaleprec) && (pr = pr ./ maximum(pr))
    sp = sort(pr); n = length(sp)
    med = isodd(n) ? sp[(n + 1) ÷ 2] : (sp[n ÷ 2] + sp[n ÷ 2 + 1]) / 2
    Dict("min" => minimum(pr), "max" => maximum(pr), "mean" => sum(pr) / n, "median" => med)
end

# metafor:::.mvrnorm(n, mu, Sigma) with R's own normal draws (RRngCore, the stream set_seed() seeds): the p*n normals fill the n x p
# matrix by row, matrix(rnorm(p*n), nrow = n, byrow = TRUE)
function _selci_mvrnorm(reps, mu, S)
    p = size(S, 1)
    E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(S)); ev = reverse(E.values); evec = E.vectors[:, end:-1:1]    # R: decreasing order
    Z = permutedims(reshape(RRngCore.rnorm(p * reps), p, reps))
    Z * permutedims(evec * (permutedims(evec) .* sqrt.(max.(ev, 0)))) .+ permutedims(mu)
end

function _selci_boot_ci(f, dsim, ps, prec)
    probs = [f.level / 2, 1 - f.level / 2]
    lb = similar(ps); ub = similar(ps)
    for (i, p) in enumerate(ps)
        ysim = [_selci_wi(f.type, [p], dsim[r, :], prec, f.steps)[1] for r in 1:size(dsim, 1)]
        any(isnan, ysim) && error("missing values and NaN's not allowed if 'na.rm' is FALSE")
        q = [_plot_quantile7(ysim, pr) for pr in probs]           # type 7, R's exact interpolation (plot_r_helpers.jl)
        lb[i] = q[1]; ub[i] = q[2]
    end
    lb, ub
end

# R: approx(x, y, n = n, method = "constant", f = 1) for sorted unique x (NA pairs dropped)
function _selci_approx_constant(x, y, n)
    ok = .!(isnan.(x) .| isnan.(y)); x = x[ok]; y = y[ok]
    isempty(x) && error("need at least two non-NA values to interpolate")
    xout = _plot_seq(x[1], x[end], n)
    yout = map(xout) do v
        i = clamp(searchsortedlast(x, v), 1, length(x)); j = min(i + 1, length(x))
        v == x[i] ? y[i] : y[j]
    end
    xout, yout
end

"""
    plot_selmodel(f::RmaUniSelmodel; xlim, ylim, n=1000, prec="max", scale=false, ci=false, reps=1000,
                  shade=true, rug=true, add=false, lty=["solid", "dotted"], lwd=[2, 1], col=nothing, seed=nothing,
                  draw=true, file=nothing)

Plot the estimated selection function of a selection model: the relative likelihood that a study with a
given p-value is selected (published), over a grid of `n` p-values.

# Arguments
- `xlim`: p-value range (default: the model's smallest allowed p-value to one minus it); within 0 and 1.
- `prec`: for models with a precision measure, the precision at which to draw the function: "min", "max",
  "mean", "median" or a number.
- `scale`: rescale the function to range from 0 to 1.
- `ci`: `true` or "boot" for a parametric bootstrap CI (`reps` draws, seeded by `seed`), "wald" for Wald-type
  bounds (not for models with two or more estimated deltas, other than step functions).
- `shade`: shade the CI region (`true`, `false` or a colour); `rug`: mark the observed p-values.
- `add`: add to an existing plot; `lty`, `lwd`: line types and widths of the function and its CI; `col`: colour of the
  lines (R passes it on to `plot()` and `lines()`).

# Value
A named tuple with `xs`, `ys`, `ys_lb`, `ys_ub` (R's data frame), the recorded `trace` and the figure (`fig`).
Bootstrap draws come from Julia's RNG, so they differ from R's draws for the same `seed`.

# Example
```julia
using Metafor
yi = [0.12, 0.45, -0.20, 0.31, 0.58, 0.05, 0.40, -0.10, 0.22, 0.35, 0.60, 0.15, 0.28, 0.50]  # made-up data
vi = [0.04, 0.06, 0.03, 0.08, 0.05, 0.07, 0.04, 0.09, 0.05, 0.06, 0.03, 0.08, 0.05, 0.04]
sel = selmodel(rma_uni(yi, vi; method="ML"); type="stepfun", steps=[0.025, 1])
plot_selmodel(sel; ci="wald", draw=false).ys
```

Adapted from the R help page for `plot.rma.uni.selmodel` (metafor 5.3-4, pinned commit 0031b3e).
"""
function plot_selmodel(f::RmaUniSelmodel; xlim=nothing, ylim=nothing, n::Integer=1000, prec="max", scale::Bool=false,
                       ci=false, reps::Integer=1000, shade=true, rug::Bool=true, add::Bool=false,
                       lty=["solid", "dotted"], lwd=[2, 1], col=nothing, seed=nothing, dsim=nothing, draw::Bool=true, file=nothing)
    f.type in ("trunc", "truncest") && throw(SelmodelCIError("Cannot draw the selection function for this type of selection model."))
    shadecol = shade isa AbstractString ? String(shade) : _plot_coladj(-0.1)
    shade isa AbstractString && (shade = true)
    citype = ci isa AbstractString ? lowercase(ci) : "boot"
    ci isa AbstractString && (ci = true)
    citype in ("boot", "wald") || throw(SelmodelCIError("Unknown confidence interval type specified."))
    xl = xlim === nothing ? [f.pval_min, 1 - f.pval_min] : Float64.(collect(xlim))
    length(xl) == 2 || throw(SelmodelCIError("Argument 'xlim' should be a vector of length 2."))
    xl = sort(xl)
    (xl[1] < 0 || xl[2] > 1) && throw(SelmodelCIError("Values for 'xlim' should be between 0 and 1."))
    (prec isa AbstractVector && length(prec) != 1) && throw(SelmodelCIError("Argument 'prec' should be of length 1."))
    if prec isa AbstractString
        prec in ("min", "max", "mean", "median") || throw(SelmodelCIError("Unknown options specified for the 'prec' argument."))
        prec = _selci_precis(f)[prec]
    elseif f.prec === nothing
        prec = 1.0
    end
    prec = float(prec)
    delta = f.delta; steps = f.steps
    ps = _plot_seq(xl[1], xl[2], n)
    if f.type in ("stepfun", "stepcon")
        ps = sort(unique(vcat(ps, steps)))
        ps = filter(p -> p >= xl[1] && p <= xl[2], ps)
        ptype = "S"
    else
        ptype = "l"
    end
    ys = _selci_wi(f.type, ps, delta, prec, steps)
    (ci == true && citype == "boot" && all(isnan, f.vd)) && (ci = false)
    (ci == true && citype == "wald" && all(isnan, f.ci_lb_delta) && all(isnan, f.ci_ub_delta)) && (ci = false)
    (ci == true && citype == "wald" && !(f.type in ("stepfun", "stepcon")) && count(!, f.delta_fix) >= 2) &&
        throw(SelmodelCIError("Cannot compute Wald-type confidence intervals for this selection model."))
    if ci == true
        if citype == "boot"
            if dsim === nothing
                seed === nothing || RRngCore.set_seed(seed)        # R: if (!is.null(ddd$seed)) set.seed(ddd$seed)
                vd = copy(f.vd); na = isnan.(LinearAlgebra.diag(vd)); vd[na, :] .= 0; vd[:, na] .= 0
                dsim = _selci_mvrnorm(reps, delta, vd)
                for j in 1:size(dsim, 2)
                    dsim[:, j] = [v < f.delta_min[j] ? f.delta_min[j] : v > f.delta_max[j] ? f.delta_max[j] : v for v in dsim[:, j]]
                end
            end
            ys_lb, ys_ub = _selci_boot_ci(f, Matrix{Float64}(dsim), ps, prec)
        else
            lbd = copy(f.ci_lb_delta); ubd = copy(f.ci_ub_delta)
            if f.type in ("stepfun", "stepcon")
                lbd[f.delta_fix] = delta[f.delta_fix]; ubd[f.delta_fix] = delta[f.delta_fix]
            end
            ys_lb = _selci_wi(f.type, ps, lbd, prec, steps); ys_ub = _selci_wi(f.type, ps, ubd, prec, steps)
        end
    else
        ys_lb = fill(NaN, length(ps)); ys_ub = fill(NaN, length(ps))
    end
    if scale
        ys = [isinf(v) ? NaN : v for v in ys]
        fy = filter(!isnan, ys)
        rng_ys = maximum(fy) - minimum(fy); min_ys = minimum(fy)
        if rng_ys > _selci_EPS^0.5
            ys = (ys .- min_ys) ./ rng_ys; ys_lb = (ys_lb .- min_ys) ./ rng_ys; ys_ub = (ys_ub .- min_ys) ./ rng_ys
        end
    end
    clip0(v) = [(!isnan(a) && a < 0) ? 0.0 : a for a in v]
    ys = clip0(ys); ys_lb = clip0(ys_lb); ys_ub = clip0(ys_ub)
    if ylim === nothing
        if f.type in ("halfnorm", "negexp", "logistic", "power", "negexppow", "halfnorm2", "negexp2", "logistic2", "power2")
            yl = [0.0, 1.0]
        elseif ci == true
            fy = filter(isfinite, ys)
            yl = [minimum(vcat(filter(isfinite, ys_lb), fy)), maximum(vcat(filter(isfinite, ys_ub), fy))]
        else
            fy = filter(isfinite, ys)
            yl = [minimum(fy), maximum(fy)]
        end
    else
        yl = Float64.(collect(ylim))
        length(yl) == 2 || throw(SelmodelCIError("Argument 'ylim' should be a vector of length 2."))
        yl = sort(yl)
    end
    lty = collect(lty); lwd = float.(collect(lwd))
    r = Recorder()
    ckw = col === nothing ? (;) : (; col=col)          # R: 'col' is one of the '...' passed on to plot() and lines()
    if !add
        plot!(r, ps, ys; ylim=yl, type="n", lwd=lwd, xlab="p-value", ylab="Relative Likelihood of Selection", ckw...)
        usr = plot_usr([minimum(ps), maximum(ps)], yl)       # R: plot.window(range(x), ylim)
        r.usr = usr; c = r.calls[end]; r.calls[end] = TraceCall(c.fn, c.args, usr)
    end
    if ci == true
        if shade == true
            pl, ylb = _selci_approx_constant(ps, ys_lb, 10000)
            pu, yub = _selci_approx_constant(ps, ys_ub, 10000)
            polygon!(r, vcat(pl, reverse(pu)), vcat(ylb, reverse(yub)); col=shadecol, border=NaN)
        end
        lines!(r, ps, ys_lb; type=ptype, lty=lty[2], lwd=lwd[2], ckw...)
        lines!(r, ps, ys_ub; type=ptype, lty=lty[2], lwd=lwd[2], ckw...)
    end
    (rug && !add) && rug!(r, copy(f.pvals); quiet=true)
    lines!(r, ps, ys; type=ptype, lty=lty[1], lwd=lwd[1], ckw...)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    return (xs=ps, ys=ys, ys_lb=ys_lb, ys_ub=ys_ub, trace=r.calls, fig=fig)
end

# R: plot.rma.uni.selmodel() starts with .chkclass(class(x), must = "rma.uni.selmodel")
plot_selmodel(x, args...; kwargs...) = throw(ArgumentError("Argument 'x' must be an object of class \"rma.uni.selmodel\"."))
