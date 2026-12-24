# SPDX-License-Identifier: GPL-2.0-only
#
# forest() and regplot() for rma.mv fits (RmaMv) and selection-model fits (RmaUniSelmodel), following metafor 5.3-4's
# forest.rma() and regplot.rma(), which take any "rma" object. The drawing code is the one written for rma.uni
# (forest_trace.jl, regplot.jl); these methods hand it a small view of the fit (`_PlotFitView`) that supplies the R
# fields those functions read and forwards predict() and weights() to the fit's own methods, so the summary polygon,
# fitted values, intervals and point sizes are the rma.mv or selection-model ones.
# Class-specific steps of forest.rma() translated here:
#   * rma.mv with an '~ inner | outer' term and more than one tau^2 (intercept-only model): the summary uses
#     predict(x, tau2.levels = 1) by default; 'addpred = TRUE' stops; 'addpred = <level>' picks the level and draws
#     the prediction interval.
#   * rma.uni.selmodel: 'showweights = TRUE' stops, as in R.
# Original R code Copyright (C) Wolfgang Viechtbauer (GPL (>= 2)); this file is distributed with the package under GPL-2.0-only.
# Must be included after rma_mv.jl and selmodel.jl and before forest_trace.jl and regplot.jl (their signatures name
# `_PlotFitView`).

# The fields forest_trace() and regplot() read that RmaMv does not store (vi.f, slab.null), plus the tau2 level used
# for the summary of an intercept-only rma.mv model with several tau^2 values.
struct _PlotFitView{T<:Rma}
    fit::T
    vi_f::Vector{Float64}
    slab_null::Bool
    tau2_levels::Any
end

function Base.getproperty(v::_PlotFitView, s::Symbol)
    s in (:fit, :vi_f, :slab_null, :tau2_levels) && return getfield(v, s)
    return getproperty(getfield(v, :fit), s)
end

# R's rma.mv() keeps vi.f (the sampling variances of all k.f rows) and slab.null; the Julia fit keeps vi for the
# rows used and the labels, which are "1", "2", ... (the row numbers) when no 'slab' was given.
function _plot_fit_view(x::RmaMv; tau2_levels=nothing, slab_null=nothing)
    vif = fill(NaN, x.k_f)
    vif[x.not_na] = x.vi
    sn = slab_null === nothing ? _slabs(x) == string.(x.ids) : Bool(slab_null)
    _PlotFitView(x, vif, sn, tau2_levels)
end
_plot_fit_view(x::RmaUniSelmodel; kw...) = _PlotFitView(x, collect(Float64, x.vi_f), Bool(x.slab_null), nothing)

function predict(v::_PlotFitView; kwargs...)
    fit = getfield(v, :fit)
    lev = getfield(v, :tau2_levels)
    if lev !== nothing && fit isa RmaMv && !haskey(kwargs, :newmods)
        return predict(fit; tau2_levels=lev, kwargs...)
    end
    return predict(fit; kwargs...)
end
# R's weights() stops for rma.uni.selmodel objects ("Method not available"), and forest.rma() / regplot.rma() then use
# equal weights for the point sizes; the same here.
function weights(v::_PlotFitView; kwargs...)
    fit = getfield(v, :fit)
    fit isa RmaUniSelmodel && return ones(fit.k_f)
    return weights(fit; kwargs...)
end

# R: forest.rma(x) when 'x' is an rma.mv object
"""
    forest_trace(x::RmaMv; addpred=false, slab_null=nothing, kwargs...)
    forest_trace(x::RmaUniSelmodel; showweights=false, kwargs...)

Forest plot of an `rma_mv` or `selmodel` fit, as R's `forest.rma()`; the arguments and the returned value are those
of the `RmaUni` method. For an intercept-only `rma_mv` model with an `~ inner | outer` term and several tau^2 values,
`addpred` gives the level of the inner factor whose prediction interval is drawn (`addpred = true` is an error, as
in R). `showweights = true` is not possible for selection models.

- `slab_null`: whether to treat an `rma_mv` fit as one made without study labels, as R's `slab.null` element of the
  fitted object (R has no argument of this name). When `true` and `slab` is not given, rows are labelled "Study 1",
  "Study 2", ... and the label column is narrower. The default `nothing` means `true` when the fit's labels are the
  row numbers.
"""
function forest_trace(x::RmaMv; addpred=false, slab_null=nothing, kwargs...)
    lev = nothing
    if x.withG && x.tau2s > 1 && x.int_only && get(kwargs, :addfit, true) === true
        if addpred isa Bool
            addpred && throw(ArgumentError("Must specify the level of the inner factor(s) via the 'addpred' argument."))
            lev = 1
        else
            a = addpred isa AbstractVector ? addpred : [addpred]
            lev = a[1]
            addpred = true
        end
    elseif !x.int_only && !(addpred isa Union{Bool,Number})      # R: with moderators only isTRUE(addpred) is asked
        addpred = false
    end
    forest_trace(_plot_fit_view(x; tau2_levels=lev, slab_null=slab_null); addpred=addpred, kwargs...)
end

function forest_trace(x::RmaUniSelmodel; showweights=false, kwargs...)
    showweights === false || throw(ArgumentError("Option 'showweights=TRUE' not possible for 'rma.uni.selmodel' objects."))
    forest_trace(_plot_fit_view(x); kwargs...)
end

forest(x::Union{RmaMv,RmaUniSelmodel}; draw::Bool=true, kwargs...) = forest_trace(x; draw=draw, kwargs...)

# R: regplot.rma(x) when 'x' is an rma.mv or rma.uni.selmodel object
"""
    regplot(x::RmaMv; slab_null=nothing, kwargs...)
    regplot(x::RmaUniSelmodel; kwargs...)

Scatter plot with the fitted line of a meta-regression fitted with `rma_mv` or followed by `selmodel`, as R's
`regplot.rma()`; the arguments and the returned value are those of the `RmaUni` method. The fitted line, its
confidence band and the prediction interval come from `predict()` of the fit; point sizes come from its `weights()`.

- `slab_null`: whether to treat an `rma_mv` fit as one made without study labels, as R's `slab.null` element of the
  fitted object (R has no argument of this name). It is accepted for consistency with `forest_trace` and does not
  change the plot or the returned labels, which are the fit's labels or `slab`.
"""
regplot(x::RmaMv; slab_null=nothing, kwargs...) = regplot(_plot_fit_view(x; slab_null=slab_null); kwargs...)
regplot(x::RmaUniSelmodel; kwargs...) = regplot(_plot_fit_view(x); kwargs...)
