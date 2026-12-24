# SPDX-License-Identifier: GPL-2.0-only
#
# funnel() for rma.uni objects.
# Translated from metafor R/funnel.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang
# Viechtbauer. See PROVENANCE-S4S7.md. The work is done by funnel_trace() (funnel_trace.jl), which records R's
# graphics calls; the figure is a CairoMakie replay of those calls (loaded on demand), not a pixel copy.

# R: funnel.rma() for a model with moderators plots rstandard(x) or rstudent(x) under na.action = "na.pass".
# An rma.mv fit has its own residual methods (marginal variance-covariance matrix M instead of vi + tau2).
function _funnel_resid(x, type::Symbol)
    if x isa RmaMv
        d = type == :rstandard ? rstandard(x; na_action="na.pass") : rstudent(x; na_action="na.pass")
        return (resid=collect(Float64, d["resid"]), se=collect(Float64, d["se"]))
    end
    type == :rstandard ? invoke(rstandard, Tuple{Rma}, x; na_action="na.pass") : invoke(rstudent, Tuple{Rma}, x; na_action="na.pass")
end

"""
    funnel(x::RmaUni; yaxis="sei", xlim, ylim, xlab, ylab, slab, steps=5, at, atransf, targs, digits, level,
           addtau2=false, type=:rstandard, back, shade, hlines, refline, lty=3, pch=19, col, bg, label=false,
           offset=0.4, legend=false, refline2, level2, lty2=3, ci_res=1000, draw=true, file=nothing) -> NamedTuple

Translation of R's `funnel.rma()`. Intercept-only models plot the observed outcomes; models with moderators plot
residuals (`type=:rstandard` or `:rstudent`). The arguments are those of [`funnel_trace`](@ref), which does the work for
every class of fit: `pch`, `col` and `bg` may be vectors (one value per study of the original data set), `legend` may be
`true`, a position such as `"topleft"`, or a `NamedTuple` of options, and the sample-size based `yaxis` values (`ni`,
`ninv`, `sqrtni`, `sqrtninv`, `lni`) use the sample sizes of the fit ([`fit_ni`](@ref)), as R reads `x\$ni`.

Returns a `NamedTuple` with R's returned data frame as columns `x`, `y`, `slab`, plus `xlim`, `ylim`, `refline` (the axis
limits and reference line used; R does not return these), `trace` (the recorded graphics calls) and `fig` (the Makie
figure, or `nothing`). With `draw=true` CairoMakie is loaded on demand (if unavailable a warning is issued and only the
data are returned); `file` saves the figure (PNG).
"""
function funnel(x::RmaUni; type::Union{Symbol,AbstractString}=:rstandard, lty=3.0, digits=nothing, draw::Bool=true, file=nothing, kwargs...)
    type = Symbol(type)
    type in (:rstandard, :rstudent) || throw(ArgumentError("'arg' should be one of “rstandard”, “rstudent”"))
    res = funnel_trace(x; type=type, lty=lty isa Tuple ? collect(lty) : lty, digits=digits isa Tuple ? collect(Any, digits) : digits,
                       draw=false, kwargs...)
    fig = nothing
    if draw
        if _load_makie() === nothing
            @warn "CairoMakie is not available; funnel() returns the plot data only."
        else
            fig = render_trace(res.trace; file=file)
        end
    end
    merge(res, (fig=fig,))
end
