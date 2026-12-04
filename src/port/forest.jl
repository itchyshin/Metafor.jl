# SPDX-License-Identifier: GPL-2.0-only
#
# forest() for rma.uni objects.
# Translated from metafor R/forest.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer.
# See PROVENANCE-plots-forest-funnel.md. The layout values R returns (xlim, alim, at, ylim, rows, cex, textpos, areas,
# ...) are the parity target. The calculations and the graphics calls are those of `forest_trace` (forest_trace.jl),
# which records R's graphics calls in R's order; the figure is the replay of that record (plot_render.jl).

"""
    forest(x::RmaUni; annotate=true, addfit=true, addpred=false, predstyle="line", showweights=false,
           preddist, predlim, predtail, header=true, xlim, alim, olim, ylim, at, steps=5, level, refline=0, digits=2, width, xlab,
           slab, mlab, ilab, ilab_lab, ilab_xpos, ilab_pos, order, transf, atransf, targs, rows,
           efac=1, pch=15, psize, plim=(0.5,1.5), colout, colci, col, border, shade, colshade,
           lty, cex, cex_lab, cex_axis, textpos, top=3, rowadj=0, annosym, at_lab, decreasing=false,
           predtype, draw=true, file=nothing) -> NamedTuple

Translation of R's `forest.rma()`. Returns a `NamedTuple` with R's returned list (`xlim`, `alim`, `at`, `ylim`,
`rows`, `cex`, `cex_lab`, `cex_axis`, `ilab_xpos`, `ilab_pos`, `textpos`, `areas`) plus `slab` and `annotext` (the study
labels and annotation strings in plotting order), `trace` (the recorded graphics calls) and `fig`. `ilab` columns,
`order` and `slab` need the length of the original data set (`k_all`) as in R. With `draw=true` CairoMakie is loaded
on demand (without it a warning is issued and only the layout is returned); `file` saves the figure.

`predstyle` (`"line"`, `"line2"`, `"polygon"`, `"diamond"`, `"bar"`, `"shade"`, `"dist"`), `preddist`, `predlim`,
`predtail` and the `showweights` choices `"diagonal"` and `"rowsum"` are as described for [`forest_trace`](@ref).
`predtype` (also `pi_type`) is passed on to `predict`. `order` can be a vector or one of `"rev"`, `"est"`, `"obs"`, `"yi"`,
`"fit"`, `"prec"`, `"vi"`, `"resid"`, `"rstandard"`, `"abs.resid"`, `"abs.rstandard"` (partial names are matched);
`decreasing=true` reverses a vector `order`. `pch`, `psize`, `colout` and `colci` can be vectors of the length of the
original data set, `shade` can be a logical or numeric vector, and `addpred` can be a number (counted as `true` unless
0, as in R). Not translated: `fonts` and `tabfig`.
"""
forest(x::RmaUni; draw::Bool=true, kwargs...) = forest_trace(x; draw=draw, kwargs...)
# R: forest.rma() refuses location-scale fits (.chkclass(..., notav="rma.ls"))
forest(x::RmaLs; kwargs...) = throw(ArgumentError("Method not available for objects of class \"rma.ls\"."))
