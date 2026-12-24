# SPDX-License-Identifier: GPL-2.0-only
# L5 adapter (16 Dec 2026): lets the frozen text-formula-utils comparison runner read the EmmGrid that emmprep() returns.
# The runner (run-jl-w2-text-formula-utils-r2.jl) requires a named tuple with the arguments that emmprep() hands to emmeans::qdrg
# (formula, bhat, V, names, df, sigma, tran, data). Since 6 Dec 2026 emmprep() returns an EmmGrid, which keeps exactly those arguments in
# g.call (R: g@model.info$call) and the transformation in g.tran (R: g@misc$tran). This file only re-exposes them; it computes nothing,
# and it touches no port code, no oracle value and no tolerance.
# Mapping to what the R oracle script (make-jl-w2-text-formula-utils-r2.R, emm_run) records:
#   R CAP$formula  -> g.call.formula   (formula as extracted from the fit, not expanded)
#   R names(CAP$coef) -> g.names ; R CAP$coef -> g.call.coef ; R CAP$vcov -> g.call.vcov ; R CAP$df, CAP$sigma -> g.call.df, g.call.sigma
#   R nrow(CAP$data) -> nrow of g.call.data (the runner's nrowof reads a NamedTuple of columns)
#   R out@misc$tran -> g.tran
emm_qdrg_view(g) = (formula = g.call.formula, bhat = g.call.coef, V = g.call.vcov, names = g.names,
                    df = g.call.df, sigma = g.call.sigma, tran = g.tran, data = g.call.data)
emm_adapt(v) = v isa Metafor.EmmGrid ? emm_qdrg_view(v) : v
