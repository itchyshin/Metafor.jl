# SPDX-License-Identifier: GPL-2.0-only
# rma(yi, vi, mods = ~ x1 + x2 + x3 + x4, scale = ~ z1) when the weighted scale regression for the starting values is
# singular (u00198): R's .invcalc() uses qr.solve(), which stops with "singular matrix 'a' in solve" when the LINPACK
# rank (dqrdc2, tol 1e-7) of sqrt(W) X is below the number of columns. The port inverted the triangular factor anyway
# and fitted the model.
# R values: make_uni4.R -> oracle_uni4.json (R 4.6.0, metafor 5.3-4, macOS arm64).
include("uni4_common.jl")

@testset "location-scale fit with a singular weighted scale regression stops as R" begin
    J = uni4_check("u00198")
    @test occursin("singular matrix 'a' in solve", J["u00198"]["__error__"])
end
