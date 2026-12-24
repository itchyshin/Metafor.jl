# SPDX-License-Identifier: GPL-2.0-only
# anova(fit, att = 1) of a location-scale fit with zero degrees of freedom for the scale part (u03515: k = 2, q = 2,
# test "knha"). pf() with a df of 0 is NaN with the warning "NaNs produced" in R; Distributions.FDist(1, 0) threw.
# R values: make_uni4.R -> oracle_uni4.json (R 4.6.0, metafor 5.3-4, macOS arm64).
# Off macOS arm64 the listed values are strict expected failures: the fit is degenerate and R's numbers are rounding
# noise or an unconverged end point that only R's order of arithmetic on that platform reproduces.
include("uni4_common.jl")
const XF = ["u03515|tau2", "u03515|I2", "u03515|alpha"]

@testset "anova(att =) of a location-scale fit with 0 df: NaN, as R" begin
    J = uni4_check("u03515"; xf=XF)
    @test !haskey(J["u03515#4:anova"], "__error__")
end
