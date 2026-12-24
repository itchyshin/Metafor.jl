# SPDX-License-Identifier: GPL-2.0-only
# predict() of a location-scale fit without moderators (scale = ~ z1) and one NA in yi (u05212): R's predict.rma.ls has no
# int.only shortcut, it predicts the k.f rows and drops those with a missing yi, so four rows come back; the port kept five.
# R values: make_uni4.R -> oracle_uni4.json (R 4.6.0, metafor 5.3-4, macOS arm64).
# Off macOS arm64 the listed values are strict expected failures: the fit is degenerate and R's numbers are rounding
# noise or an unconverged end point that only R's order of arithmetic on that platform reproduces.
include("uni4_common.jl")
const XF = ["u05212|alpha", "u05212|se.alpha", "u05212|zval.alpha", "u05212|pval.alpha", "u05212|ci.lb.alpha", "u05212|ci.ub.alpha", "u05212|va", "u05212|QS", "u05212|QSp", "u05212#4:anova|QS", "u05212#4:anova|QSp"]

@testset "predict() of an intercept-only location-scale fit drops the NA row, as R" begin
    J = uni4_check("u05212"; xf=XF)
    @test length(J["u05212#1:predict"]["pred"]) == 4
end
