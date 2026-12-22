# SPDX-License-Identifier: GPL-2.0-only
# predict() of a location-scale fit without moderators (scale = ~ z1) and one NA in yi (u05212): R's predict.rma.ls has no
# int.only shortcut, it predicts the k.f rows and drops those with a missing yi, so four rows come back; the port kept five.
# R values: make_uni4.R -> oracle_uni4.json (R 4.6.0, metafor 5.3-4, macOS arm64).
include("uni4_common.jl")

@testset "predict() of an intercept-only location-scale fit drops the NA row, as R" begin
    J = uni4_check("u05212")
    @test length(J["u05212#1:predict"]["pred"]) == 4
end
