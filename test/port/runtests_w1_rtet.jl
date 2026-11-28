# SPDX-License-Identifier: GPL-2.0-or-later
# Tetrachoric correlation (.rtet): the port reproduces R's computation (mvtnorm bivariate normal, optimize,
# optim Nelder-Mead, optimhess) step by step. Reference values: metafor:::.rtet() run in R (NaN = NA in R,
# e.g. singular Hessian for some tables with a zero cell). Run: julia --project=test/port test/port/runtests_w1_rtet.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const REF = [
    ((0, 30, 10, 42), -1.0, 281474976.7186311),
    ((0, 26, 9, 41), -1.0, 140737488.36081663),
    ((0, 28, 11, 33), -1.0, NaN),
    ((0, 25, 10, 49), -1.0, NaN),
    ((2, 0, 6, 43), 1.0, 225179981.3726345),
    ((2, 0, 10, 36), 1.0, 16084284.38354076),
    ((6, 0, 9, 48), 1.0, 7180.5756888374935),
    ((7, 28, 0, 35), 1.0, 9706033.6798545),
    ((5, 26, 0, 51), 1.0, 7036874.417779996),
    ((8, 22, 0, 43), 1.0, 1513306.3264055022),
    ((10, 28, 5, 0), -1.0, 281474976.710656),
    ((8, 24, 7, 0), -1.0, 26108.42933973345),
    ((4, 26, 6, 0), -1.0, 18288.283848395557),
    ((6, 36, 8, 0), -1.0, 235.7944081276623),
    ((7, 25, 10, 35), -0.007295066867401444, 0.04055021646782378),
    ((9, 23, 10, 46), 0.20940755166536748, 0.03394061297265532),
    ((4, 38, 16, 28), -0.5421070551093446, 0.02240407713668794),
    ((10, 25, 11, 35), 0.08926298114945373, 0.03536159186136988),
    ((10, 34, 11, 40), 0.02440408733579578, 0.03234988506188281),
    ((6, 32, 13, 46), -0.1423974144709396, 0.03391490543483575),
    ((10, 30, 10, 33), 0.03504960590453512, 0.03561375440216361),
    ((8, 34, 8, 32), -0.021629047978143925, 0.03952724462516578),
    ((6, 35, 6, 34), -0.009918421268682979, 0.04576722749053817),
    ((5, 38, 12, 42), -0.2609532502318062, 0.03298748694245296),
    ((8, 33, 2, 51), 0.5224800018837973, 0.032142215616207365),
    ((4, 45, 11, 36), -0.3971981186192326, 0.030460007128815313),
    ((7, 38, 11, 34), -0.19858695993868483, 0.03384657779292466),
]

@testset ".rtet vs R" begin
    with_logger(NullLogger()) do
        for (t, y, v) in REF
            yi, vi = MP._rtet(t...)
            @test (isnan(y) && isnan(yi)) || isapprox(yi, y; rtol = 1e-10)
            @test (isnan(v) && isnan(vi)) || (isinf(v) && isinf(vi)) || isapprox(vi, v; rtol = 1e-10)
        end
    end
    # R warns when the sampling variance cannot be estimated
    @test_logs (:warn, r"Could not estimate sampling variance") MP._rtet(0, 10, 3, 7)
end
