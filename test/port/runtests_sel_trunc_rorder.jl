# SPDX-License-Identifier: GPL-2.0-only
# selmodel(type = "trunc") in R's arithmetic (22 December 2026). The likelihood of the truncation model was
# computed with Distributions' cdf and its own log density, which differ from R's pnorm and dnorm in the last bits.
# The 1e-3 finite-difference gradient of BFGS turns that into a different path, and on this fit (campaign case c00250,
# 9 studies, tau2 -> 0) the port stopped with "Optimizer (optim) did not achieve convergence (convergence = 1)" after 100
# iterations where R converges (convergence 0, counts 135 / 88). The "trunc" objective now uses R's pnorm, dnorm and
# log in R's operation order (the same machinery as the continuous types), and the fit equals R bit for bit.
# Reference: R 4.6.0, metafor 5.3-4, script test/port/sel_trunc_rorder_r_22dec.R (values written with sprintf("%a")).
using Test
using Metafor
const MT = Metafor
yi = [-0.2616, -0.7262, -0.3173, -0.4774, 0.0769, -0.4565, 0.0168, -0.4853, -0.8126]
vi = [0.0512, 0.0441, 0.0309, 0.0933, 0.1243, 0.0869, 0.1235, 0.0966, 0.0492]
const R_TRUNC = [
("c00250", "trunc", "greater", [-0x1.0e36d0e00c60ep-1], [0x1.ce2b2613e60d8p-20], [0x1.924392d4c76ep-4], [0x1.70ca64967ddd5p-4]),
("c00250_neg", "trunc", "less", [0x1.0e36d0e00c60ep-1], [0x1.ce2b2613e60d8p-20], [0x1.924392d4c76ep-4], [0x1.70ca64966cb92p-4]),
]
@testset "selmodel trunc equals R (R's arithmetic)" begin
    if !MT._selr_on()
        @test_skip false      # R's arithmetic is available on macOS arm64 only
    else
        for (id, ty, alt, b, t2, d, se) in R_TRUNC
            y = id == "c00250_neg" ? -yi : yi
            f = MT.rma_uni(y, vi; method="ML")
            s = MT.selmodel(f; type=ty, alternative=alt)
            @test s.beta == b
            @test [s.tau2] == t2
            @test s.delta == d
            @test s.se == se
        end
    end
end
