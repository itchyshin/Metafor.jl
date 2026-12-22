# SPDX-License-Identifier: GPL-2.0-only
# regtest(model = "lm"): the lm() fit in R's order of arithmetic on macOS arm64 (R 4.6.0, metafor 5.3-4). R script: regtest_lm_ro22_r.R.
#
# R's lm.wfit calls LINPACK dqrdc2 / dqrsl with the BLAS of macOS (vecLib), whose dnrm2 and ddot return other last bits than the
# reference BLAS, and the column-norm update `1 - (|x|/qraux)^2` of the compiled Fortran is a fused multiply-add. The port used
# the reference BLAS: effects, qraux, qr and z value were a few units in the last place off (z value 2e-3 relative in a
# near-singular fit with a zero residual of 1e-16). Exact on macOS arm64; elsewhere R's values to 1e-6 (the near-singular fit to 1e-1).
using Test, Logging
using Metafor

@testset "regtest lm: R's arithmetic" begin
    on_mac = Sys.isapple() && Sys.ARCH === :aarch64
    chk(a, b; tol=1e-6) = on_mac ? (a == b) : isapprox(a, b; rtol=tol, atol=1e-12)
    quiet(f) = with_logger(f, NullLogger())
    # two studies, tiny variances: n = p = 2
    x = quiet(() -> rma([-0.90625, -1.125], [3.0517578125e-05, 4.57763671875e-05]; method="DL"))
    f = quiet(() -> regtest(x; model="lm", predictor="sei"))["fit"]
    @test all(chk.(f.effects, [0x1.d077fe9bb9b5ep+7, -0x1.90b410d07f024p+4]))
    @test chk(f.qr.qraux[2], 0x1.231ae47dca589p-3)
    @test all(chk.(f.coefficients, [0x1.12be28c3fe86p-4, -0x1.6061b127e4bb8p+7]))
    # collinear moderators (one dropped), near-singular weighted fit
    x1 = [-2, -1.375, 1.75, 1.1875]
    x = quiet(() -> rma([0.4990234375, 0.5009765625, 0.4990234375, 0.5009765625], [0.4375, 0.125, 0.4375, 0.125]; mods=hcat(x1, 2 .* x1), method="HSk"))
    r = quiet(() -> regtest(x; model="lm", predictor="sei")); f = r["fit"]
    @test all(chk.(f.effects, [-0x1.229778b635cecp+1, 0x1.17c4d1309a545p-15, 0x1.e2b2ccaf222f2p-9, -0x1.a16b7dfbd2414p-53]; tol=1e-1))
    @test all(chk.(f.qr.qraux, [0x1.5555555555555p+0, 0x1.58f6c479d090ep+0, 0x1.38823549552e3p+0]))
    @test chk(r["zval"], -0x1.2808e6630491ap+44; tol=1e-1)
    # six studies, a moderator that is sei or 1/sei, predictor vi or sei
    yi = [.5, .8, .1, .9, .4, .7]; vi = [.0625, .25, .125, .5, .0625, .1875]
    x = quiet(() -> rma(yi, vi; mods=reshape(sqrt.(vi), :, 1), method="DL"))
    r = quiet(() -> regtest(x; model="lm", predictor="vi")); f = r["fit"]
    @test all(chk.(f.effects, [-0x1.ab937b93532f2p+1, -0x1.9bf2f40ec9f02p-1, 0x1.a65d341b33d6ap-2, -0x1.076f38160ad67p+0, -0x1.9e5211dadfa5bp-3, 0x1.321db04117225p-1]))
    @test all(chk.(f.coefficients, [0x1.58ad6b042f376p-1, -0x1.def2f8e1674acp+0, 0x1.b1fbb4af0b6bfp+1]))
    @test chk(r["zval"], 0x1.2effa8e3ade63p-1)
    x = quiet(() -> rma(yi, vi; mods=reshape(1 ./ sqrt.(vi), :, 1), method="DL"))
    r = quiet(() -> regtest(x; model="lm", predictor="sei")); f = r["fit"]
    @test all(chk.(f.effects, [-0x1.ab937b93532f2p+1, -0x1.316922226ceffp-1, 0x1.a4d936b8ca73fp-1, -0x1.e65b812025e84p-1, -0x1.aaf32dc3b62d2p-3, 0x1.17495841a7419p-1]))
    @test chk(r["zval"], 0x1.46dbad5196f59p+0)
end
