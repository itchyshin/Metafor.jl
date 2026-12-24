# SPDX-License-Identifier: GPL-2.0-only
# Default start values of the deltas of selmodel(type = "stepcon") and selmodel(type = "stepfun"):
# R uses seq(1, 0.5, length.out = deltas) and seq(1, 0.8, length.out = deltas). The port used Julia's range(), which
# differs from R's seq.default in the last bit of the inner points (to = 0.5: 4, 7, 8 and 10 to 15 deltas) and throws
# for one delta. Reference: R 4.6.0 on macOS arm64, values written with sprintf("%a") (adv22/fix-julia/seq.R of the
# evidence folder of 21 December 2026). The comparison is bitwise.
using Test
using Metafor
const MSQ = Metafor

# (to, n, seq(1, to, length.out = n))
const R_SEQ = [
(0.5, 1, [0x1p+0]),
(0.5, 2, [0x1p+0, 0x1p-1]),
(0.5, 3, [0x1p+0, 0x1.8p-1, 0x1p-1]),
(0.5, 4, [0x1p+0, 0x1.aaaaaaaaaaaabp-1, 0x1.5555555555556p-1, 0x1p-1]),
(0.5, 5, [0x1p+0, 0x1.cp-1, 0x1.8p-1, 0x1.4p-1, 0x1p-1]),
(0.5, 6, [0x1p+0, 0x1.ccccccccccccdp-1, 0x1.999999999999ap-1, 0x1.6666666666666p-1, 0x1.3333333333333p-1, 0x1p-1]),
(0.5, 7, [0x1p+0, 0x1.d555555555555p-1, 0x1.aaaaaaaaaaaabp-1, 0x1.8p-1, 0x1.5555555555556p-1, 0x1.2aaaaaaaaaaabp-1, 0x1p-1]),
(0.5, 8, [0x1p+0, 0x1.db6db6db6db6ep-1, 0x1.b6db6db6db6dcp-1, 0x1.9249249249249p-1, 0x1.6db6db6db6db7p-1, 0x1.4924924924925p-1, 0x1.2492492492492p-1, 0x1p-1]),
(0.5, 9, [0x1p+0, 0x1.ep-1, 0x1.cp-1, 0x1.ap-1, 0x1.8p-1, 0x1.6p-1, 0x1.4p-1, 0x1.2p-1, 0x1p-1]),
(0.5, 10, [0x1p+0, 0x1.e38e38e38e38ep-1, 0x1.c71c71c71c71cp-1, 0x1.aaaaaaaaaaaabp-1, 0x1.8e38e38e38e39p-1, 0x1.71c71c71c71c7p-1, 0x1.5555555555556p-1, 0x1.38e38e38e38e4p-1, 0x1.1c71c71c71c72p-1, 0x1p-1]),
(0.5, 11, [0x1p+0, 0x1.e666666666666p-1, 0x1.ccccccccccccdp-1, 0x1.b333333333333p-1, 0x1.999999999999ap-1, 0x1.8p-1, 0x1.6666666666666p-1, 0x1.4ccccccccccccp-1, 0x1.3333333333333p-1, 0x1.199999999999ap-1, 0x1p-1]),
(0.5, 12, [0x1p+0, 0x1.e8ba2e8ba2e8cp-1, 0x1.d1745d1745d17p-1, 0x1.ba2e8ba2e8ba3p-1, 0x1.a2e8ba2e8ba2ep-1, 0x1.8ba2e8ba2e8bap-1, 0x1.745d1745d1746p-1, 0x1.5d1745d1745d2p-1, 0x1.45d1745d1745dp-1, 0x1.2e8ba2e8ba2e8p-1, 0x1.1745d1745d174p-1, 0x1p-1]),
(0.5, 13, [0x1p+0, 0x1.eaaaaaaaaaaabp-1, 0x1.d555555555555p-1, 0x1.cp-1, 0x1.aaaaaaaaaaaabp-1, 0x1.9555555555556p-1, 0x1.8p-1, 0x1.6aaaaaaaaaaabp-1, 0x1.5555555555556p-1, 0x1.4p-1, 0x1.2aaaaaaaaaaabp-1, 0x1.1555555555556p-1, 0x1p-1]),
(0.5, 14, [0x1p+0, 0x1.ec4ec4ec4ec4fp-1, 0x1.d89d89d89d89ep-1, 0x1.c4ec4ec4ec4ecp-1, 0x1.b13b13b13b13bp-1, 0x1.9d89d89d89d8ap-1, 0x1.89d89d89d89d8p-1, 0x1.7627627627627p-1, 0x1.6276276276276p-1, 0x1.4ec4ec4ec4ec5p-1, 0x1.3b13b13b13b14p-1, 0x1.2762762762762p-1, 0x1.13b13b13b13b1p-1, 0x1p-1]),
(0.5, 15, [0x1p+0, 0x1.edb6db6db6db7p-1, 0x1.db6db6db6db6ep-1, 0x1.c924924924925p-1, 0x1.b6db6db6db6dcp-1, 0x1.a492492492492p-1, 0x1.9249249249249p-1, 0x1.8p-1, 0x1.6db6db6db6db7p-1, 0x1.5b6db6db6db6ep-1, 0x1.4924924924925p-1, 0x1.36db6db6db6dcp-1, 0x1.2492492492492p-1, 0x1.124924924924ap-1, 0x1p-1]),
(0.8, 1, [0x1p+0]),
(0.8, 2, [0x1p+0, 0x1.999999999999ap-1]),
(0.8, 3, [0x1p+0, 0x1.ccccccccccccdp-1, 0x1.999999999999ap-1]),
(0.8, 4, [0x1p+0, 0x1.ddddddddddddep-1, 0x1.bbbbbbbbbbbbcp-1, 0x1.999999999999ap-1]),
(0.8, 5, [0x1p+0, 0x1.e666666666666p-1, 0x1.ccccccccccccdp-1, 0x1.b333333333334p-1, 0x1.999999999999ap-1]),
(0.8, 6, [0x1p+0, 0x1.eb851eb851eb8p-1, 0x1.d70a3d70a3d71p-1, 0x1.c28f5c28f5c29p-1, 0x1.ae147ae147ae2p-1, 0x1.999999999999ap-1]),
(0.8, 7, [0x1p+0, 0x1.eeeeeeeeeeeefp-1, 0x1.ddddddddddddep-1, 0x1.ccccccccccccdp-1, 0x1.bbbbbbbbbbbbcp-1, 0x1.aaaaaaaaaaaabp-1, 0x1.999999999999ap-1]),
(0.8, 8, [0x1p+0, 0x1.f15f15f15f15fp-1, 0x1.e2be2be2be2bep-1, 0x1.d41d41d41d41ep-1, 0x1.c57c57c57c57dp-1, 0x1.b6db6db6db6dcp-1, 0x1.a83a83a83a83bp-1, 0x1.999999999999ap-1]),
(0.8, 9, [0x1p+0, 0x1.f333333333333p-1, 0x1.e666666666666p-1, 0x1.d99999999999ap-1, 0x1.ccccccccccccdp-1, 0x1.cp-1, 0x1.b333333333334p-1, 0x1.a666666666667p-1, 0x1.999999999999ap-1]),
(0.8, 10, [0x1p+0, 0x1.f49f49f49f49fp-1, 0x1.e93e93e93e93fp-1, 0x1.ddddddddddddep-1, 0x1.d27d27d27d27dp-1, 0x1.c71c71c71c71dp-1, 0x1.bbbbbbbbbbbbcp-1, 0x1.b05b05b05b05cp-1, 0x1.a4fa4fa4fa4fbp-1, 0x1.999999999999ap-1]),
(0.8, 11, [0x1p+0, 0x1.f5c28f5c28f5cp-1, 0x1.eb851eb851eb8p-1, 0x1.e147ae147ae15p-1, 0x1.d70a3d70a3d71p-1, 0x1.ccccccccccccdp-1, 0x1.c28f5c28f5c29p-1, 0x1.b851eb851eb85p-1, 0x1.ae147ae147ae2p-1, 0x1.a3d70a3d70a3ep-1, 0x1.999999999999ap-1]),
(0.8, 12, [0x1p+0, 0x1.f6b0df6b0df6bp-1, 0x1.ed61bed61bed6p-1, 0x1.e4129e4129e41p-1, 0x1.dac37dac37dacp-1, 0x1.d1745d1745d18p-1, 0x1.c8253c8253c82p-1, 0x1.bed61bed61beep-1, 0x1.b586fb586fb59p-1, 0x1.ac37dac37dac4p-1, 0x1.a2e8ba2e8ba2fp-1, 0x1.999999999999ap-1]),
(0.8, 13, [0x1p+0, 0x1.f777777777778p-1, 0x1.eeeeeeeeeeeefp-1, 0x1.e666666666666p-1, 0x1.ddddddddddddep-1, 0x1.d555555555556p-1, 0x1.ccccccccccccdp-1, 0x1.c444444444444p-1, 0x1.bbbbbbbbbbbbcp-1, 0x1.b333333333334p-1, 0x1.aaaaaaaaaaaabp-1, 0x1.a222222222222p-1, 0x1.999999999999ap-1]),
(0.8, 14, [0x1p+0, 0x1.f81f81f81f82p-1, 0x1.f03f03f03f03fp-1, 0x1.e85e85e85e85fp-1, 0x1.e07e07e07e07ep-1, 0x1.d89d89d89d89ep-1, 0x1.d0bd0bd0bd0bdp-1, 0x1.c8dc8dc8dc8ddp-1, 0x1.c0fc0fc0fc0fcp-1, 0x1.b91b91b91b91cp-1, 0x1.b13b13b13b13bp-1, 0x1.a95a95a95a95bp-1, 0x1.a17a17a17a17ap-1, 0x1.999999999999ap-1]),
(0.8, 15, [0x1p+0, 0x1.f8af8af8af8bp-1, 0x1.f15f15f15f15fp-1, 0x1.ea0ea0ea0ea0fp-1, 0x1.e2be2be2be2bep-1, 0x1.db6db6db6db6ep-1, 0x1.d41d41d41d41ep-1, 0x1.ccccccccccccdp-1, 0x1.c57c57c57c57dp-1, 0x1.be2be2be2be2cp-1, 0x1.b6db6db6db6dcp-1, 0x1.af8af8af8af8bp-1, 0x1.a83a83a83a83bp-1, 0x1.a0ea0ea0ea0eap-1, 0x1.999999999999ap-1]),
]

@testset "R's seq(1, to, length.out = n), bit for bit" begin
    @test length(R_SEQ) == 30
    for (to, n, r) in R_SEQ
        @test MSQ._r_seq_len(1.0, to, n) == r
    end
    @test MSQ._r_seq_len(2.0, 2.0, 5) == fill(2.0, 5)
end

@testset "default start of the deltas: stepcon (to 0.5) and stepfun (to 0.8)" begin
    yi = [0.1, 0.3, -0.2, 0.6]
    for (to, n, r) in R_SEQ
        steps = [i / n for i in 1:n]
        type = to == 0.5 ? "stepcon" : "stepfun"
        td = MSQ._sel_typedef(type, steps, true, false, yi, "greater")
        d = td isa Dict ? td : first(td)
        @test d[:init] == r
    end
end
