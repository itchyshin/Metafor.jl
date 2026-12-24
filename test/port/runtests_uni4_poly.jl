# SPDX-License-Identifier: GPL-2.0-only
# poly(x, degree) in a formula with too few distinct values of x: R stops with "'degree' must be less than number of
# unique points" (u04515: two studies, poly(x1, 2)). The port fitted a model. The orthogonal polynomials are now computed
# as R does (outer powers, LINPACK qr(), qr.qy(), column norms), so the columns equal R's to the last bit and the
# fits that depend on them (u03900: EB, k = p) equal R's.
# R values: make_uni4.R -> oracle_uni4.json (R 4.6.0, metafor 5.3-4, macOS arm64).
include("uni4_common.jl")

@testset "poly(): too few unique points stops as R" begin
    uni4_check("u04515")
end

@testset "poly(): same columns as R" begin
    x = [0x1.f61p+9, 0x1.e42p+9, 0x1.031p+10]
    fit = rma_uni([0x1.08p+0, -0x1.7cp+0, -0x1p-1], [0x1.27p-2, 0x1.2cp-3, 0x1.5cp-3]; mods="~poly(x1, 2)", data=(x1=x,), method="FE")
    # R: model.matrix(rma.uni(..., mods = ~ poly(x1, 2))); the bits of the last three columns
    R = [0x1.a9b64dd0f190fp-6, -0x1.7081ce8f44508p-1, 0x1.63341c20bcc3fp-1, -0x1.a1d5a2e5085ecp-1, 0x1.8acacbcb39ca6p-2, 0x1.b8e079fed6f2bp-2]
    # bit for bit on macOS arm64, where R's values come from; elsewhere the BLAS and libm differ in the last bit
    if XF_ARM64_MAC
        @test vec(fit.X[:, 2:3]) == R
    else
        @test isapprox(vec(fit.X[:, 2:3]), R; rtol=1e-14)
    end
end
