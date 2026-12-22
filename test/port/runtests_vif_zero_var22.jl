# SPDX-License-Identifier: GPL-2.0-only
# vif(): a coefficient with variance 0 gives 1 as in R (R 4.6.0, metafor 5.3-4). Values: vif_zero_var22_r.R.
#
# R's cov2cor() sets the diagonal to 1 after scaling, so the correlation matrix of a model whose only coefficient besides
# the intercept has variance 0 is [1], and the VIF is 1. The port returned NaN. Names: x1 for a named model matrix column, "" for an unnamed one.
using Test, Logging
using Metafor

@testset "vif: zero variance gives 1" begin
    yi = fill(.5, 5); vi = fill(.125, 5); x1 = [0.0, 1, 0, 0, 1]; x2 = zeros(5)
    for (mods, nm) in (((x1=x1, x2=x2), "x1"), (hcat(x1, x2), ""))
        r = with_logger(NullLogger()) do; rma(yi, vi; mods=mods, method="HS", test="knha"); end
        v = vif(r)
        @test v["vifs"] == [0x1p+0]
        @test v["names"] == [nm]
        @test v["vif"][1]["coefname"] == nm
        @test v["vif"][1]["sif"] == 1.0
    end
    # cov2cor as R: the diagonal is 1, the off-diagonal is (Is * V) * Is
    @test Metafor._diag_cov2cor(zeros(1, 1)) == [1.0;;]
    c = Metafor._diag_cov2cor([4.0 1.5; 1.5 0.0])
    @test c[1, 1] == 1 && c[2, 2] == 1 && isnan(c[1, 2]) && isnan(c[2, 1])
    @test Metafor._diag_cov2cor([4.0 .3; .3 9.0])[1, 2] == 0x1.9999999999999p-5
end
