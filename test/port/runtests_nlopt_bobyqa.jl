# SPDX-License-Identifier: GPL-2.0-only
using Metafor, Test

@testset "NLopt BOBYQA with a fixed multivariate variance" begin
    # Pinned R 4.6.0 / metafor 5.3-4 / nloptr 2.2.1, Konstantopoulos data.
    data = load_dataset("dat.konstantopoulos2011")
    kwargs = (; random="~ 1 | district/school", data, sigma2=[0.05, NaN])
    fit = rma_mv(:yi, :vi; kwargs..., control=(optimizer="nloptr",))

    @test fit.sigma2[1] == 0.05
    @test isapprox(fit.sigma2[2], 0.033546679272255686; atol=1e-9, rtol=0)
    @test isapprox(Metafor.logLik(fit), -8.0773487124036301; atol=1e-10, rtol=0)
    @test_throws ErrorException("Optimizer (nloptr::nloptr) did not achieve convergence (status = 5).") begin
        rma_mv(:yi, :vi; kwargs..., control=(optimizer="nloptr", maxeval=5))
    end
end
