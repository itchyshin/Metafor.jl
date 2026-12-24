# SPDX-License-Identifier: GPL-2.0-only
# selmodel(type = "stepfun") in R's arithmetic (22 December 2026; campaign case c03220). The step-function likelihood
# was computed with Distributions' cdf and quantile, so the standard errors differed from R's by 1e-5 to 5e-4 (relative)
# where R's arithmetic is available. The stepfun objective now uses R's pnorm and qnorm (the code of type "stepcon"),
# and the fit equals R bit for bit.
# Reference: R 4.6.0, metafor 5.3-4, test/port/sel_stepfun_rorder_r_22dec.R (sprintf("%a")).
using Test, Logging
using Metafor
const MS = Metafor
yi = [0.6103, 0.3637, -0.6205, 0.1650, -0.1895, 0.2933, -0.1462, 0.7855, 0.8638, 0.1207]
vi = [0.1025, 0.1329, 0.1434, NaN, 0.1165, 0.0412, 0.1980, 0.1802, 0.1673, 0.1851]
@testset "selmodel stepfun equals R (R's arithmetic)" begin
    if !MS._selr_on()
        @test_skip false      # macOS arm64 only
    else
        f = with_logger(NullLogger()) do; MS.rma_uni(yi, vi; method="ML"); end
        s = with_logger(NullLogger()) do; MS.selmodel(f; type="stepfun", alternative="less", steps=[0.5, 1.0]); end
        @test s.beta == [0x1.4db61badef12ep-2]
        @test [s.tau2] == [0x1.dc87d310ad86ep-14]
        @test s.delta == [0x1p+0, 0x1.c293c89bfdde9p-2]
        @test s.se == [0x1.308b4b55b6a1fp-3]
        @test s.se_delta[2] == 0x1.94f9622f2b65fp-1
    end
end
