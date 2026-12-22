# SPDX-License-Identifier: GPL-2.0-only
# predict() of an FE, EE or CE fit, and of a scale (location-scale) prediction: R's list has no pi.lb and pi.ub
# (names(predict(rma(yi, vi, method = "FE"))) is pred se ci.lb ci.ub slab digits method transf pred.type pi.dist pi.se
# without pi.lb, pi.ub, cr.lb, cr.ub; R 4.6.0, metafor 5.3-4, macOS arm64, see make_uni4_pred_fe_nopi.R).
# The port listed them (propertynames) but returned values from p.pi_lb.
using Test, Logging
using Metafor

@testset "predict() of FE/EE/CE has no pi.lb and pi.ub, as R" begin
    yi = [0.1, 0.4, -0.2, 0.3]; vi = [0.04, 0.05, 0.03, 0.06]
    for m in ("FE", "EE", "CE")
        p = predict(rma_uni(yi, vi; method=m))
        @test p.pi_lb === nothing && p.pi_ub === nothing
        @test !(:pi_lb in propertynames(p))
        @test length(p.pred) == 1 && length(p.ci_lb) == 1   # intercept-only: one row
    end
    p = predict(rma_uni(yi, vi; method="REML"))
    @test length(p.pi_lb) == 1 && length(p.pi_ub) == 1
end
