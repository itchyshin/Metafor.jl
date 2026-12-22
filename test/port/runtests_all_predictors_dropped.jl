# SPDX-License-Identifier: GPL-2.0-only
# rma_mv() and rma_glmm() when every predictor is redundant and no intercept is in the model: R stops.
#
# After the warning "Redundant predictors dropped from the model." no column is left; eigen() of the 0 x 0 cross-product
# stops with the message "0 x 0 matrix" (R 4.6.0, metafor 5.3-4, macOS arm64, for rma.mv() and for rma.glmm() with
# models UM.FS, UM.RS, CM.AL and CM.EL). The port of rma_mv() aborted the whole process in a BLAS call (cblas_dsyrk
# of a 0 x 0 matrix) and rma_glmm() returned a fit without coefficients.
using Test, Logging
using Metafor

@testset "every predictor dropped: stop as R" begin
    yi = [0.3, 0.5, -0.2, 0.8, 0.1]; vi = [0.04, 0.05, 0.03, 0.06, 0.02]
    z = zeros(5, 1)
    msg(f) = try
        with_logger(NullLogger()) do; f(); end
        "no error"
    catch e
        sprint(showerror, e)
    end
    @test msg(() -> rma_mv(yi, vi; mods=z, intercept=false, random="~ 1 | id", data=(id=collect(1:5),))) == "0 x 0 matrix"
    tab = (ai=[4, 6, 3, 9, 5], bi=[96, 94, 97, 91, 95], ci=[8, 9, 7, 12, 10], di=[92, 91, 93, 88, 90])
    for m in ("UM.FS", "UM.RS", "CM.AL", "CM.EL")
        @test msg(() -> rma_glmm(; measure="OR", tab..., mods=z, intercept=false, model=m)) == "0 x 0 matrix"
    end
    # a model matrix with no columns at all is given an intercept, with a warning, as before
    fit = with_logger(NullLogger()) do
        rma_mv(yi, vi; mods=zeros(5, 0), random="~ 1 | id", data=(id=collect(1:5),))
    end
    @test length(coef(fit)) == 1
end
