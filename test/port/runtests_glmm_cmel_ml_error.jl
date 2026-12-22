# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(model = "CM.EL", method = "ML") stops where R stops (22 December 2026; campaign case c03712).
# R's integrate() stops with "non-finite function value" when the integrand of the ML objective is not finite, and the
# nlminb() call is inside try(), so rma.glmm() stops with "Cannot fit ML model (set 'verbose=TRUE' to obtain further
# details)." The port's objective returned -Inf and went on, and reported the start values with se NaN.
# Reference: R 4.6.0, metafor 5.3-4, test/port/glmm_cmel_ml_error_r_22dec.R (the error text, three study orders agree).
using Test, Logging
using Metafor
const MG = Metafor
@testset "CM.EL ML stops where R stops" begin
    e = try
        with_logger(NullLogger()) do
            MG.rma_glmm(ai=[1.0, 9], bi=[4.0, 41], ci=[1.0, 0], di=[4.0, 5], measure="OR", model="CM.EL", method="ML",
                        mods=reshape([0.0, 1], 2, 1), intercept=false, add=0.1, to="none")
        end
        nothing
    catch err
        err
    end
    @test e isa ErrorException
    @test e !== nothing && e.msg == "Cannot fit ML model (set 'verbose=TRUE' to obtain further details)."
end
