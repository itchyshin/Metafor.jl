# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(model = "CM.EL", method = "ML") where the port's stand-in minimiser stalls (22 December 2026).
# The ML fit minimises with a stand-in BFGS (it serves the Hessian), and R's own nlminb() call on R's objective runs
# beside it. When the stand-in stalled the port ran nlminb again on a different objective and stopped with
# "Cannot fit ML model. Optimizer (nlminb) did not achieve convergence (convergence = 1)", where R fits (campaign cases
# c00297 and, with R's density, c01602: R itself stops on that one for some study orders, so it is not tested). Now R's converged nlminb() end point is the fit when the stand-in stalls.
# Reference: R 4.6.0, metafor 5.3-4, test/port/glmm_cmel_ml_stall_r_22dec.R (sprintf("%a")). The default density of R
# (BiasedUrn) is not translated, so the comparison has R's own noise level (1e-9 of the end point), not a bit match.
using Test, Logging
using Metafor
const MG = Metafor
const R_STALL = [
("c00297", [0x1.108054efca262p+0], [0x1.cc204d199c22fp-18], [0x1.46160c900bcfap-1]),
]
const DATA = Dict(
 "c00297" => ([2., 9], [3., 11], [40., 2], [160., 8]))
@testset "CM.EL ML fits where R fits" begin
    for (id, b, t2, se) in R_STALL
        ai, bi, ci, di = DATA[id]
        r = with_logger(NullLogger()) do
            MG.rma_glmm(ai=ai, bi=bi, ci=ci, di=di, measure="OR", model="CM.EL", method="ML")
        end
        @test isapprox(r.beta, b; rtol=1e-6)
        @test isapprox(r.tau2, t2[1]; atol=1e-8)
        @test isapprox(r.se, se; rtol=1e-3)
    end
end
