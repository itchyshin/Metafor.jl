# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(add = 0) when no study has a finite yi: R stops.
#
# With add = 0 a study without events (or with events only) has yi = -Inf or +Inf, which is recoded to NA. When that
# leaves no study, rma.glmm() stops in its check for redundant predictors, lm(yi ~ 0 + X.yi), with lm.fit()'s message
# "0 (non-NA) cases". The port fitted the model and returned NA or 0 for the heterogeneity statistics.
#
# R 4.6.0 with metafor 5.3-4 on macOS arm64 gives that message for each of the six calls below.
using Test, Logging
using Metafor

@testset "rma_glmm(add = 0): no study with a finite yi, against R" begin
    tab = (ai=[0, 5, 0, 4], bi=[20, 25, 30, 9], ci=[3, 0, 9, 0], di=[22, 28, 31, 12])
    calls = [
        () -> rma_glmm(; measure="OR", tab..., add=0),
        () -> rma_glmm(; measure="OR", tab..., add=0, method="FE"),
        () -> rma_glmm(; measure="OR", tab..., add=0, model="CM.AL"),
        () -> rma_glmm(; measure="OR", tab..., add=0, model="UM.RS"),
        () -> rma_glmm(; measure="PLO", xi=[0, 0, 5], ni=[10, 12, 5], add=0),
        () -> rma_glmm(; measure="IRLN", xi=[0, 0], ti=[10, 12], add=0),
    ]
    for f in calls
        msg = try
            with_logger(NullLogger()) do; f(); end
            "no error"
        catch e
            sprint(showerror, e)
        end
        @test occursin("0 (non-NA) cases", msg)
    end
end
