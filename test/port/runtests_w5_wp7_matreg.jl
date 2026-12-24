# SPDX-License-Identifier: GPL-2.0-only
# PARITY-PLAN.md work package 7 (5 Dec 2026): the extractor methods of matreg fits against R metafor 5.3-4. Found by the new record lane
# planning/w5/jl-matreg-methods (coef, vcov, sigma, AIC, BIC each with its own R cases; 78 of 119 matched before these fixes):
#   * a fit made with V (a z-test fit): R's sigma(), AIC(), BIC(), logLik() give a warning and return NULL; the port stopped with an error;
#   * AIC(x, correct = TRUE) (AICc) and AIC(x, k = ) were not accepted;
#   * AIC(f1, f2) / BIC(f1, f2) (R: a data frame with df and the criterion) were not accepted;
#   * sigma() of a fit with a negative error variance (nearpd): R warns "NaNs produced"; the port was silent.
# Every expected value below was produced by R 4.6.0 with metafor 5.3-4 (arm64 macOS) with the call given in the comment, where
#   R <- matrix(c(1,.4,.3,.4,1,.2,.3,.2,1),3); V <- diag(c(.01,.012,.008))
#   t1 <- matreg(1,2:3,R=R,n=50); t2 <- matreg(1,2,R=R,n=50); z <- matreg(1,2:3,R=R,V=V)
# Run: julia --project=<environment with DataFrames, Distributions, JSON> test/port/runtests_w5_wp7_matreg.jl   (from the worktree root)

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

R = [1 0.4 0.3; 0.4 1 0.2; 0.3 0.2 1]
V = [0.01 0 0; 0 0.012 0; 0 0 0.008]
quiet(f) = with_logger(f, NullLogger())
t1 = quiet(() -> MP.matreg(1, [2, 3]; R=R, n=50)); t2 = quiet(() -> MP.matreg(1, [2]; R=R, n=50)); z = quiet(() -> MP.matreg(1, [2, 3]; R=R, V=V))
# the value and the texts of the warnings a call gives
function vw(f)
    lg = Test.TestLogger(min_level=Logging.Warn)
    v = with_logger(f, lg)
    return v, String[string(r.message) for r in lg.logs]
end
near(a, b) = isapprox(a, b; rtol=1e-12, atol=1e-14)

@testset "w5 wp7: coef, vcov, sigma, AIC, BIC, logLik of matreg fits as in R" begin

@testset "a fit made with n: the numbers" begin
    @test near(MP.matreg_coef(t1), [0.35416666666666674, 0.22916666666666666])                  # coef(t1)
    @test near(MP.matreg_vcov(t1), [0.0171350549768518531 -0.0034270109953703711; -0.0034270109953703711 0.0171350549768518531])   # vcov(t1)
    @test vw(() -> MP.matreg_sigma(t1)) == (MP.matreg_sigma(t1), String[])
    @test near(MP.matreg_sigma(t1), 0.89779339834458072)                                        # sigma(t1)
    @test near(MP.matreg_sigma(t1; REML=false), 0.87965428815340097)                            # sigma(t1, REML=FALSE)
    @test near(MP.matreg_AIC(t1), 135.07122301361579)                                           # AIC(t1)
    @test near(MP.matreg_AIC(t1; REML=true), 139.61064843174441)                                # AIC(t1, REML=TRUE)
    @test near(MP.matreg_BIC(t1), 140.80729202990022)                                           # BIC(t1)
    @test near(MP.matreg_BIC(t1; REML=true), 145.22425146446807)                                # BIC(t1, REML=TRUE)
    @test near(MP.logLik(t1), -64.535611506807896)                                              # logLik(t1)
    @test near(MP.logLik(t1; REML=true), -66.805324215872204)                                   # logLik(t1, REML=TRUE)
end

@testset "AIC: correct = TRUE (AICc) and k" begin
    @test near(MP.matreg_AIC(t1; correct=true), 135.59296214405057)                             # AIC(t1, correct=TRUE)
    @test near(MP.matreg_AIC(t1; correct=true, REML=true), 140.15610297719894)                  # AIC(t1, correct=TRUE, REML=TRUE)
    @test near(MP.matreg_AIC(t1; k=5), 135.07122301361579)                                      # AIC(t1, k=5): k is not used by R either
    @test near(MP.AIC(t1; correct=true), 135.59296214405057)                                    # the generic passes the arguments on
    @test near(MP.BIC(t1; REML=true), 145.22425146446807)
end

@testset "several fits: R's data frame with df and the criterion" begin
    a = MP.matreg_AIC(t1, t2; names=["t1", "t2"])                                               # AIC(t1, t2)
    @test a isa MP.ICTable && a.df == [3, 2] && a.crit == "AIC" && a.names == ["t1", "t2"]
    @test near(a.AIC, [135.07122301361579, 136.16604859735241])
    ac = MP.matreg_AIC(t1, t2; correct=true)                                                    # AIC(t1, t2, correct=TRUE)
    @test ac.crit == "AICc" && ac.df == [3, 2] && ac.names == ["1", "2"]
    @test near(ac.AICc, [135.59296214405057, 136.42136774628858])
    @test near(MP.matreg_AIC(t1, t2; REML=true).AIC, [139.61064843174441, 138.40448058207443])  # AIC(t1, t2, REML=TRUE)
    b = MP.matreg_BIC(t1, t2; names=["t1", "t2"])                                               # BIC(t1, t2)
    @test b isa MP.ICTable && b.df == [3, 2] && b.crit == "BIC" && near(b.BIC, [140.80729202990022, 139.99009460820869])
    @test near(MP.matreg_BIC(t1, t2; REML=true).BIC, [145.22425146446807, 142.18812117829569])  # BIC(t1, t2, REML=TRUE)
    @test near(MP.AIC(t1, t2).AIC, a.AIC) && near(MP.BIC(t1, t2).BIC, b.BIC)                    # the generics
    @test_throws ArgumentError MP.matreg_AIC(t1, t2; names=["only one"])
end

@testset "a fit made with V: R warns and returns NULL" begin
    @test near(MP.matreg_coef(z), [0.35416666666666674, 0.22916666666666666])                   # coef(z)
    @test near(MP.matreg_vcov(z), [0.0115891444830246923 -0.0043505256558641989; -0.0043505256558641989 0.0142801167052469171])    # vcov(z)
    @test vw(() -> MP.matreg_sigma(z)) == (nothing, ["Model does not contain a 'sigma' estimate."])                  # sigma(z)
    @test vw(() -> MP.matreg_sigma(z; REML=false)) == (nothing, ["Model does not contain a 'sigma' estimate."])      # sigma(z, REML=FALSE)
    @test vw(() -> MP.sigma(z)) == (nothing, ["Model does not contain a 'sigma' estimate."])
    @test vw(() -> MP.matreg_AIC(z)) == (nothing, ["Cannot compute AIC for this type of model object."])             # AIC(z)
    @test vw(() -> MP.matreg_AIC(z; correct=true)) == (nothing, ["Cannot compute AIC for this type of model object."])   # AIC(z, correct=TRUE)
    @test vw(() -> MP.matreg_BIC(z)) == (nothing, ["Cannot compute BIC for this type of model object."])             # BIC(z)
    @test vw(() -> MP.logLik(z)) == (nothing, ["Cannot compute log-likelihood for this type of model object."])     # logLik(z)
    @test vw(() -> MP.matreg_AIC(z, z)) == (nothing, ["Cannot compute AIC for this type of model object."])          # AIC(z, z)
    @test vw(() -> MP.matreg_BIC(z, z)) == (nothing, ["Cannot compute BIC for this type of model object."])          # BIC(z, z)
    # AIC(t1, z) and BIC(t1, z): R stops inside ifelse() / data.frame() ("replacement has length zero", "arguments imply differing number of
    # rows: 1, 0"). That is an R fault and is not copied: the port stops with a message that names the cause.
    @test_throws ArgumentError MP.matreg_AIC(t1, z)
    @test_throws ArgumentError MP.matreg_BIC(t1, z)
end

@testset "a negative error variance: R's sqrt() warning" begin
    # Rb <- matrix(c(1,.99,-.99,.99,1,.99,-.99,.99,1),3); nb <- matreg(1,2:3,R=Rb,n=100,nearpd=TRUE); nb$sigma2.reml is -197.01
    # sigma(nb), sigma(nb, REML=FALSE): NaN with the warning "NaNs produced"
    Rb = [1 0.99 -0.99; 0.99 1 0.99; -0.99 0.99 1]
    nb = quiet(() -> MP.matreg(1, [2, 3]; R=Rb, n=100, nearpd=true))
    @test nb.sigma2_reml < 0
    for reml in (true, false)
        v, w = vw(() -> MP.matreg_sigma(nb; REML=reml))
        @test isnan(v) && w == ["NaNs produced"]
    end
end

end
