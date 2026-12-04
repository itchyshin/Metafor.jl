# SPDX-License-Identifier: GPL-2.0-only
# rma_mv(): `missing` (R's NA) inside sigma2 / tau2 / rho / gamma2 / phi means "estimate this component";
# `nothing` (also inside a vector) and NaN mean the same. Before the fix a scalar `missing` threw a MethodError
# and `nothing` inside a vector threw `no method matching AbstractFloat(::Nothing)`.
# Reference numbers: R metafor 5.3-4, e.g. rma.mv(yi, vi, random=~1|district/school, sigma2=c(0,NA),
# data=dat.konstantopoulos2011). Run: julia --project=. test/port/runtests_rma_mv_na_components.jl (repository root)
using Test, Logging, Metafor

fit(yi, V; kw...) = with_logger(NullLogger()) do; rma_mv(yi, V; kw...); end

@testset "rma_mv: missing / nothing / NaN in sigma2 (konstantopoulos2011)" begin
    d = load_dataset("dat.konstantopoulos2011")
    f(sg) = fit(:yi, :vi; random="~ 1 | district/school", data=d, sigma2=sg)
    for sg in ([0.0, NaN], [0.0, missing], [0.0, nothing], Any[0.0, missing])
        r = f(sg)
        @test r.sigma2 ≈ [0.0, 0.08843848] atol = 1e-6
        @test r.beta[1] ≈ 0.1279320583 atol = 1e-6
        @test Metafor.logLik(r) ≈ -16.84549945 atol = 1e-6
    end
    for sg in ([NaN, 0.0], [missing, 0.0])
        r = f(sg)
        @test r.sigma2 ≈ [0.08284513, 0.0] atol = 1e-6
        @test r.beta[1] ≈ 0.1960299203 atol = 1e-6
        @test Metafor.logLik(r) ≈ -32.21647619 atol = 1e-6
    end
    r = f([0.05, missing])
    @test r.sigma2 ≈ [0.05, 0.03354652] atol = 1e-6
    @test Metafor.logLik(r) ≈ -8.07734871 atol = 1e-6
    # all components free: scalar NA/NaN, nothing, [nothing, nothing]
    for sg in (missing, NaN, nothing, [nothing, nothing], [missing, missing])
        r = f(sg)
        @test r.sigma2 ≈ [0.06506194, 0.03273652] atol = 1e-6
        @test r.beta[1] ≈ 0.1847131637 atol = 1e-6
        @test Metafor.logLik(r) ≈ -7.95872403 atol = 1e-6
    end
end

@testset "rma_mv: missing / nothing in tau2, rho, gamma2, phi (berkey1998)" begin
    d = load_dataset("dat.berkey1998")
    d.grp = [t in (1.0, 2.0, 3.0) ? "A" : "B" for t in d.trial]
    V = Metafor.vcalc(:v1i, cluster=:author, rho=0.5, obs=:outcome, data=d)
    g(; kw...) = fit(:yi, V; mods="~ 0 + outcome", random="~ outcome | trial", struct_="UN", data=d, kw...)
    # R: tau2 = c(NA, .02), rho = NA
    for (t, r_) in (([missing, 0.02], missing), ([NaN, 0.02], NaN), ([nothing, 0.02], nothing))
        r = g(tau2=t, rho=r_)
        @test r.tau2 ≈ [0.03284565, 0.02] atol = 1e-6
        @test r.rho ≈ [0.53546058] atol = 1e-6
        @test r.beta ≈ [-0.34965411, 0.35984044] atol = 1e-6
        @test Metafor.logLik(r) ≈ 3.71386982 atol = 1e-6
    end
    r = g(tau2=[0.02, missing])      # R: tau2 = c(.02, NA)
    @test r.tau2 ≈ [0.02, 0.01017829] atol = 1e-6
    @test r.rho ≈ [0.41814389] atol = 1e-6
    @test Metafor.logLik(r) ≈ 3.65213169 atol = 1e-6
    r = g(rho=0.5)                   # R: rho = .5
    @test r.rho ≈ [0.5]
    @test Metafor.logLik(r) ≈ 3.84155695 atol = 1e-6

    h(; kw...) = fit(:yi, V; mods="~ 0 + outcome", random=["~ outcome | trial", "~ outcome | grp"],
                     struct_=["CS", "CS"], data=d, kw...)
    r = h(gamma2=missing, phi=0.3)   # R: gamma2 = NA, phi = .3
    @test r.phi ≈ [0.3]
    @test r.gamma2[1] ≈ 0.0 atol = 1e-5
    @test r.tau2 ≈ [0.02366309] atol = 1e-5
    @test Metafor.logLik(r) ≈ 3.51378980 atol = 1e-6
    r = h(gamma2=nothing, phi=0.3)
    @test r.phi ≈ [0.3]
    @test Metafor.logLik(r) ≈ 3.51378980 atol = 1e-6
    r = h(gamma2=0.0, phi=missing)   # R: gamma2 = 0, phi = NA
    @test r.gamma2 ≈ [0.0]
    @test Metafor.logLik(r) ≈ 3.51378980 atol = 1e-6
    r = h(gamma2=0.01)               # R: gamma2 = .01
    @test r.gamma2 ≈ [0.01]
    @test r.tau2 ≈ [0.02626527] atol = 1e-5
    @test r.rho ≈ [0.49860108] atol = 1e-5
    @test Metafor.logLik(r) ≈ 3.14233082 atol = 1e-6
    r = h(tau2=0.02, rho=missing, gamma2=missing)   # R: tau2=.02, rho=NA, gamma2=NA
    @test r.tau2 ≈ [0.02]
    @test r.rho ≈ [0.39608602] atol = 1e-4
    @test Metafor.logLik(r) ≈ 3.47302221 atol = 1e-6
end
