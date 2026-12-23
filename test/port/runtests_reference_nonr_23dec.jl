# SPDX-License-Identifier: GPL-2.0-only
# Values that do not come from R: published SAS output and two identities of the cluster-robust estimators.
using Test, Logging, Statistics, LinearAlgebra
isdefined(Main, :Metafor) || @eval using Metafor

const M_NONR = Main.Metafor
const Y = [.9, -.2, .4, 1.1, .3, .6, -.1, .8, .2, .5, 1.0, .0, .7, .45, -.3, .35, .15, .95, .25, .65]
const V = [.05, .2, .11, .3, .07, .15, .09, .25, .13, .4, .06, .18, .08, .22, .1, .12, .35, .14, .16, .19]
const MOD = [.1, -1.2, .5, 1.4, -.3, .8, -.9, .2, 0, 1.1, 1.6, -.6, .4, -.1, -1.5, .7, .3, 1.2, -.4, .9]
const CL = reduce(vcat, [fill(j, m) for (j, m) in enumerate([2, 4, 3, 5, 2, 4])])

# Source: van Houwelingen, Arends and Stijnen (2002), Statistics in Medicine 21, 589-624, output of SAS PROC MIXED for
# the 13 BCG trials (log odds ratios, maximum likelihood), printed to 8 decimals
@testset "BCG log odds ratios, ML, as SAS PROC MIXED" begin
    B = M_NONR.load_dataset("dat.bcg")
    E = M_NONR.escalc("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=B)
    f = M_NONR.rma_uni(E.yi, E.vi; method="ML")
    @test f.tau2 ≈ 0.30245716 atol = 1e-5
    @test f.beta[1] ≈ -0.74197023 atol = 1e-5
    @test f.se[1] ≈ 0.17795376 atol = 1e-5
end

# Source: Bell and McCaffrey (2002), Survey Methodology 28, 169-181: with the weights of the fit kept fixed, CR3 is the
# sum over clusters of the outer product of the change of the estimates when the cluster is left out
@testset "CR3 is the leave-one-cluster-out sum" begin
    f = M_NONR.rma_uni(Y, V; mods=reshape(MOD, :, 1))
    r = M_NONR.robust(f; cluster=CL, clubSandwich=true, vcov="CR3")
    X = hcat(ones(20), MOD)
    w = 1 ./ (V .+ f.tau2)
    coef_(keep) = (X[keep, :]' * (w[keep] .* X[keep, :])) \ (X[keep, :]' * (w[keep] .* Y[keep]))
    change = [coef_(CL .!= j) .- coef_(trues(20)) for j in 1:6]
    @test r["vb"] ≈ sum(c * c' for c in change) rtol = 1e-10
end

# Derivation: with equal variances, m clusters of one size and an intercept only, the estimate is the mean of the m
# cluster means, and the unbiased (CR2) variance is that of a mean of m values: var(means) / m, with m - 1 degrees of freedom
@testset "CR2 with equal weights and cluster sizes" begin
    f = M_NONR.rma_uni(Y[1:18], fill(.1, 18))
    r = M_NONR.robust(f; cluster=repeat(1:6, inner=3), clubSandwich=true)
    means = [mean(Y[3j-2:3j]) for j in 1:6]
    @test r["se"][1] ≈ std(means) / sqrt(6) rtol = 1e-10
    @test only(r["dfs"]) ≈ 5 rtol = 1e-10
end
