# SPDX-License-Identifier: GPL-2.0-only
# Phase 2 fix lane 4 (4 Dec 2026): remaining numeric differences from R metafor 5.3-4 in the FITS record.
# Expected values come from R 5.3-4 (R 4.6.0, arm64); the R call is in the comment above each testset.
# Run: julia --project=<environment with DataFrames, Distributions, JSON> test/port/runtests_w5_jlfix4.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
quiet(f) = with_logger(f, NullLogger())

be = MP.load_dataset("dat.berkey1998")
kb = length(be.yi)
VB = zeros(kb, kb)
for i in 1:2:kb     # V <- bldiag(lapply(split(dat[c("v1i", "v2i")], dat$trial), as.matrix))
    VB[i, i] = be.v1i[i]; VB[i, i + 1] = be.v2i[i]; VB[i + 1, i] = be.v1i[i + 1]; VB[i + 1, i + 1] = be.v2i[i + 1]
end
dbe = (trial=Float64.(be.trial), outcome=String.(be.outcome), yi=Float64.(be.yi))
fit_un() = quiet(() -> MP.rma_mv(dbe.yi, VB; data=dbe, random=["~ outcome | trial"], struct_="UN", mods="~ outcome - 1", method="REML"))

# x <- rma.mv(yi, V, random = ~ outcome | trial, struct = "UN", mods = ~ outcome - 1, data = dat.berkey1998, method = "REML")
# confint(x); confint(x, level = 90)
# In R the refit with tau^2.2 fixed at the upper search bound 10 stops ("Optimizer (nlminb) did not achieve convergence
# (convergence = 1)."), so confint() shortens the interval to (estimate, 9.0012) before uniroot(). The port's nlminb
# returns the same code there; the refits inside confint() must stop as R's do instead of using the fallback optimizer.
@testset "confint(rma.mv, struct = UN): refits that R's nlminb gives up on shorten the search interval" begin
    x = fit_un()
    ci = quiet(() -> MP.confint(x))
    el(l, i) = Float64.(vec(l[Symbol(string(i))].random))     # R: c(l[[i]]$random), column-major (estimate, ci.lb, ci.ub by row)
    @test el(ci, 1) ≈ [0.0326513204957968, 0.18069676393283, 0.00948949767974992, 0.0974140527837227, 0.206777604073748, 0.454728055076601] rtol = 1e-6
    @test el(ci, 2) ≈ [0.0117330230408938, 0.10831907976388, 9.59730956700669e-05, 0.00979658591908768, 0.11144201794677, 0.333829324575853] rtol = 1e-6
    # these two limits rest on a refit where nlminb gives up: 4e-5 off with Julia 1.10 on x86-64 Linux only (xfail_off_arm64_mac.jl)
    xf_test(xf_list(String[], ["ci3", "ci90-3"]), "ci3", isapprox(el(ci, 3), [0.608798575579503, -0.59961861497333, 1.0]; rtol=1e-6))
    ci90 = quiet(() -> MP.confint(x; level=90))
    @test el(ci90, 2) ≈ [0.0117330230408938, 0.10831907976388, 0.000541978965812489, 0.0232804417014044, 0.0755744680711838, 0.274908108412945] rtol = 1e-6
    xf_test(xf_list(String[], ["ci3", "ci90-3"]), "ci90-3", isapprox(el(ci90, 3), [0.608798575579503, -0.432621998059713, 1.0]; rtol=1e-6))
end

# rma.mv(yi, V, ..., tau2 = c(NA, 10)): R stops; the port keeps its documented fallback for a direct fit (COMPATIBILITY.md)
@testset "direct fit at the same point keeps the documented fallback" begin
    x = quiet(() -> MP.rma_mv(dbe.yi, VB; data=dbe, random=["~ outcome | trial"], struct_="UN", mods="~ outcome - 1", method="REML", tau2=[NaN, 10.0]))
    @test x.tau2[2] == 10.0
    @test isfinite(MP.logLik(x)[1])
end

# profile(x, tau2 = 2, xlim = c(9, 10), steps = 5, progbar = FALSE, plot = FALSE): R's refits stop at 9.25, 9.5, 9.75 and 10
# (nlminb does not converge), so profile.rma.mv() holds NA there; ll at 9 is -6.53323879818606
@testset "profile(rma.mv): NA where R's refit stops" begin
    x = fit_un()
    p = quiet(() -> MP.profile(x; tau2=2, xlim=[9.0, 10.0], steps=5))
    ll = Float64.(p.ll)
    @test ll[1] ≈ -6.53323879818606 rtol = 1e-6
    @test all(isnan, ll[2:5])
end

# d <- dat.konstantopoulos2011; d$year <- d$year - 1976
# rma.mv(yi, vi, random = ~ year | district, struct = "GEN", data = d, method = "REML")
# R: logLik -31.8684730215, beta 0.149123766872, se 0.073027507666, tau2 0.0757473958334 0.000794228177908.
# (With the raw year, 1976 to 2000, the fit is ill-conditioned: R itself moves from logLik -31.8685 to -32.2046 when one
# yi is changed by 1e-12, and so does the port; see planning/w5/FIXES-julia-4.md. This is the well-conditioned form of
# the same model. R's own results for equivalent codings of year agree to about 3e-6 in beta, hence the tolerances.)
@testset "rma.mv struct = GEN random slope, year measured from 1976" begin
    k = MP.load_dataset("dat.konstantopoulos2011")
    dk = (yi=Float64.(k.yi), vi=Float64.(k.vi), year=Float64.(k.year) .- 1976, district=k.district)
    x = quiet(() -> MP.rma_mv(dk.yi, dk.vi; data=dk, random=["~ year | district"], struct_="GEN", method="REML"))
    @test MP.logLik(x)[1] ≈ -31.8684730215 rtol = 1e-9
    @test x.beta[1] ≈ 0.149123766872 rtol = 1e-5
    @test x.se[1] ≈ 0.073027507666 rtol = 1e-5
    @test x.tau2 ≈ [0.0757473958334, 0.000794228177908] rtol = 1e-5
end

d = MP.load_dataset("dat.bcg")
es = MP.escalc("OR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg)
dbcg = (yi=Float64.(es.yi), vi=Float64.(es.vi), ablat=Float64.(d.ablat), year=Float64.(d.year))

# x <- rma(yi, vi, mods = ~ ablat + year, data = d, method = "REML"); set.seed(5); p <- permutest(x, iter = 300, btt = 3)
# p$pval 0.706666666666667 0.0133333333333333 0.703333333333333; p$QMp 0.703333333333333; colnames(p$zval.perm) intrcpt ablat year
@testset "permutest(btt=): the coefficient names of the fit are kept" begin
    x = quiet(() -> MP.rma_uni(dbcg.yi, dbcg.vi; data=dbcg, method="REML", mods="~ ablat + year"))
    MP.set_seed(5); p = quiet(() -> MP.permutest(x; iter=300, btt=3))
    @test p.pval ≈ [0.706666666666667, 0.0133333333333333, 0.703333333333333] atol = 1e-10
    @test p.QMp ≈ 0.703333333333333 atol = 1e-10
    @test getfield(p, :coefnames) == ["intrcpt", "ablat", "year"]
end

# x <- rma(yi, vi, mods = ~ ablat, data = d, method = "REML"); set.seed(11); print(permutest(x, iter = 300))
@testset "print(permutest) shows the coefficient names" begin
    x = quiet(() -> MP.rma_uni(dbcg.yi, dbcg.vi; data=dbcg, method="REML", mods="~ ablat"))
    MP.set_seed(11); p = quiet(() -> MP.permutest(x; iter=300))
    txt = MP.rtext_permutest(p)
    @test occursin("\n         estimate      se     zval    pval¹    ci.lb    ci.ub", txt)
    @test occursin("\nintrcpt    0.3010  0.2146   1.4025  0.5500   -0.1197   0.7217", txt)
    @test occursin("\nablat     -0.0315  0.0063  -5.0242  0.0033   -0.0438  -0.0192  **", txt)
end

# x <- rma(yi, vi, mods = ~ ablat, scale = ~ ablat, data = d, method = "REML"); set.seed(3); p <- permutest(x, iter = 200)
# p$pval 0.59 0.035; p$QM.perm[98:101] 0.1659032602 0.4582253706 3.642672464 0.7962772269
# In R the refit of draw 100 stops (nlminb, convergence = 1) and the draw is repeated; the port's nlminb stops at the same
# draw when the inputs are R's to the last bit (yi from escalc, not the 15-digit copy of the FITS record).
# x <- rma(yi, vi, scale = ~ ablat, data = d, method = "REML"); set.seed(3); permutest(x, iter = 200): pval 0.03, pval.alpha 0.88 0.87
@testset "permutest(rma.ls): same draws as R, including the refits that stop" begin
    g(p, k) = haskey(p, k) ? p[k] : p[Symbol(k)]
    x = quiet(() -> MP.rma_uni(dbcg.yi, dbcg.vi; data=dbcg, method="REML", mods="~ ablat", scale="~ ablat"))
    MP.set_seed(3); p = quiet(() -> MP.permutest(x; iter=200))
    @test g(p, "pval") ≈ [0.59, 0.035] atol = 1e-12
    @test g(p, "QM.perm")[98:101] ≈ [0.1659032602, 0.4582253706, 3.642672464, 0.7962772269] rtol = 1e-6
    x = quiet(() -> MP.rma_uni(dbcg.yi, dbcg.vi; data=dbcg, method="REML", scale="~ ablat"))
    MP.set_seed(3); p = quiet(() -> MP.permutest(x; iter=200))
    @test g(p, "pval") ≈ [0.03] atol = 1e-12
    @test g(p, "pval.alpha") ≈ [0.88, 0.87] atol = 1e-12
end
