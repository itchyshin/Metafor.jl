# SPDX-License-Identifier: GPL-2.0-only
# J25 (11 December 2026): coef(summary(x)) for rma.ls, rma.mh and rma.peto fits (the port had no method; R returns data frames).
# R 4.6.0 / metafor 5.3-4, dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg):
#   x <- rma(yi, vi, mods = ~ ablat, scale = ~ year, data = dat); coef(summary(x)): list(beta = <2 x 6 data frame>, alpha = <2 x 6>)
#   same with test = "t": columns estimate, se, tval, df, pval, ci.lb, ci.ub
#   coef(summary(rma.mh(ai, bi, ci, di, data = dat.bcg))), coef(summary(rma.peto(...))): one row "intrcpt"
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j25_coef_summary_x.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
col(t, n) = Float64.(t.columns[findfirst(==(n), t.names)])

b = MP.load_dataset("dat.bcg"); e = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
dat = (ablat=Float64.(b.ablat), year=Float64.(b.year))

@testset "coef(summary(rma.ls))" begin
    x = quiet(() -> MP.rma_uni(e.yi, e.vi; mods="~ ablat", scale="~ year", data=dat))
    cs = MP.coef(MP.summary(x))
    @test collect(keys(cs)) == [:beta, :alpha]
    @test cs.beta.rownames == ["intrcpt", "ablat"]
    @test cs.beta.names == ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"]
    @test col(cs.beta, "estimate") ≈ [0.2053617441561, -0.0275381742675] rtol = 1e-6
    @test col(cs.beta, "se") ≈ [0.28885021321386, 0.00792269364401] rtol = 1e-6
    @test col(cs.beta, "zval") ≈ [0.710962757725, -3.475860042668] rtol = 1e-6
    @test col(cs.beta, "pval") ≈ [0.477107314407405, 0.000509217956533] rtol = 1e-6
    @test cs.alpha.rownames == ["intrcpt", "year"]
    @test col(cs.alpha, "estimate") ≈ [-72.8992485439346, 0.0358022631508] rtol = 1e-6
    @test col(cs.alpha, "se") ≈ [158.9485321338689, 0.0808492376347] rtol = 1e-6
    @test col(cs.alpha, "pval") ≈ [0.646496802143, 0.657890534150] rtol = 1e-6
    xt = quiet(() -> MP.rma_uni(e.yi, e.vi; mods="~ ablat", scale="~ year", data=dat, test="t"))
    ct = MP.coef(MP.summary(xt))
    @test ct.beta.names == ["estimate", "se", "tval", "df", "pval", "ci.lb", "ci.ub"]
    @test col(ct.beta, "df") == [11.0, 11.0]
    @test col(ct.beta, "pval") ≈ [0.491907672414, 0.005186135967] rtol = 1e-6
    @test col(ct.alpha, "df") == [11.0, 11.0]
    @test col(ct.alpha, "tval") ≈ [-0.4586342986, 0.4428274675] rtol = 1e-6
    @test col(ct.alpha, "pval") ≈ [0.6554256862, 0.6664725161] rtol = 1e-6
end

@testset "coef(summary(rma.mh / rma.peto))" begin
    xm = quiet(() -> MP.rma_mh(; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg))
    xp = quiet(() -> MP.rma_peto(; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg))
    for (x, est, se, z, lb, ub) in ((xm, -0.4734109884, 0.0410077784, -11.5444193, -0.5537847571, -0.3930372196),
                                    (xp, -0.4744463109, 0.04065908074, -11.66888927, -0.5541366448, -0.394755977))
        t = MP.coef(MP.summary(x))
        @test t.rownames == ["intrcpt"]
        @test t.names == ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"]
        @test col(t, "estimate")[1] ≈ est rtol = 1e-8
        @test col(t, "se")[1] ≈ se rtol = 1e-8
        @test col(t, "zval")[1] ≈ z rtol = 1e-8
        @test col(t, "ci.lb")[1] ≈ lb rtol = 1e-8
        @test col(t, "ci.ub")[1] ≈ ub rtol = 1e-8
    end
end
