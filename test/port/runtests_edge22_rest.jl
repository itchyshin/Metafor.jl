# SPDX-License-Identifier: GPL-2.0-or-later
# Edge cases found by the sweep of 21-22 Dec 2026 on unusual data (rma.mv, aggregate, vcalc, matreg, deltamethod,
# permutest, trimfill, regtest, ranktest, tes, robust with clubSandwich). Every expected value, message and warning
# below was produced by R 4.6 with metafor 5.3-4 (hexadecimal doubles); "macOS" marks references that R gives on
# macOS arm64 only (R on Linux returns something else there).
using Test, Metafor, Logging, LinearAlgebra

const E22_MAC = Sys.isapple() && Sys.ARCH === :aarch64

# value, warnings and error message of one call
function e22(f)
    lg = Test.TestLogger(min_level=Logging.Warn)
    val = nothing; err = nothing
    with_logger(lg) do
        try
            val = f()
        catch e
            err = hasproperty(e, :msg) ? String(e.msg) : sprint(showerror, e)
        end
    end
    return (val=val, warn=[string(r.message) for r in lg.logs], err=err)
end
e22fl(x) = (x === nothing || ismissing(x)) ? NaN : Float64(x)
quiet(f) = with_logger(f, NullLogger())

@testset "edge22: rest" begin
    d = (study=repeat(1:4, inner=3), time=[1, 2.5, 3, 1, 2, 3.5, 1.5, 2, 3, 1, 2, 3],
         yi=[.2, .5, .1, .7, .4, .9, .3, .2, .6, .8, .1, .5], vi=[.05, .08, .03, .1, .06, .04, .07, .09, .05, .03, .08, .06],
         xc=[.1, 2.2, 3.1, 1.4, 4.2, .7, 2.9, 3.3, 1.1, .5, 4.4, 2.0], z=zeros(12))
    k = 12
    d10 = (yi=[.2, .5, .1, .7, .4, .9, .3, .2, .6, .8], vi=[.05, .08, .03, .1, .06, .04, .07, .09, .05, .03],
           xc=[1.0, 3, 2, 4, 2, 5, 1, 3, 4, 2])

    @testset "rma.mv: no column left in the model matrix (R: '0 x 0 matrix')" begin
        for f in (() -> rma_mv(d.yi, d.vi; mods=zeros(k, 1), intercept=false, method="FE", data=d),
                  () -> rma_mv(d.yi, d.vi; mods="~ 0 + z", random="~ 1 | study", data=d),
                  () -> rma_mv(d.yi, d.vi; mods=zeros(k, 2), intercept=false, random="~ 1 | study", data=d),
                  () -> rma_mv(d10.yi, d10.vi; mods=zeros(10, 1), intercept=false, method="FE", data=d10))
            r = e22(f)
            @test r.err == "0 x 0 matrix"
            @test "Redundant predictors dropped from the model." in r.warn
        end
    end

    @testset "rma.mv: empty model matrix, an intercept is coerced in" begin
        msg = "Cannot fit model with an empty model matrix. Coerced an intercept into the model."
        for ic in (false, true)
            r = e22(() -> rma_mv(d.yi, d.vi; mods=zeros(k, 0), intercept=ic, random="~ 1 | study", data=d))
            @test r.err === nothing
            @test msg in r.warn
            if r.err === nothing
                @test r.val.p == 1
                if E22_MAC
                    @test r.val.beta[1] === 0x1.e18a6033b9e39p-2
                    @test r.val.se[1] === 0x1.c2414fd43744ap-4
                    @test r.val.sigma2[1] === 0x1.f123a2dca46a5p-6
                else
                    @test isapprox(r.val.beta[1], 0x1.e18a6033b9e39p-2; rtol=1e-7)
                    @test isapprox(r.val.se[1], 0x1.c2414fd43744ap-4; rtol=1e-6)
                end
            end
        end
        r = e22(() -> rma_mv(d10.yi, d10.vi; mods="~ 0", method="FE", data=d10))       # formula without any term
        @test r.err === nothing
        @test msg in r.warn
        r.err === nothing && @test isapprox(r.val.beta[1], 0x1.ef59d739f3639p-2; rtol=1e-14)
    end

    @testset "rma.mv: QE is NA when crossprod(sX) is computationally singular" begin
        for (sc, re) in ((1e8, false), (1e8, true), (1e9, true), (3e7, false), (6e7, false))
            r = e22(() -> re ? rma_mv(d.yi, d.vi; mods=reshape(d.xc .* sc, :, 1), random="~ 1 | study", data=d) :
                               rma_mv(d.yi, d.vi; mods=reshape(d.xc .* sc, :, 1), method="FE", data=d))
            @test r.err === nothing
            r.err === nothing && @test isnan(e22fl(r.val.QE)) && isnan(e22fl(r.val.QEp))
        end
        r = e22(() -> rma_mv(d.yi, d.vi; mods=reshape(d.xc .* 1e7, :, 1), method="FE", data=d))    # not singular: unchanged
        @test r.err === nothing
        r.err === nothing && @test isapprox(r.val.QE, 0x1.5310c2a73b3a6p+3; rtol=1e-14)
        r.err === nothing && E22_MAC && @test r.val.QE === 0x1.5310c2a73b3a6p+3
    end

    @testset "rma.mv: infinite yi or X" begin
        msg = "Error in check for redundant predictors."
        @test e22(() -> rma_mv([.1, Inf, .3, .2], [.1, .2, .1, .3]; method="FE")).err == msg
        @test e22(() -> (y = copy(d.yi); y[2] = Inf; rma_mv(y, d.vi; random="~ 1 | study", data=d))).err == msg
        @test e22(() -> (x = copy(d.xc); x[2] = Inf; rma_mv(d.yi, d.vi; mods=reshape(x, :, 1), method="FE", data=d))).err == msg
        @test e22(() -> (y = copy(d.yi); y[2] = -Inf; rma_mv(y, d.vi; mods="~ xc", method="FE", data=d))).err == msg
    end

    @testset "rma.mv: SPLIN and SPSPH with rho = 0 (macOS)" begin
        d9 = (study=repeat(1:4, inner=3), xc=d.xc, yc=[1.2, .4, 3.3, 2.1, .9, 4.0, 1.7, 2.6, 3.8, .2, 1.5, 2.4], yi=d.yi, vi=d.vi)
        r = e22(() -> rma_mv(d9.yi, d9.vi; random="~ xc + yc | study", struct_="SPLIN", rho=0.0, data=d9))
        @test r.err == "Final variance-covariance matrix is not positive definite."
        r = e22(() -> rma_mv(d9.yi, d9.vi; random="~ xc + yc | study", struct_="SPSPH", rho=0.0, data=d9))
        @test r.err == "Final variance-covariance matrix is not positive definite."
        r = e22(() -> rma_mv(d9.yi, d9.vi; random="~ xc + yc | study", struct_="SPLIN", rho=1.0, data=d9))   # unchanged
        @test r.err === nothing
        r.err === nothing && @test isapprox(r.val.beta[1], 0x1.d175447796cc8p-2; rtol=1e-7)
    end

    @testset "rma.mv: UN with a single inner level reports rho = 0" begin
        du = (study=collect(1:5), out=fill("a", 5), yi=[.2, .5, .1, .7, .4], vi=[.05, .08, .03, .1, .06])
        r = e22(() -> rma_mv(du.yi, du.vi; random="~ out | study", struct_="UN", data=du))
        @test r.err === nothing
        @test "Inner factor has only a single level, so fixed value of rho to 0." in r.warn
        r.err === nothing && @test collect(r.val.rho) == [0.0]
        r.err === nothing && @test isapprox(r.val.beta[1], 0x1.2f1a116988f44p-2; rtol=1e-7)
        r = e22(() -> rma_mv(du.yi, du.vi; random="~ out | study", struct_="UN", rho=0.3, data=du))
        @test r.err === nothing
        r.err === nothing && @test collect(r.val.rho) == [0x1.3333333333333p-2]
    end

    @testset "rma.mv: ML fit whose AR parameter turns NaN stops like R" begin
        g = (study=[1, 1, 1, 2, 2, 3, 3, 3, 4, 5, 5, 5, 6, 6, 7, 7, 7],
             out=["a", "b", "c", "a", "b", "a", "b", "c", "a", "a", "b", "c", "a", "b", "a", "b", "c"],
             time=[1, 2, 3, 1, 2, 1, 2, 3, 1, 1, 2, 3, 1, 2, 1, 2, 3], grp=[3, 3, 1, 1, 3, 1, 2, 2, 3, 2, 3, 3, 2, 1, 3, 2, 1],
             yi=[-0x1.919ce075f6fd2p-3, 0x1.f7e90ff972474p-1, 0x1.858793dd97f63p-1, 0x1.a48e8a71de69bp-2, 0x1.26e978d4fdf3bp-1,
                 0x1.cc63f141205bcp-3, 0x1.7f141205bc01ap-2, 0x1.8faacd9e83e42p-1, 0x1.b50b0f27bb2ffp-2, 0x1.22eb1c432ca58p-2,
                 0x1.ab4395810624ep-1, 0x1.b020c49ba5e35p-1, 0x1.94af4f0d844d0p-4, 0x1.5b4a2339c0ebfp-1, 0x1.487fcb923a29cp-3,
                 0x1.1381d7dbf4880p+0, 0x1.0b780346dc5d6p-3],
             vi=[0x1.4c2f837b4a234p-4, 0x1.61e4f765fd8aep-6, 0x1.48e8a71de69adp-4, 0x1.3f141205bc01ap-4, 0x1.c9eecbfb15b57p-5,
                 0x1.2d77318fc5048p-6, 0x1.762b6ae7d566dp-3, 0x1.c2f837b4a233ap-4, 0x1.02de00d1b7176p-5, 0x1.2d77318fc5048p-5,
                 0x1.84b5dcc63f141p-4, 0x1.af4f0d844d014p-4, 0x1.460aa64c2f838p-3, 0x1.23a29c779a6b5p-6, 0x1.f972474538ef3p-5,
                 0x1.5f06f69446738p-3, 0x1.7a43fe5c91d15p-3])
        r = e22(() -> rma_mv(g.yi, g.vi; random=["~ out | study", "~ time | grp"], struct_=["CS", "AR"], data=g, method="ML"))
        @test r.err !== nothing && startswith(r.err, "Error during the optimization. Use verbose=TRUE and see")
    end

    @testset "rma.mv: singular W with a moderator gives se = NA and 'NaNs produced' (macOS)" begin
        w = (study=[1, 1, 1, 2, 2, 3, 3, 3, 4, 5, 5, 5, 6, 6, 7, 7, 7],
             x=[-0x1.0e5604189374cp-1, 0x1.7e353f7ced917p+0, 0x1.11a9fbe76c8b4p+0, -0x1.83126e978d4fep+0, 0x1.3c6a7ef9db22dp-2,
                0x1.49ba5e353f7cfp-3, 0x1.399999999999ap+0, -0x1.27ef9db22d0e5p+0, 0x1.3916872b020c5p+0, 0x1.ccccccccccccdp-3,
                0x1.a083126e978d5p+0, 0x1.420c49ba5e354p+0, 0x1.cf1a9fbe76c8bp+0, -0x1.33f7ced916873p+0, -0x1.2c8b439581062p+0,
                0x1.9db22d0e56042p-1, 0x1.604189374bc6ap-1],
             yi=[0x1.122d0e5604189p-1, 0x1.b126e978d4fdfp-2, -0x1.7694467381d7ep-3, 0x1.759b3d07c84b6p-1, 0x1.5119ce075f6fdp-4,
                 -0x1.f972474538ef3p-5, 0x1.e12d77318fc50p-2, 0x1.8e8a71de69ad4p-3, 0x1.7d8adab9f559bp-1, 0x1.0467381d7dbf5p-2,
                 0x1.e19652bd3c361p-2, 0x1.1985f06f69446p+0, 0x1.cac083126e979p-3, 0x1.2d288ce703afbp-2, 0x1.2bd3c36113405p-4,
                 0x1.5ce075f6fd220p-1, 0x1.a8240b780346ep-2],
             vi=[0x1.aa64c2f837b4ap-4, 0x1.12d77318fc505p-4, 0x1.87fcb923a29c7p-3, 0x1.c226809d49518p-4, 0x1.9a6b50b0f27bbp-5,
                 0x1.86c226809d495p-3, 0x1.df3b645a1cac1p-5, 0x1.71a9fbe76c8b4p-3, 0x1.e5c91d14e3bcdp-4, 0x1.82a9930be0dedp-7,
                 0x1.e978d4fdf3b64p-4, 0x1.4083126e978d5p-3, 0x1.4e075f6fd21ffp-3, 0x1.d97f62b6ae7d5p-4, 0x1.81d7dbf487fccp-5,
                 0x1.3e76c8b439581p-3, 0x1.624dd2f1a9fbep-4])
        if E22_MAC
            r = e22(() -> rma_mv(w.yi, w.vi; W=ones(17, 17), mods="~ x", random="~ 1 | study", data=w))
            @test r.err === nothing
            @test "NaNs produced" in r.warn
            if r.err === nothing
                @test collect(r.val.beta) == [0x1.1944d00fcb9acp-1, 0x1.8f2f5a609ea64p-2]
                @test r.val.se[1] === 0x1.28ec2263f5817p-3
                @test isnan(r.val.se[2]) && isnan(r.val.pval[2])
            end
            r = e22(() -> rma_mv(w.yi, w.vi; W=ones(17, 17), mods="~ x", data=w))        # no random effects: unchanged
            @test r.err === nothing
            r.err === nothing && @test collect(r.val.se) == [0x1.6d4a84ebb53d5p-4, 0x1.b8114b1371a42p-4]
        end
    end

    @testset "symmetry checks follow R's isSymmetric" begin
        V = Matrix{Float64}(Diagonal(d10.vi)); V[1, 2] = 0.01; V[2, 1] = 0.01 * (1 + 1e-12)
        @test e22(() -> rma_mv(d10.yi, V; method="FE", data=d10)).err == "'V' must be a symmetric matrix."
        V[2, 1] = 0.01 * (1 + 1e-15)
        r = e22(() -> rma_mv(d10.yi, V; method="FE", data=d10))
        @test r.err === nothing
        r.err === nothing && @test isapprox(r.val.beta[1], 0x1.f242f4cb3fe71p-2; rtol=1e-14)
        Wm = Matrix{Float64}(Diagonal(1 ./ d10.vi)); Wm[1, 2] = 1.0; Wm[2, 1] = 1.0 + 1e-8
        @test e22(() -> rma_mv(d10.yi, d10.vi; W=Wm, method="FE", data=d10)).err == "'W' must be a symmetric matrix."
        @test e22(() -> deltamethod([.7, .7], [.1 .02*(1 + 1e-12); .02 .2]; fun=(b1, b2) -> b1 / b2)).err ==
              "Argument 'vcov' must be a symmetric matrix."
        r = e22(() -> deltamethod([.7, .7], [.1 .02*(1 + 1e-15); .02 .2]; fun=(b1, b2) -> b1 / b2))
        @test r.err === nothing
        r.err === nothing && @test isapprox(r.val.tab.se[1], 0x1.74f4f48170b28p-1; rtol=1e-9)
        yi = [.1, .3, .2, .5, .4]; vi = [.04, .05, .03, .06, .02]; study = [1, 1, 1, 2, 2]
        e = quiet(() -> escalc("GEN"; yi=yi, vi=vi))
        Vm = Matrix{Float64}(Diagonal(vi)); Vm[1, 2] = .01; Vm[2, 1] = .01 * (1 + 1e-12)
        @test e22(() -> aggregate(e; cluster=study, V=Vm)).err == "'V' must be a symmetric matrix."
        Vm[2, 1] = .01 * (1 + 1e-15)
        r = e22(() -> aggregate(e; cluster=study, V=Vm))
        @test r.err === nothing
        r.err === nothing && @test isapprox(collect(r.val.yi), [0x1.8a3d70a3d70a3p-3, 0x1.b333333333333p-2]; rtol=1e-14)
    end

    @testset "aggregate: NaN in cluster; V that is not positive definite" begin
        e = quiet(() -> escalc("GEN"; yi=[.1, .3, .2, .5, .4], vi=[.04, .05, .03, .06, .02]))
        @test e22(() -> aggregate(e; cluster=[1, 1, NaN, 2, 2], rho=0.5)).err == "No missing values allowed in 'cluster' variable."
        e3 = quiet(() -> escalc("GEN"; yi=[-0.1234, -0.1642, 0.4754], vi=[0.0375, 1e-12, 1e8]))
        r = e22(() -> aggregate(e3; cluster=[1, 1, 1], struct_="CS", rho=0.6))
        @test r.err == "Cannot aggregate estimates with a non-positive-definite 'V' matrix."
        @test "'V' appears to be not positive definite in cluster 1." in r.warn
        # R: V <- S %*% R %*% S spreads the NaN of a missing time over the whole matrix, so no row is left
        st = [1, 1, 1, 2, 2]
        @test e22(() -> aggregate(e; cluster=st, struct_="CAR", time=[1, 2, NaN, 1, 2], phi=0.8)).err == "Processing terminated since k == 0."
        @test e22(() -> aggregate(e; cluster=st, struct_="CS+CAR", time=[1, 2, 3, 1, NaN], phi=0.8, rho=.5)).err == "Processing terminated since k == 0."
        r = e22(() -> aggregate(e; cluster=st, struct_="CAR", time=[1, 2, 3, 1, 2], phi=0.8))                 # unchanged
        @test r.err === nothing
        r.err === nothing && @test isapprox(collect(r.val.yi), [0x1.bc43320de7755p-4, 0x1.79760e24fda98p-2]; rtol=1e-14)
    end

    @testset "vcalc: negative phi with a non-integer lag is NaN, as R's ^" begin
        r = e22(() -> Matrix{Float64}(vcalc([.1, .2, .3], [1, 1, 1]; time1=[1, 2.5, 3], phi=-0.9)))
        @test r.err === nothing
        r.err === nothing && @test isnan(r.val[1, 2]) && r.val[1, 3] === 0x1.1f5391dba3df7p-3
        r = e22(() -> Matrix{Float64}(vcalc([.1, .2, .3], [1, 1, 1]; time1=[1, 2, 3], phi=-0.9)))       # integer lags: unchanged
        @test r.err === nothing
        r.err === nothing && @test r.val[1, 2] === -0x1.04aaf7cff72bcp-3 && r.val[1, 3] === 0x1.1f5391dba3df7p-3
    end

    @testset "matreg: NA in R[x,x] (macOS)" begin
        @test e22(() -> matreg(3, [1, 2]; R=[1 NaN -.28; NaN 1 -.36; -.28 -.36 1], n=40)).err == "Cannot invert R[x,x] matrix."
    end

    @testset "deltamethod: 1/b at b = 0 with order = 3 (macOS)" begin
        if E22_MAC
            r = e22(() -> deltamethod([0.0], fill(.1, 1, 1); fun=b1 -> 1 ./ b1, order=3))
            @test r.err === nothing
            r.err === nothing && @test r.val.tab.coef[1] == Inf && isnan(r.val.tab.se[1]) && isnan(r.val.tab.ci_ub[1])
        end
    end

    @testset "robust with clubSandwich: naive-tp with zero degrees of freedom" begin
        c4 = (study=[1, 1, 2, 2], x=[0x1.92f1a9fbe76c9p-1, -0x1.3b645a1cac083p-1, 0x1.3b645a1cac083p-2, -0x1.0e5604189374cp-1],
              yi=[-0x1.5cfaacd9e83e4p-6, -0x1.166cf41f212d7p-2, 0x1.130be0ded288dp-1, 0x1.33d07c84b5dccp+0],
              vi=[0x1.1fbe76c8b4396p-3, 0x1.5810624dd2f1bp-7, 0x1.ad42c3c9eecc0p-6, 0x1.21ff2e48e8a72p-4])
        fit = quiet(() -> rma_mv(c4.yi, c4.vi; mods="~ x", data=c4))
        r = e22(() -> robust(fit, c4.study; clubSandwich=true, coef_test="naive-tp"))
        @test r.err === nothing
        @test count(==("NaNs produced"), r.warn) == 2
        if r.err === nothing
            @test all(isnan, r.val.pval) && all(isnan, r.val.ci_lb) && all(isnan, r.val.ci_ub)
            @test isapprox(collect(r.val.se), [0x1.71a564bb584b5p-2, 0x1.25ca820f2603bp-2]; rtol=1e-11)
        end
    end

    v6 = [.01, .02, .05, .1, .03, .04]
    @testset "permutest: Knapp-Hartung test when all yi are equal" begin
        for meth in ("REML", "FE")
            fit = quiet(() -> rma_uni(fill(.5, 6), v6; method=meth, test="knha"))
            r = e22(() -> permutest(fit; exact=true))
            @test r.err === nothing
            r.err === nothing && @test r.val.pval[1] === 0x1p-5 && isnan(e22fl(r.val.QMp)) && r.val.zval[1] == Inf
        end
        fit = quiet(() -> rma_uni(fill(.5, 6), v6))                                      # test = "z": unchanged
        r = e22(() -> permutest(fit; exact=true))
        @test r.err === nothing
        r.err === nothing && @test r.val.pval[1] === 0x1p-5 && r.val.QMp === 0x1p-5
    end

    @testset "trimfill: R's stops for a missing slope and a negative number of studies" begin
        f0 = quiet(() -> rma_uni([0.0, 0, 0], [.05, .05, .05]))
        @test e22(() -> trimfill(f0; estimator="R0")).err == "missing value where TRUE/FALSE needed"
        f0e = quiet(() -> rma_uni([0.0, 0, 0], [.05, .05, .05]; method="EE"))
        @test e22(() -> trimfill(f0e; estimator="R0")).err == "missing value where TRUE/FALSE needed"
        r = e22(() -> trimfill(f0; estimator="R0", side="left"))
        @test r.err == "argument must be coercible to non-negative integer"
        @test "no non-missing arguments to max; returning -Inf" in r.warn
        f2 = quiet(() -> rma_uni([.4, .4], [.05, .05]))
        r = e22(() -> trimfill(f2; estimator="L0", side="right"))
        @test r.err === nothing
        @test "NaNs produced" in r.warn
        r.err === nothing && @test r.val.k0 == 0 && isnan(e22fl(r.val.se_k0))
    end

    @testset "regtest and ranktest: negative sampling variance" begin
        y = [.2, .5, -.1, .4, .3]; v = [.01, -.02, .05, .02, .03]
        r = e22(() -> regtest(y; vi=v))
        @test r.err === nothing
        @test "NaNs produced" in r.warn && "1 study with NAs omitted from model fitting." in r.warn
        r.err === nothing && @test isapprox(r.val.zval, -0x1.73e71fec27498p-1; rtol=1e-12) && isapprox(r.val.pval, 0x1.ded53cdabaf96p-2; rtol=1e-12)
        r = e22(() -> regtest(y; vi=v, model="lm"))
        @test r.err === nothing
        @test "NaNs produced" in r.warn
        r.err === nothing && @test isapprox(r.val.zval, -0x1.c1d8afb2dbd19p-2; rtol=1e-13) && isapprox(r.val.pval, 0x1.681d51d959cf4p-1; rtol=1e-13)
        r = e22(() -> regtest(y; vi=abs.(v), ni=[10, -4, 20, 30, 40], predictor="sqrtni"))
        @test r.err === nothing
        @test "NaNs produced" in r.warn
        r.err === nothing && @test isapprox(r.val.zval, 0x1.84a128b026275p-1; rtol=1e-12)
        r = e22(() -> ranktest(y; vi=v))
        @test r.err === nothing
        @test "NaNs produced" in r.warn
        r.err === nothing && @test isapprox(r.val.tau, -0x1.5555555555556p-2; rtol=1e-15) && r.val.pval === 0.75
        r = e22(() -> tes(y; vi=v))
        @test r.err == "NA/NaN argument"
        @test r.warn == ["NaNs produced"]
    end

    @testset "regtest: the warnings of the model refitted inside reach the user" begin
        fit0 = quiet(() -> rma_uni([.2, .5, -.1, .4, .3], [.01, 0, .05, .02, .03]))
        r = e22(() -> regtest(fit0))
        @test r.err === nothing
        @test "There are outcomes with non-positive sampling variances." in r.warn
        @test "Cannot compute QE-test, I^2, or H^2 when there are non-positive sampling variances in the data." in r.warn
        r.err === nothing && @test isapprox(r.val.zval, -0x1.4c08b39e01fd9p+1; rtol=1e-13)
        y3 = [0.2, 0.2000001, 0.1999999]; v3 = [1e-12, 1e-12, 1e8]
        fit3 = quiet(() -> rma_uni(y3, v3))
        r = e22(() -> regtest(fit3))
        @test "Ratio of largest to smallest sampling variance extremely large. May not be able to obtain stable results." in r.warn
    end

    @testset "tes: one study; limits at the knife edge" begin
        f1 = quiet(() -> rma_uni([0.37], [0.04]))
        r = e22(() -> tes(f1; alternative="greater", tes_alternative="two.sided"))
        @test r.err === nothing
        r.err === nothing && @test all(isnan, e22fl.(collect(r.val.theta_lim))) && isapprox(r.val.E, 0x1.299c5e29abc9cp-1; rtol=1e-14)
        r.err === nothing && E22_MAC && @test r.val.E === 0x1.299c5e29abc9cp-1
        r = e22(() -> tes(f1))
        r.err === nothing && @test isnan(e22fl(r.val.theta_lim[1])) && r.val.E === 0x1.d33d485eb6526p-2
        r = e22(() -> tes(f1; alternative="less"))
        r.err === nothing && @test isnan(e22fl(r.val.theta_lim[1])) && isapprox(r.val.E, 0x1.f15cca1e3ef1dp-13; rtol=1e-11)
        r.err === nothing && E22_MAC && @test r.val.E === 0x1.f15cca1e3ef1dp-13
        r = e22(() -> tes([0.37]; vi=[0.04]))
        r.err === nothing && @test isnan(e22fl(r.val.theta_lim[1])) && r.val.E === 0x1.d33d485eb6524p-2
        r = e22(() -> tes(f1; tes_alternative="less"))
        r.err === nothing && @test r.val.theta_lim[1] === 0x1.4bee73584104ep-1 && r.val.E === 0x1.d33d485eb6526p-2
        f1n = quiet(() -> rma_uni([-0.37], [0.04]))
        r = e22(() -> tes(f1n; alternative="less", tes_alternative="two.sided"))
        r.err === nothing && @test all(isnan, e22fl.(collect(r.val.theta_lim))) && isapprox(r.val.E, 0x1.299c5e29abc9cp-1; rtol=1e-14)
    end
end
