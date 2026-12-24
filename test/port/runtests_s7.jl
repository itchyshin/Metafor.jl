# SPDX-License-Identifier: GPL-2.0-only
# Slice S7 (permutest, selmodel): compare Metafor against the golden oracle generated from R metafor
# 5.3-4 (planning/p5/oracle-s4s7.json; generator make-s4s7.R beside it).
# Run: julia --project=. test/port/runtests_s7.jl   (from the repository root)

using Test, Logging, Random
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/p5/oracle-s4s7.json")
oracle = JSON.parsefile(ORACLE)
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
# selmodel(type = "logistic"): the likelihood is very flat in delta. R 4.6.1 on x86-64 Linux gives se 7.9e-6 and se.delta
# 9.7e-6 from R on arm64 macOS for the same call; the tolerance is 5e-6.
const XF_S7 = xf_list(["logistic-se", "logistic-se.delta"])
const YI = Float64.(oracle["yi"]); const VI = Float64.(oracle["vi"]); const ABLAT = Float64.(oracle["ablat"])
const CTL = (threshold=1e-12, maxiter=1000)
const RTOL = 1e-8
vec_(x) = Float64.(x isa AbstractVector ? x : [x])
close_(a, b; rtol=RTOL, atol=1e-10) = isapprox(vec_(a), vec_(b); rtol=rtol, atol=atol)
maxrel(a, b) = maximum(abs.(vec_(a) .- vec_(b)) ./ max.(abs.(vec_(b)), 1e-12))

# ======================================================================= permutest
@testset "S7 permutest" begin
    po = oracle["permutest"]
    y8 = YI[1:8]; v8 = VI[1:8]
    r1 = rma_uni(y8, v8; method="REML", control=CTL)
    pe = with_logger(NullLogger()) do; permutest(r1; exact=true, progbar=false); end
    @testset "intercept-only, exact (2^8 sign flips)" begin
        @test pe.exact && pe.exact_iter == 256
        @test close_(pe.pval, po["intercept"]["pval"])
        @test close_(pe.QMp, po["intercept"]["QMp"])
        @test close_(pe.zval, po["intercept"]["zval"])
        @test close_(pe.ci_lb, po["intercept"]["ci.lb"]) && close_(pe.ci_ub, po["intercept"]["ci.ub"])
        @test size(pe.zval_perm) == (256, 1) && !any(isnan, pe.zval_perm)
        @test permutest(r1; exact="i") == 256
    end
    rm_ = rma_uni(y8, v8; mods=ABLAT[1:8], method="REML", control=CTL)
    pm = with_logger(NullLogger()) do; permutest(rm_; exact=true); end
    @testset "meta-regression (ablat), exact (distinct row permutations)" begin
        # ablat[1:8] contains tied values: 8!/(2! 2!) = 10080 distinct permutations of the rows of X (R: same count)
        @test pm.exact_iter == 10080 && size(pm.zval_perm) == (10080, 2)
        @test close_(pm.pval, po["mods"]["pval"])
        @test close_(pm.QMp, po["mods"]["QMp"])
        @test close_(pm.zval, po["mods"]["zval"])
        @test close_(pm.ci_lb, po["mods"]["ci.lb"]) && close_(pm.ci_ub, po["mods"]["ci.ub"])
    end
    @testset "btt argument and duplicated rows (unique permutations)" begin
        # intercept-only X has identical rows: exactly one distinct permutation in the meta-regression sense
        dm = [0.0, 0.0, 1.0, 1.0, 1.0, 0.0]
        rd = rma_uni(YI[1:6], VI[1:6]; mods=dm, method="REML", control=CTL)
        @test permutest(rd; exact="i") == 20          # 6!/(3! 3!)
        pd = with_logger(NullLogger()) do; permutest(rd; exact=true); end
        @test size(pd.zval_perm, 1) == 20
        pb = with_logger(NullLogger()) do; permutest(rm_; exact=true, btt=2); end
        @test close_(pb.pval[2], po["mods"]["pval"][2]; rtol=1e-12) && pb.btt == [2]
    end
    @testset "random version: converges to the exact p within Monte Carlo error" begin
        # R's Mersenne-Twister / set.seed() stream is NOT reproduced (documented gap): check the statistics only
        iter = 400
        r10 = rma_uni(YI[1:10], VI[1:10]; method="REML", control=CTL)          # 2^10 = 1024 > iter: random version
        pex10 = with_logger(NullLogger()) do; permutest(r10; exact=true).pval[1]; end   # exact test (verified against R above at k=8)
        pr = with_logger(NullLogger()) do; permutest(r10; exact=false, iter=iter, rng=MersenneTwister(2026)); end
        @test !pr.exact && size(pr.zval_perm, 1) == iter
        # first draw is the observed data; p is a proportion of `iter` draws: 4 binomial standard errors
        @test abs(pr.pval[1] - pex10) < 4 * sqrt(pex10 * (1 - pex10) / iter) + 1 / iter
        # same seed -> same result
        pr2 = with_logger(NullLogger()) do; permutest(r10; exact=false, iter=iter, rng=MersenneTwister(2026)); end
        @test pr2.pval == pr.pval && pr2.QM_perm == pr.QM_perm
        # meta-regression: random permutations of the rows of X; exact p = pmod
        prm = with_logger(NullLogger()) do; permutest(rm_; exact=false, iter=2000, rng=MersenneTwister(7)); end
        for j in 1:2
            pj = po["mods"]["pval"][j]
            @test abs(prm.pval[j] - pj) < 4 * sqrt(pj * (1 - pj) / iter) + 1 / 2000
        end
        @test abs(prm.QMp - po["mods"]["QMp"]) < 4 * sqrt(po["mods"]["QMp"] * (1 - po["mods"]["QMp"]) / 2000) + 1 / 2000
    end
    @testset "permutation-based CI (exact, intercept-only, k=6)" begin
        r6 = rma_uni(YI[1:6], VI[1:6]; method="REML", control=CTL)
        pc = with_logger(NullLogger()) do; permutest(r6; exact=true, permci=true); end
        @test pc.permci && isfinite(pc.ci_lb[1]) && isfinite(pc.ci_ub[1]) && pc.ci_lb[1] < r6.beta[1] < pc.ci_ub[1]
        @test pc.alternative == "less"        # R leaves con$alternative at its last value ("less" for the upper bound)
    end
end

# ======================================================================= selmodel
ml = rma_uni(YI, VI; method="ML", control=CTL)
so = oracle["selmodel"]

# log-likelihood evaluated AT R's parameter values (tests the likelihood and the quadrature in isolation).
# Using delta=, beta=, tau2= fixes all parameters: with skiphes/skiphet the object's `ll` is the likelihood at R's values.
llat(type, r; kw...) = with_logger(NullLogger()) do
    selmodel(ml; type=type, delta=r["delta"], beta=[r["beta"]], tau2=r["tau2"], skiphes=true, skiphet=true,
             control=(scaleX=false,), kw...).ll
end
@testset "S7 selmodel: log-likelihood at R's parameter values (1e-8)" begin
    for ty in ("beta", "halfnorm", "negexp", "logistic", "power")
        r = so[ty]
        @test isapprox(llat(ty, r), r["ll"]; rtol=1e-8, atol=1e-8)
    end
end

@testset "S7 selmodel: fitted estimates follow R's BFGS iterates" begin
    # Measured gaps (relative; see PROVENANCE-S4S7.md): beta/halfnorm/power agree with R to <= 3e-9 in every quantity.
    # negexp and logistic have a very flat likelihood in delta (estimates ~0.017/0.042 with huge SEs): R's BFGS stops after
    # the same iterations but the last ~1e-7 of delta (and thus se, se.delta) depends on round-off in the integrals.
    #                    (beta/tau2,  delta,  se,    se.delta)
    tol = Dict("beta" => (1e-8, 1e-8, 1e-8, 1e-8), "halfnorm" => (1e-8, 1e-8, 1e-8, 1e-8), "power" => (1e-8, 1e-8, 1e-8, 1e-8),
               "negexp" => (1e-8, 2e-6, 1e-5, 2e-5), "logistic" => (1e-8, 5e-7, 5e-6, 5e-6))
    for ty in ("beta", "halfnorm", "negexp", "logistic", "power")
        r = so[ty]
        fit = with_logger(NullLogger()) do; selmodel(ml; type=ty); end
        t = tol[ty]
        # The logistic Hessian is sensitive to the precision of the stored inputs.
        se_ref = if ty == "logistic" && Metafor._selr_on()
            JSON.parsefile(joinpath(@__DIR__, "oracle_s7_logistic", "reference.json"))
        else
            r
        end
        @testset "$ty" begin
            @test fit.type == ty
            @test close_(fit.beta, r["beta"]; rtol=t[1]) && close_(fit.tau2, r["tau2"]; rtol=t[1])
            @test close_(fit.delta, r["delta"]; rtol=t[2])
            xf_test(XF_S7, "$ty-se", close_(fit.se, se_ref["se"]; rtol=t[3]))
            xf_test(XF_S7, "$ty-se.delta", close_(fit.se_delta, se_ref["se.delta"]; rtol=t[4]))
            @test close_(fit.ll, r["ll"]; rtol=1e-10)
            @test close_(fit.LRT, r["LRT"]; rtol=1e-8, atol=1e-8) && close_(fit.LRTp, r["LRTp"]; rtol=1e-8, atol=1e-8)
            @test fit.opt.convergence == 0
            @test logLik(fit) == fit.ll
        end
    end
    # type="stepfun" with steps=c(0.025, 0.5, 1): optim() does not converge in R (convergence = 1); reproduced here
    err = try
        with_logger(NullLogger()) do; selmodel(ml; type="stepfun", steps=[0.025, 0.5, 1]); end
        ""
    catch e
        sprint(showerror, e)
    end
    @test occursin(so["stepfun"]["error"], err)
    @test_throws ErrorException selmodel(ml; type="stepfun", steps=[0.025, 0.5, 1])
end

@testset "S7 selmodel: other behaviour" begin
    # two-sided selection, stepfun with a converging step set, truncated normal run without error
    f2 = with_logger(NullLogger()) do; selmodel(ml; type="halfnorm", alternative="two.sided"); end
    @test isfinite(f2.ll) && f2.opt.convergence == 0
    fs = with_logger(NullLogger()) do; selmodel(ml; type="stepfun", steps=[0.05, 1.0]); end
    @test fs.deltas == 2 && fs.delta[1] == 1.0 && all(isfinite, fs.beta)
    # refit from a REML model gives the same fit as from an ML model
    reml = rma_uni(YI, VI; method="REML", control=CTL)
    fr = with_logger(NullLogger()) do; selmodel(reml; type="halfnorm"); end
    fm = with_logger(NullLogger()) do; selmodel(ml; type="halfnorm"); end
    @test fr.ll ≈ fm.ll rtol=1e-8
    # type="stepcon" is fitted since JLFIX15 (solnp translation; checked against R in runtests_jlfix15.jl)
    sc = with_logger(NullLogger()) do; selmodel(ml; type="stepcon", steps=[0.5, 1]); end
    @test sc.type == "stepcon" && sc.delta[1] == 1.0 && sc.delta[2] <= 1.0
end

# ======================================================================= QUADPACK integrate port
@testset "S7 QUADPACK qagi port (R integrate(-Inf, Inf))" begin
    # reference values from scipy.integrate.quad (same dqagie code), epsabs = epsrel = eps^(1/4), limit = 100
    f = Metafor._qagi
    r1 = f(x -> exp(-x^2 / 2)); @test isapprox(r1[1], 2.5066282741150343; rtol=1e-14) && r1[3] == 0
    r2 = f(x -> exp(-abs(x - 3)));  @test r2[1] ≈ 1.999999999990331 rtol=1e-14       # needs the epsilon algorithm
    r3 = f(x -> exp(-x^2) * abs(x)^0.3); @test r3[1] ≈ 1.3847951017866893 rtol=1e-14
end
