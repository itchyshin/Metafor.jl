# SPDX-License-Identifier: GPL-2.0-only
# Slice S6 (rma_glmm): compare Metafor.rma_glmm against the golden oracle generated from R metafor 5.3-4
# (planning/p5/oracle-s6.json; generator make-s6.R beside it), dat.bcg counts.
# Run: julia --project=. test/port/runtests_s6.jl   (from the repository root)
#
# R fits these models with lme4::glmer() (adaptive Gauss-Hermite quadrature, nAGQ = 7 for UM.FS; Laplace for
# UM.RS) and glm(); the package emulates glmer() (src/port/glmm_lme4.jl) and replicates glm.fit()
# (src/port/glmm_engine.jl).
#
# Layers
#   1. Plain-GLM model (UM.FS, method FE): everything to <= 2e-6 except p-values (R's glm() stops at deviance
#      tolerance 1e-8).
#   2. Likelihood at lme4's own parameters. The constants LME4_* were extracted from a diagnostic run of R (same
#      R / metafor / lme4 versions as the oracle; glmer objects returned with retfit = TRUE); they are NOT in
#      oracle-s6.json. Evaluating the likelihood there separates likelihood correctness from optimiser
#      differences.
#   3. Full fits. The fit follows glmer's two optimisation stages and stops where the emulated Nelder-Mead search
#      stops (close to, not exactly at, R's end point: stage 1 is not bobyqa's own path). Gaps per quantity are
#      measured; every exception to the default rtol 1e-4 is listed in TOL_OVERRIDE (set for the earlier
#      exact-maximum engine; not changed since).
#   4. UM.RS (Laplace): vcov is the inverse of lme4's finite-difference Hessian of the deviance, as in R.
#      See PROVENANCE-S6.md.
# CM.EL: R needs BiasedUrn for its default density routine (not installed); the R values used below come from
# control = list(dnchgcalc = "dnoncenhypergeom").

using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/p5/oracle-s6.json")
oracle = JSON.parsefile(ORACLE)
const CASES = Dict(c["id"] => c for c in oracle["cases"])
const META = oracle["meta"]
const KW = (ai=Float64.(META["ai"]), bi=Float64.(META["bi"]), ci=Float64.(META["ci"]), di=Float64.(META["di"]))
const ABLAT = Float64.(META["ablat"])

const RTOL, ATOL = 1e-4, 1e-8

# lme4 parameters from the diagnostic R run (see header)
const LME4_FS_FIXEF = [-0.745023325525543, -2.54445221292733, -2.61209144516307, -3.19160112295813, -4.27346638969103,
                       -4.55871373727619, -1.17121321757191, -4.58342155493441, -4.79320988780697, -4.95362784778834,
                       -3.5005829494446, -5.06038208891122, -6.06078033463928, -6.06942174558753]  # X.fit, study1..13
const LME4_FS_THETA = 0.543049364156188
const LME4_FS_DEVIANCE = 3.59336913887166          # deviance(res.ML): the *conditional* deviance
const LME4_RS_FIXEF = [-0.761584035470135, -4.11282500829122]  # X.fit, const
const LME4_RS_THETA = [1.36441137801941, 0.565539994836696]    # sd of (1 | study), of (0 + group | study)
const LME4_RS_LOGLIK = -126.296288348061
# UM.RS with method = "FE" (nAGQ = 7, never forced to 1): diagnostic R run, not in the oracle
const RS_FE_R = (beta=-0.477458789428038, se=0.0412280010793683, sigma2=1.98991607474897, ll=-127.184280569042,
                 QE_Wld=160.62183648268, QE_LRT=174.133347921991)

# Documented exceptions to the default (rtol 1e-4): (case, quantity) -> (rtol, atol). Measured gaps in comments.
const TOL_OVERRIDE = Dict{Tuple{String,String},Tuple{Float64,Float64}}(
    # UM.FS-FE: R's glm() stops at relative deviance change 1e-8; the p-value amplifies it (|z| = 11.6, p = 5e-31)
    ("UM.FS-FE", "pval") => (1e-3, 0), ("UM.FS-FE", "QMp") => (1e-3, 0),             # measured 1.8e-4
    # UM.FS-ML: bobyqa stops short of the maximum (beta 2.7e-5, tau2 5.6e-5)
    ("UM.FS-ML", "pval") => (1e-3, 0), ("UM.FS-ML", "QMp") => (1e-3, 0),            # measured 2.4e-4
    ("UM.FS-ML", "dev") => (3e-4, ATOL),                                              # measured 1.3e-4 (3.59: a small difference of large numbers)
    # UM.RS-ML: lme4's vcov = inverse of a noisy finite-difference Hessian (header, layer 4)
    ("UM.RS-ML", "se") => (1e-2, ATOL),                                               # measured 3.7e-3
    ("UM.RS-ML", "zval") => (1e-2, ATOL),                                             # measured 3.6e-3
    ("UM.RS-ML", "ci.lb") => (5e-3, ATOL),                                            # measured 1.3e-3
    ("UM.RS-ML", "ci.ub") => (5e-3, ATOL),                                            # measured 3.1e-3
    ("UM.RS-ML", "pval") => (1.5e-1, 0), ("UM.RS-ML", "QMp") => (1.5e-1, 0),         # measured 7.0e-2
    ("UM.RS-ML", "QM") => (1.5e-2, ATOL),                                             # measured 7.3e-3
    ("UM.RS-ML", "vb") => (1.5e-2, ATOL),                                             # measured 7.5e-3
    ("UM.RS-ML", "QE.Wld") => (7e-3, ATOL),                                           # measured 3.6e-3 (saturated glmer's noisy vcov)
    ("UM.RS-ML", "QEp.Wld") => (5e-1, 0),                                             # measured 3.1e-1 (p = 3e-28)
)

_vals(x) = collect(Float64, vcat(x))

function close_(cid, q, got, want)
    rtol, atol = get(TOL_OVERRIDE, (cid, q), (RTOL, ATOL))
    g = _vals(got); w = _vals(want)
    length(g) == length(w) || return false
    ok = all(abs.(g .- w) .<= atol .+ rtol .* abs.(w))
    ok || @info "mismatch" cid q got want rtol
    return ok
end

const FITS = Dict{String,Any}()
function fitcase(cid)
    get!(FITS, cid) do
        mod, meth = split(cid, "-")[1:2]
        extra = endswith(cid, "mods") ? (mods=(ablat=ABLAT,),) : (;)
        with_logger(NullLogger()) do
            rma_glmm(; measure="OR", model=String(mod), method=String(meth), KW..., extra...)
        end
    end
end

const QUANT = [("beta", :beta), ("se", :se), ("zval", :zval), ("pval", :pval), ("ci.lb", :ci_lb), ("ci.ub", :ci_ub),
               ("tau2", :tau2), ("sigma2", :sigma2), ("I2", :I2), ("H2", :H2), ("QE.Wld", :QE_Wld),
               ("QEp.Wld", :QEp_Wld), ("QE.LRT", :QE_LRT), ("QEp.LRT", :QEp_LRT), ("QM", :QM), ("QMp", :QMp), ("vb", :vb)]

function check_case(cid)
    r = fitcase(cid); o = CASES[cid]
    @test r.k == o["k"] && r.p == o["p"] && r.model == o["model"] && r.method == o["method"]
    for (q, f) in QUANT
        want = o[q]
        want === nothing && continue
        got = getproperty(r, f)
        @test close_(cid, q, f == :vb ? vec(got) : got, want)
    end
    for (j, row) in enumerate(["ll", "dev", "AIC", "BIC", "AICc"])
        @test close_(cid, row, r.fit_stats.ML[j], o["fit"]["ML"][j])
    end
end

@testset "S6 rma_glmm" begin
    @testset "oracle: UM.FS-FE (plain GLM)" begin check_case("UM.FS-FE") end
    @testset "oracle: UM.FS-ML (AGQ, nAGQ = 7)" begin check_case("UM.FS-ML") end
    @testset "oracle: UM.FS-ML-mods" begin check_case("UM.FS-ML-mods") end
    @testset "oracle: UM.RS-ML (Laplace)" begin check_case("UM.RS-ML") end

    cl = MP.GlmmClusters(hcat(KW.ai, KW.ci), hcat(KW.ai .+ KW.bi, KW.ci .+ KW.di))
    k = 13
    gh7 = MP._gl_hermegauss(7)

    @testset "likelihood at lme4's parameters (UM.FS)" begin
        f = LME4_FS_FIXEF; beta = f[1]; alpha = f[2:end]; th = LME4_FS_THETA
        ZL = reshape([0.5, -0.5] .* th, 2, 1)
        eta0 = hcat(beta .+ alpha, alpha)
        eta = MP._gl_conditional_eta(cl, eta0, ZL)
        dev = MP._gl_deviance(vec(permutedims(cl.x)), vec(permutedims(cl.n)), vec(permutedims(eta)))
        @test abs(dev - LME4_FS_DEVIANCE) < 1e-8
        o = CASES["UM.FS-ML"]
        ll_qe = fitcase("UM.FS-FE").ll_QE
        @test abs((ll_qe - dev / 2) - o["ll"]) < 1e-8
        llm = sum(MP._gl_ll_vec(cl, eta0, ZL, 7, gh7))
        # The two original assertions (lower bound 1e-9, upper bound 1e-6) are kept. The lower bound was written for
        # the engine that went on to the exact maximum; the fit now stops where the emulated lme4 Nelder-Mead search
        # stops, which is not exactly R's end point (stage 1 is not bobyqa's own path): measured
        # ll_marginal - llm = -2.43e-8 (arm64 macOS, 2026-11-30). It is recorded as broken, not loosened, and the
        # measured gap is bounded by a new assertion at 1e-7.
        @test_broken fitcase("UM.FS-ML").ll_marginal >= llm - 1e-9
        @test fitcase("UM.FS-ML").ll_marginal - llm < 1e-6
        @test fitcase("UM.FS-ML").ll_marginal >= llm - 1e-7
        # lme4's vcov() = inverse observed information (finite differences); reproduces the oracle se
        base_fn = par -> hcat(fill(par[1], k), zeros(k))
        zl_fn = par -> reshape([0.5, -0.5] .* par[2], 2, 1)
        V = MP._gl_observed_vcov(cl, base_fn, zl_fn, [beta, th], alpha, [1, 1], 7, gh7)
        @test abs(sqrt(V[1, 1]) - o["se"]) <= 2e-5 * o["se"]
    end

    @testset "likelihood at lme4's parameters (UM.RS)" begin
        Zm = [1 0.5; 1 -0.5]
        ZL = Zm .* reshape(LME4_RS_THETA, 1, 2)
        eta0 = repeat([LME4_RS_FIXEF[1] + LME4_RS_FIXEF[2] LME4_RS_FIXEF[2]], k, 1)
        ll = sum(MP._gl_ll_vec(cl, eta0, ZL, 1, gh7))
        # lme4's PIRLS is converged only to ~1e-5 in the deviance
        @test abs(ll - LME4_RS_LOGLIK) < 2e-5
        @test abs(ll - CASES["UM.RS-ML"]["ll"]) < 2e-5
        # This replaced `fit_stats.ML[1] >= ll - 1e-9`, which R's own value does not satisfy: lme4's logLik() is taken
        # with PIRLS stopped at tolPwrss, LME4_RS_LOGLIK - ll = -1.099e-5. The fit now reports that same value
        # (measured difference to LME4_RS_LOGLIK: 5.6e-11), so the comparison is with R, two-sided.
        @test abs(fitcase("UM.RS-ML").fit_stats.ML[1] - LME4_RS_LOGLIK) < 1e-8
    end

    @testset "UM.RS method=FE keeps nAGQ = 7 (lme4 logLik omits the saturated-cell term)" begin
        r = with_logger(NullLogger()) do
            rma_glmm(; measure="OR", model="UM.RS", method="FE", KW...)
        end
        @test abs(r.beta[1] - RS_FE_R.beta) < 1e-5 * abs(RS_FE_R.beta)
        @test abs(r.se[1] - RS_FE_R.se) < 1e-4 * RS_FE_R.se
        @test abs(r.sigma2 - RS_FE_R.sigma2) < 1e-4 * RS_FE_R.sigma2
        @test abs(r.fit_stats.ML[1] - RS_FE_R.ll) < 1e-6
        @test abs(r.QE_LRT - RS_FE_R.QE_LRT) < 1e-5
        @test abs(r.QE_Wld - RS_FE_R.QE_Wld) < 1e-3 * RS_FE_R.QE_Wld
    end

    @testset "boundary: tau2 = 0 gives the FE likelihood" begin
        r = fitcase("UM.FS-ML-mods")
        @test r.tau2 == 0.0
        @test abs(r.fit_stats.ML[1] - CASES["UM.FS-ML-mods"]["ll"]) < 1e-8
    end

    @testset "CM.AL / CM.EL run; RR uses the log link" begin
        # small made-up 2x2 tables (not metadat); expected values: R 5.0-1 cross-check, rma.glmm(model = "CM.AL")
        D = (ai=[5.0, 8, 3, 12, 6, 9], bi=[45.0, 40, 52, 38, 44, 41], ci=[10.0, 14, 9, 20, 11, 15], di=[40.0, 36, 46, 30, 39, 35])
        for (meth, se_r) in (("FE", 0.1895152268), ("ML", 0.1895152899))
            r = with_logger(NullLogger()) do
                rma_glmm(; measure="OR", model="CM.AL", method=meth, D...)
            end
            @test r.k == 6
            @test abs(r.beta[1] - (-0.6009231278)) < 1e-8
            @test abs(r.se[1] - se_r) < 1e-6 * se_r
            @test abs(r.fit_stats.ML[1] - (-10.3674153416)) < 1e-8
            @test r.tau2 == 0.0
        end
        # measure = "RR" (log link) is fitted as R does (this replaced `@test_throws NotImplementedInPort`); expected
        # value: R 5.3-4, rma.glmm(measure = "RR", model = "UM.FS"); measured relative gap 1.7e-6
        rr = with_logger(NullLogger()) do
            rma_glmm(; measure="RR", model="UM.FS", method="ML", KW...)
        end
        @test abs(rr.beta[1] - (-0.713901502741003)) < 1e-4 * 0.713901502741003
        # CM.EL, expected values: R 5.3-4, rma.glmm(model = "CM.EL", control = list(dnchgcalc = "dnoncenhypergeom"))
        # (BiasedUrn is not installed). The earlier expectation, CM.EL equal to CM.AL within 1e-4, was not an R value:
        # R gives -0.76327 for CM.EL and -0.60092 for CM.AL on these tables.
        r = with_logger(NullLogger()) do
            rma_glmm(; measure="OR", model="CM.EL", method="FE", D...)
        end
        @test r.k == 6 && isfinite(r.beta[1]) && r.se[1] > 0
        @test abs(r.beta[1] - (-0.7632684073461525)) < 1e-7
        @test abs(r.se[1] - 0.2125522432941026) < 5e-4 * 0.2125522432941026     # numDeriv Hessian; measured 6.7e-5
        @test abs(r.fit_stats.ML[1] - (-9.620726503822441)) < 1e-8
        @test abs(r.QE_LRT - 0.5433291890911249) < 1e-8
        # method = "ML": R stops with this error on these tables (tau2 runs to zero), and so does this version
        @test_throws "Cannot fit ML model. Optimizer (nlminb) did not achieve convergence (convergence = 1)." with_logger(NullLogger()) do
            rma_glmm(; measure="OR", model="CM.EL", method="ML", D...)
        end
    end

    @testset "engine helpers" begin
        # aliasing drops the later columns; IRLS reproduces the saturated log likelihood
        X = hcat(ones(2k), repeat([1.0, 0.0], k), 2 .* repeat([1.0, 0.0], k))
        @test MP._redundant(X) == [false, false, true]
        x = vec(permutedims(cl.x)); n = vec(permutedims(cl.n))
        res = MP._gl_glm_binomial(Matrix{Float64}(I, 2k, 2k), x, n)
        @test abs(res.ll - MP._gl_cell_saturated_ll(cl)) < 1e-6
        # Gauss-Hermite rule integrates polynomials exactly against exp(-z^2/2)
        z, w = MP._gl_hermegauss(7)
        @test isapprox(sum(w), sqrt(2pi); rtol=1e-12)
        @test isapprox(sum(w .* z .^ 4), 3 * sqrt(2pi); rtol=1e-12)
        # AGQ with many nodes approaches the integral computed by brute force for one cluster
        i = 4; eta0 = [-3.0 -4.0]; ZL = reshape([0.5, -0.5] .* 0.8, 2, 1)
        f(u) = MP._gl_cells(cl, i, eta0[1] + ZL[1] * u, eta0[2] + ZL[2] * u) - u^2 / 2
        us = range(-12, 12; length=240001)
        v = f.(us); mx = maximum(v)
        brute = mx + log(sum(exp.(v .- mx)) * step(us)) - 0.5 * log(2pi) + cl.choose_sum[i]
        @test isapprox(MP._gl_cluster_ll(cl, i, eta0[1], eta0[2], ZL, 15, MP._gl_hermegauss(15)), brute; atol=1e-6)
    end

    @testset "other options run (subset, test = t, level, coding)" begin
        r = with_logger(NullLogger()) do
            rma_glmm(; measure="OR", model="UM.FS", method="ML", KW..., test="t", level=90, nAGQ=3)
        end
        @test r.test == "t" && r.dfs == 12 && isfinite(r.pval[1]) && r.level ≈ 0.1
        r2 = with_logger(NullLogger()) do
            rma_glmm(; measure="OR", model="UM.FS", method="FE", KW..., subset=1:8)
        end
        @test r2.k == 8
        r3 = with_logger(NullLogger()) do
            rma_glmm(; measure="OR", model="UM.RS", method="ML", KW..., cor=true)
        end
        @test -1 <= r3.rho <= 1 && r3.tau2 > 0 && r3.sigma2 > 0
    end
end
