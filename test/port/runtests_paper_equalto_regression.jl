# SPDX-License-Identifier: GPL-2.0-only
# Regression tests for the models of Williams C, et al. (2026) "Meta-analysis with the glmmTMB R package",
# Research Synthesis Methods, doi 10.1017/rsm.2026.10128 (supplementary page:
# https://coraliewilliams.github.io/equalto_sim_study/webpage.html), checked against real R metafor 5.3-4.
#
# Shipped cases use SIMULATED data with the structure of the paper's examples (no row of dat.assink2016,
# dat.colditz1994 or the leaf-trait data is stored): oracle_paper_equalto/fixture.json (data) and
# oracle_paper_equalto/oracle.json (R results), both made by oracle_paper_equalto/make_paper_equalto_oracle.R.
#   A  multilevel model, 17 studies / 100 effects: V = vcalc(vi, cluster = study, obs = id, rho = 0.6),
#      random = list(~ 1 | study, ~ 1 | id); REML and ML, with and without a moderator;
#   B  bivariate model, two groups per trial in long format, random = ~ group | trial, struct = "UN";
#   C  REMLf default (REML log-likelihood includes the log|X'X|/2 constant) and control = list(REMLf = FALSE),
#      the setting the paper gives for matching glmmTMB's REML log-likelihood;
#   D  location-scale model rma(yi, vi, mods = ~ ni, scale = ~ ni): the scale part has no random effects
#      (the paper: "rma currently does not support random effects in the dispersion model").
# Tolerance: rtol 1e-6, atol 1e-8 for every fitted quantity (same as runtests_rma_mv.jl); the largest measured
# relative gap is printed at the end. The test shares fixture.json and oracle.json with the Python and R-side tests.
#
# LOCAL-ONLY test (skipped when the file is absent): the printed numbers of the paper for the real
# dat.assink2016 (mu 0.3678, SE 0.0965, sigma2 0.0807 / 0.1545, REML logLik -72.7667, AIC 151.5334, ...).
# The real data are NOT shipped: make the git-ignored file test/port/oracle_paper_equalto/local_only/dat.assink2016.csv
# by running make_local_assink2016.R in that folder (it reads metadat::dat.assink2016 on this machine).
# Run: julia --project=. test/port/runtests_paper_equalto_regression.jl   (from the repository root)
using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const DIR = joinpath(@__DIR__, "oracle_paper_equalto")
const FIX = JSON.parsefile(joinpath(DIR, "fixture.json"))
const ORA = JSON.parsefile(joinpath(DIR, "oracle.json"))
const RTOL = 1e-6
const ATOL = 1e-8
const GAPS = Dict{String,Float64}()

colconv(v) = all(x -> x isa Integer, v) ? Int.(v) : all(x -> x isa Real, v) ? Float64.(v) : String.(v)
mkdata(d) = NamedTuple{Tuple(Symbol.(keys(d)))}(Tuple(colconv(v) for v in values(d)))
fl(x) = x isa Number ? [Float64(x)] : Float64.(x)
tomat(rows) = reduce(vcat, [Float64.(r)' for r in rows])

# relative gap with the atol floor; records the largest per label
function near(got, want, label)
    g = fl(got); w = fl(want)
    length(g) == length(w) || return false
    gap = maximum(abs.(g .- w) ./ max.(abs.(w), ATOL / RTOL); init = 0.0)
    GAPS[label] = max(get(GAPS, label, 0.0), gap)
    return all(isapprox.(g, w; rtol = RTOL, atol = ATOL))
end
quiet(f) = with_logger(f, NullLogger())

# ------------------------------------------------------------------ A: multilevel model
const A = mkdata(FIX["A"])
const VA = Metafor.vcalc(A.vi, A.study; obs = A.id, rho = 0.6)
oA = ORA["A"]
fitA(method; remlf = true, mods = nothing) = quiet() do
    kw = Dict{Symbol,Any}(:data => A, :random => ["~ 1 | study", "~ 1 | id"], :method => method)
    mods === nothing || (kw[:mods] = mods)
    remlf || (kw[:control] = Dict{String,Any}("REMLf" => false))
    rma_mv(A.yi, VA; kw...)
end

function check_summary(r, o, label; ll_key)
    @test near(r.beta, o["beta"], label * "/beta")
    @test near(r.se, o["se"], label * "/se")
    @test near(r.zval, o["zval"], label * "/zval")
    @test near(r.pval, o["pval"], label * "/pval")
    @test near(r.ci_lb, o["ci.lb"], label * "/ci.lb")
    @test near(r.ci_ub, o["ci.ub"], label * "/ci.ub")
    @test near(r.sigma2, o["sigma2"], label * "/sigma2")
    @test near(r.QE, o["QE"], label * "/QE")
    @test r.QEdf == o["QEdf"]
    @test r.k == o["k"]
    @test near(r.fit_stats.REML, o["fit.stats"]["REML"], label * "/fit.REML")
    @test near(r.fit_stats.ML, o["fit.stats"]["ML"], label * "/fit.ML")
end

@testset "A: vcalc(rho = 0.6) matches R" begin
    @test near(sum(VA), oA["V_sum"], "A/V_sum")
    @test near(tr(VA), oA["V_trace"], "A/V_trace")
    @test near(VA[1:5, 1:5], tomat(oA["V_block"]), "A/V_block")
    @test near(VA[1, 2], oA["V_offdiag_12"], "A/V_offdiag")
end

@testset "A: multilevel REML / ML against R" begin
    @testset "REML (REMLf = TRUE, the default)" begin
        check_summary(fitA("REML"), oA["REML"], "A/REML"; ll_key = "REML")
    end
    @testset "REML, control REMLf = FALSE" begin
        check_summary(fitA("REML"; remlf = false), oA["REML_remlf_false"], "A/REML-REMLf-false"; ll_key = "REML")
    end
    @testset "ML (REMLf has no effect on ML)" begin
        check_summary(fitA("ML"), oA["ML"], "A/ML"; ll_key = "ML")
        check_summary(fitA("ML"; remlf = false), oA["ML_remlf_false"], "A/ML-REMLf-false"; ll_key = "ML")
    end
    @testset "REML with a moderator" begin
        check_summary(fitA("REML"; mods = "~ x"), oA["REML_mod"], "A/REML-mod"; ll_key = "REML")
        check_summary(fitA("REML"; remlf = false, mods = "~ x"), oA["REML_mod_remlf_false"], "A/REML-mod-REMLf-false"; ll_key = "REML")
    end
end

# ------------------------------------------------------------------ C: the REMLf default
@testset "C: REMLf default and REMLf = FALSE" begin
    r1 = fitA("REML"); r0 = fitA("REML"; remlf = false)
    # default (REMLf = TRUE): logLik includes + log|X'X| / 2; intercept-only, X'X = k, so the two differ by log(k) / 2
    @test near(r1.fit_stats.REML[1] - r0.fit_stats.REML[1], oA["logdet_XtX_half_intercept"], "C/ll-difference")
    @test near(r1.fit_stats.REML[1] - r0.fit_stats.REML[1], log(r1.k) / 2, "C/ll-difference-vs-logk")
    # the estimates do not depend on REMLf
    @test near(r1.beta, r0.beta, "C/beta-same")
    @test near(r1.sigma2, r0.sigma2, "C/sigma2-same")
    # default really is TRUE: omitting control equals the explicit REMLf = true
    rt = quiet() do
        rma_mv(A.yi, VA; data = A, random = ["~ 1 | study", "~ 1 | id"], method = "REML", control = Dict{String,Any}("REMLf" => true))
    end
    @test rt.fit_stats.REML == r1.fit_stats.REML
    # the information criteria move with the log-likelihood: deviance = -2 ll, AIC = -2 ll + 2 parms
    for r in (r1, r0)
        ll, dev, aic = r.fit_stats.REML[1:3]
        @test dev ≈ -2ll rtol = 1e-12
        @test aic ≈ -2ll + 2 * r.parms rtol = 1e-12
    end
    # ML log-likelihood has no log|X'X| term: unchanged by REMLf
    @test near(fitA("ML").fit_stats.ML, fitA("ML"; remlf = false).fit_stats.ML, "C/ML-unchanged")
end

# ------------------------------------------------------------------ B: bivariate model, struct UN
@testset "B: bivariate model (random = ~ group | trial, struct = UN)" begin
    B = mkdata(FIX["B"]); oB = ORA["B"]
    VB = Matrix(Diagonal(B.vi))
    fitB(method; remlf = true) = quiet() do
        kw = Dict{Symbol,Any}(:data => B, :random => ["~ group | trial"], :struct_ => "UN", :mods => "~ group - 1", :method => method)
        remlf || (kw[:control] = Dict{String,Any}("REMLf" => false))
        rma_mv(B.yi, VB; kw...)
    end
    for (key, method, remlf) in (("REML", "REML", true), ("REML_remlf_false", "REML", false), ("ML", "ML", true))
        r = fitB(method; remlf = remlf); o = oB[key]; lab = "B/" * key
        @testset "$key" begin
            @test near(r.beta, o["beta"], lab * "/beta")
            @test near(r.se, o["se"], lab * "/se")
            @test near(r.zval, o["zval"], lab * "/zval")
            @test near(r.pval, o["pval"], lab * "/pval")
            @test near(r.tau2, o["tau2"], lab * "/tau2")
            @test near(r.rho, o["rho"], lab * "/rho")
            @test near(r.G, tomat(o["G"]), lab * "/G")
            @test near(r.QE, o["QE"], lab * "/QE")
            @test near(r.QM, o["QM"], lab * "/QM")
            @test r.k == o["k"]
            @test near(r.fit_stats.REML, o["fit.stats"]["REML"], lab * "/fit.REML")
            @test near(r.fit_stats.ML, o["fit.stats"]["ML"], lab * "/fit.ML")
        end
    end
end

# ------------------------------------------------------------------ D: location-scale model, scale part has no random effects
@testset "D: rma(scale = ) location-scale model; no random effects in the scale model" begin
    Cd = mkdata(FIX["C"]); oC = ORA["C"]
    r = quiet() do
        rma_uni(Cd.yi, Cd.vi; data = Cd, mods = "~ ni", scale = "~ ni", method = "REML")
    end
    @test near(r.beta, oC["beta"], "D/beta")
    @test near(r.se, oC["se"], "D/se")
    @test near(r.pval, oC["pval"], "D/pval")
    @test near(r.alpha, oC["alpha"], "D/alpha")
    @test near(r.se_alpha, oC["se.alpha"], "D/se.alpha")
    @test near(r.pval_alpha, oC["pval.alpha"], "D/pval.alpha")
    @test near(r.QE, oC["QE"], "D/QE")
    @test near(r.QS, oC["QS"], "D/QS")
    @test near(r.QSp, oC["QSp"], "D/QSp")
    @test near(r.fit_stats.REML, oC["fit.stats"]["REML"], "D/fit.REML")
    @test near(r.fit_stats.ML, oC["fit.stats"]["ML"], "D/fit.ML")

    # source check, R side: neither rma() nor rma.uni() has a random-effects argument
    @test oC["has_random_formal"] == false
    @test oC["has_random_formal_rma.uni"] == false
    # source check, Julia side: no `random` keyword in rma_uni's documented keywords, and the location-scale
    # result holds no variance-component grouping (only the scale coefficients alpha)
    src = read(joinpath(@__DIR__, "..", "..", "src", "port", "rma_uni.jl"), String)
    i0 = first(findfirst("function _rma_uni_fit(", src))
    sig = src[i0:(i0 + first(findfirst("kwargs...)", src[i0:end])))]
    @test !occursin("random", sig)
    @test length(r.alpha) == oC["alpha_length"]
    @test !hasproperty(r, :s_nlevels) && !hasproperty(r, :sigma2)

    # R reads `~ 1 | g` in `scale` as a logical OR column (with a warning), never as a random effect: one scale
    # coefficient and no variance component (oracle bar_term). This implementation rejects the character `|` in a
    # scale formula, so it cannot create a random effect either; a differing way to refuse, recorded here.
    @test oC["bar_term"]["has_sigma2"] == false
    @test length(fl(oC["bar_term"]["alpha"])) == 1
    msg = try
        quiet() do
            rma_uni(Cd.yi, Cd.vi; data = Cd, scale = "~ 1 | g", method = "REML")
        end
        ""
    catch e
        sprint(showerror, e)
    end
    @test occursin("'|' is not supported", msg)
end

# ------------------------------------------------------------------ local-only: the paper's printed numbers on real dat.assink2016
@testset "LOCAL-ONLY: paper's printed numbers, real dat.assink2016 (skipped without the local CSV)" begin
    f = joinpath(DIR, "local_only", "dat.assink2016.csv")
    if !isfile(f)
        @info "skipped: $f not found (real data are not shipped; run make_local_assink2016.R in oracle_paper_equalto)"
        @test_skip false
    else
        lines = readlines(f); hdr = split(lines[1], ',')
        col(n) = [split(l, ',')[findfirst(==(n), hdr)] for l in lines[2:end]]
        dat = (study = parse.(Int, col("study")), id = collect(1:length(lines) - 1), yi = parse.(Float64, col("yi")), vi = parse.(Float64, col("vi")))
        @test length(dat.yi) == 100 && length(unique(dat.study)) == 17
        V = Metafor.vcalc(dat.vi, dat.study; obs = dat.id, rho = 0.6)
        r = quiet() do
            rma_mv(dat.yi, V; data = dat, random = ["~ 1 | study", "~ 1 | id"], method = "REML")
        end
        # the paper prints 4 decimals, so compare at the printed precision (absolute 5e-5; AIC etc. 5e-4 for 4 decimals of larger numbers)
        @test isapprox(r.beta[1], 0.3678; atol = 5e-5)
        @test isapprox(r.se[1], 0.0965; atol = 5e-5)
        @test isapprox(r.zval[1], 3.8097; atol = 5e-5)
        @test isapprox(r.pval[1], 0.0001; atol = 5e-5)
        @test isapprox(r.ci_lb[1], 0.1786; atol = 5e-5)
        @test isapprox(r.ci_ub[1], 0.5570; atol = 5e-5)
        @test isapprox(r.sigma2[1], 0.0807; atol = 5e-5)
        @test isapprox(r.sigma2[2], 0.1545; atol = 5e-5)
        @test isapprox(r.fit_stats.REML[1], -72.7667; atol = 5e-5)
        @test isapprox(r.fit_stats.REML[2], 145.5334; atol = 5e-5)
        @test isapprox(r.fit_stats.REML[3], 151.5334; atol = 5e-5)
        @test isapprox(r.fit_stats.REML[4], 159.3188; atol = 5e-5)
        @test isapprox(r.fit_stats.REML[5], 151.7861; atol = 5e-5)
        @test isapprox(r.QE, 745.4385; atol = 5e-5)
        @test r.QEdf == 99
    end
end

println("PAPER_EQUALTO_MAX_RELATIVE_GAP ", maximum(values(GAPS)), " at ", argmax(GAPS))
