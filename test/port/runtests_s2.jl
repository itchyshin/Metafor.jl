# SPDX-License-Identifier: GPL-2.0-only
# Slice S2 (univariate meta-analysis): compare Metafor against the golden oracle generated from
# R metafor 5.3-4 (planning/p5/oracle-s2.json; generator make-s2.R beside it).
# Run: julia --project=. test/port/runtests_s2.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/p5/oracle-s2.json")
oracle = JSON.parsefile(ORACLE)
meta = oracle["meta"]
const YI = Float64.(meta["yi"]); const VI = Float64.(meta["vi"])
const DATA = (ablat=Float64.(meta["ablat"]), alloc=String.(meta["alloc"]))
const CTL = (threshold=1e-12, maxiter=1000)
# dat.bcg 2x2 tables (needed by rma_mh / rma_peto; the oracle stores only yi/vi)
const TPOS = [4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27]
const TNEG = [119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886]
const CPOS = [11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29]
const CNEG = [128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825]

# Per-quantity tolerances: default rtol 1e-8 / atol 1e-10. Exceptions are documented in
# src/port/PROVENANCE.md (section S2) with the measured gap.
const RTOL = 1e-8
const ATOL = 1e-10
# Location-scale model (ls-ablat): R maximises the REML likelihood with nlminb (PORT library), which is not
# ported; the port uses BFGS + Newton polishing and reaches the exact optimum. The likelihood is flat along
# one direction, R's estimates are only ~5e-6 (relative) from the optimum, and the log-likelihoods agree to
# 1.4e-14. The Hessian (numDeriv, Richardson r = 8) is evaluated from function values that carry round-off
# of ~1e-14, which limits se.alpha to ~7e-5 even at identical alpha (see the `_alpha_at` test below).
const TOL = Dict{String,Tuple{Float64,Float64}}(
    "ls-ablat/beta" => (5e-8, 1e-10),        # measured gap 1.07e-8
    "ls-ablat/alpha" => (2e-5, 1e-10),       # measured gap 5.3e-6
    "ls-ablat/se" => (5e-7, 1e-10),          # measured gap 5.5e-8
    "ls-ablat/QM" => (5e-7, 1e-10),          # measured gap 7.5e-8
    "ls-ablat/se.alpha" => (5e-4, 1e-10),    # measured gap 1.3e-4
    "ls-ablat/zval.alpha" => (5e-4, 1e-10),  # measured gap 1.25e-4
    "ls-ablat/pval.alpha" => (5e-4, 1e-10),  # measured gap 1.2e-4
    "ls-ablat/QS" => (1e-3, 1e-10),          # measured gap 2.5e-4
)

# p-values are compared purely relatively (many are < 1e-10, where atol would make the check vacuous)
const PFIELDS = ("pval", "QEp", "QMp", "Qp", "pval.alpha")
tol(id, f) = get(TOL, "$id/$f", (RTOL, f in PFIELDS ? 0.0 : ATOL))
vec1(x) = x isa AbstractVector ? Float64[v === nothing ? NaN : v for v in x] : Float64[x === nothing ? NaN : x]
function near(got, want, id, f; show=true)
    rt, at = tol(id, f)
    g = got isa Number ? [float(got)] : Float64[ismissing(v) ? NaN : v for v in got]
    w = vec1(want)
    length(g) == length(w) || return false
    ok = all(i -> (isnan(g[i]) && isnan(w[i])) || isapprox(g[i], w[i]; rtol=rt, atol=at), eachindex(g))
    ok || (show && @info "mismatch" id f got=g want=w maxrel=maximum(abs.(g .- w) ./ max.(abs.(w), 1e-300)))
    return ok
end

quiet(f) = with_logger(f, NullLogger())

yi_na = Vector{Union{Missing,Float64}}(YI); yi_na[3] = missing

fits = Dict{String,Any}()
for m in ["FE", "DL", "HE", "HS", "HSk", "SJ", "ML", "REML", "EB", "PM", "PMM"]
    fits["uni-$m"] = () -> rma_uni(YI, VI; method=m, control=CTL)
end
for t in ["z", "t", "knha", "adhoc"]
    fits["test-$t"] = () -> rma_uni(YI, VI; method="REML", test=t, control=CTL)
end
fits["mods-ablat"] = () -> rma_uni(YI, VI; mods="~ablat", data=DATA, method="REML", control=CTL)
fits["mods-ablat-alloc-knha"] = () -> rma_uni(YI, VI; mods="~ablat+alloc", data=DATA, method="REML", test="knha", control=CTL)
fits["mods-ML"] = () -> rma_uni(YI, VI; mods="~ablat", data=DATA, method="ML", control=CTL)
fits["missing-yi"] = () -> rma_uni(yi_na, VI; method="REML", control=CTL)
fits["missing-mods"] = () -> rma_uni(yi_na, VI; mods="~ablat", data=DATA, method="REML", control=CTL)
fits["FE-mods"] = () -> rma_uni(YI, VI; mods="~ablat", data=DATA, method="FE")
fits["weighted-REML"] = () -> rma_uni(YI, VI; method="REML", weighted=false, control=CTL)

@testset "S2 vs R oracle" begin

@testset "rma_uni vs R oracle" begin
    for c in oracle["cases"]
        id = c["id"]
        haskey(fits, id) || continue
        @testset "$id" begin
            r = quiet(fits[id])
            @test r isa RmaUni
            @test r.k == c["k"] && r.p == c["p"]
            @test r.method == c["method"] && r.test == c["test"]
            for (f, fld) in (("beta", :beta), ("se", :se), ("zval", :zval), ("pval", :pval), ("ci.lb", :ci_lb), ("ci.ub", :ci_ub),
                             ("tau2", :tau2), ("QE", :QE), ("QEp", :QEp), ("I2", :I2), ("H2", :H2), ("QM", :QM), ("QMp", :QMp))
                @test near(getfield(r, fld), c[f], id, f)
            end
            if c["se.tau2"] === nothing
                @test ismissing(r.se_tau2)
            else
                @test near(r.se_tau2, c["se.tau2"], id, "se.tau2")
            end
            if c["R2"] isa AbstractDict
                @test r.R2 === nothing
            else
                @test near(r.R2, c["R2"], id, "R2")
            end
            if c["dfs"] === nothing
                @test ismissing(r.dfs)
            else
                @test r.dfs == c["dfs"]
            end
            @test near(r.fit_stats.ML, c["fit"]["ML"], id, "fit.ML")
            @test near(r.fit_stats.REML, c["fit"]["REML"], id, "fit.REML")
            @test near(vec(r.vb), c["vb"], id, "vb")
        end
    end
end

@testset "NA handling reports k as R does" begin
    r = quiet(fits["missing-yi"])
    @test r.k == 12 && r.k_f == 13 && r.not_na[3] == false
    # the oracle flags the missing-yi case with na_removed
    @test any(c -> c["id"] == "missing-yi" && c["na_removed"] == true, oracle["cases"])
    @test_logs (:warn, "1 study with NAs omitted from model fitting.") rma_uni(yi_na, VI; method="REML", control=CTL)
end

@testset "location-scale (rma.ls)" begin
    c = only(filter(c -> c["id"] == "ls-ablat", oracle["cases"]))
    r = quiet(() -> rma_uni(YI, VI; mods="~ablat", scale="~ablat", data=DATA, method="REML", control=CTL))
    @test r isa RmaLs && c["class"][1] == "rma.ls"
    for (f, got) in (("beta", r.beta), ("alpha", r.alpha), ("se", r.se), ("se.alpha", r.se_alpha),
                     ("zval.alpha", r.zval_alpha), ("pval.alpha", r.pval_alpha), ("QE", r.QE), ("QM", r.QM),
                     ("QS", r.QS), ("ll", logLik(r)))
        @test near(got, c[f], "ls-ablat", f)
    end
end

@testset "location-scale: everything downstream of alpha is exact at R's alpha" begin
    c = only(filter(c -> c["id"] == "ls-ablat", oracle["cases"]))
    r = quiet(() -> rma_uni(YI, VI; mods="~ablat", scale="~ablat", data=DATA, method="REML", control=CTL,
                            _alpha_at=Float64.(c["alpha"])))
    for (f, got) in (("beta", r.beta), ("alpha", r.alpha), ("se", r.se), ("QE", r.QE), ("QM", r.QM), ("ll", logLik(r)))
        @test isapprox(vec1(got), vec1(c[f]); rtol=1e-12, atol=1e-12)
    end
    # Hessian-based quantities: limited by round-off in numDeriv's Richardson extrapolation
    for (f, got) in (("se.alpha", r.se_alpha), ("zval.alpha", r.zval_alpha))
        @test isapprox(vec1(got), vec1(c[f]); rtol=2e-4)
    end
    # the optimiser reaches a likelihood at least as high as R's
    r2 = quiet(() -> rma_uni(YI, VI; mods="~ablat", scale="~ablat", data=DATA, method="REML", control=CTL))
    @test logLik(r2) >= c["ll"] - 1e-12
end

@testset "extras" begin
    ex = oracle["extras"]
    base = quiet(() -> rma_uni(YI, VI; method="REML", control=CTL))
    mod = quiet(() -> rma_uni(YI, VI; mods="~ablat", data=DATA, method="REML", control=CTL))
    @testset "predict" begin
        p = predict(base)
        for f in ("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")
            @test near(getfield(p, Symbol(replace(f, "." => "_"))), ex["predict"][f], "predict", f)
        end
        p = predict(mod; newmods=[10, 30, 50])
        for f in ("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")
            @test near(getfield(p, Symbol(replace(f, "." => "_"))), ex["predict.mod"][f], "predict.mod", f)
        end
        k = quiet(() -> rma_uni(YI, VI; test="knha", control=CTL))
        p = predict(k)
        for f in ("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")
            @test near(getfield(p, Symbol(replace(f, "." => "_"))), ex["predict.knha"][f], "predict.knha", f)
        end
    end
    @testset "confint" begin
        @test near(vec(confint(base).random), ex["confint"], "confint", "random")
        @test near(vec(confint(mod).random), ex["confint.mod"], "confint.mod", "random")
    end
    @testset "anova" begin
        ml0 = quiet(() -> rma_uni(YI, VI; method="ML", control=CTL))
        ml1 = quiet(() -> rma_uni(YI, VI; mods="~ablat", data=DATA, method="ML", control=CTL))
        a = anova(ml0, ml1)
        @test a isa AnovaLRT
        @test near(a.LRT, ex["anova.lrt"]["LRT"], "anova.lrt", "LRT")
        @test near(a.pval, ex["anova.lrt"]["pval"], "anova.lrt", "pval")
        @test near(a.QE_f, ex["anova.lrt"]["QE.f"], "anova.lrt", "QE.f")
        @test near(a.QE_r, ex["anova.lrt"]["QE.r"], "anova.lrt", "QE.r")
        @test near(a.R2, ex["anova.lrt"]["R2"], "anova.lrt", "R2")
        w = anova(mod; X=[0, 1])
        @test near(w.QM, ex["anova.wald"]["QM"], "anova.wald", "QM")
        @test near(w.QMp, ex["anova.wald"]["QMp"], "anova.wald", "QMp")
    end
    @testset "fitstats" begin
        @test near(fitstats(base).REML, ex["fitstats"]["REML"], "fitstats", "REML")
    end
    @testset "leave1out" begin
        l = leave1out(base)
        for (f, fld) in (("estimate", :estimate), ("se", :se), ("zval", :zval), ("pval", :pval), ("ci.lb", :ci_lb),
                         ("ci.ub", :ci_ub), ("Q", :Q), ("Qp", :Qp), ("tau2", :tau2), ("I2", :I2), ("H2", :H2))
            @test near(getproperty(l, fld), ex["leave1out"][f], "leave1out", f)
        end
    end
    @testset "residual-type methods" begin
        @test near(blup(base).pred, ex["blup"], "blup", "pred")
        @test near(ranef(base).pred, ex["ranef"], "ranef", "pred")
        @test near(rstandard(base).z, ex["rstandard"], "rstandard", "z")
        @test near(rstudent(base).z, ex["rstudent"], "rstudent", "z")
        @test near(hatvalues(base), ex["hat"], "hat", "hat")
        @test near(cooks_distance(base), ex["cooks"], "cooks", "cooks")
    end
end

@testset "rma_mh / rma_peto" begin
    for (m, c) in oracle["rma_mh"]
        r = rma_mh(; ai=TPOS, bi=TNEG, ci=CPOS, di=CNEG, measure=m)
        @testset "MH $m" begin
            for (f, fld) in (("beta", :beta), ("se", :se), ("zval", :zval), ("pval", :pval), ("QE", :QE), ("QEp", :QEp),
                             ("I2", :I2), ("tau2", :tau2))
                @test near(getfield(r, fld), c[f], "mh-$m", f)
            end
            if c["MH"] === nothing
                @test ismissing(r.MH)
            else
                @test near(r.MH, c["MH"], "mh-$m", "MH")
            end
        end
    end
    pt = oracle["rma_peto"]
    r = rma_peto(; ai=TPOS, bi=TNEG, ci=CPOS, di=CNEG)
    for f in ("beta", "se", "zval", "pval", "QE", "QEp", "I2")
        @test near(getfield(r, Symbol(f)), pt[f], "peto", f)
    end
end

# ---- internal consistency checks (no R oracle: these exercise options the oracle does not cover)
@testset "internal consistency" begin
    ablat = DATA.ablat
    ref = quiet(() -> rma_uni(YI, VI; mods="~ablat", data=DATA, control=CTL))
    # the three ways of specifying moderators agree
    for mods in (reshape(ablat, :, 1), ablat, (ablat=ablat,))
        r = quiet(() -> rma_uni(YI, VI; mods=mods, control=CTL))
        @test isapprox(r.beta, ref.beta; rtol=1e-12) && isapprox(r.tau2, ref.tau2; rtol=1e-12)
    end
    # sei is sqrt(vi); an escalc-like yi/vi pair is not needed
    @test quiet(() -> rma_uni(YI; sei=sqrt.(VI), control=CTL)).tau2 == quiet(() -> rma_uni(YI, VI; control=CTL)).tau2
    # treatment coding: first level alphabetical = reference ("alternate"); no-intercept formula codes all levels
    r = quiet(() -> rma_uni(YI, VI; mods="~alloc", data=DATA, control=CTL))
    @test r.coefnames == ["intrcpt", "allocrandom", "allocsystematic"]
    r0 = quiet(() -> rma_uni(YI, VI; mods="~0+alloc", data=DATA, control=CTL))
    @test r0.coefnames == ["allocalternate", "allocrandom", "allocsystematic"] && !r0.int_incl
    # missing moderator values drop the study; k is reported after removal
    ab = Vector{Union{Missing,Float64}}(ablat); ab[5] = missing
    rm = quiet(() -> rma_uni(YI, VI; mods=ab, control=CTL))
    @test rm.k == 12 && rm.k_f == 13 && !rm.not_na[5]
    # custom weights equal to the inverse-variance weights reproduce the FE fit
    fe = quiet(() -> rma_uni(YI, VI; method="FE"))
    fw = quiet(() -> rma_uni(YI, VI; method="FE", weights=1 ./ VI))
    @test isapprox(fw.beta, fe.beta; rtol=1e-12) && isapprox(fw.se, fe.se; rtol=1e-12)
    # GENQ with weights 1/vi is DL and with equal weights is HE
    dl = quiet(() -> rma_uni(YI, VI; method="DL")); he = quiet(() -> rma_uni(YI, VI; method="HE"))
    @test isapprox(quiet(() -> rma_uni(YI, VI; method="GENQ", weights=1 ./ VI)).tau2, dl.tau2; rtol=1e-10)
    @test isapprox(quiet(() -> rma_uni(YI, VI; method="GENQ", weights=ones(13))).tau2, he.tau2; rtol=1e-10)
    # iterative DL converges to the PM estimate (to the uniroot tolerance of PM)
    @test isapprox(quiet(() -> rma_uni(YI, VI; method="DLIT", control=CTL)).tau2,
                   quiet(() -> rma_uni(YI, VI; method="PM", control=CTL)).tau2; atol=1e-4)
    # fixed tau^2
    f = quiet(() -> rma_uni(YI, VI; method="REML", tau2=0.3))
    @test f.tau2 == 0.3 && f.tau2_fix && f.parms == 1 && ismissing(f.se_tau2) == false
    # rma is rma_uni
    @test rma === rma_uni
    # errors as in R
    @test_throws ArgumentError rma_uni(YI, VI; method="foo")
    @test_throws ArgumentError rma_uni(YI, VI; test="foo")
    @test_throws ArgumentError rma_uni(YI[1:3], VI)
end

@testset "formerly unported options (GENQM, rma_mh IRR with 2x2 cells) now follow R" begin
    @test rma_uni(YI, VI; method="GENQM", weights=1 ./ VI) isa RmaUni   # ported in W2 (was unported in the pilot)
    @test_throws ArgumentError rma_mh(; ai=TPOS, bi=TNEG, ci=CPOS, di=CNEG, measure="IRR")   # R stops on 2x2 cells with IRR
end

@testset "slab with subset (regression: slab is already subset, ids index the original)" begin
    sl = ["s$i" for i in 1:13]
    sub = [2, 4, 5, 9, 11]
    r = rma_uni(YI, VI; mods=DATA.ablat, slab=sl, subset=sub, control=CTL)
    @test r.slab == sl[sub]
    @test predict(r).slab == sl[sub]
    @test rstandard(r).slab == sl[sub]
    @test rstudent(r).slab == sl[sub]
    @test blup(rma_uni(YI, VI; slab=sl, subset=sub, control=CTL)).slab == sl[sub]
    @test leave1out(rma_uni(YI, VI; slab=sl, subset=sub, control=CTL)).slab == ["-" * s for s in sl[sub]]
    @test influence(r).inf.slab == sl[sub]   # R: influence(r)$inf$slab
end

end # S2 vs R oracle
