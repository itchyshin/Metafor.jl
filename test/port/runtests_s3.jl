# SPDX-License-Identifier: GPL-2.0-only
# Slice S3 (dependent effects: vcalc, rma_mv, robust): compare Metafor against the golden oracle
# generated from R metafor 5.3-4 (planning/p5/oracle-s3.json; generator make-s3.R beside it).
# Data: test/port/data/*.csv, exported once from R (metadat 1.7-2, GPL >= 2; see src/port/PROVENANCE.md).
# Run: julia --project=. test/port/runtests_s3.jl   (from the repository root)

using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/p5/oracle-s3.json")
oracle = JSON.parsefile(ORACLE)

# ------------------------------------------------------------------ data (minimal CSV reader)
function readcsv(path)
    lines = filter(!isempty, readlines(path))
    hdr = [strip(h, '"') for h in split(lines[1], ',')]
    cols = [String[] for _ in hdr]
    for l in lines[2:end]
        parts = String[]
        for m in eachmatch(r"(?:^|,)(\"[^\"]*\"|[^,]*)", l)
            push!(parts, strip(m.captures[1], '"'))
        end
        for (j, v) in enumerate(parts)
            push!(cols[j], v)
        end
    end
    conv(v) = all(s -> tryparse(Float64, s) !== nothing, v) ?
        (all(s -> tryparse(Int, s) !== nothing, v) ? parse.(Int, v) : parse.(Float64, v)) : v
    return NamedTuple{Tuple(Symbol.(hdr))}(Tuple(conv(c) for c in cols))
end
const DATADIR = joinpath(@__DIR__, "data")
d1 = readcsv(joinpath(DATADIR, "dat.konstantopoulos2011.csv"))
d2 = readcsv(joinpath(DATADIR, "dat.berkey1998.csv"))
d3 = readcsv(joinpath(DATADIR, "dat.assink2016.csv"))

# ------------------------------------------------------------------ comparison helpers
# Default tolerances for estimated quantities: rtol 1e-6, atol 1e-8 (p-values purely relative).
# Exceptions are listed in TOL with the measured gap; they are documented in src/port/PROVENANCE.md (S3).
const RTOL = 1e-6
const ATOL = 1e-8
# R's nlminb() stops with parameter errors of ~1e-7 (UN) to ~3e-6 (HCS) because the likelihood is flat in
# some direction (R's UN and HCS fits of the same two-level model differ by 3e-6; this port's agree to 1e-10,
# and its log-likelihood is >= R's, higher by 3e-11 for HCS). The affected quantities below get a looser
# tolerance, about twice the measured gap; p-values and chi-square tails amplify relative errors by |z|.
const TOL = Dict{String,Tuple{Float64,Float64}}(
    "berkey-UN/pval" => (5e-6, 0.0),        # measured gap 2.6e-6
    "berkey-UN/fit.ML" => (5e-6, 1e-8),     # 2.2e-6 (ML likelihood evaluated at R's inexact REML estimates)
    "berkey-UN-ML/QMp" => (1e-5, 0.0),      # 4.6e-6 (QMp ~ 1e-34: relative error amplified by QM)
    "berkey-HCS/se" => (5e-6, 1e-8),        # 2.0e-6
    "berkey-HCS/zval" => (4e-6, 1e-8),      # 1.9e-6
    "berkey-HCS/pval" => (1.5e-4, 0.0),     # 6.9e-5
    "berkey-HCS/ci.ub" => (2.5e-6, 1e-8),   # 1.05e-6
    "berkey-HCS/tau2" => (1.2e-5, 1e-8),    # 5.7e-6
    "berkey-HCS/QMp" => (6e-5, 0.0),        # 2.6e-5
    "berkey-HCS/fit.ML" => (8e-6, 1e-8),    # 4.0e-6
    "berkey-HCS/vb" => (8e-6, 1e-8),        # 4.1e-6
)
const PFIELDS = ("pval", "QEp", "QMp")
tol(id, f) = get(TOL, "$id/$f", (RTOL, f in PFIELDS ? 0.0 : ATOL))
vec1(x) = x isa AbstractVector ? Float64[v === nothing ? NaN : v for v in x] : Float64[x === nothing ? NaN : x]
const GAPS = Dict{String,Float64}()   # measured max relative gaps (printed at the end)
function near(got, want, id, f; show=true)
    rt, at = tol(id, f)
    g = got isa Number ? [float(got)] : Float64[ismissing(v) ? NaN : v for v in got]
    w = vec1(want)
    length(g) == length(w) || (show && @info "length mismatch" id f got=g want=w; return false)
    gap = maximum(i -> (isnan(g[i]) && isnan(w[i])) ? 0.0 : abs(g[i] - w[i]) / max(abs(w[i]), at), eachindex(g))
    GAPS["$id/$f"] = gap
    ok = all(i -> (isnan(g[i]) && isnan(w[i])) || isapprox(g[i], w[i]; rtol=rt, atol=at), eachindex(g))
    ok || (show && @info "mismatch" id f got=g want=w maxrel=gap)
    return ok
end
quiet(f) = with_logger(f, NullLogger())
int_env(k, d) = parse(Int, get(ENV, k, string(d)))

# ------------------------------------------------------------------ the fits (arguments from make-s3.R)
V2 = quiet(() -> vcalc(1, d2.author; rvars=[:v1i, :v2i], data=d2))
V3 = quiet(() -> vcalc(d3.vi, d3.study; obs=d3.esid, rho=0.6))
fits = Dict{String,Function}(
    "kon-REML" => () -> rma_mv(d1.yi, d1.vi; random="~ 1 | district/school", data=d1),
    "kon-ML" => () -> rma_mv(d1.yi, d1.vi; random="~ 1 | district/school", data=d1, method="ML"),
    "kon-mods-year" => () -> rma_mv(d1.yi, d1.vi; mods="~ year", random="~ 1 | district/school", data=d1),
    "kon-t-contain" => () -> rma_mv(d1.yi, d1.vi; random="~ 1 | district/school", data=d1, test="t", dfs="contain"),
    "berkey-UN" => () -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=d2),
    "berkey-UN-ML" => () -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=d2, method="ML"),
    "berkey-CS" => () -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_="CS", data=d2),
    "berkey-HCS" => () -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_="HCS", data=d2),
    "assink-REML" => () -> rma_mv(d3.yi, V3; random="~ 1 | study/esid", data=d3),
    "assink-mods" => () -> rma_mv(d3.yi, V3; mods="~ deltype", random="~ 1 | study/esid", data=d3),
    "assink-t-contain" => () -> rma_mv(d3.yi, V3; random="~ 1 | study/esid", data=d3, test="t", dfs="contain"),
)
f3 = quiet(fits["assink-REML"])
fits["assink-robust-classical"] = () -> robust(f3, d3.study; clubSandwich=false)
fits["assink-robust-noadjust"] = () -> robust(f3, d3.study; adjust=false, clubSandwich=false)

function check_case(r, c, id)
    @test r isa RmaMv
    @test r.k == c["k"] && r.p == c["p"]
    @test r.test == c["test"]
    @test r.struct_ == c["struct"]
    for (f, fld) in (("beta", :beta), ("se", :se), ("zval", :zval), ("pval", :pval), ("ci.lb", :ci_lb), ("ci.ub", :ci_ub),
                     ("sigma2", :sigma2), ("tau2", :tau2), ("rho", :rho), ("gamma2", :gamma2), ("phi", :phi),
                     ("QE", :QE), ("QEp", :QEp), ("QM", :QM), ("QMp", :QMp))
        @test near(getfield(r, fld), c[f], id, f)
    end
    if c["dfs"] === nothing
        @test r.dfs isa AbstractString
    else
        @test r.dfs == c["dfs"]
    end
    # s.nlevels / g.nlevels.k: absent (empty JSON object) in R when NULL
    if c["s.nlevels"] isa AbstractDict
        @test isempty(r.s_nlevels)
    else
        @test r.s_nlevels == c["s.nlevels"]
    end
    @test c["g.nlevels.k"] isa AbstractDict && isempty(c["g.nlevels.k"])   # R has no such field (it is g.levels.k)
    @test near(logLik(r), c["ll"], id, "ll")
    @test near(r.fit_stats.ML, c["fit"]["ML"], id, "fit.ML")
    @test near(r.fit_stats.REML, c["fit"]["REML"], id, "fit.REML")
    @test near(vec(r.vb), c["vb"], id, "vb")
end

@testset "S3 vs R oracle" begin

@testset "vcalc" begin
    c = only(filter(c -> c["id"] == "berkey-UN", oracle["cases"]))
    @test size(V2) == (10, 10) && V2 isa Matrix{Float64}
    @test isapprox(vec(V2), vec(reduce(vcat, (Float64.(r)' for r in c["V"]))); rtol=1e-10, atol=0)
    c = only(filter(c -> c["id"] == "assink-REML", oracle["cases"]))
    @test size(V3) == (100, 100) && V3 isa Matrix{Float64}
    @test isapprox([V3[i, i] for i in 1:100], Float64.(c["V.diag"]); rtol=1e-10)
    @test isapprox(sum(V3), c["V.sum"]; rtol=1e-10)
    @test count(!=(0), V3) == c["V.nonzero"]
    vc = oracle["vcalc"]
    V4 = vcalc(d3.vi, d3.study; obs=d3.esid, rho=0.3)
    V5 = vcalc(d3.vi, d3.study; time1=d3.esid, phi=0.9, rho=0.4)
    @test isapprox(sum(V4), vc["rho03_sum"]; rtol=1e-10)
    @test isapprox([V4[i, i] for i in 1:100], Float64.(vc["rho03_diag"]); rtol=1e-10)
    @test isapprox(sum(V5), vc["phi_sum"]; rtol=1e-10)
    @test isapprox([V5[i, i] for i in 1:100], Float64.(vc["phi_diag"]); rtol=1e-10)
    @test isapprox(V3, V3'; rtol=1e-14) && isapprox(V5, V5'; rtol=1e-14)   # S %*% R %*% S is symmetric up to round-off
    @test vcalc(d3.vi, d3.study; sparse=true) == vcalc(d3.vi, d3.study)   # sparse accepted, same dense values
end

@testset "rma_mv / robust vs R oracle" begin
    for c in oracle["cases"]
        id = c["id"]
        haskey(fits, id) || continue
        @testset "$id" begin
            r = quiet(fits[id])
            check_case(r, c, id)
        end
    end
end

@testset "log-likelihood at R's variance components (separates likelihood from optimiser)" begin
    # R's own estimates are passed as fixed values: no optimisation, only the likelihood and the GLS step run
    at(id, f) = (c = only(filter(c -> c["id"] == id, oracle["cases"])); (c, quiet(f)))
    for (id, mk) in (
        "kon-REML" => (c -> rma_mv(d1.yi, d1.vi; random="~ 1 | district/school", data=d1, sigma2=Float64.(c["sigma2"]))),
        "kon-ML" => (c -> rma_mv(d1.yi, d1.vi; random="~ 1 | district/school", data=d1, method="ML", sigma2=Float64.(c["sigma2"]))),
        "assink-REML" => (c -> rma_mv(d3.yi, V3; random="~ 1 | study/esid", data=d3, sigma2=Float64.(c["sigma2"]))),
        "assink-mods" => (c -> rma_mv(d3.yi, V3; mods="~ deltype", random="~ 1 | study/esid", data=d3, sigma2=Float64.(c["sigma2"]))),
        "berkey-UN" => (c -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=d2,
                                    tau2=Float64.(c["tau2"]), rho=Float64.(vec1(c["rho"])))),
        "berkey-UN-ML" => (c -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=d2, method="ML",
                                       tau2=Float64.(c["tau2"]), rho=Float64.(vec1(c["rho"])))),
        "berkey-CS" => (c -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_="CS", data=d2,
                                    tau2=Float64.(vec1(c["tau2"])), rho=Float64.(vec1(c["rho"])))),
        "berkey-HCS" => (c -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_="HCS", data=d2,
                                     tau2=Float64.(c["tau2"]), rho=Float64.(vec1(c["rho"])))))
        c = only(filter(c -> c["id"] == id, oracle["cases"]))
        r = quiet(() -> mk(c))
        @test isapprox(logLik(r), c["ll"]; rtol=0, atol=1e-8)
        @test isapprox(r.beta, vec1(c["beta"]); rtol=1e-8, atol=1e-10)
        @test isapprox(vec(r.vb), vec1(c["vb"]); rtol=1e-8, atol=1e-12)
        @test isapprox(r.QM, c["QM"]; rtol=1e-8)
        # ll and deviance only: AIC/BIC/AICc count the *estimated* components, and these are fixed here
        @test isapprox(r.fit_stats.ML[1:2], Float64.(c["fit"]["ML"][1:2]); rtol=1e-8, atol=1e-8)
        @test isapprox(r.fit_stats.REML[1:2], Float64.(c["fit"]["REML"][1:2]); rtol=1e-8, atol=1e-8)
        GAPS["at-R/$id/ll"] = abs(logLik(r) - c["ll"])
    end
end

@testset "the optimiser reaches a likelihood at least as high as R's" begin
    for id in ("kon-REML", "kon-ML", "kon-mods-year", "berkey-UN", "berkey-UN-ML", "berkey-CS", "berkey-HCS", "assink-REML", "assink-mods")
        c = only(filter(c -> c["id"] == id, oracle["cases"]))
        r = quiet(fits[id])
        @test logLik(r) >= c["ll"] - 1e-10
        GAPS["ll-gain/$id"] = logLik(r) - c["ll"]
    end
end

@testset "HCS and UN agree for two inner levels" begin
    # Default optimizer nlminb (R's algorithm, the PORT routine DRMNF): the fits stop where R's stop, and R's own UN and
    # HCS fits of this model differ by 3e-6 in tau2 (see the note above TOL).
    un = quiet(fits["berkey-UN"]); hcs = quiet(fits["berkey-HCS"])
    @test isapprox(un.tau2, hcs.tau2; rtol=1e-5) && isapprox(un.rho, hcs.rho; rtol=1e-5)
    @test isapprox(logLik(un), logLik(hcs); atol=1e-9)
    # The stand-in optimizer (used for the optimizers that are not translated, here "nlm") reaches the true optimum: this
    # is the check the test made before nlminb was translated, at the same tolerances.
    standin(st) = quiet(() -> rma_mv(d2.yi, V2; mods="~ outcome - 1", random="~ outcome | trial", struct_=st, data=d2,
                                 control=Dict("optimizer" => "nlm")))
    un2 = standin("UN"); hcs2 = standin("HCS")
    @test isapprox(un2.tau2, hcs2.tau2; rtol=1e-8) && isapprox(un2.rho, hcs2.rho; rtol=1e-8)
    @test isapprox(logLik(un2), logLik(hcs2); atol=1e-10)
    @test un2.opt_res.gradnorm < 1e-8 && hcs2.opt_res.gradnorm < 1e-8
end

@testset "predict" begin
    f_mods = quiet(fits["assink-mods"])
    p = predict(f3)
    @test near(p.pred, oracle["predict"]["pred"][1], "predict", "pred")
    @test near(p.se, oracle["predict"]["se"][1], "predict", "se")
    @test length(p.pred) == 1
    pm = predict(f_mods; newmods=[1, 0, 0])
    for f in ("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")
        @test near(getfield(pm, Symbol(replace(f, "." => "_"))), oracle["predict.mod"][f], "predict.mod", f)
    end
    # fitted values for models with moderators: one per row
    @test length(predict(f_mods).pred) == 100
end

@testset "API and not-ported errors" begin
    r = quiet(fits["berkey-UN"])
    @test r.g_nlevels_k == r.g_levels_k == [5, 5]
    @test r.g_nlevels == [2, 5] && r.g_levels_f == ["AL", "PD"] && r.coefnames == ["outcomeAL", "outcomePD"]
    @test size(r.G) == (2, 2) && r.G[1, 1] ≈ r.tau2[1] && r.G[1, 2] ≈ r.rho[1] * sqrt(r.tau2[1] * r.tau2[2])
    @test fitstats(r).REML == r.fit_stats.REML
    # robust(clubSandwich=true) is implemented (src/port/robust.jl, RobustCore): small made-up input, 4 clusters
    let yi = [0.1, 0.3, 0.25, 0.5, 0.4, 0.6, 0.2, 0.35], vi = [0.04, 0.05, 0.03, 0.06, 0.04, 0.05, 0.04, 0.03],
        cl = [1, 1, 2, 2, 3, 3, 4, 4]
        fm = quiet(() -> rma_mv(yi, vi; random="~ 1 | cl/id", data=(yi=yi, vi=vi, cl=cl, id=1:8)))
        rc = quiet(() -> robust(fm, cl; clubSandwich=true))
        rk = quiet(() -> robust(fm, cl; clubSandwich=false))
        @test rc isa Metafor.RmaMv
        @test all(isfinite, rc.se) && all(rc.se .> 0) && all(0 .<= rc.pval .<= 1)
        @test rc.beta ≈ fm.beta                      # point estimates are unchanged
        @test rc.ddf[1] != rk.ddf[1] && 0 < rc.ddf[1] < rk.ddf[1]   # Satterthwaite df, not n - p
        @test rc.se[1] != rk.se[1]                   # CR2 differs from the classical CR1 sandwich
    end
    # W= and struct AR are now implemented (checked in runtests_rma_mv.jl); optbeta since JLFIX12 (runtests_jlfix12.jl)
    @test quiet(() -> rma_mv(d1.yi, d1.vi; random="~ 1 | district", data=d1, optbeta=true)) isa Metafor.RmaMv
    @test_throws ArgumentError robust(f3, d3.study[1:10])
end

@testset "measured gaps (informational)" begin
println("\nMeasured gaps (max relative |got - R|) per case/quantity, largest first:")
    for (k, v) in sort(collect(GAPS); by=x -> -x[2])[1:min(int_env("S3_GAPS", 25), length(GAPS))]
        println("  ", rpad(k, 36), v)
    end
    @test true
end

end # S3 testset
