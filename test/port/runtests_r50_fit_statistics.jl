# SPDX-License-Identifier: GPL-2.0-only
# R 5.0-1 cross-check: fit statistics (AIC, BIC, logLik, deviance, nobs, df_residual, fitted, matreg_AIC, matreg_BIC)
# against test/port/oracle_r50/fit_statistics.json (metafor 5.0-1, R 4.6.0; generator make_fit_statistics.R; simulated data only).
# Tolerance: rtol 1e-8 (atol 1e-10 for values near zero). Failures are recorded, never loosened. nobs is compared exactly.
# Not covered: AICc, multi-model AIC/BIC, REML=TRUE/FALSE overrides.
# Run: julia --project=test/port test/port/runtests_r50_fit_statistics.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_r50", "fit_statistics" * get(ENV, "METAFOR_ORACLE_SUFFIX", "") * ".json"))
const IN = O["inputs"]; const OUT = O["outputs"]
col(rows, k) = [Float64(r[k]) for r in rows]
const D = (yi=col(IN["dat"], "yi"), vi=col(IN["dat"], "vi"), mod1=col(IN["dat"], "mod1"), mod2=col(IN["dat"], "mod2"),
           study=Int.(col(IN["dat"], "study")), grp=Int.(col(IN["dat"], "grp")))
const T = (ai=Int.(col(IN["tab"], "ai")), bi=Int.(col(IN["tab"], "bi")), ci=Int.(col(IN["tab"], "ci")), di=Int.(col(IN["tab"], "di")))
const RM = reduce(hcat, [Float64.(r) for r in IN["R"]])' |> Matrix   # rows of the JSON matrix
const RNAMES = ["y", "x1", "x2"]

quiet(f) = with_logger(f, NullLogger())
FITS = Dict{String,Function}(
    "rma_FE"        => () -> MP.rma_uni(D.yi, D.vi; data=D, method="FE"),
    "rma_REML"      => () -> MP.rma_uni(D.yi, D.vi; data=D, method="REML"),
    "rma_ML"        => () -> MP.rma_uni(D.yi, D.vi; data=D, method="ML"),
    "rma_REML_mods" => () -> MP.rma_uni(D.yi, D.vi; mods="~ mod1 + mod2", data=D, method="REML"),
    "rma_ML_mods"   => () -> MP.rma_uni(D.yi, D.vi; mods="~ mod1 + mod2", data=D, method="ML"),
    "rma_FE_mods"   => () -> MP.rma_uni(D.yi, D.vi; mods="~ mod1", data=D, method="FE"),
    "rma_mv"        => () -> MP.rma_mv(D.yi, D.vi; random="~ 1 | study", data=D, method="REML"),
    "rma_mv_ML"     => () -> MP.rma_mv(D.yi, D.vi; mods="~ mod1", random=["~ 1 | grp", "~ 1 | study"], data=D, method="ML"),
    "rma_mh"        => () -> MP.rma_mh(; ai=T.ai, bi=T.bi, ci=T.ci, di=T.di),
    "rma_peto"      => () -> MP.rma_peto(; ai=T.ai, bi=T.bi, ci=T.ci, di=T.di),
)

nfail = 0; npass = 0; failures = String[]
function check(id, name, f, expected; exact=false)
    global nfail, npass
    ok = false; msg = ""
    try
        got = quiet(f)
        got = got isa NamedTuple && haskey(got, :location) ? got.location : got
        if expected isa AbstractVector
            g = Float64.(collect(got)); e = Float64.(expected)
            ok = length(g) == length(e) && all(isapprox.(g, e; rtol=1e-8, atol=1e-10))
            ok || (msg = "got $(first(g, min(3, length(g)))).. expected $(first(e, 3))..")
        elseif exact
            ok = got == expected; ok || (msg = "got $got expected $expected")
        else
            ok = isapprox(Float64(got), Float64(expected); rtol=1e-8, atol=1e-10)
            ok || (msg = "got $got expected $expected (rel diff $(abs(got - expected) / abs(expected)))")
        end
    catch e
        msg = "error: " * first(first(split(sprint(showerror, e), '\n')), 200)
    end
    ok ? (npass += 1) : (nfail += 1; push!(failures, "$id.$name: $msg"))
    println(rpad(ok ? "ok" : "FAIL", 5), rpad(id, 15), rpad(name, 12), ok ? "" : msg)
    return ok
end

@testset "R 5.0-1 fit statistics" begin
    for (id, mk) in sort!(collect(FITS); by=first)
        e = OUT[id]
        local res
        try
            res = quiet(mk)
        catch err
            global nfail += 1; push!(failures, "$id: fit failed: " * first(first(split(sprint(showerror, err), '\n')), 200))
            println("FAIL ", id, " fit failed: ", sprint(showerror, err)[1:min(end, 200)])
            @test false
            continue
        end
        r = Ref(true)
        r[] &= check(id, "AIC", () -> MP.AIC(res), e["AIC"])
        r[] &= check(id, "BIC", () -> MP.BIC(res), e["BIC"])
        r[] &= check(id, "logLik", () -> MP.logLik(res), e["logLik"]["value"])
        r[] &= check(id, "logLik.df", () -> res.parms, e["logLik"]["df"]; exact=true)
        r[] &= check(id, "deviance", () -> MP.deviance(res), e["deviance"])
        r[] &= check(id, "nobs", () -> MP.nobs(res), e["nobs"]; exact=true)
        r[] &= check(id, "df_residual", () -> MP.df_residual(res), e["df_residual"])
        r[] &= check(id, "fitted", () -> MP.fitted(res), e["fitted"])
        @test r[]
    end
    # matreg: y ~ x1 + x2 from the simulated correlation matrix, n = 200
    mr = quiet(() -> MP.matreg("y", ["x1", "x2"]; R=(mat=RM, names=RNAMES), n=IN["n_matreg"]))
    e = OUT["matreg"]
    r = Ref(true)
    r[] &= check("matreg", "AIC", () -> MP.matreg_AIC(mr), e["AIC"])
    r[] &= check("matreg", "BIC", () -> MP.matreg_BIC(mr), e["BIC"])
    r[] &= check("matreg", "logLik", () -> MP.logLik(mr), e["logLik"]["value"])
    @test r[]
end
println("\nR 5.0-1 fit statistics: passed $npass, failed $nfail")
foreach(f -> println("  FAILED ", f), failures)
