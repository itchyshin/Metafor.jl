# SPDX-License-Identifier: GPL-2.0-only
# R 5.0-1 cross-check: conv_fivenum (mean/SD from five-number summaries) against
# test/port/oracle_r50/conv_fivenum_helper.json (metafor 5.0-1; generator make_conv_fivenum_helper.R; hand-made data).
# The oracle was generated with test=FALSE (skewness test off); NA (NaN) must match NA.
# Tolerance: rtol 1e-8 (atol 1e-10 near zero). Failures are recorded, never loosened.
# Grid: 7 summaries x methods (default, luo/wan/shi, hozo, bc, qe, mln, blue) x dist (norm, lnorm; lnorm only rows with min > 0).
# The oracle has errors for bc/qe/mln/blue with dist=norm (R packages estmeansd/metaBLUE absent); the port is expected
# to throw there too (NotImplementedInPort), which is checked as "both error". For lnorm, those methods fall back to luo/wan/shi.
# Run: julia --project=test/port test/port/runtests_r50_conv_fivenum_helper.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "load_estmeansd_addon.jl"))   # the optional add-on MetaforEstmeansd (qe, bc, mln)

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_r50", "conv_fivenum_helper" * get(ENV, "METAFOR_ORACLE_SUFFIX", "") * ".json"))
const IN = O["inputs"]; const OUT = O["outputs"]
const GRID = IN["grid"]
quiet(f) = with_logger(f, NullLogger())
tofl(v) = (v === nothing || v isa AbstractString) ? NaN : Float64(v)  # JSON NA/null/"NA" -> NaN

nfail = 0; npass = 0; failures = String[]
function record(id, ok, msg)
    global nfail, npass
    ok ? (npass += 1) : (nfail += 1; push!(failures, "$id: $msg"))
    println(rpad(ok ? "ok" : "FAIL", 5), rpad(id, 22), ok ? "" : msg)
    ok
end

@testset "R 5.0-1 conv_fivenum" begin
    for (key, e) in sort!(collect(OUT); by=first)
        meth, dist = split(key, "|")
        rows = dist == "lnorm" ? filter(r -> r["min"] > 0, GRID) : GRID
        col(k) = tofl.([r[k] for r in rows])
        local res
        err = nothing
        try
            res = quiet(() -> MP.conv_fivenum(; min=col("min"), q1=col("q1"), median=col("median"), q3=col("q3"),
                                              max=col("max"), n=col("n"), method=String(meth), dist=dist, test=false))
        catch ex
            err = first(first(split(sprint(showerror, ex), '\n')), 200)
        end
        # this 5.0-1 oracle was made without estmeansd / metaBLUE installed; the methods are translated since JLFIX15
        # and checked against R with the packages in runtests_jlfix15.jl (with the packages, R stops for bc/mln on this
        # grid, which has a non-positive value in row 3, with "Cannot use method with non-positive values ...")
        if !e["ok"] && occursin("Please install the", string(e["error"]))
            ok = meth in ("bc", "mln") ? (err !== nothing && occursin("Cannot use method with non-positive values (found in row 3).", err)) :
                 err === nothing
            record(key, ok, "Julia error: $err"); @test ok
            continue
        end
        if !e["ok"]
            ok = err !== nothing
            record(key, ok, "R errored (\"$(e["error"])\") but Julia returned a result")
            @test ok
            continue
        end
        if err !== nothing
            record(key, false, "Julia error: $err")
            @test false
            continue
        end
        for (j, nm) in enumerate(("mean", "sd"))
            g = Float64[ismissing(v) ? NaN : Float64(v) for v in res.cols[j]]
            x = tofl.(e[nm])
            okv = length(g) == length(x) && all(((a, b),) -> (isnan(a) && isnan(b)) || isapprox(a, b; rtol=1e-8, atol=1e-10), zip(g, x))
            msg = okv ? "" : "$nm: got $(first(g, min(5, length(g)))) expected $(first(x, 5)); max rel diff " *
                  string(length(g) == length(x) ? maximum(abs.(g .- x) ./ max.(abs.(x), 1e-10)) : "length mismatch")
            record("$key.$nm", okv, msg)
            @test okv
        end
    end
end
println("\nR 5.0-1 conv_fivenum: passed $npass, failed $nfail")
foreach(f -> println("  FAILED ", f), failures)
