# SPDX-License-Identifier: GPL-2.0-or-later
# R 5.0-1 cross-check: model.matrix of rma.uni / rma.mv fits and reporter() behaviour
# against test/port/oracle_r50/design_matrix_and_reporter_text.json (metafor 5.0-1, R 4.6.0; generator make_design_matrix_and_reporter_text.R; simulated data only).
# Tolerance: rtol 1e-8 (atol 1e-10 for values near zero). Failures are recorded, never loosened. Column names and nrow are compared exactly.
# reporter(): the Julia port runs R's argument/model checks only; it does not render the R Markdown report, so the
# 133-line rendered-HTML text of the intercept-only case cannot be compared (recorded as NOT PORTED, not as pass).
# Run: julia --project=test/port test/port/runtests_r50_design_matrix_and_reporter_text.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_r50", "design_matrix_and_reporter_text.json"))
const IN = O["inputs"]; const OUT = O["outputs"]
const D = (yi=Float64.(IN["data"]["yi"]), vi=Float64.(IN["data"]["vi"]), x1=Float64.(IN["data"]["x1"]),
           x2=String.(IN["x2"]), study=Int.(IN["study"]))

quiet(f) = with_logger(f, NullLogger())
fitcase(fn, mods) = fn == "rma.uni" ? MP.rma_uni(D.yi, D.vi; mods=mods, data=D, method="REML") :
                                      MP.rma_mv(D.yi, D.vi; mods=mods, random="~ 1 | study", data=D, method="REML")

nfail = 0; npass = 0; nnotported = 0; failures = String[]
function record(id, name, ok, msg="")
    global nfail, npass
    ok ? (npass += 1) : (nfail += 1; push!(failures, "$id.$name: $msg"))
    println(rpad(ok ? "ok" : "FAIL", 5), rpad(id, 22), rpad(name, 10), ok ? "" : msg)
end

for (i, c) in enumerate(OUT["model_matrix"])
    id = "mm$(i)_$(c["fn"])_$(c["formula"])"
    local fit
    try
        fit = quiet(() -> fitcase(c["fn"], c["formula"]))
    catch e
        record(id, "fit", false, "error: " * first(first(split(sprint(showerror, e), '\n')), 200)); continue
    end
    X = fit.X
    record(id, "colnames", String.(fit.coefnames) == String.(c["colnames"]), "got $(fit.coefnames) expected $(c["colnames"])")
    record(id, "nrow", size(X, 1) == c["nrow"], "got $(size(X, 1)) expected $(c["nrow"])")
    E = Matrix{Float64}(reduce(hcat, [Float64.(r) for r in c["matrix"]])')
    ok = size(X) == size(E) && all(isapprox.(X, E; rtol=1e-8, atol=1e-10))
    record(id, "matrix", ok, ok ? "" : "size $(size(X)) vs $(size(E)); max abs diff " *
           (size(X) == size(E) ? string(maximum(abs.(X .- E))) : "n/a"))
end

# reporter(): moderator models are refused with R's error text
let r = OUT["reporter_rmd"], id = "reporter_mods_x1"
    msg = try
        quiet(() -> MP.reporter(fitcase("rma.uni", "~x1"); open=false)); "no error"
    catch e
        e isa ErrorException ? e.msg : "wrong exception " * string(typeof(e))
    end
    # the oracle string is "ERROR: <text>" (conditionMessage prefixed by the generator)
    exp = replace(String(r["mods_x1"]), r"^ERROR:\s*" => "")
    record(id, "message", msg == exp, "got \"$msg\" expected \"$exp\"")
end

# reporter(): intercept-only case -- rendering is not ported
let id = "reporter_intercept_only"
    global nnotported
    fit = quiet(() -> MP.rma_uni(D.yi, D.vi; data=D, method="REML"))
    r = try
        quiet(() -> MP.reporter(fit; open=false)); "rendered"
    catch e
        e isa MP.NotImplementedInPort ? "notported" : "error: " * first(split(sprint(showerror, e), '\n'))
    end
    if r == "notported"
        nnotported += 1
        println(rpad("NOTP", 5), rpad(id, 22), "text (", length(OUT["reporter_rmd"]["intercept_only"]), " lines) not comparable: reporter() does not render")
    else
        record(id, "text", false, "reporter() returned: $r (rendered text comparison not implemented in this test)")
    end
end

println("\npass=$npass fail=$nfail notported=$nnotported")
foreach(f -> println("  FAIL ", f), failures)
@testset "r50 design matrix and reporter text" begin
    @test nfail == 0
end
