# SPDX-License-Identifier: GPL-2.0-only
# R 5.0-1 cross-check: model.matrix of rma.uni / rma.mv fits and reporter() behaviour
# against test/port/oracle_r50/design_matrix_and_reporter_text.json (metafor 5.0-1, R 4.6.0; generator make_design_matrix_and_reporter_text.R; simulated data only).
# Tolerance: rtol 1e-8 (atol 1e-10 for values near zero). Failures are recorded, never loosened. Column names and nrow are compared exactly.
# reporter(): the Julia port runs R's argument/model checks and writes the R Markdown file; it does not render it (needs
# R, rmarkdown, pandoc), so for the intercept-only case the numbers of the rendered-HTML text are compared.
# Run: julia --project=test/port test/port/runtests_r50_design_matrix_and_reporter_text.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_r50", "design_matrix_and_reporter_text" * get(ENV, "METAFOR_ORACLE_SUFFIX", "") * ".json"))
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

# reporter(): intercept-only case. The port writes the R Markdown file; rendering it needs R, rmarkdown and pandoc, so the
# rendered-HTML text of the oracle is compared through the numbers in the Methods and Results sections (in order).
# The exact text of the .rmd file is compared with R's .rmd in runtests_jlgap4_reporter_rmd.jl.
let id = "reporter_intercept_only"
    fit = quiet(() -> MP.rma_uni(D.yi, D.vi; data=D, method="REML"))
    path = try
        quiet(() -> MP.reporter(fit; open=false, verbose=false, dir=mktempdir(), name="res0"))
    catch e
        "error: " * first(split(sprint(showerror, e), '\n'))
    end
    if !(path isa AbstractString && isfile(path))
        record(id, "text", false, "reporter() returned: $path")
    else
        txt = read(path, String)
        a = split(split(txt, "## Methods")[2], "## Notes")[1]
        a = replace(a, r"The analysis was carried out using Julia.*?\[@viechtbauer2010a\]\. ?" => "")
        ex = join(OUT["reporter_rmd"]["intercept_only"], "\n")
        b = split(split(ex, "Methods\n")[2], "\nNotes\n")[1]
        b = replace(b, r"The analysis was\s+carried out using R \(version[^)]*\).*?\(Viechtbauer, 2010\)\.\s*" => "")
        # drop the reference-style numbers (dates in citations, the confidence level) and compare the decimals
        nums(t) = [m.match for m in eachmatch(r"-?\d+\.\d{4}", t)]
        record(id, "numbers", nums(a) == nums(b) && length(nums(a)) >= 12, "got $(nums(a)) expected $(nums(b))")
    end
end

println("\npass=$npass fail=$nfail notported=$nnotported")
foreach(f -> println("  FAIL ", f), failures)
@testset "r50 design matrix and reporter text" begin
    @test nfail == 0
end
