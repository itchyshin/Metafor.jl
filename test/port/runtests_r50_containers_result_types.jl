# SPDX-License-Identifier: GPL-2.0-only
# R 5.0-1 cross-check: ListRma-type results (cumul, leave1out, permutest names, list.rma structure)
# against test/port/oracle_r50/containers_result_types.json (metafor 5.0-1; generator make_containers_result_types.R; simulated data only).
# Tolerance: rtol 1e-8 (atol 1e-10 for values near zero). Failures are recorded, never loosened.
# Name sets are compared as sets after mapping R's "." to Julia's "_" for permutest fields.
# Not covered: golden JSON holds no values for cumul zval/pval/ci/Q/Qp/k (R's `cu$QE` is NULL, the slot is `Q`), and no
# permutest numbers (random permutations, R's RNG is not reproducible). Other outputs in the JSON (Escalc, RmaUni, ...) belong to other files.
# Run: julia --project=test/port test/port/runtests_r50_containers_result_types.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_r50", "containers_result_types" * get(ENV, "METAFOR_ORACLE_SUFFIX", "") * ".json"))
const IN = O["inputs"]; const L = O["outputs"]["ListRma"]
colf(k) = Float64.(IN["dat"][k])
const D = (yi=colf("yi"), vi=colf("vi"), mod1=colf("mod1"), study=Int.(colf("study")), grp=Int.(colf("grp")))

quiet(f) = with_logger(f, NullLogger())
nfail = 0; npass = 0; failures = String[]
function record(id, ok, msg="")
    global nfail, npass
    ok ? (npass += 1) : (nfail += 1; push!(failures, "$id: $msg"))
    println(rpad(ok ? "ok" : "FAIL", 5), rpad(id, 30), ok ? "" : msg)
    ok
end
function check(id, f, expected; exact=false)
    ok = false; msg = ""
    try
        got = quiet(f)
        if expected isa AbstractVector
            g = Float64.(collect(got)); e = Float64.(expected)
            ok = length(g) == length(e) && all(isapprox.(g, e; rtol=1e-8, atol=1e-10))
            ok || (msg = "got $(first(g, min(3, length(g)))).. expected $(first(e, 3))..  maxrel=" *
                   (length(g) == length(e) ? string(maximum(abs.(g .- e) ./ max.(abs.(e), 1e-10))) : "length $(length(g)) vs $(length(e))"))
        elseif exact
            ok = got == expected; ok || (msg = "got $got expected $expected")
        else
            ok = isapprox(Float64(got), Float64(expected); rtol=1e-8, atol=1e-10)
            ok || (msg = "got $got expected $expected")
        end
    catch e
        msg = "error: " * first(first(split(sprint(showerror, e), '\n')), 200)
    end
    record(id, ok, msg)
end
function checknames(id, got, expected)
    g = Set(String.(got)); e = Set(String.(expected))
    ok = g == e
    record(id, ok, ok ? "" : "missing in Julia: $(sort(collect(setdiff(e, g)))); extra in Julia: $(sort(collect(setdiff(g, e))))")
end

@testset "R 5.0-1 ListRma results" begin
    rf = quiet(() -> MP.rma_uni(D.yi, D.vi; data=D, method="REML"))
    # ---- cumul (order = yi)
    cu = quiet(() -> MP.cumul(rf; order=D.yi))
    e = L["cumul"]
    @test check("cumul.n_studies", () -> length(cu["estimate"]), e["n_studies"]; exact=true)
    @test check("cumul.estimate", () -> cu["estimate"], e["estimate"])
    @test check("cumul.se", () -> cu["se"], e["se"])
    @test check("cumul.tau2", () -> cu["tau2"], e["tau2"])
    @test check("cumul.I2", () -> cu["I2"], e["I2"])
    @test check("cumul.H2", () -> cu["H2"], e["H2"])
    @test checknames("cumul.names", keys(cu), e["names"])
    # ---- leave1out
    l1 = quiet(() -> MP.leave1out(rf))
    e = L["leave1out"]
    @test check("leave1out.estimate", () -> l1["estimate"], e["estimate"])
    @test check("leave1out.se", () -> l1["se"], e["se"])
    @test check("leave1out.tau2", () -> l1["tau2"], e["tau2"])
    @test checknames("leave1out.names", keys(l1), e["names"])
    # ---- permutest names (R "." -> Julia "_"); iter=200 random permutations
    pt = quiet(() -> MP.permutest(MP.rma_uni(D.yi, D.vi; mods="~ mod1", data=D); exact=false, iter=200))
    @test record("permutest.class", string(nameof(typeof(pt))) == "PermutestRmaUni", "got $(nameof(typeof(pt))) (R: $(L["permutest_class"]))")
    @test checknames("permutest.names", String.(propertynames(pt)), replace.(String.(L["permutest_names"]), "." => "_"))
    # ---- list.rma structure
    lr = L["rma_list_structure"]
    rl = quiet(() -> MP.RmaList((; var"1"=rf, var"2"=rf)))
    @test record("list.rma.class", getfield(rl, :cls) == lr["class"], "got $(getfield(rl, :cls)) expected $(lr["class"])")
    @test record("list.rma.length", length(keys(rl)) == lr["length"], "got $(length(keys(rl))) expected $(lr["length"])")
    @test record("list.rma.slot_class", all(s -> s isa MP.RmaUni, [rl[:var"1"], rl[:var"2"]]), "slots are not RmaUni (R: $(lr["slots"][1]["class"]))")
end

println("\nR 5.0-1 containers/ListRma: $npass passed, $nfail failed")
for f in failures; println("  FAIL ", f); end
