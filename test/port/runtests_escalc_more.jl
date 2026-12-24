# SPDX-License-Identifier: GPL-2.0-only
# Supplemental escalc() oracle: every measure x vtype x correct, count measures x add/to/drop00.
# Oracle: test/port/oracle_escalc_more/oracle_escalc_more.json, written by tests/port/oracle_escalc_more/gen_oracle.R
# in the Python worktree (real R metafor 5.3-4, simulated inputs). yi and vi at rtol 1e-10 with exact NA positions;
# recorded R errors must raise an error with the same message (whitespace-normalised).
# Run: julia --project=. test/port/runtests_escalc_more.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const ORACLE = joinpath(@__DIR__, "oracle_escalc_more", "oracle_escalc_more.json")
const CASES = JSON.parsefile(ORACLE)["cases"]
const RTOL = 1e-10
const ATOL = 1e-12

# Documented exception (R-side numerical defect, not a port bug); see tests/port/test_escalc_more.py in the Python
# worktree. UCOR study 7 (ri = -0.053, ni = 18): R's gsl::hyperg_2F1 (gsl 2.1-9) returns 2F1(1/2,1/2;8;0.997191) =
# 1.0370573, above 2F1(1/2,1/2;8;1) = 1.0363284, which is impossible for a positive-term series; the 50-digit value is
# 1.03620720111444284862. Same for vtype "UB" (2F1(1,1;9;x)), and vtype "AV" spreads the error to every row (~1e-6).
# The port is checked against the 50-digit values (rtol 1e-13); R's numbers only within the size of the gsl error.
const GSL_ROW = 7
const YI_ROW7 = -0.053 * 1.0362072011144428486165224883740072446290374361161
const VI_UB_ROW7 = 0.070935385832484374216129585633132823105413307466465

isna(x) = x === nothing || ismissing(x) || (x isa AbstractFloat && isnan(x))
normws(s) = join(split(s), " ")
jvec(v) = v isa AbstractVector ? Any[x === nothing ? missing : x for x in v] : v
vtypes_of(case, k) = (vt = get(case["opts"], "vtype", "LS"); vt isa AbstractVector ? String.(vt) : fill(String(vt), k))
gsl_case(case) = case["measure"] == "UCOR" && !haskey(case, "error") && case["args"]["ni"][GSL_ROW] == 18

function rtols(case, col, k)
    rt = fill(RTOL, k)
    gsl_case(case) || return rt
    vts = vtypes_of(case, k)
    if col == "yi"
        rt[GSL_ROW] = 1e-3
    else
        "AV" in vts && fill!(rt, 1e-5)
        rt[GSL_ROW] = vts[GSL_ROW] in ("UB", "AV") ? 6e-2 : 1e-3
    end
    rt
end

function close_ok(got, want, rt)
    length(got) == length(want) || return false
    all(eachindex(want)) do i
        (isna(got[i]) || isna(want[i])) ? (isna(got[i]) && isna(want[i])) :
            abs(Float64(got[i]) - Float64(want[i])) <= ATOL + rt[i] * abs(Float64(want[i]))
    end
end

function run_case(case)
    kw = Pair{Symbol,Any}[Symbol(k) => jvec(v) for (k, v) in case["args"]]
    for (k, v) in case["opts"]
        push!(kw, Symbol(k) => (v isa AbstractVector ? String.(v) : v))
    end
    MP.escalc(case["measure"]; kw...)
end

fails = String[]
@testset "escalc option sweep vs R oracle" begin
    for case in CASES
        id = case["id"]
        err = nothing; res = nothing
        try
            res = with_logger(NullLogger()) do
                run_case(case)
            end
        catch e
            err = e
        end
        if haskey(case, "error")
            ok = err !== nothing
            if ok
                msg = err isa ArgumentError ? err.msg : sprint(showerror, err)
                ok = normws(msg) == normws(case["error"])
                ok || push!(fails, "$id: message \"$(first(msg, 120))\" want \"$(first(case["error"], 120))\"")
            else
                push!(fails, "$id: expected R error \"$(case["error"])\" but none raised")
            end
            @test ok
            continue
        end
        if err !== nothing
            push!(fails, "$id: unexpected error: $(first(sprint(showerror, err), 200))")
            @test false
            continue
        end
        k = length(case["yi"])
        ok = true
        for col in ("yi", "vi")
            got = col == "yi" ? res.yi : res.vi
            want = Any[x === nothing ? missing : x for x in case[col]]
            c = close_ok(collect(got), want, rtols(case, col, k))
            c || push!(fails, "$id: $col got $(collect(got)) want $(want)")
            ok &= c
        end
        if gsl_case(case)
            ok &= isapprox(res.yi[GSL_ROW], YI_ROW7; rtol=1e-13)
            vtypes_of(case, k)[GSL_ROW] == "UB" && (ok &= isapprox(res.vi[GSL_ROW], VI_UB_ROW7; rtol=1e-13))
        end
        @test ok
    end
end
println("cases: $(length(CASES)); failing: $(length(fails))")
foreach(println, first(fails, 40))
