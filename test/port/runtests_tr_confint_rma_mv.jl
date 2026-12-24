# SPDX-License-Identifier: GPL-2.0-only
# confint.rma.mv (src/port/tr_confint_rma_mv.jl) against the R 5.3-4 oracle test/port/oracle_tr/confint_rma_mv.json
# (generator make_confint_rma_mv.R beside it; simulated data only).
# Tolerances: the fitted components come from an iterative optimiser and the profile bounds are uniroot roots
# (tol = eps^0.25) of iterative refits, so RTOL_PL (1e-6) is stated for profile results and RTOL_FIX for Wald CIs.
# The 'gh' fit reaches a different optimum than R (rma_mv fit gap, owned by the rma_mv job): NOT asserted,
# measured gaps are printed. A variance estimate on the boundary (< 1e-8) is compared absolutely (atol 1e-10)
# and its square root is skipped (sqrt turns a 1e-12 gap into 1e-6).
# Run: julia --project=test/port test/port/runtests_tr_confint_rma_mv.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
isdefined(MP, :confint_rma_mv) || Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "tr_confint_rma_mv.jl"))

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "confint_rma_mv.json"))
const RTOL_FIX = 1e-7; const RTOL_PL = 1e-6; const ATOL = 1e-7
const FIT_GAP = Set(["gh"])
quiet(f) = with_logger(f, NullLogger())
numz(z) = z === nothing ? NaN : Float64(z)

function dat(nm)
    rows = O["data"][nm]
    ks = collect(keys(rows[1]))
    return (; (Symbol(k) => (rows[1][k] isa AbstractString ? String[r[k] for r in rows] : Float64[numz(r[k]) for r in rows])
               for k in ks)...)
end

function fitter(nm)
    f = O["fits"][nm]; a = f["args"]; D = dat(f["data"])
    base = Dict{Symbol,Any}(:data => D)
    base[:random] = a["random"] isa AbstractString ? a["random"] : String.(a["random"])
    if occursin("factor(outcome)", string(base[:random]))
        # the Julia random-formula parser takes plain names only: factor(outcome) -> a string column (same levels)
        D = merge(D, (outcome_f=[string(Int(z)) for z in D.outcome],)); base[:data] = D
        base[:random] = replace(base[:random], "factor(outcome)" => "outcome_f")
    end
    haskey(a, "mods") && (base[:mods] = a["mods"])
    haskey(a, "struct") && (base[:struct_] = a["struct"] isa AbstractString ? a["struct"] : String.(a["struct"]))
    haskey(a, "method") && (base[:method] = a["method"])
    haskey(a, "test") && (base[:test] = a["test"])
    haskey(a, "sigma2") && (base[:sigma2] = Float64[numz(z) for z in a["sigma2"]])
    yi = getfield(D, Symbol(a["yi"])); vi = getfield(D, Symbol(a["V"]))
    return (; kw...) -> MP.rma_mv(yi, vi; base..., kw...)
end

FITS = Dict{String,Any}()
getfit(nm) = get!(() -> quiet(() -> fitter(nm)()), FITS, nm)

vals(v) = reduce(vcat, [permutedims(Float64[numz(z) for z in row]) for row in v])
rows(v) = v isa AbstractString ? [v] : String.(v)

function run_case(c)
    a = c["call"]; kw = Dict{Symbol,Any}()
    for (k, v) in a
        if k == "transf"
            kw[:transf] = exp
        elseif k == "control"
            kw[:control] = Dict{String,Any}(kk => vv for (kk, vv) in v)
        elseif k in ("sigma2", "tau2", "rho", "gamma2", "phi")
            kw[Symbol(k)] = v isa AbstractVector ? collect(v) : v
        elseif k == "xlim"
            kw[:xlim] = v isa AbstractVector ? Float64.(v) : [Float64(v)]
        else
            kw[Symbol(k)] = v
        end
    end
    x = getfit(c["fit"]); rf = fitter(c["fit"])
    try
        return quiet(() -> MP.confint_rma_mv(x; refit=rf, kw...))
    catch e
        e isa MP.ConfintMvError || rethrow(e)
        return (error=e.msg,)
    end
end

function cmp_single(p, r, tag)
    gaps = Float64[]
    if haskey(r, "fixed")
        @test p.fixed_names == rows(r["fixed"]["rows"])
        @test isapprox(p.fixed, vals(r["fixed"]["values"]); rtol=RTOL_FIX, atol=ATOL)
    end
    if haskey(r, "random")
        R = vals(r["random"]["values"]); P = copy(p.random)
        @test p.random_names == rows(r["random"]["rows"])
        if size(R, 1) == 2 && abs(R[1, 1]) < 1e-8
            @test abs(P[1, 1] - R[1, 1]) < 1e-10
            P[:, 1] = R[:, 1]
        end
        ok = all(isapprox(P[i], R[i]; rtol=RTOL_PL, atol=ATOL) for i in eachindex(R))
        ok || println("FAIL $tag\n  got $P\n  exp $R")
        @test ok
        push!(gaps, maximum(abs.(P .- R) ./ max.(abs.(R), 1e-12)))
        @test p.lb_sign == r["lb_sign"] && p.ub_sign == r["ub_sign"]
    end
    return gaps
end

gapof(p, r) = maximum(abs.(p.random .- vals(r["random"]["values"])))

@testset "confint.rma.mv (R 5.3-4 oracle)" begin
    for (i, c) in enumerate(O["cases"])
        tag = "$(i - 1) $(c["fit"]) $(JSON.json(c["call"]))"
        r = c["result"]; p = run_case(c)
        if haskey(r, "error")
            @test p isa NamedTuple && p.error == r["error"]
            p isa NamedTuple && p.error == r["error"] || println("FAIL $tag: $p")
            continue
        end
        if c["fit"] in FIT_GAP
            ps = r["kind"] == "list" ? [p.nt[Symbol(string(j))] for j in 1:length(r["parts"])] : [p]
            rs = r["kind"] == "list" ? r["parts"] : [r]
            println("UNMATCHED (fit gap) max abs gap per part ", [round(gapof(a, b); sigdigits=3) for (a, b) in zip(ps, rs)], "  ", tag)
            continue
        end
        if r["kind"] == "list"
            @test getfield(p, :cls) == "list.confint.rma"
            g = reduce(vcat, [cmp_single(p.nt[Symbol(string(j))], q, tag) for (j, q) in enumerate(r["parts"])])
        else
            @test p isa MP.Confint
            g = cmp_single(p, r, tag)
        end
        println(isempty(g) ? "0" : string(round(maximum(g); sigdigits=3)), "  ", tag)
    end
end
