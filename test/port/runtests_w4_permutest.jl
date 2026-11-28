# SPDX-License-Identifier: GPL-2.0-or-later
# W4 group "selmodel" part b: permutest.rma.uni (src/port/permutest.jl) and permutest.rma.ls
# (src/port/w4_permutest_ls.jl) against real R (metafor 5.3-4). Oracle planning/w4/oracle-w4-permutest.json
# (make-w4-permutest.R). Default tolerance rtol 1e-10 / atol 1e-12; rma.ls per-permutation statistics use
# LS_TOL (refits by different optimisers; PROVENANCE-W4-selmodel.md). Also checks the port of R's RNG.
# Writes planning/w4/jl-w4-permutest.json. Run: julia --project=test/port test/port/runtests_w4_permutest.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
# w4_permutest_ls.jl is now included by Metafor.jl; permutest_ls is exported from there
const W4PermutestLs = Metafor.W4PermutestLs
const RR = Metafor.W4RRNG

const ROOT = "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w4/"
O = JSON.parsefile(ROOT * "oracle-w4-permutest.json")
isnul(v) = v === nothing || (v isa AbstractDict && isempty(v))
const CASES = O["cases"]; const MODELS = O["models"]
const RTOL = 1e-10; const ATOL = 1e-12
# measured gaps (PROVENANCE-W4-selmodel.md); p-values use the default tolerance
const UNI_TOL = (1e-9, 1e-12); const LS_FIT_TOL = (1e-5, 1e-8); const LS_TOL = (1e-2, 1e-8)
tolq(ls, nm, wald=()) = nm in wald ? LS_FIT_TOL :
               nm in ("pval", "QMp", "pval.alpha", "QSp", "exact.iter", "Z.exact.iter") ? (RTOL, ATOL) :
               ls ? (nm in PERMQ ? LS_TOL : LS_FIT_TOL) : UNI_TOL
numz(z) = isnul(z) ? NaN : (z isa AbstractString ? parse(Float64, z) : float(z))
fv(v) = v isa AbstractVector ? Float64[numz(z) for z in v] : Float64[numz(v)]
D = Dict(k => fv(v) for (k, v) in O["inputs"]["bcg"])
const CTL = Dict("threshold" => 1e-12, "maxiter" => 1000)

struct Collect <: AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::Collect) = Logging.Warn
Logging.shouldlog(::Collect, args...) = true
Logging.handle_message(l::Collect, level, message, args...; kw...) = push!(l.msgs, string(message))
Logging.catch_exceptions(::Collect) = false

FITS = Dict{String,Any}()
function fit(mid)
    get!(FITS, mid) do
        s = Dict(k => (isnul(v) || v == Any[] ? nothing : v) for (k, v) in MODELS[mid])
        rows = Int.(fv(s["rows"]))
        kw = Dict{Symbol,Any}(:method => s["method"], :control => CTL, :test => s["test"], :level => float(s["level"]))
        if s["mods"] !== nothing
            mods = s["mods"] isa AbstractVector ? String.(s["mods"]) : [String(s["mods"])]
            kw[:mods] = NamedTuple{Tuple(Symbol.(mods))}(Tuple(D[m][rows] for m in mods))
        end
        if s["scale"] !== nothing
            sc = s["scale"] isa AbstractVector ? String.(s["scale"]) : [String(s["scale"])]
            kw[:scale] = sc == ["1"] ? reshape(ones(length(rows)), :, 1) : reduce(hcat, [D[c][rows] for c in sc])
        end
        s["tau2"] === nothing || (kw[:tau2] = float(s["tau2"]))
        with_logger(NullLogger()) do
            rma_uni(D["yi"][rows], D["vi"][rows]; kw...)
        end
    end
end

@testset "R RNG streams" begin
    R = O["rng"]
    # the oracle JSON stores doubles with 15 significant digits
    RR.set_seed(123); @test isapprox(RR.runif(10), fv(R["runif_123"]); rtol=1e-14)
    RR.set_seed(1); @test RR.sample_replace([-1.0, 1.0], 40) == fv(R["sample_pm_1"])
    RR.set_seed(1); @test RR.sample_perm(13) .+ 1 == fv(R["perm13_1"])
    RR.set_seed(-7); @test isapprox(RR.runif(5), fv(R["runif_m7"]); rtol=1e-14)
    RR.set_seed(2147483647); @test isapprox(RR.runif(3), fv(R["runif_max"]); rtol=1e-14)
    RR.set_seed(42); a = RR.runif(1); b = RR.sample_perm(10) .+ 1; @test isapprox([a; b], fv(R["mixed_42"]); rtol=1e-14)
    RR.set_seed(5); @test RR.seed_draw() == R["seed_draw_5"]
end

function kwfor(case)
    a = case["args"] isa AbstractDict ? case["args"] : Dict{String,Any}()
    kw = Dict{Symbol,Any}()
    for (k, v) in a
        if k in ("btt", "att")
            kw[Symbol(k)] = Int.(fv(v))
        elseif k == "permci" && !(v isa Bool)
            kw[:permci] = Int.(fv(v))
        elseif k == "control"
            kw[:control] = Dict{String,Any}(v)
        else
            kw[Symbol(replace(k, "skip." => "skip_"))] = v
        end
    end
    kw
end

function close_!(fails, cid, nm, got, exp, tol)
    g = vec(Float64.(got isa Number ? [got] : got)); e = vec(exp)
    length(g) == length(e) || (push!(fails, "$cid/$nm length $(length(g)) vs $(length(e))"); return)
    for i in eachindex(e)
        (isnan(e[i]) && isnan(g[i])) && continue
        (isnan(e[i]) != isnan(g[i])) && (push!(fails, "$cid/$nm[$i] NA pattern"); continue)
        isapprox(g[i], e[i]; rtol=tol[1], atol=tol[2]) || push!(fails, "$cid/$nm[$i]: $(g[i]) vs $(e[i])")
    end
end

uniget(r, nm) = nm == "exact.iter" ? r.exact_iter : nm == "QM" ? (ismissing(r.QM) ? NaN : r.QM) :
                getfield(r, Symbol(replace(nm, "." => "_")))
JL = Dict{String,Any}()
const UNI_Q = ["pval", "QMp", "QM", "zval", "beta", "ci.lb", "ci.ub", "exact.iter", "QM.perm", "zval.perm", "beta.perm"]
const LS_Q = ["pval", "QMp", "QM", "zval", "beta", "exact.iter", "pval.alpha", "QSp", "QS", "Z.exact.iter",
              "QM.perm", "zval.perm", "beta.perm", "QS.perm", "zval.alpha.perm", "alpha.perm"]
const PERMQ = ("QM.perm", "zval.perm", "beta.perm", "QS.perm", "zval.alpha.perm", "alpha.perm")

function run_case(case)
    cid = case["id"]; fails = String[]
    x = fit(case["model"]); kw = kwfor(case)
    ls = x isa RmaLs
    log = Collect(String[])
    r = try
        with_logger(log) do
            ls ? permutest_ls(x; kw...) : permutest(x; kw...)
        end
    catch e
        msg = hasfield(typeof(e), :msg) ? e.msg : sprint(showerror, e)
        JL[cid] = Dict("error" => msg)
        isnul(case["error"]) && return ["$cid: port raised $(repr(msg)), R did not"]
        msg == case["error"] || push!(fails, "$cid: $(repr(msg)) vs R $(repr(case["error"]))")
        return fails
    end
    isnul(case["error"]) || return ["$cid: R raised $(repr(case["error"]))"]
    E = case["result"]
    if haskey(E, "raw")
        close_!(fails, cid, "exact.iter", Float64.(r isa Number ? [r] : r), fv(E["raw"]), (RTOL, ATOL))
        JL[cid] = Dict("raw" => Float64.(r isa Number ? [r] : r))
        return fails
    end
    rec = Dict{String,Any}()
    for nm in (ls ? LS_Q : UNI_Q)
        (haskey(E, nm) && !isnul(E[nm])) || continue
        g = ls ? get(r, nm, nothing) : uniget(r, nm)
        g === nothing && continue
        gv = vec(Float64.(g isa Number ? [g] : g))
        rec[nm] = [isfinite(z) ? z : nothing for z in gv]
        wald = ls ? ((r["skip.beta"] ? ("pval", "QMp") : ())..., (r["skip.alpha"] ? ("pval.alpha",) : ())...) : ()
        close_!(fails, cid, nm, gv, fv(E[nm]), tolq(ls, nm, wald))
    end
    if !ls
        for nm in ("alternative", "p2defn", "stat")
            haskey(E, nm) && getfield(r, Symbol(nm)) != E[nm] && push!(fails, "$cid/$nm")
        end
        haskey(E, "permci") && r.permci != E["permci"] && push!(fails, "$cid/permci")
    end
    sort(unique(log.msgs)) == sort(String.(case["warnings"])) || push!(fails, "$cid: warnings $(sort(unique(log.msgs))) vs R $(case["warnings"])")
    JL[cid] = rec
    fails
end

npass = Ref(0); nfail = Ref(0)
for case in CASES
    f = run_case(case)
    isempty(f) ? (npass[] += 1) : (nfail[] += 1; println("FAIL ", first(join(f, " || "), 500)))
end
println("permutest cases: $(npass[]) passed, $(nfail[]) failed")
open(ROOT * "jl-w4-permutest.json", "w") do io; JSON.print(io, JL); end
@testset "W4 permutest" begin
    @test nfail[] == 0
end
