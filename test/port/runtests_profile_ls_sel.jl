# SPDX-License-Identifier: GPL-2.0-only
# group "selmodel" part c: profile.rma.ls (src/port/profile_ls.jl) and profile.rma.uni.selmodel
# (src/port/profile_sel.jl) against real R (metafor 5.3-4). Oracle planning/w4/oracle-w4-profile-ls-sel.json.
# Same tolerances as tests/port/test_w4_profile_ls_sel.py (measured; PROVENANCE-selmodel.md).
# Writes planning/w4/jl-w4-profile-ls-sel.json. Run: julia --project=test/port test/port/runtests_profile_ls_sel.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
# profile_ls.jl / profile_sel.jl are now included by Metafor.jl and their functions exported from there
const ProfileLikelihoodLs = Metafor.ProfileLikelihoodLs
const ProfileLikelihoodSel = Metafor.ProfileLikelihoodSel

const ROOT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/")
O = JSON.parsefile(ROOT * "oracle-w4-profile-ls-sel.json")
isnul(v) = v === nothing || (v isa AbstractDict && isempty(v))
const CASES = O["cases"]; const MODELS = O["models"]
numz(z) = isnul(z) ? NaN : (z isa AbstractString ? parse(Float64, z) : float(z))
fv(v) = v isa AbstractVector ? Float64[numz(z) for z in v] : Float64[numz(v)]
DATA = Dict(nm => Dict(k => fv(v) for (k, v) in d) for (nm, d) in O["inputs"])
const CTL = Dict("threshold" => 1e-12, "maxiter" => 1000)
const PROF_TOL = Dict("ls" => (1e-4, 1e-8), "sel" => (1e-5, 1e-8))
const CI_TOL = Dict("ls" => (1e-4, 1e-8), "sel" => (1e-3, 1e-8))
const CASE_TOL = Dict("LS_REML/all/steps=4" => (1e-2, 1e-8), "LS_REML/alpha=1/steps=5" => (1e-2, 1e-8),
                      "S_fe/all/steps=3" => (1e-2, 1e-8))
# Both LS_REML entries above: the default profile grid is built from alpha and its standard error; the standard error
# of this location-scale fit differs from R's by 2.4e-4 (numerical Hessian, r = 8), so the grid points differ by that much.
const KNOWN = Set{String}()   # no known failures (LS_fix and LS_mods match R since the fits use R's nlminb routine)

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
        d = DATA[s["data"]]
        with_logger(NullLogger()) do
            if s["kind"] == "ls"
                kw = Dict{Symbol,Any}(:method => s["method"], :control => CTL,
                                      :scale => reduce(hcat, [d[c] for c in String.(s["scale"])]))
                s["mods"] === nothing || (kw[:mods] = reshape(d[s["mods"]], :, 1))
                s["alpha"] === nothing || (kw[:alpha] = fv(s["alpha"]))
                rma_uni(d["yi"], d["vi"]; kw...)
            else
                m = rma_uni(d["yi"], d["vi"]; method=s["method"], control=CTL)
                a = Dict{Symbol,Any}()
                for (k, v) in s["sel"]
                    a[Symbol(k)] = k in ("steps", "beta") ? fv(v) : (k == "tau2" ? float(v) : v)
                end
                selmodel(m; a...)
            end
        end
    end
end

function kwfor(case)
    a = case["args"] isa AbstractDict ? case["args"] : Dict{String,Any}()
    kw = Dict{Symbol,Any}()
    for (k, v) in a
        kw[Symbol(k)] = k in ("xlim", "ylim") ? fv(v) : (v isa AbstractVector ? fv(v) : v)
    end
    kw
end

function close_!(fails, cid, nm, got, exp, tol)
    g = vec(Float64.(got isa Number ? [got] : got)); e = vec(exp)
    length(g) == length(e) || (push!(fails, "$cid/$nm length"); return)
    for i in eachindex(e)
        (isnan(e[i]) && isnan(g[i])) && continue
        (isnan(e[i]) != isnan(g[i])) && (push!(fails, "$cid/$nm[$i] NA pattern"); continue)
        isapprox(g[i], e[i]; rtol=tol[1], atol=tol[2]) || push!(fails, "$cid/$nm[$i]: $(g[i]) vs $(e[i])")
    end
end

function cmp_one!(fails, cid, r, E, kind)
    base = split(cid, "[")[1]
    tol = get(CASE_TOL, base, PROF_TOL[kind]); citol = get(CASE_TOL, base, CI_TOL[kind])
    g = E["gridname"]
    close_!(fails, cid, g, r[g], fv(E["grid"]), tol)
    for nm in ("vc", "maxll", "ll", "ylim")
        close_!(fails, cid, nm, r[nm], fv(E[nm]), tol)
    end
    for nm in ("beta", "ci.lb", "ci.ub")
        close_!(fails, cid, nm, vec(r[nm]), fv(E[nm]), nm == "beta" ? tol : citol)
    end
    r["method"] == E["method"] || push!(fails, "$cid/method")
    Dict(nm => [isfinite(z) ? z : nothing for z in vec(Float64.(r[nm] isa Number ? [r[nm]] : r[nm]))] for nm in (g, "ll", "beta", "ci.lb", "ci.ub", "ylim"))
end

JL = Dict{String,Any}()
npass = Ref(0); nfail = Ref(0); nunknown = Ref(0)
for case in CASES
    cid = case["id"]; fails = String[]
    x = fit(case["model"]); kind = MODELS[case["model"]]["kind"]
    log = Collect(String[])
    r = try
        with_logger(log) do
            kind == "ls" ? profile_rma_ls(x; kwfor(case)...) : profile_selmodel(x; kwfor(case)...)
        end
    catch e
        e isa ProfileLikelihoodLs.ProfileError || e isa ProfileLikelihoodSel.ProfileError || rethrow()
        JL[cid] = Dict("error" => e.msg)
        (isnul(case["error"]) || e.msg != case["error"]) && push!(fails, "$cid: $(e.msg) vs R $(case["error"])")
        nothing
    end
    if r !== nothing
        if !isnul(case["error"])
            push!(fails, "$cid: R raised $(case["error"])")
        else
            E = case["result"]
            if haskey(E, "parts")
                (r isa AbstractDict && haskey(r, "parts") && length(r["parts"]) == length(E["parts"])) || push!(fails, "$cid comps")
                isempty(fails) && (JL[cid] = [cmp_one!(fails, "$cid[$(j-1)]", r["parts"][j], E["parts"][j], kind) for j in eachindex(E["parts"])])
            else
                JL[cid] = [cmp_one!(fails, cid, r, E, kind)]
            end
            sort(unique(log.msgs)) == sort(String.(case["warnings"])) || push!(fails, "$cid: warnings $(log.msgs)")
        end
    end
    isempty(fails) ? (npass[] += 1) : (nfail[] += 1; cid in KNOWN || (nunknown[] += 1);
                                       println(cid in KNOWN ? "KNOWN " : "FAIL ", first(join(fails, " || "), 400)))
end
println("profile ls/sel cases: $(npass[]) passed, $(nfail[]) failed")
open(ROOT * "jl-w4-profile-ls-sel.json", "w") do io; JSON.print(io, JL); end
@testset "profile ls/sel" begin
    @test nunknown[] == 0
end
