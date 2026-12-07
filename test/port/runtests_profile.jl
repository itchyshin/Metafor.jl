# SPDX-License-Identifier: GPL-2.0-only
# group "robust" part b: compare Metafor ProfileLikelihood (src/port/profile.jl) with real R (metafor 5.3-4).
# Oracle planning/w4/oracle-w4-profile.json (generator make-w4-profile.R beside it). The port fits the model
# itself and profiles it. Default tolerance rtol 1e-10, atol 1e-12; rma.mv cases use MV_TOL (every grid point
# re-estimates the other variance components: R nlminb vs port optimiser; PROVENANCE-robust-profile.md).
# Writes planning/w4/jl-w4-profile.json for the Python-vs-Julia check.
# Run: julia --project=test/port test/port/runtests_profile.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
isdefined(Metafor, :ProfileLikelihood) || include(joinpath(@__DIR__, "..", "..", "src", "port", "profile.jl"))
const WP = isdefined(Metafor, :ProfileLikelihood) ? Metafor.ProfileLikelihood : ProfileLikelihood

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/oracle-w4-profile.json")
const JLOUT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/jl-w4-profile.json")
O = JSON.parsefile(ORACLE)
const CASES = O["cases"]; const INP = O["inputs"]; const MODELS = O["models"]
const RTOL = 1e-10; const ATOL = 1e-12
const MV_TOL = (1e-5, 1e-7)

numz(z) = z === nothing ? NaN : (z isa AbstractString ? parse(Float64, z) : float(z))
fv(v) = v isa AbstractVector ? Float64[numz(z) for z in v] : Float64[numz(v)]
quiet(f) = with_logger(f, NullLogger())
K = Dict{String,Vector{Float64}}(k => fv(v) for (k, v) in INP["kon"])
KD = (yi=K["yi"], vi=K["vi"], district=K["district"], school=K["school"])
B = INP["berkey"]
BD = (yi=fv(B["yi"]), trial=fv(B["trial"]), outcome=String.(B["outcome"]))
BV = reshape(fv(B["V"]["data"]), 10, 10)
konfit(; kw...) = rma_mv(KD.yi, KD.vi; random="~ 1 | district/school", data=KD, kw...)
berfit(; kw...) = rma_mv(BD.yi, BV; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=BD, kw...)
function refit_for(mid)
    MODELS[mid]["data"] == "kon" && return (; kw...) -> konfit(; filter(p -> p[1] == :sigma2, collect(kw))...)
    return (; kw...) -> berfit(; filter(p -> p[1] in (:tau2, :rho), collect(kw))...)
end
FITS = Dict{String,Any}()
function fit(mid)
    get!(FITS, mid) do
        s = MODELS[mid]
        quiet() do
            if s["class"] == "rma.uni"
                kw = Dict{Symbol,Any}(:method => s["method"])
                get(s, "mods", nothing) === nothing || (kw[:mods] = (yearc=K["yearc"],))
                get(s, "test", nothing) === nothing || (kw[:test] = s["test"])
                rma_uni(K["yi"], K["vi"]; kw...)
            elseif s["data"] == "kon"
                get(s, "fixed", nothing) === nothing ? konfit() : konfit(sigma2=fv(s["fixed"]))
            else
                berfit()
            end
        end
    end
end

function close_!(fails, cid, nm, got, exp, tol)
    g = vec(Float64.(got isa Number ? [got] : got)); e = vec(exp)
    length(g) == length(e) || (push!(fails, "$cid/$nm length $(length(g)) vs $(length(e))"); return)
    for i in eachindex(e)
        (isnan(e[i]) && isnan(g[i])) && continue
        isapprox(g[i], e[i]; rtol=tol[1], atol=tol[2]) || push!(fails, "$cid/$nm[$i]: $(g[i]) vs $(e[i])")
    end
end

function cmp_one!(fails, cid, r, E, tol)
    close_!(fails, cid, E["gridname"], r[E["gridname"]], fv(E["grid"]), tol)
    for nm in ("ll", "vc", "maxll", "ylim")
        close_!(fails, cid, nm, r[nm], fv(E[nm]), tol)
    end
    E["xlim"] === nothing || close_!(fails, cid, "xlim", r["xlim"], fv(E["xlim"]), tol)
    for part in ("beta", "ci.lb", "ci.ub")
        ex = reduce(hcat, [fv(c) for c in values(E[part])])
        close_!(fails, cid, part, r[part], ex, tol)
    end
    if E["I2"] !== nothing
        close_!(fails, cid, "I2", r["I2"], fv(E["I2"]), tol); close_!(fails, cid, "H2", r["H2"], fv(E["H2"]), tol)
    end
    r["method"] == E["method"] || push!(fails, "$cid/method")
end

JL = Dict{String,Any}()
allfails = String[]
@testset "profile vs R" begin
    for c in CASES
        cid = c["id"]; mid = c["model"]
        x = fit(mid)
        a = c["args"] isa AbstractDict ? c["args"] : Dict{String,Any}()
        kw = Dict{Symbol,Any}(Symbol(k) => (v isa AbstractVector ? Any[z === nothing ? NaN : z for z in v] : v) for (k, v) in a)
        tol = startswith(mid, "M_") ? MV_TOL : (RTOL, ATOL)
        got = try
            quiet(() -> x isa RmaMv ? WP.profile_rma_mv(x; refit=refit_for(mid), kw...) : WP.profile_rma_uni(x; kw...))
        catch e
            e isa WP.ProfileError || rethrow()
            e
        end
        if c["error"] !== nothing
            ok = got isa WP.ProfileError && got.msg == c["error"]
            ok || push!(allfails, "$cid: error vs $(c["error"])")
            @test ok
            JL[cid] = nothing
            continue
        end
        got isa WP.ProfileError && (push!(allfails, "$cid: port error $(got.msg)"); @test false; continue)
        fails = String[]
        E = c["result"]
        parts = haskey(got, "parts") ? got["parts"] : [got]
        if haskey(E, "parts")
            length(parts) == length(E["parts"]) || push!(fails, "$cid/parts")
            for (j, (rp, ep)) in enumerate(zip(parts, E["parts"]))
                cmp_one!(fails, "$cid[$j]", rp, ep, tol)
            end
        else
            cmp_one!(fails, cid, got, E, tol)
            got["warnings"] == String.(c["warnings"]) || push!(fails, "$cid/warnings")
        end
        JL[cid] = [Dict("ll" => p["ll"], "beta" => vec(p["beta"])) for p in parts]
        append!(allfails, fails)
        @test isempty(fails)
    end
end
println("profile problems: ", length(allfails)); foreach(println, first(allfails, 20))
open(JLOUT, "w") do io
    JSON.print(io, JL)
end
