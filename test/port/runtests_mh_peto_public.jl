# SPDX-License-Identifier: GPL-2.0-only
# follow-up: leave1out / cumul / rstudent / rstandard on fits from the PUBLIC rma_mh() / rma_peto() against real R
# (metafor 5.3-4). Oracle planning/w4/oracle-w4-mhpeto.json (generator make-w4-mhpeto.R beside it), simulated and made-up
# 2x2 tables stored in the oracle. Default tolerance rtol 1e-10, atol 1e-12. Writes planning/w4/jl-w4-mhpeto.json.
# Run: julia --project=test/port test/port/runtests_mh_peto_public.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const BASE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/")
O = JSON.parsefile(BASE * "oracle-w4-mhpeto.json")
const CASES = O["cases"]; const INP = O["inputs"]
const RTOL = 1e-10; const ATOL = 1e-12

numz(z) = (z === nothing || z === missing) ? NaN : (z isa AbstractString ? parse(Float64, z) : float(z))
fv(v) = v isa AbstractVector ? Float64[numz(z) for z in v] : Float64[numz(v)]
quiet(f) = with_logger(f, NullLogger())

jget(o::AbstractDict, key) = o[key]
jget(o::Metafor.RmaList, key) = (nt = getfield(o, :nt); haskey(nt, Symbol(key)) ? nt[Symbol(key)] : nt[Symbol(replace(key, "." => "_"))])
jget(o, key) = getfield(o, Symbol(replace(key, "." => "_")))

function runcase(c)
    t = INP[c["tab"]]
    cells = (ai=fv(t["ai"]), bi=fv(t["bi"]), ci=fv(t["ci"]), di=fv(t["di"]))
    args = Dict{Symbol,Any}(Symbol(k) => (v isa AbstractVector && length(v) == 1 ? v[1] : v) for (k, v) in c["args"])
    fit = quiet() do
        c["ctor"] == "rma.mh" ? rma_mh(; cells..., args...) : rma_peto(; cells..., args...)
    end
    fa = Dict{Symbol,Any}(Symbol(k) => (v isa AbstractVector && length(v) == 1 ? v[1] : v) for (k, v) in c["fargs"])
    haskey(fa, :transf) && fa[:transf] == "exp" && (fa[:transf] = exp)
    f = Dict("leave1out" => Metafor.leave1out, "cumul" => Metafor.cumul, "rstudent" => Metafor.rstudent,
             "rstandard" => Metafor.rstandard)[c["fn"]]
    return quiet() do
        f(fit; fa...)
    end
end

OUT = Dict{String,Any}()
nfail = Ref(0)
@testset "mhpeto public" begin
    for c in CASES
        bad = String[]
        got = Dict{String,Any}()
        try
            o = runcase(c)
            for (key, rv) in c["result"]
                key in ("digits", "transf") && continue
                pv = jget(o, key)
                if rv isa AbstractString || (rv isa AbstractVector && !isempty(rv) && rv[1] isa AbstractString)
                    rl = rv isa AbstractString ? [rv] : rv
                    pl = pv isa AbstractVector ? string.(pv) : [string(pv)]
                    pl == string.(rl) || push!(bad, "$key $(pl[1:min(end,4)]) vs R $(rl[1:min(end,4)])")
                    continue
                end
                x = Float64[numz(z) for z in (pv isa AbstractVector ? pv : [pv])]; y = fv(rv)
                got[key] = [isnan(z) ? nothing : z for z in x]
                if length(x) != length(y)
                    push!(bad, "$key length $(length(x)) vs $(length(y))"); continue
                end
                for i in eachindex(y)
                    if isnan(x[i]) != isnan(y[i])
                        push!(bad, "$key[$i] NA pattern"); break
                    elseif !isnan(y[i]) && abs(x[i] - y[i]) > ATOL + RTOL * abs(y[i])
                        push!(bad, "$key[$i] $(x[i]) vs R $(y[i])"); break
                    end
                end
            end
        catch e
            push!(bad, "error: " * first(sprint(showerror, e), 160))
        end
        OUT[c["id"]] = got
        isempty(bad) || (nfail[] += 1; println("FAIL ", c["id"], ": ", join(bad, "; ")))
        @test isempty(bad)
    end
end
open(BASE * "jl-w4-mhpeto.json", "w") do io
    JSON.print(io, OUT)
end
println("mhpeto public cases: ", length(CASES) - nfail[], " passed, ", nfail[], " failed")
