# SPDX-License-Identifier: GPL-2.0-only
# vcalc() against the real-R oracle planning/w5/oracle-w5-vcalc.json (metafor 5.3.4; generator make-w5-vcalc.R).
# Every case: matrix equal to R at rtol 1e-10 (atol 1e-14), or both raise an error. Writes planning/w5/out-jl-vcalc.json.
# Run: julia --project=test/port test/port/runtests_vcalc.jl   (from the repository root)
using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w5/oracle-w5-vcalc.json")
const OUT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w5/out-jl-vcalc.json")
O = JSON.parsefile(ORACLE)

col(v) = (all(x -> x isa Real, v) ? (all(x -> x isa Integer, v) ? Int.(v) : Float64.(v)) : String.(v))
function conv(z)
    if z isa AbstractString && startswith(z, "col:")
        return Symbol(z[5:end])
    elseif z isa AbstractDict && haskey(z, "mat")
        return (mat=reduce(vcat, [Float64.(r)' for r in z["mat"]]), names=string.(z["names"]))
    elseif z isa AbstractVector
        return all(e -> e isa Real, z) ? Float64.(z) : Any[conv(e) for e in z]
    end
    return z
end
function run_case(c)
    spec = c["spec"]
    data = NamedTuple(Symbol(k) => col(v) for (k, v) in O["datasets"][spec["data"]])
    args = Dict(Symbol(k) => conv(v) for (k, v) in spec["args"])
    vi = pop!(args, :vi); cl = pop!(args, :cluster)
    haskey(args, :rvars) && (args[:rvars] = Symbol.(args[:rvars]))
    return Metafor.vcalc(vi, cl; data=data, args...)
end

out = Dict{String,Any}(); nmatch = 0; nerrmatch = 0; nfail = 0
for c in O["cases"]
    V = nothing; err = nothing
    try
        V = with_logger(NullLogger()) do
            run_case(c)
        end
    catch e
        err = sprint(showerror, e)
    end
    ok = false; msg = ""
    if haskey(c, "error")
        ok = err !== nothing; ok && (global nerrmatch += 1)
        msg = "R error: $(c["error"]) | port: $err"
    elseif err !== nothing
        msg = "port error: $err"
    else
        exp = reduce(vcat, [Float64.(r)' for r in c["V"]])
        ok = size(V) == size(exp) && isapprox(V, exp; rtol=1e-10, atol=1e-14)
        msg = size(V) == size(exp) ? "max abs gap $(maximum(abs.(V .- exp)))" : "shape $(size(V)) vs $(size(exp))"
    end
    ok ? (global nmatch += 1) : (global nfail += 1)
    println(rpad(ok ? "ok" : "FAIL", 5), rpad(c["id"], 26), ok ? "" : msg)
    out[c["id"]] = Dict("V" => V === nothing ? nothing : [V[i, :] for i in 1:size(V, 1)], "error" => err)
end
open(OUT, "w") do io
    write(io, JSON.json(out; allownan=true))
end
println("vcalc oracle cases: $(length(O["cases"])), matched R: $nmatch (error cases matched: $nerrmatch), NOT matched: $nfail")
@testset "vcalc vs R" begin
    @test nfail == 0
end
