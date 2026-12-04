# SPDX-License-Identifier: GPL-2.0-only
# print.permutest.rma.uni / print.gosh.rma / print.profile.rma and the selmodel branch of print.rma.uni
# (src/port/tr_Printing_of_permutest_gosh_profile_selmodel_objects.jl) against the R 5.3-4 oracle
# test/port/oracle_tr/Printing_of_permutest_gosh_profile_selmodel_objects.json (generator beside it; simulated data only).
# The objects are rebuilt (as NamedTuples / Dicts) from the fields R's print method reads; the text must match exactly.
# Run: julia --project=test/port test/port/runtests_tr_Printing_of_permutest_gosh_profile_selmodel_objects.jl   (from the repository root)
using Test
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
isdefined(MP, :rtext_permutest) || Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "tr_Printing_of_permutest_gosh_profile_selmodel_objects.jl"))

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "Printing_of_permutest_gosh_profile_selmodel_objects.json"))
nz(v) = v === nothing ? NaN : Float64(v)
nzv(v) = v isa AbstractVector ? [nz(z) for z in v] : [nz(v)]

const KEEP = Set(["digits", "fit.stats", "ptable", "class", "R2", "btt", "att", "QMdf", "QSdf", "test", "type", "method",
                  "model", "int.only", "Z.int.only", "skip.beta", "skip.alpha", "permci", "tau2.fix", "delta.fix",
                  "k", "k1", "p", "m", "m.alpha", "LRTdf"])
function obj(f)
    ps = Pair{Symbol,Any}[]
    for (k, v) in f
        key = Symbol(replace(k, "." => "_"))
        if v isa AbstractDict && haskey(v, "names") && haskey(v, "values")
            push!(ps, key => nzv(v["values"])); push!(ps, Symbol(key, "_names") => (v["names"] isa AbstractString ? [String(v["names"])] : String.(v["names"])))
        elseif k in KEEP
            push!(ps, key => (v isa AbstractVector && k in ("btt", "att") ? Int.(v) : v))
        elseif v isa AbstractVector
            push!(ps, key => nzv(v))
        else
            push!(ps, key => (v === nothing ? NaN : v isa Real ? Float64(v) : v))
        end
    end
    (; ps...)
end

function kwargs(a)
    a isa AbstractVector && return NamedTuple()
    (; (Symbol(replace(k, "." => "_")) => (k == "legend" && v === nothing ? NaN : v) for (k, v) in a)...)
end

function render(c)
    f = c["fields"]; a = kwargs(c["args"])
    kind = c["kind"]
    if kind == "permutest"
        return MP.rtext_permutest(obj(f); a...)
    elseif kind == "gosh"
        res = (; (Symbol(nm) => nzv(f["res"][nm]) for nm in f["res_names"])...)
        return MP.rtext_gosh((res=res, fit=Bool.(f["fit"]), method=f["method"], digits=f["digits"]); a...)
    elseif kind == "profile"
        parts = [Dict{String,Any}(p["names"][1] => nzv(p["v1"]), p["names"][2] => nzv(p["v2"]), "comps" => 1) for p in f["parts"]]
        f["comps"] == 1 && return MP.rtext_profile(parts[1])
        return MP.rtext_profile(Dict{String,Any}("parts" => parts, "part_names" => f["part_names"], "comps" => f["comps"]))
    else
        x = obj(f)
        pt = f["ptable"] === nothing ? nothing : [String(n) => Int(k) for (n, k) in zip(f["ptable"]["names"], f["ptable"]["k"])]
        x = merge(x, (ptable=pt, delta_fix=Bool.(f["delta.fix"] isa AbstractVector ? f["delta.fix"] : [f["delta.fix"]]),
                      fit_stats=(ML=nzv(f["fit.stats"]["ML"]), REML=nzv(f["fit.stats"]["REML"]))))
        return MP.rtext_selmodel(x; a...)
    end
end

@testset "tr print permutest/gosh/profile/selmodel" begin
    for c in O["cases"]
        got = render(c)
        ok = endswith(got, "\n") && got[1:prevind(got, lastindex(got))] == c["text"]
        if !ok
            g = split(got, "\n"); e = split(c["text"], "\n")
            i = findfirst(j -> j > length(g) || j > length(e) || g[j] != e[j], 1:max(length(g), length(e)))
            println("FAIL ", c["name"], " line ", i, "\n   got: ", repr(i <= length(g) ? g[i] : "<none>"),
                    "\n   exp: ", repr(i <= length(e) ? e[i] : "<none>"))
        end
        @test ok
    end
end
