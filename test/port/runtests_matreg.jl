# SPDX-License-Identifier: GPL-2.0-only
# matreg() against the real-R oracle planning/w5/oracle-w5-matreg.json (metafor 5.3.4; generator make-w5-matreg.R).
# rtol 1e-10 (atol 1e-12); error cases must raise. Not covered: print/summary text, confint, predict.
# Run: julia --project=test/port test/port/runtests_matreg.jl   (from the repository root)
using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
Base.include(Metafor, joinpath(@__DIR__, "..", "..", "src", "port", "matreg.jl"))
const matreg = Metafor.matreg

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w5/oracle-w5-matreg.json")
const OUT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w5/out-jl-matreg.json")
O = JSON.parsefile(ORACLE)
tomat(v) = v isa AbstractVector && !isempty(v) && v[1] isa AbstractVector ? reduce(vcat, [[x === nothing ? NaN : Float64(x) for x in r]' for r in v]) : reshape([v isa Number ? Float64(v) : (v[1] === nothing ? NaN : Float64(v[1]))], 1, 1)
MATS = Dict(k => (mat=tomat(v["mat"]), names=v["names"] isa AbstractVector ? [string(q) for q in v["names"]] : nothing) for (k, v) in O["mats"])
MEANS = [1.5, -0.5, 2.0, 0.25]
tovec(x) = x === nothing ? [NaN] : (x isa Number ? [Float64(x)] : [v === nothing ? NaN : Float64(v) for v in x])
nearly(g, e) = (length(g) == length(e) && all(isnan.(g) .== isnan.(e)) && all(isapprox(a, b; rtol=1e-10, atol=1e-12) for (a, b) in zip(g[.!isnan.(e)], e[.!isnan.(e)])))
function run_case(c)
    s = c["spec"]; m = MATS[s["R"]]
    R = m.names === nothing ? m.mat : (mat=m.mat, names=m.names)
    kw = Dict{Symbol,Any}(:R => R)
    haskey(s, "n") && s["n"] !== nothing && (kw[:n] = s["n"])
    haskey(s, "V") && s["V"] !== nothing && (kw[:V] = MATS[s["V"]].mat)
    for k in ("cov", "ztor", "nearpd", "level")
        haskey(s, k) && (kw[Symbol(k)] = s[k])
    end
    get(s, "means", false) === true && (kw[:means] = MEANS)
    x = get(s, "x", nothing)
    return with_logger(NullLogger()) do
        matreg(s["y"], x === nothing ? nothing : (x[1] isa AbstractString ? String.(x) : Int.(x)); kw...)
    end
end
out = Dict{String,Any}(); nok = 0; nfail = 0; nerr = 0
for c in O["cases"]
    res = nothing; err = nothing
    try
        res = run_case(c)
    catch e
        err = sprint(showerror, e)
    end
    bad = String[]
    if haskey(c, "error")
        ok = err !== nothing; ok && (global nerr += 1); msg = "R: $(c["error"]) | port: $err"
    elseif err !== nothing
        ok = false; msg = "port error: $err"
    else
        chk(name, g, e) = nearly(tovec(g), tovec(e)) || push!(bad, name)
        for (k, v) in c["tab"]
            chk("tab.$k", getproperty(res.tab, Symbol(replace(k, "." => "_"))), v)
        end
        chk("vb", vec(permutedims(res.vb)), vec(permutedims(tomat(c["vb"]))))
        for k in ("R2", "R2adj", "Fp", "QM", "QMp", "p", "df.residual", "sigma2.ml", "sigma2.reml", "nobs", "parms", "deviance")
            (get(c, k, nothing) isa Number) || continue
            chk(k, getproperty(res, Symbol(replace(k, "." => "_"))), c[k])
        end
        c["F"] isa AbstractVector && chk("F", res.F, c["F"][1])
        if c["fit.stats"] isa AbstractDict && !isempty(c["fit.stats"])
            for (mth, vals) in c["fit.stats"], (k, v) in zip((:ll, :dev, :AIC, :BIC, :AICc), vals)
                chk("fit.$mth.$k", getproperty(res.fit_stats[mth], k), v)
            end
            chk("logLik", Metafor.logLik(res), c["logLik"]); chk("AIC", Metafor.matreg_AIC(res), c["AIC"]); chk("sigma", Metafor.matreg_sigma(res), c["sigma"])
        end
        chk("coef", Metafor.matreg_coef(res), c["coef"])
        ok = isempty(bad); msg = join(bad, "; ")
    end
    ok ? (global nok += 1) : (global nfail += 1)
    println(rpad(ok ? "ok" : "FAIL", 5), rpad(c["id"], 24), ok ? "" : msg)
    out[c["id"]] = res === nothing ? Dict("error" => err) : Dict("beta" => res.tab.beta, "se" => res.tab.se, "vb" => [res.vb[i, :] for i in 1:size(res.vb, 1)], "R2" => res.R2, "error" => nothing)
end
open(OUT, "w") do io
    write(io, JSON.json(out; allownan=true))
end
println("matreg oracle cases: $(length(O["cases"])), matched R: $nok (error cases matched: $nerr), NOT matched: $nfail")
@testset "matreg vs R" begin
    @test nfail == 0
end
