# SPDX-License-Identifier: GPL-2.0-only
# R-identical printing of fsn/regtest/ranktest/tes/hc/hettest/vif/influence results (metafor 5.3-4).
# Oracle: oracle_tr/R_style_printing_of_bias_heterogeneity_influence_results.json
# (oracle_tr/make_R_style_printing_of_bias_heterogeneity_influence_results.R).  Each case refits the simulated data,
# renders the result and compares with R's paste(capture.output(print(res)), collapse = "\n") exactly.
# Run: julia --project=test/port test/port/runtests_tr_R_style_printing_of_bias_heterogeneity_influence_results.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
isdefined(MP, :rtext_fsn) || Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "tr_r_style_printing_of_bias_heterogeneity_influence_results.jl"))

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "R_style_printing_of_bias_heterogeneity_influence_results.json"))
const DS = O["datasets"]
# blocked by gaps outside this translation (see the header of the source file)
const NOT_PORTED = Dict("reg-retfit" => "regtest() does not keep the fitted model")

fv(v) = Float64.(v)
const FN = Dict("fsn" => MP.fsn, "regtest" => MP.regtest, "ranktest" => MP.ranktest, "tes" => MP.tes, "hc" => MP.hc,
                "hettest" => MP.hettest, "vif" => MP.vif, "influence" => MP.influence)
const PR = Dict("fsn" => MP.rtext_fsn, "regtest" => MP.rtext_regtest, "ranktest" => MP.rtext_ranktest, "tes" => MP.rtext_tes,
                "hc" => MP.rtext_hc, "hettest" => MP.rtext_hettest, "vif" => MP.rtext_vif, "influence" => MP.rtext_infl)

# rma(yi, vi, mods = ~ ..., scale = ~ ..., data = d) as in the R script (a scale matrix would get no intercept)
function mkfit(D, f)
    data = (yi=fv(D["yi"]), vi=fv(D["vi"]), x1=fv(D["x1"]), x2=fv(D["x2"]), g2=fv(D["g2"]), g3=fv(D["g3"]))
    fml(v) = "~ " * join(v isa AbstractString ? [v] : v, " + ")
    kw = Dict{Symbol,Any}(:method => f["method"], :data => data)
    get(f, "mods", nothing) !== nothing && (kw[:mods] = fml(f["mods"]))
    get(f, "scale", nothing) !== nothing && (kw[:scale] = fml(f["scale"]))
    get(f, "test", nothing) !== nothing && (kw[:test] = f["test"])
    return MP.rma_uni(data.yi, data.vi; kw...)
end

function jlargs(case)
    a = Dict{Symbol,Any}()
    args = case["args"] isa AbstractDict ? case["args"] : Dict{String,Any}()
    for (k, v) in args
        key = Symbol(replace(k, "." => "_"))
        if k == "btt" && v isa AbstractVector
            v = any(z -> z isa AbstractVector, v) || all(z -> z isa AbstractString, v) ?
                Any[z isa AbstractVector ? collect(z) : z for z in v] : Int.(v)
            any(z -> z isa AbstractVector, v) && (v = Any[z isa AbstractVector ? Int.(z) : [z] for z in v])
        elseif v isa AbstractVector
            v = String.(v)
        end
        a[key] = v
    end
    case["seed"] !== nothing && (a[:seed] = case["seed"])
    return a
end

function complete_table!(res, fit)
    t = get(res, "table", nothing)
    t === nothing && return
    res["table"] = Dict{String,Any}("estimate" => fit.beta, "se" => fit.se, "zval" => fit.zval, "tval" => fit.zval,
                                    "pval" => fit.pval, "ci.lb" => fit.ci_lb, "ci.ub" => fit.ci_ub,
                                    "df" => fill(fit.ddf === missing || fit.ddf === nothing ? NaN : float(fit.ddf), length(fit.beta)),
                                    "rownames" => fit.coefnames)
    res["test"] = fit.test
end

function run(case)
    D = DS[case["ds"]]; a = jlargs(case); fn = case["fn"]
    with_logger(NullLogger()) do
        if case["fit"] === nothing
            kw = Dict{Symbol,Any}(:vi => fv(D["vi"]))
            case["raw_ni"] && (kw[:ni] = fv(D["ni"]))
            return FN[fn](fv(D["yi"]); kw..., a...)
        end
        fit = mkfit(D, case["fit"])
        res = FN[fn](fit; a...)
        fn == "vif" && res isa AbstractDict && !haskey(res, "alpha") && complete_table!(res, fit)
        return res
    end
end

@testset "R-style printing of bias/heterogeneity/influence results" begin
    for case in O["cases"]
        id = case["id"]
        if haskey(NOT_PORTED, id)
            @test_skip id
            continue
        end
        @testset "$id" begin
            res = run(case)
            pa = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in (case["pargs"] isa AbstractDict ? case["pargs"] : Dict()))
            txt = PR[case["fn"]](res; pa...)
            got = endswith(txt, "\n") ? txt[1:end-1] : txt
            ok = got == case["text"]
            ok || println("---- $id\n", got, "\n---- expected\n", case["text"])
            @test ok
        end
    end
end
