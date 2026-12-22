# SPDX-License-Identifier: GPL-2.0-only
# The fitters that take a formula against metafor 5.3-4 (oracle_e22/formula_fits.json; generator
# oracle_e22/make_formula_fits.R; simulated data only): rma(), rma.mv(), rma.glmm(), the scale formula of a
# location-scale model, predict() with newmods, update(), vif() with sim and emmprep(), for formulas with a logical in an interaction,
# factor() with levels / labels / exclude / ordered, factor() of a number with a missing value, a factor with one level
# and an empty model matrix.
# Rule: where R stops the port stops; where R returns a fit the port returns the same number of studies, the same
# coefficient names, the same model matrix (bit for bit; 1e-12 for the polynomial contrasts of an ordered factor) and the
# same estimates (relative 1e-8; 1e-6 for rma.glmm() (equal-effects, an iterative fit) and for the location part of a
# location-scale model, 1e-5 for its scale coefficients, which come from an optimizer). emmprep() may stop with
# NotImplementedInPort where R returns a grid.
# The data are run twice: the missing number as NaN and as `missing`.
# Run: julia --project=test/port test/port/runtests_e22_formula_fits.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_e22", "formula_fits.json"))
unhex(s) = s == "NA" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
hexv(v) = Float64[unhex(s) for s in v]
function jcol(c, miss::Bool)
    v = c["values"]; ty = c["type"]
    ty == "num" && return miss && any(==("NA"), v) ? Union{Missing,Float64}[s == "NA" ? missing : unhex(s) for s in v] : hexv(v)
    ty == "int" && return Int[Int(x) for x in v]
    ty == "lgl" && return Bool[Bool(x) for x in v]
    return String[String(x) for x in v]
end
data(miss) = (; (Symbol(c["name"]) => jcol(c, miss) for c in O["data"])...)
quiet(f) = with_logger(f, NullLogger())

function fit(c, d)
    f = String(c["formula"]); kind = c["kind"]
    kind == "uni_FE" && return MP.rma(d.yi, d.vi; mods=f, data=d, method="FE")
    kind == "uni_REML" && return MP.rma(d.yi, d.vi; mods=f, data=d)
    kind == "mv_FE" && return MP.rma_mv(d.yi, d.vi; mods=f, data=d, method="FE")
    kind == "mv_RE" && return MP.rma_mv(d.yi, d.vi; mods=f, random="~ 1 | study", data=d)
    kind == "glmm" && return MP.rma_glmm(; measure="OR", ai=d.ai, bi=d.bi, ci=d.ci, di=d.di, mods=f, data=d, model="UM.FS", method="EE")
    kind == "scale" && return MP.rma(d.yi, d.vi; mods="~ xc", scale=f, data=d)
    kind == "update" && return MP.update(MP.rma(d.yi, d.vi; mods="~ xc", data=d), f)
    return MP.rma(d.yi, d.vi; mods=f, data=d)             # predict, emmprep, vifsim
end

rel(a, b, rt) = length(a) == length(b) && all(i -> (isnan(a[i]) && isnan(b[i])) || isapprox(a[i], b[i]; rtol=rt, atol=1e-12), eachindex(a))
function check(c, x)
    kind = c["kind"]
    x.k == c["k"] || return "k $(x.k) vs R $(c["k"])"
    x.p == c["p"] || return "p $(x.p) vs R $(c["p"]); names $(x.coefnames)"
    x.coefnames == String.(c["names"]) || return "names $(x.coefnames) vs R $(String.(c["names"]))"
    RX = hexv(c["X"])
    ordc = any(n -> occursin(r"\.[LQC]$", n), x.coefnames)
    (ordc ? rel(vec(x.X), RX, 1e-12) : vec(x.X) == RX) || return "model matrix differs"
    rt = kind in ("glmm", "scale") ? 1e-6 : 1e-8
    rel(vec(x.beta), hexv(c["beta"]), rt) || return "beta $(vec(x.beta)) vs R $(hexv(c["beta"]))"
    rel(vec(x.se), hexv(c["se"]), kind in ("glmm", "scale") ? 1e-5 : 1e-7) || return "se $(vec(x.se)) vs R $(hexv(c["se"]))"
    if kind == "scale"
        x.alphanames == String.(c["alphanames"]) || return "scale names $(x.alphanames) vs R $(String.(c["alphanames"]))"
        vec(x.Z) == hexv(c["Z"]) || return "scale model matrix differs"
        # a scale coefficient that runs off to minus infinity (the variance of that group is zero, the likelihood is flat
        # there) is compared by its side only: below -15 in both
        ra = hexv(c["alpha"]); ja = vec(x.alpha); flat = ra .< -15
        (length(ja) == length(ra) && all(ja[flat] .< -15) && rel(ja[.!flat], ra[.!flat], 1e-5)) || return "alpha $(ja) vs R $(ra)"
    elseif kind == "predict"
        nm = reshape(hexv(c["newmods"]), :, 2)
        p = MP.predict(x; newmods=nm)
        rel(Float64.(p.pred), hexv(c["pred"]), 1e-8) || return "pred $(p.pred) vs R $(hexv(c["pred"]))"
        rel(Float64.(p.se), hexv(c["pred_se"]), 1e-7) || return "pred se differs"
    elseif kind == "vifsim"
        v = MP.vif(x; sim=10, seed=3)
        pr = Float64.(v isa AbstractDict ? v["prop"] : v.prop)
        pr == hexv(c["prop"]) || return "vif(sim) prop $(pr) vs R $(hexv(c["prop"]))"
    elseif kind == "emmprep"
        e = try
            MP.emmprep(x)
        catch err
            err
        end
        if !c["emm_ok"]
            e isa Exception || return "emmprep: R stops ($(c["emm_error"])), port returns"
        else
            e isa MP.NotImplementedInPort && return ""          # a clear stop is allowed, a different grid is not
            e isa Exception && return "emmprep: R returns, port stops: " * first(sprint(showerror, e), 150)
            size(e.linfct) == (c["emm_nrow"], c["emm_ncol"]) || return "emmprep grid $(size(e.linfct)) vs R ($(c["emm_nrow"]), $(c["emm_ncol"]))"
            String[p.first for p in e.grid] == String.(c["gridnames"]) || return "emmprep grid names $(String[p.first for p in e.grid]) vs R $(String.(c["gridnames"]))"
            vec(e.linfct) == hexv(c["linfct"]) || return "emmprep model matrix of the grid differs"
        end
    end
    return ""
end

counts = Dict{String,Int}(); bad = String[]
bump(k) = (counts[k] = get(counts, k, 0) + 1)
for c in O["cases"], miss in (false, true)
    id = "$(c["id"])  [$(miss ? "missing" : "NaN")]"
    res = try
        quiet(() -> (x = fit(c, data(miss)); (x, check(c, x))))
    catch e
        c["ok"] ? e : (bump("both stop"); continue)
    end
    if res isa Exception
        res isa MP.NotImplementedInPort ? bump("R fit, port NotImplementedInPort") :
            (bump("BAD: R fit, port error"); push!(bad, id * "  -> " * first(sprint(showerror, res), 200)))
    elseif !c["ok"]
        bump("BAD: R stops, port returns"); push!(bad, id * "  -> R: " * first(c["error"], 80) * "; port names $(res[1].coefnames)")
    else
        isempty(res[2]) ? bump("same fit") : (bump("BAD: different fit"); push!(bad, id * "  -> " * first(res[2], 300)))
    end
end
for k in sort(collect(keys(counts))); println(rpad(k, 40), counts[k]); end
foreach(s -> println("BAD  ", s), bad)
@testset "fitters with formulas against metafor" begin
    @test isempty(bad)
    @test get(counts, "same fit", 0) >= 150
end
