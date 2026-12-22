# SPDX-License-Identifier: GPL-2.0-only
# compare Metafor.rma_uni (all option levels) with real R metafor 5.3-4.
# Oracle: planning/w2/oracle-w2-rma.json (409 cases, make-w2-rma.R). A case where R raises an error passes only if the
# port raises a real error (NotImplementedInPort counts as NOT raising what R raises). Tolerances rtol 1e-8, atol 1e-10
# unless a documented override in RMA_TOL (measured gap in PROVENANCE-rma-uni.md).
# Run: JULIA_NUM_THREADS=4 julia --project=test/port test/port/runtests_rma_uni.jl   (optionally: ... <case-id-substring>)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "rma_common.jl"))
using .RmaCommon
include(joinpath(@__DIR__, "load_new.jl"))     # loads the new source files (rma_*.jl) after Metafor

const O = load("rma")
const DATA = O["meta"]["data"]
# (case id or "*", field) -> (rtol, atol); each entry is documented in PROVENANCE-rma-uni.md
const RMA_TOL = Dict{Tuple{String,String},Tuple{Float64,Float64}}()
include(joinpath(@__DIR__, "tol_rma.jl"))

const SCALAR_FIELDS = ("k", "k.f", "k.eff", "k.all", "p", "p.eff", "parms")
const NUM_FIELDS = ("beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "tau2", "se.tau2", "QE", "QEp", "QM", "QMp",
                    "I2", "H2", "dfs", "ddf", "weights", "s2w", "level")
const LS_FIELDS = ("alpha", "se.alpha", "zval.alpha", "pval.alpha", "ci.lb.alpha", "ci.ub.alpha", "QS", "QSp", "va")

include(joinpath(@__DIR__, "rma_fit.jl"))
fit_case(sp, data=DATA) = fit_uni(MP, sp, data)

const MATCHED_LS = RmaCommon.walk(JSON.parsefile(joinpath(@__DIR__, "oracle_ls_beta_fixed_identical", "reference.json")))
const MATCHED_LS_CASES = Dict(case["id"] => case for case in MATCHED_LS["cases"])

function check_case(case; data=DATA)
    if data === DATA && haskey(MATCHED_LS_CASES, case["id"]) && MP._lsr_on()
        # The W2 generator fitted higher-precision data before serializing it.
        matched = MATCHED_LS_CASES[case["id"]]
        @assert isequal(matched["spec"], case["spec"])
        dataset = case["spec"]["data"]
        @assert all(isequal(DATA[dataset][key], values) for (key, values) in MATCHED_LS["inputs"][dataset])
        case = matched
    end
    sp = case["spec"]; probs = String[]; cid = case["id"]
    f = try
        fit_case(sp, data)
    catch e
        e isa MP.NotImplementedInPort && return haskey(case, "error") ?
            ["R raised $(first(case["error"], 60)) but port: NotImplementedInPort: $(first(e.msg, 90))"] : ["NotImplementedInPort: $(first(e.msg, 120))"]
        if haskey(case, "error")
            if cid == "ls-randhet" && MP._lsr_on()
                message = sprint(showerror, e)
                return message == case["error"] ? String[] : ["R raised $(case["error"]); Julia raised $message"]
            end
            return String[]
        end
        return ["port raised $(typeof(e)): $(first(first(split(sprint(showerror, e), '\n')), 200))"]
    end
    haskey(case, "error") && return ["R raised $(repr(first(case["error"], 100))) but the port returned a fit"]
    for nm in SCALAR_FIELDS
        get(case, nm, nothing) === nothing && continue
        try
            Int(pget(f, nm)) == Int(case[nm]) || push!(probs, "$nm: $(pget(f, nm)) vs $(case[nm])")
        catch e
            push!(probs, "$nm: $(first(sprint(showerror, e), 60))")
        end
    end
    for nm in NUM_FIELDS
        haskey(case, nm) || continue
        try
            cmp_num(cid, nm, pget(f, nm), case[nm], probs, RMA_TOL)
        catch e
            push!(probs, "$nm: $(first(sprint(showerror, e), 80))")
        end
    end
    haskey(case, "QMdf") && try cmp_num(cid, "QMdf", f.QMdf, case["QMdf"], probs, RMA_TOL) catch e; push!(probs, "QMdf: $(first(sprint(showerror, e), 60))") end
    if get(case, "R2", nothing) !== nothing
        try
            if case["R2"] isa AbstractDict
                (f.R2 === nothing || (f.R2 isa Missing && false)) || push!(probs, "R2 should be empty, got $(f.R2)")
            else
                cmp_num(cid, "R2", f.R2, case["R2"], probs, RMA_TOL)
            end
        catch e
            push!(probs, "R2: $(first(sprint(showerror, e), 60))")
        end
    end
    for nm in ("test", "method", "measure")
        (nm == "measure" && !haskey(sp["args"], "measure") && !haskey(sp["args"], "ai") && !haskey(sp["args"], "m1i")) && continue
        if get(case, nm, nothing) !== nothing && string(pget(f, nm)) != case[nm]
            push!(probs, "$nm: $(repr(pget(f, nm))) vs $(repr(case[nm]))")
        end
    end
    for nm in ("weighted", "int.only", "int.incl", "slab.null")
        get(case, nm, nothing) === nothing && continue
        try
            Bool(pget(f, nm)) == Bool(case[nm]) || push!(probs, "$nm: $(pget(f, nm)) vs $(case[nm])")
        catch e
            push!(probs, "$nm: $(first(sprint(showerror, e), 60))")
        end
    end
    get(case, "btt", nothing) !== nothing && cmp_num(cid, "btt", f.btt, case["btt"], probs, RMA_TOL)
    if get(case, "coefnames", nothing) !== nothing
        exp = case["coefnames"] isa AbstractVector ? case["coefnames"] : [case["coefnames"]]
        string.(f.coefnames) == exp || push!(probs, "coefnames: $(f.coefnames) vs $exp")
    end
    if get(case, "not.na", nothing) !== nothing
        Bool.(f.not_na) == Bool.(case["not.na"]) || push!(probs, "not.na differs")
    end
    if get(case, "slab", nothing) !== nothing
        exp = case["slab"] isa AbstractVector ? case["slab"] : [case["slab"]]
        string.(f.slab) == string.(exp) || push!(probs, "slab: $(f.slab[1:min(end,4)]) vs $(exp[1:min(end,4)])")
    end
    fit = get(case, "fit", nothing)
    if fit isa AbstractDict
        for col in ("ML", "REML")
            get(fit, col, nothing) === nothing && continue
            try
                cmp_num(cid, "fit." * col, getfield(f.fit_stats, Symbol(col)), fit[col], probs, RMA_TOL)
            catch e
                push!(probs, "fit.$col: $(first(sprint(showerror, e), 60))")
            end
        end
    end
    if f isa MP.RmaLs || haskey(case, "alpha")
        for nm in LS_FIELDS
            get(case, nm, nothing) === nothing && continue
            try
                cmp_num(cid, nm, pget(f, nm), case[nm], probs, RMA_TOL)
            catch e
                push!(probs, "$nm: $(first(sprint(showerror, e), 60))")
            end
        end
        if get(case, "ll", nothing) !== nothing
            try cmp_num(cid, "ll", MP.logLik(f), case["ll"], probs, RMA_TOL) catch e; push!(probs, "ll: $(first(sprint(showerror, e), 60))") end
        end
    end
    return probs
end

pat = isempty(ARGS) ? "" : ARGS[1]
cases = [c for c in O["cases"] if occursin(pat, c["id"])]
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
# Location-scale fits: R's own rma.ls results move between arm64 macOS and x86-64 Linux (1e-6 relative in se.alpha for
# rma(yi, vi, scale = ~ ablat) on dat.bcg), and the port reaches R's numbers only on the R-order path (macOS arm64).
const XF_RMA_LS = xf_list(["ls-btt", "ls-beta-fixed", "ls-optbeta", "ls-norm", "ls-randhet"])
xf_bad = String[]
nf = report("rma", cases, c -> (p = check_case(c); isempty(p) || push!(xf_bad, String(c["id"])); p))
@testset "rma" begin
    @test nf - (length(xf_bad) - length(xf_split(intersect(XF_RMA_LS, [String(c["id"]) for c in cases]), xf_bad))) == 0
    if MP._lsr_on() && occursin(pat, "ls-randhet")
        ref = MATCHED_LS["full_randhet"]
        full_data = merge(DATA, Dict("bcg" => ref["inputs"]))
        @test isempty(check_case(ref["case"]; data=full_data))
    end
end
