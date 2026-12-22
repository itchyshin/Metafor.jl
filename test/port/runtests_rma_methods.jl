# SPDX-License-Identifier: GPL-2.0-only
# result methods (predict, confint, anova, coef, vcov, fitted, residuals, weights, ranef, blup, rstandard, hatvalues,
# fitstats, logLik/AIC/BIC, leave1out, influence ...) against real R metafor 5.3-4.
# Oracle: planning/w2/oracle-w2-methods.json (1295 calls, make-w2-methods.R). A call where R raised an error passes only
# if the port raises a real error (NotImplementedInPort does not count).
# Run: JULIA_NUM_THREADS=4 julia --project=test/port test/port/runtests_rma_methods.jl   (optional arg: id substring)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "rma_common.jl"))
using .RmaCommon
include(joinpath(@__DIR__, "load_new.jl"))
include(joinpath(@__DIR__, "rma_fit.jl"))

const O = load("methods")
const DATA = O["meta"]["data"]
const MODELS = O["meta"]["models"]
include(joinpath(@__DIR__, "tol_methods.jl"))   # OVER: documented measured gaps, see PROVENANCE-rma-methods.md
isempty(get(ENV, "RMA_NOOVER", "")) || empty!(OVER)
include(joinpath(@__DIR__, "rma_calls.jl"))

const SKIP_KEYS = ("slab", "digits", "transf", "X", "Z", "tau2.levels", "gamma2.levels", "level")

function check_call(c)
    probs = String[]
    got = try
        run_call(c)
    catch e
        e isa MP.NotImplementedInPort && return ["NotImplementedInPort: $(first(e.msg, 120))"]
        haskey(c, "error") && return String[]
        return ["port raised $(typeof(e)): $(first(first(split(sprint(showerror, e), '\n')), 200))"]
    end
    haskey(c, "error") && return ["R raised $(repr(first(c["error"], 90))) but the port returned a result"]
    exp = get(c, "result", nothing)
    exp === nothing && return probs
    if c["fn"] == "fitstats" && exp isa AbstractDict && get(exp, ".class", "") == "data.frame"
        # the oracle names the data.frame columns by the deparsed model objects (unusable), and the JSON dict is unordered:
        # every oracle column must equal one column of the port's matrix (rows logLik, deviance, AIC, BIC, AICc)
        M = got isa AbstractMatrix ? got : reshape(collect(got), :, 1)
        cols = [k for k in keys(exp) if !startswith(k, ".")]
        used = Int[]
        for k in cols
            e = exp[k]
            hit = findfirst(j -> j ∉ used && all(isapprox.(Float64.(M[:, j]), Float64.(e); rtol=1e-8, atol=1e-10)), 1:size(M, 2))
            hit === nothing ? push!(probs, "fitstats column not matched (oracle values $(Float64.(e)[1:min(end,3)]))") : push!(used, hit)
        end
        return probs
    end
    cmp_tree(c["id"], "result", exp, got, probs, OVER; skip=(c["fn"] in ("predict", "blup", "ranef") ? SKIP_KEYS : ()))
    return probs
end

pat = isempty(ARGS) ? "" : ARGS[1]
calls = [c for c in O["calls"] if occursin(pat, c["id"])]
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
# anova-Za-ls-all (QSp of a location-scale fit, 1.6e-8 from R): fails with Julia 1.10 on x86-64 Linux only.
const XF_METHODS_LS = xf_list(String[], ["anova-Za-ls-all"])
xf_bad = String[]
nf = report("methods", calls, c -> (p = check_call(c); isempty(p) || push!(xf_bad, String(c["id"])); p); show=parse(Int, get(ENV, "RMA_SHOW", "300")))
@testset "methods" begin
    @test nf - (length(xf_bad) - length(xf_split(intersect(XF_METHODS_LS, [String(c["id"]) for c in calls]), xf_bad))) == 0
end
