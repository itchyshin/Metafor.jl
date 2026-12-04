# SPDX-License-Identifier: GPL-2.0-only
# selmodel(): Brent and unknown optim control names (lower, upper, foo, names that belong to another method) against real R
# (metafor 5.3-4; generator oracle_jlgap4_ls/make_selmodel_cg_brent.R; simulated data, seeds 7421 to 7426).
# R keeps only the control names optim() knows; lower and upper are arguments of optim(), not control values, so R ignores
# them, and method "Brent" stops in selmodel() (more than one parameter) with R's "Error during the optimization" text.
# Third round: optimizer "nlminb" with unknown control names (cases n1 to n10): R's own warning "unrecognized control element(s) named ... ignored",
# plural when the control list has more than one element.
# Run: julia --project=. test/port/runtests_jlgap4_selmodel_cg_brent.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const SM = Metafor
O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap4_ls", "selmodel_cg_brent.json"))
numz(z) = z === nothing ? NaN : (z isa AbstractString ? (z == "NA" ? NaN : parse(Float64, z)) : float(z))
fv(v) = v isa AbstractVector ? Float64[numz(z) for z in v] : Float64[numz(v)]
struct Collect <: AbstractLogger; msgs::Vector{String}; end
Logging.min_enabled_level(::Collect) = Logging.Warn
Logging.shouldlog(::Collect, args...) = true
Logging.handle_message(l::Collect, level, message, args...; kw...) = push!(l.msgs, string(message))
Logging.catch_exceptions(::Collect) = false
TOL = Dict("beta" => 1e-6, "tau2" => 1e-6, "delta" => 1e-6, "ll" => 1e-9, "LRT" => 1e-6, "LRTp" => 1e-6,
           "se" => 1e-5, "se.tau2" => 1e-5, "se.delta" => 1e-5, "hessian" => 1e-5, "vb" => 1e-5, "vd" => 1e-5)
# Fits with a delta at its bound have a flat likelihood and a finite-difference Hessian that R itself cannot reproduce: for
# the fitted cases of this file the tolerance of a quantity is the larger of the table above and ten times the largest
# relative change R shows when the data are refitted with yi * (1 + 1e-13 z) (three times; "noise" in the oracle file).
noise_tol(id, nm, tol) = haskey(O["noise"], id) ? max(tol, 10 * numz(O["noise"][id]["noise"][nm])) : tol
fails = String[]; nok = 0; nerr_same = 0
for (case, args) in zip(O["cases"], O["caseargs"])
    global nok, nerr_same
    id = case["id"]
    d = O["data"][args["d"]]; yi = fv(d["yi"]); vi = fv(d["vi"])
    x = with_logger(NullLogger()) do; Metafor.rma_uni(yi, vi; method=args["method"]); end
    kw = Dict{Symbol,Any}(:type => args["type"])
    args["steps"] === nothing || (kw[:steps] = fv(args["steps"]))
    # the control values in the order given (R lists unknown control names in that order); the JSON object keeps the order
    ctrl = Pair{String,Any}[k => (v isa AbstractDict ? Dict{String,Any}(v) : (v isa AbstractVector && length(v) == 1 ? v[1] : v)) for (k, v) in args["control"]]
    # the JSON file keeps 15 digits, the start values of the c9 and c12 cases must be exact (see the generator)
    if startswith(id, "c9/") || startswith(id, "c12/")
        for (j, (k, _)) in enumerate(ctrl)
            k == "beta.init" && (ctrl[j] = k => 0x1.d14c6b97b37d6p-2)
            k == "tau2.init" && (ctrl[j] = k => 0x1.5adece80faa44p-4 + 1e-3)
        end
    end
    isempty(ctrl) || (kw[:control] = ctrl)
    log = Collect(String[])
    r = try
        with_logger(log) do; SM.selmodel(x; kw...); end
    catch e
        msg = e isa SM.NotImplementedInPort ? "NotImplementedInPort: " * e.msg : (hasfield(typeof(e), :msg) ? e.msg : sprint(showerror, e))
        haskey(case, "error") ? (msg == case["error"] ? (nok += 1; nerr_same += 1) : push!(fails, "$id: error $(repr(msg)) vs R $(repr(case["error"]))")) :
                                push!(fails, "$id: port raised $(repr(msg)), R fitted")
        continue
    end
    if haskey(case, "error"); push!(fails, "$id: R raised $(repr(case["error"])), port fitted"); continue; end
    ok = true
    got = Dict("beta" => r.beta, "se" => r.se, "tau2" => [r.tau2], "se.tau2" => [r.se_tau2], "delta" => r.delta,
               "se.delta" => r.se_delta, "ll" => [r.ll], "LRT" => [r.LRT], "LRTp" => [r.LRTp], "hessian" => vec(r.hessian),
               "vb" => vec(r.vb), "vd" => vec(r.vd))
    # a fit whose standard errors move by more than 10 percent in R under a 1e-13 change of the data has no reliable Hessian
    # based quantity in R: only the estimates and the log-likelihood are compared, and the warnings that name unknown control
    # names; R inverts the Hessian there and the port may not (or the reverse)
    flat = haskey(O["noise"], id) && numz(O["noise"][id]["noise"]["se"]) > 0.1
    for (nm, tol) in TOL
        flat && !(nm in ("beta", "tau2", "delta", "ll")) && continue
        e = fv(case[nm]); g = Float64.(vec(got[nm]))
        length(e) == length(g) || (push!(fails, "$id/$nm length"); ok = false; continue)
        for i in eachindex(e)
            (isnan(e[i]) && isnan(g[i])) && continue
            tl = noise_tol(id, nm, tol)
            isapprox(g[i], e[i]; rtol=tl, atol=tl * 1e-3) || (push!(fails, "$id/$nm[$i]: $(g[i]) vs R $(e[i])"); ok = false)
        end
    end
    wj = sort(unique(log.msgs)); wr = sort(String.(case["warnings"]))
    if flat
        wj = filter(m -> startswith(m, "unknown names"), wj); wr = filter(m -> startswith(m, "unknown names"), wr)
    end
    wj == wr || (push!(fails, "$id: warnings $wj vs R $wr"); ok = false)
    ok && (nok += 1)
end
println("selmodel Brent and unknown control names: $nok of $(length(O["cases"])) match R ($nerr_same with the same R error text)")
foreach(f -> println("FAIL ", first(f, 300)), fails)
@testset "selmodel Brent and unknown optim control names" begin
    @test isempty(fails)
end
