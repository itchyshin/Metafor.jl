# SPDX-License-Identifier: GPL-2.0-only
# selmodel(): optim methods CG, L-BFGS-B, Brent and the Hessian packages pracma and calculus against real R
# (metafor 5.3-4; generator oracle_jlgap4_ls/make_selmodel_optim_hess.R; simulated data, seeds 7301 to 7306).
# Run: julia --project=. test/port/runtests_jlgap4_selmodel_optim_hess.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const SM = Metafor
O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap4_ls", "selmodel_optim_hess.json"))
numz(z) = z === nothing ? NaN : (z isa AbstractString ? (z == "NA" ? NaN : parse(Float64, z)) : float(z))
fv(v) = v isa AbstractVector ? Float64[numz(z) for z in v] : Float64[numz(v)]
struct Collect <: AbstractLogger; msgs::Vector{String}; end
Logging.min_enabled_level(::Collect) = Logging.Warn
Logging.shouldlog(::Collect, args...) = true
Logging.handle_message(l::Collect, level, message, args...; kw...) = push!(l.msgs, string(message))
Logging.catch_exceptions(::Collect) = false

# tolerance per quantity: estimates of the optimiser (same algorithm, same arithmetic up to rounding) and Hessian
# based quantities (finite differences of a flat likelihood)
TOL = Dict("beta" => 1e-6, "tau2" => 1e-6, "delta" => 1e-6, "ll" => 1e-9, "LRT" => 1e-6, "LRTp" => 1e-6,
           "se" => 1e-5, "se.tau2" => 1e-5, "se.delta" => 1e-5, "hessian" => 1e-5, "vb" => 1e-5, "vd" => 1e-5)
# R's own sensitivity of the seven path-sensitive conjugate-gradient cases (selmodel_cg_brent.json, "noise"): the largest
# relative change of each quantity when R refits the data with yi * (1 + 1e-13 z), four times. For these cases the
# tolerance of a quantity is the larger of the table above and ten times that change.
const NOISE = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap4_ls", "selmodel_cg_brent.json"))["noise"]
noise_tol(id, nm, tol) = haskey(NOISE, id) ? max(tol, 10 * numz(NOISE[id]["noise"][nm])) : tol
fails = String[]; nok = 0; ncases = 0
for (case, args) in zip(O["cases"], O["caseargs"])
    global nok, ncases
    ncases += 1
    id = case["id"]
    d = O["data"][args["d"]]; yi = fv(d["yi"]); vi = fv(d["vi"])
    x = with_logger(NullLogger()) do; Metafor.rma_uni(yi, vi; method=args["method"]); end
    kw = Dict{Symbol,Any}(:type => args["type"])
    args["steps"] === nothing || (kw[:steps] = fv(args["steps"]))
    ctrl = Dict{String,Any}()
    for (k, v) in args["control"]
        ctrl[k] = v isa AbstractDict ? Dict{String,Any}(v) : (v isa AbstractVector && length(v) == 1 ? v[1] : v)
    end
    isempty(ctrl) || (kw[:control] = ctrl)
    log = Collect(String[])
    r = try
        with_logger(log) do; SM.selmodel(x; kw...); end
    catch e
        msg = e isa SM.NotImplementedInPort ? "NotImplementedInPort: " * e.msg : (hasfield(typeof(e), :msg) ? e.msg : sprint(showerror, e))
        haskey(case, "error") ? (msg == case["error"] ? (nok += 1) : push!(fails, "$id: error $(repr(msg)) vs R $(repr(case["error"]))")) :
                                push!(fails, "$id: port raised $(repr(msg)), R fitted")
        continue
    end
    if haskey(case, "error"); push!(fails, "$id: R raised $(repr(case["error"])), port fitted"); continue; end
    ok = true
    got = Dict("beta" => r.beta, "se" => r.se, "tau2" => [r.tau2], "se.tau2" => [r.se_tau2], "delta" => r.delta,
               "se.delta" => r.se_delta, "ll" => [r.ll], "LRT" => [r.LRT], "LRTp" => [r.LRTp], "hessian" => vec(r.hessian),
               "vb" => vec(r.vb), "vd" => vec(r.vd))
    for (nm, tol) in TOL
        e = fv(case[nm]); g = Float64.(vec(got[nm]))
        if length(e) != length(g); push!(fails, "$id/$nm length"); ok = false; continue; end
        for i in eachindex(e)
            (isnan(e[i]) && isnan(g[i])) && continue
            tl = noise_tol(id, nm, tol)
            if !(isapprox(g[i], e[i]; rtol=tl, atol=tl * 1e-3))
                push!(fails, "$id/$nm[$i]: $(g[i]) vs R $(e[i])"); ok = false
            end
        end
    end
    wj = sort(unique(log.msgs)); wr = sort(String.(case["warnings"]))
    wj == wr || (push!(fails, "$id: warnings $wj vs R $wr"); ok = false)
    ok && (nok += 1)
end
println("selmodel optim/hessian cases: $nok of $ncases match R")
foreach(f -> println("FAIL ", first(f, 400)), fails)
@testset "selmodel optim methods and Hessian packages" begin
    @test isempty(fails)
end
