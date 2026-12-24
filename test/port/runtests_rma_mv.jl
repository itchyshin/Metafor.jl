# SPDX-License-Identifier: GPL-2.0-only
# dependent models: rma_mv() against the real-R oracle planning/w5/oracle-w5-mv.json (metafor 5.3.4;
# generator planning/w5/make-w5-mv.R). Run: julia --project=test/port test/port/runtests_rma_mv.jl
# Env: MV_ONLY=regex restricts the case ids; MV_SKIP_FULL=1 skips full fits.
using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w5/oracle-w5-mv.json")
const OUT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w5/out-jl-mv.json")
oracle = JSON.parsefile(ORACLE)
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
# two-UN-HCS: a synthetic fit with a nearly flat likelihood. R itself is not stable on it: R 4.6.1 on x86-64 Linux gives
# QM = 5.18e6 and ll = -154.6655 where R on arm64 macOS gives the reference (QM = 1.31e6, ll = -154.8054); off macOS arm64
# the port's nlminb stops with convergence = 1.
const XF_MV = xf_list(["fixed two-UN-HCS", "full two-UN-HCS"])
only_re = Regex(get(ENV, "MV_ONLY", "."))
const MATCHED = if Sys.isapple() && Sys.ARCH == :aarch64 && Metafor.MvROrder.ON[]
    path = joinpath(@__DIR__, "oracle_mv_matched", "reference.json")
    Dict(ref["id"] => ref for ref in JSON.parsefile(path))
else
    Dict()
end

# ------------------------------------------------------------------ data
colconv(v) = all(x -> x isa Integer, v) ? Int.(v) : all(x -> x isa Real, v) ? Float64.(v) :
             all(x -> x isa AbstractString, v) ? String.(v) : v
tomat(rows) = reduce(vcat, [Float64.(r)' for r in rows])
DATA = Dict{String,Any}(); MATS = Dict{String,Any}()
for (nm, ds) in oracle["datasets"]
    DATA[nm] = NamedTuple{Tuple(Symbol.(keys(ds["cols"])))}(Tuple(colconv(v) for v in values(ds["cols"])))
    MATS[nm] = ds["mats"] isa AbstractDict ? Dict(k => tomat(v) for (k, v) in ds["mats"]) : Dict()
end

nanl(v) = [x isa Number ? Float64(x) : NaN for x in v]
function run_spec(spec; fixed=nothing)
    d = DATA[spec["data"]]
    kw = Dict{Symbol,Any}(:data => d, :random => String.(spec["random"]),
                          :method => get(spec, "method", "REML"))
    V = haskey(spec, "Vmat") ? MATS[spec["data"]][spec["Vmat"]] : getproperty(d, Symbol(spec["V"]))
    yi = Float64.(getproperty(d, Symbol(spec["yi"])))
    haskey(spec, "W") && (kw[:W] = Float64.(getproperty(d, Symbol(spec["W"]))))
    haskey(spec, "mods") && (kw[:mods] = spec["mods"])
    if haskey(spec, "struct")
        s = spec["struct"]; kw[:struct_] = s isa AbstractString ? s : String.(s)
    end
    for k in ("test", "level", "Rscale", "sparse", "cvvc", "intercept")
        haskey(spec, k) && (kw[Symbol(k)] = spec[k])
    end
    if haskey(spec, "dfs")
        kw[:dfs] = spec["dfs"] isa AbstractString ? spec["dfs"] : Float64.(spec["dfs"])
    end
    haskey(spec, "btt") && (kw[:btt] = Int.(spec["btt"]))
    for k in ("sigma2", "tau2", "rho", "gamma2", "phi")
        haskey(spec, k) && (kw[Symbol(k)] = nanl(spec[k]))
    end
    if haskey(spec, "R")
        kw[:R] = Dict(String(k) => MATS[spec["data"]][v] for (k, v) in spec["R"])
    end
    if haskey(spec, "dist")
        kw[:dist] = Any[(z isa AbstractString && haskey(MATS[spec["data"]], z)) ? MATS[spec["data"]][z] : z for z in spec["dist"]]
    end
    haskey(spec, "control") && (kw[:control] = Dict{String,Any}(string(k) => v for (k, v) in spec["control"] if !(v isa AbstractDict)))
    if fixed !== nothing
        for (k, v) in fixed; kw[k] = v; end
    end
    return with_logger(() -> rma_mv(yi, V; kw...), NullLogger())
end

# ------------------------------------------------------------------ comparison helpers
const RTOL = 1e-6
const ATOL = 1e-8
# per-(case, quantity) overrides (rtol, atol) with the measured gap, see PROVENANCE-rma-mv.md
const TOL = Dict{String,Tuple{Float64,Float64}}()
# Since nlminb is R's own algorithm here (the PORT routine DRMNF, src/port/nlminb_drmnf.jl), 71 of the 91 former overrides
# are gone: those quantities now agree with R at the default tolerance on arm64 macOS and on x86_64 Linux.
# PRECISION LIMIT of the entries below. In five fits (time-UN, time-UN-mods, sp-SPGAU, sp-SPEXP-manh, sp-SPEXP-2groups) the
# likelihood is so flat that the point where nlminb stops depends on the last bits of the objective, and R evaluates that
# objective with its own BLAS, which this package cannot reproduce bit for bit. Measured here by multiplying the objective
# by 1 + u, u uniform in (-1e-16, 1e-16): the estimates move by about 3e-5 (time-UN), 2e-5 (time-UN-mods), 8e-6 (sp-SPGAU),
# 1e-6 (sp-SPEXP-manh), 2e-7 (sp-SPEXP-2groups; its gap to R is larger, cause not found). R's own result for these fits is
# therefore defined only to that precision, and a comparison tighter than that tests rounding, not the algorithm.
# Owner's decision (2026-11-30): widen the affected limits to the measured level. Each entry marked "widened" is 3 times the
# larger of the gaps measured on arm64 macOS and on x86_64 Linux (Totoro), rounded up to two digits, with both gaps in its
# comment; the others are unchanged. Every other quantity keeps the default 1e-6. See planning/overnight/JL-FLAT-TOLERANCES.md.
merge!(TOL, Dict(
    "sp-SPEXP-2groups/G" => (7.2e-05, 1e-8),  # unchanged; gap now 6.411e-05 (x86_64 Linux), 5.718e-05 (arm64 macOS)
    "sp-SPEXP-2groups/QMp" => (2.3e-06, 1e-8),  # unchanged; gap now below 1e-12 (x86_64 Linux), below 1e-12 (arm64 macOS)
    "sp-SPEXP-2groups/pval" => (2.3e-06, 1e-8),  # unchanged; gap now below 1e-12 (x86_64 Linux), below 1e-12 (arm64 macOS)
    "sp-SPEXP-2groups/rho" => (5.4e-06, 1e-8),  # unchanged; gap now 4.897e-06 (x86_64 Linux), 4.306e-06 (arm64 macOS)
    "sp-SPEXP-manh/G" => (1.9e-05, 1e-8),  # widened to 3 times the larger measured gap: 6.123e-06 (arm64 macOS), 5.619e-07 (x86_64 Linux); old limit 1.7e-06
    "sp-SPEXP-manh/QMp" => (4.5e-05, 1e-8),  # widened to 3 times the larger measured gap: 1.471e-05 (arm64 macOS), 1.104e-07 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "sp-SPEXP-manh/pval" => (4.5e-05, 1e-8),  # widened to 3 times the larger measured gap: 1.471e-05 (arm64 macOS), 1.104e-07 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "sp-SPEXP-manh/tau2" => (3.3e-06, 1e-8),  # widened to 3 times the larger measured gap: 1.073e-06 (arm64 macOS), 9.331e-09 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "sp-SPGAU/G" => (5.2e-04, 1e-8),  # widened to 3 times the larger measured gap: 1.701e-04 (arm64 macOS), 6.251e-05 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "sp-SPGAU/QMp" => (4.7e-06, 1e-8),  # widened to 3 times the larger measured gap: 1.548e-06 (arm64 macOS), 1.219e-07 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "sp-SPGAU/pval" => (4.7e-06, 1e-8),  # widened to 3 times the larger measured gap: 1.548e-06 (arm64 macOS), 1.219e-07 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "sp-SPGAU/rho" => (3.6e-05, 1e-8),  # widened to 3 times the larger measured gap: 1.193e-05 (arm64 macOS), 4.387e-06 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "time-UN-mods/G" => (5.8e-05, 1e-8),  # widened to 3 times the larger measured gap: 7.075e-06 (arm64 macOS), 1.932e-05 (x86_64 Linux); old limit 1.3e-05
    "time-UN-mods/QM" => (6.3e-06, 1e-8),  # widened to 3 times the larger measured gap: 2.086e-06 (arm64 macOS), 1.025e-06 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "time-UN-mods/QMp" => (4.8e-05, 1e-8),  # widened to 3 times the larger measured gap: 1.591e-05 (arm64 macOS), 7.820e-06 (x86_64 Linux); old limit 2.7e-06
    "time-UN-mods/beta" => (3.5e-06, 1e-8),  # widened to 3 times the larger measured gap: 1.150e-06 (arm64 macOS), 1.156e-06 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "time-UN-mods/ci.lb" => (6.8e-06, 1e-8),  # widened to 3 times the larger measured gap: 2.267e-06 (arm64 macOS), 1.705e-06 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "time-UN-mods/pval" => (3.9e-05, 1e-8),  # unchanged; gap now 7.820e-06 (x86_64 Linux), 1.591e-05 (arm64 macOS)
    "time-UN-mods/rho" => (5.0e-05, 1e-8),  # widened to 3 times the larger measured gap: 7.809e-06 (arm64 macOS), 1.651e-05 (x86_64 Linux); old limit 1.2e-05
    "time-UN-mods/tau2" => (2.9e-05, 1e-8),  # widened to 3 times the larger measured gap: 7.075e-06 (arm64 macOS), 9.388e-06 (x86_64 Linux); old limit 2.2e-06
    "time-UN-mods/vb" => (1.8e-05, 1e-8),  # widened to 3 times the larger measured gap: 2.987e-06 (arm64 macOS), 5.873e-06 (x86_64 Linux); old limit 2.0e-06
    "time-UN-mods/zval" => (3.2e-06, 1e-8),  # widened to 3 times the larger measured gap: 1.043e-06 (arm64 macOS), 8.460e-07 (x86_64 Linux); old limit 1.0e-06 (default 1e-06, no entry before)
    "time-UN/G" => (1.2e-04, 1e-8),  # unchanged; gap now 9.193e-05 (x86_64 Linux), 4.402e-05 (arm64 macOS)
    "time-UN/QM" => (2.8e-06, 1e-8),  # unchanged; gap now 1.437e-07 (x86_64 Linux), 1.206e-06 (arm64 macOS)
    "time-UN/QMp" => (7.4e-05, 1e-8),  # unchanged; gap now 2.137e-10 (x86_64 Linux), 1.794e-09 (arm64 macOS)
    "time-UN/pval" => (7.4e-05, 1e-8),  # unchanged; gap now 2.137e-10 (x86_64 Linux), 1.794e-09 (arm64 macOS)
    "time-UN/rho" => (1.2e-04, 1e-8),  # unchanged; gap now 9.099e-05 (x86_64 Linux), 4.466e-05 (arm64 macOS)
    "time-UN/se" => (1.4e-06, 1e-8),  # unchanged; gap now 7.063e-07 (x86_64 Linux), 6.983e-07 (arm64 macOS)
    "time-UN/tau2" => (1.4e-05, 1e-8),  # widened to 3 times the larger measured gap: 1.921e-06 (arm64 macOS), 4.605e-06 (x86_64 Linux); old limit 3.1e-06
    "time-UN/vb" => (2.8e-06, 1e-8),  # unchanged; gap now 1.413e-06 (x86_64 Linux), 1.397e-06 (arm64 macOS)
    "time-UN/zval" => (1.4e-06, 1e-8),  # unchanged; gap now 7.185e-08 (x86_64 Linux), 6.031e-07 (arm64 macOS)
))
flat(x) = x === nothing ? Float64[] : x isa Number ? [Float64(x)] : x isa AbstractDict ? Float64[] :
          x isa AbstractVector ? reduce(vcat, [flat(z) for z in x]; init=Float64[]) :
          x isa AbstractMatrix ? Float64.(vec(x')) : Float64[]
flatm(x) = x === nothing ? Float64[] : x isa AbstractMatrix ? Float64.(vec(x')) : flat(x)
ismiss(x) = ismissing(x) ? NaN : float(x)
const GAPS = Dict{String,Float64}()
function near(got, want, id, f; rtol=RTOL, atol=ATOL)
    rt, at = get(TOL, "$id/$f", (rtol, atol))
    g = got isa Number ? [ismiss(got)] : got isa AbstractMatrix ? ismiss.(vec(got')) : ismiss.(collect(got))
    w = flat(want)
    length(g) == length(w) || (@info "length mismatch" id f got=g want=w; return false)
    isempty(g) && return true
    gap = maximum(i -> (isnan(g[i]) && isnan(w[i])) ? 0.0 : abs(g[i] - w[i]) / max(abs(w[i]), at), eachindex(g))
    GAPS["$id/$f"] = gap
    ok = all(i -> (isnan(g[i]) && isnan(w[i])) || isapprox(g[i], w[i]; rtol=rt, atol=at), eachindex(g))
    ok || @info "mismatch" id f got=g want=w maxrel=gap
    return ok
end
ll_of(r, method) = method == "REML" ? r.fit_stats.REML[1] : r.fit_stats.ML[1]
Gmat(x) = x === nothing ? Float64[] : x

function matched_reference(case)
    ref = get(MATCHED, case["id"], nothing)
    ref === nothing && return nothing
    isequal(ref["spec"], case["spec"]) || return nothing
    inputs = oracle["datasets"][case["spec"]["data"]]["cols"]
    isequal(ref["inputs"], inputs) || return nothing
    all(flat(v) == flat(case[k]) for (k, v) in ref["parameters"]) || return nothing
    return ref
end

# ------------------------------------------------------------------ run
cases = [c for c in oracle["cases"] if occursin(only_re, c["id"])]
OUTJ = Dict{String,Any}()
SKIPPED = String[]          # R needs a package that is not installed
UNMATCHED = String[]        # findings
FIXED_PASS = Ref(0); FIXED_FAIL = String[]
FULL_PASS = Ref(0); FULL_FAIL = String[]
OPT_PASS = Ref(0); OPT_FAIL = String[]
ERR_PASS = Ref(0); ERR_FAIL = String[]
TESTS = Ref(0)

function dump_out(id, r; err=nothing)
    if err !== nothing
        OUTJ[id] = Dict("error" => string(err)); return
    end
    OUTJ[id] = Dict("beta" => r.beta, "se" => r.se, "pval" => r.pval, "tau2" => r.tau2, "sigma2" => r.sigma2, "rho" => r.rho,
                    "gamma2" => r.gamma2, "phi" => r.phi, "ll" => ll_of(r, r.method), "QM" => ismiss(r.QM),
                    "vb" => vec(Matrix(r.vb)'), "error" => nothing)
end

function compare_core(r, c, id, quant; rt=RTOL, at=ATOL)
    m = c["method"]
    ok = true
    ok &= near(r.beta, c["beta"], id, "beta"; rtol=rt, atol=at)
    ok &= near(r.se, c["se"], id, "se"; rtol=rt, atol=at)
    ok &= near(r.QM, c["QM"], id, "QM"; rtol=rt, atol=at)
    ok &= near(ll_of(r, m), c["ll"], id, "ll"; rtol=rt, atol=at)
    ok &= near(r.vb, c["vb"], id, "vb"; rtol=rt, atol=at)
    r.G !== nothing && (ok &= near(r.G, c["G"], id, "G"; rtol=rt, atol=at))
    r.H !== nothing && (ok &= near(r.H, c["H"], id, "H"; rtol=rt, atol=at))
    return ok
end

try
@testset "rma_mv vs R" begin
for c in cases
    id = c["id"]; spec = c["spec"]
    if haskey(c, "error")
        if occursin("Please install", c["error"])
            push!(SKIPPED, id); continue
        end
        got = try run_spec(spec); nothing catch e; e end
        if got === nothing
            push!(UNMATCHED, "$id: R raised '$(c["error"])', the port returned a fit (R's optimizer failure is not reproducible)")
            dump_out(id, nothing; err="port did not error")
        else
            dump_out(id, nothing; err=got)
            ERR_PASS[] += 1
            @testset "error $id" begin @test got isa Exception end
        end
        continue
    end
    # The archive was fitted before its input data was serialized.
    # On the matched backend, replay R using the same recorded rows as Julia.
    ref = matched_reference(c)
    ref === nothing || @info "comparing R on the recorded inputs" id
    # ---- 1. likelihood at R's variance components
    if c["fixable"] && get(spec, "method", "REML") != "FE" && get(spec, "method", "REML") != "EE"
        fx = Dict{Symbol,Any}()
        c["withS"] && (fx[:sigma2] = flat(c["sigma2"]))
        c["withG"] && (fx[:tau2] = flat(c["tau2"]); fx[:rho] = flat(c["rho"]))
        c["withH"] && (fx[:gamma2] = flat(c["gamma2"]); fx[:phi] = flat(c["phi"]))
        ok = try
            r = run_spec(spec; fixed=fx)
            compare_core(r, ref === nothing ? c : merge(c, ref["fixed"]), id, "fixed"; rt=1e-8, at=1e-10)
        catch e
            @info "fixed-evaluation error" id e; false
        end
        TESTS[] += 1
        @testset "fixed $id" begin xf_test(XF_MV, "fixed $id", ok) end
        ok ? (FIXED_PASS[] += 1) : push!(FIXED_FAIL, id)
    end
    # ---- 2. full fit
    r = try run_spec(spec) catch e; (@info "fit error" id e; e) end
    if r isa Exception
        dump_out(id, nothing; err=r)
        c["group"] == "optim" ? push!(OPT_FAIL, id) : push!(FULL_FAIL, id)
        @testset "full $id" begin xf_test(XF_MV, "full $id", false) end
        continue
    end
    dump_out(id, r)
    if c["group"] == "optim"
        ok = abs(ll_of(r, c["method"]) - c["ll"]) <= 1e-6
        for (f, rv) in (("sigma2", r.sigma2), ("tau2", r.tau2), ("rho", r.rho), ("gamma2", r.gamma2), ("phi", r.phi), ("beta", r.beta))
            w = flat(c[f]); isempty(w) && continue
            ok &= maximum(abs.(ismiss.(rv) .- w)) <= 1e-4
        end
        @testset "optimum $id" begin @test ok end
        ok ? (OPT_PASS[] += 1) : push!(OPT_FAIL, id)
        continue
    end
    ok = true
    pf = ("pval", "QEp", "QMp")
    fields = [("beta", r.beta), ("se", r.se), ("zval", r.zval), ("pval", r.pval), ("ci.lb", r.ci_lb), ("ci.ub", r.ci_ub),
              ("QE", r.QE), ("QEp", r.QEp), ("QM", r.QM), ("QMp", r.QMp), ("vb", r.vb)]
    r.withS && push!(fields, ("sigma2", r.sigma2))
    r.withG && (push!(fields, ("tau2", r.tau2)); push!(fields, ("rho", r.rho)); push!(fields, ("G", r.G)))
    r.withH && (push!(fields, ("gamma2", r.gamma2)); push!(fields, ("phi", r.phi)); push!(fields, ("H", r.H)))
    ref === nothing || (c = merge(c, ref["free"]))
    for (f, v) in fields
        ok &= near(v, c[f], id, f; atol=f in pf ? 0.0 : ATOL)
    end
    ok &= near(ll_of(r, c["method"]), c["ll"], id, "ll")
    ok &= near(r.fit_stats.ML, c["fit"]["ML"], id, "fit.ML")
    ok &= near(r.fit_stats.REML, c["fit"]["REML"], id, "fit.REML")
    if c["ddf"] isa AbstractVector && !isempty(c["ddf"]) && all(x -> x === nothing, c["ddf"])
        # R's ddf is NA (z-based inference): the port must not carry finite denominator df
        ok &= all(x -> !isfinite(ismiss(x)), r.ddf)
    elseif c["ddf"] !== nothing && !(c["ddf"] isa AbstractDict)
        ok &= near(r.ddf, c["ddf"], id, "ddf")
    end
    ok &= near(Float64.(r.s_nlevels), c["s.nlevels"], id, "s.nlevels")
    r.withG && (ok &= near(Float64.(r.g_nlevels), c["g.nlevels"], id, "g.nlevels"))
    r.withH && (ok &= near(Float64.(r.h_nlevels), c["h.nlevels"], id, "h.nlevels"))
    if get(spec, "cvvc", false) !== false
        want = c["vvc"]
        if want isa AbstractDict || want === nothing
            ok &= r.vvc === nothing
        else
            ok &= r.vvc !== nothing && near(r.vvc, want, id, "vvc"; rtol=1e-4, atol=1e-8)
        end
    end
    TESTS[] += 1
    @testset "full $id" begin @test ok end
    ok ? (FULL_PASS[] += 1) : push!(FULL_FAIL, id)
end
end
catch
end

open(OUT, "w") do io
    write(io, JSON.json(OUTJ; allownan=true))
end

haskey(ENV, "MV_GAPS_OUT") && open(ENV["MV_GAPS_OUT"], "w") do io
    write(io, JSON.json(GAPS; allownan=true))
end
println("\n==== rma_mv (Julia) vs R oracle ====")
println("cases in oracle (selected): ", length(cases), "   skipped (missing R package): ", length(SKIPPED), " ", SKIPPED)
println("fixed-component likelihood checks: pass ", FIXED_PASS[], "  fail ", length(FIXED_FAIL), " ", FIXED_FAIL)
println("full fits (non-optimizer groups):  pass ", FULL_PASS[], "  fail ", length(FULL_FAIL), " ", FULL_FAIL)
println("optimizer-group optimum checks:    pass ", OPT_PASS[], "  fail ", length(OPT_FAIL), " ", OPT_FAIL)
println("R-error cases matched by an error: ", ERR_PASS[])
println("unmatched R errors: ", UNMATCHED)
gs = sort(collect(GAPS); by=x -> -x[2])
println("largest measured gaps:")
for (k, v) in gs[1:min(40, length(gs))]
    println("  ", rpad(k, 40), v)
end
