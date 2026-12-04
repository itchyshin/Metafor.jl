# SPDX-License-Identifier: GPL-2.0-only
# compare Metafor.rma_glmm (UM.FS, UM.RS, CM.AL, CM.EL; measures OR, IRR, PLO, IRLN, RR, RD, PR, PLN; every control option)
# with real R metafor 5.3.4 (planning/w6/oracle-w6-glmm.json, 339 rma.glmm cases).
# A case where R raises an error passes only if Julia raises a real error (a not-implemented error does not count).
# Run: JULIA_NUM_THREADS=4 julia --project=test/port test/port/runtests_rma_glmm.jl [id-substring ...]
# Environment: GLMM_GAPS_OUT=<file> writes one line per (case, field) that exceeds its tolerance, with the measured gap.
#
# Tolerances (see PROVENANCE-glmm-datasets-util.md): deterministic fields (data handling, yi, vi, X, counts) rtol 1e-10; quantities
# from plain GLMs (glm.fit is replicated iteration by iteration) rtol 1e-8; every quantity that depends on lme4's
# optimiser (bobyqa), lme4's finite-difference Hessian, or on R's choice of optimiser for CM.EL: rtol 1e-4, or the per-case
# override in GLMM_TOL below (each with the measured gap).

using Test, Logging
# Run guard (JLFIX14). This file is a suite and also the helper that runtests_glmm_methods.jl includes (which
# runtests_options_util.jl includes in turn). Each of the three files counts itself in on entry and out at its end; the
# harness runs only in the outermost one. So a suite runs, and its tests count, whether it is the main program
# (`julia file.jl`), include()d by a per-file runner whose PROGRAM_FILE is empty (the overnight Totoro harness), or
# run by test/port/run_all.jl. Before JLFIX14 the guard was `abspath(PROGRAM_FILE) == @__FILE__`, which an include()
# never satisfies, so the per-file runner reported 0 tests for all three suites.
isdefined(@__MODULE__, :_GLMM_SUITE_DEPTH) || (const _GLMM_SUITE_DEPTH = Ref(0))
_GLMM_SUITE_DEPTH[] += 1
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "runtests_datasets_load.jl"))
include(joinpath(@__DIR__, "glmm_common.jl"))
using .GlmmCommon

const O = loadjson("oracle-w6-glmm.json")
const META = O["meta"]
const DATA = Dict(k => mkdata(v) for (k, v) in META["data"])
const FILTER = ARGS

# ---------------------------------------------------------------- oracle case -> Julia call

function R2julia(v, data)
    if v isa AbstractDict
        haskey(v, "__deparse") && return evalr(v["__deparse"], data)
        if haskey(v, "type") && haskey(v, "value")       # a serialised vector (digits)
            nm = get(v, "names", nothing)
            vals = rvec(v)
            return nm === nothing ? (length(vals) == 1 ? vals[1] : vals) :
                   NamedTuple{Tuple(Symbol.(nm))}(Tuple(Int.(vals)))
        end
        return Dict{String,Any}(k => R2julia(z, data) for (k, z) in v)
    elseif v isa AbstractVector
        isempty(v) && return Dict{String,Any}()
        all(z -> z isa Real, v) && return Float64[z for z in v]
        return Any[R2julia(z, data) for z in v]
    end
    return v
end

function base_kwargs(ds)
    b = META["base"][ds]
    kw = Dict{Symbol,Any}()
    for (k, v) in b
        if k == "data"
            continue
        elseif k == "measure"
            kw[:measure] = strip(v, '"')
        else
            kw[Symbol(k)] = Symbol(v)
        end
    end
    return kw
end

function case_kwargs(c)
    ds = c["dataset"]
    data = DATA[haskey(DATA, ds) ? ds : strip(META["base"][ds]["data"], '"')]
    kw = base_kwargs(ds)
    kw[:data] = data
    if get(c, "fit_args", nothing) === nothing && haskey(c, "call")     # calls written out in full (error cases)
        call = c["call"]
        occursin("data = pritz", call) && haskey(DATA, "pritz") && (data = DATA["pritz"]; kw[:data] = data)
        occursin("xi = xi", call) && (kw[:xi] = :xi)
        for key in ("measure", "method", "model")
            m = match(Regex(key * " = \"([^\"]*)\""), call)
            m !== nothing && (kw[Symbol(key)] = m.captures[1])
        end
        occursin("mi = ni - xi", call) && (kw[:mi] = Float64[ismissing(n) || ismissing(x) ? NaN : n - x for (n, x) in zip(data.ni, data.xi)])
        occursin("ai = ", call) || (foreach(k -> delete!(kw, k), (:ai, :bi, :ci, :di, :n1i, :n2i)))
    end
    for (k, v) in something(get(c, "fit_args", nothing), Dict())
        k == "measure" && v === nothing && (kw[:measure] = nothing; continue)
        val = R2julia(v, data)
        if k == "digits"
            kw[:digits] = val
        elseif k == "control"
            kw[:control] = val isa AbstractDict && isempty(val) ? nothing : val
        elseif k == "subset" && val isa Real
            kw[:subset] = [Int(val)]
        elseif k in ("slab", "subset", "mods")
            kw[Symbol(k)] = val
        elseif k == "btt"
            kw[:btt] = val isa Real ? Int(val) : Int.(val)
        elseif k == "nAGQ"
            kw[:nAGQ] = Int(val)
        elseif k == "verbose"
            kw[:verbose] = val
        else
            kw[Symbol(replace(k, "." => "_"))] = val
        end
    end
    id = c["id"]
    occursin("options-na.fail", id) && (kw[:na_action] = "na.fail")
    occursin("options-na.bogus", id) && (kw[:na_action] = "bogus")
    occursin("options-na.exclude", id) && (kw[:na_action] = "na.exclude")
    return kw
end

# ---------------------------------------------------------------- tolerances

const DET = ("k", "k.f", "k.yi", "k.eff", "k.all", "p", "p.eff", "parms", "yi", "vi", "X", "yi.f", "vi.f", "X.f", "ni", "ni.f", "ids",
             "not.na", "not.na.yivi", "btt", "m", "level", "int.only", "int.incl", "intercept", "QE.df", "QMdf", "dfs")
const GLMQ = ("beta", "se", "zval", "ci.lb", "ci.ub", "vb", "QM", "QE.Wld", "QE.LRT", "tau2", "I2", "H2", "vt", "sigma2", "rho")
# (case-id regex, field regex) -> (rtol, atol); each override is explained in PROVENANCE-glmm-datasets-util.md with its measured gap
const GLMM_TOL = Vector{Tuple{Regex,Regex,Float64,Float64}}()
isfile(joinpath(@__DIR__, "tol_glmm.jl")) && include(joinpath(@__DIR__, "tol_glmm.jl"))

# GLMM_STRICT=<rtol> (diagnostic runs only): every optimiser-dependent field is compared at this tighter relative
# tolerance instead of its class in tol_glmm.jl (fields declared not reproducible, rtol = Inf, stay skipped).
const STRICT = let v = get(ENV, "GLMM_STRICT", ""); isempty(v) ? nothing : parse(Float64, v) end

function tolof(cid, field, kind)
    for (rc, rf, rt, at) in GLMM_TOL
        if occursin(rc, cid) && occursin(rf, field)
            (STRICT !== nothing && isfinite(rt)) && return min(rt, STRICT), min(at, 1e-8)
            return rt, at
        end
    end
    field in DET && return 1e-10, 1e-12
    kind == :glm && return 1e-8, 1e-10
    return STRICT === nothing ? 1e-4 : min(1e-4, STRICT), 1e-8
end

# ---------------------------------------------------------------- comparison

function got_fields(r)
    fs = r.fit_stats.ML
    g = Dict{String,Vector{Float64}}()
    nn(x) = x isa Missing ? NaN : Float64(x)
    g["beta"] = r.beta; g["se"] = r.se; g["zval"] = r.zval; g["pval"] = r.pval; g["ci.lb"] = r.ci_lb; g["ci.ub"] = r.ci_ub
    g["vb"] = vec(r.vb); g["tau2"] = [r.tau2]; g["se.tau2"] = [nn(r.se_tau2)]; g["sigma2"] = [nn(r.sigma2)]; g["rho"] = [nn(r.rho)]
    g["ci.lb.tau2"] = [nn(r.ci_lb_tau2)]; g["ci.ub.tau2"] = [nn(r.ci_ub_tau2)]
    g["I2"] = [r.I2]; g["H2"] = [r.H2]; g["vt"] = [r.vt]
    g["QE.Wld"] = [nn(r.QE_Wld)]; g["QEp.Wld"] = [nn(r.QEp_Wld)]; g["QE.LRT"] = [nn(r.QE_LRT)]; g["QEp.LRT"] = [nn(r.QEp_LRT)]
    g["QE.df"] = [nn(r.QE_df)]; g["QM"] = [nn(r.QM)]; g["QMdf"] = [Float64(r.QMdf[1]), nn(r.QMdf[2])]; g["QMp"] = [nn(r.QMp)]
    for f in (:k, :k_f, :k_yi, :k_eff, :k_all, :p, :p_eff, :parms, :m)
        g[replace(string(f), "_" => ".")] = [Float64(getfield(r, f))]
    end
    g["int.only"] = [Float64(r.int_only)]; g["int.incl"] = [Float64(r.int_incl)]; g["intercept"] = [Float64(r.intercept)]
    g["yi"] = r.yi; g["vi"] = r.vi; g["X"] = vec(r.X); g["yi.f"] = r.yi_f; g["vi.f"] = r.vi_f; g["X.f"] = vec(r.X_f)
    g["ni"] = r.ni; g["ni.f"] = r.ni_f; g["ids"] = Float64.(r.ids)
    g["not.na"] = Float64.(r.not_na); g["not.na.yivi"] = Float64.(r.not_na_yivi)
    g["btt"] = Float64.(r.btt); g["level"] = [r.level]; g["dfs"] = [nn(r.dfs)]
    for (j, nm) in enumerate(("ll", "dev", "AIC", "BIC", "AICc"))
        g["fit.stats." * nm] = [fs[j]]
    end
    return g
end

const NUMFIELDS = ["beta", "se", "zval", "pval", "ci.lb", "ci.ub", "vb", "tau2", "se.tau2", "sigma2", "rho", "ci.lb.tau2",
                   "ci.ub.tau2", "I2", "H2", "vt", "QE.Wld", "QEp.Wld", "QE.LRT", "QEp.LRT", "QE.df", "QM", "QMdf", "QMp", "k",
                   "k.f", "k.yi", "k.eff", "k.all", "p", "p.eff", "parms", "int.only", "int.incl", "intercept", "yi", "vi", "X",
                   "yi.f", "vi.f", "X.f", "ni", "ni.f", "ids", "not.na", "not.na.yivi", "btt", "m", "level", "dfs"]

function casekind(c)
    fa = something(get(c, "fit_args", nothing), Dict())
    mod = get(fa, "model", "UM.FS"); meth = get(fa, "method", "ML")
    meas = META["base"][c["dataset"]]["measure"]
    fa === nothing && (fa = Dict())
    glmonly = meth in ("FE", "EE", "CE") && (mod == "UM.FS" || mod == "CM.AL" || meas in ("\"PLO\"", "\"IRLN\""))
    return glmonly ? :glm : :opt
end

function compare_fit(c, r)
    cid = c["id"]; kind = casekind(c)
    gf = got_fields(r)
    want = c["out"]["fields"]
    bad = Tuple{String,Float64,Float64,Float64}[]   # field, got-first, want-first, maxrel
    nchk = 0
    for nm in NUMFIELDS
        haskey(want, nm) || continue
        w = rvec(want[nm])
        nm == "QMdf" && (w = w)
        g = gf[nm]
        rtol, atol = tolof(cid, nm, kind)
        isinf(rtol) && continue                   # field declared not reproducible for this case (see tol_glmm.jl)
        if nm in ("dfs",) && isempty(w)
            continue
        end
        ok, mx, why = gapstats(g, w; rtol, atol)
        nchk += 1
        ok || push!(bad, (nm * (isempty(why) ? "" : "[" * why * "]"), isempty(g) ? NaN : g[1], isempty(w) ? NaN : w[1], mx))
    end
    # fit statistics
    fsw = haskey(want, "fit.stats") ? want["fit.stats"]["columns"]["ML"] : nothing; wv = fsw === nothing ? Float64[] : rvec(fsw)
    for (j, nm) in enumerate(fsw === nothing ? () : ("ll", "dev", "AIC", "BIC", "AICc"))
        rtol, atol = tolof(cid, "fit.stats." * nm, kind)
        isinf(rtol) && continue
        ok, mx, _ = gapstats(gf["fit.stats." * nm], [wv[j]]; rtol, atol)
        nchk += 1
        ok || push!(bad, ("fit.stats." * nm, gf["fit.stats." * nm][1], wv[j], mx))
    end
    # strings
    for (nm, gv) in (("measure", r.measure), ("method", r.method), ("model", r.model), ("test", r.test))
        haskey(want, nm) || continue
        nchk += 1
        rstr(want[nm]) == [gv] || push!(bad, (nm, NaN, NaN, Inf))
    end
    haskey(want, "slab") && (nchk += 1; rstr(want["slab"]) == r.slab || push!(bad, ("slab", NaN, NaN, Inf)))
    xw = haskey(want, "X") ? get(want["X"], "dimnames", nothing) : nothing
    if xw !== nothing && length(xw) == 2 && xw[2] !== nothing
        nchk += 1
        String.(xw[2]) == r.coefnames || push!(bad, ("colnames(X): " * join(r.coefnames, ",") * " vs " * join(xw[2], ","), NaN, NaN, Inf))
    end
    return bad, nchk
end

# ---------------------------------------------------------------- run

mutable struct Res
    id::String; group::String; status::Symbol; detail::String; gap::Float64; nwarn_jl::Int; nwarn_r::Int; msg_match::Bool; secs::Float64
end

function group_of(c)
    fa = something(get(c, "fit_args", nothing), Dict())
    ds = get(c, "dataset", "")
    ds == "" && return "none"
    meas = strip(get(get(META["base"], ds, Dict()), "measure", "?"), '"')
    haskey(fa, "measure") && fa["measure"] !== nothing && (meas = fa["measure"])
    mod = get(fa, "model", "UM.FS"); meth = get(fa, "method", "ML")
    meas in ("PLO", "IRLN") && (mod = "-")
    (meas == "IRR" && mod == "CM.AL") && (mod = "CM.EL")
    return string(meas, " ", mod, " ", meth in ("FE", "EE", "CE") ? "FE" : "ML")
end

normerr(s) = replace(strip(s), r"\s+" => " ")

function run_case(c)
    cid = c["id"]; grp = group_of(c)
    if haskey(c, "crash") || !haskey(c, "dataset")
        return Res(cid, grp, :notrun, "R crash / not run", 0.0, 0, 0, false, 0.0)
    end
    kw = try
        case_kwargs(c)
    catch e
        return Res(cid, grp, :harness, sprint(showerror, e), NaN, 0, 0, false, 0.0)
    end
    t0 = time()
    val, warns, ok = run_collect(() -> MP.rma_glmm(; kw...))
    secs = time() - t0
    nwr = length(get(c, "warnings", []))
    if haskey(c, "error")
        if ok
            return Res(cid, grp, :err_missed, "R: " * first(c["error"], 80), NaN, length(warns), nwr, false, secs)
        elseif val isa MP.NotImplementedInPort
            return Res(cid, grp, :notimpl, first(val.msg, 100), NaN, length(warns), nwr, false, secs)
        else
            pm = first(sprint(showerror, val), 300)
            mm = occursin(normerr(c["error"]), normerr(pm))
            return Res(cid, grp, :err_ok, mm ? "message matches" : "R: " * first(c["error"], 70) * " | Julia: " * first(pm, 70), NaN,
                       length(warns), nwr, mm, secs)
        end
    end
    if !ok
        if val isa MP.NotImplementedInPort
            return Res(cid, grp, :notimpl, first(val.msg, 100), NaN, length(warns), nwr, false, secs)
        end
        return Res(cid, grp, :own_err, first(first(split(sprint(showerror, val), '\n')), 160), NaN, length(warns), nwr, false, secs)
    end
    r = val
    bad, nchk = try
        compare_fit(c, r)
    catch e
        return Res(cid, grp, :harness, "compare: " * first(sprint(showerror, e), 160), NaN, length(warns), nwr, false, secs)
    end
    if isempty(bad)
        return Res(cid, grp, :match, "$nchk fields", 0.0, length(warns), nwr, false, secs)
    end
    worst = argmax([b[4] for b in bad])
    det = join(["$(b[1]): got $(round(b[2]; sigdigits=8)) want $(round(b[3]; sigdigits=8)) gap $(round(b[4]; sigdigits=3))" for b in bad[1:min(4, length(bad))]], "; ")
    return Res(cid, grp, :unmatched, det, bad[worst][4], length(warns), nwr, false, secs)
end

function main()
    cases = [c for c in O["cases"] if c["fn"] == "rma.glmm"]
    !isempty(FILTER) && (cases = [c for c in cases if any(f -> occursin(f, c["id"]), FILTER)])
    results = Res[]
    for c in cases
        res = run_case(c)
        push!(results, res)
        println(rpad(string(res.status), 10), " ", rpad(res.id, 52), " ", rpad(string(round(res.secs; digits=1)), 5), "s  ", first(res.detail, 220))
    end
    println("\n==== summary by group (status counts) ====")
    groups = sort(unique(r.group for r in results))
    stats = [:match, :unmatched, :err_ok, :err_missed, :own_err, :notimpl, :notrun, :harness]
    println(rpad("group", 22), join([rpad(string(s), 11) for s in stats]), "total")
    for g in groups
        rs = [r for r in results if r.group == g]
        println(rpad(g, 22), join([rpad(string(count(r -> r.status == s, rs)), 11) for s in stats]), length(rs))
    end
    println(rpad("ALL", 22), join([rpad(string(count(r -> r.status == s, results)), 11) for s in stats]), length(results))
    nw_agree = count(r -> (r.nwarn_jl > 0) == (r.nwarn_r > 0), results)
    println("warning presence agrees with R in $nw_agree of $(length(results)) cases")
    println("error message matches in $(count(r -> r.msg_match, results)) of $(count(r -> r.status == :err_ok, results)) matched-error cases")
    out = get(ENV, "GLMM_GAPS_OUT", "")
    if !isempty(out)
        open(out, "w") do io
            for r in results
                println(io, join([r.id, r.group, r.status, r.gap, r.detail], "\t"))
            end
        end
    end
    @testset "rma_glmm vs R oracle" begin
        @test count(r -> r.status in (:match, :err_ok), results) > 0
        # one test per case (JLFIX14). A case in glmm_must_match.txt (it matched R, or R's error was matched, in the
        # run that wrote the list) must still match: a failure here is a regression. A case outside the list that does
        # not match is a known gap, counted as broken (it is listed in the case lines above). R_UNSTABLE cases
        # (glmm_r_unstable.txt: R itself does not reproduce them at this tolerance) count as broken when they differ.
        # The per-case test applies on every platform (before JLFIX14 the must-match check ran on arm64 macOS only).
        lost = sort([r.id for r in results if r.id in MUST_MATCH && !(r.id in R_UNSTABLE) && !(r.status in (:match, :err_ok))])
        isempty(lost) || println("no longer matching R: ", join(lost, ", "))
        for r in results
            r.id in R_UNSTABLE && println("R not reproducible at this tolerance (not asserted): ", rpad(r.id, 34), " ", r.status)
        end
        for r in results
            r.status === :notrun && continue                 # R crashed or the case was not run in R: nothing to compare
            ok = r.status in (:match, :err_ok)
            @testset "$(r.id)" begin
                if ok || (r.id in MUST_MATCH && !(r.id in R_UNSTABLE))
                    @test r.status in (:match, :err_ok)
                else
                    @test_broken r.status in (:match, :err_ok)
                end
            end
        end
    end
    return results
end

# Case ids that matched R (status match, or R's error matched) in the full run of 2026-11-30 on arm64 macOS; written
# by hand from that run's output, one id per line. With an id filter only the cases that were run are checked.
const MUST_MATCH = let f = joinpath(@__DIR__, "glmm_must_match.txt")
    isfile(f) ? Set(String.(filter(!isempty, strip.(readlines(f))))) : Set{String}()
end

# Case ids whose Hessian-derived fields R itself does not reproduce within the tolerance class (reasons and
# measurements in the file); lines starting with # are comments.
const R_UNSTABLE = let f = joinpath(@__DIR__, "glmm_r_unstable.txt")
    isfile(f) ? Set(String.(filter(l -> !isempty(l) && !startswith(l, "#"), strip.(readlines(f))))) : Set{String}()
end

# the rule for a Hessian diagonal entry below the rounding error of the deviance (src/port/glmm_lme4.jl)
function test_flat_diag()
    @testset "finite-difference Hessian: sign of a flat direction" begin
        up(x) = 40 + (x[1] - 1)^2 + 1e-7 * exp(x[2])        # true curvature in x[2]: +1e-7
        down(x) = 40 + (x[1] - 1)^2 - 1e-7 * exp(x[2])      # true curvature in x[2]: -1e-7
        H0 = [2.0 0.0; 0.0 -1.1e-5]                         # the entry R had as +9.06e-6 came out as -1.10e-5
        @test MP._l4_flat_diag!(copy(H0), up, [1.0, 0.0]) == [2.0 0.0; 0.0 1.1e-5]
        @test MP._l4_flat_diag!(copy(H0), down, [1.0, 0.0]) == H0
        H1 = [2.0 0.0; 0.0 -3.0]                            # a resolved negative entry is left alone
        @test MP._l4_flat_diag!(copy(H1), up, [1.0, 0.0]) == H1
    end
end

_GLMM_SUITE_DEPTH[] -= 1
_GLMM_SUITE_DEPTH[] == 0 && (test_flat_diag(); main())
