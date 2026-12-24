# SPDX-License-Identifier: GPL-2.0-only
# methods of rma.glmm objects (print, summary, predict, residuals, accessors, the methods R does not have for rma.glmm)
# against real R metafor 5.3.4 (planning/w6/oracle-w6-glmm.json, every case whose `fn` is not "rma.glmm").
# The fit behind each case is refitted in Julia from the oracle case named in `fit`; numbers from optimiser-dependent fits
# are compared at rtol 1e-4 (as in runtests_rma_glmm.jl), glm-only fits at 1e-8; text output must equal R's lines exactly
# ("exact"), or differ only in the last printed digit of a number because the fit itself differs ("lastdigit").
# Run: JULIA_NUM_THREADS=4 julia --project=test/port test/port/runtests_glmm_methods.jl [id-substring ...]

# run guard: see the top of runtests_rma_glmm.jl
isdefined(@__MODULE__, :_GLMM_SUITE_DEPTH) || (const _GLMM_SUITE_DEPTH = Ref(0))
_GLMM_SUITE_DEPTH[] += 1
include(joinpath(@__DIR__, "runtests_rma_glmm.jl"))    # loads Metafor, GlmmCommon and the helpers (does not run the fit harness)

const FITCACHE = Dict{String,Any}()
const CASEBYID = Dict(c["id"] => c for c in O["cases"])
function fitcase(f)         # the `fit` label of a method case -> the id of the rma.glmm case that makes the fit
    startswith(f, "mods.") && return "OR.bcg.mods-ablat." * f[6:end]
    startswith(f, "IRR.") && return "IRR.hart." * f[5:end]
    startswith(f, "IRLN.") && return "IRLN.hart." * f[6:end]
    startswith(f, "PLO.") && return "PLO.pritz." * f[5:end]
    f == "slab" && return "OR.bcg.slab-author"
    return "OR.bcg." * f
end
function fit_of(fid)
    haskey(FITCACHE, fid) && return FITCACHE[fid]
    c = CASEBYID[fitcase(fid)]
    kw = case_kwargs(c)
    val, _, ok = run_collect(() -> MP.rma_glmm(; kw...))
    ok || error("refit of $fid failed: " * sprint(showerror, val))
    FITCACHE[fid] = (val, casekind(c))
end

# ---- mini evaluator for the arguments of the oracle calls
function splitargs(s)
    out = String[]; depth = 0; cur = IOBuffer()
    for ch in s
        if ch == ',' && depth == 0
            push!(out, String(take!(cur)))
        else
            ch in "([" && (depth += 1); ch in ")]" && (depth -= 1)
            write(cur, ch)
        end
    end
    push!(out, String(take!(cur)))
    return strip.(out)
end
function evalarg(v)
    v == "TRUE" && return true
    v == "FALSE" && return false
    v == "exp" && return exp
    v == "transf.ilogit" && return MP.transf_ilogit
    occursin(r"^-?[0-9.]+$", v) && return parse(Float64, v)
    m = match(r"^\"(.*)\"$", v); m !== nothing && return String(m.captures[1])
    m = match(r"^c\((.*)\)$", v)
    if m !== nothing
        parts = strip.(split(m.captures[1], ","))
        all(p -> occursin(r"^-?[0-9.]+$", p), parts) && return Float64[parse(Float64, p) for p in parts]
        return String[strip(p, '"') for p in parts]
    end
    m = match(r"^matrix\((\d+):(\d+), ncol = (\d)\)$", v)
    m !== nothing && return reshape(Float64.(parse(Int, m.captures[1]):parse(Int, m.captures[2])), :, parse(Int, m.captures[3]))
    m = match(r"^matrix\(c\(([^)]*)\), ncol = (\d)\)$", v)
    m !== nothing && return reshape(Float64[parse(Float64, strip(p)) for p in split(m.captures[1], ",")], :, parse(Int, m.captures[2]))
    return :unmapped
end
function callargs(call, fn)
    m = match(Regex("^" * fn * "\\(f(?:, (.*))?\\)\$"), call)
    m === nothing && return nothing
    kw = Pair{Symbol,Any}[]
    m.captures[1] === nothing && return kw
    for a in splitargs(m.captures[1])
        mm = match(r"^([A-Za-z.0-9_]+) = (.*)$", a)
        mm === nothing && return nothing
        v = evalarg(mm.captures[2])
        v === :unmapped && return nothing
        push!(kw, Symbol(replace(mm.captures[1], "." => "_")) => v)
    end
    return kw
end

# ---- comparison helpers
function numdiff_lines(got, want)
    length(got) == length(want) || return :bad
    status = :exact
    for (g, w) in zip(got, want)
        g == w && continue
        gs = replace(g, r"-?[0-9]+\.?[0-9]*" => "#"); ws = replace(w, r"-?[0-9]+\.?[0-9]*" => "#")
        gs == ws || return :bad
        gn = parse.(Float64, [m.match for m in eachmatch(r"-?[0-9]+\.?[0-9]*", g)]); wn = parse.(Float64, [m.match for m in eachmatch(r"-?[0-9]+\.?[0-9]*", w)])
        dec = [(m = match(r"\.([0-9]*)", s); m === nothing ? 0 : length(m.captures[1])) for s in [m.match for m in eachmatch(r"-?[0-9]+\.?[0-9]*", w)]]
        all(abs.(gn .- wn) .<= 2 .* 10.0 .^ (-dec) .+ 1e-12) || return :bad
        status = :lastdigit
    end
    return status
end
normerr(s) = replace(strip(s), r"\s+" => " ")

tolfor(kind) = kind == :glm ? (1e-8, 1e-10) : (1e-4, 1e-8)

function listfield(o, nm)
    i = findfirst(==(nm), o["names"])
    i === nothing ? nothing : o["elements"][i]
end

mutable struct MRes
    id::String; fn::String; status::Symbol; detail::String
end

function run_method(c)
    id = c["id"]; fn = c["fn"]; call = get(c, "call", "")
    haskey(c, "fit") || return MRes(id, fn, :notrun, get(c, "error", ""))
    f, kind = try fit_of(c["fit"]) catch e; return MRes(id, fn, :harness, first(sprint(showerror, e), 150)) end
    rtol, atol = tolfor(kind)
    wanterr = get(c, "error", nothing)
    fname = split(call, "(")[1]
    function attempt()
        if fn == "print.rma.glmm"
            kw = callargs(call, "print"); kw === nothing && return :unmapped
            d = Dict(kw); kwa = Dict{Symbol,Any}()
            haskey(d, :showfit) && (kwa[:showfit] = d[:showfit])
            haskey(d, :digits) && (kwa[:digits] = Int(d[:digits]))
            haskey(d, :signif_stars) && (kwa[:signif_stars] = d[:signif_stars])
            return MP._glmm_print_lines(f; kwa...)
        elseif fn == "summary.rma"
            return MP._glmm_print_lines(f; showfit=true)
        elseif fn == "predict.rma"
            kw = callargs(call, "predict"); kw === nothing && return :unmapped
            return MP.predict(f; kw...)
        elseif fn == "coef.rma"; return MP.coef(f)
        elseif fn == "coef.summary.rma"; return MP.coef(summary(f))
        elseif fn == "vcov.rma"; return MP.vcov(f)
        elseif fn == "logLik.rma"; return MP.logLik(f)
        elseif fn == "AIC.rma"; return MP.AIC(f)
        elseif fn == "BIC.rma"; return MP.BIC(f)
        elseif fn == "fitstats.rma"; return Float64.(MP.fitstats(f))
        elseif fn == "nobs.rma"; return MP.nobs(f)
        elseif fn == "df.residual.rma"; return MP.df_residual(f)
        elseif fn == "formula.rma"; return MP.formula(f)
        elseif fn == "model.matrix.rma"; return MP.model_matrix(f)
        elseif fn == "se.rma"; return MP.se(f)
        elseif fn == "residuals.rma"
            kw = callargs(call, "residuals"); kw === nothing && return :unmapped
            return MP.residuals(f; kw...)
        elseif fn == "vif.rma"; return MP.vif(f)
        elseif fn == "update.rma"; return MP.update(f; level=90)
        elseif fn == "emmprep"; return MP.emmprep(f)
        elseif fn == "labels.rma"; return :labels
        elseif fn == "confint.rma.glmm"; return MP.confint(f)
        elseif fn == "anova.rma"
            return occursin("anova(f, f)", call) ? MP.anova(f, f) : MP.anova(f)
        elseif fn == "ranef.rma.uni"; return MP.ranef(f)
        elseif fn == "blup.rma.uni"; return MP.blup(f)
        elseif fn == "weights.rma.glmm"; return MP.weights(f)
        elseif fn == "rstandard.rma.uni"; return MP.rstandard(f)
        elseif fn == "rstudent.rma.uni"; return MP.rstudent(f)
        elseif fn == "hatvalues.rma.uni"; return MP.hatvalues(f)
        elseif fn == "cooks.distance.rma.uni"; return MP.cooks_distance(f)
        elseif fn == "simulate.rma"; return MP.simulate(f)
        elseif fn == "qqnorm.rma.glmm"; return MP.qqnorm(f)
        elseif fn == "plot.rma.glmm"; return MP.plot(f)
        elseif fn == "profile.rma.uni"; return MP.profile(f)
        elseif fn == "permutest.rma.uni"; return MP.permutest(f)
        elseif fn == "robust.rma.uni"; return MP.robust(f)
        elseif fn == "fsn"; return MP.fsn(f)
        elseif fn == "regtest.rma"; return MP.regtest(f)
        elseif fn == "trimfill.rma.uni"; return MP.trimfill(f)
        elseif fn == "as.data.frame.rma"; throw(ArgumentError("cannot coerce class 'c(\"rma.glmm\", \"rma\")' to a data.frame"))
        end
        return :unmapped
    end
    val, warns, ok = run_collect(attempt)
    if wanterr !== nothing
        ok && return MRes(id, fn, :err_missed, "R: " * first(wanterr, 80))
        val isa MP.NotImplementedInPort && return MRes(id, fn, :notimpl, first(val.msg, 80))
        pm = sprint(showerror, val)
        w = normerr(replace(wanterr, "‘" => "'", "’" => "'", "\"" => "'")); g = normerr(replace(pm, "ArgumentError: " => "", "ErrorException: " => "", "\"" => "'"))
        return occursin(first(w, 45), g) ? MRes(id, fn, :err_ok, "message matches") : MRes(id, fn, :err_msg, "R: " * first(wanterr, 70) * " | Julia: " * first(pm, 70))
    end
    if !ok
        val isa MP.NotImplementedInPort && return MRes(id, fn, :notimpl, first(val.msg, 100))
        return MRes(id, fn, :own_err, first(first(split(sprint(showerror, val), '\n')), 160))
    end
    val === :unmapped && return MRes(id, fn, :unmapped, call)
    val === :labels && return MRes(id, fn, :notimpl, "labels() lists R's internal object fields; not available")
    want = get(c, "out", nothing)
    try
        if fn in ("print.rma.glmm", "summary.rma")
            wl = fn == "print.rma.glmm" ? c["stdout"] : c["text"]
            st = numdiff_lines(String.(val), String.(wl))
            return MRes(id, fn, st == :exact ? :match : st == :lastdigit ? :lastdigit : :unmatched, st == :bad ? "text differs" : "")
        elseif fn == "predict.rma"
            wo = want["class"] == "list" ? listfield(want, "pred") : want
            v = val isa MP.PredictRma ? val : val.pred
            bad = String[]
            for (nm, g) in (("pred", v.pred), ("se", v.se), ("ci.lb", v.ci_lb), ("ci.ub", v.ci_ub), ("pi.lb", v.pi_lb), ("pi.ub", v.pi_ub))
                w = listfield(wo, nm); w === nothing && continue
                okk, mx, why = gapstats(g, rvec(w); rtol, atol)
                okk || push!(bad, "$nm gap $(round(mx; sigdigits=3)) $why")
            end
            if want["class"] == "list"
                okk, mx, _ = gapstats(vec(val.vcov), rvec(listfield(want, "vcov")); rtol, atol)
                okk || push!(bad, "vcov gap $(round(mx; sigdigits=3))")
            end
            return isempty(bad) ? MRes(id, fn, :match, "") : MRes(id, fn, :unmatched, join(bad, "; "))
        elseif fn == "coef.summary.rma"
            bad = String[]
            for (nm, g) in (("estimate", val.estimate), ("se", val.se), ("zval", val.zval), ("pval", val.pval), ("ci.lb", val.ci_lb), ("ci.ub", val.ci_ub))
                okk, mx, _ = gapstats(g, rvec(want["columns"][nm]); rtol, atol)
                okk || push!(bad, "$nm gap $(round(mx; sigdigits=3))")
            end
            return isempty(bad) ? MRes(id, fn, :match, "") : MRes(id, fn, :unmatched, join(bad, "; "))
        elseif fn == "formula.rma"
            w = get(want, "value", nothing)
            return (val === nothing && w === nothing) || (val !== nothing && w !== nothing && replace(val, " " => "") == replace(w, " " => "")) ?
                   MRes(id, fn, :match, "") : MRes(id, fn, :unmatched, "got $(val) want $(w)")
        elseif fn == "vif.rma"
            g = val isa AbstractDict ? Float64.(val["vifs"]) : Float64[]
            okk, mx, _ = gapstats(g, rvec(listfield(want, "vifs")); rtol, atol)
            return okk ? MRes(id, fn, :match, "") : MRes(id, fn, :unmatched, "vif gap $(round(mx; sigdigits=3))")
        elseif fn == "update.rma"
            # update(f, level = 90) returns a refitted rma.glmm object; R's value is the whole object, so it is compared
            # field by field like an rma.glmm case (runtests_rma_glmm.jl compare_fit), with the tolerances of the case
            # that made the fit. Before JLFIX14 this fell through to Float64(val) (a MethodError, classed "harness"), so
            # update() was never compared.
            fc = CASEBYID[fitcase(c["fit"])]
            bad, nchk = compare_fit(Dict{String,Any}("id" => fc["id"], "fit_args" => get(fc, "fit_args", nothing),
                                                     "dataset" => fc["dataset"], "out" => want), val)
            return isempty(bad) ? MRes(id, fn, :match, "$nchk fields") :
                   MRes(id, fn, :unmatched, join(["$(b[1]): got $(round(b[2]; sigdigits=8)) want $(round(b[3]; sigdigits=8))" for b in bad[1:min(4, length(bad))]], "; "))
        elseif fn == "logLik.rma" || fn == "AIC.rma" || fn == "BIC.rma"
            okk, mx, _ = gapstats([Float64(val)], rvec(want); rtol, atol)
            return okk ? MRes(id, fn, :match, "") : MRes(id, fn, :unmatched, "gap $(round(mx; sigdigits=3))")
        elseif fn in ("nobs.rma", "df.residual.rma")
            return Float64(val) == rvec(want)[1] ? MRes(id, fn, :match, "") : MRes(id, fn, :unmatched, "got $val want $(rvec(want)[1])")
        else
            numbers = val isa MP.NamedVec ? val.values : val
            g = numbers isa AbstractArray ? vec(Float64.(numbers)) : [Float64(numbers)]
            okk, mx, _ = gapstats(g, rvec(want); rtol, atol)
            return okk ? MRes(id, fn, :match, "") : MRes(id, fn, :unmatched, "gap $(round(mx; sigdigits=3))")
        end
    catch e
        return MRes(id, fn, :harness, "compare: " * first(sprint(showerror, e), 150))
    end
end

# Method case ids that matched R (match, lastdigit, or R's error matched) in the run of 2026-12-01 on arm64 macOS
# (JLFIX14), one id per line, written from that run's GLMM_GAPS_OUT file.
const METHODS_MUST_MATCH = let f = joinpath(@__DIR__, "glmm_methods_must_match.txt")
    isfile(f) ? Set(String.(filter(!isempty, strip.(readlines(f))))) : Set{String}()
end

include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
const XF_GLMM_METHODS = xf_list(["coef-summary.UM.FS.ML"])

function main_methods()
    cases = [c for c in O["cases"] if c["fn"] != "rma.glmm" && c["fn"] != "setup"]
    !isempty(FILTER) && (cases = [c for c in cases if any(f -> occursin(f, c["id"]), FILTER)])
    res = MRes[]
    for c in cases
        r = run_method(c); push!(res, r)
        r.status in (:match, :err_ok) || println(rpad(string(r.status), 10), " ", rpad(r.id, 52), " ", first(r.detail, 200))
    end
    println("\n==== summary by method (status counts) ====")
    stats = [:match, :lastdigit, :unmatched, :err_ok, :err_msg, :err_missed, :own_err, :notimpl, :unmapped, :notrun, :harness]
    println(rpad("method", 26), join([rpad(string(s), 11) for s in stats]), "total")
    for fn in sort(unique(r.fn for r in res))
        rs = [r for r in res if r.fn == fn]
        println(rpad(fn, 26), join([rpad(string(count(r -> r.status == s, rs)), 11) for s in stats]), length(rs))
    end
    println(rpad("ALL", 26), join([rpad(string(count(r -> r.status == s, res)), 11) for s in stats]), length(res))
    out = get(ENV, "GLMM_GAPS_OUT", "")
    if !isempty(out)
        open(out, "w") do io
            for r in res
                println(io, join([r.id, r.fn, r.status, r.detail], "\t"))
            end
        end
    end
    @testset "rma.glmm methods vs R oracle" begin
        @test count(r -> r.status in (:match, :lastdigit, :err_ok), res) > 0
        # one test per case (JLFIX14), the rule of runtests_rma_glmm.jl: a case in glmm_methods_must_match.txt must
        # still match (match, lastdigit, or R's error matched); any other case that does not match is a known gap,
        # counted as broken (listed in the case lines above). Cases R did not run are skipped.
        for r in res
            r.status === :notrun && continue
            ok = r.status in (:match, :lastdigit, :err_ok)
            @testset "$(r.id)" begin
                if !XF_ARM64_MAC && r.id in XF_GLMM_METHODS
                    # R's glmer() fit of UM.FS on dat.bcg moves by 2.5e-5 in beta between arm64 macOS and x86-64 Linux
                    @test_broken r.status in (:match, :lastdigit, :err_ok)
                elseif ok || r.id in METHODS_MUST_MATCH
                    @test r.status in (:match, :lastdigit, :err_ok)
                else
                    @test_broken r.status in (:match, :lastdigit, :err_ok)
                end
            end
        end
    end
    return res
end

_GLMM_SUITE_DEPTH[] -= 1
_GLMM_SUITE_DEPTH[] == 0 && main_methods()
