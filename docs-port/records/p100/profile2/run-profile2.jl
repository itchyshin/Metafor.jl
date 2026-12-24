# SPDX-License-Identifier: GPL-2.0-only
# COPY for lane jl-p100-profile2-20dec (20 Dec 2026; changes listed in SPEC.md, made before any run) of planning/w5/jl-fits-j24/run-jl-fits.jl.
# FITS lane, Phase 2 (3 Dec 2026): fresh comparison of the Julia port's rma.uni, rma.ls, rma.mv, rma.glmm, selmodel, robust, permutest, profile,
# regtest, confint, anova, predict against real R metafor 5.3.4.  Oracle: oracle-jl-fits.json (make-jl-fits.R, same directory); same inputs on both sides.
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 ~/.juliaup/bin/julia --project=<scratch env: root Project/Manifest of Metafor.jl-m2 + JSON> run-jl-fits.jl [id-substring]
# ---- TOLERANCES, fixed BEFORE the first run and never changed per case (one per quantity kind):
#   "uni": numeric results of rma.uni fits without a scale model and of the methods and tests run on them (closed form, or the port's translation
#          of R's own iteration; also exact permutest and the seeded permutest draws): relative 1e-8, absolute 1e-10
#   "opt": numeric results of rma.ls, rma.mv, rma.glmm, selmodel fits, of robust() on them, and of every profile(): optimiser-dependent
#          (R: optim / nlminb / uniroot / lme4-style fits; the port: its own optimisers): relative 1e-6, absolute 1e-8
#   exact: strings, logicals, array dimensions, NA/NaN positions (NA and NaN are not told apart), +-Inf, printed text (compared line by
#   line after removing trailing blanks and trailing empty lines), error raised, error text (whitespace normalised).
using Test, Logging, JSON
push!(LOAD_PATH, "/Users/z3437171/local-scratch/lanes/jl-p100-profile2/clone/test/port")
include("/Users/z3437171/local-scratch/lanes/jl-p100-profile2/clone/src/Metafor.jl")
using .Metafor
const MP = Metafor
const DIR = @__DIR__
const O = JSON.parsefile(joinpath(DIR, "oracle-profile2.json"))
module PlotCmp   # lane jl-p100-profile2: the trace comparison of the plot comparisons (compare-trace.jl, unchanged copy)
using Printf
import ..Metafor
const MP = Metafor
include(joinpath(@__DIR__, "compare-trace.jl"))
end
const TOL = Dict("uni" => (1e-8, 1e-10), "opt" => (1e-6, 1e-8))
const PAT = isempty(ARGS) ? "" : ARGS[1]

# ------------------------------------------------------------------ data
isnullish(x) = x === nothing || (x isa AbstractString && x in ("NA", "NaN"))
function numdec(x)
    x === nothing && return missing
    x isa AbstractString && return x == "NA" ? missing : x == "NaN" ? NaN : x == "Inf" ? Inf : x == "-Inf" ? -Inf : error("bad $x")
    Float64(x)
end
function tocol(v)
    nn = [x for x in v if !(x === nothing)]
    if !isempty(nn) && all(x -> x isa AbstractString && !(x in ("NA", "NaN", "Inf", "-Inf")), nn)
        return Union{Missing,String}[x === nothing ? missing : String(x) for x in v]
    end
    Union{Missing,Float64}[numdec(x) for x in v]
end
const DATA = Dict{String,Any}(nm => NamedTuple{Tuple(Symbol.(collect(keys(d))))}(Tuple(tocol(v) for v in values(d))) for (nm, d) in O["datasets"] if nm != ".VB")
const VB = (rows = O["datasets"][".VB"]["v"][".mat"]; Float64[Float64(rows[i][j]) for i in eachindex(rows), j in eachindex(rows[1])])
const MODELS = Dict{String,Any}(m["id"] => m for m in O["models"])

# ------------------------------------------------------------------ arguments
function cvt(v, d)
    if v isa AbstractString
        v == ".VB" && return VB
        startswith(v, "@") && return getproperty(d, Symbol(v[2:end]))
        v == "exp" && return exp
        return String(v)
    elseif v isa AbstractDict && haskey(v, ".mat")
        rows = v[".mat"]
        return Float64[Float64(rows[i][j]) for i in eachindex(rows), j in eachindex(rows[1])]
    elseif v isa AbstractVector
        all(z -> z isa Bool, v) && return Bool[z for z in v]
        all(z -> z isa AbstractString, v) && return String[z for z in v]
        return all(z -> z isa Real, v) ? Float64[z for z in v] : v
    end
    v
end
const DROPKW = ("progbar", "plot")           # R-only presentation arguments of profile()
function kwargs(args, d)
    kw = Dict{Symbol,Any}()
    for (k, v) in args
        k in DROPKW && continue
        kk = k == "struct" ? "struct_" : replace(k, "." => "_")
        x = cvt(v, d)
        kk == "subset" && x isa AbstractVector{Float64} && (x = Int.(x))
        kw[Symbol(kk)] = x
    end
    kw
end
quiet(f) = Logging.with_logger(f, Logging.NullLogger())
const FITS = Dict{String,Any}(); const FITERR = Dict{String,String}()
const DATAOF = Dict{String,String}()            # data set of a fit (derived fits take their base fit's)
normws(s) = join(split(String(s)), " ")
errtext(e) = e isa ArgumentError ? e.msg : e isa ErrorException ? e.msg : hasproperty(e, :msg) ? String(e.msg) : sprint(showerror, e)
function mkfit(m)
    kind = m["kind"]
    if kind in ("sel", "rob")
        base = m["base"]; haskey(FITS, base) || error("base fit '$base' failed")
        d = DATA[DATAOF[base]]; kw = kwargs(m["args"], d)
        return quiet() do
            kind == "sel" ? MP.selmodel(FITS[base]; kw...) : MP.robust(FITS[base]; kw...)
        end
    end
    d = DATA[m["data"]]; kw = kwargs(m["args"], d)
    raw = get(m, "raw", false) === true
    if haskey(kw, :random) && kw[:random] isa AbstractString
        kw[:random] = [kw[:random]]
    end
    V = get(kw, :V, nothing); delete!(kw, :V)
    quiet() do
        kind == "uni" ? (m["id"] == "E_noyi" ? MP.rma_uni(nothing, d.vi; kw...) : raw ? MP.rma_uni(d.yi, d.vi; kw...) : MP.rma_uni(d.yi, d.vi; data=d, kw...)) :
        kind == "mv" ? MP.rma_mv(d.yi, V === nothing ? d.vi : V; data=d, kw...) :
        kind == "glmm" ? MP.rma_glmm(; data=d, kw...) : error("kind")
    end
end
for m in O["models"]
    id = m["id"]
    try
        FITS[id] = mkfit(m); DATAOF[id] = m["kind"] in ("sel", "rob") ? DATAOF[m["base"]] : m["data"]
    catch e
        FITERR[id] = errtext(e)
    end
end

# ------------------------------------------------------------------ operations
const FN = Dict("coef" => MP.coef, "vcov" => MP.vcov, "fitted" => MP.fitted, "residuals" => MP.residuals, "weights" => MP.weights,
                "logLik" => MP.logLik, "AIC" => MP.AIC, "BIC" => MP.BIC, "nobs" => MP.nobs, "df.residual" => MP.df_residual,
                "deviance" => MP.deviance, "fitstats" => MP.fitstats, "ranef" => MP.ranef, "blup" => MP.blup, "predict" => MP.predict,
                "confint" => MP.confint, "anova" => MP.anova, "regtest" => MP.regtest, "permutest" => MP.permutest, "profile" => MP.profile)
function famkind(id)      # "uni" | "ls" | "mv" | "glmm" | "sel", following robust() fits back to their base
    m = MODELS[id]; k = m["kind"]
    k == "rob" && return famkind(m["base"])
    k == "uni" && haskey(m["args"], "scale") && return "ls"
    k
end
tolkind(c) = c["fn"] in ("profile", "profile_plot") || (c["of"] !== nothing && c["of"]["fn"] == "profile") ? "opt" : famkind(c["fit"]) == "uni" ? "uni" : "opt"
function jprop(o, k::AbstractString)
    isempty(k) && return o
    parts = split(k, "\$")
    for p in parts
        mm = match(r"^\[\[(\d+)\]\]$", p)
        s = mm === nothing ? Symbol(replace(p, "." => "_")) : Symbol(mm[1])
        if mm !== nothing && o isa AbstractVector && !(o isa AbstractString)
            o = o[parse(Int, mm[1])]
        elseif o isa MP.FitStats && (j = findfirst(==(p), getfield(o, :names))) !== nothing
            o = getfield(o, :m)[:, j]
        elseif o isa AbstractMatrix && !isempty(CN[]) && (j = findfirst(==(p), CN[])) !== nothing
            o = o[:, j]          # R holds a data frame / named columns, the port a matrix with the coefficient names kept in the object
        elseif o isa AbstractDict
            o = haskey(o, p) ? o[p] : haskey(o, s) ? o[s] : getproperty(o, s)
        elseif o isa NamedTuple
            o = haskey(o, s) ? o[s] : throw(KeyError(p))
        elseif o isa MP.RmaList
            o = haskey(o, s) ? o[s] : throw(KeyError(p))
        else
            o = getproperty(o, s)
        end
    end
    o
end
const CN = Ref(String[])
othlist(c) = (z = get(c, "others", nothing); z === nothing ? String[] : z isa AbstractString ? String[z] : String[q for q in z])
rt(r) = r isa MP.PermutestRmaUni ? MP.rtext_permutest(r) : r isa MP.ProfileRma ? MP.rtext_profile(r) : sprint(show, MIME("text/plain"), r)
# make-jl-fits.R runs `set.seed(s); f(x, ...)` (the seed is taken out of the arguments), which is not the stream of
# `f(x, seed = s)` (R's permutest draws one number before its own set.seed). Lane 4 (4 Dec 2026): do the same here.
rseed!(kw) = (haskey(kw, :seed) && (MP.set_seed(Int(kw[:seed])); delete!(kw, :seed)); kw)
function evalop(c)
    x = FITS[c["fit"]]; d = DATA[DATAOF[c["fit"]]]
    args = kwargs(c["args"], d); oth = Any[FITS[i] for i in othlist(c)]
    fn = c["fn"]
    if fn == "fit"
        return x
    elseif fn == "profile_plot"     # lane jl-p100-profile2, SPEC change 1 (after the port fix 53a8b936): the same call as R, profile(x; args, plot = true, plot args)
        r = MP.Recorder()
        p = MP.profile(x; args..., plot = true, rec = r, kwargs(get(c, "pargs", Dict()), d)...)
        return (prof = p, trace = r.calls)
    elseif fn in ("print", "summary")
        kind = famkind(c["fit"])
        if c["of"] !== nothing
            o = c["of"]
            oa = kwargs(o["args"], d); ol = othlist(o)
            rseed!(oa)
            o["fn"] == "fitstats" && !isempty(ol) && (oa[:names] = [c["fit"]; ol])
            r = FN[o["fn"]](x, Any[FITS[i] for i in ol]...; oa...)
            return rt(r)
        end
        if fn == "summary"
            s = isempty(args) ? summary(x) : summary(x; args...)
            return kind == "glmm" ? sprint(show, MIME("text/plain"), s) : sprint(show, MIME("text/plain"), s)
        end
        isempty(args) && return sprint(show, MIME("text/plain"), x)
        kind == "mv" ? MP.rtext_mv(x; args...) :
        kind == "glmm" ? sprint(io -> MP.print_rma_glmm(io, x; args...)) : MP.rtext(x; args...)
    else
        fn == "fitstats" && !isempty(oth) && (args[:names] = [c["fit"]; othlist(c)])
        rseed!(args)
        FN[fn](x, oth...; args...)
    end
end
const SELNAMES = Dict("uni" => nothing)
function fitelems(c, r)   # the R elements of a "fit" case are looked up on the port object itself
    r
end

# ------------------------------------------------------------------ comparison
mutable struct Tally; n::Int; ok::Int; maxrel::Float64; end
const QUANT = Dict{String,Tally}()
const QABS = Dict{String,Float64}()   # largest absolute gap among the numbers that matched; the relative gap is taken only where |R value| >= 1e-3
const CUR = Ref((0, 0, 0.0))   # per case: numeric elements compared, ok, largest relative gap among the matching ones
tally(q) = get!(QUANT, q, Tally(0, 0, 0.0))
isna(x) = x === nothing || ismissing(x) || (x isa AbstractFloat && isnan(x))
flatvals(v) = v isa NamedTuple ? Any[z for z in values(v)] : v isa Missing ? Any[missing] : v isa Nothing ? Any[nothing] : v isa AbstractString || v isa Real || v isa Bool ? Any[v] :
              v isa Tuple ? Any[z for z in v] : v isa AbstractArray ? Any[z for z in vec(v)] :
              hasproperty(v, :data) ? flatvals(getproperty(v, :data)) : Any[z for z in v]
function cmpelem!(tk, key, rv, got, issues)
    rtol, atol = TOL[tk]; t = rv["t"]; want = rv["v"]
    g = try flatvals(got) catch e; push!(issues, "$key: cannot read port value ($(typeof(got)))"); return end
    q = t == "num" ? "numeric element ($tk)" : t == "chr" ? "text element" : "logical element"
    qt = tally(q)
    if length(g) != length(want)
        qt.n += 1; push!(issues, "$key: length $(length(g)) vs R $(length(want))"); return
    end
    rd = rv["d"]
    if rd !== nothing && length(rd) == 2 && got isa AbstractMatrix
        dimok = size(got) == (rd[1], rd[2]); tally("array dimensions").n += 1
        dimok ? (tally("array dimensions").ok += 1) : (push!(issues, "$key: size $(size(got)) vs R $(Tuple(rd))"); return)
    end
    for i in eachindex(want)
        qt.n += 1
        w = want[i]; x = g[i]
        if t == "num" && endswith(key, "slab") && x isa AbstractString   # row labels: R holds integer positions, the port their text
            ok = (w isa Real && isinteger(w)) ? x == string(Int(w)) : x == string(w); ok ? (qt.ok += 1) : push!(issues, "$key[$i]: got '$x', R $w"); continue
        end
        if w === nothing            # R NA (logical NA is written as null): NA and NaN are not told apart (rule above)
            isna(x) ? (qt.ok += 1) : push!(issues, "$key[$i]: got $x, R NA"); continue
        end
        if t == "num"
            if w isa AbstractString
                ok = w in ("NA", "NaN") ? isna(x) : (x isa Real && x == (w == "Inf" ? Inf : -Inf))
                ok ? (qt.ok += 1) : push!(issues, "$key[$i]: got $x, R $w")
            elseif isna(x) || !(x isa Real) || !isfinite(x)
                push!(issues, "$key[$i]: got $x, R $w")
            else
                dd = abs(Float64(x) - Float64(w))
                CUR[] = (CUR[][1] + 1, CUR[][2], CUR[][3])
                if dd <= atol + rtol * abs(w)
                    qt.ok += 1; abs(w) >= 1e-3 && (qt.maxrel = max(qt.maxrel, dd / abs(w))); QABS[q] = max(get(QABS, q, 0.0), dd)
                    CUR[] = (CUR[][1], CUR[][2] + 1, abs(w) >= 1e-3 ? max(CUR[][3], dd / abs(w)) : CUR[][3])
                else
                    push!(issues, "$key[$i]: got $x, R $w (rel gap $(w == 0 ? dd : dd / abs(w)))")
                end
            end
        elseif t == "lgl"
            ok = x isa Bool && x == w; ok ? (qt.ok += 1) : push!(issues, "$key[$i]: got $x, R $w")
        else
            ok = !ismissing(x) && String(x) == String(w); ok ? (qt.ok += 1) : push!(issues, "$key[$i]: got '$x', R '$w'")
        end
    end
end
cleanlines(s) = (l = [rstrip(z) for z in split(String(s), '\n')]; while !isempty(l) && isempty(l[end]); pop!(l); end; l)
function firstdiff(a, b)
    for i in 1:max(length(a), length(b))
        (i <= length(a) && i <= length(b) && a[i] == b[i]) && continue
        return "line $i: Julia '$(i <= length(a) ? a[i] : "<none>")' | R '$(i <= length(b) ? b[i] : "<none>")'"
    end
    "none"
end

const TRSTAT = Dict{String,Any}()
results = Dict{String,Any}(); FAM = Dict{String,Vector{Int}}()   # group => [cases, pass, fail, R-error cases, R-error matched exactly, R-error raised]
for c in O["cases"]
    (PAT == "" || occursin(PAT, c["id"])) || continue
    issues = String[]; err = nothing; res = nothing; jw = 0; CUR[] = (0, 0, 0.0)
    if haskey(c, "fit_error")
        err = get(FITERR, c["fit"], nothing)
        err === nothing ? push!(issues, "R fit error but port fitted") : normws(err) == normws(c["fit_error"]) || push!(issues, "fit error text differs")
    elseif haskey(FITERR, c["fit"])
        err = FITERR[c["fit"]]
    else
        logger = Test.TestLogger(min_level=Logging.Warn)
        try
            res = Logging.with_logger(logger) do; evalop(c) end
            CN[] = try String.(collect(getproperty(res, :coefnames))) catch; try String.(collect(getproperty(FITS[c["fit"]], :coefnames))) catch; String[] end end
        catch e
            err = errtext(e)
        end
        jw = length(logger.logs)
    end
    grp = c["group"]
    try
        if haskey(c, "fit_error")
            q = tally("error text equal to R's"); q.n += 1; (err !== nothing && normws(err) == normws(c["fit_error"])) && (q.ok += 1)
            q2 = tally("error raised where R stops"); q2.n += 1; err !== nothing && (q2.ok += 1)
        elseif haskey(c, "error")
            if err === nothing
                push!(issues, "R error '$(normws(c["error"]))' but the port returned a result")
            elseif normws(err) != normws(c["error"])
                push!(issues, "error text: R '$(normws(c["error"]))' | port '$(normws(err))'")
            end
            q = tally("error text equal to R's"); q.n += 1; (err !== nothing && normws(err) == normws(c["error"])) && (q.ok += 1)
            q2 = tally("error raised where R stops"); q2.n += 1; err !== nothing && (q2.ok += 1)
        elseif err !== nothing
            push!(issues, "port error: $(normws(err))")
        elseif haskey(c, "lines")
            want = [String(z) for z in c["lines"]]; want = cleanlines(join(want, "\n")); got = cleanlines(res)
            q = tally("printed text (line by line)"); q.n += 1
            got == want ? (q.ok += 1) : push!(issues, "text differs: " * firstdiff(got, want))
        else
            if haskey(c, "trace")        # lane jl-p100-profile2: graphics calls, compare.jl of the plot comparisons, kind B
                T = PlotCmp.Tally(); ni = length(issues)
                PlotCmp.compare_trace(PlotCmp.rtrace(c), res.trace, PlotCmp.TOL_B, issues, T)
                q = tally("graphics calls (trace)"); q.n += 1; length(issues) == ni && (q.ok += 1)
                TRSTAT[c["id"]] = Dict("nnum" => T.nnum, "nstr" => T.nstr, "rel" => T.rel, "abs" => T.abs, "expr_equal" => T.expr_equal, "expr_skipped" => T.expr_skipped, "usr_missing" => T.usr_missing, "ncalls" => length(res.trace))
                res = res.prof
            end
            isempty(c["out"]) && push!(issues, "oracle holds no comparable element (harness limit)")
            for (key0, rv) in collect(c["out"])
                key = key0 == ".value" ? "" : key0
                (key == "fit.stats" || key == "ret.fit") && continue    # fit.stats: same numbers are compared through fitstats(); ret.fit is an R call flag
                isempty(rv["v"]) && continue
                got = try jprop(res, key) catch e; push!(issues, "$key: element absent in port result ($(typeof(res)))"); tally("absent element").n += 1; continue end
                cmpelem!(tolkind(c), key, rv, got, issues)
            end
        end
    catch e
        push!(issues, "comparison failed: " * first(sprint(showerror, e), 200))
    end
    f = get!(FAM, grp, zeros(Int, 6))
    f[1] += 1; isempty(issues) ? (f[2] += 1) : (f[3] += 1)
    rerr = get(c, "error", get(c, "fit_error", nothing))
    if rerr !== nothing; f[4] += 1; err !== nothing && (f[6] += 1); (err !== nothing && normws(err) == normws(rerr)) && (f[5] += 1); end
    results[c["id"]] = Dict("group" => grp, "fn" => c["fn"], "fit" => c["fit"], "pass" => isempty(issues), "issues" => first(issues, 6), "r_error" => get(c, "error", get(c, "fit_error", nothing)),
                            "num_compared" => CUR[][1], "num_ok" => CUR[][2], "maxrel_ok" => CUR[][3], "julia_error" => err, "r_warnings" => get(c, "nwarn", 0), "julia_warnings" => jw)
end
open(joinpath(DIR, PAT == "" ? "results-profile2.json" : "results-partial.json"), "w") do io
    JSON.print(io, Dict("tolerances" => TOL, "cases" => results, "trace_stats" => TRSTAT,
        "families" => Dict(k => Dict("cases" => v[1], "pass" => v[2], "fail" => v[3], "r_error_cases" => v[4], "r_error_raised" => v[6], "r_error_text_equal" => v[5]) for (k, v) in FAM),
        "quantities" => Dict(k => Dict("compared" => t.n, "ok" => t.ok, "max_rel_gap_of_matching" => t.maxrel, "max_abs_gap_of_matching" => get(QABS, k, 0.0)) for (k, t) in QUANT)), 1)
end
println("\n==== groups (cases, pass, fail, R-error cases, text equal, raised)")
for (k, v) in sort(collect(FAM); by=first); println(rpad(k, 10), v); end
println("total ", sum(v[1] for v in values(FAM)), " pass ", sum(v[2] for v in values(FAM)), " fail ", sum(v[3] for v in values(FAM)))
println("==== quantities (compared, ok, max rel gap among matching)")
for (k, t) in sort(collect(QUANT); by=first); println(rpad(k, 34), t.n, "  ", t.ok, "  ", t.maxrel); end
println("==== failing cases (first 150)")
let n = 0
    for (id, r) in sort(collect(results); by=first)
        r["pass"] && continue; (n += 1) > 150 && break
        println(id, " :: ", first(r["issues"], 2))
    end
end
