# SPDX-License-Identifier: GPL-2.0-only
# Julia side of the comparison "anova of more than two models". Oracle: oracle-anova-more-models.json (make-oracle.R, live R). SPEC.md was written before this ran.
# Tolerance (SPEC.md): numbers rtol 1e-8 (plus atol 1e-10), NA/NaN told apart; integers, names, texts exact; error and warning text exact after collapsing white space.
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 julia --project=<environment with Metafor (this tree) and JSON> run-anova-more-models.jl [oracle file] [results file]
using Logging, JSON
using Metafor; const MP = Metafor
const DIR = @__DIR__
const OFILE = length(ARGS) >= 1 ? ARGS[1] : joinpath(DIR, "oracle-anova-more-models.json")
const RFILE = length(ARGS) >= 2 ? ARGS[2] : joinpath(DIR, "results-anova-more-models.json")
const O = JSON.parsefile(OFILE)
const RTOL = 1e-8; const ATOL = 1e-10
struct Collect <: AbstractLogger; w::Vector{String}; end
Logging.min_enabled_level(::Collect) = Logging.Warn; Logging.shouldlog(::Collect, a...) = true
Logging.handle_message(l::Collect, level, msg, a...; k...) = (level == Logging.Warn && push!(l.w, string(msg)); nothing)
errtxt(e) = e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e)
collapse(s) = strip(replace(String(s), r"\s+" => " "))
tokval(z) = z === nothing ? NaN : z isa AbstractString ? (z == "NA" || z == "NaN" ? NaN : z == "Inf" ? Inf : z == "-Inf" ? -Inf : error("token $z")) : Float64(z)
numv(v) = Float64[tokval(z) for z in (v isa AbstractVector ? v : [v])]
flat(v) = v === nothing ? Float64[] : v === missing ? [NaN] : v isa Number ? [float(v)] : v isa Tuple ? Float64[z === missing ? NaN : float(z) for z in v] : Float64[z === missing || z === nothing ? NaN : float(z) for z in vec(collect(v))]
const GAP = Ref(0.0)
function numcmp(got, want)
    g = flat(got); length(g) == length(want) || return "length $(length(g)) vs R $(length(want))"
    for i in eachindex(want)
        (isnan(g[i]) && isnan(want[i])) && continue
        (isnan(g[i]) || isnan(want[i])) && return "[$i]: got $(g[i]), R $(want[i])"
        d = abs(g[i] - want[i]); d <= ATOL + RTOL * abs(want[i]) || return "[$i]: got $(g[i]), R $(want[i]) (rel $(d/max(abs(want[i]),1e-300)))"
        want[i] != 0 && (GAP[] = max(GAP[], d / abs(want[i])))
    end
    ""
end
# ---- data: R's own doubles
const D = O["data"]; yi = Float64.(D["yi"]); vi = Float64.(D["vi"]); ablat = Float64.(D["ablat"]); year = Float64.(D["year"]); trial = Int.(D["trial"])
MP._RWIDTH[] = 200      # repair 1 (19 Dec 2026, after the first run): make-oracle.R prints with options(width = 200); the Julia side printed at 80, so the two printed cases compared a wrapped table with an unwrapped one
const bdat = (yi=yi, vi=vi, ablat=ablat, year=year, trial=trial)
quiet(f) = with_logger(f, NullLogger())
function fit(name)
    m = match(r"^(ML|REML|FE|DL|V|L)(\d)$", name); k = m[1]; j = parse(Int, m[2]); mods = ("", "~ ablat", "~ ablat + year")[j+1]
    if k == "V"
        return j == 0 ? MP.rma_mv(yi, vi; data=bdat, random=["~ 1 | trial"], method="ML") : MP.rma_mv(yi, vi; data=bdat, mods=mods, random=["~ 1 | trial"], method="ML")
    elseif k == "L"
        return MP.rma_uni(yi, vi; scale=("~ 1", "~ ablat", "~ ablat + year")[j+1], data=bdat, method="ML")
    end
    j == 0 ? MP.rma_uni(yi, vi; method=k) : MP.rma_uni(yi, vi; mods=mods, data=bdat, method=k)
end
const MX = Dict{String,Any}(); M(n) = get!(() -> quiet(() -> fit(n)), MX, n)
function call(c)
    kw = Dict{Symbol,Any}()
    ex = get(c, "extra", nothing)
    if ex !== nothing
        for (k, v) in ex; kw[Symbol(k)] = k == "btt" ? M(v) : v; end
    end
    MP.anova((M(n) for n in c["models"])...; kw...)
end
function runcase(c)
    lg = Collect(String[])
    r = try (with_logger(() -> call(c), lg), nothing) catch ex; ex isa InterruptException && rethrow(); (nothing, errtxt(ex)) end
    if get(c, "error", nothing) !== nothing
        r[2] === nothing && return "R stops ('$(c["error"])'), Julia returned a result"
        return collapse(r[2]) == collapse(c["error"]) ? "" : "error text: R '$(c["error"])' | Julia '$(first(r[2], 300))'"
    end
    r[2] === nothing || return "R returns a result, Julia stops: '$(first(r[2], 300))'"
    ww = sort(collapse.(String.(c["warnings"]))); gw = sort(collapse.(lg.w))
    ww == gw || return "warnings: R $(ww) | Julia $(gw)"
    a = r[1]
    if c["group"] == "J"
        got = rstrip.(split(sprint(show, MIME("text/plain"), a), '\n')); want = String.(c["lines"])
        while !isempty(got) && isempty(got[end]); pop!(got); end
        while !isempty(want) && isempty(want[end]); pop!(want); end      # repair 2 (19 Dec 2026, after the second run): the empty last line was dropped on the Julia side only
        return got == want ? "" : "printed lines differ: R $(want) | Julia $(got)"
    end
    res = c["res"]
    String(a.type) == res["type"] || return "type $(a.type) vs R $(res["type"])"
    if res["type"] == "LRT"
        String(a.method) == res["method"] || return "method $(a.method) vs R $(res["method"])"
        for k in ("fit.stats.f", "fit.stats.r", "parms.f", "parms.r", "LRT", "pval", "QE.f", "QE.r", "tau2.f", "tau2.r", "R2")
            g = getproperty(a, Symbol(replace(k, "." => "_"))); m = numcmp(g, numv(res[k])); m == "" || return "$k $m"
        end
    else
        String(a.test) == res["test"] || return "test $(a.test) vs R $(res["test"])"
        for k in ("QM", "QMdf", "QMp", "btt", "m")
            g = getproperty(a, Symbol(k)); m = numcmp(g, numv(res[k])); m == "" || return "$k $m"
        end
    end
    ""
end
results = Dict{String,Any}()
for c in O["cases"]
    msg = try runcase(c) catch ex; ex isa InterruptException && rethrow(); "Julia raised an unexpected error: " * first(errtxt(ex), 300) end
    results[c["id"]] = Dict("group" => c["group"], "pass" => msg == "", "issue" => msg, "r_error" => get(c, "error", nothing) !== nothing, "models" => length(c["models"]) + (get(c, "extra", nothing) !== nothing && haskey(c["extra"], "btt") ? 1 : 0))
end
open(RFILE, "w") do f; JSON.print(f, Dict("meta" => Dict("julia" => string(VERSION), "arch" => string(Sys.ARCH), "os" => string(Sys.KERNEL), "rtol" => RTOL, "atol" => ATOL, "largest_relative_gap" => GAP[], "oracle" => basename(OFILE)), "cases" => results), 1); end
println(count(v -> v["pass"], values(results)), " of ", length(results), " pass; largest relative gap of a matched number ", GAP[])
for (k, v) in sort(collect(results); by=first); v["pass"] || println("FAIL ", k, " :: ", first(v["issue"], 500)); end
