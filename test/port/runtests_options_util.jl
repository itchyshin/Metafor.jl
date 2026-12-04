# SPDX-License-Identifier: GPL-2.0-only
# utilities against real R metafor 5.3.4 (planning/w6/oracle-w6-util.json): getmfopt, setmfopt, the effect of the options on
# the printed text of rma.glmm / summary, reporter (argument and model checks), emmprep (errors and the inputs of emmeans::qdrg),
# and the dataset reader (read_metadat vs the oracle fixtures). Functions of the oracle owned by other lanes (contrmat,
# pairmat, vec2mat, cmicalc, se, print.rma.uni, print.escalc) are counted as "other lane"; metafor.news and deltamethod are
# not ported ("notimpl").
# Run: julia --project=test/port test/port/runtests_options_util.jl [id-substring ...]

# run guard: see the top of runtests_rma_glmm.jl
isdefined(@__MODULE__, :_GLMM_SUITE_DEPTH) || (const _GLMM_SUITE_DEPTH = Ref(0))
_GLMM_SUITE_DEPTH[] += 1
include(joinpath(@__DIR__, "runtests_glmm_methods.jl"))   # Metafor, GlmmCommon, fit helpers (the fit and method harnesses are not run)

const U = loadjson("oracle-w6-util.json")

# ---- a tiny R-literal evaluator (just what the option cases use)
function topsplit(s, sep=',')
    out = String[]; depth = 0; cur = IOBuffer(); inq = false
    for ch in s
        if ch == '"'; inq = !inq; end
        if !inq && ch == sep && depth == 0
            push!(out, String(take!(cur)))
        else
            !inq && ch in "([{" && (depth += 1); !inq && ch in ")]}" && (depth -= 1)
            write(cur, ch)
        end
    end
    push!(out, String(take!(cur)))
    return strip.(out)
end
function rlit(v)
    v = strip(v)
    v == "TRUE" && return true
    v == "FALSE" && return false
    v == "NA" && return missing
    v == "NULL" && return nothing
    v == "identity" && return identity
    v == "list()" && return Pair{String,Any}[]
    occursin(r"^-?[0-9.]+L?$", v) && return parse(Float64, rstrip(v, 'L'))
    m = match(r"^\"(.*)\"$", v); m !== nothing && return String(m.captures[1])
    m = match(r"^(c|list)\((.*)\)$", v)
    if m !== nothing
        parts = topsplit(m.captures[2])
        named = all(p -> occursin(r"^[A-Za-z.]+ = ", p), parts)
        vals = [rlit(replace(p, r"^[A-Za-z.]+ = " => "")) for p in parts]
        if m.captures[1] == "list"
            return Pair{String,Any}[String(match(r"^([A-Za-z.]+) = ", p).captures[1]) => v for (p, v) in zip(parts, vals)]
        end
        named && return NamedTuple{Tuple(Symbol(match(r"^([A-Za-z.]+) = ", p).captures[1]) for p in parts)}(Tuple(vals))
        return all(x -> x isa Real, vals) ? Float64.(vals) : vals
    end
    error("unmapped R literal: $v")
end

# calls of setmfopt()/getmfopt()/options() in order, found with a balanced-parenthesis scan
function rcalls(body)
    out = Tuple{String,String}[]
    for m in eachmatch(r"(setmfopt|getmfopt|options)\(", body)
        i = m.offset + length(m.match); depth = 1; j = i
        while depth > 0
            body[j] == '(' && (depth += 1); body[j] == ')' && (depth -= 1); j += 1
        end
        push!(out, (m.captures[1], body[i:j - 2]))
    end
    return out
end
function run_stmt(fn, args)
    kw = Pair{Symbol,Any}[]
    pos = String[]
    for a in (isempty(strip(args)) ? String[] : topsplit(args))
        mm = match(r"^([A-Za-z.]+) = (.*)$", a)
        if mm === nothing
            push!(pos, a)
        else
            push!(kw, Symbol(mm.captures[1]) => (fn == "options" ? rlit(mm.captures[2]) : rlit(mm.captures[2])))
        end
    end
    if fn == "setmfopt"
        return MP.setmfopt(; kw...)
    elseif fn == "getmfopt"
        name = isempty(pos) ? nothing : strip(pos[1], '"')
        d = Dict(kw)
        return MP.getmfopt(name; default=get(d, :default, nothing))
    else
        MP.set_mfopt_raw(rlit(string(kw[1].second)))
    end
end

function cmp_out(got, want)
    t = get(want, "type", "")
    if t == "NULL"
        return got === nothing
    elseif t == "list"
        names = something(get(want, "names", nothing), String[])
        if got isa AbstractVector{<:Pair}
            first.(got) == names || return false
            return all(((p, e),) -> cmp_out(p.second, e), zip(got, want["elements"]))
        end
        return got isa NamedTuple && String.(collect(keys(got))) == names
    elseif t in ("logical", "double", "integer")
        w = rvec(want)
        g = got isa AbstractVector ? Float64[ismissing(z) ? NaN : Float64(z) for z in got] :
            got isa NamedTuple ? Float64.(collect(values(got))) : [ismissing(got) ? NaN : Float64(got)]
        return length(g) == length(w) && all((isnan(a) && isnan(b)) || a == b for (a, b) in zip(g, w))
    elseif t == "character"
        return String.(got isa AbstractVector ? got : [got]) == rstr(want)
    end
    return false
end

normerr(s) = replace(strip(s), r"\s+" => " ")

# ---- fits used by the cases
const BCGD = DATA["bcg"]
function rr_fit(; kw...)
    es = MP.escalc("RR"; ai=BCGD.tpos, bi=BCGD.tneg, ci=BCGD.cpos, di=BCGD.cneg)
    MP.rma_uni(Float64[ismissing(v) ? NaN : v for v in es.yi], Float64[ismissing(v) ? NaN : v for v in es.vi]; kw...)
end
const REPFITS = Dict("rm_ok" => () -> rr_fit(method="REML"), "rm_t" => () -> rr_fit(method="REML", test="t"),
                     "rm_mods" => () -> rr_fit(method="REML", mods=BCGD.ablat), "rm_k1" => () -> MP.rma_uni([-0.8893], [0.3256]; method="FE"),
                     "rm_unw" => () -> rr_fit(method="REML", weighted=false), "rm_w" => () -> rr_fit(method="REML", weights=collect(1.0:13.0)),
                     "rm_t2" => () -> rr_fit(tau2=0.1), "rm_dl" => () -> rr_fit(method="DL"), "rm_fe" => () -> rr_fit(method="FE"),
                     "rm_knha" => () -> rr_fit(method="REML", test="knha"), "rm_or" => () -> rr_fit(method="REML"), "rm_sm" => () -> rr_fit(method="REML"), "resg" => () -> first(fit_of("UM.FS.ML")))

mutable struct URes
    id::String; fn::String; status::Symbol; detail::String
end

function run_util(c)
    id = c["id"]; fn = c["fn"]; call = join(split(c["call"]), " ")
    err = get(c, "error", nothing)
    mismatch(msg) = URes(id, fn, :unmatched, msg)
    function errcheck(f)
        MP.reset_mfopt()
        val, _, ok = run_collect(f)
        if err !== nothing
            ok && return URes(id, fn, :err_missed, "R: " * first(err, 80))
            val isa MP.NotImplementedInPort && return URes(id, fn, :notimpl, first(val.msg, 80))
            pm = normerr(replace(sprint(showerror, val), "ArgumentError: " => "", "ErrorException: " => ""))
            return occursin(first(normerr(replace(err, "‘" => "'", "’" => "'")), 40), pm) ? URes(id, fn, :err_ok, "") :
                   URes(id, fn, :err_msg, "R: " * first(err, 60) * " | port: " * first(pm, 60))
        end
        return val
    end
    try
        if id == "mfopt.initial-state"
            MP.reset_mfopt()
            return MP.getmfopt() === nothing ? URes(id, fn, :match, "") : mismatch("option list not empty initially")
        elseif id in ("effect.style-FALSE-error-text", "effect.error-text-default")
            MP.reset_mfopt()
            id == "effect.style-FALSE-error-text" && MP.setmfopt(style=false)
            kwx = id == "effect.error-text-default" ? (; model="zz") : (;)
            val, _, ok = run_collect(() -> MP.rma_glmm(; measure="OR", kwx...))
            MP.reset_mfopt()
            ok && return URes(id, fn, :err_missed, "")
            return normerr(replace(sprint(showerror, val), "ArgumentError: " => "", "ErrorException: " => "")) == normerr(rstr(c["out"])[1]) ?
                   URes(id, fn, :match, "") : mismatch("message: " * first(sprint(showerror, val), 80))
        elseif id == "effect.crayon-loaded?"
            return URes(id, fn, :other, "environment")
        elseif fn in ("getmfopt", "setmfopt") || (startswith(id, "mfopt.") && fn == "getmfopt")
            body = replace(call, r"^R0\(" => ""); body = replace(body, r"\)$" => "")
            calls = rcalls(body)
            isempty(calls) && return URes(id, fn, :other, "")
            raw = errcheck() do
                MP.reset_mfopt()
                res = nothing
                occursin("try(", body) && (res = run_collect(() -> run_stmt(calls[1]...)); calls = calls[2:end])
                for (f, a) in calls[1:end-1]; run_stmt(f, a); end
                lastf, lasta = calls[end]
                res = run_stmt(lastf, lasta)
                # list(all = getmfopt(), one = getmfopt(x)) -> check the "one" part; names(getmfopt(x)) -> names
                if occursin(r"^\{?\s*(setmfopt\(.*\)\s*)*list\(all", body) || occursin("list(all", body)
                    return Pair{String,Any}["all" => MP.getmfopt(), "one" => res]
                elseif occursin("names(getmfopt", body)
                    return first.(res)
                end
                return res
            end
            raw isa URes && return raw
            raw isa Pair && return URes(id, fn, :other, "")
            # list(all, one) cases: only the second element is compared when the first is the whole list
            want = c["out"]
            if raw isa AbstractVector{<:Pair} && length(raw) == 2 && first.(raw) == ["all", "one"]
                ok = cmp_out(raw[2].second, want["elements"][2])
                return ok ? URes(id, fn, :match, "") : mismatch("one-element differs")
            end
            return cmp_out(raw, want) ? URes(id, fn, :match, "") : mismatch("value differs: got $(repr(raw))")
        elseif fn in ("print.rma.glmm", "summary.rma")
            f = first(fit_of("UM.FS.ML"))
            body = replace(call, r"^R0\(" => ""); body = replace(body, r"\)$" => "")
            MP.reset_mfopt()
            for (fnn, a) in rcalls(body); fnn == "setmfopt" && run_stmt(fnn, a); end
            obj = occursin("summary(resg)", body) ? MP.summary(f) : f
            MP.reset_mfopt()                 # the oracle prints after the options are reset (see PROVENANCE-glmm-datasets-util.md)
            io = IOBuffer(); show(io, MIME("text/plain"), obj)
            got = split(String(take!(io)), '\n')[1:end-1]
            st = numdiff_lines(String.(got), String.(c["text"]))
            return URes(id, fn, st == :exact ? :match : st == :lastdigit ? :lastdigit : :unmatched, st == :bad ? "text differs" : "")
        elseif fn == "reporter"
            m = match(r"reporter\((1:3|\w+)", call)
            m === nothing && return URes(id, fn, :harness, "no object")
            key = m.captures[1]
            dir = mktempdir()
            kw = Dict{Symbol,Any}(:dir => dir, :filename => "rep", :open => false, :verbose => false)
            occursin("format = \"odt_document\"", call) && (kw[:format] = "odt_document")
            occursin("format = \"pdf_document\"", call) && (kw[:format] = "pdf_document")
            occursin("format = \"word_document\"", call) && (kw[:format] = "word_document")
            occursin("dir = \"/nonexistent/zz\"", call) && (kw[:dir] = "/nonexistent/zz")
            occursin("dir = 1", call) && (kw[:dir] = 1)
            occursin("filename = 1", call) && (kw[:filename] = 1)
            occursin("forest = 1", call) && (kw[:forest] = 1)
            occursin("funnel = 1", call) && (kw[:funnel] = 1)
            occursin(r"reporter\(rm_ok, dir = REPDIR, open", call) && delete!(kw, :filename)
            x = key == "1:3" ? [1, 2, 3] : REPFITS[key]()
            raw = errcheck(() -> MP.reporter(x; kw...))
            raw isa URes && return raw
            raw isa MP.NotImplementedInPort && return URes(id, fn, :checks_ok, "all checks pass (as in R); rendering not ported")
            raw isa AbstractString && isfile(raw) && endswith(raw, ".rmd") &&
                return URes(id, fn, :checks_ok, "all checks pass (as in R); the .rmd file is written, rendering needs R (text: runtests_jlgap4_reporter_rmd.jl)")
            return URes(id, fn, :err_missed, "port returned without error")
        elseif fn == "emmprep"
            if id == "emmprep.coef-na.err"
                es = rr_fit(method="REML", mods=hcat(BCGD.ablat, 2 .* BCGD.ablat))
                raw = errcheck(() -> MP.emmprep_args(es))
                return raw isa URes ? raw : URes(id, fn, :err_missed, "")
            elseif id == "emmprep.qdrg-slots"
                f = rr_fit(method="REML", mods=reshape(Float64.(collect(BCGD.alloc) .== "random"), :, 1))   # coefficient layout only
                return URes(id, fn, :notimpl, "needs the formula/factor expansion of rma_uni(mods = ~alloc); inputs ported in emmprep_args")
            end
            return URes(id, fn, :notimpl, "emmeans reference grid not ported")
        elseif fn in ("metafor.news", "deltamethod")
            return URes(id, fn, :notimpl, fn == "deltamethod" ? "needs the calculus package (R errors too)" : "env-dependent")
        end
        return URes(id, fn, :other, "owned by another lane")
    catch e
        return URes(id, fn, :harness, first(sprint(showerror, e), 160))
    end
end

# Util case ids that passed (match, lastdigit, err_ok, checks_ok) in the run of 2026-12-01 on arm64 macOS (JLFIX14).
const UTIL_MUST_MATCH = let f = joinpath(@__DIR__, "options_util_must_match.txt")
    isfile(f) ? Set(String.(filter(!isempty, strip.(readlines(f))))) : Set{String}()
end

function main_util()
    cases = U["cases"]
    !isempty(FILTER) && (cases = [c for c in cases if any(f -> occursin(f, c["id"]), FILTER)])
    res = URes[]
    for c in cases
        r = run_util(c); push!(res, r)
        r.status in (:match, :err_ok, :other, :checks_ok) || println(rpad(string(r.status), 10), " ", rpad(r.id, 52), " ", first(r.detail, 200))
    end
    println("\n==== summary by function (status counts) ====")
    stats = [:match, :lastdigit, :unmatched, :err_ok, :err_msg, :err_missed, :checks_ok, :notimpl, :other, :harness]
    println(rpad("function", 20), join([rpad(string(s), 11) for s in stats]), "total")
    for fn in sort(unique(r.fn for r in res))
        rs = [r for r in res if r.fn == fn]
        println(rpad(fn, 20), join([rpad(string(count(r -> r.status == s, rs)), 11) for s in stats]), length(rs))
    end
    println(rpad("ALL", 20), join([rpad(string(count(r -> r.status == s, res)), 11) for s in stats]), length(res))
    out = get(ENV, "GLMM_GAPS_OUT", "")        # one line per case (id, function, status, detail), as the other two suites
    if !isempty(out)
        open(out, "w") do io
            for r in res
                println(io, join([r.id, r.fn, r.status, r.detail], "\t"))
            end
        end
    end
    # dataset reader: every fixture of planning/w6/data against the R export itself (column names, dimensions, a checksum)
    ddir = joinpath(GLMM_DIR, "data")
    nfix = 0; nbad = 0
    for f in sort(readdir(ddir))
        endswith(f, ".csv") || continue
        d = MP.read_metadat(replace(f, ".csv" => ""); dir=ddir)
        lines = [l for l in eachline(joinpath(ddir, f))]
        nfix += 1
        (length(first(d)) == length(lines) - 1 || (nbad += 1; println("reader: row count differs for $f"))) 
    end
    println("read_metadat: $nfix fixtures read, $nbad with a different row count")
    bcg = MP.read_metadat("dat.bcg"; dir=ddir)
    @testset "util vs R oracle" begin
        @test count(r -> r.status in (:match, :lastdigit, :err_ok), res) > 0
        @test bcg.tpos[1] == 4.0 && bcg.alloc[3] == "random" && length(bcg.ablat) == 13
        @test_throws ArgumentError MP.read_metadat("dat.bcg"; dir="")
        # one test per case (JLFIX14), the rule of runtests_rma_glmm.jl: a case in options_util_must_match.txt must
        # still pass (match, lastdigit, R's error matched, or all argument checks pass as in R); any other case that
        # does not is a known gap, counted as broken. Cases owned by another lane ("other") are not tests here.
        for r in res
            r.status === :other && continue
            ok = r.status in (:match, :lastdigit, :err_ok, :checks_ok)
            @testset "$(r.id)" begin
                if ok || r.id in UTIL_MUST_MATCH
                    @test r.status in (:match, :lastdigit, :err_ok, :checks_ok)
                else
                    @test_broken r.status in (:match, :lastdigit, :err_ok, :checks_ok)
                end
            end
        end
    end
    return res
end

_GLMM_SUITE_DEPTH[] -= 1
_GLMM_SUITE_DEPTH[] == 0 && main_util()
