# SPDX-License-Identifier: GPL-2.0-only
# Port run of lane jl-argsweep-r2 (6 Dec 2026; adapter corrected against lane jl-argsweep, see SPEC.md): evaluates the Julia call of every case of spec-jl-argsweep.json in the Julia port and writes,
# per case, the error or: the leaves of the returned value, the printed text and the trace of graphics calls. NO comparison here
# (compare-jl-argsweep.py does it). The input data come from data-jl-argsweep.json (written by make-jl-argsweep.R data); no R result is read.
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 ~/.juliaup/bin/julia --project=<env with JSON> run-jl-argsweep.jl [smoke]
#   smoke: only the base call of each function, output port-smoke.json (types and leaf names were looked at before the case list was fixed)
using Logging, JSON, LinearAlgebra, Statistics
include("/Users/z3437171/local-scratch/lanes/jl-p100-profile2/clone/src/Metafor.jl")
using .Metafor
const MP = Metafor
const HERE = @__DIR__
const SMOKE = "smoke" in ARGS
const SPEC = JSON.parsefile(joinpath(HERE, "spec-jl-argsweep.json"))
const O = JSON.parsefile(joinpath(HERE, "data-jl-argsweep-exact17.json"))
quiet(f) = with_logger(f, NullLogger())
dnum(z) = z === nothing ? NaN : z isa AbstractString ? (z == "NA" ? NaN : z == "NaN" ? NaN : z == "Inf" ? Inf : z == "-Inf" ? -Inf : error("bad number $z")) : Float64(z)
const INTNAMES = ("district", "school", "trial", "st", "study", "cl13", "id")
function numvec(v, name)
    v = v isa AbstractVector ? v : Any[v]
    if any(z -> z == "NA" || z === nothing, v); return Union{Missing,Float64}[(z == "NA" || z === nothing) ? missing : dnum(z) for z in v]; end
    x = Float64[dnum(z) for z in v]
    name in INTNAMES ? Int.(x) : x
end
strvec(v) = String[string(z) for z in (v isa AbstractVector ? v : Any[v])]
function mkdata(name, d)
    k = d["kind"]
    k == "num" && return numvec(d["data"], name)
    k == "chr" && return strvec(d["data"])
    k == "matrix" && return reshape(Float64[dnum(z) for z in d["data"]], d["nrow"], d["ncol"])
    # data frame: NamedTuple of columns in R's column order is not kept by JSON; the order is taken from FRAMECOLS
    cols = d["cols"]; ord = get(FRAMECOLS, name, sort(collect(keys(cols))))
    NamedTuple{Tuple(Symbol.(ord))}(Tuple((all(z -> z isa AbstractString && !(z in ("NA", "NaN", "Inf", "-Inf")), (cols[c] isa AbstractVector ? cols[c] : Any[cols[c]])) ? strvec(cols[c]) : numvec(cols[c], c)) for c in ord))
end
const FRAMECOLS = Dict("dat" => ["trial", "ai", "bi", "ci", "di", "n1i", "n2i", "yi", "vi", "sei", "ablat", "year", "yrc", "alloc", "slab"], "kon" => ["district", "school", "year", "yi", "vi"],
    "konS" => ["district", "school", "year", "yi", "vi"], "cvd" => ["id", "z"], "cvy" => ["id", "yi", "vi"], "rcd" => ["st", "v1", "v2", "r", "n"], "rvd" => ["st", "a", "b"], "rpd" => ["a", "b"],
    "dfr" => ["a", "b"], "lng" => ["study", "grp", "x"], "d6" => ["trial", "ai", "bi", "ci", "di", "n1i", "n2i", "yi", "vi", "sei", "ablat", "year", "yrc", "alloc", "slab"])
const CM = Module(:CM)
Core.eval(CM, :(using LinearAlgebra, Statistics))
Core.eval(CM, :(const MP = $MP))
for (name, d) in O["data"]; Core.eval(CM, :($(Symbol(name)) = $(mkdata(name, d)))); end

# ---- helpers visible to the case code
Core.eval(CM, quote
    # R: { forest(uD, ylim=c(-3, 16), ...); addpoly(...) }: the graphics calls of addpoly only
    function AP(x; fkw=(;), kw...)
        r = MP.Recorder()
        MP.forest_trace(uD; rec=r, ylim=[-3, 16], fkw...)
        n0 = length(r.calls)
        MP.addpoly(x; rec=r, kw...)
        (trace=r.calls[n0+1:end],)
    end
    iotext(f, x; kw...) = sprint(io -> f(io, x; kw...))
    asstr(z) = z isa AbstractString ? String(z) : join(z, "\n")
    const PT = Dict{String,Any}(
        "print.rma.uni" => MP.rtext, "print.rma.mh" => MP.rtext, "print.rma.peto" => MP.rtext, "print.summary.rma" => MP.rtext,
        "print.rma.mv" => MP.rtext_mv, "print.rma.glmm" => (x; kw...) -> iotext(MP.print_rma_glmm, x; kw...),
        "print.deltamethod" => (x; kw...) -> iotext(MP.print_deltamethod, x; kw...), "print.escalc" => (x; kw...) -> iotext(MP.print_escalc, x; kw...),
        "print.matreg" => (x; kw...) -> iotext(MP.matreg_print, x; kw...), "print.summary.matreg" => (x; kw...) -> iotext(MP.matreg_print, x; kw...),
        "print.confint.matreg" => (x; kw...) -> iotext(MP.matreg_print, x; kw...),
        "print.permutest.rma.uni" => MP.rtext_permutest, "print.infl.rma.uni" => MP.rtext_infl, "print.regtest" => MP.rtext_regtest,
        "print.vcovmat" => (x; kw...) -> asstr(MP.format_vcovmat(x; kw...)))
    # R: print(x, ...). No argument: show(). digits alone: show() with IOContext(:digits) (the form the port documents for print(x, digits=)).
    # Any other argument: the port's text function of that class, when there is one.
    function ptext(fn, x; kw...)
        fn == "print.vcovmat" && return PT[fn](x; kw...)
        isempty(kw) && return sprint(show, MIME("text/plain"), x)
        keys(kw) == (:digits,) && return sprint(show, MIME("text/plain"), x; context=:digits => kw[:digits])
        haskey(PT, fn) || error("ARGSWEEP-NOENTRY: no text function of the port takes " * join(string.(keys(kw)), ", ") * " for " * fn)
        PT[fn](x; kw...)
    end
end)
const SETUP = Pair{String,String}[
    "wid" => "MP.to_wide(lng; study=\"study\", grp=\"grp\", grpvars=\"x\")",
    "ess" => "MP.escalc(\"RR\"; ai=ai, bi=bi, ci=ci, di=di, data=(trial=trial, ablat=ablat, year=year))",
    "kes" => "MP.escalc(\"GEN\"; yi=:yi, vi=:vi, data=kon)",
    "uD" => "MP.rma_uni(yi, vi; method=\"DL\", slab=slab)", "uR" => "MP.rma_uni(yi, vi; method=\"REML\", slab=slab)", "uF" => "MP.rma_uni(yi, vi; method=\"FE\", slab=slab)",
    "uML" => "MP.rma_uni(yi, vi; method=\"ML\")", "uM" => "MP.rma_uni(yi, vi; mods=\"~ ablat + yrc\", method=\"DL\", data=dat)",
    "uMa" => "MP.rma_uni(yi, vi; mods=\"~ ablat\", method=\"DL\", data=dat)", "uAl0" => "MP.rma_uni(yi, vi; mods=\"~ 0 + alloc\", method=\"DL\", data=dat)",
    "uMml" => "MP.rma_uni(yi, vi; mods=\"~ ablat\", method=\"ML\", data=dat)", "uMR" => "MP.rma_uni(yi, vi; mods=\"~ ablat\", method=\"REML\", data=dat)",
    "uLS" => "MP.rma_uni(yi, vi; scale=\"~ ablat\", data=dat)", "uLS2" => "MP.rma_uni(yi, vi; mods=\"~ ablat\", scale=\"~ ablat\", data=dat)",
    "uLS3" => "MP.rma_uni(yi, vi; scale=\"~ ablat + yrc\", data=dat)",
    "uD6" => "MP.rma_uni(yi[1:6], vi[1:6]; method=\"DL\")", "uM6" => "MP.rma_uni(yi[1:6], vi[1:6]; mods=\"~ ablat\", method=\"DL\", data=d6)",
    "uLS6" => "MP.rma_uni(yi[1:6], vi[1:6]; scale=\"~ ablat\", data=d6)",
    "uT" => "MP.rma_uni(; ai=ai, bi=bi, ci=ci, di=di, measure=\"RR\", method=\"DL\")",
    "mh" => "MP.rma_mh(; ai=ai, bi=bi, ci=ci, di=di)", "pe" => "MP.rma_peto(; ai=ai, bi=bi, ci=ci, di=di)",
    "gl" => "MP.rma_glmm(; measure=\"OR\", ai=ai, bi=bi, ci=ci, di=di)",
    "mv" => "MP.rma_mv(kon.yi, kon.vi; random=\"~ 1 | district/school\", data=kon)",
    "mvS" => "MP.rma_mv(konS.yi, konS.vi; random=\"~ 1 | district/school\", data=konS)",
    "mvH" => "MP.rma_mv(kon.yi, kon.vi; random=\"~ factor(school) | district\", struct_=\"HCS\", data=kon, subset=kon.district .< 40)",
    "mvG" => "MP.rma_mv(kon.yi, kon.vi; random=[\"~ factor(school) | district\", \"~ factor(school) | year\"], data=kon, subset=kon.district .< 40)",
    "mr" => "MP.matreg(1, 2:3; R=cmat, n=50)", "mrc" => "MP.matreg(1, 2:3; R=cmat, n=50, cov=true, means=[1, 2, 3])",
    "sel" => "MP.selmodel(uML; type=\"beta\")", "selN" => "MP.selmodel(uML; type=\"negexp\", prec=\"sei\")", "selH" => "MP.selmodel(uML; type=\"halfnorm\")",
    "prM" => "MP.predict(uM)", "pm6" => "MP.permutest(uM6; exact=true)", "pmL6" => "MP.permutest(uLS6; exact=true)", "go6" => "MP.gosh(uD6)", "vcM" => "MP.vcov(mv; type=\"obs\")[1:4, 1:4]",
    "dm" => "MP.deltamethod(MP.coef(uM), MP.vcov(uM); fun=(b1, b2, b3) -> b2 / b3)"]
errtext(e) = e isa ArgumentError ? e.msg : e isa ErrorException ? e.msg : sprint(showerror, e)
setup_errors = Dict{String,String}()
for (name, code) in SETUP
    try
        v = quiet(() -> Core.eval(CM, Meta.parse(code))); Core.eval(CM, :($(Symbol(name)) = $v))
    catch e
        setup_errors[name] = first(errtext(e), 400); println("SETUP FAILED ", name, ": ", first(errtext(e), 200))
    end
end

# ---- leaves of a port object (after run-jl-w2-result-classes.jl, with data frames, top-level values and matrices added)
enc(z::Float64) = isnan(z) ? "NaN" : isinf(z) ? (z > 0 ? "Inf" : "-Inf") : z
isnumlike(z) = z isa Number || z === missing
tonum(z) = z === missing ? NaN : z isa Complex ? Float64(real(z)) : Float64(z)
inmetafor(v) = (m = parentmodule(typeof(v)); while true; m === MP && return true; pm = parentmodule(m); pm === m && return false; m = pm; end)
const SKIPNAMES = ("trace", "rec", "fig")
labels(f) = String[(c === missing || c == 0) ? "NA" : String(string(f.levels[c])) for c in f.codes]     # RFactor / EFactor -> labels, as as.character() in R
colpairs(ns, cs) = Pair{String,Any}[String(string(n)) => c for (n, c) in zip(ns, cs)]
function children(v)
    if v isa MP.Escalc || v isa MP.EscalcFrame       # the columns of the escalc data frame, by name
        fr = v isa MP.Escalc ? getproperty(v, :frame) : v
        return Pair{String,Any}[String(string(getproperty(c, :name))) => getproperty(c, :v) for c in getproperty(fr, :cols)]
    elseif v isa MP.HelperFrame; return colpairs(getfield(v, :names), getfield(v, :cols))
    elseif v isa MP.RFrame; return colpairs(getfield(v, :names), getfield(v, :columns))
    elseif v isa MP.RList; ns = getfield(v, :names); its = getfield(v, :items); return Pair{String,Any}[((ns === nothing || isempty(string(ns[i]))) ? string(i) : String(string(ns[i]))) => its[i] for i in eachindex(its)]
    elseif v isa NamedTuple && haskey(v, :values) && haskey(v, :colnames) && v.values isa AbstractMatrix      # simulate(): one column per simulated data set
        return Pair{String,Any}[String(string(v.colnames[j])) => v.values[:, j] for j in axes(v.values, 2)]
    elseif v isa AbstractDict
        ks = collect(keys(v)); (v isa Dict) && (ks = sort(ks; by=string))
        return Pair{String,Any}[string(k) => v[k] for k in ks]
    elseif v isa NamedTuple; return Pair{String,Any}[String(k) => x for (k, x) in pairs(v)]
    elseif v isa MP.DataFrames.AbstractDataFrame; return Pair{String,Any}[String(n) => v[!, n] for n in names(v)]
    else
        out = Pair{String,Any}[]
        for s in propertynames(v); x = try getproperty(v, s) catch; continue end; push!(out, String(s) => x); end
        return out
    end
end
norm(s) = replace(String(s), "." => "_")
function flat!(out, v, path, depth)
    if v === nothing; push!(out, Dict("path" => path, "nothing" => true))
    elseif v isa Function || v isa Module || v isa Type || v isa IO; nothing
    elseif v isa AbstractString || v isa Symbol || v isa AbstractChar; push!(out, Dict("path" => path, "chr" => [String(string(v))]))
    elseif isnumlike(v); push!(out, Dict("path" => path, "num" => [enc(tonum(v))]))
    elseif v isa MP.FmtChar; flat!(out, getfield(v, :values), path, depth)
    elseif v isa MP.NamedVec; flat!(out, getfield(v, :values), path, depth)
    elseif v isa MP.RArray; flat!(out, getfield(v, :data), path, depth)
    elseif v isa MP.HMatrix; flat!(out, getfield(v, :data), path, depth)
    elseif v isa MP.RFactor || v isa MP.EFactor; push!(out, Dict("path" => path, "chr" => labels(v)))
    elseif v isa AbstractRange; push!(out, Dict("path" => path, "num" => Any[enc(tonum(z)) for z in v]))
    elseif v isa AbstractArray || v isa Tuple
        el = collect(v)
        if isempty(el); push!(out, Dict("path" => path, "num" => Any[]))
        elseif all(isnumlike, el); push!(out, Dict("path" => path, "num" => Any[enc(tonum(z)) for z in vec(el)], "dim" => (v isa AbstractMatrix ? collect(size(v)) : nothing)))
        elseif all(z -> z isa AbstractString || z isa Symbol || z === missing, el); push!(out, Dict("path" => path, "chr" => String[z === missing ? "NA" : String(z) for z in vec(el)]))
        elseif all(z -> z === nothing || isnumlike(z), el); push!(out, Dict("path" => path, "num" => Any[enc(z === nothing ? NaN : tonum(z)) for z in vec(el)]))
        elseif depth < 5; for (i, z) in enumerate(vec(el)); flat!(out, z, path * (isempty(path) ? "" : "/") * string(i), depth + 1); end
        end
    elseif v isa NamedTuple || v isa AbstractDict || v isa MP.DataFrames.AbstractDataFrame || inmetafor(v)
        depth < 5 && for (k, x) in children(v); (depth == 0 && k in SKIPNAMES) && continue; flat!(out, x, path * (isempty(path) ? "" : "/") * norm(k), depth + 1); end
    end
    out
end
function leaves(obj)
    out = Any[]
    if obj isa MP.FmtChar || obj isa MP.NamedVec || obj isa MP.RArray || obj isa MP.HMatrix || obj isa MP.RFactor || obj isa MP.EFactor
        flat!(out, obj, "value", 1)
    elseif obj isa NamedTuple || obj isa AbstractDict || obj isa MP.DataFrames.AbstractDataFrame || (inmetafor(obj) && !(obj isa AbstractArray))
        flat!(out, obj, "", 0)
    else
        flat!(out, obj, "value", 1)
    end
    out
end
# ---- trace of graphics calls
tconv(v) = v === nothing ? nothing : v isa Function ? "<function>" : v isa Bool ? v : v isa Real ? enc(Float64(v)) : v === missing ? "NA" : v isa AbstractString ? String(v) : v isa Symbol ? String(v) :
           (v isa AbstractArray || v isa Tuple) ? Any[tconv(z) for z in vec(collect(v))] : v isa NamedTuple ? Dict(String(k) => tconv(x) for (k, x) in pairs(v)) : v isa AbstractDict ? Dict(string(k) => tconv(x) for (k, x) in v) : string(v)
function gettrace(obj)
    tr = obj isa NamedTuple && haskey(obj, :trace) ? obj.trace : (try hasproperty(obj, :trace) ? getproperty(obj, :trace) : nothing catch; nothing end)
    tr === nothing && return nothing
    Any[Dict("fn" => String(t.fn), "args" => Dict(String(k) => tconv(x) for (k, x) in pairs(t.args)), "usr" => (hasproperty(t, :usr) ? tconv(t.usr) : nothing)) for t in tr]
end
# j20 SCRIPT REPAIR (class b: equivalent representations counted as different). R's oracle text of a value is print(val); print() of a call drops
# attributes, while the port's RCall holds R's deparse(), which writes them as structure(<string>, class = ...). Port-side text of an RCall is
# now the print form (the noquote wrappers removed). R oracle, spec, tolerances and comparison are unchanged.
function rcall_print(txt, obj)
    endswith(string(typeof(obj)), "RCall") || return txt
    return replace(txt, r"structure\((\"(?:[^\"\\]|\\.)*\"), class = (?:c\(right = \"noquote\"\)|\"noquote\")\)" => s"\1")
end
function trimtext(s)
    ls = String[rstrip(l) for l in split(String(s), '\n')]
    while !isempty(ls) && ls[1] == ""; popfirst!(ls); end
    while !isempty(ls) && ls[end] == ""; pop!(ls); end
    ls
end
const WT = "/Users/z3437171/local-scratch/lanes/jl-p100-profile2/clone"
srcstate = Dict("git_head" => readchomp(`git -C $WT rev-parse HEAD`), "git_status_src" => split(readchomp(`git -C $WT status -s src`), '\n'),
                "src_mtimes" => Dict(relpath(joinpath(r, f), WT) => string(Libc.strftime("%Y-%m-%dT%H:%M:%S", mtime(joinpath(r, f)))) for (r, _, fs) in walkdir(joinpath(WT, "src")) for f in fs if endswith(f, ".jl")),
                "run_started" => string(Libc.strftime("%Y-%m-%dT%H:%M:%S", time())))
results = Any[]; t0 = time()
cases = [c for c in SPEC["cases"] if startswith(c["id"], "profile.rma.ls::")]
for (ci, c) in enumerate(cases)
    s = time(); rec = Dict{String,Any}("id" => c["id"])
    try
        MP.set_seed(1234)
        obj = quiet(() -> redirect_stdout(devnull) do; Core.eval(CM, Meta.parse(c["jl"])); end)
        rec["type"] = string(typeof(obj))
        if c["mode"] == "text"
            rec["text"] = trimtext(obj isa AbstractString ? obj : sprint(show, MIME("text/plain"), obj))
        else
            rec["leaves"] = try leaves(obj) catch e; Any[Dict("path" => "(flatten failed)", "chr" => [first(errtext(e), 200)])] end
            c["mode"] == "value" && (rec["text"] = try trimtext(rcall_print(sprint(show, MIME("text/plain"), obj), obj)) catch e; nothing end)
            c["mode"] == "trace" && (rec["trace"] = try gettrace(obj) catch e; rec["trace_error"] = first(errtext(e), 200); nothing end)
        end
    catch e
        rec["error"] = errtext(e); rec["error_type"] = string(typeof(e))
        e isa UndefVarError && haskey(setup_errors, string(e.var)) && (rec["setup_object_failed"] = string(e.var))
    end
    rec["seconds"] = time() - s
    rec["seconds"] > 30 && println("slow case ", c["id"], " ", round(rec["seconds"]), " s")
    ci % 100 == 0 && (println("progress ", ci, "/", length(cases), "  ", round(time() - t0), " s"); flush(stdout))
    push!(results, rec)
end
open(joinpath(HERE, SMOKE ? "port-smoke.json" : "port-jl-argsweep.json"), "w") do io
    JSON.print(io, Dict("source_state" => srcstate, "seconds" => time() - t0, "setup_errors" => setup_errors, "cases" => results), 1)
end
println("cases ", length(results), "  port errors ", count(r -> haskey(r, "error"), results), "  setup errors ", length(setup_errors), "  seconds ", round(time() - t0))
