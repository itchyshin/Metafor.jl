# Cross-language sweep, Julia side: run every case in the Python worktree's tests/crosslang/inputs/*.json
# through `Metafor` and write tests/crosslang/outputs/jl.json (in this worktree).
#
# Output layout matches run_py.py: Dict(case_id => Dict(call_key => dump | Dict("__error__" => msg))).
# The dump is a generic, JSON-safe rendering of the returned object (properties, recursively).
#
# JSON is a test-only dependency of Metafor, so it is taken from the test/port environment by stacking it
# onto the load path (nothing is installed or changed):
#   cd Metafor.jl-m2
#   OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 JULIA_LOAD_PATH="@:@stdlib:$PWD/test/port" \
#     julia --project=. tests/crosslang/run_jl.jl [inputs_dir]

using JSON
using Metafor
using LinearAlgebra

const HERE = @__DIR__
const INPUTS = length(ARGS) >= 1 ? ARGS[1] : "/Users/z3437171/metafor-work/metafor-py-m2/tests/crosslang/inputs"
const SKIP = Set(["data", "call", "control", "con", "user_control", "outdat_f", "outdat", "frame", "digits",
                  "formula_yi", "formula_mods", "formula_scale", "mf_yi", "mf_mods", "verbose"])

dump(x; depth=0) = depth > 9 ? nothing : _dump(x, depth)
_dump(::Nothing, d) = nothing
_dump(::Missing, d) = nothing
_dump(x::Bool, d) = x
_dump(x::Real, d) = (f = Float64(x); isnan(f) ? nothing : isinf(f) ? (f > 0 ? "Inf" : "-Inf") : f)
_dump(x::AbstractString, d) = String(x)
_dump(x::Symbol, d) = String(x)
_dump(x::Function, d) = nothing
_dump(x::AbstractVector, d) = Any[dump(v; depth=d + 1) for v in x]
_dump(x::AbstractMatrix, d) = Any[Any[dump(x[i, j]; depth=d + 2) for j in 1:size(x, 2)] for i in 1:size(x, 1)]
_dump(x::AbstractArray, d) = dump(collect(x)[:]; depth=d + 1)  # higher-dimensional: flattened column-major
_dump(x::Tuple, d) = Any[dump(v; depth=d + 1) for v in x]
_dump(x::NamedTuple, d) = Dict{String,Any}(string(k) => dump(v; depth=d + 1) for (k, v) in pairs(x) if !(string(k) in SKIP))
_dump(x::AbstractDict, d) = Dict{String,Any}(string(k) => dump(v; depth=d + 1) for (k, v) in x if !(string(k) in SKIP))
_dump(x::Metafor.Matreg, d) = dump(x.d; depth=d)   # Matreg keeps its fields in a Dict
_dump(x::Metafor.NamedVec, d) = dump(x.values; depth=d)
_dump(x::Metafor.RFrame, d) = Dict{String,Any}(n => dump(c; depth=d + 1) for (n, c) in zip(x.names, x.columns))
_dump(x::Metafor.EscalcFrame, d) = Dict{String,Any}(n => dump(c; depth=d + 1) for (n, c) in zip(x._names, x._cols))
_dump(x::Metafor.HelperFrame, d) = Dict{String,Any}(n => dump(c; depth=d + 1) for (n, c) in zip(x.names, x.cols))
_dump(x::Metafor.RList, d) = x.names === nothing ? Any[dump(v; depth=d + 1) for v in x.items] :
    Dict{String,Any}(string(coalesce(n, "")) => dump(v; depth=d + 1) for (n, v) in zip(x.names, x.items))
function _dump(x, d)
    T = typeof(x)
    (isprimitivetype(T) || x isa Module || x isa Type) && return string(x)
    if hasproperty(x, :values) && hasproperty(x, :names) && x.values isa AbstractVector
        return dump(x.values; depth=d)
    end
    out = Dict{String,Any}()
    for p in propertynames(x)
        s = string(p)
        (startswith(s, "_") || s in SKIP) && continue
        v = try
            getproperty(x, p)
        catch
            continue
        end
        out[s] = dump(v; depth=d + 1)
    end
    return out
end

F(v) = Float64[x === nothing ? NaN : Float64(x) for x in v]
I(v) = Int[Int(x) for x in v]
M(rows) = Float64[rows[i][j] for i in eachindex(rows), j in eachindex(rows[1])]
es_cols(e) = Dict{String,Any}("yi" => dump(collect(e.yi)), "vi" => dump(collect(e.vi)))

function run_family(c, call)
    f = c["family"]
    if f == "escalc_2x2"
        for m in c["measures"]
            call("escalc|$m", () -> es_cols(escalc(m; ai=I(c["ai"]), bi=I(c["bi"]), ci=I(c["ci"]), di=I(c["di"]))))
        end
    elseif f == "escalc_means"
        for m in c["measures"]
            call("escalc|$m", () -> es_cols(escalc(m; m1i=F(c["m1i"]), m2i=F(c["m2i"]), sd1i=F(c["sd1i"]),
                                                   sd2i=F(c["sd2i"]), n1i=I(c["n1i"]), n2i=I(c["n2i"]))))
        end
    elseif f == "escalc_cor"
        for m in c["measures"]
            call("escalc|$m", () -> es_cols(escalc(m; ri=F(c["ri"]), ni=I(c["ni"]))))
        end
    elseif f == "escalc_counts"
        for m in c["measures_prop"]
            call("escalc|$m", () -> es_cols(escalc(m; xi=I(c["xi"]), ni=I(c["ni"]))))
        end
        for m in c["measures_ir"]
            call("escalc|$m", () -> es_cols(escalc(m; xi=I(c["x1i"]), ti=F(c["t1i"]))))
        end
        for m in c["measures_irr"]
            call("escalc|$m", () -> es_cols(escalc(m; x1i=I(c["x1i"]), x2i=I(c["x2i"]), t1i=F(c["t1i"]), t2i=F(c["t2i"]))))
        end
    elseif f == "rma_uni"
        yi, vi = F(c["yi"]), F(c["vi"])
        mods = c["use_mods"] ? reshape(F(c["x1"]), :, 1) : nothing
        fits = Dict{String,Any}()
        for m in c["methods"]
            call("rma.uni|$m", () -> (fits[m] = rma_uni(yi, vi; mods=mods, method=m)))
        end
        call("rma.uni|REML-knha", () -> rma_uni(yi, vi; mods=mods, method="REML", test="knha"))
        if haskey(fits, "REML")
            x = fits["REML"]
            call("predict.rma|REML", () -> predict(x))
            call("confint.rma|REML", () -> confint(x))
            call("fitted.rma|REML", () -> fitted(x))
            call("residuals.rma|response", () -> residuals(x))
            call("residuals.rma|rstandard", () -> rstandard(x))
            call("residuals.rma|rstudent", () -> rstudent(x))
            call("influence.rma.uni|REML", () -> influence(x))
            call("coef.rma|REML", () -> coef(x))
            call("vcov.rma|REML", () -> vcov(x))
            call("regtest|REML", () -> regtest(x))
            if c["use_mods"]
                call("anova.rma|btt2", () -> anova(x; btt=[2]))
            else
                call("ranktest|REML", () -> ranktest(x))
            end
        end
        call("fsn|Rosenthal", () -> fsn(yi; vi=vi))
        call("fsn|Orwin", () -> fsn(yi; vi=vi, type="Orwin"))
        call("fsn|Rosenberg", () -> fsn(yi; vi=vi, type="Rosenberg"))
        call("tes|default", () -> tes(yi; vi=vi))
    elseif f == "rma_2x2"
        t = (ai=I(c["ai"]), bi=I(c["bi"]), ci=I(c["ci"]), di=I(c["di"]))
        for m in c["measures_mh"]
            call("rma.mh|$m", () -> rma_mh(; measure=m, t...))
        end
        call("rma.peto|OR", () -> rma_peto(; t...))
        call("rma.glmm|OR-UM.FS", () -> rma_glmm(; measure="OR", model="UM.FS", t...))
        call("rma.glmm|PLO", () -> rma_glmm(; measure="PLO", xi=t.ai, ni=t.ai .+ t.bi))
    elseif f == "rma_mv"
        D = (study=I(c["study"]), es=I(c["es"]), yi=F(c["yi"]), vi=F(c["vi"]), x1=F(c["x1"]))
        mods = c["use_mods"] ? "~ x1" : nothing
        fits = Dict{String,Any}()
        for m in ("REML", "ML")
            call("rma.mv|$m", () -> (fits[m] = rma_mv(D.yi, D.vi; mods=mods, random="~ 1 | study/es", data=D, method=m)))
        end
        haskey(fits, "REML") && call("predict.rma|mv-REML", () -> predict(fits["REML"]))
        V = Dict{String,Any}()
        call("vcalc|rho", () -> (V["V"] = vcalc(D.vi, D.study; obs=D.es, rho=c["rho"])))
        haskey(V, "V") && call("rma.mv|REML-vcalcV",
                               () -> rma_mv(D.yi, Matrix{Float64}(V["V"]); random="~ 1 | study", data=D, method="REML"))
    elseif f == "corr_matrix"
        R = M(c["R"])
        p = size(R, 1)
        call("rcalc|matrix", () -> rcalc(R; ni=c["n"]))
        call("matreg|y1", () -> matreg(1, collect(2:p); R=R, n=c["n"]))
    elseif f == "conv"
        call("conv.wald|ci", () -> conv_wald(; out=F(c["out"]), ci_lb=F(c["ci_lb"]), ci_ub=F(c["ci_ub"]), n=I(c["n"]), transf=log))
        call("conv.delta|exp", () -> conv_delta(; yi=F(c["dyi"]), vi=F(c["dvi"]), transf=exp))
        call("conv.fivenum|default", () -> conv_fivenum(; min=F(c["min"]), q1=F(c["q1"]), median=F(c["median"]),
                                                       q3=F(c["q3"]), max=F(c["max"]), n=I(c["n"])))
        call("conv.2x2|ori", () -> conv_2x2(; ori=F(c["ori"]), ni=I(c["ni"]), n1i=I(c["n1i"]), n2i=I(c["n2i"])))
        call("conv.2x2|ri", () -> conv_2x2(; ri=F(c["ri"]), ni=I(c["ni"]), n1i=I(c["n1i"]), n2i=I(c["n2i"])))
    elseif f == "transf"
        for t in c["calls"]
            fn = getfield(Metafor, Symbol("transf_" * t["fn"]))
            k, xi = t["kind"], F(t["xi"])
            rname = "transf." * replace(t["fn"], "_" => ".")
            g = if k == "plain"
                () -> fn(xi)
            elseif k == "tau2"
                () -> fn(xi; targs=(tau2=Float64(t["tau2"]),))
            elseif k == "ni"
                () -> fn(xi; ni=I(t["ni"]))
            elseif k == "targs_ni"
                () -> fn(xi; targs=(ni=I(t["ni"]),))
            elseif k == "ti"
                () -> fn(xi; ti=F(t["ti"]))
            elseif k == "targs_sd"
                () -> fn(xi; targs=Float64(t["sd"]))
            elseif k == "n12"
                haskey(t, "n1i") ? (() -> fn(xi; n1i=I(t["n1i"]), n2i=I(t["n2i"]))) : (() -> fn(xi))
            elseif k == "pi"
                () -> fn(xi; pi=Float64(t["pi"]))
            elseif k == "pc"
                () -> fn(xi; pc=Float64(t["pc"]))
            end
            call("$rname|$k", () -> collect(g()))
        end
    elseif f == "containers"
        call("bldiag|blocks", () -> Matrix{Float64}(bldiag([M(b) for b in c["blocks"]]...)))
        call("aggregate.escalc|CS", () -> es_cols(aggregate(escalc("GEN"; yi=F(c["yi"]), vi=F(c["vi"]));
                                                            cluster=I(c["cluster"]), rho=Float64(c["rho"]))))
        t = (ai=I(c["ai"]), bi=I(c["bi"]), ci=I(c["ci"]), di=I(c["di"]))
        call("to.long|OR", () -> to_long("OR"; t...))
        call("to.table|OR", () -> to_table("OR"; t...))
    else
        error("unknown family $f")
    end
end

function main()
    fams = length(ARGS) >= 2 ? ARGS[2:end] : String[]
    outpath = joinpath(HERE, "outputs", "jl.json")
    mkpath(dirname(outpath))
    res = Dict{String,Any}()
    for fp in sort(filter(endswith(".json"), readdir(INPUTS; join=true)))
        fam = splitext(basename(fp))[1]
        (!isempty(fams) && !(fam in fams)) && continue
        for c in JSON.parsefile(fp)
            r = Dict{String,Any}()
            call(key, thunk) = try
                r[key] = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                    dump(redirect_stdout(thunk, devnull))
                end
            catch e
                msg = sprint(showerror, e)
                r[key] = Dict("__error__" => string(nameof(typeof(e))) * ": " * first(msg, 300))
            end
            run_family(c, call)
            res[c["id"]] = r
        end
        println("done ", fam); flush(stdout)
    end
    open(outpath, "w") do io
        write(io, JSON.json(res))
    end
    println("wrote ", outpath)
end

main()
