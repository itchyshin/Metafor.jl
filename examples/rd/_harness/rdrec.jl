# Recorder for the Rd-example translations (Julia side); mirrors examples/rd/_harness/rdrec.py of the Python worktree.
# rec(key, obj; overrides...) stores the numeric components that the R run recorded under `key` (_r_outputs/<topic>.tsv
# in the Python worktree), pulled from `obj` by R name ('.' -> '_').  Only components R recorded are stored, so no
# dataset rows can leak.  rd_data(name) reads a metadat CSV export from ENV["METADAT_CSV_DIR"].
module RdRec
using Metafor
const RD = dirname(@__DIR__)
const R_OUT = get(ENV, "RD_R_OUTPUTS", joinpath(RD, "_r_outputs"))
const JL_OUT = joinpath(RD, "_out", "jl")
const STATE = Dict{String,Any}()

# names without the "dat." prefix are R 'datasets' tables (e.g. mtcars) exported as <name>.csv in the same folder
rd_data(name) = startswith(name, "dat.") ? Metafor.read_metadat(name; dir=get(ENV, "METADAT_CSV_DIR", "")) :
    Metafor.read_metadat(name; file=joinpath(get(ENV, "METADAT_CSV_DIR", ""), name * ".csv"))

function spec(topic)
    get!(STATE, topic) do
        sp = Dict{String,Vector{String}}(); order = String[]
        p = joinpath(R_OUT, topic * ".tsv")
        if isfile(p)
            for ln in eachline(p)
                parts = split(ln, '\t')
                if length(parts) >= 3 && parts[2] != "ERROR" && parts[3] != "SKIPPED_RAW"
                    k = String(parts[1]); haskey(sp, k) || push!(order, k)
                    push!(get!(sp, k, String[]), String(parts[2]))
                end
            end
        end
        mkpath(JL_OUT)
        (sp, order, open(joinpath(JL_OUT, topic * ".tsv"), "w"))
    end
end

function getc(obj, comp)
    comp == "value" && return obj
    alt = replace(comp, "." => "_")
    if obj isa AbstractDict
        for c in (comp, alt, Symbol(comp), Symbol(alt))
            haskey(obj, c) && return obj[c]
        end
        error("no key $comp")
    end
    for c in (Symbol(alt), Symbol(comp))
        try
            return getproperty(obj, c)
        catch
        end
    end
    return obj[comp]
end

tofloat(x) = x === missing || x === nothing ? NaN : Float64(x)
function num(v)
    v isa Metafor.DataFrames.DataFrame && (v = (; (Symbol(n) => v[!, n] for n in names(v))...))   # a data frame is recorded column by column
    if v isa NamedTuple || v isa Tuple || v isa AbstractDict
        parts = [num(x)[2] for x in values(v)]
        f = isempty(parts) ? Float64[] : reduce(vcat, parts)
        return (length(f),), f
    end
    if v isa AbstractArray
        return size(v), Float64[tofloat(x) for x in vec(v)]
    elseif v isa Number || v === missing || v === nothing
        return (1,), [tofloat(v)]
    end
    for f in (:values, :x, :data)
        hasproperty(v, f) && return num(getproperty(v, f))
    end
    a = collect(v)
    return size(a), Float64[tofloat(x) for x in vec(a)]
end
fmt(x) = isnan(x) ? "NA" : repr(x)

function rec(topic::AbstractString, key::AbstractString, obj=nothing; kw...)
    sp, order, fh = spec(topic)
    keys = [k for k in order if k == key || startswith(k, key * "\$")]
    if isempty(keys)
        println(fh, key, "\tNOKEY\t\t"); flush(fh); return nothing
    end
    for k in keys
        base = obj
        if k != key
            try
                base = getc(obj, k[length(key)+2:end])
            catch e
                for c in sp[k]; println(fh, k, "\t", c, "\tMISSING\t", typeof(e)); end
                continue
            end
        end
        for c in sp[k]
            try
                s = Symbol(replace(c, "." => "_"))
                v = (k == key && haskey(kw, s)) ? kw[s] : getc(base, c)
                shp, f = num(v)
                println(fh, k, "\t", c, "\t", join(shp, "x"), "\t", join(fmt.(f), " "))
            catch e
                msg = replace(first(sprint(showerror, e), 80), r"[\t\n]" => " ")
                println(fh, k, "\t", c, "\tMISSING\t", msg)
            end
        end
    end
    flush(fh); nothing
end
function err(topic, key, e)
    sp, order, fh = spec(topic)
    msg = replace(first(sprint(showerror, e), 200), r"[\t\n]" => " ")
    println(fh, key, "\tERROR\t\t", typeof(e), ": ", msg); flush(fh); nothing
end
closeall() = (for (t, (sp, o, fh)) in STATE; close(fh); end; empty!(STATE))
end # module

using .RdRec: rd_data
# Load source files of this package that Metafor.jl does not include yet (their headers say: Base.include(Metafor, file)).
# Each file is loaded once per Julia session; scripts that need this are flagged in RD-EXAMPLES.md.
isdefined(Main, :_RD_LOADED) || Core.eval(Main, :(const _RD_LOADED = Set{String}()))
function rd_load(files::AbstractString...)
    for f in files
        f in Main._RD_LOADED && continue
        Base.include(Metafor, joinpath(pkgdir(Metafor), "src", "port", f)); push!(Main._RD_LOADED, f)
    end
end
# topic = the calling script's file name
macro rec(key, args...)
    topic = splitext(basename(String(__source__.file)))[1]
    a = [x isa Expr && x.head === :(=) ? Expr(:kw, x.args...) : x for x in args]   # name=value -> keyword
    esc(:(RdRec.rec($topic, $key, $(a...))))
end
# run a block; if it throws, record "key ERROR <message>" and continue (marks a failure)
macro step(key, ex)
    topic = splitext(basename(String(__source__.file)))[1]
    esc(:(try; $ex; catch _e; RdRec.err($topic, $key, _e); end))
end
