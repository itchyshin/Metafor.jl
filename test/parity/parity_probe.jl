# SPDX-License-Identifier: GPL-2.0-only
# Probe the Julia port for the generic-by-class smoke matrix and the name/argument table.
# Usage: julia --project=<Metafor.jl-m2> test/parity/parity_probe.jl <r_smoke.tsv> <port_names.txt> <outdir>
# Writes <outdir>/probe_jl_smoke.tsv and <outdir>/probe_jl_names.tsv (tab-separated, header row).

include(joinpath(@__DIR__, "smoke_lib.jl"))

length(ARGS) == 3 || error("usage: parity_probe.jl <r_smoke.tsv> <port_names.txt> <outdir>")
smoke_in, names_in, outdir = ARGS
mkpath(outdir)

_cell(s) = replace(string(s), r"[\t\r\n]+" => " ")
function write_tsv(path, header, rows)
    open(path, "w") do io
        println(io, join(header, "\t"))
        for r in rows
            println(io, join((_cell(r[h]) for h in header), "\t"))
        end
    end
end

# ---- smoke matrix ----
lines = readlines(smoke_in)
hdr = split(lines[1], '\t')
gi = findfirst(==("generic"), hdr); ci = findfirst(==("class"), hdr)
shdr = ["generic", "class", "outcome", "error_type", "error", "print_ok", "print_note", "decision", "other_names"]
srows = Dict{String,String}[]
t0 = time()
for ln in lines[2:end]
    isempty(strip(ln)) && continue
    f = split(ln, '\t'; keepempty=true)
    row = try
        run_row(f[gi], f[ci])
    catch e
        Dict{String,String}("generic" => f[gi], "class" => f[ci], "outcome" => "error", "error_type" => string(typeof(e)),
                            "error" => "probe crash: " * first(sprint(showerror, e), 150), "print_ok" => "", "print_note" => "",
                            "decision" => "", "other_names" => "")
    end
    push!(srows, row)
    println(stderr, rpad(f[gi] * "|" * f[ci], 34), row["outcome"], " ", row["print_ok"], "  ", first(row["error"], 90))
end
write_tsv(joinpath(outdir, "probe_jl_smoke.tsv"), shdr, srows)
println(stderr, "smoke rows: ", length(srows), " in ", round(time() - t0; digits=1), " s")

# ---- names ----
function _fn_for(sym::Symbol)
    isdefined(Metafor, sym) || return nothing
    return getfield(Metafor, sym)
end
_mentions_metafor(sig) = occursin("Metafor", string(sig))
function _argnames_of(ms)
    args = String[]; varkw = false
    for m in ms
        Base.moduleroot(m.module) === Metafor || continue
        try
            for a in Base.method_argnames(m)[2:end]
                s = string(a)
                (isempty(s) || startswith(s, "#") || s == "_") && continue
                s in args || push!(args, s)
            end
        catch
        end
        try
            for k in Base.kwarg_decl(m)
                s = string(k)
                if endswith(s, "...")
                    varkw = true
                else
                    s in args || push!(args, s)
                end
            end
        catch
        end
    end
    return args, varkw
end

# all modules inside Metafor (itself and submodules, recursively)
function _submodules(m::Module, seen=Module[])
    m in seen && return seen
    push!(seen, m)
    for n in names(m; all=true)
        isdefined(m, n) || continue
        v = getfield(m, n)
        v isa Module && Base.moduleroot(v) === Metafor && _submodules(v, seen)
    end
    return seen
end
const _MODS = _submodules(Metafor)

function internal_args(sym::Symbol, exported_fn)
    out = String[]
    for M in _MODS
        isdefined(M, sym) || continue
        f = getfield(M, sym)
        (f isa Function || f isa Type) || continue
        f === exported_fn && continue
        # only functions defined in Metafor (not imported Base generics such as show/coef)
        parentmodule(f) === Base && continue
        M === Metafor && Base.isexported(Metafor, sym) && f === exported_fn && continue
        a, _ = _argnames_of(methods(f))
        for x in a
            x in out || push!(out, x)
        end
    end
    return out
end

function name_info(name::AbstractString)
    sym = Symbol(name)
    f = _fn_for(sym)
    exported = f !== nothing && Base.isexported(Metafor, sym)
    ia = join(internal_args(sym, f), ",")
    f === nothing && return ("no", "", "no", ia)
    ms = f isa Function || f isa Type ? methods(f) : []
    exists = f isa Type ? exported : (exported || any(m -> _mentions_metafor(m.sig), ms))
    args, varkw = _argnames_of([m for m in ms])
    return (exists ? "yes" : "no", join(args, ","), varkw ? "yes" : "no", ia)
end

nrows = Dict{String,String}[]
for nm in filter(!isempty, strip.(readlines(names_in)))
    ex, a, v, ia = try
        name_info(nm)
    catch e
        ("no", "", "no", "")
    end
    push!(nrows, Dict("name" => nm, "exists" => ex, "args" => a, "varkw" => v, "internal_args" => ia))
end
write_tsv(joinpath(outdir, "probe_jl_names.tsv"), ["name", "exists", "args", "varkw", "internal_args"], nrows)
println(stderr, "names: ", length(nrows), "; exist: ", count(r -> r["exists"] == "yes", nrows))
