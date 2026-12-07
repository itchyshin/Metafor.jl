# SPDX-License-Identifier: GPL-2.0-only
# Shared helpers for the oracle tests (oracle JSON made by planning/w2/make-w2-*.R with real R metafor 5.3-4).
# Mirrors the shared test helper of the Python package: spec language "@col" = data column, "~f" = formula,
# `na` / `set` modify the data first, the strings "NA", "Inf", "-Inf", "NaN" in the JSON are missing / infinite.
# Default tolerance rtol 1e-8, atol 1e-10; p-values are compared purely relatively.

module RmaCommon

using JSON

export RMA_DIR, load, build_args, pget, tolof, cmp_num, cmp_tree, tovec, RTOL, ATOL, PFIELDS, isnumcol, report

const RMA_DIR = get(ENV, "RMA_ORACLE_DIR", (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w2"))
const SPECIAL = Dict("Inf" => Inf, "-Inf" => -Inf, "NA" => NaN, "NaN" => NaN)
const RTOL = 1e-8
const ATOL = 1e-10
const PFIELDS = ("pval", "QEp", "QMp", "pval.alpha", "QSp", "Qp", "LRTp", "COp", "MHp", "BDp", "TAp")

function walk(x)
    if x isa AbstractDict
        return Dict{String,Any}(k => walk(v) for (k, v) in x)
    elseif x isa AbstractVector
        out = Any[walk(v) for v in x]
        if any(v -> v isa Real && !(v isa Bool), out)
            out = Any[(v isa AbstractString && haskey(SPECIAL, v)) ? SPECIAL[v] : v for v in out]
        end
        return out
    elseif x isa AbstractString && haskey(SPECIAL, x)
        return SPECIAL[x]
    end
    return x
end

load(name) = walk(JSON.parsefile(joinpath(RMA_DIR, "oracle-w2-$name.json")))

isnumcol(col) = !isempty(col) && all(z -> z === nothing || (z isa Real && !(z isa Bool)), col) && any(z -> z !== nothing, col)

# column of the oracle data as a Julia vector: numeric -> Vector{Float64} (NaN = NA), logical -> Vector{Bool},
# character -> Vector{Union{Missing,String}}
function column(d, name)
    col = d[name]
    nn = [z for z in col if z !== nothing]
    if !isempty(nn) && all(z -> z isa Bool, nn)
        return Bool[z === nothing ? false : z for z in col]
    elseif isempty(nn) || all(z -> z isa Real, nn)
        return Float64[z === nothing ? NaN : (z isa AbstractString ? SPECIAL[z] : float(z)) for z in col]
    else
        return Union{Missing,String}[(z === nothing || (z isa Real && isnan(z))) ? missing : string(z) for z in col]
    end
end

# data column as stored in the data NamedTuple handed to the port (NA = missing)
function datacol(d, name)
    v = column(d, name)
    v isa Vector{Float64} ? Union{Missing,Float64}[isnan(z) ? missing : z for z in v] : v
end

function resolve(v, d)
    if v isa AbstractString && startswith(v, "@")
        return column(d, v[2:end])
    elseif v isa AbstractDict
        return Dict{String,Any}(k => resolve(z, d) for (k, z) in v)
    end
    return v
end

function lit(v)
    if v isa AbstractVector
        if !isempty(v) && all(z -> z isa AbstractString && !haskey(SPECIAL, z), v)
            return String[z for z in v]
        elseif !isempty(v) && all(z -> z isa Bool, v)
            return Bool[v...]
        else
            return Float64[(z === nothing || (z isa AbstractString && haskey(SPECIAL, z) && isnan(SPECIAL[z]))) ? NaN :
                           (z isa AbstractString ? SPECIAL[z] : float(z)) for z in v]
        end
    end
    v === nothing && return NaN
    return v
end

"""
    build_args(sp, data) -> (datatuple, kwargs::Dict{Symbol,Any})

Oracle spec -> data (NamedTuple of columns) and keyword arguments for the port.
"""
function build_args(sp, data)
    d = Dict{String,Vector{Any}}(k => collect(Any, v) for (k, v) in data[sp["data"]])
    cols = [k for k in keys(data[sp["data"]])]
    for z in get(sp, "na", [])
        idx = z["idx"] isa AbstractVector ? z["idx"] : [z["idx"]]
        for i in idx
            d[z["col"]][i] = nothing
        end
    end
    for z in get(sp, "set", [])
        idx = z["idx"] isa AbstractVector ? z["idx"] : [z["idx"]]
        for i in idx
            d[z["col"]][i] = z["val"]
        end
    end
    kw = Dict{Symbol,Any}()
    for (k, v) in sp["args"]
        v = resolve(v, d)
        if v isa AbstractDict && k in ("mods", "scale")
            # an R list given as mods/scale: kept as a Dict (R stops on it; a NamedTuple would stand for a data frame)
        elseif v isa AbstractDict
            v = NamedTuple{Tuple(Symbol.(keys(v)))}(Tuple(values(v)))
        else
            v = lit(v)
        end
        kw[Symbol(replace(k, "." => "_"))] = v
    end
    dt = NamedTuple{Tuple(Symbol.(cols))}(Tuple(datacol(d, c) for c in cols))
    return dt, kw
end

function pget(obj, name::AbstractString)
    nm = Symbol(replace(name, "." => "_"))
    if obj isa AbstractDict
        haskey(obj, name) && return obj[name]
        haskey(obj, nm) && return obj[nm]
    end
    if obj isa NamedTuple && haskey(obj, nm)
        return obj[nm]
    end
    if !(obj isa AbstractDict) && !(obj isa NamedTuple)
        try
            return getproperty(obj, nm)
        catch
        end
    end
    error("no field $name")
end

# any number / vector / matrix / missing -> Vector{Float64} (column-major, NA = NaN)
function tovec(x)
    x === nothing && return Float64[]
    x isa Missing && return [NaN]
    x isa Number && return [float(x)]
    x isa AbstractString && throw(ArgumentError("string"))
    return vec(Float64[ismissing(z) ? NaN : (z isa AbstractString ? parse(Float64, z) : float(z)) for z in x])
end
evec(x) = x === nothing ? [NaN] : (x isa AbstractVector ? Float64[z === nothing ? NaN : (z isa AbstractString ? SPECIAL[z] : float(z)) for z in x] :
                                  [x isa AbstractString ? SPECIAL[x] : float(x)])

tolof(over, cid, name) = get(over, (cid, name), get(over, (cid, "*"), get(over, ("*", name), (RTOL, name in PFIELDS ? 0.0 : ATOL))))

function cmp_num(cid, name, got, exp, probs, over=Dict())
    exp === nothing && return
    g = try
        tovec(got)
    catch
        push!(probs, "$name: cannot convert got=$(repr(got)[1:min(end,60)])"); return
    end
    e = evec(exp)
    if length(g) != length(e)
        push!(probs, "$name: length $(length(g)) vs $(length(e))"); return
    end
    if any(isnan.(g) .!= isnan.(e))
        push!(probs, "$name: NaN pattern differs got=$(g[1:min(end,4)]) want=$(e[1:min(end,4)])"); return
    end
    if any(isinf.(g) .!= isinf.(e)) || any((isinf.(g) .& isinf.(e)) .& (sign.(g) .!= sign.(e)))
        push!(probs, "$name: Inf pattern differs"); return
    end
    ok = isfinite.(e)
    any(ok) || return
    rt, at = tolof(over, cid, name)
    gg = g[ok]; ee = e[ok]
    if !all(isapprox.(gg, ee; rtol=rt, atol=at))
        rel = maximum(abs.(gg .- ee) ./ max.(abs.(ee), 1e-300))
        push!(probs, "$name: maxrel $(round(rel; sigdigits=3)) got=$(gg[1:min(end,3)]) want=$(ee[1:min(end,3)])")
    end
end

function matof(exp)
    dim = Int.(exp["dim"])
    dat = exp["data"] isa AbstractVector ? exp["data"] : [exp["data"]]
    (isempty(dat) || (dat[1] isa AbstractString && !haskey(SPECIAL, dat[1]))) && return nothing
    return reshape(evec(dat), dim...)
end
aslist(x) = x isa AbstractString ? [x] : (x === nothing ? String[] : x)

function cmp_tree(cid, path, exp, got, probs, over=Dict(); skip=())
    exp === nothing && return
    if exp isa AbstractDict
        if haskey(exp, ".error")
            push!(probs, "$path: R returned try-error"); return
        end
        if get(exp, ".matrix", false) == true
            e = matof(exp)
            e === nothing && return
            rn = aslist(get(exp, "rownames", nothing)); cn = aslist(get(exp, "colnames", nothing))
            g = nothing
            try
                if got isa AbstractDict && !isempty(got) && all(v -> v isa AbstractDict, values(got))
                    g = Float64[got[c][strip(r, ':')] for r in rn, c in cn]
                elseif got isa AbstractDict && !isempty(rn) && all(r -> haskey(got, strip(r, ':')), rn)
                    g = reshape(Float64[got[strip(r, ':')] for r in rn], :, 1)
                elseif got isa NamedTuple && !isempty(rn) && all(r -> haskey(got, Symbol(strip(r, ':'))), rn)
                    g = reshape(Float64[got[Symbol(strip(r, ':'))] for r in rn], :, 1)
                elseif got isa AbstractMatrix
                    g = Float64[ismissing(z) ? NaN : float(z) for z in got]
                else
                    g = tovec(got)
                end
            catch
                push!(probs, "$path: cannot convert to matrix ($(typeof(got)))"); return
            end
            if ndims(g) == 2 && size(g) != size(e)
                if size(g') == size(e) && min(size(e)...) == 1
                    g = g'
                else
                    push!(probs, "$path: matrix shape $(size(g)) vs $(size(e))"); return
                end
            elseif ndims(g) == 1
                length(g) == length(e) || (push!(probs, "$path: size $(length(g)) vs $(length(e))"); return)
            end
            cmp_num(cid, path, vec(g), vec(e), probs, over)
            return
        end
        if haskey(exp, ".v")
            cmp_num(cid, path, got, exp[".v"], probs, over)
            return
        end
        for (k, v) in exp
            (startswith(k, ".") || k in skip || k in ("digits", "class")) && continue
            sub = try
                pget(got, k)
            catch
                push!(probs, "$path.$k: missing in port result"); continue
            end
            cmp_tree(cid, path * "." * k, v, sub, probs, over; skip=skip)
        end
        return
    end
    if exp isa AbstractVector
        if !isempty(exp) && all(z -> z isa AbstractString && !haskey(SPECIAL, z), exp)
            gg = got === nothing ? String[] : [string(z) for z in (got isa AbstractVector ? got : [got])]
            gg != exp && push!(probs, "$path: strings $(gg[1:min(end,4)]) vs $(exp[1:min(end,4)])")
            return
        end
        if !isempty(exp) && all(z -> z isa Bool, exp)
            gg = [Bool(z) for z in (got isa AbstractVector ? got : [got])]
            gg != exp && push!(probs, "$path: logical differs")
            return
        end
        cmp_num(cid, path, got, exp, probs, over)
        return
    end
    if exp isa AbstractString && !haskey(SPECIAL, exp)
        got isa AbstractVector && length(got) == 1 && (got = got[1])
        string(got) != exp && push!(probs, "$path: $(repr(got)) vs $(repr(exp))")
        return
    end
    if exp isa Bool
        got != exp && push!(probs, "$path: $(repr(got)) vs $(repr(exp))")
        return
    end
    cmp_num(cid, path, got, exp, probs, over)
end

# run every case through `checker(case) -> Vector{String}`; print each failing id with a short reason and a count line
function report(label, cases, checker; show=200, idf=c -> c["id"])
    bad = String[]
    nfail = 0
    ninfo = Dict{String,Int}()
    for c in cases
        p = try
            checker(c)
        catch e
            ["checker error: $(first(split(sprint(showerror, e), '\n')))"]
        end
        if !isempty(p)
            nfail += 1
            nfail <= show && println("FAIL ", idf(c), " | ", first(join(p, "; "), parse(Int, get(ENV, "RMA_MSGLEN", "300"))))
        end
    end
    println(label, ": cases ", length(cases), " failed ", nfail, " passed ", length(cases) - nfail)
    return nfail
end

end # module
