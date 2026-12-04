# SPDX-License-Identifier: GPL-2.0-only
# Shared helpers for the oracle tests (oracle JSON made by planning/w6/make-w6-*.R with real R metafor 5.3.4).
# The oracle serialiser (planning/w1 style) stores every R object as {type, value, class, dim, dimnames, names, special...}.

module GlmmCommon

using JSON, Logging, Test

export GLMM_DIR, rvec, rstr, rdim, rdimnames, rfield, gapstats, Collector, run_collect, relgap, loadjson, mkdata, evalr

# GLMM_ORACLE_DIR names the folder with the stored R oracle (oracle-w6-glmm.json and companions); without it the folder
# ~/Dropbox/Github Local/metafor-py/planning/w6 (under the home directory of the user running the tests) is used.
const GLMM_DIR = get(ENV, "GLMM_ORACLE_DIR", joinpath(homedir(), "Dropbox", "Github Local", "metafor-py", "planning", "w6"))
loadjson(name) = JSON.parsefile(joinpath(GLMM_DIR, name))

# numeric / logical value of a serialised object -> Vector{Float64} (NA = NaN, Inf as "Inf")
function rvec(x)
    x === nothing && return Float64[]
    x isa Number && return [Float64(x)]
    x isa AbstractVector && return Float64[z === nothing ? NaN : z isa Bool ? (z ? 1.0 : 0.0) : z isa AbstractString ? (z == "Inf" ? Inf : z == "-Inf" ? -Inf : NaN) : Float64(z) for z in x]
    v = get(x, "value", nothing)
    v === nothing && return Float64[]
    out = Float64[z === nothing ? NaN : z isa Bool ? (z ? 1.0 : 0.0) : z isa AbstractString ? (z == "Inf" ? Inf : z == "-Inf" ? -Inf : NaN) : Float64(z) for z in v]
    sp = get(x, "special", nothing)
    if sp !== nothing
        j = 0
        for (i, z) in enumerate(v)
            if z === nothing
                j += 1
                j <= length(sp) && (out[i] = sp[j] == "Inf" ? Inf : sp[j] == "-Inf" ? -Inf : NaN)
            end
        end
    end
    return out
end
rstr(x) = x === nothing ? String[] : String[z === nothing ? "NA" : string(z) for z in (x isa AbstractVector ? x : get(x, "value", []))]
rdim(x) = Int.(get(x, "dim", Int[]))
rdimnames(x) = get(x, "dimnames", nothing)
rfield(o, name) = get(get(o["out"], "fields", Dict()), name, nothing)

relgap(g, w) = abs(g - w) / max(abs(w), 1e-12)

"""
    gapstats(got, want; rtol, atol) -> (ok::Bool, maxrel::Float64, why::String)

Elementwise |got - want| <= atol + rtol |want|; NaN must coincide; maxrel is the largest relative gap
(|g - w| / max(|w|, 1e-12), absolute gap for |w| < 1e-8).
"""
function gapstats(got::AbstractVector, want::AbstractVector; rtol=1e-8, atol=1e-10)
    length(got) == length(want) || return false, Inf, "length $(length(got)) vs $(length(want))"
    ok = true; mx = 0.0
    for (g, w) in zip(got, want)
        if isnan(w) || isnan(g)
            (isnan(w) && isnan(g)) || (ok = false; mx = Inf)
            continue
        end
        if isinf(w) || isinf(g)
            g == w || (ok = false; mx = Inf)
            continue
        end
        d = abs(g - w)
        d <= atol + rtol * abs(w) || (ok = false)
        mx = max(mx, abs(w) < 1e-8 ? d : d / abs(w))
    end
    return ok, mx, ""
end

# a logger that collects warnings (level >= Warn)
mutable struct Collector <: Logging.AbstractLogger
    msgs::Vector{String}
end
Collector() = Collector(String[])
Logging.min_enabled_level(::Collector) = Logging.Warn
Logging.shouldlog(::Collector, args...) = true
Logging.catch_exceptions(::Collector) = true
function Logging.handle_message(c::Collector, level, message, args...; kwargs...)
    push!(c.msgs, string(message))
end

# run f() with warnings collected; returns (value or exception, warnings, ok::Bool)
function run_collect(f)
    c = Collector()
    val = nothing; ok = true
    with_logger(c) do
        try
            val = f()
        catch e
            val = e; ok = false
        end
    end
    return val, c.msgs, ok
end

# data columns of the oracle -> NamedTuple (numeric: Union{Missing,Float64}, character: Union{Missing,String})
function mkdata(d::AbstractDict)
    names = Symbol.(collect(keys(d)))
    cols = map(collect(keys(d))) do nm
        col = d[nm]
        nn = [z for z in col if z !== nothing]
        if !isempty(nn) && all(z -> z isa Real && !(z isa Bool), nn)
            Union{Missing,Float64}[z === nothing ? missing : Float64(z) for z in col]
        elseif !isempty(nn) && all(z -> z isa Bool, nn)
            Union{Missing,Float64}[z === nothing ? missing : (z ? 1.0 : 0.0) for z in col]
        else
            Union{Missing,String}[z === nothing ? missing : string(z) for z in col]
        end
    end
    return NamedTuple{Tuple(names)}(Tuple(cols))
end

# the few R expressions the oracle uses for mods / slab / subset (deparsed strings)
function evalr(s::AbstractString, data)
    s = strip(s)
    num(v) = Float64[ismissing(z) ? NaN : z for z in v]
    if startswith(s, "~")
        return String(s)
    elseif s == "cbind(ablat, year)"
        return (ablat=num(data.ablat), year=num(data.year))
    elseif s == "cbind(ablat, ablat * 2)"
        return (ablat=num(data.ablat), x2=num(data.ablat) .* 2)
    elseif s == "cbind(ablat, year, ablat^2)"
        return (ablat=num(data.ablat), year=num(data.year), x3=num(data.ablat) .^ 2)
    elseif s == "cbind(alloc)"
        return (alloc=collect(data.alloc),)
    elseif s == "paste(author, year)"
        return String[string(a, " ", Int(y)) for (a, y) in zip(data.author, data.year)]
    elseif s == "c(NA, author[-1])"
        return Union{Missing,String}[missing; collect(data.author)[2:end]]
    elseif s == "author[1:3]"
        return String.(collect(data.author)[1:3])
    elseif s == "year > 1950"
        return Bool[!ismissing(y) && y > 1950 for y in data.year]
    elseif s == "alloc != \"random\""
        return Bool[a != "random" for a in data.alloc]
    end
    error("unhandled R expression: $s")
end

end # module
