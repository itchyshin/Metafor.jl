# SPDX-License-Identifier: GPL-2.0-only
# group "robust": compare Metafor.RobustCore (src/port/robust_methods.jl) with real R (metafor 5.3-4 and
# clubSandwich). Oracle planning/w4/oracle-w4-robust.json (generator make-w4-robust.R beside it).
# Each R case is checked twice: "core" (robust_fit on R's own fitted quantities) and "e2e" (the port's own fit:
# rma_uni, or rma_mv with the variance components fixed at R's estimates, then robust()).
# Default tolerance rtol 1e-10, atol 1e-12; documented exceptions in PROVENANCE-robust-profile.md.
# Writes planning/w4/jl-w4-robust.json for the Python-vs-Julia check (and reads py-w4-robust.json if present).
# Run: julia --project=test/port test/port/runtests_robust.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
isdefined(Metafor, :RobustCore) || include(joinpath(@__DIR__, "..", "..", "src", "port", "robust_methods.jl"))
const SubMod = isdefined(Metafor, :RobustCore) ? Metafor.RobustCore : RobustCore

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/oracle-w4-robust.json")
const JLOUT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/jl-w4-robust.json")
const PYOUT = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4/py-w4-robust.json")
O = JSON.parsefile(ORACLE)
const CASES = O["cases"]; const INP = O["inputs"]; const MODELS = O["models"]
const RTOL = 1e-10; const ATOL = 1e-12
# R's solve() raises "computationally singular" at rcond 1.25e-16 (< eps 2.2e-16) for one cluster's I - H_jj;
# the port computes rcond 2.9e-16 for the same, exactly singular, matrix: a rounding-level tie (see PROVENANCE)
const KNOWN_MISMATCH = Set(["M_assmod/CS/vcov=CR3"])
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
const XF_ROBUST_TIE = xf_list(["M_assmod/CS/vcov=CR3"])

numz(z) = z === nothing ? NaN : (z isa AbstractString ? parse(Float64, z) : float(z))
fv(v) = v isa AbstractVector ? Float64[numz(z) for z in v] : Float64[numz(v)]
matR(m) = reshape(fv(m["data"]), m["nrow"], m["ncol"])
args(c) = c["args"] isa AbstractDict ? c["args"] : Dict{String,Any}()

function cluster_of(c)
    a = args(c)
    haskey(a, "cluster") || return nothing
    mid = c["model"]
    data = haskey(MODELS, mid) ? MODELS[mid]["data"] : "kon"
    data == "konNA" && (data = "kon")
    nm = a["cluster"]
    nm == "district[-1]" && return fv(INP["kon"]["district"])[2:end]
    return fv(INP[data][nm])
end

function nest_factors(mid)
    s = MODELS[mid]; d = INP[s["data"]]
    s["data"] == "kon" && return Any[fv(d["district"]), ["$(a)/$(b)" for (a, b) in zip(fv(d["district"]), fv(d["school"]))]]
    s["data"] == "assink" && return Any[fv(d["study"]), ["$(a)/$(b)" for (a, b) in zip(fv(d["study"]), fv(d["esid"]))]]
    return Any[fv(d["trial"])]
end

function Fdict(mid)
    if mid == "LS"
        F = Fdict("U_REMLmod"); F["subclass"] = "rma.ls"; return F
    end
    f = MODELS[mid]["fit"]
    F = Dict{String,Any}("class" => f["class"], "X" => matR(f["X"]), "yi" => fv(f["yi"]), "beta" => fv(f["beta"]),
        "vb" => matR(f["vb"]), "k" => f["k"], "k.all" => f["k.all"], "p" => f["p"], "m" => f["m"],
        "btt" => fv(f["btt"]), "int.only" => f["int.only"], "level" => f["level"], "not.na" => Bool.(fv(f["not.na"]) .== 1),
        "subset" => (get(f, "subset", nothing) === nothing ? nothing : Bool.(fv(f["subset"]) .== 1)),
        "digits" => f["digits"])
    if f["class"] == "rma.mv"
        F["M"] = matR(f["M"]); F["W"] = get(f, "W", nothing) === nothing ? nothing : matR(f["W"])
        F["nest_factors"] = nest_factors(mid)
    else
        F["vi"] = fv(f["vi"]); F["tau2"] = fv(f["tau2"]); F["weighted"] = f["weighted"]
        F["weights"] = get(f, "weights", nothing) === nothing ? nothing : fv(f["weights"])
    end
    return F
end

function kwargs(c)
    a = copy(args(c)); delete!(a, "cluster"); delete!(a, "by_name")
    return Dict{Symbol,Any}(Symbol(k) => v for (k, v) in a)
end

function close_(cid, nm, got, exp; fails)
    g = got isa Number ? [float(got)] : (got isa AbstractArray ? Float64[ismissing(v) || v === nothing ? NaN : float(v) for v in vec(got)] : [NaN])
    e = vec(exp)
    if length(g) != length(e)
        push!(fails, "$cid/$nm: length $(length(g)) vs $(length(e))"); return
    end
    for i in eachindex(e)
        (isnan(e[i]) && isnan(g[i])) && continue
        if isinf(e[i]) || isinf(g[i])
            e[i] == g[i] || push!(fails, "$cid/$nm[$i]: $(g[i]) vs $(e[i])")
            continue
        end
        isapprox(g[i], e[i]; rtol=RTOL, atol=ATOL) || push!(fails, "$cid/$nm[$i]: $(g[i]) vs $(e[i]) (abs $(abs(g[i]-e[i])))")
    end
end

function compare(c, r)
    fails = String[]; cid = c["id"]; E = c["result"]
    for nm in ("dfs", "ddf", "se", "zval", "pval", "ci.lb", "ci.ub", "QM", "QMdf", "QMp", "n", "s2w")
        close_(cid, nm, r[nm] === nothing ? NaN : r[nm], E[nm] === nothing ? [NaN] : fv(E[nm]); fails)
    end
    close_(cid, "vb", r["vb"], matR(E["vb"]); fails)
    m = E["meat"]
    close_(cid, "meat", r["meat"], m isa AbstractDict ? matR(m) : fv(m); fails)
    close_(cid, "cluster", Float64.(r["cluster"]), fv(E["cluster"]); fails)
    for nm in ("vbest", "robumethod", "test")
        r[nm] == E[nm] || push!(fails, "$cid/$nm")
    end
    (r["tcl"]["names"] == E["tcl"]["names"] && r["tcl"]["counts"] == Int.(fv(E["tcl"]["counts"]))) || push!(fails, "$cid/tcl")
    Dict(k => float(v) for (k, v) in r["digits"]) == Dict(k => float(v) for (k, v) in E["digits"]) || push!(fails, "$cid/digits")
    if haskey(E, "sandwiches")
        S = r["sandwiches"]
        for nm in ("coef_test", "conf_test", "wald_test")
            r[nm] == E[nm] || push!(fails, "$cid/$nm")
        end
        for part in ("coef_test", "conf_int"), (col, ev) in E["sandwiches"][part]
            col == "null_value" && continue
            close_(cid, "$part.$col", S[part][col], fv(ev); fails)
        end
        wt = E["sandwiches"]["Wald_test"]
        if wt isa AbstractDict && haskey(wt, "Fstat")
            for col in ("Fstat", "delta", "df_num", "df_denom", "p_val")
                haskey(wt, col) && close_(cid, "Wald.$col", get(S["Wald_test"], col, NaN), fv(wt[col]); fails)
            end
        else
            (S["Wald_test"] isa Number && isnan(S["Wald_test"])) || push!(fails, "$cid/Wald NA")
        end
    end
    return fails
end

quiet(f) = with_logger(f, NullLogger())
JLRES = Dict{String,Any}()
store(cid, r) = (JLRES[cid] = r === nothing ? nothing : Dict(
    nm => [isfinite(v) ? v : nothing for v in (r[nm] isa Number ? [float(r[nm])] : vec(Float64.(r[nm])))]
    for nm in ("dfs", "se", "zval", "pval", "ci.lb", "ci.ub", "QM", "QMdf", "QMp", "vb")))

ncore = Ref(0); ncore_fail = String[]
@testset "robust core (R's fitted quantities)" begin
    for c in CASES
        cid = c["id"]
        got = try
            quiet(() -> SubMod.robust_fit(Fdict(c["model"]), cluster_of(c); kwargs(c)...))
        catch e
            e isa SubMod.RobustError || rethrow()
            e
        end
        if cid in KNOWN_MISMATCH
            # documented: R errors, port does not. Off macOS arm64 (x86-64 Linux) the port's rcond falls on R's side of the
            # tie and the port raises R's error, so the recorded mismatch is a recorded broken test there.
            xf_test(XF_ROBUST_TIE, cid, c["error"] !== nothing && !(got isa SubMod.RobustError))
            JLRES[cid] = nothing
            continue
        end
        if c["error"] !== nothing
            ok = got isa SubMod.RobustError && got.msg == c["error"]
            ok || push!(ncore_fail, "$cid: error $(got isa SubMod.RobustError ? got.msg : "none") vs $(c["error"])")
            @test ok
            JLRES[cid] = nothing
            continue
        end
        if got isa SubMod.RobustError
            push!(ncore_fail, "$cid: port error $(got.msg)"); @test false; continue
        end
        r, wl = got
        store(cid, r)
        f = compare(c, r)
        wl == String.(c["warnings"]) || push!(f, "$cid/warnings $(wl) vs $(c["warnings"])")
        isempty(f) || append!(ncore_fail, f)
        @test isempty(f)
        ncore[] += 1
    end
end
println("core: $(ncore[]) non-error cases compared; problems: ", length(ncore_fail))
foreach(println, first(ncore_fail, 20))

# ---------------------------------------------------------------- end to end
readcsv_dir = joinpath(@__DIR__, "data")
KON = Dict{String,Vector{Float64}}(k => fv(v) for (k, v) in INP["kon"])
function port_fit(mid)
    s = MODELS[mid]; f = s["fit"]
    quiet() do
        if f["class"] == "rma.uni"
            yi, vi = KON["yi"], KON["vi"]
            s["data"] == "konNA" && ((yi, vi) = (KON["yiNA"], KON["viNA"]))
            mods = nothing
            if get(s, "mods", nothing) !== nothing
                mm = s["mods"] isa AbstractVector ? String.(s["mods"]) : [s["mods"]]
                mods = NamedTuple{Tuple(Symbol.(mm))}(Tuple(KON[c] for c in mm))
            end
            kw = Dict{Symbol,Any}(:method => s["method"])
            get(s, "test", nothing) === nothing || (kw[:test] = s["test"])
            get(s, "weights", nothing) == "invvi" && (kw[:weights] = 1 ./ KON["vi"])
            get(s, "weighted", true) == false && (kw[:weighted] = false)
            get(s, "level", nothing) === nothing || (kw[:level] = s["level"])
            get(s, "btt", nothing) === nothing || (kw[:btt] = s["btt"])
            get(s, "subset", nothing) === nothing || (kw[:subset] = KON["district"] .!= 11)
            return rma_uni(yi, vi; mods=mods, kw...)
        elseif s["data"] == "kon"
            d = (yi=KON["yi"], vi=KON["vi"], district=KON["district"], school=KON["school"], yearc=KON["yearc"])
            kw = Dict{Symbol,Any}(:sigma2 => fv(f["sigma2"]))
            get(s, "W", nothing) === nothing || (kw[:W] = Matrix(Diagonal(1 ./ KON["vi"])))
            get(s, "mods", nothing) === nothing || (kw[:mods] = "~ yearc")
            return rma_mv(d.yi, d.vi; random="~ 1 | district/school", data=d, kw...)
        elseif s["data"] == "assink"
            a = INP["assink"]
            d = (yi=fv(a["yi"]), study=fv(a["study"]), esid=fv(a["esid"]), deltype=String.(a["deltype"]))
            kw = Dict{Symbol,Any}(:sigma2 => fv(f["sigma2"]))
            get(s, "mods", nothing) === nothing || (kw[:mods] = "~ deltype")
            return rma_mv(d.yi, matR(a["V"]); random="~ 1 | study/esid", data=d, kw...)
        else
            b = INP["berkey"]
            d = (yi=fv(b["yi"]), trial=fv(b["trial"]), outcome=String.(b["outcome"]))
            return rma_mv(d.yi, matR(b["V"]); mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=d,
                          tau2=fv(f["tau2"]), rho=fv(f["rho"]))
        end
    end
end
using LinearAlgebra: Diagonal
FITS = Dict{String,Any}()
ne2e = Ref(0); e2e_fail = String[]; e2e_skip = String[]
@testset "robust end to end (port fits)" begin
    for c in CASES
        cid = c["id"]; mid = c["model"]
        mid == "LS" && continue
        # the Julia RmaUni does not store 'subset'; R's cluster has the pre-subset length, so it cannot be mapped
        if get(MODELS[mid], "subset", nothing) !== nothing || get(args(c), "by_name", false) == true
            push!(e2e_skip, cid); continue
        end
        x = get!(() -> port_fit(mid), FITS, mid)
        got = try
            quiet(() -> robust(x, cluster_of(c); kwargs(c)...))
        catch e
            e isa ArgumentError || rethrow()   # the public robust() turns R stop()s into ArgumentError
            SubMod.RobustError(e.msg)
        end
        if cid in KNOWN_MISMATCH
            @test !(got isa SubMod.RobustError); continue
        end
        if c["error"] !== nothing
            ok = got isa SubMod.RobustError && got.msg == c["error"]
            ok || push!(e2e_fail, "$cid: error vs $(c["error"])")
            @test ok; continue
        end
        if got isa SubMod.RobustError
            push!(e2e_fail, "$cid: port error $(got.msg)"); @test false; continue
        end
        r = got isa AbstractDict ? got : got.robust.wrapfit
        f = compare(c, r)
        isempty(f) || append!(e2e_fail, f)
        @test isempty(f)
        ne2e[] += 1
    end
end
println("e2e: $(ne2e[]) non-error cases compared; problems: ", length(e2e_fail), "; skipped: ", e2e_skip)
foreach(println, first(e2e_fail, 20))

open(JLOUT, "w") do io
    JSON.print(io, JLRES)
end

@testset "Python vs Julia" begin
    if !isfile(PYOUT)
        println("SKIP Python vs Julia: $PYOUT not found (run the Python suite first)")
    else
        P = JSON.parsefile(PYOUT)
        bad = String[]; nc = 0
        for (cid, jr) in JLRES
            haskey(P, cid) || (push!(bad, "$cid missing in Python"); continue)
            pr = P[cid]
            (pr === nothing) == (jr === nothing) || (push!(bad, "$cid error in one language"); continue)
            pr === nothing && continue
            nc += 1
            for (nm, jv) in jr
                a = Float64[v === nothing ? NaN : v for v in jv]; b = Float64[v === nothing ? NaN : v for v in pr[nm]]
                (length(a) == length(b) && all(i -> (isnan(a[i]) && isnan(b[i])) || isapprox(a[i], b[i]; rtol=RTOL, atol=ATOL), eachindex(a))) ||
                    push!(bad, "$cid/$nm")
            end
        end
        println("python vs julia: $nc non-error cases compared, $(length(bad)) problems")
        foreach(println, first(bad, 10))
        @test isempty(bad)
    end
end
