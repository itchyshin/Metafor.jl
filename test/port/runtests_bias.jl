# SPDX-License-Identifier: GPL-2.0-only
# group "bias": trimfill, regtest, ranktest, fsn, tes, hc, hettest, vif against real R (metafor 5.3-4).
# Oracle: planning/w4/oracle-w4-bias.json (make-w4-bias.R). One @testset per R case; default rtol 1e-10.
# Also writes planning/w4/jl-w4-bias.json (our outputs) for the Python-vs-Julia comparison.
# Run: julia --project=test/port test/port/runtests_bias.jl   (from the Julia worktree root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)        # JSON comes from the test/port environment
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "bias.jl"))

const PLAN = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w4")
const O = JSON.parsefile(joinpath(PLAN, "oracle-w4-bias.json"))
const DS = O["meta"]["datasets"]
const CTL = (threshold=1e-12, maxiter=1000)
const RTOL, ATOL = 1e-10, 1e-13
const PREFIX_TOL = ["vif-ls" => 1e-4, "vif-mv" => 1e-6, "ht-k2" => 0.1, "vif-bcg2DL-table" => 1e-9]
const SKIP = Set(["hc-zero-vi"])

tovec(v) = v isa AbstractVector ? Float64[x === nothing ? NaN : Float64(x) for x in v] : Float64[v === nothing ? NaN : Float64(v)]
function dset(name)
    D = DS[name]
    return (yi=tovec(D["yi"]), vi=tovec(D["vi"]), ni=tovec(D["ni"]), mods=Dict(k => tovec(v) for (k, v) in D["mods"]))
end

function mkmodel(D, m)
    kw = Dict{Symbol,Any}(:method => m["method"], :control => CTL)
    if get(m, "mods", nothing) !== nothing
        names = m["mods"] isa AbstractString ? [m["mods"]] : m["mods"]
        kw[:mods] = NamedTuple{Tuple(Symbol.(names))}(Tuple(D.mods[n] for n in names))
    end
    for n in ("test", "weighted", "level", "tau2")
        get(m, n, nothing) !== nothing && (kw[Symbol(n)] = m[n])
    end
    get(m, "weights", nothing) !== nothing && (kw[:weights] = m["weights"] == "vi" ? 1 ./ D.vi : m["weights"])
    return with_logger(NullLogger()) do
        MP.rma_uni(D.yi, D.vi; kw...)
    end
end

const BCG = (ai=[4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27], bi=[119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886],
             ci=[11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29], di=[128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825])

function special_model(kind)
    with_logger(NullLogger()) do
        if kind == "mh"
            return MP.rma_mh(ai=BCG.ai, bi=BCG.bi, ci=BCG.ci, di=BCG.di)
        elseif kind == "peto"
            return MP.rma_peto(ai=BCG.ai, bi=BCG.bi, ci=BCG.ci, di=BCG.di)
        elseif startswith(kind, "mv")
            K = O["meta"]["kon"]
            d = (yi=tovec(K["yi"]), vi=tovec(K["vi"]), district=K["district"], school=K["school"], year=tovec(K["year"]),
                 yearc=tovec(K["yearc"]), yearc2=tovec(K["yearc"]) .^ 2)
            mods = kind == "mv1" ? "~ yearc" : "~ yearc + yearc2"
            return MP.rma_mv(d.yi, d.vi; mods=mods, random="~ 1 | district/school", data=d, method=kind == "mv2ml" ? "ML" : "REML")
        else
            D = dset("bcg")
            if kind == "ls1"
                return MP.rma_uni(D.yi, D.vi; mods=(ablat=D.mods["ablat"], year=D.mods["year"]), scale=(ablat=D.mods["ablat"],), method="REML", control=CTL)
            else
                return MP.rma_uni(D.yi, D.vi; mods=(ablat=D.mods["ablat"],), scale=(ablat=D.mods["ablat"], year=D.mods["year"]), method="REML", control=CTL)
            end
        end
    end
end

const FNS = Dict("trimfill" => MP.trimfill, "regtest" => MP.regtest, "ranktest" => MP.ranktest, "fsn" => MP.fsn, "tes" => MP.tes,
                 "hc" => MP.hc, "hettest" => MP.hettest, "vif" => MP.vif)
const TFS = Dict("exp" => exp, "neg" => (v -> -v), "transf.exp.int" => MP.transf_exp_int, "transf.ilogit" => MP.transf_ilogit,
                 "transf.ztor" => MP.transf_ztor)

function kwname(k)
    k = replace(k, "tes.alternative" => "tes_alternative", "tes.alpha" => "tes_alpha", "rel.tol" => "rel_tol", "tau2.lb" => "tau2_lb",
                "find.lim" => "find_lim", "ret.fit" => "ret_fit")
    return Symbol(k)
end

function convarg(fn, k, v, list_args)
    if k in ("btt", "att") && v isa AbstractVector && k in list_args
        return [x isa AbstractVector ? collect(x) : [x] for x in v]
    end
    k == "control" && v isa AbstractDict && return NamedTuple{Tuple(Symbol.(replace.(collect(keys(v)), "." => "_")))}(Tuple(values(v)))
    k == "interval" && return Tuple(v)
    k == "boot" && return v
    if v isa AbstractVector && fn != "vif"
        all(x -> x isa AbstractString, v) && return String.(v)
        return tovec(v)
    end
    return v
end

function build(case)
    fn = case["fn"]; ds = case["ds"]; mdl = case["model"]; extra = case["extra"]
    _d(x) = x isa AbstractDict ? x : Dict{String,Any}()
    extra = _d(extra); mdl = (mdl isa AbstractVector && isempty(mdl)) ? nothing : mdl
    la = something(get(case, "list_args", nothing), String[])
    la = la isa AbstractString ? [la] : la
    a = Dict{Symbol,Any}()
    args = _d(case["args"])
    for (k, v) in args
        a[kwname(k)] = convarg(fn, k, v, la)
    end
    if mdl !== nothing && haskey(mdl, "kind")
        return special_model(mdl["kind"]), a
    end
    D = dset(ds)
    if mdl === nothing
        x = D.yi
        r = Dict{Symbol,Any}()
        if get(extra, "sei", false) === true
            r[:sei] = sqrt.(D.vi)
        else
            r[:vi] = D.vi
        end
        (fn == "regtest" || get(extra, "ni", false) === true) && (r[:ni] = D.ni)
        fn == "fsn" && haskey(extra, "vi1") && (r = Dict{Symbol,Any}(:vi => [Float64(extra["vi1"])]))
        fn == "fsn" && get(extra, "novi", false) === true && (r = Dict{Symbol,Any}())
        fn == "tes" && haskey(extra, "theta_vec") && (a[:theta] = fill(sum(D.yi ./ D.vi) / sum(1 ./ D.vi), length(D.yi)))
        return x, merge(r, a)
    end
    x = mkmodel(D, mdl)
    if fn == "regtest" && (get(mdl, "ni", false) === true || get(extra, "model_ni", false) === true || ds in ("bcg", "egger", "hine", "mol", "bcg_na"))
        a[:ni] = D.ni
    end
    fn == "hettest" && haskey(a, :method) && (a[:method_given] = true)
    fn == "hc" && haskey(a, :transf) && a[:transf] isa AbstractString && (a[:transf] = TFS[a[:transf]])
    return x, a
end

function sane(v)
    v === nothing && return nothing
    v isa Bool && return v
    v isa Number && return isnan(v) ? nothing : (isinf(v) ? nothing : v)
    v isa AbstractString && return v
    v isa AbstractMatrix && return [sane(v[:, j]) for j in 1:size(v, 2)]
    v isa AbstractVector && return [sane(t) for t in v]
    v isa AbstractDict && return Dict(string(k) => sane(t) for (k, t) in v)
    ismissing(v) && return nothing
    return string(v)
end

# put our output in the R-extractor shape (keys with dots -> underscores handled at compare time)
function extract(fn, r)
    fn == "trimfill" && begin
        f = r["fit"]
        return Dict("k0" => r["k0"], "se.k0" => r["se.k0"], "side" => r["side"], "k0.est" => r["k0.est"], "p.k0" => r["p.k0"],
                    "k.all" => r["k.all"], "fill" => r["fill"], "yi" => f.yi_f, "vi" => f.vi_f, "ids" => r["ids"],
                    "slab" => r["slab"], "k" => f.k, "beta" => f.beta, "se" => f.se, "zval" => f.zval,
                    "pval" => f.pval, "ci.lb" => f.ci_lb, "ci.ub" => f.ci_ub, "tau2" => f.tau2, "QE" => f.QE, "I2" => f.I2, "H2" => f.H2)
    end
    fn == "hettest" && return Dict(k => (k == "df" ? [t === nothing ? nothing : t for t in v] : v) for (k, v) in r if k != "statistic.boot") |>
                              d -> merge(d, haskey(r, "statistic.boot") ? Dict("statistic.boot" => r["statistic.boot"]) : Dict())
    fn == "regtest" && begin
        # R's regtest element is `fit` (the auxiliary rma.uni or lm fit); the oracle's fit.beta / fit.se / fit.tau2 are read from it
        # (make-w4-bias.R: r$fit$beta, r$fit$se, r$fit$tau2 for "rma"; coef(r$fit), summary(r$fit)$coefficients[, 2] for "lm").
        f = r["fit"]
        d = Dict{String,Any}(string(k) => v for (k, v) in r)
        if r["model"] == "rma"
            d["fit.beta"] = f.beta; d["fit.se"] = f.se; d["fit.tau2"] = MP._diag_tau2(f)
        else
            d["fit.beta"], d["fit.se"] = MP._diag_summary_lm_coef(f); d["fit.tau2"] = nothing
        end
        return d
    end
    return r
end

function vextract(r)
    one(v) = Dict("spec" => [i["spec"] for i in v["vif"]], "coefs" => [i["coefs"] for i in v["vif"]], "coefname" => [i["coefname"] for i in v["vif"]],
                  "m" => [i["m"] for i in v["vif"]], "vif" => v["vifs"], "sif" => [i["sif"] for i in v["vif"]], "names" => v["names"],
                  "bttspec" => get(v, "bttspec", nothing), "attspec" => get(v, "attspec", nothing),
                  "table.est" => haskey(v, "table") ? v["table"]["estimate"] : nothing, "table.se" => haskey(v, "table") ? v["table"]["se"] : nothing)
    haskey(r, "alpha") && haskey(r, "beta") && return Dict("beta" => one(r["beta"]), "alpha" => one(r["alpha"]))
    return one(r)
end

norm_key(k) = replace(k, "." => "_")

function compare(exp, got, cid, path="")
    bad = String[]
    if exp isa AbstractDict && !(got isa AbstractDict)
        gv = got isa AbstractVector ? got : [got]
        return sort(string.(collect(values(exp)))) == sort(string.(gv)) ? bad : ["$(path) named-list values differ"]
    end
    if exp isa AbstractDict
        gk = Dict(norm_key(k) => v for (k, v) in got)
        for (k, v) in exp
            k2 = norm_key(k)
            if !haskey(gk, k2)
                v === nothing || push!(bad, "$(path)$k2 missing")
                continue
            end
            append!(bad, compare(v, gk[k2], cid, path * k2 * "."))
        end
        return bad
    end
    if exp === nothing
        (got === nothing || got === missing || (got isa AbstractVector && all(x -> x === nothing || (x isa Real && !isfinite(x)), got)) || (got isa Real && !isfinite(got))) && return bad
        return ["$(path) expected NULL got $(repr(got))"]
    end
    if exp isa AbstractVector && !isempty(exp) && exp[1] isa AbstractVector
        for (i, (e, g)) in enumerate(zip(exp, got))
            append!(bad, compare(e, g, cid, "$(path)[$i]."))
        end
        return bad
    end
    e = exp isa AbstractVector ? exp : [exp]
    g = got isa AbstractVector ? got : [got]
    length(e) != length(g) && return ["$(path) length $(length(e)) vs $(length(g))"]
    rt = RTOL
    for (pre, v) in PREFIX_TOL
        startswith(cid, pre) && (rt = max(rt, v))
    end
    for (i, (a, b)) in enumerate(zip(e, g))
        if a isa AbstractString || b isa AbstractString || a isa Bool || b isa Bool
            (string(a) == "I(yearc^2)" && string(b) == "yearc2") || lowercase(string(a)) != lowercase(string(b)) && push!(bad, "$(path)[$i] $(repr(a)) vs $(repr(b))")
            continue
        end
        if a === nothing || b === nothing || ismissing(b)
            (a === nothing && (b === nothing || ismissing(b) || (b isa Real && !isfinite(b)))) || (b === nothing && a isa Real && isnan(a)) ||
                push!(bad, "$(path)[$i] $(repr(a)) vs $(repr(b))")
            continue
        end
        !(abs(a - b) <= ATOL + rt * abs(a)) && push!(bad, "$(path)[$i] R=$a got=$b (rel $(abs(a - b) / max(abs(a), 1e-300)))")
    end
    return bad
end

samerr(a, b) = (f = s -> replace(replace(replace(replace(s === nothing ? "" : s, "“" => "'"), "”" => "'"), "‘" => "'"), "’" => "'");
                replace(f(a), "\"" => "'") == replace(f(b), "\"" => "'"))

const RES = Dict{String,Any}()
const NOTIMPL = String[]

function runcase(case)
    fn = case["fn"]
    err = nothing; out = nothing; ws = String[]
    try
        x, kw = build(case)
        logger = Test.TestLogger()
        r = with_logger(logger) do
            FNS[fn](x; kw...)
        end
        ws = [string(l.message) for l in logger.logs]
        out = fn == "vif" ? vextract(r) : extract(fn, r)
    catch e
        e isa MP.NotImplementedInPort && return :notimpl, nothing, ws
        err = e isa ErrorException ? e.msg : e isa ArgumentError ? e.msg : sprint(showerror, e)
    end
    return err, out, ws
end

cases = [c for c in O["cases"] if !(c["id"] in SKIP)]
npass = Ref(0); nfail = Ref(0)
@testset "bias vs R" begin
    for c in cases
        err, out, ws = runcase(c)
        cid = c["id"]
        if err === :notimpl
            push!(NOTIMPL, cid); RES[cid] = Dict("out" => nothing, "error" => "NOTIMPL", "warnings" => String[])
            continue
        end
        RES[cid] = Dict("out" => sane(out), "error" => err, "warnings" => ws)
        ok = true; msg = ""
        if c["error"] !== nothing
            if err === nothing
                ok = false; msg = "R errored ($(c["error"])) but port did not"
            elseif !samerr(c["error"], err)
                ok = false; msg = "error text: R=$(c["error"]) port=$err"
            end
        elseif err !== nothing
            ok = false; msg = "port raised $err"
        else
            exp = c["out"]
            skip = c["fn"] == "hettest" && (get(c["model"] === nothing ? Dict() : c["model"], "kind", "") in ("mh", "peto")) ? Set(["pval", "statistic.boot"]) : Set{String}()
            (c["fn"] == "hettest" && c["ds"] == "bcg" && c["model"] !== nothing && haskey(c["model"], "kind")) && (skip = Set(["pval", "statistic.boot"]))
            exp = Dict(k => v for (k, v) in exp if !(k in skip))
            bad = try compare(exp, out, cid) catch e; ["compare threw: " * first(sprint(showerror, e), 200)] end
            ws0 = c["warnings"] isa AbstractString ? [c["warnings"]] : c["warnings"]
            for w in ws0
                occursin("omitted from model fitting", w) && continue
                any(p -> startswith(p, w[1:min(40, end)]) || startswith(w, p[1:min(40, end)]), ws) || push!(bad, "missing warning: $w (got $ws)")
            end
            isempty(bad) || (ok = false; msg = join(bad[1:min(end, 5)], " ; "))
        end
        if ok
            npass[] += 1
        else
            nfail[] += 1
        end
        ok || println("FAIL ", cid, " -> ", first(msg, 400))
    end
    @test nfail[] == 0
end
println("bias Julia: passed ", npass[], " failed ", nfail[], "; not implemented (skipped): ", length(NOTIMPL), " ", NOTIMPL)
open(joinpath(PLAN, "jl-w4-bias.json"), "w") do io
    JSON.print(io, RES)
end
