# SPDX-License-Identifier: GPL-2.0-only
# Fixtures and call recipes for the generic-by-class smoke matrix (Rose guard 2), Julia twin.
#
# Mirrors tools/parity_smoke_r.R and metafor-py tests/parity/smoke_lib.py: the same simulated numbers, the same
# fixture for each R class and the same call (default arguments only) for each S3method(generic, class) row.
#
# Every call goes through the public Julia name a user types: the R name with '.' replaced by '_', resolved ONLY as a
# name exported by Metafor (or exported by Base). Accepted idioms in place of an R name: show(io, MIME"text/plain"(), x)
# for `print`, indexing for `[`, setindex!/setproperty! for `$<-`. A class-specific name (plot_rma_mv, head_list_rma ...)
# does not count: it is listed in `other_names` ("working code under another name").
#
# run_row(generic, cls) returns a Dict: outcome (ok / error), error_type, error, print_ok, print_note, decision,
# other_names.

using Metafor, Random, Logging

const YI = [-0.42, 0.11, -0.65, 0.30, -0.21, -0.80, 0.05, -0.33, -0.12, -0.55,
            0.22, -0.47, -0.05, -0.71, 0.14, -0.28, -0.39, 0.02, -0.60, -0.18]
const VI = [0.040, 0.025, 0.090, 0.060, 0.030, 0.110, 0.020, 0.050, 0.035, 0.080,
            0.045, 0.070, 0.028, 0.100, 0.033, 0.055, 0.065, 0.024, 0.085, 0.042]
const XM = [1.2, 0.4, 2.1, 0.0, 1.0, 2.6, 0.3, 1.5, 0.9, 2.2, 0.1, 1.8, 0.7, 2.4, 0.2, 1.3, 1.6, 0.5, 2.0, 1.1]
const ZM = [0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0, 0] .* 1.0
const CL = Float64.(repeat(1:10, inner=2))
const ID = Float64.(1:20)
const AI = [12, 8, 15, 20, 5, 9, 14, 11, 7, 18] .* 1.0
const BI = [38, 42, 35, 30, 45, 41, 36, 39, 43, 32] .* 1.0
const CI = [18, 12, 20, 22, 9, 15, 16, 17, 10, 24] .* 1.0
const DI = [32, 38, 30, 28, 41, 35, 34, 33, 40, 26] .* 1.0
const DAT = (yi=YI, vi=VI, xm=XM, zm=ZM, cl=CL, id=ID)
const DATD = Dict(:yi => YI, :vi => VI, :xm => XM, :zm => ZM, :cl => CL, :id => ID)
const RMAT = [1 0.3 0.4; 0.3 1 0.2; 0.4 0.2 1.0]

const _FX = Dict{String,Any}()

# The public Julia name for an R name, resolved only as an exported name (Metafor first, then Base).
function _r(name::AbstractString)
    sym = Symbol(replace(name, "." => "_"))
    if Base.isexported(Metafor, sym) && isdefined(Metafor, sym)
        return getfield(Metafor, sym)
    elseif Base.isexported(Base, sym) && isdefined(Base, sym)
        return getfield(Base, sym)
    end
    error("Metafor exports no '$(sym)' (R name '$(name)')")
end

function _build(name::String)
    fx = fixture
    name == "rma.uni" && return _r("rma")(YI, VI)
    name == "rma.mods" && return _r("rma")(YI, VI; mods="~ xm + zm", data=DAT)
    name == "rma.mv" && return _r("rma.mv")(YI, VI; random="~ 1 | cl/id", data=DATD)
    name == "rma.mh" && return _r("rma.mh")(; ai=AI, bi=BI, ci=CI, di=DI)
    name == "rma.peto" && return _r("rma.peto")(; ai=AI, bi=BI, ci=CI, di=DI)
    name == "rma.glmm" && return _r("rma.glmm")(; measure="OR", ai=AI, bi=BI, ci=CI, di=DI, method="EE")
    name == "rma.ls" && return _r("rma")(YI, VI; scale="~ xm", data=DAT)
    name == "rma.uni.selmodel" && return _r("selmodel")(fx("rma.uni"); type="beta")
    name == "escalc" && return _r("escalc")("OR"; ai=AI, bi=BI, ci=CI, di=DI)
    name == "list.rma" && return _r("leave1out")(fx("rma.uni"))
    name == "vcovmat" && return getproperty(_r("predict")(fx("rma.mods"); vcov=true), :vcov)
    name == "anova.rma" && return _r("anova")(fx("rma.mods"))
    name == "list.anova.rma" && return _r("anova")(fx("rma.mods"); btt=[[2], [3]])
    name == "confint.rma" && return _r("confint")(fx("rma.uni"))
    name == "list.confint.rma" && return _r("confint")(fx("rma.mv"))
    name == "predict.rma" && return _r("predict")(fx("rma.uni"))
    name == "summary.rma" && return _r("summary")(fx("rma.uni"))
    name == "vif.rma" && return _r("vif")(fx("rma.mods"))
    name == "vif.rma.sim" && return _r("vif")(fx("rma.mods"); sim=20, seed=1)
    name == "permutest.rma.uni" && return _r("permutest")(fx("rma.mods"); iter=50)
    name == "profile.rma" && return _r("profile")(fx("rma.uni"); steps=5)
    name == "gosh.rma" && return _r("gosh")(fx("rma.uni"); subsets=50, progbar=false)
    name == "cumul.rma" && return _r("cumul")(fx("rma.uni"))
    name == "infl.rma.uni" && return _r("influence")(fx("rma.uni"))
    name == "hc.rma.uni" && return _r("hc")(fx("rma.uni"))
    name == "fsn" && return _r("fsn")(YI, VI)
    name == "ranktest" && return _r("ranktest")(fx("rma.uni"))
    name == "regtest" && return _r("regtest")(fx("rma.uni"))
    name == "tes" && return _r("tes")(fx("rma.uni"))
    name == "hettest" && return _r("hettest")(fx("rma.uni"); boot=false, progbar=false)
    name == "deltamethod" && return _r("deltamethod")(fx("rma.mods"); fun=(b0, b1, b2) -> b0 + b1)
    name == "matreg" && return _r("matreg")(1, [2, 3]; R=RMAT, n=100)
    name == "summary.matreg" && return _r("summary")(fx("matreg"))
    name == "confint.matreg" && return _r("confint")(fx("matreg"))
    name == "regplot" && return _r("regplot")(fx("rma.mods"); mod="xm")
    error("no fixture " * name)
end

function _quiet(f)
    with_logger(NullLogger()) do
        open("/dev/null", "w") do devnull_io
            redirect_stdout(devnull_io) do
                Random.seed!(1234)
                f()
            end
        end
    end
end

function fixture(name::String)
    haskey(_FX, name) || (_FX[name] = _quiet(() -> _build(name)))
    return _FX[name]
end

_fixture_for(cls) = cls == "rma" ? "rma.uni" : cls

function call_row(gen::String, cls::String)
    if cls == "default"
        if gen == "addpoly"
            _r("forest")(YI; vi=VI)
            return _r("addpoly")(-0.3; vi=0.01)
        end
        gen == "forest" && return _r("forest")(YI; vi=VI)
        gen == "funnel" && return _r("funnel")(YI; vi=VI)
        gen == "se" && return _r("se")(fixture("matreg"))
        error("no default recipe for " * gen)
    end
    obj = fixture(_fixture_for(cls))
    gen == "plot" && cls == "vif.rma" && (obj = fixture("vif.rma.sim"))
    gen == "print" && return obj   # rendered by run_row through show(io, MIME"text/plain"(), obj)
    if gen == "["
        return cls == "vcovmat" ? obj[1:2, 1:2] : obj[1:2, :]
    end
    if gen == "\$<-"
        obj = fixture(cls)
        first_err = nothing
        for setter in (() -> setproperty!(obj, :yi2, 1), () -> (obj["yi2"] = 1), () -> (obj[:yi2] = 1))
            try
                setter(); first_err = nothing; break
            catch e
                e isa InterruptException && rethrow()
                first_err === nothing && (first_err = e)
            end
        end
        first_err === nothing || throw(first_err)
        return obj
    end
    if gen == "addpoly"
        _r("forest")(fixture("rma.uni"))
        return _r("addpoly")(obj)
    end
    gen == "anova" && return _r("anova")(fixture("rma.mods"))
    gen == "aggregate" && return _r("aggregate")(obj; cluster=[1, 1, 2, 2, 3, 3, 4, 4, 5, 5], rho=0.5)
    gen == "cbind" && return _r("cbind")(obj; z=1)
    gen == "rbind" && return _r("rbind")(obj, obj)
    gen == "labbe" && return _r("labbe")(fixture("rma.mh"))
    if gen == "points"
        _r("regplot")(fixture("rma.mods"); mod="xm")
        return _r("points")(obj)
    end
    gen == "regplot" && return _r("regplot")(fixture("rma.mods"); mod="xm")
    gen == "robust" && return _r("robust")(obj; cluster=CL)
    gen == "reporter" && return _r("reporter")(obj; dir=mktempdir(), open=false, verbose=false)
    gen == "simulate" && return _r("simulate")(obj; nsim=2)
    gen == "update" && return _r("update")(obj; method="ML")
    gen == "vif" && return _r("vif")(fixture("rma.mods"))
    gen == "selmodel" && return _r("selmodel")(obj; type="beta")
    if gen == "predict"
        return cls == "matreg" ? _r("predict")(obj; newmods=[0.5, 0.5]) : _r("predict")(obj)
    end
    (gen == "formula" || gen == "model.matrix") && return _r(gen)(fixture("rma.mods"))
    gen == "permutest" && return _r("permutest")(cls == "rma.uni" ? fixture("rma.mods") : obj; iter=50)
    gen == "gosh" && return _r("gosh")(obj; subsets=50, progbar=false)
    gen == "profile" && return _r("profile")(obj; steps=5, progbar=false)
    return _r(gen)(obj)
end

_inmetafor(m::Module) = Base.moduleroot(m) === Metafor

"""Render a result the way a user does at the REPL. Returns (ok::Bool, reason)."""
function print_check(val)
    T = typeof(val)
    try
        sprint(show, MIME"text/plain"(), val)
    catch e
        return false, "show raised " * string(typeof(e)) * ": " * first(replace(sprint(showerror, e), r"\s+" => " "), 120)
    end
    val === nothing && return true, "returns nothing"
    _inmetafor(parentmodule(T)) || return true, ""   # a Base/stdlib type (Vector, Matrix, NamedTuple ...)
    m3 = try which(show, (IO, MIME"text/plain", T)).module catch; Base end
    m2 = try which(show, (IO, T)).module catch; Base end
    (_inmetafor(m3) || _inmetafor(m2)) && return true, ""
    return false, "no show method defined in Metafor for " * string(T)
end

function other_names(gen::String)
    stem = replace(gen, "." => "_", "[" => "getitem", "\$<-" => "dollar_assign")
    ns = sort!([string(n) for n in names(Metafor) if startswith(string(n), stem * "_")])
    return join(ns, ";")
end

const _DECISION = r"\bD-\d+\b"
_clean(s, n) = first(replace(s, r"\s+" => " "), n)

function run_row(gen::AbstractString, cls::AbstractString)
    gen = String(gen); cls = String(cls)
    res = Dict{String,String}("generic" => gen, "class" => cls, "outcome" => "ok", "error" => "", "error_type" => "",
                              "print_ok" => "", "print_note" => "", "decision" => "", "other_names" => "")
    try
        res["other_names"] = other_names(gen)
    catch
    end
    try
        val = _quiet(() -> call_row(gen, cls))
        ok, why = print_check(val)
        res["print_ok"] = ok ? "yes" : "no"
        res["print_note"] = _clean(why, 200)
    catch e
        e isa InterruptException && rethrow()
        msg = try sprint(showerror, e) catch; string(typeof(e)) end
        res["outcome"] = "error"
        res["error_type"] = string(typeof(e))
        res["error"] = _clean(msg, 200)
        m = match(_DECISION, msg)
        (e isa Metafor.NotImplementedInPort && m !== nothing) && (res["decision"] = m.match)
    end
    return res
end
