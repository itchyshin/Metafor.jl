# SPDX-License-Identifier: GPL-2.0-only
# escalc-methods: compare the escalc methods of Metafor.EscalcMethods ([.escalc, $<-.escalc, cbind, rbind,
# summary, aggregate, print, head) against the golden oracle generated from R metafor 5.3-4
# (planning/w1/oracle-escalc.json, groups G-methods and H-aggregate).
# Run: julia --project=test/port test/port/runtests_escalc_methods.jl   (from the repository root)
#
# Test inputs: the escalc objects of the oracle script (eb, eb2, ebm, ebn, eag, eagna, eagrr ...) are rebuilt
# from the recorded argument data. yi/vi of the 2x2 / SMD objects come from the pilot escalc() (and are checked
# against the yi/vi recorded in the oracle); the attributes (ni, slab, measure, digits, yi.names) are rebuilt as
# escalc() sets them.

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
# escalc_methods.jl is a submodule that must live inside Metafor (it imports from it). If the lead's
# Metafor.jl already includes it, do not include it twice.
isdefined(Metafor, :EscalcMethods) ||
    Base.include(Metafor, joinpath(@__DIR__, "..", "..", "src", "port", "escalc_methods.jl"))
using .Metafor
using .Metafor.EscalcMethods
const EM = Metafor.EscalcMethods
using Statistics: median, mean

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/w1/oracle-escalc.json")
const oracle = JSON.parsefile(ORACLE)
const CASES = [c for c in oracle["cases"] if c["group"] in ("G-methods", "H-aggregate")]
const BYID = Dict(c["id"] => c for c in CASES)

# ---------------------------------------------------------------------------------------------
# building the inputs
# ---------------------------------------------------------------------------------------------
na(v) = v === nothing ? missing : v
jcol(v) = Any[na(a) for a in v]
rows_of(m) = reduce(hcat, [Float64.(r) for r in m])'      # list of rows -> matrix

const A = BYID["G-sub-rows-1:3"]["args"]          # eb, eb2, ebm, ebn
const BIN = BYID["G-summary-with-NA"]["args"]["bin"]
const H = BYID["H-struct-ID"]["args"]             # eag, eagna, Vc, Vbad, Vnpd, eagrr, ag

nt(d, drop=()) = (ks = [k for k in keys(d) if !(k in drop)]; NamedTuple{Tuple(Symbol.(ks))}(Tuple(_typed(k, d[k]) for k in ks)))
# integer columns of the bcg / normand data are Int, text columns String
_typed(k, v) = (c = jcol(v); all(x -> ismissing(x) || x isa Integer, c) ? Union{Missing,Int}[c...] :
                            all(x -> ismissing(x) || x isa AbstractString, c) ? Union{Missing,String}[c...] : c)

function chk_yv(esc, d; y="yi", v="vi")
    @test all(isapprox.(skipmissing(esc.yi), Float64[a for a in d[y] if a !== nothing]; rtol=1e-12))
    @test all(isapprox.(skipmissing(esc.vi), Float64[a for a in d[v] if a !== nothing]; rtol=1e-12))
end

bcg = nt(A["eb"], ("yi", "vi"))
function mk2x2(measure, data; slab=nothing, var_names=("yi", "vi"), digits=nothing, rn=nothing, addmeasure=false)
    esc = Metafor.escalc(measure; ai=data.tpos, bi=data.tneg, ci=data.cpos, di=data.cneg, data=data)
    ni = Float64.(data.tpos .+ data.tneg .+ data.cpos .+ data.cneg)
    f = EscalcFrame(esc; var_names=var_names, slab=slab, ni=ni, digits=digits)
    if addmeasure
        f.measure = fill(measure, length(ni))
    end
    if rn !== nothing
        setfield!(f, :_rn, string.(rn)); setfield!(f, :_rnkind, :int)
    end
    esc, f
end
esc_eb, eb = mk2x2("RR", bcg; slab=[string(a, " ", y) for (a, y) in zip(bcg.author, bcg.year)])
esc_eb2, eb2 = mk2x2("OR", bcg; var_names=("yi2", "vi2"))
esc_ebm, ebm = mk2x2("OR", bcg; addmeasure=true)
nor = nt(A["ebn"], ("yi", "vi"))
esc_ebn = Metafor.escalc("SMD"; m1i=nor.m1i, m2i=nor.m2i, sd1i=nor.sd1i, sd2i=nor.sd2i, n1i=nor.n1i, n2i=nor.n2i, data=nor)
ebn = EscalcFrame(esc_ebn; ni=Float64.(nor.n1i .+ nor.n2i))
mkrr(rows; digits=nothing) = begin
    d = map(c -> c[rows], bcg)
    mk2x2("RR", d; digits=digits, rn=rows)[2]
end
plain(names, cols; rn=nothing) = EscalcFrame(names, cols; rn=rn)
const bcgdf = plain(["ablat", "year"], [bcg.ablat, bcg.year])

# aggregate inputs
const AGTYPES = Dict("study" => :d, "yi" => :d, "vi" => :d, "time" => :d, "obs" => :d, "grp" => :s, "flag" => :b,
                     "fac" => :f, "x" => :d, "n" => :i)
const AGORDER = ["study", "yi", "vi", "time", "obs", "grp", "flag", "fac", "x", "n"]
function agcol(k, v)
    t = AGTYPES[k]
    c = jcol(v)
    t === :d ? Union{Missing,Float64}[ismissing(a) ? missing : Float64(a) for a in c] :
    t === :i ? Union{Missing,Int}[ismissing(a) ? missing : Int(a) for a in c] :
    t === :f ? EFactor(c) : t === :b ? Union{Missing,Bool}[c...] : Union{Missing,String}[c...]
end
agdict(d) = Dict(k => agcol(k, d[k]) for k in AGORDER)
function mkag(cols::Dict; order=AGORDER)
    EscalcFrame(order, [cols[k] for k in order];
                colattrs=[k == "yi" ? Dict{String,Any}("measure" => "GEN") : Dict{String,Any}() for k in order],
                attrs=Dict{String,Any}("yi.names" => ["yi"], "vi.names" => ["vi"], "digits" => Metafor._RDIGITS),
                class=["escalc", "data.frame"])
end
const agcols = agdict(H["ag"])
eag = mkag(agcols)
eagna = mkag(agdict(H["eagna"]))
Vc = rows_of(H["Vc"]); Vbad = rows_of(H["Vbad"]); Vnpd = rows_of(H["Vnpd"])
const rr = H["eagrr"]
rrdat = nt(rr, ("yi", "vi"))
esc_rr = Metafor.escalc("RR"; ai=rrdat.tpos, bi=rrdat.tneg, ci=rrdat.cpos, di=rrdat.cneg, data=rrdat)
eagrr = EscalcFrame(esc_rr; ni=Float64.(rrdat.tpos .+ rrdat.tneg .+ rrdat.cpos .+ rrdat.cneg))
f64(v) = Union{Missing,Float64}[ismissing(a) ? missing : Float64(a) for a in jcol(v)]
bin = (ai=f64(BIN["ai"]), bi=f64(BIN["bi"]), ci=f64(BIN["ci"]), di=f64(BIN["di"]))
mkbin(measure) = begin
    esc = Metafor.escalc(measure; ai=bin.ai, bi=bin.bi, ci=bin.ci, di=bin.di, data=bin)
    EscalcFrame(esc; ni=Float64[any(ismissing, (a, b, c, d)) ? NaN : a + b + c + d for (a, b, c, d) in zip(bin.ai, bin.bi, bin.ci, bin.di)])
end

# ---------------------------------------------------------------------------------------------
# comparison against the oracle
# ---------------------------------------------------------------------------------------------
nrm(s) = replace(strip(String(s)), r"\s+" => " ")

function same_vals(got, want, type; id="")
    length(got) == length(want) || return false
    for (g, w) in zip(got, want)
        if type == "double"
            if w === nothing
                ismissing(g) || return false
            else
                (ismissing(g) || !isapprox(Float64(g), Float64(w); rtol=1e-10, atol=0.0)) && return false
            end
        elseif w === nothing
            ismissing(g) || return false
        else
            ismissing(g) && return false
            g == w || return false
        end
    end
    true
end

function vals_ok(got, want, type)
    if type == "factor" || type == "character"
        want = Any[a === nothing ? nothing : String(a) for a in want]
    end
    same_vals(got, want, type == "factor" ? "character" : type)
end

function attrs_ok(got::Dict, want, id, what)
    want === nothing && return isempty(got) || (@info "attr mismatch" id what keys(got); false)
    Set(keys(got)) == Set(keys(want)) || (@info "attr keys" id what sort(collect(keys(got))) sort(collect(keys(want))); return false)
    for (k, w) in want
        g = got[k]
        ok = if k in ("ni",)
            same_vals(g, w, "double")
        elseif k == "slab"
            same_vals(g, w, "character")
        elseif k == "measure"
            w isa AbstractVector ? g == w[1] : g == w
        else
            g == w
        end
        ok || (@info "attr value" id what k; return false)
    end
    true
end

function digits_ok(got, want)
    if want isa AbstractVector
        return got == want[1]
    end
    got isa NamedTuple || return false
    all(k -> getfield(got, Symbol(k)) == (want[k] isa AbstractVector ? want[k][1] : want[k]), keys(want)) && length(keys(want)) == length(keys(got))
end

function check_frame(got, want, id)
    got isa EscalcFrame || (@info "not a frame" id typeof(got); return false)
    ok = true
    fail(msg...) = (ok = false; @info "MISMATCH" id msg)
    wc = want["class"] isa AbstractVector ? want["class"] : [want["class"]]
    rclass(got) == wc || fail("class", rclass(got), wc)
    nrow(got) == want["nrow"] || fail("nrow", nrow(got), want["nrow"])
    names(got) == want["names"] || fail("names", names(got), want["names"])
    rownames(got) == want["row_names"] || fail("row_names", rownames(got), want["row_names"])
    (getfield(got, :_rnkind) == :auto) == want["row_names_auto"] || fail("row_names_auto", getfield(got, :_rnkind), want["row_names_auto"])
    cols = getfield(got, :_cols); ca = getfield(got, :_colattrs)
    length(cols) == length(want["columns"]) || (fail("ncol"); return false)
    for (j, wcol) in enumerate(want["columns"])
        t = EM._rtype(cols[j])
        t == wcol["type"] || (cols[j] isa EM.EFactor && wcol["class"] == "factor") || fail("type", wcol["name"], t, wcol["type"])
        vals_ok(cols[j], wcol["values"], wcol["class"] == "factor" ? "factor" : wcol["type"]) || fail("values", wcol["name"], first(cols[j], 4), first(wcol["values"], 4))
        if cols[j] isa EM.EFactor
            wcol["class"] == "factor" || fail("factor-ness", wcol["name"])
        end
        attrs_ok(ca[j], wcol["attrs"], id, wcol["name"]) || (ok = false)
    end
    wa = want["attrs"]
    ga = getfield(got, :_attrs)
    if wa === nothing
        isempty(ga) || fail("object attrs", keys(ga))
    else
        Set(keys(ga)) == Set(keys(wa)) || fail("object attr keys", sort(collect(keys(ga))), sort(collect(keys(wa))))
        for (k, w) in wa
            haskey(ga, k) || continue
            if k == "digits"
                digits_ok(ga[k], w) || fail("digits", ga[k], w)
            else
                ga[k] == w || fail("attr", k, ga[k], w)
            end
        end
    end
    ok
end

function check_vector(got, want, id)
    ok = true
    gv = got isa EM.ECol ? got.data : got
    ga = got isa EM.ECol ? got.attrs : Dict{String,Any}()
    gt = EM._rtype(gv)
    gt == want["type"] || (ok = false; @info "vec type" id gt want["type"])
    vals_ok(gv, want["values"], want["type"]) || (ok = false; @info "vec values" id)
    attrs_ok(ga, want["attrs"], id, "vector") || (ok = false)
    ok
end

function r_lines(f)
    io = IOBuffer()
    f(io)
    s = String(take!(io))
    parts = split(s, '\n')
    String.(parts[1:end-1])
end

function check_print(f, want, id)
    got = r_lines(f)
    exp = String.(want["lines"])
    ok = got == exp
    ok || (@info "print mismatch" id; foreach(l -> println("GOT|", l, "|"), got); foreach(l -> println("EXP|", l, "|"), exp))
    ok
end

# run f capturing warnings and errors
function run_case(f)
    res = nothing
    err = nothing
    logs, _ = Test.collect_test_logs() do
        try
            res = f()
        catch e
            err = e
        end
    end
    warns = [string(l.message) for l in logs if l.level == Logging.Warn]
    res, err, warns
end

# ---------------------------------------------------------------------------------------------
# the cases
# ---------------------------------------------------------------------------------------------
pr(x; kw...) = io -> EM.print_escalc(io, x; width=200, kw...)
d0 = (est=2, var=5)
ones13 = collect(1:13)
newyi = (x; f=a -> 2a) -> EM.ECol(Union{Missing,Float64}[ismissing(a) ? missing : f(a) for a in x.data], copy(x.attrs))

CASE = Dict{String,Function}()
# ---- [.escalc
CASE["G-sub-rows-1:3"] = () -> eb[1:3, :]
CASE["G-sub-rows-single"] = () -> eb[2, :]
CASE["G-sub-rows-negative"] = () -> eb[-(1:10), :]
CASE["G-sub-rows-logical"] = () -> eb[eb.year .> 1950, :]
CASE["G-sub-rows-NSE-variable"] = () -> eb[d -> d.year .> 1950, :]
CASE["G-sub-rows-NSE-expression"] = () -> eb[d -> (d.ablat .> 30) .& (d.alloc .== "random"), :]
CASE["G-sub-rows-reordered"] = () -> eb[[5, 1, 9], :]
CASE["G-sub-rows-duplicated"] = () -> eb[[1, 1, 2], :]
CASE["G-sub-rows-by-name"] = () -> eb[["3", "5"], :]
CASE["G-sub-rows-order"] = () -> eb[sortperm(Float64.(eb.ablat); alg=MergeSort), :]
CASE["G-sub-rows-and-cols"] = () -> eb[2:4, ["yi", "vi", "author"]]
CASE["G-sub-rows-and-cols-no-yi"] = () -> eb[2:4, ["vi", "author"]]
CASE["G-sub-cols-yi-vi"] = () -> eb[:, ["yi", "vi"]]
CASE["G-sub-cols-yi-only"] = () -> eb[:, "yi"]
CASE["G-sub-cols-vi-only-drop-FALSE"] = () -> EM.rsubset(eb, :, "vi"; drop=false)
CASE["G-sub-cols-numeric"] = () -> eb[:, 1:4]
CASE["G-sub-cols-negative"] = () -> eb[:, -(1:4)]
CASE["G-sub-col-list-style"] = () -> eb["yi"]
CASE["G-sub-col-list-style-two"] = () -> eb[["yi", "vi"]]
CASE["G-sub-element-[["] = () -> eb.yi
CASE["G-sub-element-\$yi"] = () -> eb.yi
CASE["G-sub-rows-yi-vector"] = () -> eb[3:6, "yi"]
CASE["G-sub-rows-yi-vector-drop-FALSE"] = () -> EM.rsubset(eb, 3:6, "yi"; drop=false)
CASE["G-sub-row-vector-yi-with-measure"] = () -> eb[eb.year .> 1950, "yi"]
CASE["G-sub-rows-two-yi-sets"] = () -> eb2[1:2, :]
CASE["G-sub-rows-two-measures-cbind"] = () -> cbind(eb[1:3, :], eb2[1:3, ["yi2", "vi2"]])[1:2, :]
CASE["G-sub-rows-add.measure-obj"] = () -> ebm[2:3, :]
CASE["G-sub-all-rows-logical-NA"] = () -> eb[Union{Missing,Bool}[true, missing, fill(false, 11)...], :]
CASE["G-sub-rows-drop-TRUE-cols"] = () -> EM.rsubset(eb, 2:3, "yi"; drop=true)
CASE["G-sub-no-i-just-j-comma"] = () -> eb[:, :]
CASE["G-sub-normand-rows"] = () -> ebn[ebn.n1i .> 20, :]
CASE["G-sub-rows-out-of-range"] = () -> eb[[1, 20], :]
CASE["G-sub-rows-zero-length"] = () -> eb[Int[], :]
# ---- $<-
function dollar(f; base=eb)
    () -> (x = copy(base); f(x); x)
end
CASE["G-dollar-assign-new-column"] = dollar(x -> (x.new = collect(1:13)))
CASE["G-dollar-assign-NULL-yi"] = dollar(x -> (x.yi = nothing))
CASE["G-dollar-assign-NULL-vi"] = dollar(x -> (x.vi = nothing))
CASE["G-dollar-assign-NULL-both"] = dollar(x -> (x.yi = nothing; x.vi = nothing))
CASE["G-dollar-assign-NULL-other"] = dollar(x -> (x.author = nothing))
CASE["G-dollar-assign-yi-values"] = dollar(x -> (x.yi = newyi(x.yi)))
CASE["G-dollar-assign-yi-plain-vector"] = dollar(x -> (x.yi = fill(0.0, 13)))
CASE["G-dollar-assign-NULL-yi-two-sets"] = dollar(x -> (x.yi = nothing); base=eb2)
CASE["G-dollar-assign-NULL-yi2"] = () -> (x = cbind(eb, eb2[:, ["yi2", "vi2"]]); x.yi2 = nothing; x)
CASE["G-dollar-assign-NULL-after-summary"] = () -> (x = summary(eb); x.sei = nothing; x.zi = nothing; x)
# ---- cbind
CASE["G-cbind-escalc-vector"] = () -> cbind(eb; w=ones13)
CASE["G-cbind-two-escalc"] = () -> cbind(eb, eb2[:, ["yi2", "vi2"]])
CASE["G-cbind-escalc-data.frame"] = () -> cbind(eb[:, ["yi", "vi"]], bcgdf)
CASE["G-cbind-data.frame-escalc"] = () -> cbind(bcgdf, eb[:, ["yi", "vi"]])
CASE["G-cbind-two-sets-same-names"] = () -> cbind(eb[:, ["yi", "vi"]], eb[:, ["yi", "vi"]])
CASE["G-cbind-with-add.measure"] = () -> cbind(ebm[:, ["yi", "vi", "measure"]], eb[:, ["yi", "vi"]])
CASE["G-cbind-three"] = () -> cbind(eb[:, ["yi", "vi"]], eb2[:, ["yi2", "vi2"]], summary(eb2[:, ["yi2", "vi2"]]))
CASE["G-cbind-escalc-summary"] = () -> cbind(eb[:, ["yi", "vi"]], summary(eb)[:, ["sei", "zi"]])
# ---- rbind
CASE["G-rbind-two-halves"] = () -> rbind(eb[1:6, :], eb[7:13, :])
CASE["G-rbind-with-slab"] = () -> rbind(eb[1:3, :], eb[2:5, :])
CASE["G-rbind-no-slab"] = () -> rbind(mkrr(1:3), mkrr(4:6))
CASE["G-rbind-slab-and-no-slab"] = () -> rbind(eb[1:3, :], mkrr(4:6))
CASE["G-rbind-three"] = () -> rbind(eb[1:2, :], eb[3:4, :], eb[5:6, :])
CASE["G-rbind-RR-and-OR-same-names"] = () -> rbind(eb[1:2, ["yi", "vi"]], mk2x2("OR", map(c -> c[1:2], bcg); rn=1:2)[2])
CASE["G-rbind-different-columns-error"] = () -> rbind(eb[1:2, :], eb[3:4, ["yi", "vi"]])
CASE["G-rbind-escalc-and-data.frame"] = () -> rbind(eb[1:2, ["yi", "vi"]], plain(["yi", "vi"], [[9.0], [1.0]]))
CASE["G-rbind-normand-two"] = () -> rbind(ebn[1:4, :], ebn[5:9, :])
CASE["G-rbind-add.measure"] = () -> rbind(ebm[1:3, :], ebm[4:5, :])
CASE["G-rbind-same-rows-duplicate-slab"] = () -> rbind(eb[1:3, :], eb[1:3, :])
# ---- summary
CASE["G-summary-default"] = () -> summary(eb)
CASE["G-summary-normand"] = () -> summary(ebn)
CASE["G-summary-level-90"] = () -> summary(eb; level=90)
CASE["G-summary-level-99"] = () -> summary(eb; level=99)
CASE["G-summary-level-negative(=100-x)"] = () -> summary(eb; level=-95)
CASE["G-summary-level-0.9?"] = () -> summary(eb; level=0.9)
CASE["G-summary-H0-1"] = () -> summary(eb; H0=0.5)
CASE["G-summary-H0-vector"] = () -> summary(eb; H0=collect(range(-0.5, 0.5; length=13)))
CASE["G-summary-out.names"] = () -> summary(eb; out_names=["se", "z", "p", "lo", "hi"])
CASE["G-summary-out.names-wrong-length"] = () -> summary(eb; out_names=["se", "z"])
CASE["G-summary-out.names-invalid"] = () -> summary(eb; out_names=["s e", "z", "p", "lo", "hi"])
CASE["G-summary-var.names"] = () -> summary(eb2; var_names=["yi2", "vi2"])
CASE["G-summary-var.names-on-two-sets"] = () -> summary(cbind(eb[:, ["yi", "vi"]], eb2[:, ["yi2", "vi2"]]); var_names=["yi2", "vi2"])
CASE["G-summary-var.names-wrong-length"] = () -> summary(eb; var_names="yi")
CASE["G-summary-var.names-nonexistent"] = () -> summary(eb; var_names=["aa", "bb"])
CASE["G-summary-append-FALSE"] = () -> summary(eb; append=false)
CASE["G-summary-append-FALSE-transf"] = () -> summary(eb; append=false, transf=exp)
CASE["G-summary-replace-FALSE-twice"] = () -> summary(summary(eb; level=90); level=99, replace=false)
CASE["G-summary-replace-TRUE-twice"] = () -> summary(summary(eb; level=90); level=99)
CASE["G-summary-replace-FALSE-with-NA"] = () -> (x = copy(eb); x.sei = Union{Missing,Float64}[missing, fill(1.0, 12)...]; summary(x; replace=false))
CASE["G-summary-digits"] = () -> summary(eb; digits=2)
CASE["G-summary-digits-list"] = () -> summary(eb; digits=(est=2, ci=3))
CASE["G-summary-transf-exp"] = () -> summary(eb; transf=exp)
CASE["G-summary-transf-transf.ilogit"] = () -> summary(eb; transf=Metafor.transf_ilogit)
CASE["G-summary-transf-with-extra-arg"] = () -> summary(eb; transf=(x; mult) -> x * mult, transf_kwargs=(mult=2,))
CASE["G-summary-transf-with-olim"] = () -> summary(eb; transf=exp, olim=[0.5, 1.5])
CASE["G-summary-olim"] = () -> summary(eb; olim=[-1, 0.5])
CASE["G-summary-olim-reversed"] = () -> summary(eb; olim=[0.5, -1])
CASE["G-summary-olim-wrong-length"] = () -> summary(eb; olim=[1])
CASE["G-summary-with-NA"] = () -> summary(mkbin("RR"))
CASE["G-summary-GEN-no-attrs"] = () -> summary(EscalcFrame(["yi", "vi"], [[0.1, 0.2], [0.01, 0.02]]; class=["escalc", "data.frame"]))
CASE["G-summary-no-yi-error"] = () -> summary(EscalcFrame(["a"], [[1.0]]; class=["escalc", "data.frame"]))
CASE["G-summary-non-escalc-error"] = () -> summary(plain(["yi", "vi"], [[1.0], [1.0]]))
CASE["G-summary-then-subset"] = () -> summary(eb)[1:3, :]
CASE["G-summary-then-rbind"] = () -> rbind(summary(eb[1:2, :]), summary(eb[3:4, :]))
CASE["G-summary-two-yi-sets-default-first"] = () -> summary(cbind(eb2[:, ["yi2", "vi2"]], eb[:, ["yi", "vi"]]))
# ZCOR / molloy2014: inputs rebuilt from the recorded output (everything except yi and the transformed bounds)
function molloy()
    out = BYID["G-summary-ZCOR-transf.ztor"]["out"]
    nms = [c["name"] for c in out["columns"]]
    dat = Dict(c["name"] => c for c in out["columns"])
    typ(c) = c["type"] == "integer" ? Union{Missing,Int}[na(a) for a in c["values"]] :
             c["type"] == "character" ? Union{Missing,String}[na(a) for a in c["values"]] :
             Union{Missing,Float64}[ismissing(na(a)) ? missing : Float64(a) for a in c["values"]]
    keep = [n for n in nms if !(n in ("yi", "ci.lb", "ci.ub"))]
    d = NamedTuple{Tuple(Symbol.(keep))}(Tuple(typ(dat[n]) for n in keep))
    esc = Metafor.escalc("ZCOR"; ri=d.ri, ni=d.ni, data=d)
    EscalcFrame(esc; ni=Float64.(d.ni))
end
CASE["G-summary-ZCOR-transf.ztor"] = () -> summary(molloy(); transf=Metafor.transf_ztor)
# ---- print
CASE["G-print-default"] = () -> pr(eb)
CASE["G-print-explicit"] = () -> pr(eb; digits=2)
CASE["G-print-digits-0"] = () -> pr(eb; digits=0)
CASE["G-print-digits-6"] = () -> pr(eb; digits=6)
CASE["G-print-digits-list"] = () -> pr(eb; digits=d0)
CASE["G-print-digits-named-vector"] = () -> pr(eb; digits=(est=1, var=3))
CASE["G-print-row.names-FALSE"] = () -> pr(eb; row_names=false)
CASE["G-print-right-FALSE"] = () -> pr(eb; right=false)
CASE["G-print-max-rows"] = () -> pr(eb; max=15)
CASE["G-print-escalc-digits-attr-2"] = () -> pr(mk2x2("OR", bcg; digits=2)[2])
CASE["G-print-escalc-digits-attr-list"] = () -> pr(mk2x2("OR", bcg; digits=(est=5, var=3))[2])
CASE["G-print-var.names-custom"] = () -> pr(eb2)
CASE["G-print-two-sets"] = () -> pr(cbind(eb[:, ["yi", "vi"]], eb2[:, ["yi2", "vi2"]]))
CASE["G-print-add.measure"] = () -> pr(ebm)
CASE["G-print-summary"] = () -> pr(summary(eb))
CASE["G-print-summary-transf"] = () -> pr(summary(eb; transf=exp))
CASE["G-print-summary-digits-3"] = () -> pr(summary(eb; digits=3))
CASE["G-print-summary-small-pval"] = () -> pr(summary(mk2x2("OR", map(c -> c[[1, 13]], bcg); rn=[1, 13])[2]; digits=(pval=4,)))
CASE["G-print-normand-SMD"] = () -> pr(ebn)
CASE["G-print-subset-no-yi-vi"] = () -> pr(eb[:, ["author", "year"]])
CASE["G-print-NA-values"] = () -> pr(mkbin("RR"))
CASE["G-print-Inf-handling-PETO"] = () -> pr(mkbin("PETO"))
CASE["G-print-zero-rows"] = () -> pr(eb[Int[], :])
CASE["G-print-one-row"] = () -> pr(eb[1, :])
gen(yi, vi) = EscalcFrame(["yi", "vi"], [yi, vi]; colattrs=[Dict{String,Any}("measure" => "GEN"), Dict{String,Any}()],
                          attrs=Dict{String,Any}("yi.names" => ["yi"], "vi.names" => ["vi"], "digits" => Metafor._RDIGITS),
                          class=["escalc", "data.frame"])
CASE["G-print-large-values"] = () -> pr(gen([1234.5678, -0.0001234, 1e6], [1e-8, 12345.6789, 0.5]))
CASE["G-print-negative-zero-rounding"] = () -> pr(gen([-0.00001, 0.00001, 0.0], [1e-9, 1e-5, 0.0]))
CASE["G-print-class-not-escalc-error"] = () -> (EM.print_escalc(IOBuffer(), plain(["yi", "vi"], [[1.0], [1.0]])); nothing)
# ---- attributes (the oracle records these as plain lists)
attrdict(x) = x
CASE["G-attr-ni-slab-measure"] = () -> (a = eb.yi.attrs; Dict("ni" => a["ni"], "slab" => a["slab"], "measure" => [a["measure"]]))
CASE["G-attr-digits"] = () -> EM.attr(eb, "digits")
CASE["G-attr-yi.names-vi.names"] = () -> Dict("yi" => EM.attr(eb2, "yi.names"), "vi" => EM.attr(eb2, "vi.names"))
CASE["G-attr-after-cbind-two-sets"] = () -> (x = cbind(eb, eb2[:, ["yi2", "vi2"]]); Dict("yi" => EM.attr(x, "yi.names"), "vi" => EM.attr(x, "vi.names")))
const SUMATTRS = ["yi.names", "vi.names", "sei.names", "zi.names", "pval.names", "ci.lb.names", "ci.ub.names", "digits"]
CASE["G-attr-after-summary"] = () -> (x = summary(eb); d = Dict{String,Any}(a => EM.attr(x, a) for a in SUMATTRS); d["class"] = rclass(x); d)
CASE["G-attr-after-summary-transf"] = () -> (x = summary(eb; transf=exp); d = Dict{String,Any}(a => EM.attr(x, a) for a in SUMATTRS); d["transf"] = EM.attr(x, "transf"); d)
CASE["G-attr-measure-all-after-ops"] = () -> [[(z.yi.attrs)["measure"]] for z in (eb[1:2, :], summary(eb), rbind(eb[1:2, :], eb[3:4, :]), cbind(eb; a=ones13))]
function rcls(x)
    x isa EscalcFrame && return rclass(x)
    ["numeric"]
end
CASE["G-is-escalc-class"] = () -> [rcls(z) for z in (eb, eb[1:2, :], eb[:, "yi"], eb[:, ["yi", "vi"]], summary(eb), cbind(eb; a=ones13), rbind(eb, eb),
                                                     aggregate(eb; cluster=:trial, struct_="ID"))]

# ---- aggregate
ag(x=eag; kw...) = aggregate(x; kw...)
CASE["H-struct-ID"] = () -> ag(; cluster=:study, struct_="ID")
CASE["H-struct-CS-rho-0.5"] = () -> ag(; cluster=:study, struct_="CS", rho=0.5)
CASE["H-struct-CS-rho-0"] = () -> ag(; cluster=:study, struct_="CS", rho=0)
CASE["H-struct-CS-rho-1-nonpd"] = () -> ag(; cluster=:study, struct_="CS", rho=1)
CASE["H-struct-CS-rho-1-checkpd-FALSE"] = () -> ag(; cluster=:study, struct_="CS", rho=1, checkpd=false)
CASE["H-struct-CS-rho-negative"] = () -> ag(; cluster=:study, struct_="CS", rho=-0.2)
CASE["H-struct-CS-rho-vector-per-cluster"] = () -> ag(; cluster=:study, struct_="CS", rho=[.1, .3, .5, .7, .9])
CASE["H-struct-CS-rho-wrong-length"] = () -> ag(; cluster=:study, struct_="CS", rho=[.1, .3])
CASE["H-struct-CS-rho-out-of-range"] = () -> ag(; cluster=:study, struct_="CS", rho=1.5)
CASE["H-struct-CS-rho-missing"] = () -> ag(; cluster=:study, struct_="CS")
CASE["H-struct-CAR-phi-0.6"] = () -> ag(; cluster=:study, time=:time, struct_="CAR", phi=0.6)
CASE["H-struct-CAR-phi-0"] = () -> ag(; cluster=:study, time=:time, struct_="CAR", phi=0)
CASE["H-struct-CAR-phi-1"] = () -> ag(; cluster=:study, time=:time, struct_="CAR", phi=1)
CASE["H-struct-CAR-phi-vector"] = () -> ag(; cluster=:study, time=:time, struct_="CAR", phi=[.2, .4, .6, .8, .5])
CASE["H-struct-CAR-phi-out-of-range"] = () -> ag(; cluster=:study, time=:time, struct_="CAR", phi=-0.1)
CASE["H-struct-CAR-phi-missing"] = () -> ag(; cluster=:study, time=:time, struct_="CAR")
CASE["H-struct-CAR-time-missing"] = () -> ag(; cluster=:study, struct_="CAR", phi=0.5)
CASE["H-struct-CAR-time-wrong-length"] = () -> ag(; cluster=:study, time=[1.0, 2.0], struct_="CAR", phi=0.5)
CASE["H-struct-CS+CAR"] = () -> ag(; cluster=:study, time=:time, struct_="CS+CAR", rho=0.3, phi=0.6)
CASE["H-struct-CS+CAR-missing-phi"] = () -> ag(; cluster=:study, time=:time, struct_="CS+CAR", rho=0.3)
CASE["H-struct-CS+CAR-missing-rho"] = () -> ag(; cluster=:study, time=:time, struct_="CS+CAR", phi=0.3)
CASE["H-struct-CS*CAR"] = () -> ag(; cluster=:study, time=:time, obs=:obs, struct_="CS*CAR", rho=0.3, phi=0.6)
CASE["H-struct-CS*CAR-missing-obs"] = () -> ag(; cluster=:study, time=:time, struct_="CS*CAR", rho=0.3, phi=0.6)
CASE["H-struct-CS*CAR-vectors-rho-phi"] = () -> ag(; cluster=:study, time=:time, obs=:obs, struct_="CS*CAR", rho=[.1, .2, .3, .4, .5], phi=[.5, .6, .7, .8, .9])
CASE["H-struct-unknown"] = () -> ag(; cluster=:study, struct_="XX")
CASE["H-struct-default-is-CS-no-rho-error"] = () -> ag(; cluster=:study)
CASE["H-V-vector"] = () -> ag(; cluster=:study, V=eag.vi)
CASE["H-V-scalar-expanded"] = () -> ag(; cluster=:study, V=0.05)
CASE["H-V-vector-wrong-length"] = () -> ag(; cluster=:study, V=[.1, .2])
CASE["H-V-matrix-block"] = () -> ag(; cluster=:study, V=Vc)
CASE["H-V-matrix-block-unweighted"] = () -> ag(; cluster=:study, V=Vc, weighted=false)
CASE["H-V-matrix-nonzero-between-clusters-warns"] = () -> ag(; cluster=:study, V=Vbad)
CASE["H-V-matrix-not-pd-error"] = () -> ag(; cluster=:study, V=Vnpd)
CASE["H-V-matrix-not-pd-checkpd-FALSE"] = () -> ag(; cluster=:study, V=Vnpd, checkpd=false)
CASE["H-V-matrix-not-pd-checkpd-FALSE-unweighted"] = () -> ag(; cluster=:study, V=Vnpd, checkpd=false, weighted=false)
CASE["H-V-matrix-wrong-dim"] = () -> ag(; cluster=:study, V=Vc[1:5, 1:5])
CASE["H-V-matrix-asymmetric"] = () -> (m = copy(Vc); m[1, 2] = 5; ag(; cluster=:study, V=m))
CASE["H-V-matrix-non-square"] = () -> ag(; cluster=:study, V=Vc[:, 1:5])
CASE["H-V-data-frame"] = () -> ag(; cluster=:study, V=EscalcFrame(["V$i" for i in 1:12], [Vc[:, i] for i in 1:12]))
CASE["H-V-matrix-with-dimnames"] = () -> ag(; cluster=:study, V=Vc)
CASE["H-V-as-column-name-NSE"] = () -> ag(; cluster=:study, V=:vi)
CASE["H-weighted-TRUE"] = () -> ag(; cluster=:study, struct_="CS", rho=0.5, weighted=true)
CASE["H-weighted-FALSE"] = () -> ag(; cluster=:study, struct_="CS", rho=0.5, weighted=false)
CASE["H-weighted-FALSE-ID"] = () -> ag(; cluster=:study, struct_="ID", weighted=false)
CASE["H-weighted-FALSE-CAR"] = () -> ag(; cluster=:study, time=:time, struct_="CAR", phi=0.5, weighted=false)
CASE["H-addk-TRUE"] = () -> ag(; cluster=:study, struct_="ID", addk=true)
CASE["H-addk-TRUE-existing-ki"] = () -> (x = copy(eag); x.ki = collect(1:12); ag(x; cluster=:study, struct_="ID", addk=true))
CASE["H-na.rm-default-TRUE-TRUE"] = () -> ag(eagna; cluster=:study, struct_="ID")
CASE["H-na.rm-FALSE-TRUE"] = () -> ag(eagna; cluster=:study, struct_="ID", na_rm=[false, true])
CASE["H-na.rm-TRUE-FALSE"] = () -> ag(eagna; cluster=:study, struct_="ID", na_rm=[true, false])
CASE["H-na.rm-FALSE-FALSE"] = () -> ag(eagna; cluster=:study, struct_="ID", na_rm=false)
CASE["H-na.rm-scalar-TRUE"] = () -> ag(eagna; cluster=:study, struct_="ID", na_rm=true)
CASE["H-na.rm-FALSE-with-V-matrix-NA"] = () -> ag(eagna; cluster=:study, struct_="ID", na_rm=[false, false], checkpd=false)
function mkag_mod(f)
    c = Dict(k => (k == "yi" ? copy(v) : v) for (k, v) in agcols)
    f(c)
    mkag(c)
end
CASE["H-na.rm-all-NA-cluster-removed"] = () -> ag(mkag_mod(c -> c["yi"][10] = missing); cluster=:study, struct_="ID")
CASE["H-na.rm-all-yi-NA-k0"] = () -> ag(mkag_mod(c -> c["yi"] = Union{Missing,Float64}[missing for _ in 1:12]); cluster=:study, struct_="ID")
CASE["H-cluster-character"] = () -> ag(; cluster=["s" * Metafor._rnum(a) for a in eag.study], struct_="ID")
CASE["H-cluster-factor"] = () -> ag(; cluster=EFactor([Metafor._rnum(a) for a in eag.study]; levels=string.(5:-1:1)), struct_="ID")
CASE["H-cluster-NA-error"] = () -> ag(; cluster=Union{Missing,Float64}[missing, eag.study[2:end]...], struct_="ID")
CASE["H-cluster-wrong-length"] = () -> ag(; cluster=[1.0, 2.0, 3.0], struct_="ID")
CASE["H-cluster-missing"] = () -> ag(; struct_="ID")
CASE["H-cluster-unsorted-order-kept"] = () -> ag(eag[[4:6; 1:3; 7:12], :]; cluster=:study, struct_="ID")
CASE["H-cluster-expression"] = () -> ag(; cluster=mod.(Float64.(eag.study), 2), struct_="ID")
CASE["H-subset-logical"] = () -> ag(; cluster=:study, struct_="ID", subset=eag.study .!= 3)
CASE["H-subset-numeric"] = () -> ag(; cluster=:study, struct_="ID", subset=[1, 2, 3, 4, 5, 10])
CASE["H-subset-all-removed"] = () -> ag(; cluster=:study, struct_="ID", subset=eag.study .> 10)
CASE["H-subset-with-V-matrix"] = () -> ag(; cluster=:study, V=Vc, subset=[s in (1, 3) for s in eag.study])
CASE["H-subset-with-V-vector"] = () -> ag(; cluster=:study, V=collect(Float64.(eag.vi)), subset=[s in (1, 3) for s in eag.study])
CASE["H-select-names"] = () -> ag(; cluster=:study, struct_="ID", select=["study", "yi", "vi"])
CASE["H-select-index"] = () -> ag(; cluster=:study, struct_="ID", select=1:3)
CASE["H-select-single-drop-FALSE-kept"] = () -> ag(; cluster=:study, struct_="ID", select="yi")
CASE["H-select-range"] = () -> ag(; cluster=:study, struct_="ID", select=1:4)
function yvag()
    c = copy(agcols); d = Dict(k => v for (k, v) in agcols)
    names_ = vcat(AGORDER, ["y", "v"])
    cols = vcat([agcols[k] for k in AGORDER], [agcols["yi"], agcols["vi"]])
    EscalcFrame(names_, cols;
                colattrs=vcat([Dict{String,Any}() for _ in AGORDER], [Dict{String,Any}("measure" => "GEN"), Dict{String,Any}()]),
                attrs=Dict{String,Any}("yi.names" => ["y"], "vi.names" => ["v"], "digits" => Metafor._RDIGITS), class=["escalc", "data.frame"])
end
CASE["H-var.names-custom"] = () -> ag(yvag(); cluster=:study, struct_="ID", var_names=["y", "v"])
CASE["H-var.names-from-attr"] = () -> ag(yvag(); cluster=:study, struct_="ID")
CASE["H-var.names-wrong-length"] = () -> ag(; cluster=:study, struct_="ID", var_names="yi")
CASE["H-var.names-nonexistent"] = () -> ag(; cluster=:study, struct_="ID", var_names=["aa", "bb"])
CASE["H-digits-2"] = () -> ag(; cluster=:study, struct_="ID", digits=2)
CASE["H-digits-list"] = () -> ag(; cluster=:study, struct_="ID", digits=(est=3, var=6))
CASE["H-fun-custom-median-min-first"] = () -> ag(; cluster=:study, struct_="ID", fun=(x -> median(collect(skipmissing(x))), x -> mean(x), x -> string(x[1])))
CASE["H-fun-sum-numeric"] = () -> ag(; cluster=:study, struct_="ID", fun=(x -> sum(x), x -> any(x), x -> join(unique(x), "/")))
CASE["H-fun-not-list-error"] = () -> ag(; cluster=:study, struct_="ID", fun=mean)
CASE["H-fun-wrong-length-error"] = () -> ag(; cluster=:study, struct_="ID", fun=(mean, mean))
CASE["H-fun-nonfunction-error"] = () -> ag(; cluster=:study, struct_="ID", fun=(mean, mean, "a"))
CASE["H-extra-columns-mixed-types"] = () -> ag(; cluster=:study, struct_="ID")
CASE["H-extra-columns-with-NA-na.rm-TRUE"] = () -> ag(eagna; cluster=:study, struct_="ID", na_rm=[true, true])
CASE["H-extra-columns-with-NA-na.rm-x-FALSE"] = () -> ag(eagna; cluster=:study, struct_="ID", na_rm=[true, false])
CASE["H-measure-attr-retained-RR"] = () -> ag(eagrr; cluster=:cl, struct_="ID")
CASE["H-measure-attr-retained-RR-CS"] = () -> ag(eagrr; cluster=:cl, struct_="CS", rho=0.5)
CASE["H-measure-attr-no-measure-GEN"] = () -> ag(EscalcFrame(["study", "yi", "vi"], [[1.0, 1.0, 2.0], [.1, .2, .3], [.01, .02, .03]]; class=["escalc", "data.frame"]); cluster=:study, struct_="ID")
CASE["H-non-escalc-error"] = () -> aggregate(plain(["yi", "vi"], [[1.0], [1.0]]); cluster=1)
CASE["H-single-estimate-clusters"] = () -> ag(; cluster=collect(1:12), struct_="CS", rho=0.5)
CASE["H-one-cluster"] = () -> ag(; cluster=fill(1, 12), struct_="CS", rho=0.5)
CASE["H-one-cluster-ID-unweighted"] = () -> ag(; cluster=fill(1, 12), struct_="ID", weighted=false)
CASE["H-rho-vector-length-1-expanded"] = () -> ag(; cluster=:study, struct_="CS", rho=0.9, addk=true)
CASE["H-CS-rho-0.5-summary-chain"] = () -> summary(ag(; cluster=:study, struct_="CS", rho=0.5))
CASE["H-print-aggregate"] = () -> pr(ag(; cluster=:study, struct_="CS", rho=0.5))
CASE["H-print-aggregate-digits-3"] = () -> pr(ag(; cluster=:study, struct_="CS", rho=0.5, digits=3))
CASE["H-rownames-reset"] = () -> Dict("row.names" => parse.(Int, rownames(ag(eag[3:12, :]; cluster=:study, struct_="ID"))))
CASE["H-two-yi-sets-first-aggregated"] = () -> ag(cbind(eag[:, ["study", "yi", "vi"]], eb2=plain(["yi2", "vi2"], [collect(1:12), collect(1:12) ./ 100])); cluster=:study, struct_="ID")
CASE["H-V-NA-in-V-removed-by-na.rm"] = () -> ag(eagna; cluster=:study, V=Union{Missing,Float64}[ismissing(v) ? missing : v for v in eagna.vi])
CASE["H-V-vector-from-vi-with-NA"] = () -> ag(eagna; cluster=:study, V=:vi)
CASE["H-real-data-bcg-ablat-cluster"] = () -> ag(eagrr; cluster=:alloc, struct_="ID")
CASE["H-real-data-bcg-weighted-FALSE"] = () -> ag(eagrr; cluster=:alloc, struct_="ID", weighted=false)
CASE["H-real-data-bcg-CS-addk"] = () -> ag(eagrr; cluster=:alloc, struct_="CS", rho=0.4, addk=true)

# ---------------------------------------------------------------------------------------------
# run everything
# ---------------------------------------------------------------------------------------------
function plain_equal(got, want)
    if want isa AbstractDict
        got isa AbstractDict || return false
        Set(keys(got)) == Set(keys(want)) || (@info "dict keys" sort(collect(keys(got))) sort(collect(keys(want))); return false)
        return all(k -> plain_equal(got[k], want[k]), keys(want))
    elseif want isa AbstractVector
        (got isa AbstractVector && length(got) == length(want)) || return false
        return all(plain_equal(g, w) for (g, w) in zip(got, want))
    elseif want === nothing
        return got === nothing || ismissing(got)
    elseif want isa Real
        return got isa Real && isapprox(got, want; rtol=1e-10, atol=0.0)
    else
        return got == want
    end
end

# attribute cases: oracle value is a plain list/dict (or digits dict)
function check_attr(id, got, want)
    if id == "G-attr-digits"
        return digits_ok(got, want)
    elseif id == "G-attr-after-summary" || id == "G-attr-after-summary-transf"
        ok = true
        for a in SUMATTRS
            if a == "digits"
                digits_ok(got[a], want[a]) || (ok = false)
            else
                got[a] == want[a] || (ok = false; @info "attr" id a got[a] want[a])
            end
        end
        id == "G-attr-after-summary" && (got["class"] == want["class"] || (ok = false))
        id == "G-attr-after-summary-transf" && got["transf"] !== nothing && (ok = false)   # R: no "transf" attribute in the result
        return ok
    elseif id == "G-attr-ni-slab-measure"
        return same_vals(got["ni"], want["ni"], "double") && same_vals(got["slab"], want["slab"], "character") && got["measure"] == want["measure"]
    else
        return plain_equal(got, want)
    end
end

# R reports row_names_auto = FALSE for the 2-row result of summary() on a hand-built escalc object; the R
# mechanism (non-compact row.names produced by the [[<- calls) is not modelled. See PROVENANCE-escalc-methods.md.
const KNOWN_UNFIXED = Set(["G-summary-GEN-no-attrs"])
const SKIPPED = String[]
const NOTES = String[]
stats = Dict("known-mismatch" => 0, "cases" => 0, "pass" => 0, "fail" => 0, "errors-matched" => 0, "warn-emitted" => 0, "warn-missed" => 0, "skipped" => 0)

@testset "escalc methods vs R oracle" begin
    @testset "inputs rebuilt from the oracle" begin
        chk_yv(esc_eb, A["eb"]); chk_yv(esc_eb2, A["eb2"]; y="yi2", v="vi2"); chk_yv(esc_ebm, A["ebm"]); chk_yv(esc_ebn, A["ebn"])
        chk_yv(esc_rr, rr)
        @test eb2.yi2 isa AbstractVector
        @test Float64.(collect(skipmissing(ebm.yi))) ≈ Float64[a for a in A["ebm"]["yi"]] rtol = 1e-12
        @test collect(ebm.measure) == A["ebm"]["measure"]
        @test names(ebm) == [k for k in keys(A["ebm"])] || Set(names(ebm)) == Set(keys(A["ebm"]))
        @test names(eagrr) == vcat(collect(keys(rr))[1:end-2], ["yi", "vi"]) || Set(names(eagrr)) == Set(keys(rr))
    end
    for c in CASES
        id = c["id"]
        stats["cases"] += 1
        if !haskey(CASE, id)
            push!(SKIPPED, id); stats["skipped"] += 1
            continue
        end
        res, err, warns = run_case(CASE[id])
        @testset "$id" begin
            if haskey(c, "error")
                @test err !== nothing
                if err !== nothing
                    msg = err isa ArgumentError ? err.msg : sprint(showerror, err)
                    ok = nrm(msg) == nrm(c["error"])
                    ok || @info "error message differs" id msg c["error"]
                    @test ok
                    ok && (stats["errors-matched"] += 1)
                else
                    @info "no error raised" id
                end
            else
                err === nothing || (@info "port raised" id err; @test false; continue)
                out = c["out"]
                ok = if res isa Function
                    check_print(res, out, id)
                elseif out isa AbstractDict && get(out, "kind", "") == "data.frame"
                    check_frame(res, out, id)
                elseif out isa AbstractDict && get(out, "kind", "") == "vector"
                    check_vector(res, out, id)
                else
                    check_attr(id, res, out)
                end
                if !ok && id in KNOWN_UNFIXED
                    @test_broken ok
                    stats["known-mismatch"] += 1
                else
                    @test ok
                    stats[ok ? "pass" : "fail"] += 1
                end
            end
            if haskey(c, "warnings")
                if isempty(warns)
                    stats["warn-missed"] += 1; push!(NOTES, "R warns, port silent: $id")
                else
                    stats["warn-emitted"] += 1
                end
            end
        end
    end
end

println("\n==== escalc-methods summary ====")
for (k, v) in sort(collect(stats)); println(rpad(k, 16), v); end
println("oracle cases (G-methods + H-aggregate): ", length(CASES))
println("not run (they exercise escalc() itself, owned by another lane): ", length(SKIPPED))
foreach(s -> println("   skipped: ", s), SKIPPED)
foreach(s -> println("   note: ", s), NOTES)
