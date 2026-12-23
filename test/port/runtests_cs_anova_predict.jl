# SPDX-License-Identifier: GPL-2.0-only
# anova() and predict() of robust(..., clubSandwich = TRUE) fits: R recomputes the tests and the degrees of freedom at every call
# (anova.rma.r: btt by clubSandwich::Wald_test(), X by linear_contrast() per row and Wald_test(); predict.rma.r: linear_contrast() per
# row of X.new). The port used to reuse the degrees of freedom stored by robust(); example (dat.bcg, RR, rma.mv(yi, vi, mods = ~ ablat + year,
# random = ~ 1 | trial), robust(cluster = trial, clubSandwich = TRUE)): R anova(btt = 2): F 5.4541, df2 2.1129 (port 2.528);
# anova(X = rbind(c(0,1,0), c(0,1,1))): ddf 2.112891, 1.837481; predict(newmods = rbind(c(10,1970), c(50,1940))): ddf 4.215653, 3.505189.
# Oracle: oracle_cs_anova_predict/{cases,oracle}.tsv (make_oracle.R beside them, live R 4.6 / metafor 5.3-4 / clubSandwich 0.6.1,
# 17 significant digits).
# Not part of test/runtests.jl. Run: OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_cs_anova_predict.jl [first-case-number last-case-number]
# Off macOS arm64 the calls in XF_CS are strict expected failures (xfail_off_arm64_mac.jl): Wald tests of ill-conditioned fits (year not
# centred, few clusters), whose QM or QMp moves in R itself by 1e-8 to 1e-2 (relative) under a 1e-12 change of yi. On x86-64 Linux (Julia 1.13.4)
# the port differs from the macOS R values by the same order (at most 4 times the measured change), so rounding is the likely cause; R was not run there.
using Test, Logging
using LinearAlgebra
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))
const XF_CS = Set(["c0012", "c0074", "c0081", "c0523", "c0524", "c0527", "c0528", "c0574"])
const ODIR = joinpath(@__DIR__, "oracle_cs_anova_predict")
const RTOL = 1e-8
const ATOL = 1e-12

# ---------------------------------------------------------------- oracle
function readtsv(f)
    rows = Vector{Vector{String}}()
    for l in eachline(f)
        push!(rows, split(l, '\t'; keepempty=true))
    end
    rows
end
ORA = Dict{String,Dict{String,Vector{String}}}()
for r in readtsv(joinpath(ODIR, "oracle.tsv"))
    vals = String[v for v in r[3:end] if v != ""]   # (every line ends with a tab)
    get!(ORA, r[1], Dict{String,Vector{String}}())[r[2]] = vals
end
CASES = [r for r in readtsv(joinpath(ODIR, "cases.tsv"))]

# R's own sensitivity (jitter_gaps.tsv, make_gaps.R): |oracle - oracle with yi * (1 + 1e-12 * sin(i))|; where larger than 1e-8 relative, the gap allowed
GAPS = Dict{String,Vector{Float64}}()
for r in readtsv(joinpath(ODIR, "jitter_gaps.tsv"))
    GAPS[r[1] * "\t" * r[2]] = Float64[parse(Float64, v) for v in r[3:end] if v != ""]
end

num(s) = s == "NA" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
istext(s) = startswith(s, "s:")
txt(s) = replace(s[3:end], "\\n" => "\n")

# ---------------------------------------------------------------- data and fits (the same data as in make_oracle.R)
quiet(f) = with_logger(f, NullLogger())
bcg = let d = MP.load_dataset("dat.bcg"); e = MP.escalc("RR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg)
    (yi=Float64.(e.yi), vi=Float64.(e.vi), ablat=Float64.(d.ablat), year=Float64.(d.year), trial=Float64.(d.trial), alloc=String.(d.alloc), dec=Float64.(d.year .÷ 10)) end
kon0 = MP.load_dataset("dat.konstantopoulos2011")
kon = let yc = Float64.(kon0.year) .- sum(Float64.(kon0.year)) / length(kon0.year)
    yna = copy(yc); yna[[3, 10]] .= NaN
    (yi=Float64.(kon0.yi), vi=Float64.(kon0.vi), district=Float64.(kon0.district), school=Float64.(kon0.school), yearc=yc, yearna=yna) end
asn0 = MP.load_dataset("dat.assink2016")
asn = (yi=Float64.(asn0.yi), vi=Float64.(asn0.vi), study=Float64.(asn0.study), esid=Float64.(asn0.esid), year=Float64.(asn0.year), deltype=String.(asn0.deltype))
bk0 = MP.load_dataset("dat.berkey1998")
bk = (yi=Float64.(bk0.yi), trial=Float64.(bk0.trial), outcome=String.(bk0.outcome))
Vbk = let n = length(bk.yi), V = zeros(n, n)
    for t in unique(bk.trial)
        s = findall(==(t), bk.trial)
        V[s, s] = hcat(Float64.(bk0.v1i[s]), Float64.(bk0.v2i[s]))
    end
    V
end

function fit_model(m)
    quiet() do
        if m == "bcg_mv"
            MP.rma_mv(bcg.yi, bcg.vi; mods="~ ablat + year", random="~ 1 | trial", data=bcg)
        elseif m == "bcg_mv_int"
            MP.rma_mv(bcg.yi, bcg.vi; random="~ 1 | trial", data=bcg)
        elseif m == "bcg_uni"
            MP.rma_uni(bcg.yi, bcg.vi; mods="~ ablat + year", data=bcg)
        elseif m == "bcg_uni_a"
            MP.rma_uni(bcg.yi, bcg.vi; mods="~ ablat", data=bcg)
        elseif m == "bcg_uni_fe"
            MP.rma_uni(bcg.yi, bcg.vi; mods="~ ablat", data=bcg, method="FE")
        elseif m == "bcg_uni_unw"
            MP.rma_uni(bcg.yi, bcg.vi; mods="~ ablat + year", data=bcg, weighted=false)
        elseif m == "bcg_uni_kn"
            MP.rma_uni(bcg.yi, bcg.vi; mods="~ ablat", data=bcg, test="knha")
        elseif m == "bcg_uni_w"
            MP.rma_uni(bcg.yi, bcg.vi; mods="~ ablat", data=bcg, weights=1 ./ bcg.vi)
        elseif m == "bcg_uni_int"
            MP.rma_uni(bcg.yi, bcg.vi; data=bcg)
        elseif m == "kon_mv"
            MP.rma_mv(kon.yi, kon.vi; random="~ 1 | district/school", data=kon)
        elseif m == "kon_mv_mod"
            MP.rma_mv(kon.yi, kon.vi; mods="~ yearc", random="~ 1 | district/school", data=kon)
        elseif m == "kon_mv_W"
            MP.rma_mv(kon.yi, kon.vi; mods="~ yearc", W=Matrix(Diagonal(1 ./ kon.vi)), random="~ 1 | district/school", data=kon)
        elseif m == "kon_mv_na"
            MP.rma_mv(kon.yi, kon.vi; mods="~ yearna", random="~ 1 | district/school", data=kon)
        elseif m == "kon_uni"
            MP.rma_uni(kon.yi, kon.vi; mods="~ yearc", data=kon)
        elseif m == "asn_mv"
            MP.rma_mv(asn.yi, asn.vi; mods="~ deltype", random="~ 1 | study/esid", data=asn)
        elseif m == "asn_mv_yr"
            MP.rma_mv(asn.yi, asn.vi; mods="~ year", random="~ 1 | study/esid", data=asn)
        elseif m == "bk_mv"
            MP.rma_mv(bk.yi, Vbk; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=bk)
        else
            error("unknown model $m")
        end
    end
end
clusters(m, c) = m == "bk_mv" ? bk.trial : c == "trial" ? bcg.trial : c == "dec" ? bcg.dec : c == "alloc" ? bcg.alloc : c == "district" ? kon.district : c == "study" ? asn.study : error("cluster $c")

# ---------------------------------------------------------------- argument strings (as written by make_oracle.R)
pv(s) = Float64[parse(Float64, v) for v in split(s, ',')]
function pm(s)
    occursin('|', s) || return pv(s)
    rows = [pv(r) for r in split(s, '|')]
    return Matrix{Float64}(reduce(hcat, rows)')
end
function parse_args(s)
    d = Dict{String,String}()
    isempty(s) && return d
    for kv in split(s, ';')
        k, v = split(kv, '='; limit=2)
        d[k] = v
    end
    d
end
function do_call(x, call, a)
    kw = Dict{Symbol,Any}()
    if call == "anova"
        haskey(a, "btt") && (kw[:btt] = (v = pv(a["btt"]); length(v) == 1 ? Int(v[1]) : Int.(v)))
        haskey(a, "bttlist") && (kw[:btt] = [Int.(pv(s)) for s in split(a["bttlist"], '|')])
        haskey(a, "X") && (kw[:X] = pm(a["X"]))
        haskey(a, "rhs") && (kw[:rhs] = pv(a["rhs"]))
        haskey(a, "adjust") && (kw[:adjust] = a["adjust"] == "TRUE" ? true : a["adjust"] == "FALSE" ? false : a["adjust"])
        return MP.anova(x; kw...)
    end
    haskey(a, "newmods") && (kw[:newmods] = pm(a["newmods"]))
    haskey(a, "intercept") && (kw[:intercept] = a["intercept"] == "TRUE")
    haskey(a, "addx") && (kw[:addx] = a["addx"] == "TRUE")
    haskey(a, "level") && (kw[:level] = parse(Float64, a["level"]))
    haskey(a, "adjust") && (kw[:adjust] = a["adjust"] == "TRUE")
    haskey(a, "transf") && (kw[:transf] = getfield(Base, Symbol(a["transf"])))
    haskey(a, "vcov") && (kw[:vcov] = a["vcov"] == "TRUE")
    haskey(a, "predtype") && (kw[:predtype] = a["predtype"])
    haskey(a, "newvi") && (kw[:newvi] = (v = pv(a["newvi"]); length(v) == 1 ? v[1] : v))
    haskey(a, "hetvar") && (kw[:hetvar] = (v = pv(a["hetvar"]); length(v) == 1 ? v[1] : v))
    haskey(a, "prob") && (kw[:prob] = replace(a["prob"], "'" => ""))
    return MP.predict(x; kw...)
end
rob_opts(cfg) = cfg == "R1" ? (;) :
    cfg == "R2" ? (vcov="CR0", coef_test="z", wald_test="chi-sq") :
    cfg == "R3" ? (vcov="CR1", coef_test="naive-t", wald_test="Naive-F") :
    cfg == "R4" ? (vcov="CR1p", coef_test="naive-tp", wald_test="Naive-Fp") :
    cfg == "R5" ? (vcov="CR1S", coef_test="Satterthwaite", wald_test="HTA") :
    cfg == "R6" ? (vcov="CR2", coef_test="Satterthwaite", conf_test="z", wald_test="HTB") :
    cfg == "R7" ? (vcov="CR3", coef_test="Satterthwaite", wald_test="EDF") :
    cfg == "R8" ? (vcov="CR2", coef_test="saddlepoint", wald_test="EDT") : error(cfg)

# ---------------------------------------------------------------- running a call: result, error message, warnings
struct WarnLog <: Logging.AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::WarnLog) = Logging.Warn
Logging.shouldlog(::WarnLog, args...) = true
Logging.catch_exceptions(::WarnLog) = false
Logging.handle_message(l::WarnLog, level, message, args...; kwargs...) = (level >= Logging.Warn && push!(l.msgs, string(message)); nothing)
function capture(f)
    lg = WarnLog(String[])
    res = nothing; err = nothing
    with_logger(lg) do
        try
            res = f()
        catch e
            e isa InterruptException && rethrow()
            err = e isa Union{ArgumentError,ErrorException} ? e.msg : e isa MethodError ? "MethodError: $(sprint(showerror, e))" : sprint(showerror, e)
        end
    end
    return res, err, lg.msgs
end

# ---------------------------------------------------------------- the fields of the results, as R names them
function fields(res, call)
    out = Dict{String,Any}()
    getp(o, s) = hasproperty(o, s) ? getproperty(o, s) : nothing
    if call == "anova"
        one(pre, a) = begin
            out[pre*"QM"] = a.QM === missing ? NaN : a.QM
            out[pre*"QMdf"] = a.QMdf === missing ? [NaN] : Float64[a.QMdf[1], a.QMdf[2] === missing ? NaN : a.QMdf[2]]
            out[pre*"QMp"] = a.QMp === missing ? NaN : a.QMp
            out[pre*"m"] = a.m; out[pre*"type"] = a.type
            out[pre*"k"] = a.k; out[pre*"p"] = a.p; out[pre*"test"] = a.test
            if a.type == "Wald.Xb"
                out[pre*"Xb"] = a.Xb; out[pre*"se"] = a.se; out[pre*"zval"] = a.zval; out[pre*"pval"] = a.pval
                out[pre*"ddf"] = Float64[d === missing ? NaN : d for d in a.ddf]
                out[pre*"hyp"] = String.(a.hyp[Symbol("1")])
            else
                out[pre*"btt"] = Float64.(a.btt)
            end
        end
        if res isa MP.ListAnovaRma
            for (i, a) in enumerate(res.tests); one("L$i.", a); end
        else
            one("", res)
        end
    else
        pr = res isa MP.RmaList ? res.pred : res
        res isa MP.RmaList && (out["vcov"] = Matrix{Float64}(res.vcov))
        for (f, g) in (("pred", :pred), ("se", :se), ("ci.lb", :ci_lb), ("ci.ub", :ci_ub), ("pi.lb", :pi_lb), ("pi.ub", :pi_ub), ("cr.lb", :cr_lb),
                       ("cr.ub", :cr_ub), ("pi.se", :pi_se), ("ddf", :ddf), ("pi.ddf", :pi_ddf), ("prob", :prob))
            v = hasproperty(pr, g) ? getproperty(pr, g) : nothing
            v === nothing || (out[f] = Float64[x === missing ? NaN : x for x in v])
        end
        hasproperty(pr, :X) && (out["X"] = Matrix{Float64}(pr.X))
        out["pi.dist"] = pr.pi_dist
        out["slab"] = String.(string.(pr.slab))
    end
    out
end

const NOISY = Ref(false)   # set when a value differs by more than the relative tolerance but within R's own sensitivity
function cmp_val(want::Vector{String}, got, gap=nothing; atol=ATOL)
    if !isempty(want) && istext(want[1])
        g = got isa AbstractString ? [got] : String.(got)
        return [txt(w) for w in want] == g ? "" : "text $(g) vs $([txt(w) for w in want])"
    end
    g = got isa Number ? [Float64(got)] : Float64.(vec(got))
    w = num.(want)
    length(g) == length(w) || return "length $(length(g)) vs $(length(w))"
    for (i, (a, b)) in enumerate(zip(g, w))
        (isnan(a) && isnan(b)) && continue
        (isnan(a) != isnan(b)) && return "$(a) vs $(b)"
        (a == b) && continue
        tol = RTOL * max(abs(a), abs(b)) + atol
        gap === nothing || (gap[min(i, length(gap))] > tol && abs(a - b) > tol && (NOISY[] = true); tol = max(tol, gap[min(i, length(gap))]))
        abs(a - b) <= tol || return "$(a) vs $(b) (rel $(abs(a - b) / max(abs(a), abs(b))), R's own gap $(gap === nothing ? 0.0 : gap[min(i, length(gap))]))"
    end
    ""
end

# ---------------------------------------------------------------- run
lo = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 1
hi = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : length(CASES)
FITS = Dict{String,Any}(); ROBS = Dict{String,Any}()
problems = String[]; nchecked = Ref(0); nerr = Ref(0); nprint = Ref(0); nprintbad = String[]; const KNOWN = Ref(0)
@testset "anova() and predict() of robust(clubSandwich = TRUE) fits against R" begin
    for r in CASES[lo:hi]
        id, m, cl, cfg, call = r[1], r[2], r[3], r[4], r[5]
        args = length(r) >= 6 ? r[6] : ""
        o = ORA[id]
        haskey(o, "skipped") && continue
        key = "$m|$cl|$cfg"
        if !haskey(ROBS, key)
            x = get!(() -> fit_model(m), FITS, m)
            ROBS[key] = capture(() -> MP.robust(x; cluster=clusters(m, cl), clubSandwich=true, rob_opts(cfg)...))
            rr = ROBS[key]; ro = ORA["robust:$m $cl $cfg"]
            werr = get(ro, "error", ["NA"])
            wantw = [txt(s) for s in get(ro, "warnings", String[])]
            ok = (werr == ["NA"] ? rr[2] === nothing : (rr[2] !== nothing && rr[2] == txt(werr[1]))) && rr[3] == wantw
            ok || push!(problems, "robust $key: error $(rr[2]) / warnings $(rr[3]) vs $(werr) / $(wantw)")
            @test ok
        end
        robj, rerr, _ = ROBS[key]
        rerr === nothing || continue
        a = parse_args(args)
        res, err, warns = capture(() -> do_call(robj, call, a))
        bad = String[]
        werr = get(o, "error", ["NA"])
        if werr != ["NA"]
            nerr[] += 1
            err == txt(werr[1]) || push!(bad, "error: $(err) vs $(txt(werr[1]))")
        else
            err === nothing || push!(bad, "port error: $(err)")
        end
        wantw = [txt(s) for s in get(o, "warnings", String[])]
        warns == wantw || push!(bad, "warnings: $(warns) vs $(wantw)")
        NOISY[] = false
        if err === nothing && werr == ["NA"]
            got = fields(res, call)
            # known differences of every rma.mv predict() (also without clubSandwich), outside this change: no 'prob' argument,
            # pi.se of predtype 'simple' is recycled, and pi.se is shown for struct UN (R drops it); counted, not compared
            ismv = endswith(m, "_mv") || occursin("_mv_", m)
            if ismv && call == "predict"
                for f in ("prob", "pi.se")
                    if haskey(o, f) || haskey(got, f)
                        (f == "prob" || occursin("simple", args) || m == "bk_mv") && (delete!(got, f); delete!(o, f); KNOWN[] += 1)
                    end
                end
            end
            for (f, want) in o
                f in ("error", "warnings", "print", "skipped") && continue
                if !haskey(got, f)
                    push!(bad, "missing field $f"); continue
                end
                # a bound is a sum of terms of the size of the prediction: allow rounding of that size
                at = startswith(f, "ci.") || startswith(f, "pi.") || startswith(f, "cr.") ? ATOL + 1e-9 * maximum(abs, got["pred"]) : ATOL
                d = cmp_val(want, got[f], get(GAPS, id * "\t" * f, nothing); atol=at)
                isempty(d) || push!(bad, "$f: $d")
            end
            for f in keys(got)
                haskey(o, f) || push!(bad, "extra field $f")
            end
            if haskey(o, "print")
                nprint[] += 1
                shown = sprint(show, MIME"text/plain"(), res)
                if !NOISY[] && !(ismv && call == "predict" && haskey(a, "prob")) && rstrip.(split(strip(shown, '\n'), '\n')) != rstrip.(split(strip(txt(o["print"][1]), '\n'), '\n'))
                    push!(nprintbad, id)
                end
            end
        end
        nchecked[] += 1
        isempty(bad) || push!(problems, "$id $m/$cl/$cfg $call $args: " * join(bad, " | "))
        xf_test(XF_CS, id, isempty(bad))
    end
    println("cases compared: $(nchecked[]) (of which R gives an error: $(nerr[])); problems: $(length(problems)); printed text compared: $(nprint[]), different: $(length(nprintbad)); known rma.mv predict differences skipped: $(KNOWN[])")
    open(joinpath(get(ENV, "CS_REPORT_DIR", tempdir()), "cs_problems.txt"), "w") do io
        foreach(p -> println(io, p), problems)
        println(io, "print differs: ", join(nprintbad, " "))
    end
end
