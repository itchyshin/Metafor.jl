# SPDX-License-Identifier: GPL-2.0-only
# Four points found by a second independent check of the plot family, each against fresh R 5.3-4 output:
#   1. funnel() and plot() of rma.mh / rma.peto fits made with `subset` (these fits record no call; the positions of
#      their studies in the original data set are read from the fit)
#   2. forest(fonts=) with a family R's pdf device does not know, or one of its CID families: an ascent of 0.88 em
#   3. funnel() of a trim-and-fill result with filled-in studies of a fit made with `subset`: R's `pch` has x$k.all
#      entries and is read with a shorter logical index, which R recycles
#      (3b: how many studies R loses from funnel() of a trim-and-fill result with no study filled in; all are drawn here)
#   4. escalc("UCOR") on dat.cohen1981: equal to R in 19 of 20 studies; in the other one R's value comes from a
#      gsl::hyperg_2F1() result that is larger than the function can be (see POSSIBLE-R-ISSUES.md)
# Oracle: oracle_jlfix4/oracle-jlfix4.json (make_jlfix4.R; the inputs of all fits are stored in it).
# Tolerance: rtol 1e-10 (atol 1e-12) for every number and every argument R passes; strings, colours and labels exact.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix4.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix4", "oracle-jlfix4.json"))
quiet(f) = with_logger(f, NullLogger())
fl(v) = Float64[float(z) for z in (v isa AbstractVector ? v : [v])]
const RTOL = 1e-10
const ATOL = 1e-12
const KEYS = ("xlab", "ylab", "main", "x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v",
              "at", "side", "mat", "xlim", "ylim", "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text",
              "legend", "cex")
isna(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v)) || (v isa AbstractString && (v == "NA" || v == "NaN"))
flat(v) = v === nothing ? Any[nothing] : v isa Union{AbstractVector,Tuple,AbstractMatrix} ? Any[e for x in v for e in flat(x)] : Any[v]
rnum(u) = u == "Inf" ? Inf : u == "-Inf" ? -Inf : u

function cmp_val(r, p, rtol)
    if r isa AbstractDict && get(r, "thinned", false) == true      # the oracle kept 151 elements of a long vector, and its sum
        b = flat(p)
        length(b) == r["n"] || return (false, "length $(r["n"]) vs $(length(b))")
        all(z -> z isa Number, b) || return (false, "non-numbers in a long vector")
        abs(sum(Float64.(b)) - r["sum"]) <= 1e-9 * r["sumabs"] + 1e-9 || return (false, "sum of long vector: R=$(r["sum"]) jl=$(sum(Float64.(b)))")
        return cmp_val(r["v"], b[Int.(r["i"])], rtol)
    end
    a = flat(r); b = flat(p)
    a == Any[nothing] && return (all(isna, b) || isempty(b) || b == Any[nothing], "R NULL vs $(first(repr(b), 60))")
    length(a) == length(b) || return (false, "length $(length(a)) vs $(length(b))")
    for (i, (u, w)) in enumerate(zip(a, b))
        u = rnum(u)
        if u isa AbstractString
            m = match(r"^expression\(\"([^\"]*)\"\)$", u); m === nothing || (u = m.captures[1])
        end
        if isna(u) || isna(w)
            (isna(u) && isna(w)) || return (false, "NA mismatch at $i: R=$(repr(u)) jl=$(repr(w))")
        elseif u isa Number && !(u isa Bool) && w isa Number && !(w isa Bool)
            (isinf(u) || isinf(w)) && (u == w || return (false, "Inf mismatch at $i"); continue)
            abs(u - w) <= rtol * abs(u) + ATOL || return (false, "value at $i: R=$u jl=$w")
        elseif u isa Bool || w isa Bool
            (u isa Number && w isa Number && float(u) == float(w)) || return (false, "logical mismatch at $i: R=$u jl=$w")
        elseif u isa Number && w isa AbstractString && tryparse(Float64, w) !== nothing   # R passed numbers as labels (drawn with as.character)
            abs(u - parse(Float64, w)) <= 1e-13 * abs(u) || return (false, "numeric label at $i: R=$u jl=$(repr(w))")
        else
            string(u) == string(w) || return (false, "string at $i: R=$(repr(string(u))) jl=$(repr(string(w)))")
        end
    end
    (true, "")
end

# all mismatches between R's recorded calls and the calls recorded here; `skip` holds (call index, key) pairs and the
# names of returned columns that the caller checks itself
function compare_case(rcase, res, rtol; skip=())
    msgs = String[]
    rt = rcase["trace"]; pt_ = res.trace
    if length(rt) != length(pt_) || any(rt[i]["fn"] != pt_[i].fn for i in eachindex(rt))
        push!(msgs, "sequence of calls differs: R=" * join([t["fn"] for t in rt], ",") * " jl=" * join([t.fn for t in pt_], ","))
        return msgs
    end
    for (i, (rc, pc)) in enumerate(zip(rt, pt_))
        ra = rc["args"]; pa = pc.args
        for k in KEYS
            haskey(ra, k) || continue
            (i, k) in skip && continue
            haskey(pa, k) || (push!(msgs, "call $i ($(pc.fn)): '$k' missing"); continue)
            ok, m = cmp_val(ra[k], pa[k], rtol)
            ok || push!(msgs, "call $i ($(pc.fn)) $k: $m")
        end
        if haskey(rc, "parfamily")          # the font family and face in force when R drew this text
            rf = rc["parfamily"]; jf = get(pa, "family", "")
            (rf == jf || (rf == "" && jf in ("", "sans"))) || push!(msgs, "call $i ($(pc.fn)) family: R par=$(repr(rf)) jl=$(repr(jf))")
            if pc.fn != "axis"
                rfont = haskey(ra, "font") ? ra["font"] : rc["parfont"]; jfont = get(pa, "font", 1)
                ok, m = cmp_val(rfont, jfont, rtol)
                ok || push!(msgs, "call $i ($(pc.fn)) effective font: R=$(repr(rfont)) jl=$(repr(jfont))")
            end
        end
        if get(rc, "usr", nothing) !== nothing && hasproperty(pc, :usr) && pc.usr !== nothing
            ok, m = cmp_val(rc["usr"], pc.usr, rtol); ok || push!(msgs, "call $i usr: $m")
        end
    end
    ret = get(rcase, "ret", nothing)
    if ret isa AbstractDict
        for k in ("x", "y", "slab", "fill")
            (haskey(ret, k) && ret[k] !== nothing) || continue
            k in skip && continue
            hasproperty(res, Symbol(k)) || (push!(msgs, "returned value has no '$k'"); continue)
            ok, m = cmp_val(ret[k], getproperty(res, Symbol(k)), rtol); ok || push!(msgs, "ret.$k: $m")
        end
    end
    msgs
end

function check(name, f; skip=())
    rcase = O["cases"][name]
    @test !haskey(rcase, "error")
    res = try quiet(f) catch e; e end
    if res isa Exception
        @error "case $name threw" exception=res
        @test false
        return nothing
    end
    msgs = compare_case(rcase, res, RTOL; skip=skip)
    isempty(msgs) || @info "case $name: $(length(msgs)) differences" first(msgs, 6)
    @test isempty(msgs)
    res
end
cex_of(name) = (t = O["cases"][name]["trace"]; float(t[findfirst(c -> c["fn"] == "text" && haskey(c["args"], "cex"), t)]["args"]["cex"]))
cex_of(res::NamedTuple) = float(res.trace[findfirst(c -> c.fn == "text" && haskey(c.args, "cex"), res.trace)].args["cex"])

# ---------------------------------------------------------------- data and fits (as in make_jlfix4.R)
const D = O["data"]
nums(v) = Float64[float(z) for z in v]
numsNA(v) = Union{Missing,Float64}[z === nothing ? missing : float(z) for z in v]
tab(d) = (ai=numsNA(d["ai"]), n1i=numsNA(d["n1i"]), ci=numsNA(d["ci"]), n2i=numsNA(d["n2i"]))
EG = tab(D["eg"]); EGS = String.(D["eg"]["study"])
BC = (ai=nums(D["bc"]["tpos"]), bi=nums(D["bc"]["tneg"]), ci=nums(D["bc"]["cpos"]), di=nums(D["bc"]["cneg"])); BCS = String.(D["bc"]["slab"])
Y9 = tab(D["y9"]); Y9S = String.(D["y9"]["trial"]); Y10 = tab(D["y10"]); Y10S = String.(D["y10"]["trial"])
BY = nums(D["bd"]["yi"]); BV = nums(D["bd"]["vi"]); HY = nums(D["hk"]["yi"]); HV = nums(D["hk"]["vi"]); HSL = String.(D["hk"]["slab"])
MRI = nums(D["mc"]["ri"]); MNI = nums(D["mc"]["ni"])
eMs = quiet(() -> rma_mh(; EG..., measure="OR", slab=EGS, subset=3:14))
eMl = quiet(() -> rma_mh(; EG..., measure="RR", subset=[n > 100 for n in EG.n1i]))
eMn = quiet(() -> rma_mh(; EG..., measure="RD", slab=EGS, subset=[i != 1 && i != 16 for i in 1:16]))
ePs = quiet(() -> rma_peto(; EG..., slab=EGS, subset=[2:9; 11:16]))
bMs = quiet(() -> rma_mh(; BC..., measure="OR", slab=BCS, subset=Bool.(D["bc"]["random"])))
bPs = quiet(() -> rma_peto(; BC..., slab=BCS, subset=[i != 2 && i != 7 for i in 1:13]))
y9M = quiet(() -> rma_mh(; Y9..., measure="OR", slab=Y9S, subset=3:26))
y9P = quiet(() -> rma_peto(; Y9..., slab=Y9S, subset=[i > 2 for i in 1:28]))
y10M = quiet(() -> rma_mh(; Y10..., measure="RR", slab=Y10S, subset=[1:10; 13:24]))
y10P = quiet(() -> rma_peto(; Y10..., subset=2:23))
bdD = quiet(() -> rma_uni(BY, BV; method="DL"))
mcC = quiet(() -> rma_uni(; ri=MRI, ni=MNI, measure="COR", method="HE"))
hS = quiet(() -> rma_uni(HY, HV; method="DL", slab=HSL))
hSs = quiet(() -> rma_uni(HY, HV; method="DL", slab=HSL, subset=[1:30; 33:37]))
bdS = quiet(() -> rma_uni(BY, BV; method="DL", subset=5:48))
BYNA = Union{Missing,Float64}[i == 7 || i == 20 ? missing : v for (i, v) in enumerate(BY)]
bdSN = quiet(() -> rma_uni(BYNA, BV; method="DL", subset=[i > 3 for i in 1:48]))
mcZs = quiet(() -> rma_uni(; ri=MRI, ni=MNI, measure="ZCOR", method="DL", subset=[n > 40 for n in MNI]))
tfh = quiet(() -> trimfill(hSs; side="left")); tfb = quiet(() -> trimfill(bdS; side="left"))
tfbn = quiet(() -> trimfill(bdSN; side="left")); tfm = quiet(() -> trimfill(mcZs; side="right"))

F(res; kw...) = forest(res; draw=false, kw...)
FN(x; kw...) = funnel(x; draw=false, kw...)
tr(r) = (trace=r.calls,)
cyc(v, n) = [v[mod1(i, length(v))] for i in 1:n]
points_of(res) = [c for c in res.trace if c.fn == "points"]

@testset "plot defects, round 4" begin

@testset "fits agree with R" begin
    for (nm, g) in ("eMs" => eMs, "eMl" => eMl, "eMn" => eMn, "ePs" => ePs, "bMs" => bMs, "bPs" => bPs, "y9M" => y9M, "y9P" => y9P,
                    "y10M" => y10M, "y10P" => y10P)
        e = O["est"][nm]
        @test fl(g.beta) ≈ fl(e["beta"]) rtol=1e-10
        @test (g.k, g.k_f, g.k_yi, g.k_all) == (e["k"], e["k.f"], e["k.yi"], e["k.all"])
        @test length(g.ids) == g.k_f < g.k_all            # made with `subset`
    end
    for (nm, g) in ("bdD" => bdD, "mcC" => mcC, "hS" => hS)
        e = O["est"][nm]
        @test fl(g.beta) ≈ fl(e["beta"]) rtol=1e-10
        @test g.tau2 ≈ e["tau2"] rtol=1e-10 atol=1e-14
    end
    for (nm, g) in ("tfh" => tfh, "tfb" => tfb, "tfbn" => tfbn, "tfm" => tfm)
        e = O["est"][nm]
        @test g["k0"] == e["k0"] > 0
        @test g["k.all"] == e["k.all"] > e["k.f"]           # R: x$k.all of the original fit plus the filled-in studies
        @test fl(g["fit"].beta) ≈ fl(e["beta"]) rtol=1e-10
        @test (g["fit"].k, g["fit"].k_f) == (e["k"], e["k.f"])
    end
end

@testset "1. funnel() of rma.mh / rma.peto fits made with subset" begin
    check("S.eMs", () -> FN(eMs))
    check("S.eMs.label", () -> FN(eMs; label="all", legend=true))
    r = check("S.eMs.vec", () -> FN(eMs; pch=cyc(collect(21.0:25), 16), col=cyc(["red", "blue"], 16), bg=cyc(["gray80", "white", "gold", "pink"], 16), label=3))
    # the vectors are given for the 16 studies of the data set; those of studies 3 to 14 are drawn
    @test r !== nothing && points_of(r)[1].args["pch"] == cyc(collect(21.0:25), 16)[3:14]
    @test r !== nothing && points_of(r)[1].args["col"] == cyc(["red", "blue"], 16)[3:14]
    check("S.eMs.slab", () -> FN(eMs; slab=["T $i" for i in 1:16], label="all", yaxis="vi"))
    check("S.eMs.ni", () -> FN(eMs; yaxis="ni"))
    check("S.eMs.wi", () -> FN(eMs; yaxis="wi"))
    check("S.eMl", () -> FN(eMl))
    check("S.eMl.lni", () -> FN(eMl; yaxis="lni", label="out"))
    check("S.eMl.seinv", () -> FN(eMl; yaxis="seinv", atransf=exp))
    check("S.eMn", () -> FN(eMn))
    check("S.eMn.ninv", () -> FN(eMn; yaxis="ninv", label=2))
    check("S.ePs", () -> FN(ePs))
    check("S.ePs.sqrtni.vec", () -> FN(ePs; yaxis="sqrtni", pch=collect(1.0:16), col=cyc(["darkgreen", "black"], 16), legend=true))
    check("S.ePs.vinv", () -> FN(ePs; yaxis="vinv"))
    check("S.bMs", () -> FN(bMs))
    check("S.bMs.vec", () -> FN(bMs; pch=collect(1.0:13), bg=fill("gray50", 13), col=[fill("red", 6); fill("blue", 7)], label="all"))
    check("S.bPs", () -> FN(bPs))
    check("S.bPs.sqrtninv", () -> FN(bPs; yaxis="sqrtninv", level=[90, 95, 99], shade=["white", "gray55", "gray75"]))
    # with NA counts and studies without an estimate as well (k.all 28, k.f 24, k 22, 17 estimates)
    r = check("S.y9M", () -> FN(y9M))
    @test r !== nothing && length(r.x) == length(r.slab) == y9M.k_yi == 17
    check("S.y9M.ni.label", () -> FN(y9M; yaxis="ni", label="all"))
    check("S.y9M.vec", () -> FN(y9M; pch=cyc([21.0, 22.0, 23.0, 24.0], 28), col=cyc(["red", "blue"], 28), bg=cyc(["gray80", "white"], 28), legend=true))
    check("S.y9P", () -> FN(y9P))
    check("S.y9P.lni.slab", () -> FN(y9P; yaxis="lni", slab=["s$i" for i in 1:28], label="all"))
    check("S.y10M", () -> FN(y10M))
    check("S.y10M.ninv", () -> FN(y10M; yaxis="ninv"))
    check("S.y10P", () -> FN(y10P))
    check("S.y10P.vec.ni", () -> FN(y10P; yaxis="ni", pch=collect(1.0:24), col=cyc(["red", "blue", "black"], 24), label=4))
    # a vector that is not of the length of the original data set: R's message
    err = try quiet(() -> FN(eMs; pch=collect(1.0:12))); nothing catch e; e end
    @test err isa ArgumentError && err.msg == "Length of the 'pch' argument (12) does not correspond to the size of the original dataset (16)."
end

@testset "1. plot() of rma.mh / rma.peto fits made with subset" begin
    check("SP.eMs", () -> MP.plot_rma(eMs))
    check("SP.bMs.qq", () -> MP.plot_rma(bMs; qqplot=true))
    check("SP.ePs", () -> MP.plot_rma(ePs))
    check("SP.y9M", () -> MP.plot_rma(y9M))
    check("SP.y9P.qq", () -> MP.plot_rma(y9P; qqplot=true))
    check("SP.y10M.qq", () -> MP.plot_rma(y10M; qqplot=true))
    check("SP.y10P", () -> MP.plot_rma(y10P))
end

@testset "2. forest(fonts=): a family that is not in the table of the pdf device" begin
    for a in O["ascent"], face in 1:4          # R: strheight("O") in em after par(family=, font=)
        @test MP._plot_font_ascent(([String(a["family"])], [float(face)])) == a["ascent"][face]
    end
    @test all(a -> a["ascent"] == fill(0.88, 4), O["ascent"][1:12])
    check("FT.k48.unknown", () -> F(bdD; fonts="No Such Font"))
    check("FT.k48.unknown.bold", () -> F(bdD; fonts=["Some Other Family" => 2]))
    check("FT.k48.japan1", () -> F(bdD; fonts="Japan1"))
    check("FT.k48.korea1.italic.sans", () -> F(bdD; fonts=["Korea1" => 3, "sans" => 1]))
    check("FT.k60.gb1", () -> F(mcC; fonts="GB1"))
    check("FT.k60.cns1.bold", () -> F(mcC; fonts=["CNS1" => 2]))
    check("FT.k37.unknown", () -> F(hS; fonts="xyz", addpred=true))
    check("FTD.k48.japan1heimin", () -> forest(BY, BV; draw=false, fonts="Japan1HeiMin"))
    check("FTC.k37.unknown", () -> forest(cumul(hS); draw=false, fonts="Not A Font"))
    check("FT.mfrow22.k37.unknown", () -> (r = MP.Recorder(); MP.forest_trace(hS; rec=r, par_cex=0.83, mfrow=(2, 2), fonts="No Such Font"); tr(r)))
    # k = 48: R's cex is 0.6091 with such a family (0.7465 in Helvetica, the value used here before)
    @test cex_of("FT.k48.unknown") ≈ 0.7465181058495822 * 0.718 / 0.88 rtol=1e-12
    @test cex_of(F(bdD; fonts="No Such Font")) ≈ cex_of("FT.k48.unknown") rtol=1e-12
    @test cex_of(F(bdD; fonts="Japan1")) ≈ cex_of("FT.k48.japan1") rtol=1e-12
    @test cex_of("FT.k48.japan1") == cex_of("FT.k48.unknown")
end

@testset "3. trim and fill of a fit made with subset, studies filled in" begin
    check("TF.h", () -> FN(tfh))
    check("TF.h.label.legend", () -> FN(tfh; label="all", legend=true))
    check("TF.h.pch", () -> FN(tfh; pch=22, pch_fill=4, col=["blue", "red"], bg=["gray70", "white"]))
    r = check("TF.h.pchvec", () -> FN(tfh; pch=collect(1.0:tfh["k.all"])))
    # R: `pch` has x$k.all = 43 entries; 35 observed studies are drawn with it (R recycles a logical index of length 41)
    @test r !== nothing && length(points_of(r)[1].args["pch"]) == tfh["k.all"] == 43 && length(points_of(r)[1].args["x"]) == 35
    rerr = O["cases"]["TF.h.pchvec.short"]["error"]
    err = try quiet(() -> FN(tfh; pch=collect(1.0:tfh["fit"].k_f))); nothing catch e; e end
    @test err isa ArgumentError && err.msg == rerr == "Length of the 'pch' argument (41) does not correspond to the size of the original dataset (43)."
    r = check("TF.b", () -> FN(tfb))
    @test r !== nothing && length(points_of(r)[1].args["pch"]) == 55 && length(points_of(r)[1].args["x"]) == 44
    check("TF.b.vi", () -> FN(tfb; yaxis="vi", label=3))
    check("TF.b.pchvec", () -> FN(tfb; pch=cyc([1.0, 2.0, 3.0], tfb["k.all"]), yaxis="seinv"))
    # two missing studies as well: the recycled index drops the entries of `pch` at their positions (54 - 2)
    r = check("TF.bn", () -> FN(tfbn))
    @test r !== nothing && length(points_of(r)[1].args["pch"]) == 52 && length(points_of(r)[1].args["x"]) == 43
    check("TF.bn.legend", () -> FN(tfbn; legend=true))
    r = check("TF.bn.pchvec", () -> FN(tfbn; pch=collect(1.0:tfbn["k.all"])))
    @test r !== nothing && points_of(r)[1].args["pch"] == Float64[i for i in 1:54 if i != 4 && i != 17]
    check("TF.m", () -> FN(tfm))
    check("TF.m.ni", () -> FN(tfm; yaxis="ni"))
    check("TF.m.lni.pchvec", () -> FN(tfm; yaxis="lni", pch=collect(1.0:tfm["k.all"]), label="all"))
end

# funnel() of a trim-and-fill result with no study filled in, when the fit has missing studies. R 5.3-4 reads `fill`
# (length k) with `not.na` (length k.f) and loses one study for each missing study among the first k rows of the data
# (the last studies of the fit): two for rows 5 and 9, one for rows 3 and 13, three for rows 2, 5 and 9, none when the
# missing studies are the last rows. Here every study is drawn; with nothing lost in R the two agree in full.
@testset "3b. trim and fill, no study filled in: the studies R loses" begin
    BSL = BCS
    for (nm, lost) in ("mid2" => 2, "mixed" => 1, "mid3" => 3, "last1" => 0, "last2" => 0, "last3" => 0)
        t0 = O["tf0"][nm]; rows = Int.(t0["rows"]); name = "TF0." * nm
        ai = Union{Missing,Float64}[i in rows ? missing : v for (i, v) in enumerate(BC.ai)]
        g = quiet(() -> rma_uni(; ai=ai, bi=BC.bi, ci=BC.ci, di=BC.di, measure="OR", method="DL", slab=BSL))
        tf = quiet(() -> trimfill(g; side=String(t0["side"])))
        @test tf["k0"] == 0
        @test fl(g.beta) ≈ fl(O["est"]["tf0." * nm]["beta"]) rtol=1e-10
        @test t0["lost"] == lost == count(i -> i <= g.k, rows)             # the rule: missing studies among the first k rows
        check(name * ".fit", () -> FN(g))
        rcase = O["cases"][name]; ip = findall(c -> c["fn"] == "points", rcase["trace"])
        if lost == 0
            check(name, () -> FN(tf))                                       # R loses nothing: equal in full
            continue
        end
        res = quiet(() -> FN(tf)); n = length(rcase["ret"]["x"])
        skip = Any[(i, k) for i in ip for k in ("x", "y", "pch")]
        @test isempty(compare_case(rcase, res, RTOL; skip=(skip..., "fill")))
        for k in ("x", "y")
            rv = rcase["trace"][ip[1]]["args"][k]; jv = res.trace[ip[1]].args[k]
            @test length(jv) == length(rv) == n
            @test rv[n-lost+1:end] == fill("NA", lost) && !any(==("NA"), rv[1:n-lost])   # R: the last `lost` studies are not drawn
            @test Float64.(jv) ≈ Float64.(rcase["ret"][k]) rtol=RTOL                       # here: all studies of R's data frame
            @test Float64.(jv) ≈ Float64.(O["cases"][name * ".fit"]["ret"][k]) rtol=RTOL   # which are those of R's funnel() of the fit
        end
        @test rcase["ret"]["fill"] == [fill(false, n - lost); fill("NA", lost)] && res.fill == fill(false, n)
    end
end

# R computes the bias-corrected correlation with gsl::hyperg_2F1(). For 19 of the 20 studies of dat.cohen1981 the
# values here equal R's. For study 6 (ri = -0.04, ni = 12) R's factor F(1/2, 1/2; 5; 1 - ri^2) is 1.06475, which is
# larger than the value of the function at 1, 36864 / (11025 pi) = 1.06432, although the series has positive terms only
# and so grows with its argument. The reference below is the same series summed with 256-bit numbers.
function f21_big(a, b, c, x)
    setprecision(BigFloat, 256) do
        a = big(a); b = big(b); c = big(c); x = big(x); term = big(1.0); s = big(1.0); n = 0
        while abs(term) > big(1e-45) * abs(s)
            term *= (a + n) * (b + n) / ((c + n) * (n + 1)) * x; s += term; n += 1
        end
        s
    end
end
@testset "4. escalc(\"UCOR\") on dat.cohen1981" begin
    U = O["ucor"]; ri = nums(U["ri"]); ni = nums(U["ni"]); p(v) = parse.(Float64, v)
    Ryi = p(U["yi"]); Rvi = p(U["vi"]); Rub = p(U["vi_ub"]); RF1 = p(U["F1"]); RF2 = p(U["F2"])
    eL = escalc("UCOR"; ri=ri, ni=ni); eU = escalc("UCOR"; ri=ri, ni=ni, vtype="UB")
    yi = Float64.(eL.yi); vi = Float64.(eL.vi); ub = Float64.(eU.vi)
    F1 = [f21_big(0.5, 0.5, (n - 2) / 2, 1 - big(r)^2) for (r, n) in zip(ri, ni)]
    F2 = [f21_big(1, 1, n / 2, 1 - big(r)^2) for (r, n) in zip(ri, ni)]
    relerr(a, b) = Float64.(abs.(a .- b) ./ abs.(b))
    @test Ryi == ri .* RF1                                            # R's yi is ri times its gsl value
    @test findall(relerr(RF1, F1) .> 1e-12) == [6]                    # gsl is off for study 6 only ...
    @test findall(relerr(RF2, F2) .> 1e-12) == [6]
    @test 5.3e-4 < relerr(RF1, F1)[6] < 5.4e-4 && 2.1e-3 < relerr(RF2, F2)[6] < 2.2e-3
    @test ri[6] == -0.04 && ni[6] == 12
    @test RF1[6] > 36864 / (11025 * pi) > Float64(F1[6])              # ... where it exceeds the largest value F can take
    ok = setdiff(1:20, 6)
    @test yi[ok] ≈ Ryi[ok] rtol=1e-12
    @test vi[ok] ≈ Rvi[ok] rtol=1e-12
    @test ub[ok] ≈ Rub[ok] rtol=1e-10
    @test maximum(relerr(yi, ri .* F1)) < 1e-13                      # all 20 against the reference
    ref_ub = Float64.(big.(ri) .^ 2 .* F1 .^ 2 .- (1 .- (ni .- 3) ./ (ni .- 2) .* (1 .- big.(ri) .^ 2) .* F2))
    @test ub ≈ ref_ub rtol=1e-10
    @test vi ≈ Float64.((1 .- (ri .* F1) .^ 2) .^ 2 ./ (ni .- 1)) rtol=1e-13
    @test abs(yi[6] - Ryi[6]) / abs(Ryi[6]) > 5e-4                    # the difference from R in study 6, as measured
    @test 0.018 < abs(ub[6] - Rub[6]) / Rub[6] < 0.020                # and in its unbiased variance (0.1244 here, 0.1268 in R)
end

end
