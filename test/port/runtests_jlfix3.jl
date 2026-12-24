# SPDX-License-Identifier: GPL-2.0-only
# Plot defects found by an independent check of the plot family, each against fresh R 5.3-4 output:
#   1. forest(fonts=): the first font changes R's `cex` (and every height that depends on it) when the rows are dense
#   2. funnel(yaxis = "ni" / "ninv" / "sqrtni" / "sqrtninv" / "lni") of fits made from raw data with an `ni` argument
#   3. funnel() when a study is missing or left out: trim-and-fill with no study filled in, rma.mh / rma.peto fits with
#      NA estimates, fits made with `subset`
#   4. the tick label "0" (not "-0") where the ticks pass through zero
#   5. the forest panel of plot(fit) and forest() in a layout: the font size of R's pdf device is a whole number of points
#   6. qqnorm() of rma.mh / rma.peto fits with NA estimates and `label`: an error, as in R
#   7. plot_profile() with NA in R's profiled log-likelihood
# Oracle: oracle_jlfix3/oracle-jlfix3.json (make_jlfix3.R records every graphics call of R's plot functions, and
# par("family") / par("font") at every call that draws text).
# Tolerance: rtol 1e-10 (atol 1e-12) for every number and every argument R passes; strings, colours and labels exact.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix3.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix3", "oracle-jlfix3.json"))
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

# ---------------------------------------------------------------- fits (as in make_jlfix3.R)
bd = load_dataset("dat.bangertdrowns2004"); BY = Float64.(bd.yi); BV = Float64.(bd.vi)
bdD = quiet(() -> rma_uni(BY, BV; method="DL", measure="SMD"))
hk = load_dataset("dat.hackshaw1998"); HY = Float64.(hk.yi); HV = Float64.(hk.vi); HSL = [string(a, " ", Int(y)) for (a, y) in zip(hk.author, hk.year)]
hS = quiet(() -> rma_uni(HY, HV; method="SJ", slab=HSL))
mcd = load_dataset("dat.mcdaniel1994")
mcZ = quiet(() -> rma_uni(; ri=mcd.ri[1:60], ni=mcd.ni[1:60], measure="ZCOR", method="DL"))
mcC = quiet(() -> rma_uni(; ri=mcd.ri[1:60], ni=mcd.ni[1:60], measure="COR", method="HE"))
ml = load_dataset("dat.molloy2014")
mZ = quiet(() -> rma_uni(; ri=ml.ri, ni=ml.ni, measure="ZCOR", method="DL", slab=[string(a, " ", Int(y)) for (a, y) in zip(ml.authors, ml.year)]))
mZs = quiet(() -> rma_uni(; ri=ml.ri, ni=ml.ni, measure="ZCOR", method="DL", subset=[1:5; 8:16]))
tfZ = quiet(() -> trimfill(mZ)); tfC = quiet(() -> trimfill(mcZ))
pz = load_dataset("dat.pritz1997")
pP = quiet(() -> rma_uni(; xi=pz.xi, ni=pz.ni, measure="PLO", method="DL"))
bc = load_dataset("dat.bcg"); BSL = [string(a, " ", Int(y)) for (a, y) in zip(bc.author, bc.year)]
bRs = quiet(() -> rma_uni(; ai=bc.tpos, bi=bc.tneg, ci=bc.cpos, di=bc.cneg, measure="RR", method="DL", slab=BSL, subset=[i != 2 && i != 7 for i in 1:13]))
tfRs = quiet(() -> trimfill(bRs))
TPNA = Union{Missing,Float64}[i == 3 ? missing : Float64(v) for (i, v) in enumerate(bc.tpos)]
bNA = quiet(() -> rma_uni(; ai=TPNA, bi=bc.tneg, ci=bc.cpos, di=bc.cneg, measure="OR", method="DL", slab=BSL))
tfNA = quiet(() -> trimfill(bNA))
HYNA = Union{Missing,Float64}[i == 5 ? missing : v for (i, v) in enumerate(HY)]
hNA = quiet(() -> rma_uni(HYNA, HV; method="DL", slab=HSL))
tfHR = quiet(() -> trimfill(hNA; side="right"))
yu = load_dataset("dat.yusuf1985"); i6 = findall(==("6"), string.(yu.table))
Y6 = (ai=yu.ai[i6], n1i=yu.n1i[i6], ci=yu.ci[i6], n2i=yu.n2i[i6]); Y6S = String.(yu.trial[i6])
yMH = quiet(() -> rma_mh(; Y6..., measure="OR", slab=Y6S))
yRR = quiet(() -> rma_mh(; Y6..., measure="RR", slab=Y6S))
yPT = quiet(() -> rma_peto(; Y6..., slab=Y6S))

@testset "plot defects, round 3" begin

@testset "fits agree with R" begin
    for (nm, g) in ("bdD" => bdD, "hS" => hS, "mcZ" => mcZ, "mcC" => mcC, "mZ" => mZ, "mZs" => mZs, "pP" => pP, "bRs" => bRs,
                    "bNA" => bNA, "hNA" => hNA, "yMH" => yMH, "yRR" => yRR, "yPT" => yPT)
        e = O["est"][nm]
        @test fl(g.beta) ≈ fl(e["beta"]) rtol=1e-10
        g isa RmaUni && @test g.tau2 ≈ e["tau2"] rtol=1e-10 atol=1e-14
        @test g.k == e["k"]
        @test g.k_f == e["k.f"]
    end
    for (nm, g) in ("tfZ" => tfZ, "tfC" => tfC, "tfRs" => tfRs, "tfNA" => tfNA, "tfHR" => tfHR)
        @test g["k0"] == O["est"][nm]["k0"]
        @test fl(g["fit"].beta) ≈ fl(O["est"][nm]["beta"]) rtol=1e-10
    end
    @test [yMH.k_yi, yRR.k_yi, yPT.k_yi] == O["est"]["yusuf"]["k.yi"] == [18, 18, 18]
end

F(res; kw...) = forest(res; draw=false, kw...)
FN(x; kw...) = funnel(x; draw=false, kw...)
tr(r) = (trace=r.calls,)
col1(v) = reshape(collect(v), :, 1)

@testset "1. forest(fonts=): cex follows the first font" begin
    check("F.k48.plain", () -> F(bdD))
    check("F.k48.serif", () -> F(bdD; fonts="serif"))
    check("F.k48.mono.sans", () -> F(bdD; fonts=["mono", "sans"]))
    check("F.k48.serif.bold", () -> F(bdD; fonts=["serif" => 2]))
    check("F.k48.faces3", () -> F(bdD; fonts=["serif" => 3, "mono" => 1, "sans" => 4], ilab=col1(Float64.(bd.grade)), ilab_xpos=-2.5))
    check("F.k48.palatino.bold", () -> F(bdD; fonts=["Palatino" => 2, "Helvetica" => 1]))
    check("F.k48.bookman", () -> F(bdD; fonts="Bookman"))
    check("F.k60.serif4", () -> F(mcC; fonts=["serif" => 4]))
    check("F.k60.mono.transf", () -> F(mcZ; fonts="mono", transf=transf_ztor))
    check("F.k37.serif.knha", () -> F(hS; fonts="serif", addpred=true))
    check("FD.k37.serif", () -> forest(HY, HV; draw=false, slab=HSL, fonts="serif"))
    check("FD.k37.mono.w", () -> forest(HY, HV; draw=false, fonts=["mono" => 2, "serif" => 1], showweights=true))
    check("FD.k48.times.italic", () -> forest(BY, BV; draw=false, fonts=["Times" => 3]))
    check("FC.k48.mono", () -> forest(cumul(bdD); draw=false, fonts="mono"))
    check("FC.k37.serif.bold", () -> forest(cumul(hS); draw=false, fonts=["serif" => 2, "sans" => 1]))
    # the numbers of the report: k = 48, cex 0.7465 without fonts, 0.8097 with "serif", 0.9537 with "mono"; k = 37 with "serif": 1
    @test cex_of("F.k48.plain") ≈ 0.7465181058495822 rtol=1e-12
    @test cex_of(F(bdD; fonts="serif")) ≈ cex_of("F.k48.serif") rtol=1e-12
    @test cex_of("F.k48.serif") ≈ 0.809667673716012 rtol=1e-12
    @test cex_of(F(bdD; fonts=["mono", "sans"])) ≈ cex_of("F.k48.mono.sans") rtol=1e-12
    @test cex_of("F.k48.mono.sans") ≈ 0.953736654804271 rtol=1e-12
    @test cex_of(forest(HY, HV; draw=false, slab=HSL, fonts="serif")) == cex_of("FD.k37.serif") == 1.0
    # R's pdf device: ascent of "M" in em for the families and the four faces that the cases above use
    @test MP._plot_font_ascent(nothing) == 0.718
    @test MP._plot_font_ascent((["serif", "sans", "sans"], [3.0, 1.0, 1.0])) == 0.653
    @test MP._plot_font_ascent((["no such family"], [1.0])) == 0.88    # R's value for a family its pdf device does not know
end

@testset "5. forest panel of plot(fit) and forest() in a layout" begin
    check("PR.hS", () -> MP.plot_rma(hS))
    check("PR.bd", () -> MP.plot_rma(bdD))
    check("PR.mc", () -> MP.plot_rma(mcC))
    check("PR.bNA", () -> MP.plot_rma(bNA))
    check("PR.peto.yusuf", () -> MP.plot_rma(yPT))
    check("PR.mh.yusuf.qq", () -> MP.plot_rma(yMH; qqplot=true))
    check("PR.mh.yusuf", () -> MP.plot_rma(yMH))
    check("PR.peto.yusuf.qq", () -> MP.plot_rma(yPT; qqplot=true))
    check("F.mfrow33", () -> (r = MP.Recorder(); MP.forest_trace(bdD; rec=r, par_cex=0.66, mfrow=(3, 3)); tr(r)))
    check("F.mfrow22.serif", () -> (r = MP.Recorder(); MP.forest_trace(hS; rec=r, par_cex=0.83, mfrow=(2, 2), fonts="serif"); tr(r)))
    check("F.mfrow21", () -> (r = MP.Recorder(); MP.forest_trace(bdD; rec=r, mfrow=(2, 1)); tr(r)))
    @test cex_of("PR.hS") ≈ 0.384897050365128 rtol=1e-12          # the numbers of the report (0.3864 and 0.2979 before)
    @test cex_of(MP.plot_rma(hS)) ≈ cex_of("PR.hS") rtol=1e-12
    @test cex_of("PR.bd") ≈ 0.29669147632312 rtol=1e-12
    @test cex_of(MP.plot_rma(bdD)) ≈ cex_of("PR.bd") rtol=1e-12
    @test cex_of(quiet(() -> MP.plot_rma(yMH))) ≈ cex_of("PR.mh.yusuf") rtol=1e-12
    @test cex_of("PR.mh.yusuf") ≈ 0.791177270194986 rtol=1e-12
end

@testset "2. funnel() with the sample sizes of fits made with ni=" begin
    @test MP.fit_ni(mZ) == Float64.(ml.ni)
    @test MP.fit_ni(mcZ) == Float64.(mcd.ni[1:60])
    @test MP.fit_ni(pP) == Float64.(pz.ni)
    @test MP.fit_ni(mZs) == Float64.(ml.ni)[[1:5; 8:16]]
    for ya in ("ni", "ninv", "sqrtni", "sqrtninv", "lni")
        check("FU.zraw." * ya, () -> FN(mZ; yaxis=ya))
    end
    check("FU.zraw.ni.label", () -> FN(mZ; yaxis="ni", label="all", legend=true))
    for ya in ("ni", "ninv", "lni")
        check("FU.tfzraw." * ya, () -> FN(tfZ; yaxis=ya))
    end
    for ya in ("ni", "lni")
        check("FU.tfmc." * ya, () -> FN(tfC; yaxis=ya))
    end
    check("FU.mcraw.cor.ninv", () -> FN(mcC; yaxis="ninv"))
    check("FU.plo.ni", () -> FN(pP; yaxis="ni", xlab="Log odds"))
    check("FU.plo.sqrtni.atransf", () -> FN(pP; yaxis="sqrtni", atransf=transf_ilogit, xlab="Proportion"))
    check("FU.zsub.ni", () -> FN(mZs; yaxis="ni"))
    check("FU.zsub.lni", () -> FN(mZs; yaxis="lni"))
end

# funnel() of a trim-and-fill result with no study filled in and a missing study. R 5.3-4 reads `fill` (length k) with
# `not.na` (length k.f), so with one missing study (the cases below) the last study gets NA: it is not drawn and `fill`
# ends in NA (in general R loses one study for each missing study among the first k rows of the data; see
# runtests_jlfix4.jl). Here every study is drawn.
# The test asserts R's values for all studies but the last, that R's last one is NA, and that the last study drawn here
# is the one R's own funnel() of the same fit (without trimfill) draws.
function check_tf_k0(name, plain, f)
    rcase = O["cases"][name]; rplain = O["cases"][plain]
    res = try quiet(f) catch e; e end
    if res isa Exception
        @error "case $name threw" exception=res
        @test false
        return nothing
    end
    ip = findall(c -> c["fn"] == "points", rcase["trace"])
    @test length(ip) == 2
    skip = Any[(i, k) for i in ip for k in ("x", "y", "pch")]
    msgs = compare_case(rcase, res, RTOL; skip=(skip..., "x", "y", "fill"))
    isempty(msgs) || @info "case $name: $(length(msgs)) differences" first(msgs, 6)
    @test isempty(msgs)
    n = length(rcase["ret"]["x"])
    for k in ("x", "y")
        rv = rcase["trace"][ip[1]]["args"][k]; jv = res.trace[ip[1]].args[k]
        @test length(jv) == length(rv) == n
        @test rv[end] == "NA" && rcase["ret"][k][end] != "NA"            # R: the last point is lost in the drawing only
        @test Float64.(jv[1:end-1]) ≈ Float64.(rv[1:end-1]) rtol=RTOL
        @test Float64.(jv) ≈ Float64.(rplain["ret"][k]) rtol=RTOL          # R's funnel() of the fit itself
        @test Float64.(getproperty(res, Symbol(k))) ≈ Float64.(rcase["ret"][k]) rtol=RTOL
        @test rcase["trace"][ip[2]]["args"][k] == ["NA"] && isempty(res.trace[ip[2]].args[k])
    end
    @test length(res.trace[ip[1]].args["pch"]) == length(rcase["trace"][ip[1]]["args"]["pch"]) == n
    @test rcase["ret"]["fill"] == [fill(false, n - 1); "NA"]
    @test res.fill == fill(false, n)
    @test res.slab == rcase["ret"]["slab"] == rplain["ret"]["slab"]
    res
end

@testset "3. funnel() when a study is missing or left out" begin
    check("FU.bNA", () -> FN(bNA))
    check_tf_k0("FU.tfNA", "FU.bNA", () -> FN(tfNA))
    check_tf_k0("FU.tfNA.legend", "FU.bNA", () -> FN(tfNA; legend=true))
    check("FU.hNA", () -> FN(hNA))
    check_tf_k0("FU.tfHR", "FU.hNA", () -> FN(tfHR))
    let name = "FU.tfNA.label", rcase = O["cases"][name]      # yaxis = "vi" and labels: the same rule for the two points calls
        res = try quiet(() -> FN(tfNA; label="all", yaxis="vi")) catch e; e end
        @test !(res isa Exception)
        if !(res isa Exception)
            ip = findall(c -> c["fn"] == "points", rcase["trace"])
            msgs = compare_case(rcase, res, RTOL; skip=(((i, k) for i in ip for k in ("x", "y", "pch"))..., "fill"))
            @test isempty(msgs)
            @test Float64.(res.trace[ip[1]].args["x"]) ≈ Float64.(rcase["ret"]["x"]) rtol=RTOL
            @test Float64.(res.trace[ip[1]].args["y"]) ≈ Float64.(rcase["ret"]["y"]) rtol=RTOL
            @test count(c -> c.fn == "text", res.trace) == count(c -> c["fn"] == "text", rcase["trace"]) == 12
        end
    end
    check("FU.sub", () -> FN(bRs))
    check("FU.sub.vec", () -> FN(bRs; pch=collect(1.0:13), col=[["red", "blue", "darkgreen"][mod1(i, 3)] for i in 1:13],
                                 bg=[["gray80", "white"][mod1(i, 2)] for i in 1:13], label="all"))
    check("FU.sub.slab", () -> FN(bRs; slab=["S$i" for i in 1:13], label=3))
    check("FU.sub.ni", () -> FN(bRs; yaxis="ni"))
    check("FU.tfsub", () -> FN(tfRs))
    r = check("FU.peto.yusuf", () -> FN(yPT))
    @test r !== nothing && length(r.slab) == length(r.x) == 18              # 22 tables, 21 complete, 18 with an estimate
    @test r !== nothing && length(r.trace[findfirst(c -> c.fn == "points", r.trace)].args["pch"]) == 18
    check("FU.peto.yusuf.label", () -> FN(yPT; label="all"))
    check("FU.peto.yusuf.vec", () -> FN(yPT; pch=collect(1.0:22), col=[["red", "blue"][mod1(i, 2)] for i in 1:22],
                                        bg=[["gray80", "white"][mod1(i, 2)] for i in 1:22], legend=true))
    check("FU.peto.yusuf.ninv", () -> FN(yPT; yaxis="ninv"))
    check("FU.mh.yusuf", () -> FN(yMH))
    r = check("FU.mh.yusuf.ni", () -> FN(yMH; yaxis="ni"))
    @test r !== nothing && length(r.y) == 18 && r.ylim == [40.0, 454.0]
    check("FU.mh.yusuf.lni.slab", () -> FN(yMH; yaxis="lni", slab=["T$i" for i in 1:22], label="all"))
    check("FU.mhrr.yusuf.sqrtni", () -> FN(yRR; yaxis="sqrtni"))
end

@testset "4. tick label at zero" begin
    r = check("FU.zcor", () -> FN(mZ))
    ax = r === nothing ? Dict("labels" => String[], "at" => fill(NaN, 3)) : r.trace[findlast(c -> c.fn == "axis", r.trace)].args
    @test ax["labels"] == ["-0.2", "-0.1", "0", "0.1", "0.2", "0.3", "0.4", "0.5"]
    @test ax["at"][3] === 0.0
    check("FU.zcor.atransf", () -> FN(mZ; atransf=transf_ztor))
    check("FU.zcor.vinv", () -> FN(mZ; yaxis="vinv", digits=3.0))
    check("FU.default.zcor", () -> funnel(collect(Float64, mZ.yi), collect(Float64, mZ.vi); draw=false))
end

@testset "6. qqnorm() of rma.mh / rma.peto fits with NA estimates" begin
    for (name, f) in ("Q.peto.yusuf.true" => () -> MP.qqnorm(yPT; label=true, pos=24, draw=false),
                      "Q.peto.yusuf.2" => () -> MP.qqnorm(yPT; label=2, draw=false),
                      "Q.mh.yusuf.all" => () -> MP.qqnorm(yMH; label="all", draw=false),
                      "Q.mh.yusuf.3.rstudent" => () -> MP.qqnorm(yMH; label=3, type=:rstudent, draw=false))
        rerr = O["cases"][name]["error"]
        @test rerr == "missing value where TRUE/FALSE needed"
        err = try quiet(f); nothing catch e; e end
        @test err isa ErrorException
        @test err isa ErrorException && occursin(rerr, err.msg)
    end
    check("Q.peto.yusuf.none", () -> MP.qqnorm(yPT; draw=false))
    check("Q.mh.yusuf.none", () -> MP.qqnorm(yRR; grid=true, draw=false))
end

@testset "7. plot_profile() with NA from R" begin
    P = O["profile"]
    @test O["profile_na"]["B"] >= 1 && O["profile_na"]["N"] == 2          # R's own profile has an NA; two more set by hand
    @test any(q -> any(==("NA"), q["ll"]), P["B"]["parts"]) && count(==("NA"), P["N"]["ll"]) == 2
    check("PP.berkey.un", () -> MP.plot_profile(P["B"]))
    check("PP.berkey.un.cline", () -> MP.plot_profile(P["B"]; cline=true, ylab="ll"))
    check("PP.berkey.rho", () -> MP.plot_profile(P["R"]))
    r = check("PP.berkey.rho.na", () -> MP.plot_profile(P["N"]; cline=true))
    @test r !== nothing && count(isnan, r.trace[end].args["y"]) == 2
    # the same values as a NamedTuple with `missing` / `nothing` / NaN
    n = P["N"]; llm = Any[v == "NA" ? missing : v for v in n["ll"]]; lln = Any[v == "NA" ? nothing : v for v in n["ll"]]
    for ll in (llm, lln, Float64[v === missing ? NaN : v for v in llm])
        nt = (rho=Float64.(n["rho"]), ll=ll, vc=n["vc"], maxll=n["maxll"], ylim=Float64.(n["ylim"]), method=n["method"], xlab=n["xlab"], title=n["title"])
        res = try MP.plot_profile(nt; cline=true) catch e; e end
        @test !(res isa Exception) && isempty(compare_case(O["cases"]["PP.berkey.rho.na"], res, RTOL))
    end
end

end
