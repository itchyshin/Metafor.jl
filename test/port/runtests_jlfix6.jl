# SPDX-License-Identifier: GPL-2.0-only
# Two points left open by the independent check of runtests_jlfix4.jl, each against fresh R 5.3-4 output:
#   1. funnel(yaxis="wi") of rma_mh / rma_peto fits that have studies without an estimate (k.yi < k). R's funnel.rma()
#      replaces x$not.na by x$not.na.yivi before it calls weights(x); R then warns and plots the first k.yi weights
#      against the k.yi studies. Same vectors and same warning here (before: x of length k.yi, y of length k).
#   2. escalc("UCOR") where the Gauss series of 2F1 converges slowly (ni of 5 to 11, abs(ri) down to 1e-9; the old
#      series stopped after 2e7 terms and was off by up to 8e-5), where gsl::hyperg_2F1() is too large (even ni of 8 to
#      22, abs(ri) up to 0.06), on a wide grid (ni to 40001) and for ni that is not a whole number. Reference without
#      a power series: Euler's integral of 2F1 by adaptive quadrature in R (columns iF1, iF2 of the oracle).
# Oracle: oracle_jlfix6/oracle-jlfix6.json (make_jlfix6.R; the inputs of all fits are stored in it).
# Tolerance: rtol 1e-10 (atol 1e-12) for every argument R passes to a graphics function, strings and colours exact;
# 2F1 against the quadrature 1e-11; escalc() against R 1e-10 where gsl agrees with the quadrature to 1e-10.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix6.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix6", "oracle-jlfix6.json"))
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


const WARN_R = "number of items to replace is not a multiple of replacement length"
# compares the calls with R's, and the warnings: R's replacement warning must be raised here exactly when R raises it
function check(name, f; skip=())
    rcase = O["cases"][name]
    @test !haskey(rcase, "error")
    out = try Test.collect_test_logs(f; min_level=Logging.Warn) catch e; e end
    if out isa Exception
        @error "case $name threw" exception=out
        @test false
        return nothing
    end
    logs, res = out
    msgs = compare_case(rcase, res, RTOL; skip=skip)
    isempty(msgs) || @info "case $name: $(length(msgs)) differences" first(msgs, 6)
    @test isempty(msgs)
    @test (WARN_R in String.(O["rwarn"][name])) == any(l -> l.message == WARN_R, logs)
    res
end

# ---------------------------------------------------------------- data and fits (as in make_jlfix6.R)
const D = O["data"]
numsNA(v) = Union{Missing,Float64}[z === nothing ? missing : float(z) for z in v]
tab(d) = (ai=numsNA(d["ai"]), n1i=numsNA(d["n1i"]), ci=numsNA(d["ci"]), n2i=numsNA(d["n2i"]), slab=String.(d["slab"]))
pt(d) = (x1i=numsNA(d["x1i"]), t1i=numsNA(d["t1i"]), x2i=numsNA(d["x2i"]), t2i=numsNA(d["t2i"]), slab=String.(d["slab"]))
Y6 = tab(D["y6"]); Y11 = tab(D["y11"]); Y12 = tab(D["y12"]); CA = tab(D["ca"]); NW = pt(D["nw"])
sub(nm) = Int.(O["subset"][nm])
const FITS = Dict{String,Any}(
    "y6M"  => quiet(() -> rma_mh(; Y6..., measure="OR")),
    "y6R"  => quiet(() -> rma_mh(; Y6..., measure="RR", subset=sub("y6R"))),
    "y6P"  => quiet(() -> rma_peto(; Y6...)),
    "y11M" => quiet(() -> rma_mh(; Y11..., measure="OR", subset=sub("y11M"))),
    "y11P" => quiet(() -> rma_peto(; Y11...)),
    "y12M" => quiet(() -> rma_mh(; Y12..., measure="RR")),
    "y12P" => quiet(() -> rma_peto(; Y12..., subset=sub("y12P"))),          # positions in R's order: 16, 15, ..., 9, 1, ..., 6
    "nwI"  => quiet(() -> rma_mh(; NW..., measure="IRR")),
    "nwIs" => quiet(() -> rma_mh(; NW..., measure="IRR", subset=sub("nwIs"))),
    "caM"  => quiet(() -> rma_mh(; CA..., measure="OR")),
    "caP"  => quiet(() -> rma_peto(; CA..., subset=sub("caP"))),
    "y11D" => quiet(() -> rma_mh(; Y11..., measure="RD")))
const NAMES = ["y6M", "y6R", "y6P", "y11M", "y11P", "y12M", "y12P", "nwI", "nwIs", "caM", "caP", "y11D"]
FN(g; kw...) = funnel(g; draw=false, kw...)
cyc(v, n) = [v[mod1(i, length(v))] for i in 1:n]

@testset "jlfix6" begin

@testset "0. the fits equal R" begin
    @test O["meta"]["metafor"] == "5.3.4"
    for nm in NAMES
        g = FITS[nm]; e = O["est"][nm]
        @test g.k == e["k"] && g.k_f == e["k.f"] && g.k_yi == e["k.yi"] && g.k_all == e["k.all"]
        @test g.beta[1] ≈ e["beta"] rtol=1e-10
        @test collect(Float64, weights(g)) ≈ fl(e["weights"]) rtol=1e-12       # weights() itself: k values, as in R
    end
    @test count(nm -> FITS[nm].k_yi < FITS[nm].k, NAMES) == 12                 # every fit has studies without an estimate
end

@testset "1. funnel(yaxis=\"wi\"), studies without an estimate" begin
    for nm in NAMES
        g = FITS[nm]
        r = check("WI." * nm, () -> FN(g; yaxis="wi"))
        r === nothing && continue
        p = [c for c in r.trace if c.fn == "points"][1].args
        @test length(p["x"]) == length(p["y"]) == g.k_yi                       # one height for each point
        @test length(r.x) == length(r.y) == length(r.slab) == g.k_yi
        @test collect(Float64, r.y) == collect(Float64, weights(g))[1:g.k_yi]  # R's rule: the first k.yi weights, in order
    end
    check("WI.y6M.label", () -> FN(FITS["y6M"]; yaxis="wi", label="all", legend=true))
    check("WI.y6P.vec", () -> FN(FITS["y6P"]; yaxis="wi", pch=cyc([21.0, 22.0, 23.0, 24.0], 22), col=cyc(["red", "blue"], 22), bg=cyc(["gray80", "white"], 22), label=3))
    check("WI.y11M.atransf", () -> FN(FITS["y11M"]; yaxis="wi", atransf=exp, level=[90, 99], refline=0))
    check("WI.y12P.ylim", () -> FN(FITS["y12P"]; yaxis="wi", ylim=[0, 30], digits=[1.0, 1.0]))      # R: c(1, 1) is a double vector
    check("WI.nwI.slab", () -> FN(FITS["nwI"]; yaxis="wi", slab=["S $i" for i in 1:9], label="out"))
    check("WI.caM.back", () -> FN(FITS["caM"]; yaxis="wi", back="white", shade="gray90", hlines="gray70"))
    check("SEI.y6M", () -> FN(FITS["y6M"]))                                    # other axes: no warning in R, none here
    check("NI.y11P", () -> FN(FITS["y11P"]; yaxis="ni"))
end

# 256-bit sum of the Gauss series (converges for x below 1; used where it needs few terms)
function f21_big(a, b, c, x)
    setprecision(BigFloat, 256) do
        a = big(a); b = big(b); c = big(c); x = big(x); term = big(1.0); s = big(1.0); n = 0
        while abs(term) > big(1e-45) * abs(s)
            term *= (a + n) * (b + n) / ((c + n) * (n + 1)) * x; s += term; n += 1
        end
        s
    end
end
pna(v) = Float64[z == "NA" ? NaN : parse(Float64, z) for z in v]
relerr(a, b) = Float64.(abs.(a .- b) ./ abs.(b))
function ucor(nm)
    U = O["ucor"][nm]; ri = pna(U["ri"]); ni = Float64.(U["ni"])
    eL = quiet(() -> escalc("UCOR"; ri=ri, ni=ni)); eU = quiet(() -> escalc("UCOR"; ri=ri, ni=ni, vtype="UB"))
    f(v) = Float64[ismissing(z) ? NaN : z for z in v]
    (ri=ri, ni=ni, yi=f(eL.yi), vi=f(eL.vi), ub=f(eU.vi), Ryi=pna(U["yi"]), Rvi=pna(U["vi"]), Rub=pna(U["vi_ub"]),
     gF1=pna(U["gF1"]), gF2=pna(U["gF2"]), iF1=pna(U["iF1"]), iF2=pna(U["iF2"]),
     F1=[MP._Fcalc(1/2, 1/2, (n - 2) / 2, 1 - r^2, r^2) for (r, n) in zip(ri, ni)],
     F2=[MP._Fcalc(1, 1, n / 2, 1 - r^2, r^2) for (r, n) in zip(ri, ni)])
end
# the unbiased variance from the two quadrature values
ub_ref(u) = (u.ri .* u.iF1) .^ 2 .- (1 .- (u.ni .- 3) ./ (u.ni .- 2) .* (1 .- u.ri .^ 2) .* u.iF2)

@testset "2. escalc(\"UCOR\"): the hypergeometric factors" begin
    @testset "small ni, correlation close to zero (the old series stopped after 2e7 terms)" begin
        u = ucor("small"); has = .!isnan.(u.iF1)
        @test length(u.ri) == 78 && count(has) == 72                           # no quadrature value for abs(ri) = 1e-9
        @test maximum(relerr(u.F1[has], u.iF1[has])) < 1e-13
        @test maximum(relerr(u.F2[has], u.iF2[has])) < 1e-13
        @test maximum(relerr(u.yi[has], u.ri[has] .* u.iF1[has])) < 1e-13
        @test u.ub[has] ≈ ub_ref(u)[has] rtol=1e-11
        @test u.vi[has] ≈ (1 .- (u.ri[has] .* u.iF1[has]) .^ 2) .^ 2 ./ (u.ni[has] .- 1) rtol=1e-13
        # the rows of the report: ni = 5, abs(ri) from 1e-5 to 1e-3. R is right there, and now the two agree
        rows = findall(i -> u.ni[i] == 5 && 1e-5 <= abs(u.ri[i]) <= 1e-3, eachindex(u.ri))
        @test length(rows) == 5
        @test maximum(relerr(u.gF1[rows], u.iF1[rows])) < 1e-10                # R against the quadrature
        @test u.yi[rows] ≈ u.Ryi[rows] rtol=1e-10
        @test u.ub[rows] ≈ u.Rub[rows] rtol=1e-10
        @test u.vi[rows] ≈ u.Rvi[rows] rtol=1e-12
        # every row where gsl agrees with the quadrature: equal to R
        ok = findall(i -> has[i] && relerr(u.gF1, u.iF1)[i] < 1e-10 && relerr(u.gF2, u.iF2)[i] < 1e-10, eachindex(u.ri))
        @test length(ok) >= 55
        @test u.yi[ok] ≈ u.Ryi[ok] rtol=1e-10
        @test u.vi[ok] ≈ u.Rvi[ok] rtol=1e-12
        @test u.ub[ok] ≈ u.Rub[ok] rtol=1e-9
        # abs(ri) = 1e-9: the factor is the value at x = 1 less a term below 1e-8; closed forms for ni = 5 and 6
        z = findall(!, has)
        at1(n) = exp(MP.loggamma((n - 2) / 2) + MP.loggamma((n - 4) / 2) - 2 * MP.loggamma((n - 3) / 2))
        @test all(i -> -1e-14 <= at1(u.ni[i]) - u.F1[i] <= 2e-8, z)                # -1e-14: rounding of at1()
        i5 = z[findfirst(i -> u.ni[i] == 5, z)]; i6 = z[findfirst(i -> u.ni[i] == 6, z)]
        @test u.F1[i5] ≈ pi / 2 - 1e-9 rtol=1e-15                              # asin(sqrt(x)) / sqrt(x), x = 1 - ri^2
        @test u.F2[i6] ≈ 2 + 2e-18 * (2 * log(1e-9) + 1) rtol=1e-15            # -log(1 - x) / x
    end
    @testset "even ni of 8 to 22, abs(ri) up to 0.06 (gsl::hyperg_2F1() is too large)" begin
        u = ucor("gslbad")
        @test length(u.ri) == 48 && !any(isnan, u.iF1)
        @test maximum(relerr(u.F1, u.iF1)) < 1e-13 && maximum(relerr(u.F2, u.iF2)) < 1e-13
        @test count(relerr(u.gF1, u.iF1) .> 1e-8) >= 40                        # R's factor is off in most of these rows
        @test all(i -> relerr(u.gF1, u.iF1)[i] < 1e-8 || u.gF1[i] > u.iF1[i], 1:48)       # and always too large
        @test maximum(relerr(u.gF1, u.iF1)) > 1e-3
        @test maximum(relerr(u.yi, u.ri .* u.iF1)) < 1e-13
        @test u.ub ≈ ub_ref(u) rtol=1e-11
    end
    @testset "wide grid (ni from 5 to 40001, abs(ri) from 1e-6 to 0.9999)" begin
        u = ucor("wide")
        @test length(u.ri) == 121 && !any(isnan, u.iF1)
        @test maximum(relerr(u.F1, u.iF1)) < 1e-11 && maximum(relerr(u.F2, u.iF2)) < 1e-11
        @test u.yi ≈ u.Ryi rtol=1e-10
        @test u.vi ≈ u.Rvi rtol=1e-12
        @test u.ub ≈ u.Rub rtol=1e-9
        big1 = [f21_big(0.5, 0.5, (n - 2) / 2, 1 - big(r)^2) for (r, n) in zip(u.ri, u.ni) if abs(r) >= 0.1]
        @test maximum(relerr([u.F1[i] for i in eachindex(u.ri) if abs(u.ri[i]) >= 0.1], big1)) < 1e-13
    end
    @testset "ni that is not a whole number; ri of 0, 1 and -1; ni below 5" begin
        u = ucor("frac")
        @test maximum(relerr(u.F1, u.iF1)) < 1e-13 && maximum(relerr(u.F2, u.iF2)) < 1e-13
        @test u.yi ≈ u.Ryi rtol=1e-12
        @test u.ub ≈ u.Rub rtol=1e-10
        e = ucor("edge")
        @test isnan.(e.yi) == isnan.(e.Ryi) && isnan.(e.ub) == isnan.(e.Rub)
        k = .!isnan.(e.Ryi)
        @test e.yi[k] ≈ e.Ryi[k] rtol=1e-12 atol=1e-300
        @test e.ub[k] ≈ e.Rub[k] rtol=1e-11 atol=1e-13
        # the stated limit: g - a - b within 1e-3 of a whole number (not one) and x above 0.9 uses the Gauss series;
        # just outside that band the connection formula is used. Both against the 256-bit sum.
        for (n, x) in ((8.001, 0.95), (8.001, 0.99), (10.0015, 0.93), (8.004, 0.99), (7.99, 0.999), (6.5, 0.9999), (5.004, 0.999))
            @test Float64(relerr(MP._Fcalc(1/2, 1/2, (n - 2) / 2, x), f21_big(0.5, 0.5, (n - 2) / 2, x))) < 1e-11
            @test Float64(relerr(MP._Fcalc(1, 1, n / 2, x), f21_big(1, 1, n / 2, x))) < 1e-11
        end
        # the two branches join at x = 0.9 and at g = 30
        for n in (5.0, 6.0, 9.0, 12.0, 61.0, 62.0, 63.0, 64.0), x in (0.9, prevfloat(0.9), nextfloat(0.9), 0.97)
            @test Float64(relerr(MP._Fcalc(1/2, 1/2, (n - 2) / 2, x), f21_big(0.5, 0.5, (n - 2) / 2, x))) < 1e-13
            @test Float64(relerr(MP._Fcalc(1, 1, n / 2, x), f21_big(1, 1, n / 2, x))) < 1e-13
        end
        @test isnan(MP._Fcalc(1/2, 1/2, 1.0, 0.5)) && isnan(MP._Fcalc(1, 1, 2.0, 0.99)) && isnan(MP._Fcalc(1, 1, NaN, 0.5))
        @test MP._Fcalc(1, 1, 40.0, 1.0) ≈ 39 / 38 rtol=1e-14                 # Gauss's value at x = 1, g above 30
        @test MP._Fcalc(1, 1, 3.0, 1.0) ≈ 2 rtol=1e-14
    end
end

end
