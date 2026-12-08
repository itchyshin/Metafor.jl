# SPDX-License-Identifier: GPL-2.0-only
# Points left open by the independent check of runtests_jlfix5.jl and runtests_jlfix6.jl, each against fresh R 5.3-4
# output:
#   1. funnel(yi, vi; subset=) (R: funnel.default()) follows R's .chksubset(): a logical subset with NA, of the wrong
#      length, a numeric subset that is unordered, repeated, not whole, negative, with zeros or NA
#   2. an infinite outcome together with a moderator: EE / FE stop with R's message (from lm() in the R^2 step), or
#      with R's other message for test="knha"; without an intercept, and for GENQ, R's fit (beta of +-Inf or NaN)
#   3. corners of the subset check: a numeric vector that holds only missing values is numeric; Inf in a subset
#      gives R's error
#   4. rma_mh() / rma_peto(): the same check, so "Stopped because k = 0 after subsetting." when nothing is left
#   5. escalc("UCOR"): the bound of the hypergeometric factors for a sample size within 1e-3 of a whole number, and
#      the range of gsl's value at x = 1
# Oracle: oracle_jlfix7/oracle-jlfix7.json (make_jlfix7.R; the data are stored in it).
# Tolerance: rtol 1e-10 for the plotted values and for the fits (closed forms), 1e-8 for the rma_mh / rma_peto and DL
# fits; k, the rows used, NaN / Inf and the error messages exact. 2F1 against a 256-bit sum: 2e-11 in the band of
# sample sizes named in 5, 1e-13 outside it.
# One input is not R's on purpose: a finite subset value beyond R's integer range (1e10), see "deliberate" below.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix7.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix7", "oracle-jlfix7.json"))
quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "NaN" ? NaN : u == "Inf" ? Inf : u == "-Inf" ? -Inf : Float64(u)
fl(v) = Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
errmsg(f) = try quiet(f); "NO ERROR" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
# equal as R values: NaN with NaN, Inf with Inf of the same sign, otherwise to rtol
same(a, b; rtol) = length(a) == length(b) &&
    all(i -> (isnan(a[i]) && isnan(b[i])) || a[i] == b[i] || (isfinite(a[i]) && isfinite(b[i]) && isapprox(a[i], b[i]; rtol=rtol, atol=1e-12)), eachindex(a))
getv(r, f) = (v = getproperty(r, f); v = (v === nothing || v === missing) ? [NaN] : v isa Number ? [v] : vec(collect(v));
              Float64[(z === missing || z === nothing) ? NaN : Float64(z) for z in v])
@test O["version"] == "5.3.4"

const D = O["data"]
const DAT = (yi=fl(D["yi"]), vi=fl(D["vi"]), ni=fl(D["ni"]), ai=Int.(D["ai"]), n1i=Int.(D["n1i"]), ci=Int.(D["ci"]), n2i=Int.(D["n2i"]),
             x1i=Int.(D["x1i"]), t1i=Int.(D["t1i"]), x2i=Int.(D["x2i"]), t2i=Int.(D["t2i"]), lab=String.(D["lab"]))
const K = 11

# the same subsets as in make_jlfix7.R
const SUB = Dict{String,Any}(
    "L_na"       => Union{Missing,Bool}[true, true, missing, false, true, true, missing, true, true, false, true],
    "L_long"     => trues(12),
    "L_short"    => [true, false, true, true],
    "L_one"      => [true],
    "L_oneNA"    => [missing],
    "L_allNA"    => fill(missing, 11),
    "L_allF"     => falses(11),
    "N_order"    => [10, 2, 7, 7, 4, 11, 1, 9],
    "N_dup"      => [3, 3, 3, 8, 6, 6, 1],
    "N_half"     => [0.5, 1.5, 2.5, 6.5, 8.49, 9.51, 4],
    "N_neg"      => [-4, -9, -9, -1],
    "N_neghalf"  => [-1.5, -2.5, -10.6, -0.3],
    "N_zero"     => [0, 3, 0, 6, 8, 11, 2],
    "N_zeroNA"   => [missing, 0, 5, 6, 7, 9, missing, 1],
    "N_allzero"  => [0, 0, 0],
    "N_above"    => [2, 12],
    "N_negabove" => [-12, -3],
    "N_mixed"    => [4, -2, 6],
    "N_none"     => -(1:11),
    "N_small"    => [0.2, -0.4, 0.49],
    "N_boolnum"  => Any[true, 3, 6, 8, 10, 11],
    "N_NAreal"   => Union{Missing,Float64}[missing, missing, missing],
    "N_NAint"    => Union{Missing,Int}[missing, missing],
    "N_NaN"      => [NaN, NaN],
    "N_inf"      => [2, 5, Inf],
    "N_ninf"     => [-Inf, -3],
    "N_infonly"  => [Inf],
    "N_infneg"   => [-2, Inf],
    "N_infmix"   => [3, -4, Inf],
    "N_infNA"    => [missing, Inf, 0],
    "N_big"      => [2, 1e10])
# other Julia spellings of the same subset
const ALT = Dict{String,Any}(
    "L_na"      => Any[true, true, missing, false, true, true, missing, true, true, false, true],
    "L_oneNA"   => Union{Missing,Bool}[missing],
    "N_zeroNA"  => [NaN, 0, 5, 6, 7, 9, NaN, 1],
    "N_NAreal"  => Union{Missing,Float32}[missing, missing, missing],
    "N_inf"     => Any[2, 5, Inf],
    "N_infonly" => Inf,
    "N_infNA"   => [NaN, Inf, 0],
    "N_order"   => (10, 2, 7, 7, 4, 11, 1, 9))
# deliberate: R turns 1e10 into an integer NA and then stops by accident with "missing value where TRUE/FALSE needed";
# the message here names the cause
const DELIB = Dict("N_big" => "Argument 'subset' includes values larger than k = $K.")
rmsg(n, o) = haskey(DELIB, n) ? DELIB[n] : o["msg"]

const CALLS = Dict{String,Function}(
    "fun_sei" => S -> funnel(DAT.yi, DAT.vi; subset=S, draw=false),
    "fun_ni"  => S -> funnel(DAT.yi, DAT.vi; ni=DAT.ni, subset=S, yaxis="ni", slab=DAT.lab, draw=false),
    "fun_wi"  => S -> funnel(DAT.yi; sei=sqrt.(DAT.vi), subset=S, yaxis="wi", draw=false),
    "uni"     => S -> rma(:yi, :vi; data=DAT, subset=S, method="DL"),
    "mh_or"   => S -> rma_mh(; measure="OR", ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=DAT, subset=S),
    "mh_irr"  => S -> rma_mh(; measure="IRR", x1i=:x1i, t1i=:t1i, x2i=:x2i, t2i=:t2i, data=DAT, subset=S),
    "peto"    => S -> rma_peto(; ai=:ai, n1i=:n1i, ci=:ci, n2i=:n2i, data=DAT, subset=S))

function check_sub(n, c, o, S)
    f = () -> CALLS[c](S)
    if !o["ok"]
        @test errmsg(f) == rmsg(n, o)
        return
    end
    r = try quiet(f) catch e; e end
    @test !(r isa Exception)
    r isa Exception && (@info "unexpected error" n c sprint(showerror, r); return)
    if startswith(c, "fun")
        @test same(Float64.(r.x), fl(o["x"]); rtol=1e-10)
        @test same(Float64.(r.y), fl(o["y"]); rtol=1e-10)
        @test String.(r.slab) == String[string(s) for s in (o["slab"] isa AbstractVector ? o["slab"] : [o["slab"]])]
    else
        @test r.k == o["k"]
        @test r.ids[r.not_na] == Int.(o["rows"])
        @test same(getv(r, :beta), fl(o["beta"]); rtol=1e-8)
        @test same(getv(r, :se), fl(o["se"]); rtol=1e-8)
        c == "uni" && @test same([Float64(r.tau2)], fl(o["vc"]); rtol=1e-8)
    end
end

@testset "1, 3, 4. subset in funnel() of plain vectors, rma(), rma_mh(), rma_peto()" begin
    @test length(O["sub"]) == length(SUB) == 31
    for c in ("fun_sei", "fun_ni", "fun_wi", "uni", "mh_or", "mh_irr", "peto")
        @testset "$c" begin
            for n in sort(collect(keys(SUB)))
                @testset "$n" begin
                    check_sub(n, c, O["sub"][n][c], SUB[n])
                    haskey(ALT, n) && check_sub(n, c, O["sub"][n][c], ALT[n])
                end
            end
        end
    end
    # R's outcomes, so that a change of the oracle cannot empty the test: 9 subsets give a plot / fit
    @test count(n -> O["sub"][n]["fun_sei"]["ok"], collect(keys(SUB))) == 9
    @test count(O["sub"][n]["mh_or"]["msg"] == "Stopped because k = 0 after subsetting." for n in keys(SUB) if !O["sub"][n]["mh_or"]["ok"]) == 8
    @test all(O["sub"][n][c]["msg"] == "missing value where TRUE/FALSE needed" for n in ("N_inf", "N_ninf", "N_infonly", "N_infneg", "N_infNA", "N_big") for c in keys(CALLS))
end

@testset "3. the helper itself" begin
    ix(s, k=K) = MP._subset_idx(s, k)
    msg(s, k=K) = errmsg(() -> MP._subset_idx(s, k))
    k0 = "Stopped because k = 0 after subsetting."
    len(n) = "Length of the 'subset' argument ($n) is not of length k = $K."
    # numeric by its element type although every value is missing (R: c(NA_real_, NA_real_), c(NA_integer_))
    @test msg(Union{Missing,Float64}[missing, missing]) == k0
    @test msg(Union{Missing,Int}[missing]) == k0
    @test msg([NaN, NaN, NaN]) == k0
    @test msg(Union{Missing,Float64}[missing, NaN]) == k0
    # logical: R's NA and c(NA, NA) are logical vectors
    @test msg([missing, missing]) == len(2)
    @test msg(Any[missing, missing]) == len(2)
    @test msg(missing) == len(1)
    @test msg(Union{Missing,Bool}[missing]) == len(1)
    @test msg(fill(missing, K)) == k0
    @test ix(Union{Missing,Bool}[i == 4 ? missing : isodd(i) for i in 1:K]) == [1, 3, 5, 7, 9, 11]
    # a numeric type with values is numeric as before
    @test ix(Union{Missing,Float64}[missing, 2.5, 7.0, 2.0]) == [2, 7]
    @test ix(Union{Missing,Int}[missing, -3, -3, -11]) == [1, 2, 4, 5, 6, 7, 8, 9, 10]
    # Inf: R's as.integer() gives NA, and `if (any(x > 0L) && any(x < 0L))` stops unless both signs are present
    na = "missing value where TRUE/FALSE needed"
    for s in ([Inf], [-Inf], [1, Inf], [-1, Inf], [1, -Inf], [Inf, -Inf], [0, Inf], [missing, -Inf], Any[true, Inf], [12, Inf], Float32[Inf, 2])
        @test msg(s) == na
    end
    @test msg([1, -1, Inf]) == "Cannot mix positive and negative values in 'subset' argument."
    @test msg([-Inf, 3, -2]) == "Cannot mix positive and negative values in 'subset' argument."
    # no InexactError for any real value
    for s in ([1e10], [-1e10], [1e300], [2, -1e19], [big(10)^30], [2.0^63])
        m = msg(s)
        @test m == "Argument 'subset' includes values larger than k = $K." || m == "Cannot mix positive and negative values in 'subset' argument."
    end
    @test msg([2, -1e19]) == "Cannot mix positive and negative values in 'subset' argument."
end

const INF = O["inf"]
function fit_inf(key)
    parts = split(key, "|"); cn = parts[1]; m = String(parts[2]); var = length(parts) == 3 ? parts[3] : ""
    c = INF["cases"][cn]; yi = fl(c["yi"]); vi = fl(c["vi"]); x = fl(c["x"])
    kw = Dict{Symbol,Any}(:method => m, :mods => reshape(x, :, 1))
    (m == "GENQ" || var in ("wts", "noint_wts")) && (kw[:weights] = 1 ./ (vi .+ 0.05))
    var in ("noint", "noint_wts") && (kw[:intercept] = false)
    var == "noint_wts" && (kw[:mods] = hcat(x, x .^ 2))
    var == "unw" && (kw[:weighted] = false)
    var == "knha" && (kw[:test] = "knha")
    () -> rma(yi, vi; kw...)
end
const FIELDS = ((:beta, "beta"), (:se, "se"), (:tau2, "tau2"), (:zval, "zval"), (:pval, "pval"), (:ci_lb, "ci.lb"), (:ci_ub, "ci.ub"),
                (:QE, "QE"), (:QEp, "QEp"), (:QM, "QM"), (:QMp, "QMp"), (:I2, "I2"))

@testset "2. an infinite outcome with a moderator" begin
    res = INF["res"]
    @test length(res) == 5 * 27
    nerr = Ref(0); ninf = Ref(0); nnan = Ref(0); nfin = Ref(0)
    for key in sort(collect(keys(res)))
        o = res[key]; f = fit_inf(key)
        @testset "$key" begin
            if !o["ok"]
                nerr[] += 1
                @test errmsg(f) == o["msg"]
            else
                r = try quiet(f) catch e; e end
                @test !(r isa Exception)
                r isa Exception && (@info "unexpected error" key sprint(showerror, r); return)
                b = fl(o["beta"])
                any(isinf, b) ? (ninf[] += 1) : any(isnan, b) ? (nnan[] += 1) : (nfin[] += 1)
                @test r.k == o["k"]
                for (jf, rn) in FIELDS
                    ok = same(getv(r, jf), fl(o[rn]); rtol=1e-10)
                    ok || @info "field differs" key rn R=o[rn] jl=getv(r, jf)
                    @test ok
                end
            end
        end
    end
    # R's outcomes for the 4 inputs with an infinite outcome (108 calls) and the finite one (27 fits)
    @test (nerr[], ninf[], nnan[], nfin[]) == (84, 15, 9, 27)
    lm = "error in evaluating the argument 'object' in selecting a method for function 'summary': NA/NaN/Inf in 'y'"
    @test count(o -> !o["ok"] && o["msg"] == lm, collect(values(res))) == 24      # EE and FE: plain, weights, unweighted
    for cn in ("p3", "n1", "pp", "pn"), m in ("EE", "FE")
        @test res["$cn|$m"]["msg"] == lm && errmsg(fit_inf("$cn|$m")) == lm
    end
    @test fl(res["p3|GENQ"]["beta"]) == [Inf, -Inf] && quiet(fit_inf("p3|GENQ")).beta == [Inf, -Inf]
    @test fl(res["n1|GENQ"]["beta"]) == [-Inf, Inf] && quiet(fit_inf("n1|GENQ")).beta == [-Inf, Inf]
    @test all(isnan, quiet(fit_inf("pp|GENQ")).beta) && all(isnan, fl(res["pp|GENQ"]["beta"]))
    # a NaN outcome is a missing study, with or without a moderator: no error from the R^2 step
    g = quiet(() -> rma([0.2, 0.7, NaN, -0.1, 0.4, 0.9], [0.08, 0.15, 0.3, 0.06, 0.2, 0.11]; mods=reshape([2.0, 5, 1, 4, 3, 6], :, 1), method="FE"))
    @test g.k == 5 && all(isfinite, g.beta)
end

# 2F1 by its series in 256-bit arithmetic (x < 1)
function f21_big(a, b, g, x)
    setprecision(BigFloat, 256) do
        a = big(a); b = big(b); g = big(g); x = big(x)
        term = big(1.0); s = big(1.0); n = 0
        while true
            term *= (a + n) * (b + n) / ((g + n) * (n + 1)) * x
            s += term; n += 1
            (abs(term) <= big(1e-40) * abs(s) || n > 3_000_000) && break
        end
        s
    end
end
relerr(a, b) = Float64(abs(a - b) / abs(b))

@testset "5. escalc(\"UCOR\"): stated accuracy of the factors, and gsl's value at x = 1" begin
    # a sample size within 1e-3 of a whole number (not one), x above 0.9: Gauss series. Stated bound 2e-11
    # (measured in the independent check: 7.1e-12 for the first factor and 1.12e-11 for the second, at ni = 8.0004)
    e1 = Float64[]; e2 = Float64[]
    for n in (8.0004, 9.999, 6.0007, 12.0005, 7.9995), r in (0.02, 0.1, 0.25, 0.3)
        x = 1 - r^2
        push!(e1, relerr(MP._Fcalc(1/2, 1/2, (n - 2) / 2, x, r^2), f21_big(0.5, 0.5, (n - 2) / 2, 1 - big(r)^2)))
        push!(e2, relerr(MP._Fcalc(1, 1, n / 2, x, r^2), f21_big(1, 1, n / 2, 1 - big(r)^2)))
    end
    @test maximum(e1) < 2e-11 && maximum(e2) < 2e-11
    # whole sample sizes and sample sizes outside the band: 1e-13
    e = Float64[]
    for n in (5, 6, 7, 8, 13, 22, 40, 5.3, 7.5, 8.002, 9.99, 31.9), r in (0.02, 0.1, 0.3, 0.6, 0.95)
        x = 1 - r^2
        push!(e, relerr(MP._Fcalc(1/2, 1/2, (n - 2) / 2, x, r^2), f21_big(0.5, 0.5, (n - 2) / 2, 1 - big(r)^2)))
        push!(e, relerr(MP._Fcalc(1, 1, n / 2, x, r^2), f21_big(1, 1, n / 2, 1 - big(r)^2)))
    end
    @test maximum(e) < 1e-13
    # gsl returns its value at x = 1 whenever 1 - x < 1000 * eps, that is for abs(ri) below 4.71e-7 (measured in R by
    # the independent check: 4.7116e-7; not 3e-7). Fresh R values on both sides of the edge:
    G = O["gsl"]; pf(v) = parse.(Float64, v)
    ri = pf(G["ri"]); ni = Float64.(G["ni"]); Ryi = pf(G["yi"]); RF = pf(G["F1"]); Rat1 = pf(G["F1at1"])
    @test length(ri) == 120 && G["gsl"] == "2.1.9"
    below = abs.(ri) .< 4.715e-7
    @test count(below) == 72
    @test RF[below] == Rat1[below]                                             # bit for bit the value at 1
    @test all(RF[.!below] .< Rat1[.!below])
    @test 4.71e-7 < sqrt(1000 * eps(Float64)) < 4.72e-7
    e = quiet(() -> escalc("UCOR"; ri=ri, ni=ni)); eu = quiet(() -> escalc("UCOR"; ri=ri, ni=ni, vtype="UB"))
    yi = Float64.(e.yi); d = abs.(Ryi .- yi) ./ abs.(yi)
    # above the edge R and the value here agree
    @test maximum(d[.!below]) < 1e-10
    @test Float64.(e.vi) ≈ pf(G["vi"]) rtol=1e-12
    @test Float64.(eu.vi)[.!below] ≈ pf(G["vi_ub"])[.!below] rtol=1e-9 atol=1e-15
    # below it, ni = 5: R is too large by 0.64 * abs(ri) (relative), 3.0e-7 at the edge; for ni of 6 and more the
    # difference is below 1e-10
    b5 = below .& (ni .== 5)
    @test d[b5] ≈ 2 / pi .* abs.(ri[b5]) rtol=1e-4
    @test 2.99e-7 < maximum(d[b5]) < 3.01e-7
    @test all((Ryi[b5] .> 0) .== (ri[b5] .> 0)) && all(abs.(Ryi[b5]) .> abs.(yi[b5]))
    @test maximum(d[below .& (ni .>= 6)]) < 1e-10
    @test maximum(abs.(Float64.(eu.vi)[b5] .- pf(G["vi_ub"])[b5])) < 1.5e-6        # vtype="UB", ni = 5: absolute
    # ni = 5: the closed form is asin(sqrt(x)) / sqrt(x) (pi / 2 at x = 1), which the value here follows
    for r in (1e-7, 3e-7, 4.5e-7, 4.71e-7)
        F = MP._Fcalc(1/2, 1/2, 1.5, 1 - r^2, r^2)
        exact = Float64(asin(sqrt(1 - big(r)^2)) / sqrt(1 - big(r)^2))
        @test F ≈ exact rtol=1e-14
    end
    y = quiet(() -> escalc("UCOR"; ri=[4.71e-7, -4.71e-7], ni=[5, 5]))
    @test Float64.(y.yi) ≈ [1, -1] .* 4.71e-7 .* Float64(asin(sqrt(1 - big(4.71e-7)^2)) / sqrt(1 - big(4.71e-7)^2)) rtol=1e-14
end

# ---------------------------------------------------------------------------------------------------------------
# 6. Points of the docs audit of 1 Dec (DOCSAUDIT-julia.md, section 6.1), each against fresh R output (dat.bcg):
#    cumul() of a fit made with subset; the digits of a fit in cumul, leave1out, confint, regtest, ranktest, blup,
#    selection models and rma_mh / rma_peto; coef, vcov, predict, anova of a robust() result; forest() with a header of
#    one string; predict() with named newmods; the options of a new session; poly() with a named degree; matreg() with
#    one predictor given as a number; leave1out(transf=) without the se column; plot of a selection model with col.
#    Text is compared line by line with R's print() (trailing blanks and empty first / last lines aside).
const A = O["audit"]
const MFOPT_AT_START = getmfopt()             # read before anything in this file could change the options
const BCG = MP.load_dataset("dat.bcg")
const BD = let e = quiet(() -> escalc("RR"; ai=BCG.tpos, bi=BCG.tneg, ci=BCG.cpos, di=BCG.cneg))
    (yi=Float64.(e.yi), vi=Float64.(e.vi), ablat=Float64.(BCG.ablat), year=Float64.(BCG.year), tpos=Float64.(BCG.tpos), tneg=Float64.(BCG.tneg),
     cpos=Float64.(BCG.cpos), cneg=Float64.(BCG.cneg))
end
lines_of(s::AbstractString) = (l = rstrip.(split(s, "\n")); a = findfirst(!isempty, l); b = findlast(!isempty, l); a === nothing ? String[] : String.(l[a:b]))
rlines(v) = lines_of(join(v isa AbstractVector ? v : [v], "\n"))
jtext(x) = lines_of(sprint(show, MIME"text/plain"(), x))
function sametext(x, r)
    a = jtext(x); b = rlines(r)
    a == b && return true
    i = findfirst(j -> j > length(a) || j > length(b) || a[j] != b[j], 1:max(length(a), length(b)))
    @info "text differs" line=i jl=get(a, i, "<none>") R=get(b, i, "<none>")
    false
end

@testset "6a. cumul() of a fit made with subset" begin
    @test BD.yi ≈ fl(A["yi"]) rtol=1e-12
    mask = [i != 4 for i in 1:13]
    mhkw = (ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=BD)
    calls = Dict{String,Function}(
        "logical"  => () -> cumul(rma(:yi, :vi; data=BD, subset=mask)),
        "integer"  => () -> cumul(rma(:yi, :vi; data=BD, subset=[1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 13])),
        "order"    => () -> cumul(rma(:yi, :vi; data=BD, subset=mask); order=BD.year),
        "orderdec" => () -> cumul(rma(:yi, :vi; data=BD, subset=[2, 5, 6, 9, 11, 13], method="DL"); order=BD.ablat, decreasing=true),
        "mh"       => () -> cumul(rma_mh(; measure="RR", mhkw..., subset=mask)),
        "mh_order" => () -> cumul(rma_mh(; measure="OR", mhkw..., subset=mask); order=BD.year),
        "peto"     => () -> cumul(rma_peto(; mhkw..., subset=[-1, -13]); order=BD.ablat),
        "badlen"   => () -> cumul(rma(:yi, :vi; data=BD, subset=mask); order=BD.year[mask]))
    @test length(A["cumul"]) == length(calls)
    for (n, f) in calls
        o = A["cumul"][n]
        @testset "$n" begin
            if !o["ok"]
                @test errmsg(f) == o["msg"]
                continue
            end
            r = try quiet(f) catch e; e end
            @test !(r isa Exception)
            r isa Exception && (@info "unexpected error" n sprint(showerror, r); continue)
            @test length(r["estimate"]) == o["k"]
            for c in ("estimate", "se", "zval", "pval", "ci.lb", "ci.ub", "Q", "Qp", "I2", "H2")
                @test same(Float64.(r[c]), fl(o[c]); rtol=1e-6)
            end
            haskey(r, "tau2") && @test isapprox(Float64.(r["tau2"]), fl(o["tau2"]); rtol=1e-5, atol=1e-8)
            @test r["slab"] == parse.(Int, String.(o["slab"]))     # R: default labels are integers
            @test sametext(r, o["text"])
        end
    end
    # the same for the function behind the cumulative forest plot
    p = quiet(() -> MP.cumul_plot_data(rma(:yi, :vi; data=BD, subset=mask); order=BD.year))
    @test same(Float64.(p.estimate), fl(A["cumul"]["order"]["estimate"]); rtol=1e-6)
end

@testset "6b. the digits of a fit are those of the results made from it" begin
    Dg = A["digits"]
    r3 = quiet(() -> rma(:yi, :vi; data=BD, digits=3))
    sel3 = quiet(() -> selmodel(r3; type="logistic"))
    mhkw = (ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=BD)
    @test sametext(quiet(() -> cumul(r3)), Dg["cumul"])
    @test sametext(quiet(() -> leave1out(r3)), Dg["leave1out"])
    @test sametext(quiet(() -> confint(r3)), Dg["confint"])
    @test sametext(quiet(() -> regtest(r3)), Dg["regtest"])
    @test sametext(quiet(() -> ranktest(r3)), Dg["ranktest"])
    @test sametext(quiet(() -> blup(r3)), Dg["blup"])
    @test sametext(sel3, Dg["selmodel"])
    @test sametext(quiet(() -> predict(sel3)), Dg["predsel"])
    @test sametext(quiet(() -> rma_mh(; measure="RR", mhkw..., digits=2)), Dg["mh2"])
    @test sametext(quiet(() -> rma_peto(; mhkw..., digits=1)), Dg["peto1"])
    @test sametext(quiet(() -> cumul(rma_mh(; measure="RR", mhkw..., digits=2))), Dg["cumul_mh2"])
    # an explicit digits argument still wins
    @test sametext(quiet(() -> leave1out(r3; digits=5)), Dg["l1o_arg5"])
    @test sametext(quiet(() -> cumul(r3; digits=2)), Dg["cumul_arg2"])
    # a fit without digits prints 4 decimals as before
    r4 = quiet(() -> rma(:yi, :vi; data=BD))
    @test any(l -> occursin("-0.7071", l), jtext(quiet(() -> leave1out(r4))))
    # leave1out(transf=): R keeps the element 'se' (all NA) and leaves the column out of the printed table
    l1 = quiet(() -> leave1out(r4; transf=exp))
    @test sametext(l1, Dg["l1o_transf"])
    @test "se" in Dg["l1o_transf_names"] && all(isnan, Float64.(l1["se"]))
    @test !occursin(" se ", jtext(l1)[1]) && occursin(" se ", jtext(quiet(() -> leave1out(r4)))[1])
end

@testset "6c. coef, vcov, predict, anova of a robust() result" begin
    Rb = A["robust"]
    clus = [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7]
    rm2 = quiet(() -> rma(:yi, :vi; mods="~ ablat + year", data=BD))
    rb = quiet(() -> robust(rm2; cluster=clus))
    rb0 = quiet(() -> robust(rma(:yi, :vi; data=BD); cluster=clus, adjust=false))
    tol = 1e-6                                   # REML fits: the estimates agree with R to the optimizer's tolerance
    @test Float64.(collect(coef(rb))) ≈ fl(Rb["coef"]) rtol=tol
    @test vec(Matrix(vcov(rb))) ≈ fl(Rb["vcov"]) rtol=1e-5
    @test Float64.(collect(se(rb))) ≈ fl(Rb["se"]) rtol=1e-5
    function pcheck(p, o; rtol=1e-5)
        for (jf, rn) in ((:pred, "pred"), (:se, "se"), (:ci_lb, "ci.lb"), (:ci_ub, "ci.ub"), (:pi_lb, "pi.lb"), (:pi_ub, "pi.ub"))
            @test same(Float64.(getproperty(p, jf)), fl(o[rn]); rtol=rtol)
        end
        @test sametext(p, o["text"])
    end
    pcheck(quiet(() -> predict(rb)), Rb["predict"])
    pcheck(quiet(() -> predict(rb; newmods=[30, 1970])), Rb["predict_new"])
    pcheck(quiet(() -> predict(rb; newmods=[20 1950; 40 1980])), Rb["predict_mat"])
    function acheck(a, o)
        @test a.QM ≈ fl(o["QM"])[1] rtol=1e-5
        @test Float64[a.QMdf...] == fl(o["QMdf"])
        @test a.QMp ≈ fl(o["QMp"])[1] rtol=1e-5
        @test sametext(a, o["text"])
    end
    acheck(quiet(() -> anova(rb)), Rb["anova"])
    acheck(quiet(() -> anova(rb; btt=2)), Rb["anova_btt"])
    @test sametext(quiet(() -> anova(rb; X=[1, 30, 1970])), Rb["anova_X"]["text"])
    @test Float64.(collect(coef(rb0))) ≈ fl(Rb["coef0"]) rtol=tol
    @test vec(Matrix(vcov(rb0))) ≈ fl(Rb["vcov0"]) rtol=1e-5
    pcheck(quiet(() -> predict(rb0)), Rb["predict0"])
    pcheck(quiet(() -> predict(rb0; transf=exp)), Rb["predict0_exp"])
    # not the model-based values of the fit
    @test !isapprox(vec(Matrix(vcov(rb))), vec(Matrix(vcov(rm2))); rtol=1e-3)
end

@testset "6d. forest() with a header of one string" begin
    Fo = A["forest"]
    r0 = quiet(() -> rma(:yi, :vi; data=BD, measure="RR"))
    labels(tr) = String[string(l) for c in tr if c.fn == "text" for l in (c.args["labels"] isa AbstractVector ? c.args["labels"] : [c.args["labels"]]) if l !== missing]
    one = labels(quiet(() -> forest(r0; header="Author(s) and Year", draw=false)).trace)
    tru = labels(quiet(() -> forest(r0; header=true, draw=false)).trace)
    two = labels(quiet(() -> forest(r0; header=["Trial", "RR and interval"], draw=false)).trace)
    @test "Author(s) and Year" in Fo["one"] && "Log[RR] [95% CI]" in Fo["one"] && !("Study" in Fo["one"])     # what R draws
    @test "Author(s) and Year" in one && "Log[RR] [95% CI]" in one && !("Study" in one)
    @test "Study" in tru && "Study" in Fo["true"]
    @test "Trial" in two && "RR and interval" in two && "RR and interval" in Fo["two"]
    @test replace(one, "Author(s) and Year" => "Study") == tru
    tr1 = quiet(() -> forest(r0; header=["Author(s) and Year"], draw=false)).trace
    tr2 = quiet(() -> forest(r0; header="Author(s) and Year", draw=false)).trace
    @test length(tr1) == length(tr2) && all(i -> tr1[i].fn == tr2[i].fn && isequal(tr1[i].args, tr2[i].args), eachindex(tr1))
end

@testset "6e. predict() with named newmods" begin
    Na = A["named"]
    rm2 = quiet(() -> rma(:yi, :vi; mods="~ ablat + year", data=BD))
    rm3 = quiet(() -> rma(:yi, :vi; mods="~ ablat + tpos + tneg", data=BD))
    rm4 = quiet(() -> rma(:yi, :vi; mods="~ ablat + year + tpos", data=BD))
    calls = Dict{String,Function}(
        "both"     => () -> predict(rm2; newmods=(ablat=30, year=1970)),
        "swapped"  => () -> predict(rm2; newmods=(year=1970, ablat=30)),
        "partial"  => () -> predict(rm2; newmods=(y=1970, ab=30)),
        "matrix"   => () -> predict(rm2; newmods=(year=[1950, 1980], ablat=[20, 40])),
        "unknown"  => () -> predict(rm2; newmods=(year=1970, latitude=30)),
        "missing1" => () -> predict(rm2; newmods=(year=1970,)),
        "twice"    => () -> predict(rm2; newmods=["year" => 1970, "yea" => 30]),
        "unnamed"  => () -> predict(rm2; newmods=[30, 1970]),
        "ambig"    => () -> predict(rm3; newmods=(ablat=30, t=10, tn=500)),
        "sub4"     => () -> predict(rm3; newmods=(tn=500, abl=30, tp=10)),
        "sub3"     => () -> predict(rm4; newmods=(tp=10, yr=1970, at=30)))
    @test length(Na) == length(calls)
    for (n, f) in calls
        o = Na[n]
        @testset "$n" begin
            if !o["ok"]
                @test errmsg(f) == o["msg"]
                continue
            end
            p = try quiet(f) catch e; e end
            @test !(p isa Exception)
            p isa Exception && (@info "unexpected error" n sprint(showerror, p); continue)
            for (jf, rn) in ((:pred, "pred"), (:se, "se"), (:ci_lb, "ci.lb"), (:ci_ub, "ci.ub"), (:pi_lb, "pi.lb"), (:pi_ub, "pi.ub"))
                @test isapprox(Float64.(getproperty(p, jf)), fl(o[rn]); rtol=1e-5, atol=1e-7)
            end
        end
    end
    # other spellings of a named vector
    ref = quiet(() -> predict(rm2; newmods=[30, 1970])).pred
    @test quiet(() -> predict(rm2; newmods=Dict("year" => 1970, "ablat" => 30))).pred == ref
    @test quiet(() -> predict(rm2; newmods=[:year => 1970, :ablat => 30])).pred == ref
    @test quiet(() -> predict(rm2; newmods=Dict(:yea => 1970.0, :abla => 30.0))).pred == ref
end

@testset "6f. the options of a new session" begin
    M = A["mfopt"]
    @test MFOPT_AT_START isa AbstractVector && first.(MFOPT_AT_START) == String.(M["names"])
    d = Dict(MFOPT_AT_START)
    @test d["check"] === M["check"] && d["silent"] === M["silent"] && d["space"] === M["space"] && d["theme"] == M["theme"]
    @test M["digits"] === true && getmfopt("digits") === nothing            # no digits option in a new session, in R and here
    @test getmfopt("space") === true && getmfopt("check") === true && getmfopt("theme") == "default"
    # setting one option keeps the others; R's options(metafor = NULL) is reset_mfopt()
    try
        setmfopt(space=false)
        @test getmfopt("space") === false && getmfopt("check") === true && length(getmfopt()) == 4
        MP.reset_mfopt()
        @test getmfopt() === nothing
    finally
        MP._MFOPT[] = MP._mfopt_defaults()
    end
    @test first.(getmfopt()) == String.(M["names"])
end

@testset "6g. poly() with a named degree" begin
    Po = A["poly"]
    forms = Dict("named" => "yi ~ poly(ablat, degree=2, raw=TRUE)", "positional" => "yi ~ poly(ablat, 2, raw=TRUE)",
                 "named3" => "yi ~ poly(ablat, degree=3, raw=TRUE) + year", "named_orth" => "yi ~ poly(ablat, degree=2)")
    for (n, fm) in forms
        o = Po[n]
        @testset "$n" begin
            r = try quiet(() -> rma(fm, :vi; data=BD)) catch e; e end
            @test !(r isa Exception)
            r isa Exception && (@info "unexpected error" n sprint(showerror, r); continue)
            @test r.coefnames == String.(o["names"])
            @test isapprox(r.beta, fl(o["beta"]); rtol=1e-5, atol=1e-9)
            @test isapprox(r.se, fl(o["se"]); rtol=1e-4, atol=1e-9)
            @test isapprox(r.tau2, fl(o["tau2"])[1]; rtol=1e-4, atol=1e-8)
        end
    end
    a = quiet(() -> rma("yi ~ poly(ablat, degree=2, raw=TRUE)", :vi; data=BD)); b = quiet(() -> rma("yi ~ poly(ablat, 2, raw=TRUE)", :vi; data=BD))
    @test a.beta == b.beta && a.se == b.se
end

@testset "6h. matreg() with one predictor given as a number; rma_mv(cvvc=\"varcov\")" begin
    Mr = A["matreg"]
    mcheck(m, o; rtol=1e-10) = begin
        t = m.tab
        for (jf, rn) in ((:beta, "beta"), (:se, "se"), (:pval, "pval"), (:ci_lb, "ci.lb"), (:ci_ub, "ci.ub"))
            @test isapprox(Float64.(getproperty(t, jf)), fl(o[rn]); rtol=rtol, atol=1e-12)
        end
    end
    Rs = [1 0.3 0.5; 0.3 1 0.2; 0.5 0.2 1]
    mcheck(matreg(3, 2; R=Rs, n=40), Mr["scalar_cor"])
    mcheck(matreg(1, 3; R=Rs, n=25), Mr["scalar_cor2"])
    @test sametext(matreg(3, 2; R=Rs, n=40), Mr["scalar_cor"]["text"])
    @test matreg(3, 2; R=Rs, n=40).tab.beta == matreg(3, [2]; R=Rs, n=40).tab.beta
    # R's example (van Houwelingen et al. 2002), with R's own G and coefficients, then with the Julia fit
    G = reshape(fl(Mr["G"]), 2, 2); nl = Int(Mr["nlev"] isa AbstractVector ? Mr["nlev"][1] : Mr["nlev"])
    mcheck(matreg(2, 1; R=G, cov=true, means=fl(Mr["beta"]), n=nl), Mr["scalar"])
    L = Mr["long"]; dl = (study=String.(L["study"]), group=String.(L["group"]), yi=fl(L["yi"]), vi=fl(L["vi"]))
    fitmv(; kw...) = rma_mv(dl.yi, dl.vi; mods="~ 0 + group", random="~ group | study", struct_="UN", data=dl, kw...)
    res = quiet(() -> fitmv(method="ML"))
    @test isapprox(vec(res.G), fl(Mr["G"]); rtol=1e-3)
    mcheck(matreg(2, 1; R=res.G, cov=true, means=vec(res.beta), n=res.g_levels_comb_k[1]), Mr["scalar"]; rtol=1e-3)
    # cvvc="varcov" for this fit: R (without control=list(nearpd=TRUE)) warns that the Hessian cannot be inverted and
    # returns NA for res$vvc. The same here (`vvc` is `nothing`): not a defect of this package. (nearpd=TRUE is not available here.)
    @test Mr["vvc_na"] === true && Mr["vvc_reml_na"] === true
    @test String.(Mr["vvc_warn"]) == fill("Error when trying to invert the Hessian.", 2)
    for meth in ("ML", "REML")
        logs, rv = Test.collect_test_logs(() -> fitmv(method=meth, cvvc="varcov"); min_level=Logging.Warn)
        @test rv.vvc === nothing
        @test any(l -> l.message == "Error when trying to invert the Hessian.", logs)
    end
    # cvvc=TRUE (variances and correlation): R's matrix
    rc = quiet(() -> fitmv(method="ML", cvvc=true))
    @test rc.vvc !== nothing && isapprox(vec(rc.vvc), fl(Mr["vvc_cor"]); rtol=5e-3)
end

@testset "6i. plot of a selection model with col" begin
    Sp = A["selplot"]
    sl = quiet(() -> selmodel(rma(:yi, :vi; data=BD); type="beta"))
    @test isapprox(sl.delta, fl(Sp["delta"]); rtol=1e-3)
    p1 = quiet(() -> MP.plot_selmodel(sl; draw=false))
    @test isapprox(p1.xs[[1, 250, 500, 750, 1000]], fl(Sp["xs"]); rtol=1e-10)
    @test isapprox(p1.ys[[1, 250, 500, 750, 1000]], fl(Sp["ys"]); rtol=1e-3)
    p2 = quiet(() -> MP.plot_selmodel(sl; add=true, col="blue", n=200, scale=true, draw=false))
    @test length(p2.ys) == Sp["n2"] && isapprox(p2.ys[[1, 50, 100, 150, 200]], fl(Sp["ys2"]); rtol=1e-3, atol=1e-6)
    ln = [c for c in p2.trace if c.fn == "lines"]
    @test length(ln) == 1 && ln[1].args["col"] == "blue"
    @test all(c -> !haskey(c.args, "col"), [c for c in p1.trace if c.fn in ("lines", "plot")])       # no col unless given
    p3 = quiet(() -> MP.plot_selmodel(sl; col="red", draw=false))
    @test all(c -> c.args["col"] == "red", [c for c in p3.trace if c.fn in ("lines", "plot")])
end
