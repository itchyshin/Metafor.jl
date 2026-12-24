# SPDX-License-Identifier: GPL-2.0-only
# Round JLFIX11, each item against fresh R 5.3-4 output:
#   1. the order of character values (factor levels): ICU root collation as R's sort() in a UTF-8 locale with ICU, for
#      accented letters (é before è), ligatures and special letters (ß as "ss", œ as "oe", æ as "ae", ø after o, đ, ł,
#      þ, ŋ), punctuation, symbols, digits, Greek and Cyrillic; meta-regressions on such factors
#   2. confint() of a selection model: the 'parm' warning comes before the extra-argument warning, and both come again
#      for each component when R evaluates its call once per component; the stops for fixed beta come before them
#   3. selmodel(subset=) with delta near its lower bound: estimates equal R's, the standard errors lie within the spread
#      R itself gives at points within a relative 1e-10 of its optimum (see COMPATIBILITY.md)
#   4. conv_wald(transf=) with values outside the domain of transf (JL-12) and vcalc() with a negative variance (JL-13):
#      NaN with R's "NaNs produced" warning instead of a DomainError
# Oracles: oracle_jlfix11/oracle-jlfix11a.json (make_jlfix11a.R, run in en_AU.UTF-8 with ICU),
#          oracle_jlfix11/oracle-jlfix11b.json (make_jlfix11b.R).
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix11.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const OA = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix11", "oracle-jlfix11a.json"))
const OB = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix11", "oracle-jlfix11b.json"))
quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "NaN" ? NaN : u == "Inf" ? Inf : u == "-Inf" ? -Inf : Float64(u)
fl(v) = Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
strs(v) = String[string(s) for s in (v isa AbstractVector ? v : [v])]
same(a, b; rtol) = length(a) == length(b) &&
    all(i -> (isnan(a[i]) && isnan(b[i])) || a[i] == b[i] || (isfinite(a[i]) && isfinite(b[i]) && isapprox(a[i], b[i]; rtol=rtol, atol=1e-12)), eachindex(a))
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
# printed text where a number may differ from R's by one unit in its last printed digit (the profile CI of the stepfun
# fit of dat.bcg: delta.2 = 97.54835..., which rounds to 97.5484 in R and on arm64 macOS and to 97.5483 on x86-64 Linux)
function sametext1(x, r)
    a = jtext(x); b = rlines(r)
    length(a) == length(b) || return sametext(x, r)
    for (la, lb) in zip(a, b)
        la == lb && continue
        ta = split(la); tb = split(lb)
        length(ta) == length(tb) || return sametext(x, r)
        for (u, w) in zip(ta, tb)
            u == w && continue
            nu = tryparse(Float64, lstrip(u, ['<', '>'])); nw = tryparse(Float64, lstrip(w, ['<', '>']))
            (nu === nothing || nw === nothing || u[1] != w[1] || !occursin('.', w)) && return sametext(x, r)
            ulp = 10.0^(-length(split(w, '.')[2]))
            abs(nu - nw) <= ulp * 1.0001 || return sametext(x, r)
        end
    end
    true
end
# value and warnings (in order) of f(); an error gives (nothing, warnings, message)
function warns(f)
    lg = Test.TestLogger(min_level=Logging.Warn)
    v = nothing; msg = nothing
    with_logger(lg) do
        try
            v = f()
        catch e
            msg = e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e)
        end
    end
    return v, String[string(r.message) for r in lg.logs], msg
end
# a fixed reordering (no random numbers): odd positions reversed, then even positions
shuffle_det(v) = [reverse(v[1:2:end]); v[2:2:end]]
vals(v) = Float64[ismissing(z) ? NaN : float(z) for z in (v isa Number ? [v] : vec(collect(v)))]
hcol(f, n) = f.cols[findfirst(==(n), f.names)]       # a column of a HelperFrame

@test OA["version"] == "5.3.4" && OB["version"] == "5.3.4"

# ---------------------------------------------------------------------------------------------------------------
@testset "1. collation: R's sort() with ICU" begin
    @test OA["collate"] in ("en_AU", "en_AU.UTF-8", "en_US", "en_US.UTF-8") && OA["icu"] == true
    lt = MP.Reshape._collate_lt
    hand = strs(OA["hand"])
    @test length(hand) >= 80
    @test sort(reverse(hand); lt=lt) == strs(OA["hand_sorted"])
    @test sort(shuffle_det(hand); lt=lt) == strs(OA["hand_sorted"])
    @test MP.Reshape._sort_unique(hand) == strs(OA["hand_factor_levels"])
    # the letters named in the finding, one by one
    hs = strs(OA["hand_sorted"])
    pos(s) = findfirst(==(s), hs)
    @test pos("é") < pos("è") && pos("ss") < pos("ß") < pos("st") && pos("O") < pos("Ore") < pos("Øre") < pos("Ost") &&
          pos("oe") < pos("œuvre") < pos("Ore") && pos("ae") < pos("æ") < pos("af") && pos("d") < pos("đ") < pos("e") &&
          pos("l") < pos("ł") < pos("n")
    for (x, r) in zip(OA["random"], OA["random_sorted"])
        @test sort(reverse(strs(x)); lt=lt) == strs(r)
    end
    E = OA["data"]
    for (n, F) in sort(collect(OA["fits"]); by=first)
        g = strs(F["grp"])
        m = quiet(() -> rma(fl(E["yi"]), fl(E["vi"]); mods="~ grp", data=(grp=g,)))
        @test MP.Reshape._sort_unique(g) == strs(F["levels"])
        @test m.coefnames == strs(F["names"])
        @test same(vec(m.beta), fl(F["coef"]); rtol=1e-6) && same(vec(m.se), fl(F["se"]); rtol=1e-6)
        @test sametext(m, F["text"])
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "2. confint() of a selection model: order of the warnings" begin
    C = OB["selconf"]; D = OB["data"]
    s3 = quiet(() -> selmodel(rma(fl(D["bcg"]["yi"]), fl(D["bcg"]["vi"]); method="ML"); type="stepfun", steps=[0.05, 0.5, 1]))
    hn = quiet(() -> selmodel(rma(fl(D["ds"]["yi"]), fl(D["ds"]["vi"]); method="ML"); type="halfnorm"))
    fe = quiet(() -> selmodel(rma(fl(D["ds"]["yi"]), fl(D["ds"]["vi"]); method="EE"); type="negexp"))
    sb = quiet(() -> selmodel(rma(fl(D["bcg"]["yi"]), fl(D["bcg"]["vi"]); method="ML"); type="halfnorm", beta=0))
    cases = ("all_parm_zzz" => () -> confint(s3; parm=1, zzz=2),
             "zzz_parm_tau2" => () -> confint(s3; zzz=2, parm=1, tau2=true),
             "parm_ab_delta" => () -> confint(s3; parm=1, a=1, b=2, delta=2),
             "hn_parm_zzz" => () -> confint(hn; parm=2, zzz="x"),
             "hn_zzz_parm" => () -> confint(hn; zzz="x", parm=2),
             "hn_parm_only" => () -> confint(hn; parm=1),
             "fe_parm_zzz" => () -> confint(fe; parm=1, zzz=1),
             "fixed_parm_zzz" => () -> confint(hn; parm=1, fixed=true, zzz=1, delta=1),
             "beta_parm_zzz" => () -> confint(sb; parm=1, zzz=1),
             "beta_zzz" => () -> confint(sb; zzz=1))
    for (n, f) in cases
        R = C[n]
        v, w, msg = warns(f)
        @test w == strs(R["warnings"])
        if R["ok"]
            @test msg === nothing && sametext1(v, R["text"])
        else
            @test msg == R["msg"]
        end
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "3. selmodel(subset=): standard errors within R's own spread" begin
    S = OB["selsub"]; D = OB["data"]
    yi = fl(D["bd"]["yi"]); vi = fl(D["bd"]["vi"]); kb = length(yi)
    yna = Union{Missing,Float64}[yi...]; yna[7] = missing
    lg = Union{Missing,Bool}[z === nothing ? missing : z for z in OB["lg"]]
    nfit = quiet(() -> rma(yna, vi; method="ML"))
    rfit = quiet(() -> rma(yi, vi; subset=-[2, 48]))
    fits = Dict("na_lg" => () -> selmodel(nfit; type="halfnorm", subset=lg),
                "reml_pos" => () -> selmodel(rfit; type="negexp", subset=1:40),
                "plain_hn" => () -> selmodel(rma(yi, vi; method="ML"); type="halfnorm", subset=-(1:5)),
                "plain_sf" => () -> selmodel(rma(yi, vi; method="ML"); type="stepfun", steps=[0.025, 1], subset=1:40))
    for (n, f) in sort(collect(fits); by=first)
        R = S[n]; s = quiet(f)
        @test same(vec(s.beta), fl(R["beta"]); rtol=1e-6) && same([s.tau2], fl(R["tau2"]); rtol=1e-6) &&
              same(vec(s.delta), fl(R["delta"]); rtol=1e-5) && same([s.ll], fl(R["ll"]); rtol=1e-8)
        se = [vec(s.se); s.se_tau2; vec(s.se_delta)]
        lo = fl(R["se_min"]); hi = fl(R["se_max"])
        # within R's own band (widened by 1e-6 relative), and within 1e-3 of R's value at its optimum
        @test all(i -> (isnan(se[i]) && isnan(lo[i])) || lo[i] * (1 - 1e-6) <= se[i] <= hi[i] * (1 + 1e-6), eachindex(se))
        @test same(se, [fl(R["se"]); fl(R["se.tau2"]); fl(R["se.delta"])]; rtol=1e-3)
    end
end

# ---------------------------------------------------------------------------------------------------------------
@testset "4a. JL-12: conv_wald(transf=) outside the domain of transf" begin
    W = OB["convw"]
    cases = ("neg_out" => () -> conv_wald(; out=[1.5, -0.2, 0, 2], ci_lb=[1.1, 0.1, 0.5, 1.2], ci_ub=[2.0, 0.9, 1.5, 3.1], transf=log),
             "neg_lb" => () -> conv_wald(; out=[1.5, 0.8, 2], ci_lb=[1.1, -0.1, 1.2], ci_ub=[2.0, 0.9, 3.1], transf=log),
             "two_neg" => () -> conv_wald(; out=[-1.5, 0.8, -2, 1.1], ci_lb=[1.1, 0.5, 1.2, 0.9], ci_ub=[2.0, 0.9, 3.1, 1.4], transf=log),
             "neg_ub" => () -> conv_wald(; out=[1.5, 0.8], ci_lb=[1.1, 0.5], ci_ub=[-2.0, 0.9], transf=log),
             "sqrt_neg" => () -> conv_wald(; out=[4.0, -1, 9], ci_lb=[1.0, 0.5, 4], ci_ub=[9.0, 2, 16], transf=sqrt),
             "neg_pval" => () -> conv_wald(; out=[1.5, -0.8, 2], pval=[0.01, 0.2, 0.03], transf=log))
    for (n, f) in cases
        R = W[n]
        v, w, msg = warns(f)
        @test msg === nothing && R["ok"]
        @test w == strs(R["warnings"])
        @test same(vals(hcol(v, "yi")), fl(R["yi"]); rtol=1e-10) && same(vals(hcol(v, "vi")), fl(R["vi"]); rtol=1e-10)
    end
end

@testset "4b. JL-13: vcalc() with a negative variance" begin
    V = OB["vcalc"]
    cases = ("one_neg" => () -> vcalc([0.1, -0.2, 0.3, 0.4]; cluster=[1, 1, 2, 2], obs=[1, 2, 1, 2], rho=0.5),
             "two_neg" => () -> vcalc([-0.1, 0.2, 0.3, -0.4, 0.5]; cluster=[1, 1, 2, 2, 2], obs=[1, 2, 1, 2, 3], rho=0.6),
             "neg_alone" => () -> vcalc([0.1, 0.2, -0.3]; cluster=[1, 2, 3], obs=[1, 1, 1], rho=0.5),
             "neg_time" => () -> vcalc([0.1, -0.2, 0.3, 0.4]; cluster=[1, 1, 1, 1], time1=[1, 2, 3, 4], phi=0.8),
             "neg_type" => () -> vcalc([0.1, 0.2, -0.3, 0.4]; cluster=[1, 1, 2, 2], type=[1, 2, 1, 2], rho=0.3))
    for (n, f) in cases
        R = V[n]
        v, w, msg = warns(f)
        @test msg === nothing && R["ok"]
        @test w == strs(R["warnings"])
        @test same(vals(Matrix(v)), fl(R["V"]); rtol=1e-12)
    end
end
