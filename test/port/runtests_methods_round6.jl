# SPDX-License-Identifier: GPL-2.0-only
# Round 6 method differences from R 5.3-4 (each case was run in R 5.3-4 on 22 December 2026).
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
quiet(f) = with_logger(f, NullLogger())
dat = Metafor.load_dataset("dat.bcg"); tab = (ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg)
es = escalc("RR"; tab...)
const ARM = Sys.isapple() && Sys.ARCH === :aarch64
w(n...) = "Extra argument" * (length(n) > 1 ? "s" : "") * " (" * join(["'$x'" for x in n], ", ") * ") disregarded."
const NOMETHOD_LS = "Method not available for objects of class \"rma.ls\"."

@testset "1 confint of an rma.mv fit with an unknown argument warns and returns the table" begin
    # R: confint(res, foo=1, alpha=0.1) warns "Extra arguments ('foo', 'alpha') disregarded." and gives the usual tables
    k = Metafor.load_dataset("dat.konstantopoulos2011")
    res = quiet(() -> rma_mv(k.yi, k.vi; random="~ 1 | district/school", data=k))
    c0 = quiet(() -> confint(res))
    c1 = @test_logs (:warn, w("foo", "alpha")) confint(res; foo=1, alpha=0.1)
    @test string(c1) == string(c0)
end

@testset "2 rstudent of rma.mh / rma.peto with extra arguments; rma.ls has no such methods" begin
    mh = rma_mh(; tab..., measure="RR"); pt = rma_peto(; tab...)
    for f in (mh, pt)
        r0 = rstudent(f)
        r1 = @test_logs (:warn, w("cluster")) rstudent(f; cluster=1)
        @test r1.resid == r0.resid && r1.se == r0.se && r1.z == r0.z
        @test_logs (:warn, w("parallel", "cluster")) rstudent(f; parallel="no", cluster=1)
        # R: cooks.distance, dfbetas and influence have no method for rma.mh and rma.peto
        for g in (cooks_distance, dfbetas, influence)
            @test_throws Exception g(f; cluster=1)
        end
    end
    dd = (yi=es.yi, vi=es.vi, ablat=Float64.(dat.ablat))
    ls = quiet(() -> rma_uni(dd.yi, dd.vi; mods="~ablat", scale="~ablat", data=dd))
    for g in (rstudent, cooks_distance, dfbetas, influence)
        e = try g(ls); nothing catch e e end
        @test e isa ArgumentError && e.msg == NOMETHOD_LS
        e = try g(ls; cluster=1) catch e e end
        @test e isa ArgumentError && e.msg == NOMETHOD_LS
    end
end

@testset "3 predict of a location-scale fit follows options(na.action), here the argument na_action" begin
    # R 5.3-4, dat.bcg (RR), rma(yi, vi, mods = ~ ablat, scale = ~ ablat) with study 3 missing in yi or in ablat, after
    # options(na.action = ...): the length of predict(res)$pred, the number of NAs and the third value. (An earlier version of
    # this test, 22 December, took R's warning about an *argument* na.action for its answer to the option; that was wrong.)
    R = Dict(("yi", "na.omit") => (12, 0, -1.24154), ("yi", "na.exclude") => (13, 1, NaN), ("yi", "na.pass") => (13, 0, -0.955955),
             ("ablat", "na.omit") => (12, 0, -1.24154), ("ablat", "na.exclude") => (13, 1, NaN), ("ablat", "na.pass") => (13, 1, NaN))
    for miss in ("yi", "ablat")
        y = Vector{Union{Missing,Float64}}(es.yi); a = Vector{Union{Missing,Float64}}(dat.ablat)
        miss == "yi" ? (y[3] = missing) : (a[3] = missing)
        f = quiet(() -> rma_uni(y, es.vi; mods="~ablat", scale="~ablat", data=(ablat=a,)))
        @test (@test_logs predict(f)).pred == predict(f; na_action="na.omit").pred
        for na in ("na.omit", "na.exclude", "na.pass")
            p = @test_logs predict(f; na_action=na)
            n, nna, third = R[(miss, na)]
            @test length(p.pred) == n && count(isnan, p.pred) == nna
            @test isnan(third) ? isnan(p.pred[3]) : isapprox(p.pred[3], third; rtol=1e-5)
        end
        e = try predict(f; na_action="na.fail"); nothing catch err; err end
        @test e isa ErrorException && e.msg == "Missing values in results."
    end
end

@testset "4 predict of a location-scale fit with an intercept-only scale model: newscale = 1" begin
    # R 5.3-4: rma(yi, vi, mods = ~ ablat, scale = ~ 1, data = dat.bcg (RR)); predict(f, newscale = 1) accepts the number 1
    # and a numeric vector holding just 1 (identical(newscale, 1)), and stops for anything else
    dd = (yi=es.yi, vi=es.vi, ablat=Float64.(dat.ablat))
    f4 = rma_uni(dd.yi, dd.vi; mods="~ablat", scale="~1", data=dd)
    f6 = rma_uni(dd.yi, dd.vi; scale="~1", data=dd)
    ref = [(f4, (; newscale=1), -0x1.49462bc335a17p+1), (f4, (; newscale=[1.0]), -0x1.49462bc335a17p+1),
           (f4, (; newmods=10.0, newscale=1), -0x1.43fc5895c7a88p-5), (f4, (; newmods=[10.0], newscale=[1.0]), -0x1.43fc5895c7a88p-5),
           (f6, (; newscale=1), -0x1.29289f161724cp+0), (f6, (; newscale=[1.0]), -0x1.29289f161724cp+0),
           (f6, (; newmods=1, newscale=1), -0x1.6dd72e0b565c3p-1), (f6, (; newmods=[1.0], newscale=[1.0]), -0x1.6dd72e0b565c3p-1),
           (f6, (; newmods=[1.0]), -0x1.6dd72e0b565c3p-1)]
    for (f, kw, r) in ref
        p = predict(f; kw...)
        @test length(p.pred) == 1
        ARM ? (@test p.pred[1] == r) : (@test isapprox(p.pred[1], r; rtol=1e-8))
    end
    msg = "Cannot specify new scale values for models without scale variables."
    for ns in (2, [1.0, 2.0], 0, NaN, reshape([1.0], 1, 1))
        e = try predict(f4; newscale=ns) catch e e end
        @test e isa ArgumentError && e.msg == msg
    end
end

@testset "5 predict of an FE fit: pi.lb and pi.ub are NULL, also by index" begin
    f = rma_uni(es.yi, es.vi; method="FE")
    p = predict(f)
    @test p.pi_lb === nothing && p.pi_ub === nothing
    @test p[:pi_lb] === nothing && p[:pi_ub] === nothing
    @test !haskey(p, :pi_lb) && !(:pi_lb in keys(p))
    @test p[:pred] == p.pred
    # a random-effects fit has them
    pr = predict(rma_uni(es.yi, es.vi))
    @test pr[:pi_lb] == pr.pi_lb && length(pr[:pi_lb]) == 1
    # the package's own readers still run (they use the stored bounds)
    @test (quiet(() -> forest(f; predstyle="shade")); true)
    @test (quiet(() -> addpoly(p; rows=-1, addpred=true)); true)
end

@testset "6 robust() of an rma.uni fit has no 'warnings' element" begin
    # R 5.3-4: names(robust(res, cluster = trial)) are the names of the fit plus n, tcl, vbest, robumethod, cluster, meat. The
    # port fit holds none of R's other names (add, call, chksum*, data, drop00, formula.*, ni, ni.f, outdat.f, subset, time,
    # to, verbose, version), so none can be listed.
    f = rma_uni(es.yi, es.vi; mods=Float64.(dat.ablat))
    rb = quiet(() -> robust(f, dat.trial))
    @test !haskey(rb, "warnings")
    @test all(haskey(rb, k) for k in ("n", "tcl", "vbest", "robumethod", "cluster", "meat", "tau2", "b"))
    rm = quiet(() -> robust(quiet(() -> rma_mv(es.yi, es.vi; random="~ 1 | trial", data=(trial=dat.trial,))), dat.trial))
    @test !haskey(rm.robust.wrapfit, "warnings")
end

@testset "7 formulas with tanh(), relevel() and droplevels() in a location-scale fit (cases 1243, 1250, 1267 of round 4)" begin
    # R 5.3-4: rma(yi, vi, mods = ~ x, scale = <formula>, method = "REML") on the two small data sets of round 5; alpha and
    # se.alpha in hexadecimal; `tanh`, `relevel` and `droplevels` are also column names of the data
    function rd(p)
        L = readlines(p); hdr = split(L[1], ","); rows = [split(l, ",") for l in L[2:end]]
        col(h) = [r[findfirst(==(h), hdr)] for r in rows]
        num(h) = Union{Missing,Float64}[x == "" ? missing : parse(Float64, x) for x in col(h)]
        str(h) = Union{Missing,String}[x == "" ? missing : String(x) for x in col(h)]
        fac(h, lv) = Metafor.EsFactor(lv, str(h), false)
        (yi=num("yi"), vi=num("vi"), x=num("x"), z=num("z"), w=num("w"), tanh=num("tanh"), relevel=num("relevel"),
         g=fac("g", ["a", "b", "c", "u"]), h=fac("h", sort(unique(filter(!ismissing, str("h"))))),
         ch=fac("ch", sort(unique(filter(!ismissing, str("ch"))))), droplevels=fac("droplevels", ["m", "n", "o", "pp"]))
    end
    D = [rd(joinpath(@__DIR__, "formula_round5_d1.csv")), rd(joinpath(@__DIR__, "formula_round5_d2.csv"))]
    hx(s) = parse.(Float64, split(s, ";"))
    cases = [("x:tanh(x):(relevel(droplevels,'o'))", 2, 20,
              "intrcpt|x:tanh(x):relevel(droplevels, \"o\")o|x:tanh(x):relevel(droplevels, \"o\")m|x:tanh(x):relevel(droplevels, \"o\")n",
              "-0x1.99f03b2de503bp+1;0x1.ac6628a85f229p-1;0x1.59474631c9af1p+0;-0x1.392e1cba28b0ep+1",
              "0x1.0227502c81fcep+0;0x1.3b479efc15f1ep+1;0x1.a9d324728c473p+0;0x1.d767578332feep+2"),
             ("-relevel(h,'q'):droplevels(g)/tanh:g+tanh(tanh) %in% relevel(g,'b')", 2, 20,
              "intrcpt|tanh(tanh):relevel(g, \"b\")b|tanh(tanh):relevel(g, \"b\")a|tanh(tanh):relevel(g, \"b\")c",
              "-0x1.2549d354792eep+2;0x1.079509fc5e3d2p+2;-0x1.9737e01e99f38p+3;0x1.0c0b6b18dfbd6p+1",
              "0x1.3a68359cdb8bep+1;0x1.2eb78efed1f79p+2;0x1.6fb2cb73cd265p+3;0x1.46dd7ef74ae97p+2"),
             ("tanh(tanh)/w/ch^0x2/relevel(g,'c')+droplevels", 1, 24,
              "intrcpt|tanh(tanh)|droplevelsn|droplevelso|tanh(tanh):w|tanh(tanh):w:chv|tanh(tanh):w:chw",
              "-0x1.6e3b0f4aca1fbp+1;0x1.54278378ddb42p+0;-0x1.7467588e08ea3p+4;-0x1.4736b42628e55p-2;-0x1.0cc9084a52671p+1;0x1.1fcbbcd9a7f81p+2;0x1.4b7f1cfc5b713p+0",
              "0x1.5f8198dceddc9p+0;0x1.1c605defd1c16p+1;0x1.6b148190bb825p+15;0x1.6e3d8c08f915cp+0;0x1.33f52538d862dp+1;0x1.3a93802e87d09p+2;0x1.a2b1f6e67f454p+1")]
    for (f, ds, k, names, al, sa) in cases
        @testset "$f" begin
            d = D[ds]
            fit = quiet(() -> rma_uni(d.yi, d.vi; mods="~ x", scale="~ " * f, data=d, method="REML"))
            @test fit.k == k
            @test join(fit.alphanames, "|") == names
            if ARM
                @test fit.alpha == hx(al)
                @test fit.se_alpha == hx(sa)
            else
                @test isapprox(fit.alpha, hx(al); rtol=1e-5)
                sok = isapprox(fit.se_alpha, hx(sa); rtol=1e-5)
                # one coefficient of the third formula has a standard error of about 46,400 (almost no information); on x86-64
                # Linux it differs from the macOS arm64 value by 0.2 percent, the other six agree. Strict expected failure.
                startswith(f, "tanh(tanh)/w/ch") ? (@test_broken sok) : (@test sok)
            end
        end
    end
end
