# SPDX-License-Identifier: GPL-2.0-only
# R 5.3-4 cross-check for package misc-methods: print.anova.rma for every test type (Wald.btt, Wald.att, Wald.Xb,
# Wald.Za, LRT), cmicalc(method=), and the conv.fivenum methods that need R packages (estmeansd, metaBLUE).
# Oracle: test/port/oracle_misc/misc_methods_anova.json (make_misc_methods.R; simulated data only).
# Printed text is compared after trimming trailing blanks and leading/trailing blank lines. cmicalc rtol 1e-12.
# Run: julia --project=. test/port/runtests_misc_methods.jl   (from the repository root)
push!(LOAD_PATH, @__DIR__)
using Test, Logging, JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "load_estmeansd_addon.jl"))   # the optional add-on MetaforEstmeansd (qe, bc, mln)
const O = JSON.parsefile(joinpath(@__DIR__, "oracle_misc", "misc_methods_anova.json"))
const D = O["data"]
col(k) = [Float64(r[k]) for r in D]
const dat = (yi=col("yi"), vi=col("vi"), x1=col("x1"), x2=col("x2"), g=[r["g"] for r in D])
quiet(f) = with_logger(f, NullLogger())
fit(; kw...) = quiet(() -> MP.rma_uni(dat.yi, dat.vi; data=dat, kw...))
const F = Dict(
    "res"    => fit(mods="~ x1 + x2", method="REML"),
    "resk"   => fit(mods="~ x1 + x2", method="REML", test="knha"),
    "resg"   => fit(mods="~ g", method="REML"),
    "resls"  => fit(mods="~ x1", scale="~ x2", method="REML"),
    "reslsk" => fit(mods="~ x1", scale="~ x2", method="REML", test="t"),
    "full"   => fit(mods="~ x1 + x2", method="ML"),
    "red"    => fit(mods="~ x1", method="ML"),
    "red0"   => fit(method="ML"),
    "fe"     => fit(mods="~ x1", method="FE"),
    "fe0"    => fit(method="FE"),
    "fulls"  => fit(mods="~ x1", scale="~ x2", method="ML"),
    "reds"   => fit(mods="~ x1", scale="~ 1", method="ML"),
    "res3"   => fit(mods="~ x1 + x2", method="REML", digits=3),
    "resls3" => fit(mods="~ x1", scale="~ x2", method="REML", digits=3),
    "full3"  => fit(mods="~ x1 + x2", method="ML", digits=3),
    "red3"   => fit(mods="~ x1", method="ML", digits=3),
    "fulls3" => fit(mods="~ x1", scale="~ x2", method="ML", digits=3),
    "resfls" => fit(mods="~ x1 + x2", scale="~ x2", method="REML"),
    "resrls" => fit(mods="~ x1", scale="~ x2", method="REML"))
const CALLS = Dict{String,Function}(
    "Xb_btt"    => () -> MP.anova(F["res"]; btt=[2]),
    "Xb_X"      => () -> MP.anova(F["res"]; X=[1.0 0 0; 0 1 -1]),
    "Xb_X1"     => () -> MP.anova(F["res"]; X=[0.0, 1, 1]),
    "Xb_X_rhs"  => () -> MP.anova(F["res"]; X=[0.0 1 0; 0 0 1], rhs=[0.1, 0.2]),
    "Xb_X_knha" => () -> MP.anova(F["resk"]; X=[1.0 0 0; 0 1 -1]),
    "Xb_X_d2"   => () -> MP.anova(F["res"]; X=[1.0 0 0; 0 1 -1], digits=2),
    "Xb_g"      => () -> MP.anova(F["resg"]; X=[0.0 1 0; 0 0 1]),
    "att_ls"    => () -> MP.anova(F["resls"]; att=[2]),
    "btt_ls"    => () -> MP.anova(F["resls"]; btt=[2]),
    "att_lsk"   => () -> MP.anova(F["reslsk"]; att=[2]),
    "Za_ls"     => () -> MP.anova(F["resls"]; Z=[1.0 0; 0 1]),
    "Za_ls1"    => () -> MP.anova(F["resls"]; Z=[0.0, 1]),
    "Za_lsk"    => () -> MP.anova(F["reslsk"]; Z=[1.0 0; 0 1]),
    "LRT_mods"  => () -> MP.anova(F["full"], F["red"]),
    "LRT_int"   => () -> MP.anova(F["red"], F["red0"]),
    "LRT_d2"    => () -> MP.anova(F["full"], F["red"]; digits=2),
    "LRT_fe"    => () -> MP.anova(F["fe"], F["fe0"]),
    "LRT_ls"    => () -> MP.anova(F["fulls"], F["reds"]),
    # digits stored with the fit (R: x$digits) are the default for anova()
    "Xb_btt_dig3"  => () -> MP.anova(F["res3"]; btt=[2]),
    "Xb_X_dig3"    => () -> MP.anova(F["res3"]; X=[1.0 0 0; 0 1 -1]),
    "Xb_X_dig3_d1" => () -> MP.anova(F["res3"]; X=[1.0 0 0; 0 1 -1], digits=1),
    "btt_ls_dig3"  => () -> MP.anova(F["resls3"]; btt=[2]),
    "att_ls_dig3"  => () -> MP.anova(F["resls3"]; att=[2]),
    "LRT_dig3"     => () -> MP.anova(F["full3"], F["red3"]),
    "LRT_ls_dig3"  => () -> MP.anova(F["fulls3"], F["reds"]),
    "LRT_ls_swap"  => () -> MP.anova(F["reds"], F["fulls"]),
    "LRT_ls_d2"    => () -> MP.anova(F["fulls"], F["reds"]; digits=2),
    "LRT_ls_reml_refit" => () -> MP.anova(F["resfls"], F["resrls"]; refit=true))
norm(s) = strip(join([rstrip(z) for z in split(rstrip(s, '\n'), '\n')], "\n"), '\n')
const BLOCKED = Set{String}()

@testset "print.anova.rma, all test types" begin
    for p in O["out"]
        id = p["id"]
        if id in BLOCKED
            @test_broken (quiet(() -> sprint(show, MIME"text/plain"(), CALLS[id]())); true)
            continue
        end
        got = quiet(() -> sprint(show, MIME"text/plain"(), CALLS[id]()))
        @test norm(got) == norm(p["text"])
        # print(x) goes through the same text
        @test norm(quiet(() -> MP.rtext(CALLS[id]()))) == norm(p["text"])
    end
end

fl(v) = v isa AbstractString ? NaN : Float64(v)
@testset "cmicalc(method=) vs R 5.3-4" begin
    C = O["cmicalc"]; mi = fl.(C["mi"])
    eq(a, b) = all(i -> (isnan(a[i]) && isnan(b[i])) || isapprox(a[i], b[i]; rtol=1e-12), eachindex(a)) && length(a) == length(b)
    cmi(; kw...) = MP._cmicalc(mi, kw[:m])
    @test eq(cmi(m="exact"), fl.(C["exact"]))
    @test eq(cmi(m="approx"), fl.(C["approx"]))
    @test eq(cmi(m="ap"), fl.(C["partial"]))
    @test eq(cmi(m="e"), fl.(C["partial_e"]))
    @test eq(cmi(m=true), fl.(C["t"]))
    @test eq(cmi(m=false), fl.(C["f"]))
    @test isapprox(only(MP.cmicalc(10)), fl(C["scalar"]); rtol=1e-12)
    err = try; MP._cmicalc(mi, "foo"); nothing; catch e; sprint(showerror, e); end
    @test err !== nothing && occursin(C["err"], err)
    # the exported function takes R's argument name `method` (the older name `correct` is still accepted)
    @test eq(MP.cmicalc(mi; correct="approx"), fl.(C["approx"]))
    @test eq(MP.cmicalc(mi; method="approx"), fl.(C["approx"]))
    @test eq(MP.cmicalc(mi; method="exact"), fl.(C["exact"]))
    @test eq(MP.cmicalc(mi; method="ap"), fl.(C["partial"]))
    @test eq(MP.cmicalc(mi; method=true), fl.(C["t"]))
    @test eq(MP.cmicalc(mi; method=false), fl.(C["f"]))
    @test eq(MP.cmicalc(mi), fl.(C["exact"]))
    @test_throws Exception MP.cmicalc(mi; method="foo")
end

@testset "fitstats has a help entry" begin
    doc = string(@doc MP.fitstats)
    @test occursin("fitstats(x, others...", doc)
    @test occursin("logLik, deviance, AIC, BIC, AICc", doc)
    @test !occursin("fitstats(x, others...", string(@doc MP._chk_same_data))
end

@testset "conv_fivenum: methods that need R packages" begin
    a = (min=[1.0], q1=[2.0], median=[3.0], q3=[5.0], max=[9.0], n=[40.0])
    for m in ("qe", "bc", "mln", "blue")
        # translated in JLFIX15 (estmeansd / metaBLUE; values checked against R in runtests_jlfix15.jl)
        r = quiet(() -> MP.conv_fivenum(; a..., method=m, test=false, seed=1))
        @test length(r.cols[1]) == 1
    end
    # same-method rule is enforced before the package check, as in R
    @test_throws Exception quiet(() -> MP.conv_fivenum(; a..., method=["qe", "bc"]))
    # the default method is unaffected
    r = quiet(() -> MP.conv_fivenum(; a..., test=false))
    @test r.names == ["mean", "sd"] && all(isfinite, [r.cols[1][1], r.cols[2][1]])
end
