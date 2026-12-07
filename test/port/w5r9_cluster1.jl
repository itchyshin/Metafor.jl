# SPDX-License-Identifier: GPL-2.0-only
# W5 round 9, Julia fix cluster 1: port bugs and gaps listed by the record lanes jl-lastnames and
# jl-resid-influence-allclasses. Every expected value is R metafor 5.3-4 output (R 4.6.0, ape 5.8.1), typed in from a
# fresh R run on 6 December 2026.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/w5r9_cluster1.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const IF = MP.InfluenceFamily

quiet(f) = with_logger(f, NullLogger())
emsg(f) = try quiet(f); "no error" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
rshow(x) = String.(rstrip.(split(sprint(show, MIME"text/plain"(), x), "\n")))
isna(x) = ismissing(x) || (x isa AbstractFloat && isnan(x))

const b = load_dataset("dat.bcg")
const dat = escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
const D = Dict{Symbol,Any}(:yi => collect(dat.yi), :vi => collect(dat.vi), :ablat => Float64.(b.ablat), :trial => Int.(b.trial))
const f = quiet(() -> rma_uni(D[:yi], D[:vi]))
const fm = quiet(() -> rma_uni(D[:yi], D[:vi]; mods="~ ablat", data=D))
const x2 = [0.5, 1.2]
const V2 = [0.031 0.008; 0.008 0.022]

@testset "vcov of a deltamethod result carries the names of the transformed coefficients (R: dimnames(vcov(d)))" begin
    v = MP.vcov_deltamethod(MP.deltamethod(x2, V2; fun=(a, b) -> (ratio=a / b, prod=a * b)))
    @test v isa MP.RArray
    @test v.dimnames == (["ratio", "prod"], ["ratio", "prod"])
    @test parent(v) ≈ [0.0195505401230692 0.0271805555556836; 0.0271805555556836 0.0597400000007956] rtol = 1e-6
    # R: no names when the function returns none (dimnames(vcov(d)) is NULL)
    @test MP.vcov_deltamethod(MP.deltamethod(x2, V2; fun=(a, b) -> [a / b, a * b])) isa Matrix{Float64}
end

@testset "deltamethod stops with R's texts" begin
    @test emsg(() -> MP.deltamethod(x2, V2)) == "argument \"fun\" is missing, with no default"
    @test emsg(() -> MP.deltamethod(x2, V2; fun=x -> exp.(x), level="95")) == "Argument 'level' must be between 0 and 100."
    @test emsg(() -> MP.deltamethod(x2, V2; fun=x -> exp.(x), level=[90, 95])) == "Argument 'level' must specify a single value."
    @test emsg(() -> MP.deltamethod(["a", "b"], V2; fun=x -> exp.(x))) == "Error when applying the function to the coefficient(s)."
    @test emsg(() -> MP.deltamethod(["a", "b"], V2; fun=x -> x)) == "Error when computing the gradient."
end

@testset "print functions on a wrong object stop with R's class text" begin
    cls(s) = "Argument 'x' must be an object of class \"$s\"."
    @test emsg(() -> MP.print_deltamethod(IOBuffer(), f)) == cls("deltamethod")
    @test emsg(() -> MP.rtext_gosh(1)) == cls("gosh.rma")
    @test emsg(() -> MP.rtext_profile(1)) == cls("profile.rma")
    @test emsg(() -> MP.rtext_mv(1)) == cls("rma.mv")
    @test emsg(() -> MP.rtext_permutest(1)) == cls("permutest.rma.uni")
    @test emsg(() -> MP.rtext(1)) == cls("rma.uni")
    @test emsg(() -> MP.rtext_listrma_pd(1)) == cls("list.rma")
end

@testset "head / tail with n = 0 and the data-frame helpers of an RFrame" begin
    p = MP.predict(fm)
    @test MP.head(p, 0) === nothing                    # R: head(predict(x), 0) is NULL
    @test MP.tail(p, 0) === nothing
    df = MP.as_data_frame_list_rma(p)
    @test (MP.nrow(df), MP.ncol(df)) == (13, 6)
    @test MP.rownames(df) == string.(1:13)
    h = MP.as_data_frame_list_rma(MP.head(p, 2))
    @test (MP.nrow(h), MP.ncol(h)) == (2, 6)
end

@testset "vcv_phylo reads Newick text like ape::read.tree(text = )" begin
    V, tips = MP.vcv_phylo("(\n(A:1, B:1):1,\n C:2);")
    @test tips == ["A", "B", "\nC"]                    # 3 tips; ape drops blanks and tabs, a new line stays in the label
    @test V == [2.0 1.0 0.0; 1.0 2.0 0.0; 0.0 0.0 2.0]
    V, tips = MP.vcv_phylo("((a_b:1,'c d':1):1,e:2);")
    @test tips == ["a_b", "'c d'", "e"]                # ape keeps the quotes of a quoted label
    @test MP.vcv_phylo("((A x:1, 'B  y':1):1,\t C\tz :2);")[2] == ["Ax", "'B  y'", "Cz"]
    @test emsg(() -> MP.vcv_phylo("((A,B),C);")) == "the tree has no branch lengths"
end

@testset "print of a vcovmat with NA (R prints two decimals here)" begin
    m = [0.5 NaN 0.1; NaN 0.2 0.3; 0.1 0.3 NaN]
    t = String.(split(MP.format_vcovmat(MP.as_vcovmat(m, ["x", "y", "z"], ["x", "y", "z"])), "\n"))
    @test t[1:5] == ["", "     x    y    z ", "x 0.50   NA 0.10 ", "y   NA 0.20 0.30 ", "z 0.10 0.30   NA "]
end

@testset "blup, ranef, rstandard: the digits element is R's vector of 9" begin
    @test MP.blup(f).digits == fill(4, 9)
    @test MP.ranef(f).digits == fill(4, 9)
    fl = quiet(() -> rma_uni(D[:yi], D[:vi]; scale="~ ablat", data=D))
    @test MP.rstandard(fl).digits == fill(4, 9)
end

@testset "influence: is.infl is logical; one vi = 0 gives a row of NA" begin
    @test MP.influence(f).is_infl == falses(13)
    @test MP.influence(f).is_infl isa Vector{Bool}
    fz = quiet(() -> rma_uni([0.1, 0.5, 0.3, -0.1, 0.2], [0.04, 0.01, 0, 0.03, 0.05]))
    l = quiet(() -> MP.leave1out(fz))
    @test rshow(l)[2:7] == ["   estimate     se   zval   pval   ci.lb  ci.ub       Q     Qp   tau2      I2",
                            "-1   0.2600 0.1188 2.1883 0.0286  0.0271 0.4929      NA     NA 0.0397      NA",
                            "-2       NA     NA     NA     NA      NA     NA      NA     NA     NA      NA",
                            "-3   0.2008 0.1453 1.3818 0.1670 -0.0840 0.4856 10.5327 0.0145 0.0547 66.8019",
                            "-4   0.3238 0.0683 4.7443 0.0000  0.1901 0.4576      NA     NA 0.0082      NA",
                            "-5   0.2387 0.1227 1.9456 0.0517 -0.0018 0.4791      NA     NA 0.0442      NA"]
    iz = quiet(() -> MP.influence(fz))
    @test eltype(iz.is_infl) == Union{Missing,Bool}    # R: logical with NA
end

@testset "dfbetas of an rma.uni fit prints R's table" begin
    t = rshow(MP.dfbetas(fm))
    @test t[2:5] == ["   intrcpt   ablat", "1   0.0065  0.0224", "2   0.1409 -0.1933", "3   0.0299 -0.0678"]
    @test t[15] == "13  0.0658  0.1344"
end

@testset "rstandard / rstudent / ranef of an rma.mv fit" begin
    v = quiet(() -> IF.rma_mv_with_data(D[:yi], D[:vi]; data=D, random=["~ 1 | trial"]))
    t = rshow(MP.rstandard(v))
    @test t[2:4] == ["     resid     se       z", "1  -0.1748 0.7788 -0.2244", "2  -0.8709 0.6896 -1.2629"]
    @test rshow(MP.rstandard(v; type="cholesky"))[3] == "1  -0.1748 0.7788 -0.2244"
    @test rshow(quiet(() -> MP.rstudent(v)))[2:4] == ["     resid     se       z", "1  -0.1822 0.8354 -0.2181", "2  -0.9314 0.7210 -1.2918"]

    # R: options(na.action = "na.exclude"); ranef() has a row of NA for every level that the NA removal dropped
    yi = Vector{Union{Missing,Float64}}(D[:yi]); yi[3] = missing
    ab = Vector{Union{Missing,Float64}}(D[:ablat]); ab[7] = missing
    B = Dict{Symbol,Any}(:yi => yi, :vi => D[:vi], :ablat => ab, :trial => D[:trial])
    h = quiet(() -> rma_mv(B[:yi], B[:vi]; mods="~ ablat", random="~ 1 | trial", data=B))
    r = MP.ranef(h; na_action="na.exclude").trial
    @test r.rownames == string.(1:13)
    @test all(isna, [r.intrcpt[3], r.se[3], r.pi_lb[3], r.pi_ub[3], r.intrcpt[7], r.se[7]])
    @test r.intrcpt[[1, 2, 13]] ≈ [0.01207873741638, -0.0433815631131913, 0.233927770738883] rtol = 1e-5
    @test r.se[[1, 2, 13]] ≈ [0.192633634449742, 0.187586275166783, 0.165581431638797] rtol = 1e-5
    @test r.pi_lb[13] ≈ -0.0906058717817406 rtol = 1e-5
    @test MP.ranef(h; na_action="na.pass").trial.intrcpt[4] ≈ -0.13232705117306 rtol = 1e-5
    @test MP.ranef(h).trial.rownames == string.([1, 2, 4, 5, 6, 8, 9, 10, 11, 12, 13])
    # R: with expand = TRUE the NA-filled table is indexed by the rows of the reduced data (rows 1, 3, 7, 11 below)
    e = MP.ranef(h; na_action="na.exclude", expand=true).trial
    @test e.rownames[[1, 3, 7, 11]] == ["1", "4", "9", "13"]
    @test isna(e.intrcpt[3]) && isna(e.intrcpt[7])
    @test e.intrcpt[[1, 11]] ≈ [0.01207873741638, -0.11983298898562] rtol = 1e-5
end
