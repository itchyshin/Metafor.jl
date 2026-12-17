# SPDX-License-Identifier: GPL-2.0-only
# Lane JH, item 1: R's sort() of Japanese character values (kana, Japanese punctuation, half-width and full-width forms),
# which is the order of factor levels, against fresh R 5.3-4 output (oracle_jh/oracle-jh-kana.json, made by
# oracle_jh/make_jh_kana.R in en_AU.UTF-8 with ICU 78.1). Han characters (kanji) are not part of this test.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jh_kana.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jh", "oracle-jh-kana.json"))
quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "NaN" ? NaN : Float64(u)
fl(v) = Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
strs(v) = String[string(s) for s in (v isa AbstractVector ? v : [v])]

@test O["version"] == "5.3.4" && O["icu"] == true
@testset "Japanese collation: R's sort() with ICU" begin
    lt = MP.Reshape._collate_lt
    hand = strs(O["hand"])
    @test length(hand) >= 200
    @test sort(reverse(hand); lt=lt) == strs(O["hand_sorted"])
    @test MP.Reshape._sort_unique(hand) == strs(O["hand_factor_levels"])
    # the long-vowel mark rule named in the decision sheet
    hs = strs(O["hand_sorted"]); pos(s) = findfirst(==(s), hs)
    @test pos("ラーメン") < pos("らあめん") < pos("ラアメン")
    for (nm, x, r) in zip(O["random_names"], O["random"], O["random_sorted"])
        @testset "random $nm" begin
            xs = strs(x); rs = strs(r)
            @test sort(reverse(xs); lt=lt) == rs
            # sets of 4 to 8 strings, as the 14 Dec evidence (300 random sets) used
            bad = 0
            for i in 1:8:length(xs)-7
                b = xs[i:i+7]
                sort(reverse(b); lt=lt) == filter(in(b), rs) || (bad += 1)
            end
            @test bad == 0
        end
    end
    E = O["data"]
    for (n, F) in sort(collect(O["fits"]); by=first)
        g = strs(F["grp"])
        m = quiet(() -> rma(fl(E["yi"]), fl(E["vi"]); mods="~ grp", data=(grp=g,)))
        @test MP.Reshape._sort_unique(g) == strs(F["levels"])
        @test m.coefnames == strs(F["names"])
        @test isapprox(vec(m.beta), fl(F["coef"]); rtol=1e-6) && isapprox(vec(m.se), fl(F["se"]); rtol=1e-6)
    end
end
