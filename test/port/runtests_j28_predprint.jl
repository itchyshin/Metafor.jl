# SPDX-License-Identifier: GPL-2.0-only
# J28 (12 December 2026): print(predict(...)) column names. (1) rma.mv with tau2.levels prints the extra tau2.level column;
# (2) addx = TRUE names a single-column X by its coefficient name ("intrcpt", "ablat"), not "X.intrcpt" (data.frame() of a
# one-column matrix), while two or more columns keep the "X." prefix.
# Oracle: oracle_j28/oracle-j28-predprint.txt (make_j28_predprint.R, live R 4.6 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j28_predprint.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
# oracle sections
secs = Dict{String,Vector{String}}(); global cur = ""
for l in eachline(joinpath(@__DIR__, "oracle_j28", "oracle-j28-predprint.txt"))
    if startswith(l, "### "); global cur = l[5:end]; secs[cur] = String[]
    elseif !isempty(strip(l)); push!(secs[cur], l); end
end
shown(x) = [l for l in split(sprint(show, MIME"text/plain"(), x), "\n") if !isempty(strip(l))]
# same layout: identical tokens, numbers within atol (optimiser digits)
function same(got, want; atol=2e-3)
    length(got) == length(want) || return false
    for (g, w) in zip(got, want)
        tg = split(strip(g)); tw = split(strip(w))
        length(tg) == length(tw) || return false
        for (a, b) in zip(tg, tw)
            na = tryparse(Float64, a); nb = tryparse(Float64, b)
            (na === nothing || nb === nothing) ? (a == b || return false) : (abs(na - nb) <= atol || return false)
        end
    end
    true
end
yi = [-0.889311333920205, -1.58538865720143, -1.34807314829969, -1.44155119002131, -0.217547322211296, -0.786115585818864, -1.62089822359839, 0.011952333523841, -0.469417648738149, -1.37134480347278, -0.339358828338391, 0.445913400571379, -0.01731394821688]
vi = [0.325584765003961, 0.194581121398144, 0.415367965367965, 0.0200100319022476, 0.0512101721696309, 0.00690561845590876, 0.223017247572315, 0.00396157929781773, 0.056434210463249, 0.0730247936130289, 0.0124122139715597, 0.532505845200153, 0.0714046596839863]
DB = (ablat=Float64.([44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33]),)
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j26", "oracle-j26b.json"))
fl(v) = Float64[x === nothing ? NaN : x for x in v]

@testset "J28 predict print columns" begin
    V = quiet(() -> MP.vcalc(fl(O["v1i"]); cluster=String.(O["author"]), type=String.(O["outcome"]), rho=0.5))
    xm = quiet(() -> MP.rma_mv(fl(O["yi"]), V; mods="~0+outcome", random="~ outcome | trial", struct_="UN",
                               data=(outcome=String.(O["outcome"]), trial=fl(O["trial"]))))
    @test same(shown(MP.predict(xm; newmods=[1.0 0; 0 1], tau2_levels=["PD", "AL"])), secs["un_levels"]; atol=2e-2)
    @test same(shown(MP.predict(xm; newmods=[1.0 0; 0 1], tau2_levels=["PD", "AL"], addx=true)), secs["un_levels_addx"]; atol=2e-2)
    f0 = quiet(() -> MP.rma(yi, vi))
    @test same(shown(quiet(() -> MP.predict(f0; addx=true))), secs["uni_int_addx"])
    f1 = quiet(() -> MP.rma(yi, vi; mods="~ablat-1", data=DB))
    @test same(shown(quiet(() -> MP.predict(f1; addx=true))), secs["uni_nointcpt_addx"])
    f2 = quiet(() -> MP.rma(yi, vi; mods="~ablat", data=DB))
    @test same(shown(quiet(() -> MP.predict(f2; newmods=[20.0, 30.0], addx=true))), secs["uni_two_addx"])
    f3 = quiet(() -> MP.rma(yi, vi; scale="~ablat", data=DB))
    @test same(shown(quiet(() -> MP.predict(f3; addx=true))), secs["ls_scaleonly_addx"])
    f4 = quiet(() -> MP.rma(yi, vi; mods="~ablat", scale="~ablat", data=DB))
    @test same(shown(quiet(() -> MP.predict(f4; newmods=[20.0, 30.0], newscale=[20.0, 30.0], addx=true))), secs["ls_two_addx"])
end
