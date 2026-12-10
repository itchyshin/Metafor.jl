# SPDX-License-Identifier: GPL-2.0-only
# escalc() faults found by the 10 Dec 2026 sweep (planning/w5/jl-sweep-escalc-10dec/REPORT.md), F1-F7 and F9.
# Expected values and messages: live R metafor 5.3-4 (R_LIBS=Rlib-5.3-4), printed with %.17g.
# Run: julia --project=. test/port/runtests_j24_escalc_faults.jl   (from the repository root)

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

# call f(), return (result or the error message, [warning messages])
struct Cap <: AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::Cap) = Logging.Debug
Logging.shouldlog(::Cap, args...) = true
Logging.catch_exceptions(::Cap) = true
Logging.handle_message(l::Cap, lvl, msg, args...; kw...) = (lvl >= Logging.Warn && push!(l.msgs, string(msg)); nothing)
function run(f)
    cap = Cap(String[])
    r = with_logger(cap) do
        try f() catch e; e isa ArgumentError ? e.msg : rethrow() end
    end
    return r, cap.msgs
end
function nia(x)  # the "ni" attribute of yi, or nothing
    for c in x.frame.cols
        c.name == "yi" && (for (k, v) in c.attrs; k == "ni" && return v; end)
    end
    return nothing
end
nv(v) = Float64[ismissing(z) || isnan(z) ? NaN : z for z in v]
function chk(r, yi, vi; rtol=1e-12)
    a, b = nv(r.yi), nv(r.vi)
    @test isnan.(a) == isnan.(yi) && isnan.(b) == isnan.(vi)
    @test all(isapprox.(a[.!isnan.(yi)], yi[.!isnan.(yi)]; rtol, atol=1e-15))
    @test all(isapprox.(b[.!isnan.(vi)], vi[.!isnan.(vi)]; rtol, atol=1e-15))
end

const ai = [6.0, 12, 5]; const bi = [24.0, 33, 17]; const ci = [4.0, 15, 8]; const di = [24.0, 35, 17]
const NA = NaN

@testset "F1 add = NA" begin
    r, w = run(() -> escalc("RR"; ai, bi, ci, di, add=missing))
    @test w == String[]
    chk(r, [0.33647223662121317, -0.11778303565638337, -0.34217025773585075], [0.34761904761904761, 0.10777777777777776, 0.23954545454545453])
    @test nv(nia(r)) == [58, 95, 47]
    r, w = run(() -> escalc("RR"; ai=[0.0, 12, 5], bi, ci, di, add=missing))
    chk(r, [NA, -0.11778303565638337, -0.34217025773585075], [NA, 0.10777777777777776, 0.23954545454545453])
    @test nv(nia(r)) == [52, 95, 47]
    r, w = run(() -> escalc("OR"; ai=[0.0, 12, 5], bi, ci, di, add=missing))
    chk(r, [NA, -0.16430305129127654, -0.47000362924573558], [NA, 0.20887445887445888, 0.44264705882352945])
    r, w = run(() -> escalc("RR"; ai, bi, ci, di, add=missing, to="all"))
    chk(r, [NA, NA, NA], [NA, NA, NA])
    @test nv(nia(r)) == [58, 95, 47]
    r, w = run(() -> escalc("PLN"; xi=[0.0, 12, 3], ni=[30.0, 45, 22], add=missing))
    chk(r, [NA, -1.3217558399823195, -1.9924301646902063], [NA, 0.061111111111111102, 0.28787878787878785])
    for m in ("HR", "HD")
        r, w = run(() -> escalc(m; ai, bi, ci, di, add=missing))
        @test r == "argument \"vi\" is missing, with no default"
    end
end

@testset "F2 R2F / ZR2F with a missing ni or mi" begin
    r2 = [.2, .4, .1]
    r, w = run(() -> escalc("R2F"; r2i=r2, mi=[2.0, 3, 1], ni=[25.0, missing, 30]))
    chk(r, r2, [0.011940007111310415, NA, 0.0075902167928752727])
    @test isequal(nia(r), Union{Missing,Float64}[25.0, missing, 30.0])
    r, w = run(() -> escalc("ZR2F"; r2i=r2, mi=[2.0, 3, 1], ni=[25.0, missing, 30]))
    chk(r, [0.48121182505960342, 0.7454981544974042, 0.32745015023725849], [0.012955736882932308, NA, 0.0077443289387565282])
    r, w = run(() -> escalc("R2F"; r2i=r2, mi=[2.0, missing, 1], ni=[25.0, 40, 30]))
    chk(r, r2, [0.011940007111310415, NA, 0.0075902167928752727])
    r, w = run(() -> escalc("ZR2F"; r2i=[.2, missing, .1], mi=[2.0, 3, 1], ni=[25.0, 40, 30]))
    chk(r, [0.48121182505960342, NA, 0.32745015023725849], [0.012955736882932308, NA, 0.0077443289387565282])
end

@testset "F3 include all FALSE leaves no ni attribute" begin
    r, w = run(() -> escalc("RR"; ai, bi, ci, di, include=fill(false, 3)))
    chk(r, [NA, NA, NA], [NA, NA, NA])
    @test nia(r) === nothing
    r, w = run(() -> escalc("SMD"; m1i=[10.5, 12.1, 9.8], m2i=[9.7, 11.8, 10.4], sd1i=[2.1, 3, 1.8], sd2i=[2.3, 2.8, 2], n1i=[20.0, 35, 15], n2i=[22.0, 30, 17], include=fill(false, 3)))
    @test nia(r) === nothing
    r, w = run(() -> escalc("RR"; ai, bi, ci, di, include=[false, true, false]))   # unchanged: attribute kept, NA where excluded
    @test isequal(nia(r), Union{Missing,Float64}[missing, 95.0, missing])
end

@testset "F4 CLESN / AUCN with a vtype shorter than k" begin
    kw = (m1i=[10.5, 12.1, 9.8, 15.2], m2i=[9.7, 11.8, 10.4, 13.9], sd1i=[2.1, 3, 1.8, 4], sd2i=[2.3, 2.8, 2, 3.5], n1i=[20.0, 35, 15, 50], n2i=[22.0, 30, 17, 48])
    for m in ("CLESN", "AUCN")
        r, w = run(() -> escalc(m; kw..., vtype=["LS", "UB", "HO"]))
        @test r == "For this outcome measure, 'vtype' must be 'LS' or 'HO'."
        @test w == ["longer object length is not a multiple of shorter object length"]
    end
    kw6 = (m1i=[10.5, 12.1, 9.8, 15.2, 11, 12], m2i=[9.7, 11.8, 10.4, 13.9, 10, 11], sd1i=[2.1, 3, 1.8, 4, 2, 2], sd2i=[2.3, 2.8, 2, 3.5, 2, 2], n1i=[20.0, 35, 15, 50, 20, 20], n2i=[22.0, 30, 17, 48, 20, 20])
    r, w = run(() -> escalc("CLESN"; kw6..., vtype=["LS", "HO", "LS"]))
    @test r == "For this outcome measure, 'vtype' must be 'LS' or 'HO'."
    @test w == String[]
end

@testset "F5 UCOR near r = 0 (x = 1 - r^2 rounds to 1)" begin
    r, w = run(() -> escalc("UCOR"; ri=[1e-10], ni=[5.0], vtype="UB"))
    @test isapprox(nv(r.yi)[1], 1.5707963267948985e-10; rtol=1e-12)
    @test isapprox(nv(r.vi)[1], 0.99999999999999867; atol=1e-14)    # gsl's 2F1 at x = 1: last digits differ by about 1e-15
    r, w = run(() -> escalc("UCOR"; ri=[1e-10], ni=[5.0]))
    @test isapprox(nv(r.vi)[1], 0.25; rtol=1e-12)
end

@testset "F6 'NaNs produced' warnings" begin
    nan1 = ["NaNs produced"]
    m = (m1i=[10.5, -3, 9.8], m2i=[9.7, 11.8, 10.4], sd1i=[2.1, 3, 1.8], sd2i=[2.3, 2.8, 2], ri=[.5, .6, .3], ni=[20.0, 35, 15])
    cv = (m1i=m.m1i, m2i=m.m2i, sd1i=m.sd1i, sd2i=m.sd2i, n1i=[20.0, 35, 15], n2i=[22.0, 30, 17])
    r, w = run(() -> escalc("CVR"; cv...))
    @test w == nan1
    chk(r, [-0.16743709407213067, NA, -0.041509627726185341], [0.054680893530360167, NA, 0.071388774988319192])
    r, w = run(() -> escalc("CVR"; cv..., correct=false))
    @test w == nan1
    chk(r, [-0.17022114985986714, NA, -0.04593709518702549], [0.054680893530360167, NA, 0.071388774988319192])
    r, w = run(() -> escalc("CVR"; cv..., m2i=[9.7, -11.8, 10.4]))        # two log() calls, both with a negative argument
    @test w == [nan1; nan1]
    r, w = run(() -> escalc("CVRC"; m...))
    @test w == nan1
    chk(r, [-0.16981558072393346, NA, -0.045828885014899644], [0.041913688461775116, NA, 0.068301673283732045])
    r, w = run(() -> escalc("ROMC"; m...))
    @test w == nan1
    chk(r, [0.07884380251820701, NA, -0.05953163064292661], [0.0024400042512488047, NA, 0.0033016732837320402])
    r, w = run(() -> escalc("ROMC"; m..., correct=false))
    @test w == nan1
    chk(r, [0.079249371654140685, NA, -0.059423420470800764], [0.0024400042512488047, NA, 0.0033016732837320402])
    for me in ("SPCOR", "ZSPCOR")
        r, w = run(() -> escalc(me; ri=[.2, .3], mi=[2.0, 30], ni=[25.0, 20], r2i=[.2, .4]))
        @test r == "One or more dfs are <= 0."
        @test w == nan1
    end
    r, w = run(() -> escalc("SPCOR"; ti=[1.2, -.8], mi=[2.0, 30], ni=[25.0, 20], r2i=[.2, .4]))
    @test r == "One or more dfs are <= 0."
    @test w == nan1
    r, w = run(() -> escalc("PCOR"; ti=[1.2, -.8], mi=[2.0, 30], ni=[25.0, 20]))
    @test r == "One or more dfs are <= 0."
    @test w == nan1
    r, w = run(() -> escalc("SPCOR"; ti=[1.2, -.8], mi=[2.0, 3], ni=[25.0, 20], r2i=[.2, .4]))
    @test w == String[]
    chk(r, [0.22883102141894213, -0.1549193338482967], [0.030633594710743804, 0.029731200000000003])
    # negative add
    ir = (x1i=[5.0, 0, 3], x2i=[4.0, 6, 8], t1i=[100.0, 60, 80], t2i=[90.0, 70, 100])
    r, w = run(() -> escalc("IRR"; ir..., add=-0.5))
    @test w == nan1
    chk(r, [0.11778303565638337, NA, -0.75768570169751648], [0.45000000000000001, NA, 0.45833333333333331])
    r, w = run(() -> escalc("IRSD"; ir..., add=-0.5))
    @test w == nan1
    chk(r, [0.012788287072087012, NA, -0.089193545164248156], [0.0052777777777777779, NA, 0.0056249999999999998])
    pr = (xi=[0.0, 12, 3], ni=[30.0, 45, 22])
    exp_p = Dict(
        "PLN" => ([NA, -1.3217558399823195, -1.9924301646902063], [NA, 0.061111111111111102, 0.28787878787878785]),
        "PLO" => ([NA, -1.0116009116784801, -1.8458266904983309], [NA, 0.11363636363636363, 0.38596491228070173]),
        "PRZ" => ([NA, -0.62292572321008777, -1.096803562093513], [NA, 0.040249417993524383, 0.11200396886614433]),
        "PAS" => ([NA, 0.54263910224965262, 0.37822819233418564], [NA, 0.0055555555555555558, 0.011363636363636364]),
        "PFT" => ([NA, 0.54828061152588625, 0.3998413993138985], [NA, 0.0054945054945054949, 0.011111111111111112]))
    for (me, (y, v)) in exp_p
        r, w = run(() -> escalc(me; pr..., add=-0.5))
        @test w == nan1
        chk(r, y, v)
    end
    ra = (xi=[0.0, 12, 3], ti=[10.0, 20, 8])
    exp_r = Dict(
        "IRLN" => ([NA, -0.51082562376599072, -0.98082925301172619], [NA, 0.083333333333333329, 0.33333333333333331]),
        "IRS" => ([NA, 0.7745966692414834, 0.61237243569579447], [NA, 0.012500000000000001, 0.03125]),
        "IRFT" => ([NA, 0.79041122203566916, 0.65973960844117108], [NA, 0.012500000000000001, 0.03125]))
    for (me, (y, v)) in exp_r
        r, w = run(() -> escalc(me; ra..., add=-0.5))
        @test w == nan1
        chk(r, y, v)
    end
    for me in ("RR", "OR")
        r, w = run(() -> escalc(me; ai=[0.0, 12, 5], bi, ci, di, add=-0.5))
        @test w == nan1
    end
end

@testset "F7 GEN with zero-length vectors" begin
    r, w = run(() -> escalc("GEN"; yi=Float64[], vi=Float64[]))
    @test r == "Argument 'include' is of length 0."
end

@testset "F9 digits as a whole Float64" begin
    x2 = escalc("RR"; ai, bi, ci, di, digits=2)
    xf = escalc("RR"; ai, bi, ci, di, digits=2.0)
    s2 = sprint(MP.print_escalc, x2)
    sf = sprint(MP.print_escalc, xf)
    @test sf == s2
    @test occursin("0.34", sf) && !occursin("0.336", sf)
end
