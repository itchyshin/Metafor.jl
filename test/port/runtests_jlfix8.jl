# SPDX-License-Identifier: GPL-2.0-only
# Points found outside the claims by the independent check of runtests_jlfix7.jl (JLFIX7-VERIFY.md), each against
# fresh R 5.3-4 output:
#   1. cumul() and cumul_plot_data() of rma_mh() fits with IRR and IRD refit from x1i, x2i, t1i, t2i (before, every
#      row was NA and cumul_plot_data() threw); a refit that fails for another reason than a stopping fit is no
#      longer hidden
#   3. an explicit digits= in regtest(), ranktest(), matreg() and selmodel() is used as R uses it
#   4. poly() of degree 1: the coefficient name has no trailing "1" (R's model.matrix() for a one-column matrix)
#   6. predict() of a model with one moderator and named newmods: the names are the row labels
#   7. predict() with newmods named in part (one empty name): read by position, as R
#   and the two deliberate differences written in COMPATIBILITY.md, against R's own result:
#   2. funnel(yi, vi; yaxis="wi") with a missing vi: R stops by accident, here the study is removed (since JLFIX9;
#      R's values for the remaining studies are in runtests_jlfix9.jl)
#   5. the full-rank check: Julia's eigenvalue of X'X is the accurate one, so yi ~ year + I(year^2) on
#      dat.hackshaw1998 stops here and fits in R; with control evtol below it both fit and agree
# Oracle: oracle_jlfix8/oracle-jlfix8.json (make_jlfix8.R).
# Tolerance: rtol 1e-8 for the rma_mh refits (closed forms), 1e-5 for REML fits and their predictions; text line by
# line (trailing blanks and empty first / last lines aside); names, slab and error messages exact.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix8.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix8", "oracle-jlfix8.json"))
quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "NaN" ? NaN : u == "Inf" ? Inf : u == "-Inf" ? -Inf : Float64(u)
fl(v) = Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
strs(v) = String[string(s) for s in (v isa AbstractVector ? v : [v])]
errmsg(f) = try quiet(f); "NO ERROR" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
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
@test O["version"] == "5.3.4"

const BCG = MP.load_dataset("dat.bcg")
const BD = let e = quiet(() -> escalc("RR"; ai=BCG.tpos, bi=BCG.tneg, ci=BCG.cpos, di=BCG.cneg))
    (yi=Float64.(e.yi), vi=Float64.(e.vi), ablat=Float64.(BCG.ablat), year=Float64.(BCG.year))
end
const HART = let h = MP.load_dataset("dat.hart1999")
    (x1i=Float64.(h.x1i), t1i=Float64.(h.t1i), x2i=Float64.(h.x2i), t2i=Float64.(h.t2i), year=Float64.(h.year))
end
const PT = let p = O["pt"]
    (x1i=fl(p["x1i"]), t1i=fl(p["t1i"]), x2i=fl(p["x2i"]), t2i=fl(p["t2i"]), yr=fl(p["yr"]))
end
mh(m, d; kw...) = rma_mh(; measure=m, x1i=d.x1i, t1i=d.t1i, x2i=d.x2i, t2i=d.t2i, kw...)

# ---------------------------------------------------------------------------------------------------------------
# 1. cumul() of rma_mh() with person-time data
@testset "1. cumul() of rma_mh() with IRR and IRD" begin
    C = O["cumul"]
    # name => (measure, data, fit keywords, cumul keywords)
    cases = Dict{String,Tuple}(
        "hart_irr"       => ("IRR", HART, (;), (;)),
        "hart_ird"       => ("IRD", HART, (;), (;)),
        "hart_irr_order" => ("IRR", HART, (;), (order=HART.year,)),
        "hart_ird_dec"   => ("IRD", HART, (;), (order=HART.year, decreasing=true)),
        "hart_irr_coll"  => ("IRR", HART, (;), (order=HART.year, collapse=true)),
        "hart_irr_exp"   => ("IRR", HART, (;), (transf=true,)),
        "hart_irr_sub"   => ("IRR", HART, (subset=[-2],), (order=HART.year,)),
        "hart_ird_dig"   => ("IRD", HART, (digits=2,), (;)),
        "hart_irr_arg"   => ("IRR", HART, (;), (digits=3,)),
        "pt_irr"         => ("IRR", PT, (;), (;)),
        "pt_ird"         => ("IRD", PT, (;), (;)),
        "pt_irr_order"   => ("IRR", PT, (;), (order=PT.yr,)),
        "pt_ird_coll"    => ("IRD", PT, (;), (order=PT.yr, collapse=true)),
        "pt_irr_nodrop"  => ("IRR", PT, (drop00=false, add=0.5, to="all"), (;)))
    @test length(C) == length(cases)
    for (n, (m, d, fkw, ckw)) in cases
        o = C[n]
        @testset "$n" begin
            @test o["ok"]
            fit = quiet(() -> mh(m, d; fkw...))
            r = try quiet(() -> cumul(fit; ckw...)) catch e; e end
            @test !(r isa Exception)
            r isa Exception && (@info "unexpected error" n sprint(showerror, r); continue)
            @test same(Float64.(r["k"]), fl(o["k"]); rtol=0)
            @test !all(isnan, Float64.(r["estimate"]))
            for c in ("estimate", "se", "zval", "pval", "ci.lb", "ci.ub", "Q", "Qp", "I2", "H2")
                @test same(Float64.(r[c]), fl(o[c]); rtol=1e-8)
            end
            @test strs(r["slab"]) == strs(o["slab"])
            @test sametext(r, o["text"])
            # the function behind the cumulative forest plot (no digits argument there)
            pk = (; (k => v for (k, v) in pairs(ckw) if k != :digits)...)
            p = try quiet(() -> MP.cumul_plot_data(fit; pk...)) catch e; e end
            @test !(p isa Exception)
            p isa Exception && (@info "unexpected error in cumul_plot_data" n sprint(showerror, p); continue)
            @test same(Float64.(p.k), fl(o["k"]); rtol=0)
            for (jf, c) in ((:estimate, "estimate"), (:se, "se"), (:pval, "pval"), (:ci_lb, "ci.lb"), (:ci_ub, "ci.ub"), (:Q, "Q"), (:I2, "I2"))
                @test same(Float64.(getproperty(p, jf)), fl(o[c]); rtol=1e-8)
            end
        end
    end
    # a failure that is not a stopping fit is no longer turned into a row of NA
    @test MP.InfluenceFamily._refit_stopped(ArgumentError("x")) && MP.InfluenceFamily._refit_stopped(ErrorException("x"))
    @test !MP.InfluenceFamily._refit_stopped(KeyError("ai")) && !MP._refit_stopped(MP._nofield_error(Int, :ai))
    @test !MP._refit_stopped(MethodError(+, ("a",)))
end

# ---------------------------------------------------------------------------------------------------------------
# 3. digits= in the call
@testset "3. digits= in regtest, ranktest, matreg, selmodel" begin
    D = O["digits"]
    r3 = quiet(() -> rma(:yi, :vi; data=BD, digits=3))
    r0 = quiet(() -> rma(:yi, :vi; data=BD))
    rm = quiet(() -> rma(:yi, :vi; mods="~ ablat", data=BD))
    Rs = [1 0.3 0.5; 0.3 1 0.2; 0.5 0.2 1]
    Vs = [0.010 0 0; 0 0.012 0; 0 0 0.011]
    calls = Dict{String,Function}(
        "regtest_fit5"  => () -> regtest(r3; digits=5),
        "regtest_def2"  => () -> regtest(r0; digits=2),
        "regtest_lm1"   => () -> regtest(r0; model="lm", predictor="vi", digits=1),
        "regtest_mod6"  => () -> regtest(rm; digits=6),
        "regtest_vec2"  => () -> regtest(BD.yi; vi=BD.vi, digits=2),
        "regtest_named" => () -> regtest(r3; digits=(est=1,)),
        "ranktest_fit2" => () -> ranktest(r3; digits=2),
        "ranktest_def6" => () -> ranktest(r0; digits=6),
        "ranktest_vec1" => () -> ranktest(BD.yi; vi=BD.vi, digits=1),
        "matreg_n2"     => () -> matreg(3, [1, 2]; R=Rs, n=40, digits=2),
        "matreg_n6"     => () -> matreg(1, 3; R=Rs, n=25, digits=6),
        "matreg_V3"     => () -> matreg(3, [1, 2]; R=Rs, V=Vs, digits=3),
        "matreg_sum2"   => () -> MP.matreg_summary(matreg(3, [1, 2]; R=Rs, n=40, digits=2)),
        "sel_log2"      => () -> selmodel(r3; type="logistic", digits=2),
        "sel_step2"     => () -> selmodel(r0; type="stepfun", steps=[0.05, 0.10], digits=2),
        "sel_pred2"     => () -> predict(selmodel(r3; type="logistic", digits=2)))
    @test length(D) == length(calls)
    for (n, f) in calls
        @testset "$n" begin
            r = try quiet(f) catch e; e end
            @test !(r isa Exception)
            r isa Exception && (@info "unexpected error" n sprint(showerror, r); continue)
            @test sametext(r, D[n])
        end
    end
    # digits= is now an argument of selmodel(), not one of the extra arguments R disregards with a warning
    w =Test.collect_test_logs(() -> selmodel(r0; type="logistic", digits=2))[1]
    @test !any(l -> occursin("disregarded", string(l.message)), w)
end

# ---------------------------------------------------------------------------------------------------------------
# 4. poly() of degree 1
@testset "4. poly() of degree 1: coefficient name" begin
    Po = O["poly"]
    forms = Dict("named_raw" => "yi ~ poly(ablat, degree=1, raw=TRUE)", "pos_raw" => "yi ~ poly(ablat, 1, raw=TRUE)",
                 "named_orth" => "yi ~ poly(ablat, degree=1)", "pos_orth" => "yi ~ poly(ablat, 1)", "default" => "yi ~ poly(ablat)",
                 "with_year" => "yi ~ poly(ablat, degree=1, raw=TRUE) + year",
                 "two_terms" => "yi ~ poly(ablat, 1, raw=TRUE) + poly(year, 2, raw=TRUE)")
    @test length(Po) == length(forms)
    for (n, fm) in forms
        o = Po[n]
        @testset "$n" begin
            if !o["ok"]
                @test errmsg(() -> rma(fm, :vi; data=BD)) == o["msg"]
                continue
            end
            r = try quiet(() -> rma(fm, :vi; data=BD)) catch e; e end
            @test !(r isa Exception)
            r isa Exception && (@info "unexpected error" n sprint(showerror, r); continue)
            @test r.coefnames == String.(o["names"])
            @test isapprox(r.beta, fl(o["beta"]); rtol=1e-5, atol=1e-9)
            @test isapprox(r.se, fl(o["se"]); rtol=1e-4, atol=1e-9)
            @test isapprox(r.tau2, fl(o["tau2"])[1]; rtol=1e-4, atol=1e-8)
        end
    end
    # degree 2 keeps the numbered names
    r2 = quiet(() -> rma("yi ~ poly(ablat, 2, raw=TRUE)", :vi; data=BD))
    @test r2.coefnames == ["intrcpt", "poly(ablat, 2, raw = TRUE)1", "poly(ablat, 2, raw = TRUE)2"]
end

# ---------------------------------------------------------------------------------------------------------------
# 6, 7. predict() with named newmods
@testset "6, 7. predict() with named newmods" begin
    Na = O["named"]
    r1 = quiet(() -> rma(:yi, :vi; mods="~ year", data=BD))
    r1n = quiet(() -> rma(BD.yi, BD.vi; mods=reshape(BD.ablat, :, 1), intercept=false))     # R: mods = ~ 0 + ablat
    bd = MP.load_dataset("dat.bangertdrowns2004")
    r4 = quiet(() -> rma(:yi, :vi; mods="~ grade + length + minutes + meta", data=bd))
    calls = Dict{String,Function}(
        "one_ab"      => () -> predict(r1; newmods=(a=1985, b=1990)),
        "one_year"    => () -> predict(r1; newmods=(year=1990,)),
        "one_three"   => () -> predict(r1; newmods=(early=1950, mid=1965, late=1980), transf=exp),
        "one_noint"   => () -> predict(r1n; newmods=(north=50, south=-20)),
        "one_partial" => () -> predict(r1; newmods=["a" => 1985, "" => 1990]),
        "part_four"   => () -> predict(r4; newmods=["grade" => 2, "" => 10, "minutes" => 30, "meta" => 1]),
        "part_first"  => () -> predict(r4; newmods=["" => 4, "length" => 5, "" => 20, "" => 0]),
        "part_transf" => () -> predict(r4; newmods=["grade" => 2, "" => 10, "minutes" => 30, "meta" => 1], transf=exp))
    @test length(Na) == length(calls)
    for (n, f) in calls
        o = Na[n]
        @testset "$n" begin
            @test o["ok"]
            p = try quiet(f) catch e; e end
            @test !(p isa Exception)
            p isa Exception && (@info "unexpected error" n sprint(showerror, p); continue)
            for (jf, rn) in ((:pred, "pred"), (:se, "se"), (:ci_lb, "ci.lb"), (:ci_ub, "ci.ub"), (:pi_lb, "pi.lb"), (:pi_ub, "pi.ub"))
                @test same(Float64.(getproperty(p, jf)), fl(o[rn]); rtol=1e-5)
            end
            @test strs(p.slab) == strs(o["slab"])
            @test sametext(p, o["text"])
        end
    end
    # the same values without names; a model with more moderators keeps "" for one row
    @test quiet(() -> predict(r1; newmods=(a=1985, b=1990))).pred == quiet(() -> predict(r1; newmods=[1985, 1990])).pred
    @test quiet(() -> predict(r1; newmods=[1985, 1990])).slab == [1, 2]   # R: seq_len(k.new), whole numbers (jl-type-records-13dec)
    @test quiet(() -> predict(r4; newmods=["grade" => 2, "" => 10, "minutes" => 30, "meta" => 1])).pred ==
          quiet(() -> predict(r4; newmods=[2, 10, 30, 1])).pred
end

# ---------------------------------------------------------------------------------------------------------------
# 2. funnel(yi, vi; yaxis="wi") with a missing vi (deliberate difference, COMPATIBILITY.md)
@testset "2. funnel(yaxis=\"wi\") with a missing vi: R stops, here the study is removed" begin
    F = O["funnel_wi"]
    @test !F["na_vi"]["ok"] && F["na_vi"]["msg"] == "missing value where TRUE/FALSE needed"
    yi = fl(F["yi"]); vi = fl(F["vi"])
    r = quiet(() -> funnel(yi, vi; yaxis="wi", draw=false))
    keep = .!isnan.(vi)                         # the study with the missing vi is removed, as with every other yaxis
    @test Float64.(r.x) == yi[keep]
    @test same(Float64.(r.y), 100 .* (1 ./ vi[keep]) ./ sum(1 ./ vi[keep]); rtol=1e-12)
    # a missing yi is removed as in R
    s = quiet(() -> funnel([0.41, NaN, 0.77, 0.05, 0.28], [0.090, 0.031, 0.21, 0.054, 0.047]; yaxis="wi", draw=false))
    @test same(Float64.(s.x), fl(F["na_yi"]["x"]); rtol=1e-12) && same(Float64.(s.y), fl(F["na_yi"]["y"]); rtol=1e-10)
end

# ---------------------------------------------------------------------------------------------------------------
# 5. the full-rank check (deliberate difference, COMPATIBILITY.md)
@testset "5. full-rank check: accurate eigenvalue against R's bound" begin
    Fr = O["fullrank"]
    hk = MP.load_dataset("dat.hackshaw1998")
    H = (yi=Float64.(hk.yi), vi=Float64.(hk.vi), year=Float64.(hk.year))
    X = hcat(ones(length(H.year)), H.year, H.year .^ 2)
    ev = minimum(MP.InfluenceFamily.eigvals(MP.InfluenceFamily.Symmetric(X' * X)))
    @test ev < 1e-7 < fl(Fr["hk_ev_R"])[1]       # Julia's value is below the bound, R's eigen() returns one above it
    msg = "Model matrix not of full rank. Cannot fit model."
    @test Fr["hk_quad"]["ok"] && Fr["hk_poly"]["ok"]
    @test errmsg(() -> rma(:yi, :vi; mods="~ year + I(year^2)", data=H)) == msg
    @test errmsg(() -> rma(:yi, :vi; mods="~ poly(year, degree=2, raw=TRUE)", data=H)) == msg
    # with a lower bound both fit, and agree
    r = quiet(() -> rma(:yi, :vi; mods="~ year + I(year^2)", data=H, control=Dict(:evtol => 1e-10)))
    o = Fr["hk_evtol"]
    @test r.coefnames == String.(o["names"])
    @test isapprox(r.beta, fl(o["beta"]); rtol=1e-4)
    @test isapprox(r.se, fl(o["se"]); rtol=1e-4)
    @test isapprox(r.tau2, fl(o["tau2"])[1]; rtol=1e-4, atol=1e-8)
    @test fl(Fr["hk_quad"]["beta"]) == fl(o["beta"])  # R's own fit with the default bound is the same fit
    # dat.bcg: both stop
    @test !Fr["bcg_quad"]["ok"] && Fr["bcg_quad"]["msg"] == msg
    @test errmsg(() -> rma(:yi, :vi; mods="~ year + I(year^2)", data=BD)) == msg
end
