# SPDX-License-Identifier: GPL-2.0-only
# Round 6, Julia plots: predict() objects without prediction interval bounds, and addpoly() of rma.mh / rma.peto fits.
#
# R's predict() has no pi.lb / pi.ub (NULL) for FE / EE / CE fits, rma.mh and rma.peto fits, and rma.mv fits with struct GEN or
# GDIAG. The port stores the confidence bounds there for its own use; the plot functions now read them as absent, as R does:
#   - addpoly() of a predict() object with addpred = TRUE warns "Could not extract prediction interval bounds." and draws no interval
#     (an error for any predstyle but "line"), instead of drawing an interval equal to the confidence interval;
#   - addpoly() of an rma.mv fit with struct GEN / GDIAG and addpred = TRUE does the same, instead of stopping with a field error;
#   - addpoly() of an rma.mh / rma.peto fit honours `level`;
#   - regplot() of a FE / EE / CE meta-regression with pi = TRUE, label = "piout" or a predict() object passed to `pred`
#     warns and draws no prediction band (the counts of polygon / lines calls below are those of R);
#   - labbe() of an rma.glmm FE fit with pi = TRUE stops as R does.
# Reference: R 4.6.0, metafor 5.3-4, macOS arm64 (dat.bcg, dat.konstantopoulos2011). Hexadecimal doubles below are R's.
using Test, Logging
using Metafor
const MP = Metafor

bcg = load_dataset("dat.bcg")
A = (ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg)
dat = escalc("RR"; A...)
const NOPI = "Could not extract prediction interval bounds."

polys(r) = [c for c in r.calls if c.fn == "polygon"]
nfn(calls, f) = count(c -> c.fn == f, calls)
function addpred_calls(f, pr; kw...)
    r = MP.Recorder(); MP.forest_trace(f; rec=r); n0 = length(r.calls)
    MP.addpoly_predict(pr; rec=r, kw...)
    r.calls[(n0 + 1):end]
end

@testset "addpoly(): level of rma.mh / rma.peto fits" begin
    f = rma_mh(; A...)
    want = Dict(95.0 => (-0x1.1b89acf9f033cp-1, -0x1.92785951b106p-2), 90.0 => (-0x1.14ebf76bbb201p-1, -0x1.9fb3c46e1b2d6p-2),
                80.0 => (-0x1.0d4b3a6e9de78p-1, -0x1.aef53e68559e8p-2))
    for (lv, w) in want
        r = MP.Recorder(); MP.forest_trace(f; rec=r); n0 = length(r.calls)
        MP.addpoly_rma(f; level=lv, rec=r)
        xs = Float64.(polys((calls=r.calls[(n0 + 1):end],))[1].args["x"])
        @test isapprox(minimum(xs), w[1]; rtol=1e-12)
        @test isapprox(maximum(xs), w[2]; rtol=1e-12)
    end
end

@testset "addpoly(predict(fit), addpred = TRUE) without pi.lb / pi.ub" begin
    fits = Dict("FE" => rma_uni(dat.yi, dat.vi; method="FE"), "EE" => rma_uni(dat.yi, dat.vi; method="EE"),
                "CE" => rma_uni(dat.yi, dat.vi; method="CE"), "mh" => rma_mh(; A...), "peto" => rma_peto(; A...),
                "glmm FE" => rma_glmm(; A..., measure="OR", model="UM.FS", method="FE"))
    for (nm, f) in fits
        @testset "$nm" begin
            pr = predict(f)
            calls = @test_logs (:warn, NOPI) addpred_calls(f, pr; addpred=true)
            # R: label, an empty segment, the confidence polygon and the model label: no prediction interval
            @test [c.fn for c in calls] == ["text", "segments", "polygon", "text"]
            @test all(isnan, Float64.(calls[2].args["x0"]))
            @test_logs (:warn, NOPI) @test_throws ErrorException addpred_calls(f, pr; predstyle="polygon")
        end
    end
    # a model with a prediction interval is untouched
    f = rma_uni(dat.yi, dat.vi; method="REML")
    calls = addpred_calls(f, predict(f); addpred=true)
    @test nfn(calls, "segments") == 3 && nfn(calls, "polygon") == 1
end

@testset "addpoly() with struct GEN / GDIAG, addpred = TRUE" begin
    dk = load_dataset("dat.konstantopoulos2011")
    dkd = (district=dk.district, school=dk.school, year=Float64.(dk.year))
    base = rma_uni(dk.yi, dk.vi)
    for st in ("GEN", "GDIAG")
        f = rma_mv(dk.yi, dk.vi; random=["~ year | district"], struct_=st, data=dkd, measure="SMD")
        r = MP.Recorder(); MP.forest_trace(base; rec=r); n0 = length(r.calls)
        @test_logs (:warn, NOPI) MP.addpoly_rma(f; addpred=true, rec=r)
        calls = r.calls[(n0 + 1):end]
        @test [c.fn for c in calls] == ["text", "segments", "polygon", "text"]
        r = MP.Recorder(); MP.forest_trace(base; rec=r)
        @test_logs (:warn, NOPI) @test_throws ErrorException MP.addpoly_rma(f; predstyle="polygon", rec=r)
        r = MP.Recorder(); MP.forest_trace(base; rec=r)
        @test_logs (:warn, NOPI) MP.addpoly_predict(predict(f); addpred=true, rec=r)
    end
end

@testset "regplot() of a FE meta-regression: no prediction band" begin
    ablat = Float64.(bcg.ablat); xv = collect(range(15, 55; length=9))
    NOBAND = "Cannot draw prediction interval for the given model."
    NOLAB = "Cannot label points based on the prediction interval for the given model."
    NOPRED = "Object passed to 'pred' argument does not contain prediction interval information."
    count_(o) = (nfn(o.trace, "polygon"), nfn(o.trace, "lines"), length(o.trace))
    ff = rma_uni(dat.yi, dat.vi; mods="~ablat", data=(ablat=ablat,), method="FE")
    fr = rma_uni(dat.yi, dat.vi; mods="~ablat", data=(ablat=ablat,), method="REML")
    prF = predict(ff; newmods=reshape(xv, :, 1)); prR = predict(fr; newmods=reshape(xv, :, 1))
    rp(f; kw...) = MP.regplot(f; draw=false, kw...)
    # (polygon, lines, all calls) of R's regplot.rma()
    o = @test_logs (:warn, NOBAND) rp(ff; pi=true);                              @test count_(o) == (1, 3, 9)
    o = @test_logs (:warn, NOBAND) (:warn, NOLAB) rp(ff; pi=true, label="piout"); @test count_(o) == (1, 3, 9)
    o = @test_logs (:warn, NOLAB) rp(ff; label="piout");                          @test count_(o) == (1, 3, 9)
    o = @test_logs (:warn, NOBAND) rp(ff; pi=true, transf=exp);                  @test count_(o) == (1, 3, 9)
    o = rp(ff; label="ciout");                                                   @test count_(o) == (1, 3, 19)
    o = @test_logs (:warn, NOPRED) rp(ff; pred=prF, xvals=xv, pi=true);          @test count_(o) == (1, 3, 9)
    o = @test_logs (:warn, NOPRED) rp(ff; pred=prF, xvals=xv, pi=true, transf=exp); @test count_(o) == (1, 3, 9)
    # a fit with a prediction interval still draws the band
    o = rp(fr; pi=true);                                                         @test count_(o) == (2, 5, 12)
    o = rp(fr; pred=prR, xvals=xv, pi=true);                                     @test count_(o) == (2, 5, 12)
end

@testset "labbe() of an rma.glmm FE fit with pi = TRUE" begin
    fg = rma_glmm(; A..., measure="OR", model="UM.FS", method="FE")
    @test_throws ArgumentError("'x' and 'y' lengths differ") MP.labbe(fg; draw=false, pi=true)
    @test MP.labbe(fg; draw=false, ci=true) !== nothing
    fr = rma_glmm(; A..., measure="OR", model="UM.FS")
    @test MP.labbe(fr; draw=false, pi=true) !== nothing
end

@testset "addpoly(predict()) without prediction interval: R's order of the checks" begin
    # R 5.3-4, dat.bcg (RR), rma(yi, vi, mods = ~ ablat, method = "FE"), predict(newmods = 10) and predict(newmods = c(10, 30)):
    # one row stops for the missing bounds, two rows stop first because only one polygon may use such a style; both warn before.
    # A wrong predstyle stops without the warning.
    b = Metafor.load_dataset("dat.bcg"); d = Metafor.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
    f = Metafor.rma_uni(d.yi, d.vi; mods="~ablat", data=(ablat=Float64.(b.ablat),), method="FE")
    msg(nm, ps) = try Metafor.addpoly_predict(Metafor.predict(f; newmods=nm); addpred=true, predstyle=ps); "ok" catch e; e.msg end
    W = (:warn, "Could not extract prediction interval bounds.")
    for ps in ("polygon", "bar", "diamond", "shade", "line2", "dist")
        @test (@test_logs W msg([10.0], ps)) == "Cannot add prediction interval if 'pi.lb' and 'pi.ub' are unspecified."
        @test (@test_logs W msg([10.0, 30.0], ps)) == "Can only use predstyle='$ps' when plotting a single polygon."
    end
    @test (@test_logs W msg([10.0, 30.0], "line")) == "ok"
    @test occursin("should be one of", @test_logs msg([10.0], "zzz"))
end
