# SPDX-License-Identifier: GPL-2.0-only
# Four user-path defects, tests first against metafor 5.3-4 (oracle_jlfixes/jlfixes.json; generator
# make_jlfixes.R, simulated data plus the metadat Berkey and BCG sets, no data rows stored):
#  1. model-matrix columns from a formula (factor:numeric interactions, margins, term and variable order), rma_mv Berkey
#  2. funnel(refline = NaN) (R: refline = NA)
#  3. to_long / to_table / to_wide / rcalc accept a DataFrame
#  4. coefficient names from DataFrame columns, column symbols and tables passed as `mods`
# Run: julia --project=. test/port/runtests_jlfixes.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
import DataFrames

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfixes", "jlfixes.json"))
fl(v) = Float64[x === nothing ? NaN : x for x in v]
quiet(f) = with_logger(f, NullLogger())
SIM = (yi=fl(O["sim"]["yi"]), vi=fl(O["sim"]["vi"]), x=fl(O["sim"]["x"]), f=String.(O["sim"]["f"]), g=String.(O["sim"]["g"]))

@testset "1. model matrix from a formula (rma_uni, rma_mv)" begin
    for (form, r) in O["uni"]
        m = quiet(() -> rma(SIM.yi, SIM.vi; mods=form, data=SIM, method="REML"))
        @testset "rma_uni $form" begin
            @test m.coefnames == String.(r["names"])
            @test m.beta ≈ fl(r["beta"]) atol=1e-6 rtol=1e-6
            @test m.QE ≈ r["QE"] atol=1e-6 rtol=1e-6
        end
    end
    data_id = merge(SIM, (id=collect(1:30),))
    for (form, r) in O["mv"]
        m = quiet(() -> rma_mv(SIM.yi, SIM.vi; mods=form, random="~ 1 | id", data=data_id, method="REML"))
        @testset "rma_mv $form" begin
            @test m.coefnames == String.(r["names"])
            @test m.beta ≈ fl(r["beta"]) atol=1e-5 rtol=1e-5
        end
    end
    dat = Metafor.load_dataset("dat.berkey1998")
    trials = unique(dat.trial)
    V = bldiag([Matrix{Float64}(hcat(dat.v1i[dat.trial .== t], dat.v2i[dat.trial .== t])) for t in trials]...)
    dat.yearc = dat.year .- 1983
    b = quiet(() -> rma_mv(dat.yi, V; mods="~ 0 + outcome + outcome:yearc", random="~ outcome | trial", struct_="UN", data=dat, method="ML"))
    R = O["berkey"]
    @testset "Berkey outcome:yearc keeps one slope per outcome" begin
        @test b.p == R["p"] == 4
        @test b.coefnames == String.(R["names"])
        @test b.beta ≈ fl(R["beta"]) atol=1e-5
        @test logLik(b) ≈ R["ll"] atol=1e-5
        @test b.QE ≈ R["QE"] atol=1e-4
    end
end

@testset "2. funnel with refline = NaN" begin
    dat = Metafor.load_dataset("dat.bcg")
    es = escalc("RR", ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg)
    F = O["funnel"]
    res = rma(es.yi, es.vi)
    r = quiet(() -> funnel(res; refline=NaN, draw=false))
    usr(xlim) = (w = xlim[2] - xlim[1]; [xlim[1] - 0.04w, xlim[2] + 0.04w])
    @test usr(r.xlim) ≈ fl(F["usr_sei"])[1:2] atol=1e-6
    @test r.x ≈ fl(F["x"]) atol=1e-8
    @test r.y ≈ fl(F["y"]) atol=1e-8
    @test isnan(r.refline)
    r3 = quiet(() -> funnel(res; refline=NaN, yaxis="vi", level=[90, 95, 99], draw=false))
    @test usr(r3.xlim) ≈ fl(F["usr_vi3"])[1:2] atol=1e-6
    ft = quiet(() -> Metafor.funnel_trace(res; refline=NaN, draw=false))
    @test ft.rec.usr[1:2] ≈ fl(F["usr_sei"])[1:2] atol=1e-6
    res2 = rma(es.yi, es.vi; mods=dat.ablat)
    r2 = quiet(() -> funnel(res2; refline=NaN, draw=false))
    @test usr(r2.xlim) ≈ fl(F["usr_mod"])[1:2] atol=1e-6
end

@testset "3. reshape functions accept a DataFrame" begin
    dat = Metafor.load_dataset("dat.bcg")
    nt = (; (Symbol(n) => dat[!, n] for n in names(dat))...)
    a = Metafor.to_long("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=dat)
    b = Metafor.to_long("OR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=nt)
    @test a isa Metafor.Reshape.RFrame
    @test a.names == b.names
    @test all(repr(a[n]) == repr(b[n]) for n in a.names)
    @test Metafor.Reshape._as_frame(dat).names == String.(names(dat))
    @test_throws MethodError Metafor.Reshape._as_frame(3)
end

@testset "4. coefficient names from columns" begin
    dat = Metafor.load_dataset("dat.bcg")
    es = escalc("RR", ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg)
    d = copy(dat); d.yi = es.yi; d.vi = es.vi
    C = O["cols"]
    chk(m, key; atol=1e-6) = (@test m.coefnames == String.(C[key]["names"]); @test m.beta ≈ fl(C[key]["beta"]) atol=atol)
    @testset "DataFrame of moderators" begin
        chk(rma(d.yi, d.vi; mods=d[:, [:ablat, :year]]), "frame_two")
        chk(quiet(() -> rma_mv(d.yi, d.vi; mods=d[:, [:ablat, :year]], random="~ 1 | trial", data=d)), "mv_frame_two"; atol=1e-4)
    end
    @testset "column symbols looked up in data" begin
        chk(rma(:yi, :vi; mods=[:ablat, :year], data=d), "cbind_two")
        chk(rma(:yi, :vi; mods=(:ablat, :year), data=d), "cbind_two")
        chk(rma(:yi, :vi; mods=:ablat, data=d), "vector_one")     # R: a single vector is named "mods"
        chk(rma(:yi, :vi; mods=[:ablat], data=d), "cbind_one")
        @test_throws ArgumentError rma(:yi, :vi; mods=[:ablat, :nope], data=d)
        @test_throws ArgumentError rma(:yi, :vi; mods=:alloc, data=d)
    end
    @testset "formula and NamedTuple keep working" begin
        chk(rma(:yi, :vi; mods="~ ablat + year", data=d), "formula_two")
        chk(rma(d.yi, d.vi; mods=(ablat=d.ablat, year=d.year)), "cbind_two")
    end
    @testset "plain matrix is named .1, .2 (R 5.3-4 .make.unique(); J24)" begin
        @test rma(d.yi, d.vi; mods=hcat(d.ablat, d.year)).coefnames == ["intrcpt", ".1", ".2"]
    end
end

@testset "5. funnel for rma_glmm and rma_ls" begin
    dat = Metafor.load_dataset("dat.bcg")
    es = escalc("RR", ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg)
    d = copy(dat); d.yi = es.yi; d.vi = es.vi
    F = O["funnel"]
    fits = Dict(
        "glmm" => () -> rma_glmm(ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg, measure="OR", model="UM.FS"),
        "ls_int" => () -> rma(:yi, :vi; data=d, scale="~ ablat"),
        "ls_mod" => () -> rma(:yi, :vi; data=d, mods="~ ablat", scale="~ ablat"))
    for key in ("glmm", "ls_int", "ls_mod")
        @testset "$key" begin
            m = quiet(fits[key])
            r = quiet(() -> funnel(m; draw=false))
            @test r.rec.usr ≈ fl(F[key]["usr"]) atol=1e-4 rtol=1e-5
            @test r.x ≈ fl(F[key]["x"]) atol=1e-5
            @test r.y ≈ fl(F[key]["y"]) atol=1e-5
        end
    end
end

@testset "6. radial for rma_glmm" begin
    dat = Metafor.load_dataset("dat.bcg")
    F = O["funnel"]["radial_glmm"]
    m = quiet(() -> rma_glmm(ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg, measure="OR", model="UM.FS"))
    r = quiet(() -> radial(m; draw=false))
    # the GLMM fit (tau2) agrees with R to about 1e-5 relative, which carries into x and y
    @test r.x ≈ fl(F["x"]) rtol=1e-4
    @test r.y ≈ fl(F["y"]) rtol=1e-4
    @test r.ids == Int.(F["ids"])
    @test r.trace isa AbstractVector
    # the same call on a model with moderators is refused, as in R
    @test_throws ArgumentError radial(quiet(() -> rma_glmm(ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg, measure="OR", model="UM.FS", mods=reshape(dat.ablat, :, 1))); draw=false)
end
