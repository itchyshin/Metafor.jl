# SPDX-License-Identifier: GPL-2.0-only
# W5 round 9 night, package 11 (Julia rma.mv gaps): Cholesky residuals of rma.mv fits, residuals(type = "rstandard" /
# "rstudent") of rma.mv fits with NA rows, and ranef() of rma.mv fits with NA rows under na.exclude / na.pass / na.fail.
# Every expected value is R metafor 5.3-4 output (R 4.6.0) of 6 December 2026 (lane planning/w5/jl-mv-cholesky and
# its scratch probe). Kind B tolerance (fits with estimated variance components): 1e-8 + 1e-6 |R|.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/w5r9n_mv_cholesky_naranef.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const IF = Metafor.InfluenceFamily

quiet(f) = with_logger(f, NullLogger())
emsg(f) = try quiet(f); "no error" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end
# R's NA positions must agree; numbers within kind B
function sameB(got, want)
    length(got) == length(want) || return false
    all(zip(got, want)) do (g, w)
        (isnan(w) || isnan(g)) ? (isnan(w) && isnan(g)) : abs(g - w) <= 1e-8 + 1e-6 * abs(w)
    end
end

const b = load_dataset("dat.bcg")
const dat = escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
const yna = Union{Missing,Float64}[i == 3 ? missing : dat.yi[i] for i in 1:13]            # R: yi[3] <- NA
const abna = Union{Missing,Float64}[i == 7 ? missing : Float64(b.ablat[i]) for i in 1:13]  # R: ablat[7] <- NA
const Dna = Dict{Symbol,Any}(:yi => yna, :vi => collect(Float64, dat.vi), :ablat => abna, :trial => Int.(b.trial))
const fna = quiet(() -> IF.rma_mv_with_data(Dna[:yi], Dna[:vi]; method="REML", data=Dna, mods="~ ablat", random=["~ 1 | trial"]))

@testset "residuals(rma.mv, type = \"cholesky\") with NA rows (R: residuals.rma)" begin
    R = [0.17573730599436405, -0.5062263705100064, NaN, -0.7889061593503354, -0.623119128038544, 0.9516051020644742, NaN,
         0.1854889386338974, -0.014457311884890214, -1.2934063058429284, -0.6689580326836536, 1.449307426339525, 1.8884196075664454]
    @test sameB(MP.residuals(fna; type="cholesky", na_action="na.exclude"), R)
    @test sameB(MP.residuals(fna; type="cholesky", na_action="na.pass"), R)
    @test sameB(MP.residuals(fna; type="cholesky"), R[.!isnan.(R)])
    @test emsg(() -> MP.residuals(fna; type="cholesky", na_action="na.fail")) == "Missing values in results."
end

@testset "residuals(rma.mv, type = \"rstandard\" / \"rstudent\") follows na.action (R: c(rstandard(object)\$z))" begin
    Rs = [0.17919016241166666, -0.539625949240541, NaN, -1.003998170612519, -0.700226526313806, 1.128281199166356, NaN,
          0.24433558788754553, -0.015134361983178819, -1.369064732307823, -0.776219596059774, 1.459747608880961, 1.960714382721213]
    Rt = [0.17945823845911238, -0.5332859230658757, NaN, -1.109374252895702, -0.6798781649475557, 1.434431341333575, NaN,
          0.16917168395336232, -0.01882314662280193, -1.4127841610766654, -0.7194671568031967, 1.4610765282103104, 2.09084877746297]
    @test sameB(quiet(() -> MP.residuals(fna; type="rstandard", na_action="na.exclude")), Rs)     # was: length 11
    @test sameB(quiet(() -> MP.residuals(fna; type="rstandard", na_action="na.pass")), Rs)
    @test sameB(quiet(() -> MP.residuals(fna; type="rstandard")), Rs[.!isnan.(Rs)])
    @test sameB(quiet(() -> MP.residuals(fna; type="rstudent", na_action="na.exclude")), Rt)      # was: length 11
    @test sameB(quiet(() -> MP.residuals(fna; type="rstudent")), Rt[.!isnan.(Rt)])
    @test emsg(() -> MP.residuals(fna; type="rstandard", na_action="na.fail")) == "Missing values in results."
    @test emsg(() -> MP.residuals(fna; type="rstudent", na_action="na.fail")) == "Missing values in results."
end

const K = load_dataset("dat.konstantopoulos2011")
const ykon = Union{Missing,Float64}[(K.district[i] == 18 || i == 1) ? missing : Float64(K.yi[i]) for i in eachindex(K.yi)]
const Dk = Dict{Symbol,Any}(:yi => ykon, :vi => collect(Float64, K.vi), :district => Int.(K.district), :school => Int.(K.school))
const fk = quiet(() -> IF.rma_mv_with_data(Dk[:yi], Dk[:vi]; method="REML", data=Dk, random=["~ 1 | district/school"]))

@testset "ranef(rma.mv) with NA rows: NA rows for the lost levels under na.exclude / na.pass (R: ranef.rma.mv)" begin
    Rd = [-0.14974126049984102, -0.07293032450954424, NaN, 0.250774518802247, -0.09540673926200349, -0.22425603725937399,
          0.543193017069989, -0.18757570502712737, 0.06898913234918784, -0.13053462547451095, -0.002511976189022387]
    for na in ("na.exclude", "na.pass")
        r = quiet(() -> MP.ranef(fk; na_action=na))
        nt = getfield(r, :nt)
        @test String.(collect(keys(nt))) == ["district", "district/school"]
        d = nt[1]; s = nt[2]
        @test d.rownames == ["11", "12", "18", "27", "56", "58", "71", "86", "91", "108", "644"]
        @test sameB(d.intrcpt, Rd)
        @test sameB(d.se[1:3], [0.18239159309226902, 0.12899675977383968, NaN])
        @test length(s.rownames) == 56 && s.rownames[1:5] == ["11/1", "11/2", "11/3", "11/4", "12/1"]
        @test findall(isnan, s.intrcpt) == [1, 9, 10, 11]                  # R: 11/1 and 18/1, 18/2, 18/3
        @test sameB(s.intrcpt[2:6], [-0.055474565373893316, 0.04090904683712597, -0.06312821776221834, 0.022597880540693976, -0.2563601612999449])
    end
    # na.omit: only the levels that are left
    d = getfield(quiet(() -> MP.ranef(fk)), :nt)[1]
    @test d.rownames == ["11", "12", "27", "56", "58", "71", "86", "91", "108", "644"]
    @test sameB(d.intrcpt, Rd[.!isnan.(Rd)])
end

@testset "ranef(rma.mv) under na.fail: the '~ 1 | id' elements are NULL (R leaves out[[j]] unassigned)" begin
    nt = getfield(quiet(() -> MP.ranef(fk; na_action="na.fail")), :nt)
    @test String.(collect(keys(nt))) == ["district", "district/school"]
    @test nt[1] === nothing && nt[2] === nothing                            # was: the NA-filled tables
    nt = getfield(quiet(() -> MP.ranef(fna; na_action="na.fail")), :nt)
    @test String.(collect(keys(nt))) == ["trial"] && nt[1] === nothing
end
