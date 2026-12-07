# SPDX-License-Identifier: GPL-2.0-only
# Slice S5 (text output): the BCG example of metafor's `rma` help page (escalc RR, rma REML, mods ablat + year, FE,
# predict(transf=exp), confint, anova btt, leave1out) compared with the console text produced by real R
# (planning/p5/oracle-s5.json; generator make-s5.R beside it). The comparison is exact, character for character.
# R's capture.output() drops the final newline, so the expected R output is oracle * "\n".
# Run: julia --project=. test/port/runtests_s5.jl   (from the repository root)

using Test, Logging
push!(LOAD_PATH, @__DIR__)          # stacked env providing JSON (see test/port/Project.toml)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const ORACLE = (get(ENV, "METAFOR_PLANNING", normpath(joinpath(@__DIR__, "..", "..", "..", "metafor-py", "planning"))) * "/p5/oracle-s5.json")
oracle = JSON.parsefile(ORACLE)

# dat.bcg (metafor)
const BCG = (trial=collect(1:13),
    author=["Aronson", "Ferguson & Simes", "Rosenthal et al", "Hart & Sutherland", "Frimodt-Moller et al", "Stein & Aronson",
            "Vandiviere et al", "TPT Madras", "Coetzee & Berjak", "Rosenthal et al", "Comstock et al", "Comstock & Webster", "Comstock et al"],
    year=[1948, 1949, 1960, 1977, 1973, 1953, 1973, 1980, 1968, 1961, 1974, 1969, 1976],
    tpos=[4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27],
    tneg=[119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886],
    cpos=[11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29],
    cneg=[128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825],
    ablat=[44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33],
    alloc=["random", "random", "random", "random", "alternate", "alternate", "random", "random", "random",
           "systematic", "systematic", "systematic", "systematic"])

txt(x) = sprint(show, MIME"text/plain"(), x)
R(key) = oracle[key] * "\n"

dat = escalc("RR"; ai=BCG.tpos, bi=BCG.tneg, ci=BCG.cpos, di=BCG.cneg, data=BCG)
res  = rma_uni(dat.yi, dat.vi)                                              # REML (default)
res2 = rma_uni(dat.yi, dat.vi; mods=(ablat=Float64.(BCG.ablat), year=Float64.(BCG.year)))
res3 = rma_uni(dat.yi, dat.vi; method="FE")

@testset "S5 numerics (yi, vi)" begin
    @test isapprox(Float64.(dat.yi), Float64.(oracle["vi_check"]["yi"]); rtol=1e-12, atol=1e-14)
    @test isapprox(Float64.(dat.vi), Float64.(oracle["vi_check"]["vi"]); rtol=1e-12, atol=1e-14)
end

@testset "S5 text output equals R's, character for character" begin
    @test txt(dat) == R("escalc_print")
    @test txt(head(dat)) == R("escalc_head")
    @test txt(res) == R("rma_print")
    @test txt(summary(res)) == R("rma_summary")
    @test txt(res2) == R("rma_mods_print")
    @test txt(res3) == R("rma_fe_print")
    @test txt(predict(res; transf=exp)) == R("predict_print")
    @test txt(predict(res2; newmods=[30, 1950])) == R("predict_mods_print")
    @test txt(confint(res)) == R("confint_print")
    @test txt(anova(res2; btt=2)) == R("anova_print")
    @test txt(leave1out(res)) == R("leave1out_print")
end

@testset "S5 other paths print (structure only; no R oracle)" begin
    rk = rma_uni(dat.yi, dat.vi; test="knha")
    t = txt(rk)
    @test occursin("tval", t) && occursin("  df  ", t)
    rkm = rma_uni(dat.yi, dat.vi; mods=(ablat=Float64.(BCG.ablat),), test="knha")
    @test occursin("Test of Moderators (coefficient 2):\nF(df1 = 1, df2 = 11) = ", txt(rkm))
    @test !occursin("pi.lb", txt(predict(res3)))                                # no PI for FE models (as R)
    @test occursin("ablat", txt(confint(res2; fixed=true, random=false)))
    @test occursin("-1 ", txt(leave1out(res3))) && !occursin("tau2", txt(leave1out(res3)))
end
