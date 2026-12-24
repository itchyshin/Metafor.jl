# SPDX-License-Identifier: GPL-2.0-only
# Two points found when the merge of the chained-call repairs was checked: logLik() gives a number with attributes, so what
# works on the number must work on it (R: round(logLik(res)) and the like), and model_matrix() of an rma.glmm fit is a copy
# (R copies on assignment). Values: live R 4.6.0 with metafor 5.3-4, 23 December 2026.
using Test, Logging
isdefined(Main, :Metafor) || @eval using Metafor
const M_LL = Main.Metafor

const B_LL = M_LL.load_dataset("dat.bcg")

@testset "logLik() works as a number" begin
    E = M_LL.escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=B_LL)
    l = M_LL.logLik(M_LL.rma(:yi, :vi; data=E))              # R: -12.20237
    @test round(l) == -12.0
    @test floor(l) == -13.0 && ceil(l) == -12.0 && trunc(l) == -12.0
    @test round(Int, l) === -12 && floor(Int, l) === -13 && ceil(Int, l) === -12
    @test round(l; digits=4) == -12.2024
    @test sign(l) == -1.0 && !isinteger(l)
    @test zero(l) === 0.0 && one(l) === 1.0
end

@testset "model_matrix() of an rma.glmm fit is a copy" begin
    f = with_logger(NullLogger()) do
        M_LL.rma_glmm(; measure="OR", ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=B_LL)
    end
    X = M_LL.model_matrix(f)
    X[1, 1] = 99.0
    @test f.X[1, 1] == 1.0
end

@testset "study labels of selmodel() of a trimfill() result" begin
    E = M_LL.escalc("ZCOR"; ri=:ri, ni=:ni, data=M_LL.load_dataset("dat.molloy2014"), slab=:authors)
    sel(m) = with_logger(NullLogger()) do
        M_LL.selmodel(M_LL.trimfill(M_LL.rma(:yi, :vi; data=E, method=m)); type="halfnorm")
    end
    for m in ("REML", "DL")              # R refits with method="ML": the studies are numbered
        @test string.(sel(m).slab) == string.(1:18)
    end
    s = sel("ML")                        # no refit: the labels of the trimfill() result stay
    @test string.(s.slab[[1, 18]]) == ["Axelsson et al..1", "Filled 2"]
    plain = with_logger(() -> M_LL.selmodel(M_LL.rma(:yi, :vi; data=E); type="halfnorm"), NullLogger())
    @test string(plain.slab[1]) == "Axelsson et al..1"
end
