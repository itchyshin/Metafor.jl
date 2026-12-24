# SPDX-License-Identifier: GPL-2.0-only
# Round 12, cluster jl-A: list.rma coercions of cumul / leave1out (rma.mh) / matreg predict / selection-model confint results,
# negative subscripts of a vcovmat, the factor columns and row names of escalc frames, and the fmt* helpers, against R 4.6.0 /
# metafor 5.3-4 (expected values from R: dat.bcg, selmodel(type = "stepfun", steps = 0.025, alternative = "less")).
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 julia --project=<env with JSON> test/port/w5r12_jla_containers.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MF = Metafor
q(f) = with_logger(f, NullLogger())

ai = [4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27]
bi = [119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886]
ci = [11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29]
di = [128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825]
ablat = [44.0, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33]

@testset "cumul: list.rma coercions" begin
    es = q(() -> escalc("RR"; ai=ai, bi=bi, ci=ci, di=di))
    u = q(() -> rma_uni(es.yi, es.vi; method="DL"))
    cu = q(() -> cumul(u))
    a = as_data_frame(cu)
    @test a.names == ["k", "estimate", "se", "zval", "pval", "ci.lb", "ci.ub", "Q", "Qp", "tau2", "I2", "H2"]
    @test size(a) == (13, 12)
    @test isapprox(a["estimate"][3], -1.33023414924278; rtol=1e-8)
    @test isapprox(a["se"][3], 0.30688500311038; rtol=1e-8)
    @test size(as_matrix(cu)) == (13, 12)
    h = as_data_frame(head(cu, 2))
    @test isapprox(h["estimate"], [-0.889311333920205, -1.325003442244875]; rtol=1e-8)
    t = as_data_frame(tail(cu, 2))
    @test t.rownames == ["12", "13"]
    @test isapprox(t["se"], [0.188918704126077, 0.178742089535403]; rtol=1e-8)
    @test cu["order"] == collect(1:13)                            # R: x$order is the whole numbers 1..k by default
end

@testset "cumul of an rma.ls fit stops with R's text" begin
    es = q(() -> escalc("RR"; ai=ai, bi=bi, ci=ci, di=di))
    l = q(() -> rma_uni(es.yi, es.vi; mods="~ ablat", scale="~ ablat", data=Dict{Symbol,Any}(:ablat => ablat)))
    err = try cumul(l); nothing catch e; e end
    @test err isa ArgumentError && err.msg == "Method not available for objects of class \"rma.ls\"."
end

@testset "leave1out of rma.mh: list.rma coercions" begin
    mh = q(() -> rma_mh(; ai=ai, bi=bi, ci=ci, di=di, measure="OR"))
    l = q(() -> leave1out(mh))
    a = as_data_frame(l)
    @test size(a) == (13, 10)
    @test a.rownames[1:3] == ["-1", "-2", "-3"]
    @test isapprox(a["estimate"][1:2], [-0.470955301640372, -0.460171643081496]; rtol=1e-6)
    @test isapprox(a["Q"][1:2], [163.230867745708, 156.499978644208]; rtol=1e-6)
    @test size(as_matrix(l)) == (13, 10)
    @test size(as_data_frame(head(l, 2))) == (2, 10)
end

@testset "matreg predict: list.rma coercions" begin
    R = [1 .5 .3 .2; .5 1 .1 .2; .3 .1 1 .4; .2 .2 .4 1.0]
    mr = q(() -> matreg(1, [2, 3, 4]; R=(mat=R, names=["y", "a", "b", "c"]), n=100))
    p = matreg_predict(mr, [0.1 0.2 0.3; 0.5 -0.5 1.0])
    a = as_data_frame(p)
    @test a.names == ["pred", "se", "ci.lb", "ci.ub"]
    @test a.rownames == ["1", "2"]
    @test size(as_matrix(p)) == (2, 4)
    p2 = matreg_predict(mr, [0.1 0.2 0.3; 0.5 -0.5 1.0]; addx=true)
    @test as_data_frame(p2).names == ["pred", "se", "ci.lb", "ci.ub", "X.a", "X.b", "X.c"]
    @test size(as_matrix(p2)) == (2, 7)
    @test size(as_data_frame(tail(p, 1))) == (1, 4)
end

@testset "selection-model confint: as.data.frame" begin
    es = q(() -> escalc("RR"; ai=ai, bi=bi, ci=ci, di=di))
    u = q(() -> rma_uni(es.yi, es.vi; method="ML"))
    s = q(() -> selmodel(u; type="stepfun", steps=[0.025], alternative="less"))
    ci1 = q(() -> confint(s))
    a = as_data_frame(ci1)
    @test a.dimnames[1] == ["tau^2", "tau", "delta.2"]
    @test isapprox(parent(a), [0.291244699184290 0.1071491555160393 0.892178346471712;
                               0.539670917489807 0.3273364561365558 0.944551928943937;
                               0.635529779307733 0.0980952827555407 3.886209587288326]; rtol=1e-4)
    ci2 = q(() -> confint(s; tau2=true))
    b = as_data_frame(ci2)
    @test b.dimnames[1] == ["tau^2", "tau"]
    @test size(b) == (2, 3)
    @test isapprox(parent(b)[1, :], [0.291244699184290, 0.107149155516039, 0.892178346471712]; rtol=1e-4)
end

@testset "vcovmat: negative and zero subscripts" begin
    es = q(() -> escalc("RR"; ai=ai, bi=bi, ci=ci, di=di))
    um = q(() -> rma_uni(es.yi, es.vi; mods="~ ablat", data=Dict{Symbol,Any}(:ablat => ablat)))
    V = vcov_mat(um; type="obs")
    @test size(subset_vcovmat(V, -1, -1)) == (12, 12)
    @test subset_vcovmat(V, -1, -1).dimnames[1][1] == "2"
    @test size(subset_vcovmat(V, [-1, -2], nothing)) == (11, 13)
    @test size(subset_vcovmat(V, 0, nothing)) == (0, 13)
    @test_throws ErrorException subset_vcovmat(V, [1, -2], nothing)
    @test_throws ErrorException subset_vcovmat(V, 14, nothing)
end

@testset "escalc frames: factor columns, row names" begin
    d = (ai=[4.0, 6, 3, 62, 33], bi=[119.0, 300, 228, 13536, 5036], ci=[11.0, 29, 11, 248, 47], di=[128.0, 274, 209, 12619, 5761],
         alloc=MF.EsFactor(["random", "alternate", "other"], Union{Missing,String}["random", "random", missing, "alternate", "random"]))
    x = q(() -> escalc("RR"; data=d, ai=:ai, bi=:bi, ci=:ci, di=:di))
    @test x.frame.cols[5].v isa MF.EsFactor                      # R: a factor column stays a factor
    @test x.frame.cols[5].v.levels == ["random", "alternate", "other"]
    xs = q(() -> escalc("RR"; data=d, ai=:ai, bi=:bi, ci=:ci, di=:di, subset=[2, 4, 5]))
    @test xs.frame.rn_int && xs.frame.rownames == ["2", "4", "5"]   # R: integer row names after subset
    @test xs.frame.cols[5].v isa MF.EsFactor
    # [.factor with a negative or logical subscript keeps the levels
    f = MF.EsFactor(["b", "a", "c"])
    @test f[[-1]] isa MF.EsFactor && collect(f[[-1]]) == ["a", "c"] && f[[-1]].levels == ["a", "b", "c"]
    @test collect(f[[true, false, true]]) == ["b", "c"]
    @test_throws ArgumentError f[[1, -2]]
    ef = MF.EscalcMethods.EFactor(["b", "a", "c"])
    @test ef[[2, 3]] isa MF.EscalcMethods.EFactor && ef[[2, 3]].levels == ["a", "b", "c"] && collect(ef[[-1]]) == ["a", "c"]
    hf = MF.HFactor(["b", "a", "c"])
    @test hf[[1, 2]].levels == ["a", "b", "c"] && hf[[-1]].codes == [1, 3]
    # [.escalc: one column of an escalc object (R returns the column)
    ex = q(() -> escalc("RR"; data=(ai=d.ai, bi=d.bi, ci=d.ci, di=d.di), ai=:ai, bi=:bi, ci=:ci, di=:di))
    col = ex[:, "yi"]
    @test length(col) == 5 && isapprox(col[1], log(4 / 123 / (11 / 139)); rtol=1e-10)
    @test MF.rsubset(ex, 1:2, "vi") isa AbstractVector
    # rbind.data.frame row names (R: rbind(x[4:5, ], x[1:2, ]) is "4" "5" "1" "2")
    @test MF.rownames(MF.rbind(MF.rsubset(ex, [4, 5], :), MF.rsubset(ex, [1, 2], :))) == ["4", "5", "1", "2"]
    A = MF.EscalcFrame(["id"], Any[[1, 2]]; rn=["A", "B"], rnkind=:chr); B = MF.EscalcFrame(["id"], Any[[3, 4]])
    @test MF.rownames(MF.rbind(A, B)) == ["A", "B", "1", "2"]
end

@testset "aggregate with na_rm = false and a missing label" begin
    g = q(() -> escalc("GEN"; yi=[.1, .3, .2, .5], vi=[.01, .02, .015, .03],
                       data=(study=[1, 1, 2, 2], lab=Union{Missing,String}["a", missing, "b", "b"])))
    r = q(() -> aggregate(g; cluster=:study, rho=0.5, na_rm=false))
    @test r isa MF.Escalc
    @test size(r.yi) == (2,)
end

@testset "zero-row escalc: the names wrap at the width" begin
    es = q(() -> escalc("RR"; data=(ai=[4.0, 6], bi=[119.0, 300], ci=[11.0, 29], di=[128.0, 274], alloc=["random", "alternate"]),
                        ai=:ai, bi=:bi, ci=:ci, di=:di))
    z = MF.rsubset(es, Int[], :)
    txt = sprint(io -> MF.print_escalc(io, z; width=40))
    lines = split(txt, '\n')
    @test any(startswith("[1] ai    bi    ci    di    alloc yi"), lines)
    @test any(startswith("[7] vi"), lines)
    @test any(startswith("<0 rows>"), lines)
end

@testset "fmtx / fmtp: character input and matrices" begin
    r = MF.fmtx(["a", "b"])
    @test r.values == ["a", "b"] && r.names == ["a", "b"] && r.noquote
    m = MF.fmtp(MF.HMatrix([.5 .01; .0001 1.0]; rownames=["r1", "r2"], colnames=["c1", "c2"]))
    @test m.values == ["0.5000" "0.0100"; "0.0001" "1.0000"]
    @test m.rownames == ["r1", "r2"] && m.colnames == ["c1", "c2"]
end
