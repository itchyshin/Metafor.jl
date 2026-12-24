# SPDX-License-Identifier: GPL-2.0-only
# as.matrix.list.rma with one row after transf, and the error text of [.vcovmat outside the matrix, against R 4.6.0 / metafor 5.3-4
# (5 Dec 2026, planning/w5/jl-listrma; expected values from R):
#   yi <- c(.1,.3,-.2,.5); vi <- c(.01,.02,.03,.015); as.matrix(predict(rma(yi, vi), transf = exp)) is a named vector (R drops the one-row matrix
#   when it removes the se column); with ~ x the result stays a 4 x 5 matrix; vcov(rma(yi, vi), type = "obs")[5, 1] and ["9", "1"] stop with
#   "subscript out of bounds".
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 julia --project=<env with JSON> test/port/runtests_w5_wp5_listrma.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MF = Metafor
errmsg(f) = try f(); nothing catch e; e isa ErrorException ? e.msg : sprint(showerror, e) end
yi = [0.1, 0.3, -0.2, 0.5]; vi = [0.01, 0.02, 0.03, 0.015]; D = Dict{Symbol,Any}(:yi => yi, :vi => vi, :x => [1.0, 2, 3, 4])
r = with_logger(NullLogger()) do; rma_uni(yi, vi); end
@testset "as_matrix_list_rma: one row after transf is a named vector" begin
    m = MF.as_matrix_list_rma(predict(r; transf=exp))
    @test m isa MF.NamedVec
    @test m.names == ["pred", "ci.lb", "ci.ub", "pi.lb", "pi.ub"]
    @test isapprox(m.values, [1.20622554108922153, 0.91327228276141847, 1.59315034895905372, 0.68662085968088793, 2.11904435389888679]; rtol=1e-8)
    m2 = MF.as_matrix_list_rma(predict(with_logger(() -> rma_uni(yi, vi; mods="~ x", data=D), NullLogger()); transf=exp))
    @test size(m2) == (4, 5) && m2.dimnames[2] == ["pred", "ci.lb", "ci.ub", "pi.lb", "pi.ub"]
    m3 = MF.as_matrix_list_rma(predict(r))           # no transf: R keeps the one-row matrix
    @test size(m3) == (1, 6)
    # one column left after se is removed: R gives a vector named by the study labels
    # (R: as.matrix(structure(list(pred = c(1, 2), se = c(.1, .2), slab = c("a", "b"), transf = TRUE), class = "list.rma")) is c(a = 1, b = 2))
    m4 = MF.as_matrix_list_rma(MF.RmaList((pred=[1.0, 2.0], se=[0.1, 0.2], slab=["a", "b"], transf=true), "list.rma"))
    @test m4 isa MF.NamedVec && m4.names == ["a", "b"] && m4.values == [1.0, 2.0]
end
@testset "subset_vcovmat outside the matrix: R's text" begin
    V = MF.vcov_mat(r; type="obs")
    @test errmsg(() -> MF.subset_vcovmat(V, 5, 1)) == "subscript out of bounds"
    @test errmsg(() -> MF.subset_vcovmat(V, "9", "1")) == "subscript out of bounds"
    @test errmsg(() -> MF.subset_vcovmat(V, [1, 5], nothing)) == "subscript out of bounds"
    @test errmsg(() -> MF.subset_vcovmat(Matrix(parent(V)), ["1"], nothing)) == "subscript out of bounds"   # no dimnames
end
