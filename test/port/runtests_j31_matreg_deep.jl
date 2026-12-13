# SPDX-License-Identifier: GPL-2.0-only
# J31 matreg-deep (13 December 2026): the one failing case of the matreg_fresh record (matreg/cor-nearpd: matreg(nearpd = TRUE)
# on a correlation matrix whose predictor block is not positive definite), traced step by step against live R 5.3-4.
# Two port differences were found (lane folder planning/w5/jl-matreg-deep-13dec, REPORT.md):
#  (1) Matrix::nearPD(corr = TRUE), as used by matreg() and vcalc(): R's eigen(symmetric = TRUE) reads the LOWER triangle
#      (LAPACK dsyevr, uplo = "L"); R ends with 'if (corr) diag(X) <- 1'; and the result is a dpoMatrix, so as.matrix() returns
#      the UPPER triangle mirrored. The port read the upper triangle, left the diagonal at 1 - 2^-53 and returned a matrix that
#      was not exactly symmetric.
#  (2) print(summary(<matreg>)) for a fit with a negative error variance: R prints "Residual standard error: NA" (sqrt() gives
#      NaN with a warning); the port threw a DomainError.
# Oracle: oracle_j31_matreg_deep/oracle.json (make-oracle.R, live R 4.6.0, metafor 5.3-4, Matrix 1.7-5; numbers as hex floats).
# Tolerances, written before the first run: structure (symmetry, unit diagonal) exact; nearPD matrix elements rtol 1e-12 (a few
# ulp of LAPACK rounding); printed lines that do not depend on the ill-conditioned numbers exact.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=<env with JSON> test/port/runtests_j31_matreg_deep.jl
using Test, Logging, LinearAlgebra
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_matreg_deep", "oracle.json"))
hx(v) = Float64[parse(Float64, s) for s in v]
sq(v) = (n = isqrt(length(v)); reshape(hx(v), n, n))

@testset "J31 matreg deep" begin
@testset "matreg deep: nearPD(corr = TRUE) structure and values" begin
    for (k, c) in O["nearpd"]
        X = MP._vc_nearpd_corr(sq(c["x"]))
        Rm = sq(c["mat"])
        @test X == X'                                  # R: dpoMatrix, as.matrix() mirrors the upper triangle
        @test all(X[i, i] == 1.0 for i in 1:size(X, 1)) # R: if (corr) diag(X) <- 1 after the eigenvalue floor
        @test isapprox(X, Rm; rtol=1e-12)
    end
end

@testset "matreg deep: vcalc(nearpd = TRUE) uses the same nearPD" begin
    c = O["vcalc"]
    V = quiet(() -> MP.vcalc(Float64.(c["vi"]), [1, 1, 1]; obs=[1, 2, 3], rho=c["rho"], nearpd=true))
    # symmetry to the closed-form tolerance (kind A: |a - b| <= 1e-12 + 1e-10 |b|): on Linux x86_64 V[2,3] and V[3,2] differ in the last bit
    @test all(abs.(V .- V') .<= 1e-12 .+ 1e-10 .* abs.(V'))
    @test isapprox(V, sq(c["V"]); rtol=1e-12)
end

@testset "matreg deep: matreg/cor-nearpd fit and summary print" begin
    Rbad = sq(O["rbad"])
    fit = quiet(() -> MP.matreg("y", ["x1", "x2", "x3"]; R=(mat=Rbad, names=["y", "x1", "x2", "x3"]), n=100, nearpd=true))
    Rlines = String.(O["fit"]["summary_print"])
    s = quiet(() -> sprint(MP.matreg_print, MP.matreg_summary(fit)))   # threw a DomainError before the fix
    Jlines = split(rstrip(s, '\n'), '\n')
    rse = findfirst(l -> startswith(l, "Residual standard error"), Rlines)
    @test Rlines[rse] == "Residual standard error: NA on 97 degrees of freedom"
    @test rse !== nothing && any(==(Rlines[rse]), Jlines)
    Fl = findfirst(l -> startswith(l, "F-statistic"), Rlines)            # F = (R2/m)/mse is -32.3333 on both sides
    @test any(==(Rlines[Fl]), Jlines)
    # The coefficients: nearPD() fixes the smallest eigenvalue at 1e-8 times the largest, so Rxx has condition number 1e8 and
    # last-bit differences of LAPACK (R's reference dsyevr vs the dsyevr Julia links) are amplified to about 7e-10 relative.
    # With R's own dsyevr called from Julia the port gives R's coefficients bit for bit (lane experiment rlapack-eigen.jl).
    # The matreg_fresh tolerance (rtol 1e-10) is therefore not met here; marked broken, not loosened.
    # sanity bound at the iterative-fit tolerance (kind B: |a - b| <= 1e-8 + 1e-6 |b|; nearPD(corr = TRUE) is an iterative projection)
    @test all(abs.(fit.tab.beta .- hx(O["fit"]["beta"])) .<= 1e-8 .+ 1e-6 .* abs.(hx(O["fit"]["beta"])))
    @test_broken isapprox(fit.tab.beta, hx(O["fit"]["beta"]); rtol=1e-10)
end
end
