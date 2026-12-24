# SPDX-License-Identifier: GPL-2.0-only
# The Julia translations of R's LAPACK routines (src/port/rlapack_pure.jl) against R's own libRlapack.dylib, bit for bit.
#
# MvROrder calls DPOTRF, DPOTRI, DGETRF and DGESV of R's library when R is installed and the Julia translations when it is
# not. Both are run here on the same matrices and every output double must have the same 64 bits (NaN and the sign of
# zero included), and a failure must be the same failure with the same message. The matrices are random and near-singular
# ones of every order from 1 to 40 and of orders around the block size 64 (the blocked loops), plus the failing cases.
# With R's library hidden through the test hook the routines must still be available and give those same bits.
#
# The comparison needs macOS arm64 with R installed (the reference); elsewhere the file checks only what it can.
# A larger run of the same comparison (61,280 matrices, each at two memory alignments) is recorded in src/port/PROVENANCE-rlapack-pure.md.
using Test, Random, LinearAlgebra
using Metafor

const MVR = Metafor.MvROrder
bits(x) = reinterpret(UInt64, vec(Matrix{Float64}(x)))
samebits(x, y) = size(x) == size(y) && bits(x) == bits(y)

# the value, or the error message, of f under the Julia translation (pure = true) or R's library (pure = false)
function run_with(f, pure::Bool)
    MVR.use_pure!(pure)
    MVR.PURE[] == pure || error("could not switch the LAPACK source")
    try
        return f()
    catch e
        e isa MVR.RLinAlgError || rethrow()
        return e.msg
    end
end
same(a::AbstractString, b::AbstractString) = a == b
same(a::AbstractArray, b::AbstractArray) = samebits(a, b)
same(a::Float64, b::Float64) = a === b
same(a, b) = false

# symmetric matrices: kind 1 well conditioned, 2 nearly dependent columns, 3 variances of very different size,
# 4 Hilbert-like, 5 rank deficient plus rounding (may or may not factor), 6 exactly singular or indefinite
function spd(rng, n, kind)
    if kind == 1
        X = randn(rng, n + 3, n); return X' * X
    elseif kind == 2
        X = randn(rng, n + 3, n)
        n > 1 && (X[:, n] = X[:, 1] .+ 1e-8 .* randn(rng, n + 3))
        return X' * X
    elseif kind == 3
        X = randn(rng, n + 3, n); d = exp10.(12 .* rand(rng, n) .- 6)
        return (X' * X) .* (d * d')
    elseif kind == 4
        return [1.0 / (i + j - 1) for i in 1:n, j in 1:n] .+ 1e-13 .* I(n)
    elseif kind == 5
        X = randn(rng, max(1, n - 1), n); S = X' * X
        return S .+ (1e-15 * rand(rng)) .* I(n)
    else
        X = randn(rng, n, n); S = X + X'
        return S
    end
end
# general matrices: kind 1 random, 2 nearly singular, 3 exactly singular (a repeated column), 4 tiny and huge entries
function gen(rng, n, kind)
    A = randn(rng, n, n)
    if kind == 2 && n > 1
        A[:, n] = A[:, 1] .* (1 + 1e-15) .+ 1e-14 .* randn(rng, n)
    elseif kind == 3 && n > 1
        A[:, n] = A[:, 1]
    elseif kind == 4
        A .*= exp10.(600 .* rand(rng, n, n) .- 300)
    end
    return A
end

const ORDERS = vcat(1:40, [63, 64, 65, 66, 100, 127, 128, 129, 130, 200])

if Sys.isapple() && Sys.ARCH === :aarch64 && MVR.available() && !MVR.use_pure!(false)
    @testset "DPOTRF and DPOTRI: Julia translation equals R's libRlapack bit for bit" begin
        rng = MersenneTwister(20261222)
        nbad = 0; ncase = 0; nfail = 0
        for n in ORDERS, kind in 1:6, rep in 1:(n <= 40 ? 6 : 2)
            S = spd(rng, n, kind)
            a = run_with(() -> MVR.chol(S), false); b = run_with(() -> MVR.chol(S), true)
            ncase += 1; same(a, b) || (nbad += 1)
            if a isa Matrix
                c = run_with(() -> MVR.chol2inv(a), false); d = run_with(() -> MVR.chol2inv(a), true)
                same(c, d) || (nbad += 1)
            else
                nfail += 1
            end
        end
        @test nbad == 0
        @test ncase > 1500 && nfail > 100          # the failing branch (leading minor not positive) is compared too
        # the failures R's chol() and chol2inv() report
        for S in ([1.0 2.0; 2.0 1.0], [NaN 0.0; 0.0 1.0], zeros(3, 3), [1.0 1.0; 1.0 1.0], [Inf 0.0; 0.0 1.0], fill(-1.0, 1, 1))
            @test same(run_with(() -> MVR.chol(S), false), run_with(() -> MVR.chol(S), true))
        end
        for R in ([1.0 2.0; 0.0 0.0], [0.0 1.0; 0.0 1.0], [2.0 NaN; 0.0 1.0], zeros(1, 1))
            @test same(run_with(() -> MVR.chol2inv(R), false), run_with(() -> MVR.chol2inv(R), true))
        end
        @test run_with(() -> MVR.chol([1.0 2.0; 2.0 1.0]), true) == "the leading minor of order 2 is not positive"
        @test run_with(() -> MVR.chol2inv([1.0 2.0; 0.0 0.0]), true) == "element (2, 2) is zero, so the inverse cannot be computed"
    end

    @testset "DGETRF and DGESV: Julia translation equals R's libRlapack bit for bit" begin
        rng = MersenneTwister(20261223)
        nbad = 0; ncase = 0; nsing = 0
        for n in ORDERS, kind in 1:4, rep in 1:(n <= 40 ? 6 : 2)
            A = gen(rng, n, kind)
            a = run_with(() -> MVR.detmod(A), false); b = run_with(() -> MVR.detmod(A), true)
            ncase += 1; same(a, b) || (nbad += 1)
            for B in (Matrix{Float64}(I, n, n), randn(rng, n, 1), randn(rng, n, 3))
                c = run_with(() -> MVR.solve(A, B), false); d = run_with(() -> MVR.solve(A, B), true)
                same(c, d) || (nbad += 1)
                c isa String && (nsing += 1)
            end
        end
        @test nbad == 0
        @test ncase > 1000 && nsing > 0
        for A in (zeros(2, 2), [1.0 2.0; 2.0 4.0], [0.0 1.0; 1.0 0.0], [5e-324 1.0; 1.0 1.0], [1e-310 0.0; 3.0 1e-320], [NaN 1.0; 1.0 2.0])
            @test same(run_with(() -> MVR.detmod(A), false), run_with(() -> MVR.detmod(A), true))
            @test same(run_with(() -> MVR.solve(A, [1.0 0.0; 0.0 1.0]), false), run_with(() -> MVR.solve(A, [1.0 0.0; 0.0 1.0]), true))
        end
        @test run_with(() -> MVR.solve(zeros(2, 2), ones(2, 1)), true) == "Lapack routine dgesv: system is exactly singular: U[1,1] = 0"
    end
    MVR.use_pure!(false)
else
    @testset "R's libRlapack is not available here: no reference to compare with" begin
        @test_skip "needs macOS arm64 with R installed"
    end
end

@testset "test hook: with R's library hidden the routines are the Julia translations" begin
    if Sys.isapple() && Sys.ARCH === :aarch64
        was_pure = MVR.PURE[]
        S = [4.0 2.0 0.6; 2.0 2.0 0.5; 0.6 0.5 3.0]
        ref = was_pure ? nothing : (MVR.chol(S), MVR.chol2inv(MVR.chol(S)), MVR.detmod(S), MVR.solve(S, [1.0 0.0; 0.0 1.0; 2.0 3.0]))
        MVR.HIDE[] = true
        try
            @test MVR._find_rlapack() == ""
            @test MVR.available()                     # the R-order paths no longer need R's library
            @test MVR.use_pure!(false) === true       # asked for R's library: it is hidden, the translation stays
            @test occursin("Julia translation", MVR.lapack_source())
            got = (MVR.chol(S), MVR.chol2inv(MVR.chol(S)), MVR.detmod(S), MVR.solve(S, [1.0 0.0; 0.0 1.0; 2.0 3.0]))
            @test got[1] ≈ cholesky(Symmetric(S)).U && got[2] ≈ inv(S) && got[3] ≈ logdet(S)
            ref === nothing || @test all(same(ref[i], got[i]) for i in 1:4)
            @test Metafor.GlmmROrder._load(MVR.available) && Metafor.LsROrder._load(MVR.available) && Metafor.SelROrder._load(MVR.available)
            d, Q = MVR.symeig(S)                      # DSYEVR is not translated: Julia's LAPACK, values decreasing
            @test issorted(d; rev=true) && Q * Diagonal(d) * Q' ≈ S
        finally
            MVR.HIDE[] = false
            MVR.use_pure!(was_pure)
        end
        @test MVR.PURE[] == was_pure
    else
        @test !MVR.available()
    end
end
