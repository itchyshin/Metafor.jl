# SPDX-License-Identifier: GPL-2.0-only
# Julia 1.10 (the lower bound in Project.toml): NamedVec and MatrixColumn took only a Vector. In Julia 1.10 `vec` and
# `reshape` of a matrix whose element type is a small union (Union{Missing,Float64}, ...) give a Base.ReshapedArray,
# so NamedVec(names, vec(M)) and MatrixColumn(vec(M)) threw a MethodError there (they work from Julia 1.11 on).
# The same fault class as HMatrix (runtests_jl110_compat.jl). The tests build the ReshapedArray directly, so they
# show the fault on every Julia version.
# Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jl110_namedvec_matrixcolumn.jl
using Test
using Metafor
const MNV = Metafor

@testset "jl110: NamedVec from a vector that is not a Vector" begin
    M = Union{Missing,Float64}[1.0 3.0; missing 4.0]
    r = Base.ReshapedArray(M, (4,), ())                  # what vec(M) is in Julia 1.10
    nv = MNV.NamedVec(["a", "b", "c", "d"], r)
    @test nv.values isa Vector{Union{Missing,Float64}}
    @test isequal(nv.values, [1.0, missing, 3.0, 4.0]) && nv.names == ["a", "b", "c", "d"]
    nv2 = MNV.NamedVec(["a", "b", "c", "d"], vec(M))     # the call a user makes
    @test nv2.values isa Vector{Union{Missing,Float64}} && isequal(nv2.values, nv.values)
    for T in (Union{Missing,Int}, Union{Missing,Bool}, Union{Nothing,Float64})
        A = Matrix{T}(undef, 2, 1); A[1, 1] = T >: Missing ? missing : nothing; A[2, 1] = one(nonmissingtype(Base.nonnothingtype(T)))
        w = MNV.NamedVec(["x", "y"], Base.ReshapedArray(A, (2,), ()))
        @test w.values isa Vector{T} && length(w.values) == 2
    end
    @test MNV.NamedVec(["p", "q"], view([1.0, 2.0, 3.0], 2:3)).values == [2.0, 3.0]
    # a Vector is still stored as it is, not copied
    v = [1.0, 2.0]
    @test MNV.NamedVec(["a", "b"], v).values === v
    # names of another type are a MethodError, not a constructor that calls itself
    @test_throws MethodError MNV.NamedVec(split("a b"), v)
    @test_throws MethodError MNV.NamedVec(split("a b"), Base.ReshapedArray([1.0 2.0], (2,), ()))
    @test_throws MethodError MNV.NamedVec(["a", "b"], 1.0)
end

@testset "jl110: MatrixColumn from a vector that is not a Vector" begin
    M = Union{Missing,String}["a" "c"; missing "d"]
    r = Base.ReshapedArray(M, (4,), ())
    mc = MNV.MatrixColumn(r)
    @test mc.v isa Vector{Union{Missing,String}} && isequal(mc.v, ["a", missing, "c", "d"])
    @test mc isa AbstractVector{Union{Missing,String}} && length(mc) == 4 && mc[3] == "c"
    mc2 = MNV.MatrixColumn(vec(Union{Missing,Float64}[1.0 3.0; missing 4.0]))
    @test mc2.v isa Vector{Union{Missing,Float64}} && isequal(mc2.v, [1.0, missing, 3.0, 4.0])
    v = ["a", "b"]
    @test MNV.MatrixColumn(v).v === v                    # a Vector is kept as it is
    @test copy(MNV.MatrixColumn(v)).v == v
    @test_throws MethodError MNV.MatrixColumn("a")
    @test_throws MethodError MNV.MatrixColumn(["a" "b"])  # a matrix is not a column
end
