# SPDX-License-Identifier: GPL-2.0-only
# Julia 1.10 (the lower bound in Project.toml): two faults that Julia 1.11 and later do not show.
#  (a) HMatrix took only a Matrix. In Julia 1.10 `reshape` of a Vector{Union{Missing,Float64}} gives a
#      Base.ReshapedArray, so building an R matrix with missing values, and replmiss() on one, threw a MethodError.
#  (b) test/port/run_all.jl read `c.passes` from Test.get_test_counts, which returns a tuple in Julia 1.10, so the
#      child stopped before it printed its counts and every passing suite was reported as "did not finish".
# Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jl110_compat.jl   (from the repository root)
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

@testset "jl110: HMatrix from a matrix that is not a Matrix" begin
    v = Union{Missing,Float64}[1.0, missing, 3.0, 4.0]
    r = Base.ReshapedArray(v, (2, 2), ())           # what reshape(v, 2, 2) is in Julia 1.10
    m = MP.HMatrix(r, nothing, ["a", "b"])
    @test m.data isa Matrix{Union{Missing,Float64}}
    @test isequal(m.data, [1.0 3.0; missing 4.0])
    @test m.rownames === nothing && m.colnames == ["a", "b"]
    mk = MP.HMatrix(r; rownames=["r1", "r2"])
    @test mk.data isa Matrix{Union{Missing,Float64}} && mk.rownames == ["r1", "r2"] && mk.colnames === nothing
    m2 = MP.HMatrix(reshape(v, 2, 2), nothing, nothing)   # the call of the helpers suite
    @test m2.data isa Matrix{Union{Missing,Float64}} && isequal(m2.data, m.data)
    # a Matrix is still stored as it is, not copied
    d = [1.0 2.0; 3.0 4.0]
    @test MP.HMatrix(d, nothing, nothing).data === d
    @test MP.HMatrix(d; colnames=["x", "y"]).data === d
    # replmiss() on a matrix reshapes a Vector{Union{Missing,Float64}} itself
    x = MP.HMatrix(Union{Missing,Float64}[1.0 missing; missing 4.0], ["r1", "r2"], ["a", "b"])
    w = MP.replmiss(x, 0.0)
    @test w isa MP.HMatrix && w.data isa Matrix
    @test isequal(w.data, [1.0 0.0; 0.0 4.0])
    @test w.rownames == ["r1", "r2"] && w.colnames == ["a", "b"]
    # the functions that failed with the helpers oracle: fmtx, dfround, replmiss with such a matrix
    f = MP.fmtx(MP.HMatrix(r, nothing, nothing); digits=2)
    @test size(f.values) == (2, 2) && f.values[1, 1] == "1.00"
end

@testset "jl110: row or column names of another type are a MethodError" begin
    # not a constructor that calls itself until the stack overflows
    d = [1.0 2.0; 3.0 4.0]
    r = Base.ReshapedArray([1.0, 2.0, 3.0, 4.0], (2, 2), ())
    for x in (d, r)
        @test_throws MethodError MP.HMatrix(x, split("a b"), nothing)
        @test_throws MethodError MP.HMatrix(x, nothing, Any["a", "b"])
        @test_throws MethodError MP.HMatrix(x; rownames=split("a b"))
    end
end

@testset "jl110: run_all.jl reports the counts of a passing suite" begin
    root = normpath(joinpath(@__DIR__, "..", ".."))
    out = tempname() * ".md"
    cmd = `$(Base.julia_cmd()) --project=$root --startup-file=no $(joinpath(@__DIR__, "run_all.jl")) --out $out mv_rorder`
    env = copy(ENV); env["OPENBLAS_NUM_THREADS"] = "1"; env["JULIA_NUM_THREADS"] = "1"
    p = run(pipeline(ignorestatus(setenv(cmd, env)); stdout=devnull, stderr=devnull))
    row = filter(l -> startswith(l, "| mv_rorder |"), readlines(out))
    @test length(row) == 1
    cells = strip.(split(row[1], "|"))[2:end-1]           # suite, passed, failed, skipped, seconds, note
    @test parse(Int, cells[2]) > 0
    @test parse(Int, cells[3]) == 0
    @test cells[6] == ""                                   # not "did not finish, see log"
    @test p.exitcode == 0
    rm(out; force=true)
end
