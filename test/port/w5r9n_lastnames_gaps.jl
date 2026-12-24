# SPDX-License-Identifier: GPL-2.0-only
# W5 round 9 night, package 6 (Julia last-names gaps). No source file was changed by this package: the cases that lanes
# jl-lastnames-r2, jl-matrix-helpers-r2-r2 and jl-fit-prints-sel-r2-r2 still fail were traced to causes outside the port
# code (planning/w5/jl-lastnames-r3/REPORT.md). This file pins the behaviour those reports describe, so that a later
# change is noticed. R values: R 4.6.0 arm64, metafor 5.3-4, metadat 1.6.0, calculus 1.1.0, run on 6 December 2026.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/w5r9n_lastnames_gaps.jl

using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
emsg(f) = try f(); "no error" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end

@testset "w5r9n list_datasets: R's 114 names less the 4 that are not bundled" begin
    nm = MP.list_datasets()
    excl = ["dat.crede2010", "dat.hannum2020", "dat.landenberger2005", "dat.lopez2019"]   # in R: data(package = "metadat")
    @test length(nm) == 110                       # R: 114
    @test issorted(nm) && allunique(nm)
    @test isempty(intersect(nm, excl))
    @test sort(collect(keys(MP._DATA_EXCLUDED))) == excl
    for e in excl                                 # a name of the list always loads; an excluded name says why it does not
        @test occursin("is not bundled", emsg(() -> MP.load_dataset(e)))
        @test occursin("is not bundled", emsg(() -> MP.dataset_info(e)))
    end
    @test all(n -> isfile(joinpath(MP._data_data_dir(), n * ".json")), nm)
end

@testset "w5r9n deltamethod with a zero variance: est exact, se a rounding residue" begin
    # R: deltamethod(c(0.42, -0.17), diag(c(0.031, 0)), fun = function(a, b) b) gives est -0.17 and se 6.549032e-13
    # (exact value 0). The residue is the sum of R's five-point weights, which R's solve() (Accelerate BLAS on this
    # machine) returns as 0x1.8p-55 instead of 0; the port's weights sum to another residue. Only the size is pinned.
    for o in (1, 2)
        r = MP.deltamethod([0.42, -0.17], [0.031 0.0; 0.0 0.0]; fun=(a, b) -> b, order=o)
        @test r.tab.coef[1] == -0.17
        @test 0 <= r.tab.se[1] < 1e-11
        @test isapprox(r.tab.ci_lb[1], -0.17; atol=1e-10) && isapprox(r.tab.ci_ub[1], -0.17; atol=1e-10)
    end
    # the gradient of a coefficient with a positive variance is R's to 1e-10 (R: est 0.24999999999999997, se 0.17606816861799579)
    r = MP.deltamethod([0.42, -0.17], [0.031 0.0; 0.0 0.0]; fun=(a, b) -> a + b)
    @test isapprox(r.tab.coef[1], 0.25; rtol=1e-12)
    @test isapprox(r.tab.se[1], 0.17606816861799579; rtol=1e-10)
end

@testset "w5r9n format_real: NaN stands for R's NA" begin
    # R: format(c(1.5, 22.25, NA)) is " 1.50" "22.25" "   NA"; format(c(1.5, NaN, 2)) is "1.5" "NaN" "2.0".
    # The port holds R's NA as NaN in a Float64 vector, so both inputs are the same to it and it writes "NA".
    @test MP.format_real([1.5, 22.25, NaN]) == [" 1.50", "22.25", "   NA"]
    @test MP.format_real([1.5, NaN, 2.0]) == ["1.5", " NA", "2.0"]
end
