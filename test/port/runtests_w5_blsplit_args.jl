# SPDX-License-Identifier: GPL-2.0-only
# PARITY-PLAN.md follow-up (4 Dec 2026): blsplit(x, cluster, fun = "mean", args = c(na.rm = TRUE)) stopped in the port with a MethodError
# (case bs-954 of the helpers-reshape record). R hands `args` to the function through do.call(), so the R functions the port finds by
# name must take R's own arguments: mean(x, trim = 0, na.rm = FALSE, ...) and sum / max / min(..., na.rm = FALSE).
# Every expected value below was produced by R 4.6.0 with metafor 5.3-4 (arm64 macOS) with the call given in the comment, where
#   S  <- matrix(c(4, 1, 0.5, 0, 1, 3, 0, 0.2, 0.5, 0, 5, 1, 0, 0.2, 1, 2), 4, 4);  Sn <- S; Sn[1,2] <- Sn[2,1] <- NA;  cl <- c(1, 1, 2, 2)
# Run: julia --project=<environment with DataFrames, Distributions, JSON> test/port/runtests_w5_blsplit_args.jl   (from the worktree root)

using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

S = [4 1 0.5 0; 1 3 0 0.2; 0.5 0 5 1; 0 0.2 1 2]
Sn = Matrix{Union{Missing,Float64}}(S); Sn[1, 2] = Sn[2, 1] = missing
cl = [1, 1, 2, 2]
narm = Symbol("na.rm")
items(r) = r.items

@testset "w5 blsplit: args reach the R function found by name" begin

@testset "mean with na.rm" begin
    # R: blsplit(S, cl, fun = "mean", args = c(na.rm = TRUE))      list(`1` = 2.25, `2` = 2.25)      (the recorded case bs-954)
    @test items(MP.blsplit(S; cluster=cl, fun="mean", args=Dict("na.rm" => true))) == [2.25, 2.25]
    @test MP.blsplit(S; cluster=cl, fun="mean", args=Dict("na.rm" => true)).names == ["1", "2"]
    # R: blsplit(Sn, cl, fun = "mean", args = c(na.rm = TRUE))     list(`1` = 3.5, `2` = 2.25)
    @test items(MP.blsplit(Sn; cluster=cl, fun="mean", args=Dict("na.rm" => true))) == [3.5, 2.25]
    @test items(MP.blsplit(Sn; cluster=cl, fun="mean", args=[narm => true])) == [3.5, 2.25]
    # the Julia spelling of the same argument
    @test items(MP.blsplit(Sn; cluster=cl, fun="mean", args=(na_rm=true,))) == [3.5, 2.25]
    # R: blsplit(Sn, cl, fun = "mean", args = c(na.rm = FALSE))    list(`1` = NA_real_, `2` = 2.25);  the same without args
    r = items(MP.blsplit(Sn; cluster=cl, fun="mean", args=Dict("na.rm" => false)))
    @test ismissing(r[1]) && r[2] == 2.25
    r = items(MP.blsplit(Sn; cluster=cl, fun="mean"))
    @test ismissing(r[1]) && r[2] == 2.25
    # R: Sa <- S; Sa[,] <- NA; blsplit(Sa, cl, fun = "mean", args = c(na.rm = TRUE))    list(`1` = NaN, `2` = NaN)
    Sa = Matrix{Union{Missing,Float64}}(fill(missing, 4, 4))
    @test all(isnan, items(MP.blsplit(Sa; cluster=cl, fun="mean", args=Dict("na.rm" => true))))
end

@testset "mean with trim" begin
    # R: blsplit(S, cl, fun = "mean", args = list(trim = 0.25))    list(`1` = 2, `2` = 1.5);  the same for list(0.25) and list(0.25, TRUE)
    @test items(MP.blsplit(S; cluster=cl, fun="mean", args=(trim=0.25,))) == [2.0, 1.5]
    @test items(MP.blsplit(S; cluster=cl, fun="mean", args=Any[0.25])) == [2.0, 1.5]
    @test items(MP.blsplit(S; cluster=cl, fun="mean", args=Any[0.25, true])) == [2.0, 1.5]
    # R: blsplit(S, cl, fun = "mean", args = list(bogus = 1))      list(`1` = 2.25, `2` = 2.25)   (mean() ignores it)
    @test items(MP.blsplit(S; cluster=cl, fun="mean", args=(bogus=1,))) == [2.25, 2.25]
end

@testset "sum, max, min with na.rm and further values" begin
    # R: blsplit(Sn, cl, fun = "sum", args = c(na.rm = TRUE))      list(`1` = 7, `2` = 9)
    @test items(MP.blsplit(Sn; cluster=cl, fun="sum", args=Dict("na.rm" => true))) == [7.0, 9.0]
    # R: blsplit(Sn, cl, fun = "max", args = c(na.rm = TRUE))      list(`1` = 4, `2` = 5)
    @test items(MP.blsplit(Sn; cluster=cl, fun="max", args=Dict("na.rm" => true))) == [4.0, 5.0]
    # R: blsplit(Sn, cl, fun = "min", args = c(na.rm = TRUE))      list(`1` = 3, `2` = 1)
    @test items(MP.blsplit(Sn; cluster=cl, fun="min", args=Dict("na.rm" => true))) == [3.0, 1.0]
    # R: blsplit(Sn, cl, fun = "sum") and fun = "max"              list(`1` = NA_real_, `2` = 9) and list(`1` = NA_real_, `2` = 5)
    r = items(MP.blsplit(Sn; cluster=cl, fun="sum")); @test ismissing(r[1]) && r[2] == 9
    r = items(MP.blsplit(Sn; cluster=cl, fun="max")); @test ismissing(r[1]) && r[2] == 5
    # R: blsplit(S, cl, fun = "sum", args = list(10))              list(`1` = 19, `2` = 19)     (further values are summed)
    @test items(MP.blsplit(S; cluster=cl, fun="sum", args=Any[10])) == [19.0, 19.0]
    # R: blsplit(S, cl, fun = "sum", args = list(bogus = 1))       list(`1` = 10, `2` = 10)     (a named value is a value too)
    @test items(MP.blsplit(S; cluster=cl, fun="sum", args=(bogus=1,))) == [10.0, 10.0]
    # R: blsplit(S, cl, fun = "max", args = list(10))              list(`1` = 10, `2` = 10)
    @test items(MP.blsplit(S; cluster=cl, fun="max", args=Any[10])) == [10.0, 10.0]
    # R: blsplit(Sa, cl, fun = "sum", args = c(na.rm = TRUE))      list(`1` = 0, `2` = 0)
    Sa = Matrix{Union{Missing,Float64}}(fill(missing, 4, 4))
    @test items(MP.blsplit(Sa; cluster=cl, fun="sum", args=Dict("na.rm" => true))) == [0.0, 0.0]
end

@testset "unchanged: no args" begin
    # R: blsplit(S, cl, fun = "sum")   list(`1` = 9, `2` = 9);   fun = "mean"   list(`1` = 2.25, `2` = 2.25)
    @test items(MP.blsplit(S; cluster=cl, fun="sum")) == [9.0, 9.0]
    @test items(MP.blsplit(S; cluster=cl, fun="mean")) == [2.25, 2.25]
    @test items(MP.blsplit(S; cluster=cl, fun="min")) == [1.0, 1.0]
end

end
