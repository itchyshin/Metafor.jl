# SPDX-License-Identifier: GPL-2.0-only
# Three points of a code review, each against fresh R 5.3-4 output:
#   1. a logical `subset` whose element type is Union{Missing,Bool} or Any (R: NA counts as FALSE), in rma(),
#      rma_mv() and rma_glmm()
#   2. the checks R's .chksubset() makes on a numeric `subset`: values above k, zeros, non-integers, NAs, mixed signs,
#      repeated and unordered values, length 0, k = 0 after subsetting (same error messages, same rows)
#   3. yi = Inf / -Inf with each estimator of rma(): R's error (from qr.default() in .invcalc(), or from an `if` / `while`
#      on NA) or R's fit
# Oracle: oracle_jlfix5/oracle-jlfix5.json (make_jlfix5.R; the data are stored in it).
# Tolerance: rtol 1e-8 for the estimates of the fits (1e-5 for rma_mv / rma_glmm, which stop an optimizer); k, the
# rows used and the error messages exact.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_jlfix5.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlfix5", "oracle-jlfix5.json"))
quiet(f) = with_logger(f, NullLogger())
rnum(u) = u === nothing ? NaN : u == "Inf" ? Inf : u == "-Inf" ? -Inf : Float64(u)
fl(v) = Float64[rnum(z) for z in (v isa AbstractVector ? v : [v])]
errmsg(f) = try quiet(f); "NO ERROR" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end

const D = O["data"]
const DAT = (yi=fl(D["yi"]), vi=fl(D["vi"]), trial=Int.(D["trial"]), tpos=Int.(D["tpos"]), tneg=Int.(D["tneg"]),
             cpos=Int.(D["cpos"]), cneg=Int.(D["cneg"]),
             lna=Union{Missing,Bool}[true, false, missing, true, true, missing, true, true, true, false, true, true, true])
@test O["version"] == "5.3.4"

# the same subsets as in make_jlfix5.R
const SUB = Dict{String,Any}(
    "log_na"       => DAT.lna,
    "log_alltrue"  => Union{Missing,Bool}[true for _ in 1:13],
    "log_allna"    => fill(missing, 13),
    "log_allfalse" => falses(13),
    "log_short"    => [true, false, true],
    "log_len0"     => Bool[],
    "num_above_k"  => 1:100,
    "num_zero"     => [1, 0, 3, 5, 7],
    "num_allzero"  => [0, 0],
    "num_frac"     => [1.5, 2, 6.4, 9],
    "num_half"     => [2.5, 4, 0.4, 11.5],
    "num_mixed"    => [1, -2],
    "num_dup"      => [7, 3, 1, 1, 12, 3],
    "num_na"       => [missing, 2, 5, 9],
    "num_neg"      => [-1, -13],
    "num_negzero"  => [-1, 0, -3],
    "num_neg_big"  => [-1, -20],
    "num_negfrac"  => [-1.6, -4],
    "num_len0"     => Int[],
    "chr"          => ["a", "b"])
# other Julia spellings of the same subset
const ALT = Dict{String,Any}(
    "log_na"      => Any[true, false, missing, true, true, missing, true, true, true, false, true, true, true],
    "log_alltrue" => Any[i < 100 for i in 1:13],
    "num_na"      => [NaN, 2.0, 5.0, 9.0],
    "num_zero"    => Any[1, 0, 3.0, 5, 7])

function check(name, o, fit; rtol)
    @testset "$name" begin
        if o["ok"]
            r = try quiet(fit) catch e; e end
            @test !(r isa Exception)
            r isa Exception && (@info "unexpected error" name sprint(showerror, r); return)
            @test r.k == o["k"]
            haskey(o, "rows") && o["rows"] !== nothing && @test r.ids[r.not_na] == Int.(o["rows"])
            @test isapprox(vec(r.beta), fl(o["beta"]); rtol=rtol, atol=1e-10)
            @test isapprox(vec(r.se), fl(o["se"]); rtol=rtol, atol=1e-10)
            vc = r isa MP.RmaMv ? r.sigma2 : [r.tau2]
            @test isapprox(Float64.(vc), fl(o["vc"]); rtol=rtol, atol=1e-8)
        else
            @test errmsg(fit) == o["msg"]
        end
    end
end

@testset "subset in rma() with yi / vi" begin
    for (n, o) in O["uni"]
        n == "col_log_na" && continue
        check(n, o, () -> rma(:yi, :vi; data=DAT, subset=SUB[n], method="REML"); rtol=1e-8)
        haskey(ALT, n) && check(n * " (alt)", o, () -> rma(DAT.yi, DAT.vi; subset=ALT[n], method="REML"); rtol=1e-8)
    end
    check("col_log_na", O["uni"]["col_log_na"], () -> rma(:yi, :vi; data=DAT, subset=:lna, method="REML"); rtol=1e-8)
end

@testset "subset in rma() with measure and counts" begin
    for (n, o) in O["esc"]
        check(n, o, () -> rma(; measure="RR", ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=DAT, subset=SUB[n], method="DL"); rtol=1e-8)
    end
end

@testset "subset in rma_mv()" begin
    for (n, o) in O["mv"]
        check(n, o, () -> rma_mv(:yi, :vi; random="~ 1 | trial", data=DAT, subset=SUB[n]); rtol=1e-5)
    end
end

@testset "subset in rma_glmm()" begin
    for (n, o) in O["glmm"]
        check(n, o, () -> rma_glmm(; measure="OR", ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=DAT, subset=SUB[n],
                                   model="UM.FS", method="EE"); rtol=1e-5)
    end
end

@testset "non-finite yi" begin
    YS = Dict("pinf" => [1.0, Inf, 2.0], "ninf" => [1.0, -Inf, 2.0], "nan" => [1.0, NaN, 2.0], "fin" => [1.0, 3.0, 2.0])
    for (n, o) in O["inf"]
        m, yn = split(n, "_")
        # EE / FE with an infinite outcome: R returns a fit with beta = +-Inf, and so does the Julia fit
        if m in ("EE", "FE") && yn in ("pinf", "ninf")
            g = quiet(() -> rma(YS[yn], [0.1, 0.1, 0.1]; method=String(m)))
            @test isequal(g.beta[1], rnum(o["beta"][1])) && isinf(g.beta[1])
            @test g.se[1] ≈ rnum(o["se"][1]) rtol=1e-12
            # R 5.3-4, same call: zval = beta, pval = 0, both confidence limits = beta
            @test g.zval[1] == g.beta[1] && g.pval[1] == 0 && g.ci_lb[1] == g.beta[1] && g.ci_ub[1] == g.beta[1]
            continue
        end
        check(n, o, () -> rma(YS[yn], [0.1, 0.1, 0.1]; method=String(m)); rtol=1e-6)
    end
end
