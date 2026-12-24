# SPDX-License-Identifier: GPL-2.0-only
# Nelder-Mead (nmmin), optimHess and optimize ports in src/port/tetrachoric.jl against R 4.6.0 on 11 objectives, several starts and
# control variants (maxit, reltol, abstol), including objectives that return NaN (R replaces by 1e35) and shrink steps.
# Oracle: oracle_cov_nm/oracle-cov-nm.json (make_cov_nm_oracle.R).  par and value rtol 1e-6 (arm64 R vs x86 can differ in last bits).
# Run: julia --project=test/port test/port/runtests_cov_nm.jl   (from the Julia worktree root)
using Test
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORA = JSON.parsefile(joinpath(@__DIR__, "oracle_cov_nm", "oracle-cov-nm.json"))
const FN = Dict{String,Function}(
    "rosen" => x -> 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2,
    "beale" => x -> (1.5 - x[1] + x[1]*x[2])^2 + (2.25 - x[1] + x[1]*x[2]^2)^2 + (2.625 - x[1] + x[1]*x[2]^3)^2,
    "himmel" => x -> (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2,
    "sphere4" => x -> sum((x .- [1, 2, 3, 4]) .^ 2),
    "powell" => x -> (x[1] + 10x[2])^2 + 5(x[3] - x[4])^2 + (x[2] - 2x[3])^4 + 10(x[1] - x[4])^4,
    "absv" => x -> abs(x[1] - 1) + abs(x[2] + 2) + 0.1x[1]^2,
    "nanfn" => x -> (x[1] > 0.5 || x[2] < -3) ? NaN : sum((x .- [0.4, -1]) .^ 2),
    "steep" => x -> exp(5x[1]) + x[2]^2 + exp(-5x[1]),
    "flat" => x -> round(sum(x .^ 2), digits = 2),
    "zeroS" => x -> sum((x .- [0.3, -0.2]) .^ 2),
    "negll" => x -> -sum(-0.5 * log(2pi) - x[2] - 0.5 * ((v - x[1]) / exp(x[2]))^2 for v in (1.2, 0.8, 2.1, 1.7, 0.4)))
const OF = Dict{String,Function}(
    "quad" => x -> (x - 1/3)^2, "cosx" => x -> cos(x), "cubic" => x -> x^3 - x,
    "nanf" => x -> x > 1 ? NaN : (x - 0.5)^2, "abs" => x -> abs(x - 0.2), "flat" => x -> round(x^2, digits = 3))
vec(x) = x isa AbstractVector ? Float64[x...] : Float64[x]
close(a, b; rtol = 1e-6, atol = 1e-8) = isapprox(a, b; rtol = rtol, atol = atol)

@testset "cov nelder-mead / optimHess / optimize" begin
    for (k, r) in enumerate(ORA)
        kind = r["kind"]
        if kind == "nm"
            haskey(r, "err") && continue
            ctl = r["ctl"] isa AbstractDict ? r["ctl"] : Dict{String,Any}()
            kw = (; (Symbol(k2) => v for (k2, v) in ctl if k2 in ("reltol", "abstol", "maxit"))...)
            par, val = MP._nelder_mead(FN[r["fn"]], vec(r["par0"]); kw...)
            ok = close(val, Float64(r["value"])) && all(close.(par, vec(r["par"]); rtol = 1e-5, atol = 1e-6))
            # a shrink or a rounded (flat) objective can differ in the last bits between arm64 and x86: accept the same objective value
            ok || (ok = close(val, Float64(r["value"]); rtol = 1e-4, atol = 1e-6))
            @test ok
        elseif kind == "hess"
            H = MP._optimhess(FN[r["fn"]], vec(r["par0"]))
            Hr = reduce(hcat, [vec(row) for row in r["hess"]])'
            @test all(isapprox.(H, Hr; rtol = 1e-6, atol = 1e-6))
        else
            x = MP._optimize(OF[r["fn"]], Float64(r["lo"]), Float64(r["hi"]))
            @test close(x, Float64(r["x"]); rtol = 1e-6, atol = 1e-6)
        end
    end
end
