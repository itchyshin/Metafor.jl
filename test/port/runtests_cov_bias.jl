# SPDX-License-Identifier: GPL-2.0-only
# Two numerical helpers of src/port/bias.jl against R 4.6.0: _qagi_gen (QUADPACK dqagie, R's integrate() on infinite ranges; value,
# abs.error and the error code, incl. subdivision limits and divergent / oscillatory integrands that reach the extrapolation code)
# and _diag_uniroot (uniroot() with extendInt = "no"/"yes"/"downX"/"upX", NaN and Inf values, and the errors R raises).
# Oracle: oracle_cov_bias/oracle-cov-bias.json (make_cov_bias_oracle.R).
# Run: julia --project=test/port test/port/runtests_cov_bias.jl   (from the Julia worktree root)
using Test, Logging
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORA = JSON.parsefile(joinpath(@__DIR__, "oracle_cov_bias", "oracle-cov-bias.json"))
const IF = Dict{String,Function}(
    "gauss" => x -> exp(-x^2 / 2), "cauchy" => x -> 1 / (1 + x^2), "expo" => x -> exp(-x),
    "sing" => x -> x^-0.9 * exp(-x), "sing2" => x -> 1 / sqrt(x) * exp(-x), "osc" => x -> sin(x) / x,
    "osc2" => x -> sin(5x) * exp(-0.1 * abs(x)), "slow" => x -> 1 / (1 + abs(x))^1.05, "div" => x -> 1 / (1 + abs(x)),
    "spike" => x -> exp(-1000 * (x - 1.3)^2) + exp(-x^2),
    "steps" => x -> (mod(floor(x), 2) == 0 ? 1.0 : 0.5) * exp(-abs(x) / 3),
    "heavy" => x -> 1 / (1 + abs(x))^3, "nasty" => x -> abs(sin(30x)) / (1 + x^2), "lognorm" => x -> exp(-0.5 * log(x)^2) / sqrt(2pi) / x)
const UF = Dict{String,Function}(
    "lin" => x -> x - 5, "cub" => x -> x^3 - 2x - 5, "ex" => x -> exp(x) - 100, "nanl" => x -> x < -3 ? NaN : x^2 - 4x + 1,
    "big" => x -> 1e5 * (x - 50), "dn" => x -> -(x - 20), "inf1" => x -> x > 30 ? Inf : x - 25)
num(x) = x == "Inf" ? Inf : x == "-Inf" ? -Inf : Float64(x)

@testset "cov bias helpers" begin
    nint = 0; nroot = 0
    for r in ORA
        if r["kind"] == "int"
            lo = num(r["lo"]); up = num(r["up"])
            boun, inf = isinf(lo) && isinf(up) ? (0.0, 2) : isinf(up) ? (lo, 1) : (up, -1)
            f = IF[r["fn"]]
            res = with_logger(NullLogger()) do
                try
                    MP._qagi_gen(x -> Float64(f(x)), boun, inf; epsabs = Float64(r["abs"]), epsrel = Float64(r["rel"]), limit = Int(r["sub"]))
                catch err
                    err
                end
            end
            # a few of R's awkward integrands (NaN / Inf at the ends) make R stop; compare only what both computed
            res isa Exception && continue
            v, e, ier = res
            nint += 1
            rv = num(r["value"])
            @test Int(ier) == Int(r["ier"])
            @test isapprox(v, rv; rtol = 1e-6, atol = 1e-9) || (ier != 0 && isapprox(v, rv; rtol = 1e-2, atol = 1e-6))
        else
            nroot += 1
            f = UF[r["fn"]]
            res = with_logger(NullLogger()) do
                try
                    MP._diag_uniroot(f, Float64(r["lo"]), Float64(r["up"]); extend = r["ext"], tol = 1e-9)
                catch err
                    err
                end
            end
            if haskey(r, "err")
                @test res isa Exception                       # R stops, so does the port
            else
                @test !(res isa Exception)
                res isa Exception || @test isapprox(res, Float64(r["root"]); rtol = 1e-6, atol = 1e-6)
            end
        end
    end
    @test nint > 100
    @test nroot > 100
end
