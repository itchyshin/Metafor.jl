# SPDX-License-Identifier: GPL-2.0-only
# Base-R helpers against R 4.6.0 (metafor 5.3-4 library) on 120 simulated vectors
# (oracle: test/port/oracle_basefn/quantile_cor.txt, made by oracle_basefn/make_oracle.R).
# Run:  julia --project=. test/port/runtests_basefn_r.jl   (from the repository root)
#
# - _plot_quantile7 / _tr_quantile7 must equal R's quantile(type = 7) exactly (== ; only the sign of a zero may differ).
#   Statistics.quantile is reported, not used: it interpolates as a + h*(b - a), R as (1 - h)*a + h*b.
# - cor(): R's C code and Statistics.cor agree to rounding only; checked at rtol 1e-12.

using Test, Statistics
using Metafor
const MF = Metafor

const PROBS = [0, 0.025, 0.1, 0.25, 0.333, 0.5, 0.7, 0.75, 0.9, 0.975, 1]

function read_oracle()
    cases = NamedTuple[]
    for line in eachline(joinpath(@__DIR__, "oracle_basefn", "quantile_cor.txt"))
        startswith(line, "#") && continue
        v = parse.(Float64, split(line))
        n = Int(v[1]); x = v[2:1+n]; y = v[2+n:1+2n]
        q = v[2+2n:1+2n+length(PROBS)]; rc = v[end]
        push!(cases, (; x, y, q, rc))
    end
    cases
end

@testset "base-R helpers vs R 4.6.0" begin
    cases = read_oracle()
    @test length(cases) == 120
    stat_diff = 0
    @testset "quantile type 7 (exact)" begin
        for c in cases
            for (j, p) in enumerate(PROBS)
                @test MF._plot_quantile7(c.x, p) == c.q[j]   # == : R and Julia sort -0.0 and 0.0 differently
                stat_diff += quantile(c.x, p) != c.q[j]
            end
            # na.rm = TRUE copy: NaNs are dropped first
            xn = vcat(NaN, c.x, NaN)
            @test MF._tr_quantile7(xn, PROBS) == c.q
        end
    end
    println("Statistics.quantile differs from R in $stat_diff of $(length(cases) * length(PROBS)) cases (not used)")
    @testset "cor (rounding level)" begin
        for c in cases
            isnan(c.rc) && continue
            @test isapprox(cor(c.x, c.y), c.rc; rtol=1e-12)
        end
    end
end
