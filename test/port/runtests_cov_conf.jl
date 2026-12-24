# SPDX-License-Identifier: GPL-2.0-only
# confint() of rma_uni for the heterogeneity interval types "ht", "wald", "wald.log", "wald.sqrt" (src/port/uni_methods.jl) on four
# small data sets (BCG log risk ratios, k = 4 with QE near k, homogeneous, strongly heterogeneous) with REML, DL and HE, and
# p.adjust() for all methods (MP._padjust) against R.  Where R stops, the port must raise too.
# Oracle: oracle_cov_conf/oracle-cov-conf.json (make_cov_conf_oracle.R; regenerated with metafor 5.3-4; the version is stored in the file; these
# interval types and p.adjust do not depend on it).
# Run: julia --project=test/port test/port/runtests_cov_conf.jl   (from the Julia worktree root)
using Test, Logging
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORA = JSON.parsefile(joinpath(@__DIR__, "oracle_cov_conf", "oracle-cov-conf.json"))
const BCG = (tpos = [4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27], tneg = [119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886],
             cpos = [11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29], cneg = [128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825])
yb = [log((BCG.tpos[i] / (BCG.tpos[i] + BCG.tneg[i])) / (BCG.cpos[i] / (BCG.cpos[i] + BCG.cneg[i]))) for i in 1:13]
vb = [1 / BCG.tpos[i] - 1 / (BCG.tpos[i] + BCG.tneg[i]) + 1 / BCG.cpos[i] - 1 / (BCG.cpos[i] + BCG.cneg[i]) for i in 1:13]
const DATA = Dict("bcg" => (yb, vb),
                  "small" => ([0.1, 0.5, 0.9, 0.3], [0.04, 0.05, 0.03, 0.06]),
                  "homog" => ([0.30, 0.32, 0.28, 0.31, 0.29], [0.05, 0.04, 0.06, 0.05, 0.05]),
                  "het" => ([-1, 0.2, 1.5, 0.4, -0.6, 2.0], [0.05, 0.1, 0.08, 0.06, 0.07, 0.09]))
nm(x) = x == "NA" || x == "NaN" ? NaN : x == "Inf" ? Inf : x == "-Inf" ? -Inf : Float64(x)

@testset "cov confint types and p.adjust" begin
    for r in ORA["conf"]
        y, v = DATA[r["data"]]
        res = with_logger(NullLogger()) do
            try
                fit = MP.rma_uni(Float64.(y), Float64.(v); method = r["method"])
                MP.confint(fit; level = 90, type = r["type"])
            catch err
                err
            end
        end
        if haskey(r, "err")
            @test res isa Exception
        else
            @test !(res isa Exception)
            res isa Exception && continue
            want = reduce(hcat, [Float64[nm(z) for z in row] for row in r["random"]])'
            got = res.random
            @test size(got) == size(want)
            @test all(isapprox.(got, want; rtol = 1e-5, atol = 1e-6) .| (isnan.(got) .& isnan.(want)))
        end
    end
    for r in ORA["padj"]
        p = Float64[nm(z) for z in r["p"]]
        want = Float64[nm(z) for z in (r["adj"] isa AbstractVector ? r["adj"] : [r["adj"]])]
        got = MP._padjust(p, r["method"])
        @test all(isapprox.(got, want; rtol = 1e-10, atol = 1e-12))
    end
end
