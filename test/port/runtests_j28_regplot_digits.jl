# SPDX-License-Identifier: GPL-2.0-only
# regplot(digits = <number>): R's explicit digits is a double, so the y-axis labels keep trailing zeros ("-1.000").
# Oracle: oracle_j28/oracle-j28-regplot.json (metafor 5.3-4; made by oracle_j28/make_j28_regplot.R).
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=test/port test/port/runtests_j28_regplot_digits.jl   (from the Julia worktree root)
using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
for f in ("plot_trace.jl", "plot_r_helpers.jl", "plot_render.jl", "radial.jl", "forest_trace.jl", "forest_default.jl", "funnel_trace.jl", "funnel_extras.jl", "plot_rma.jl", "regplot.jl")
    isfile(joinpath(@__DIR__, "..", "..", "src", "port", f)) && Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", f))
end
const OUTDIR = mktempdir()
include(joinpath(@__DIR__, "cov_trace_common.jl"))
oracle = JSON.parse(read(joinpath(@__DIR__, "oracle_j28", "oracle-j28-regplot.json"), String))
D = oracle["data"]
f64(v) = Float64[Float64(x) for x in v]
resMD = rma_uni(f64(D["yi"]), f64(D["vi"]); mods="~ablat", data=(ablat=f64(D["ablat"]),), method="DL", slab=String.(D["slab"]), measure="RR")
R(x; kw...) = MP.regplot(x; draw=false, kw...)
R10 = 1e-10
CASES = Pair{String,Tuple{Function,Float64}}[
    "j28.reg.digits3" => (() -> R(resMD; mod="ablat", digits=3), R10),
    "j28.reg.digits1.at" => (() -> R(resMD; mod="ablat", at=[-1.5, -1, -0.5, 0, 0.5], digits=1), R10),
    "j28.reg.digits3.atransf" => (() -> R(resMD; mod="ablat", digits=3, atransf=exp, at=log.([0.25, 0.5, 1, 2])), R10),
    "j28.reg.default" => (() -> R(resMD; mod="ablat"), R10),
]
run_cases("regplot digits (j28)", oracle, CASES, Set{String}())
