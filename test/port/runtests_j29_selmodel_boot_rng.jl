# SPDX-License-Identifier: GPL-2.0-only
# j29: plot_selmodel(ci="boot") draws its simulated deltas with R's RNG, as metafor's plot.rma.uni.selmodel does:
#   set.seed(seed) [if given]; dsim <- .mvrnorm(reps, mu = delta, Sigma = vd) = matrix(rnorm(p*reps), reps, byrow=TRUE) %*% ...
# Before: a Julia MersenneTwister, so ys_lb / ys_ub of the bands differed from R (argsweep case reps=20: ~1e-6 relative).
# Oracle: oracle_j29/oracle-j29-selmodel-boot.json (metafor 5.3-4; made by oracle_j29/make_j29_selmodel_boot.R).
# Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j29_selmodel_boot_rng.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
oracle = JSON.parsefile(joinpath(@__DIR__, "oracle_j29", "oracle-j29-selmodel-boot.json"))
f64(v) = Float64[Float64(x) for x in v]
ml = MP.rma_uni(f64(oracle["yi"]), f64(oracle["vi"]); method="ML")
selH = with_logger(() -> MP.selmodel(ml; type="halfnorm"), NullLogger())
selB = with_logger(() -> MP.selmodel(ml; type="beta"), NullLogger())

isnumvec(v) = v isa AbstractVector && !isempty(v) && all(x -> x isa Real, v)
# compare the port's graphics trace with R's: same calls in the same order, every numeric argument within 1e-8 + 1e-7 |R|.
# (The port's numerical Hessian vd differs from R's at ~1e-8 relative; a wrong random stream moves the bands by ~1e-6 and fails.)
function trace_gap(tr, rtr)
    length(tr) == length(rtr) || return Inf
    gap = 0.0
    for (t, r) in zip(tr, rtr)
        String(t.fn) == r["fn"] || return Inf
        for (k, rv) in r["args"]
            isnumvec(rv) || continue
            haskey(t.args, k) || return Inf
            pv = Float64.(collect(t.args[k])); rf = f64(rv)
            length(pv) == length(rf) || return Inf
            gap = max(gap, maximum(abs.(pv .- rf) ./ (1e-8 .+ 1e-7 .* abs.(rf))))
        end
    end
    gap
end
bands(r) = (r.ys_lb, r.ys_ub)

@testset "j29 plot_selmodel(ci=\"boot\") uses R's RNG" begin
    # the failing argsweep case: set.seed(1234); plot(selH, ci = "boot", reps = 20)
    MP.set_seed(1234)
    r = MP.plot_selmodel(selH; draw=false, ci="boot", reps=20)
    @test trace_gap(r.trace, oracle["halfnorm_reps20"]) <= 1.0
    # seed argument: set.seed(42) inside the plot call
    r = MP.plot_selmodel(selH; draw=false, ci="boot", reps=50, seed=42)
    @test trace_gap(r.trace, oracle["halfnorm_seedarg"]) <= 1.0
    # two free deltas (beta): the p x reps normals are filled by row, as matrix(rnorm(p*n), n, byrow=TRUE)
    MP.set_seed(99)
    r = MP.plot_selmodel(selB; draw=false, ci="boot", reps=30)
    @test trace_gap(r.trace, oracle["beta_reps30"]) <= 1.0
    # the global stream continues across calls (R: no re-seeding when seed is NULL)
    MP.set_seed(7)
    ra = MP.plot_selmodel(selH; draw=false, ci="boot", reps=10)
    rb = MP.plot_selmodel(selH; draw=false, ci="boot", reps=10)
    @test trace_gap(ra.trace, oracle["halfnorm_seq"][1]) <= 1.0
    @test trace_gap(rb.trace, oracle["halfnorm_seq"][2]) <= 1.0
    @test bands(ra) != bands(rb)
end
