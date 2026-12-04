# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(measure="OR", model="CM.EL", control=(dnchgcalc="dnoncenhypergeom",)) against R metafor 5.3-4 run with the
# same control setting. With it R evaluates the noncentral hypergeometric density with its own routine (no BiasedUrn),
# and the Julia fit follows R step for step (nlminb on R's objective from R's starting values, numDeriv's Hessian).
# Oracle: oracle_glmm_cmel_dnch/oracle-glmm-cmel-dnch.json (make_glmm_cmel_dnch.R; dat.bcg, dat.nielweise2007).
# Estimates and log-likelihoods: rtol 1e-6 (measured: 3e-8 or better).
# Standard errors, tests and intervals come from numDeriv's Hessian (16 Richardson steps), which differences rounding noise
# of the objective. R does not reproduce these itself: the same script in the same R with the reference BLAS instead of
# Apple's Accelerate (oracle-glmm-cmel-dnch-refblas.json) moves standard errors by up to 1.2 percent, the p-value of the
# Wald heterogeneity test by 12 percent, and one fit (two studies) converges in one run and stops in the other. So a
# Hessian-derived field of a model without a random effect is asserted (rtol 2e-3, the class of runtests_rma_glmm.jl)
# only where the two R runs agree within 5e-4. With a random effect the objective also carries the error of
# integrate(), and R's se.tau2 moves by about 1 percent when the point of the Hessian moves by a relative 1e-10
# (oracle_glmm_cmel_dnch/sensitivity_se_tau2.R), so these fields are asserted at rtol 2e-2 where the two R runs agree
# within 2e-2. Elsewhere the Julia gap and R's own gap are printed. The Hessian-derived fields are asserted on the
# platform of the oracle only (arm64 macOS); on other platforms they are printed. GAPS=1 prints the largest measured gap
# of every field.
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_glmm_cmel_dnch.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const ORACLE_PLATFORM = Sys.isapple() && Sys.ARCH === :aarch64     # the R runs of the oracle
const OR = JSON.parsefile(joinpath(@__DIR__, "oracle_glmm_cmel_dnch", "oracle-glmm-cmel-dnch.json"))["cases"]
const OR2 = JSON.parsefile(joinpath(@__DIR__, "oracle_glmm_cmel_dnch", "oracle-glmm-cmel-dnch-refblas.json"))["cases"]   # R, reference BLAS
quiet(f) = with_logger(f, NullLogger())
fl(v) = v === nothing ? Float64[] : v isa AbstractVector ? Float64[x isa Number ? x : NaN for x in v] : Float64[v isa Number ? v : NaN]

bcg = load_dataset("dat.bcg")
nw = load_dataset("dat.nielweise2007")
bcgd = (tpos=Float64.(bcg.tpos), tneg=Float64.(bcg.tneg), cpos=Float64.(bcg.cpos), cneg=Float64.(bcg.cneg),
        ablat=Float64.(bcg.ablat), year=Float64.(bcg.year), alloc=String.(bcg.alloc))
nwd = (ai=Float64.(nw.ai), bi=Float64.(nw.n1i .- nw.ai), ci=Float64.(nw.ci), di=Float64.(nw.n2i .- nw.ci), year=Float64.(nw.year))
const CTL = (dnchgcalc="dnoncenhypergeom",)
bc(; kw...) = rma_glmm(; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcgd, measure="OR", model="CM.EL", control=CTL, kw...)
nwf(; kw...) = rma_glmm(; ai=:ai, bi=:bi, ci=:ci, di=:di, data=nwd, measure="OR", model="CM.EL", control=CTL, kw...)
const CASES = Pair{String,Function}[
    "bcg.ML" => () -> bc(method="ML"), "bcg.FE" => () -> bc(method="FE"),
    "nw07.ML" => () -> nwf(method="ML"), "nw07.FE" => () -> nwf(method="FE"),
    "bcg.mods-ablat.ML" => () -> bc(method="ML", mods="~ ablat"), "bcg.mods-ablat.FE" => () -> bc(method="FE", mods="~ ablat"),
    "bcg.mods-alloc.ML" => () -> bc(method="ML", mods="~ factor(alloc)"), "bcg.mods-noint.ML" => () -> bc(method="ML", mods="~ ablat - 1"),
    "bcg.btt-2.ML" => () -> bc(method="ML", mods="~ ablat + year", btt=2),
    "bcg.k2.ML" => () -> bc(method="ML", subset=1:2),
    "nw07.mods-year.ML" => () -> nwf(method="ML", mods="~ year"),
]
const EST = ("beta", "tau2", "fit.stats", "QE.LRT")                       # estimates and log-likelihoods
const HES = ("se", "zval", "pval", "ci.lb", "ci.ub", "vb", "se.tau2", "ci.lb.tau2", "ci.ub.tau2", "QE.Wld", "QEp.Wld", "QEp.LRT", "QM", "QMp", "I2", "H2")
getf(r, f) = f == "fit.stats" ? fl(collect(r.fit_stats.ML)) : f == "vb" ? fl(vec(r.vb)) :
             fl((v = getproperty(r, Symbol(replace(f, "." => "_"))); v === missing ? nothing : v))
gap(a, b) = (length(a) == length(b) || return Inf; isempty(a) && return 0.0;
             maximum(((x, y),) -> (isnan(x) && isnan(y)) ? 0.0 : abs(x - y) / max(abs(y), 1e-8), zip(a, b)))

@testset "CM.EL with R's own density routine vs R 5.3-4" begin
    @test sort(first.(CASES)) == sort(collect(keys(OR)))
    worst = Dict{String,Tuple{Float64,String}}()
    for (name, f) in CASES
        @testset "$name" begin
            rc = OR[name]; rc2 = OR2[name]
            res = try quiet(f) catch e; e end
            if haskey(rc, "error") != haskey(rc2, "error")
                # R itself converges with one BLAS and stops with the other: either outcome is R's
                println("  $name: R (Accelerate) ", haskey(rc, "error") ? "stops" : "fits", ", R (reference BLAS) ", haskey(rc2, "error") ? "stops" : "fits",
                        "; Julia ", res isa Exception ? "stops" : "fits")
                if res isa Exception
                    @test occursin("did not achieve convergence", sprint(showerror, res))
                    continue
                end
                haskey(rc, "error") && (rc = rc2)
                rc2 = rc
            end
            if haskey(rc, "error")
                ok = res isa Exception && occursin(replace(rc["error"], r"\s+" => " "), replace(sprint(showerror, res), r"\s+" => " "))
                ok || println("  $name: R error ", repr(rc["error"]), "; Julia ", res isa Exception ? first(sprint(showerror, res), 150) : "no error")
                @test ok
                continue
            end
            if res isa Exception
                println("  $name: Julia error ", first(sprint(showerror, res), 200)); @test false; continue
            end
            ml = endswith(name, ".ML")
            for (fields, tol) in ((EST, 1e-6), (HES, ml ? 2e-2 : 2e-3)), fd in fields
                want = fl(rc[fd]); got = getf(res, fd)
                all(isnan, want) && (isempty(got) || all(isnan, got)) && continue       # NA in R, missing here
                g = gap(got, want)
                g > get(worst, fd, (0.0, ""))[1] && (worst[fd] = (g, name))
                rr = fields === HES ? gap(fl(rc2[fd]), want) : 0.0                       # R against itself (other BLAS)
                if rr > (ml ? 2e-2 : 5e-4) || (fields === HES && !ORACLE_PLATFORM)
                    g > tol && println("  $name $fd: not asserted; Julia differs from R by ", round(g; sigdigits=3), ", R from itself by ", round(rr; sigdigits=3))
                    @test all(isfinite, got)
                else
                    g <= tol || println("  $name $fd: gap ", round(g; sigdigits=3), " got ", got[1:min(end, 3)], " want ", want[1:min(end, 3)])
                    @test g <= tol
                end
            end
        end
    end
    get(ENV, "GAPS", "") == "1" && foreach(fd -> println("  largest gap ", rpad(fd, 12), round(worst[fd][1]; sigdigits=3), "  (", worst[fd][2], ")"), sort(collect(keys(worst))))
end
