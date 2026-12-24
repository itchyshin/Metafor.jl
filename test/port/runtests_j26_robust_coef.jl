# SPDX-License-Identifier: GPL-2.0-only
# J26 (11 December 2026): coef(summary(robust(<fit>))). R returns the coefficient data frame (estimate, se, tval, df, pval,
# ci.lb, ci.ub; df has one value per coefficient). rma.uni: no method in the port (MethodError on SummaryRobust);
# rma.mv: the df column had length 1.
# Oracle: oracle_j26/oracle-j26c.json (make_j26c.R, live R 4.6 / metafor 5.3-4; clubSandwich is not installed there, so not compared).
# Known R noise (owner decision, 14 Dec 2026, planning/w5/dec-robust-coef-14dec): in the mv_mods case (~ ablat + year,
# uncentred year) the columns estimate and tval differ from R by more than rtol 1e-6, and R's own value moves by at least 7.99
# times the port's gap under the agreed 1e-12 input jitter (dec-robust-coef-14dec/analysis.json, evidence.tsv). Those two checks
# are reported as broken while they differ (a pass is still counted as a pass); the tolerance is unchanged. The same model
# with year centred at its mean (oracle-j26d.json, make_j26d.R) is well conditioned and is compared in full beside it.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j26_robust_coef.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j26", "oracle-j26c.json"))
fl(v) = Float64[x === nothing ? NaN : x for x in v]
yi = fl(O["yi"]); vi = fl(O["vi"]); trial = fl(O["trial"]); ablat = fl(O["ablat"]); year = fl(O["year"])
dat = (ablat=ablat, year=year)
M2 = hcat(ablat, year)
vs(v) = v isa AbstractVector ? String.(v) : [String(v)]   # jsonlite writes a length-1 vector as a scalar
function chk(tab, o; rnoise=String[])
    @test tab isa MP.RFrame
    @test tab.names == vs(o["names"])
    @test String.(tab.rownames) == vs(o["rownames"])
    for (j, nm) in enumerate(o["names"])
        got = Float64.(tab.columns[j]); ref = fl(o["cols"][nm])
        @test length(got) == length(ref)
        ok = all(isapprox(a, b; rtol=1e-6, atol=1e-8) for (a, b) in zip(got, ref))
        if nm in rnoise && !ok
            @test_broken ok        # known R noise (see header)
        else
            @test ok
        end
    end
end
C = O["cases"]
@testset "coef(summary(robust(rma.uni)))" begin
    chk(MP.coef(MP.summary(MP.robust(quiet(() -> MP.rma_uni(yi, vi; mods="~ ablat + year", data=dat)); cluster=trial))), C["uni_mods"])
    chk(MP.coef(MP.summary(MP.robust(quiet(() -> MP.rma_uni(yi, vi)); cluster=trial))), C["uni_int"])
    chk(MP.coef(MP.summary(MP.robust(quiet(() -> MP.rma_uni(yi, vi; mods="~ ablat", data=dat)); cluster=trial, adjust=false))), C["uni_noadj"])
end
@testset "coef(summary(robust(rma.mv)))" begin
    chk(MP.coef(MP.summary(MP.robust(quiet(() -> MP.rma_mv(yi, vi; mods="~ ablat + year", random="~ 1 | trial", data=(ablat=ablat, year=year, trial=trial))); cluster=trial))), C["mv_mods"];
        # 16 Dec 2026 (owner ruling): pval and ci.ub added for this one case. R's own noise (uncentred year), plus the sandwich step of robust() is not in R's order
        # when the Mac default (R-order rma_mv) is on: max relative gap to R, path off -> on: pval 1.4e-6 -> 3.2e-6, ci.ub 4.6e-7 -> 1.03e-6. Tolerance unchanged.
        rnoise=["estimate", "tval", "pval", "ci.ub"])
    chk(MP.coef(MP.summary(MP.robust(quiet(() -> MP.rma_mv(yi, vi; random="~ 1 | trial", data=(trial=trial,))); cluster=trial))), C["mv_int"])
    # added after the first run: a well-conditioned moderator (the mv_mods case above, with the uncentred year, is R-noise limited, see REPORT)
    chk(MP.coef(MP.summary(MP.robust(quiet(() -> MP.rma_mv(yi, vi; mods="~ ablat", random="~ 1 | trial", data=(ablat=ablat, trial=trial))); cluster=trial))), C["mv_ablat"])
end
# centred year (owner decision, 14 Dec 2026): the mv_mods model with yearc = year - mean(year), from R (oracle-j26d.json)
OD = JSON.parsefile(joinpath(@__DIR__, "oracle_j26", "oracle-j26d.json"))
yearc = fl(OD["yearc"])
@testset "coef(summary(robust(rma.mv))), centred year" begin
    chk(MP.coef(MP.summary(MP.robust(quiet(() -> MP.rma_mv(yi, vi; mods="~ ablat + yearc", random="~ 1 | trial", data=(ablat=ablat, yearc=yearc, trial=trial))); cluster=trial))), OD["cases"]["mv_mods_centred"])
end
