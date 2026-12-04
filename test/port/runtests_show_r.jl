# SPDX-License-Identifier: GPL-2.0-only
# Default display (the user path: what the REPL shows, i.e. show(io, MIME"text/plain"(), obj)) of the objects returned by
# rma_mv, rma_mh, rma_peto, rma (location-scale), selmodel, trimfill, robust, regtest, ranktest, fsn, cumul, influence,
# fitstats, blup and anova(full, reduced), compared with R's print() of the same object (metafor 5.3-4).
# Oracle: oracle_tr/show_r.json (oracle_tr/make_show_r.R; simulated data only).
# Run: julia --project=. test/port/runtests_show_r.jl

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
if get(ENV, "SHOW_R_PKG", "") == "1"
    using Metafor                     # precompiled package (faster local loop)
else
    include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
    using .Metafor
end
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "show_r.json"))
const D = O["data"]
const R = O["cases"]
fv(v) = Float64.(v)
const yi = fv(D["yi"]); const vi = fv(D["vi"]); const x1 = fv(D["x1"])
const study = Int.(D["study"]); const esid = Int.(D["esid"])
const ai = fv(D["ai"]); const bi = fv(D["bi"]); const ci = fv(D["ci"]); const di = fv(D["di"])
const dat = (yi=yi, vi=vi, x1=x1, study=study, esid=esid)
const yi2 = fv(D["yi2"]); const vi2 = fv(D["vi2"]); const cl2 = Int.(D["cl2"])   # asymmetric funnel

# the user path: the REPL display of the object
shown(x) = sprint(show, MIME"text/plain"(), x)
# R's capture.output() drops the final newline of the printed text
chomp1(s) = endswith(s, "\n") ? s[1:end-1] : s
same(x, id) = chomp1(shown(x)) == R[id]
quiet(f) = with_logger(f, NullLogger())

res = rma(yi, vi)
res_ml = rma(yi, vi; method="ML")
res_ml1 = rma(yi, vi; mods="~ x1", data=dat, method="ML")
mv = rma_mv(yi, vi; random="~ 1 | study/esid", data=dat)
mvm = rma_mv(yi, vi; mods="~ x1", random="~ 1 | study/esid", data=dat)

@testset "show_r: model objects" begin
    @test same(mv, "mv_print")
    @test same(summary(mv), "mv_summary")
    @test same(mvm, "mvm_print")
    @test same(rma_mh(; ai=ai, bi=bi, ci=ci, di=di, measure="RR"), "mh_print")
    @test same(summary(rma_mh(; ai=ai, bi=bi, ci=ci, di=di, measure="RR")), "mh_summary")
    @test same(rma_mh(; ai=ai, bi=bi, ci=ci, di=di), "mhor_print")
    @test same(rma_peto(; ai=ai, bi=bi, ci=ci, di=di), "peto_print")
    ls = rma(yi, vi; mods="~ x1", scale="~ x1", data=dat)
    @test same(ls, "ls_print")
    @test same(summary(ls), "ls_summary")
    @test same(quiet(() -> selmodel(res; type="stepfun", steps=[0.05])), "sel_print")
    @test same(quiet(() -> selmodel(res; type="beta")), "selb_print")
    @test same(anova(res_ml1, res_ml), "lrt_print")
end

@testset "show_r: result objects" begin
    tf = trimfill(res)
    @test tf isa MP.TrimfillRma
    @test same(tf, "tf_print")
    @test tf["k0"] == tf.k0                        # R names, both as keys and as properties
    res2 = rma(yi2, vi2)
    tf2 = trimfill(res2)
    @test tf2.k0 == 6 && tf2.k0 == length(findall(tf2["fill"]))
    @test tf2.beta == tf2["fit"].beta                 # the fields of the filled-in fit
    @test same(tf2, "tf2_print")
    @test same(trimfill(res2; estimator="R0"), "tf2_r0_print")
    rob = robust(res, study)
    @test rob isa MP.RobustRma
    @test same(rob, "rob_print")
    @test same(robust(res; cluster=study), "rob_print")       # R: robust(res, cluster = study)
    @test same(robust(mv; cluster=study), "robm_print")
    @test same(robust(rma(yi, vi; mods="~ x1", data=dat); cluster=study), "rob_mods_print")
    @test same(robust(res2; cluster=cl2), "rob_uneq_print")
    @test rob.tau2 == res.tau2 && rob["se"] != res.se    # fit fields and robust results side by side
    @test_throws ArgumentError robust(res, study; cluster=study)
    @test same(regtest(res), "regtest_print")
    @test same(ranktest(res), "ranktest_print")
    @test same(fsn(yi, vi), "fsn_yv_print")                     # R: fsn(yi, vi)
    @test same(ranktest(yi, vi), "ranktest_yv_print")
    @test same(regtest(yi, vi), "regtest_yv_print")
    @test same(tes(res), "tes_print")
    @test same(hc(res), "hc_print")
    @test same(hettest(res; boot=false), "hettest_print")
    @test same(fsn(res), "fsn_res_print")
    @test same(cumul(res), "cumul_print")
    @test same(influence(res), "influence_print")
    @test same(fitstats(res), "fitstats_print")
    @test same(blup(res), "blup_print")
end

@testset "show_r: digits" begin
    # R: print(res, digits = 2); Julia: an IOContext with :digits, or setmfopt(digits = 2)
    @test chomp1(sprint(show, MIME"text/plain"(), res; context=:digits => 2)) == R["res_print_digits2"]
    MP.setmfopt(digits=2)
    try
        @test same(res, "res_print_digits2")
    finally
        MP.setmfopt(digits=nothing)
    end
    @test same(res, "res_print_digits2") == false
    # R: rma(yi, vi, digits = 2) keeps the digits in the fit (rma_uni registers them with _set_fit_digits!)
    @test same(rma(yi, vi; digits=2), "res_digits2")
end

@testset "show_r: trimfill verbose" begin
    out = mktemp() do path, io
        redirect_stdout(io) do
            trimfill(res; verbose=true)
        end
        close(io); read(path, String)
    end
    @test chomp1(out) == R["tf_verbose"]
    out2 = mktemp() do path, io
        redirect_stdout(io) do
            trimfill(rma(yi2, vi2); verbose=true)
        end
        close(io); read(path, String)
    end
    @test chomp1(out2) == R["tf2_verbose"]
end

@testset "show_r: cumul order() caution" begin
    # R warns when order() is used inside 'order'; the Julia analogue is a sortperm() permutation
    @test_logs (:warn, r"sortperm\(\) in the 'order' argument") cumul(res; order=sortperm(vi))
    @test_logs cumul(res; order=vi)
end
