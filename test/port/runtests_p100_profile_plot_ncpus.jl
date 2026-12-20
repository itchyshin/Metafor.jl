# SPDX-License-Identifier: GPL-2.0-only
# profile(): R's parallel / ncpus checks (ncpus < 1 stops with "Argument 'ncpus' must be >= 1." when parallel is snow or multicore after
# R's switches) and the drawing of profile(..., plot = TRUE), whose panels of a several-component profile are drawn from each component's
# own object (REML: "Restricted Log-Likelihood"). Oracle: oracle_p100_profile/oracle-p100-profile-plot-ncpus.json (live R metafor 5.3-4,
# make_p100_profile_plot_ncpus.R). Lane jl-p100-profile2, 20 Dec 2026.
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_p100_profile_plot_ncpus.jl
using Test, Logging, JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORACLE_PLATFORM = Sys.isapple() && Sys.ARCH === :aarch64     # the R runs of the oracle
const O = JSON.parsefile(joinpath(@__DIR__, "oracle_p100_profile", "oracle-p100-profile-plot-ncpus.json"))
q(f) = with_logger(f, NullLogger())
b = MP.load_dataset("dat.bcg"); es = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
k = MP.load_dataset("dat.konstantopoulos2011")
kd = (district=Float64.(k.district), school=Float64.(k.school), yi=Float64.(k.yi), vi=Float64.(k.vi))
uni = q(() -> MP.rma_uni(es.yi, es.vi))
F = Dict("uni" => uni,
         "mv" => q(() -> MP.rma_mv(kd.yi, kd.vi; random=["~ 1 | district/school"], data=kd)),
         "ls" => q(() -> MP.rma_uni(es.yi, es.vi; scale="~ ablat", data=(ablat=Float64.(b.ablat),))),
         "sel" => q(() -> MP.selmodel(uni; type="halfnorm")))
const ARGS_ = Dict("mc0" => (parallel="multicore", ncpus=0), "mchalf" => (parallel="multicore", ncpus=0.5),
                   "snow0" => (parallel="snow", ncpus=0), "no0" => (parallel="no", ncpus=0), "mcpartial0" => (parallel="multi", ncpus=0),
                   "bad" => (parallel="foo",), "snowneg" => (parallel="snow", ncpus=-3), "mcneg" => (parallel="multicore", ncpus=-3))
emsg(e) = hasproperty(e, :msg) ? String(e.msg) : sprint(showerror, e)
@testset "profile parallel / ncpus checks as in R" begin
    for (id, want) in O["checks"]
        f, a = split(id, "/")
        got = try; q(() -> MP.profile(F[f]; steps=3, progbar=false, ARGS_[a]...)); "ok"; catch e; emsg(e); end
        @test (id, got) == (id, want)
    end
end
@testset "profile(plot = true) draws as R's profile(..., plot = TRUE)" begin
    for (f, calls) in O["plots"]
        r = MP.Recorder()
        p = q(() -> MP.profile(F[f]; steps=4, progbar=false, plot=true, rec=r))
        pc = [c for c in r.calls if c.fn == "plot"]
        @test length(pc) == length(calls)
        for (c, w) in zip(pc, calls)
            @test c.args["ylab"] == w["ylab"]
            # the location-scale fit follows R's order of arithmetic only on macOS arm64 (METAFOR_LS_VECLIB); on Linux x86-64 its profile moved by
            # up to 4e-5 relative (Totoro, 20 Dec 2026), so its numbers are compared on the platform of the oracle only
            (f != "ls" || ORACLE_PLATFORM) || continue
            @test isapprox(Float64.(c.args["x"]), Float64.(w["x"]); rtol=1e-6, atol=1e-8)
            @test isapprox(Float64.(c.args["y"]), Float64.(w["y"]); rtol=1e-6, atol=1e-8)
        end
        # same numbers as without plotting; plot keywords are not passed to the computation
        p0 = q(() -> MP.profile(F[f]; steps=4, progbar=false))
        @test sprint(show, MIME("text/plain"), p) == sprint(show, MIME("text/plain"), p0)
    end
    # plot(profile(x)) on the whole object is unchanged: R draws it without "Restricted" (plot.profile.rma reads no method there)
    r2 = MP.plot_profile(q(() -> MP.profile(F["mv"]; steps=4, progbar=false)))
    @test all(c -> c.args["ylab"] == "Log-Likelihood", [c for c in r2.trace if c.fn == "plot"])
    # plot keywords go to the plot; without plot = true nothing is recorded
    r3 = MP.Recorder(); q(() -> MP.profile(F["uni"]; steps=4, progbar=false, plot=true, cline=true, ylab="LL", rec=r3))
    @test count(c -> c.fn == "abline", r3.calls) == 3 && first(c for c in r3.calls if c.fn == "plot").args["ylab"] == "LL"
    r4 = MP.Recorder(); q(() -> MP.profile(F["uni"]; steps=4, progbar=false, cline=true, rec=r4))
    @test isempty(r4.calls)
end
