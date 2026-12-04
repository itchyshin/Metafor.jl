# SPDX-License-Identifier: GPL-2.0-only
# User-path checks for the smoke-matrix fixes: list.rma indexing/head/tail/as.matrix/as.data.frame, anova with a list of
# coefficient sets, as.data.frame of anova/vif results, coef() of summary and permutest results, escalc `$<-` and
# cbind with a single value, formula(), printing of confint() of a selection model, vif(sim=), and the error and
# warning texts for the 'x' argument of fsn/regtest/ranktest/tes/hettest and for optbeta.
# Everything is compared with metafor 5.3-4 output stored in oracle_overnight/overnight_smoke.json
# (generator make_overnight_smoke.R; simulated data only). Printed text is compared line by line after removing
# trailing blanks; numbers at 1e-8.
# Run: julia --project=test/port test/port/runtests_overnight_smoke_fixes.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_overnight", "overnight_smoke.json"))

const YI = [-0.42, 0.11, -0.65, 0.30, -0.21, -0.80, 0.05, -0.33, -0.12, -0.55, 0.22, -0.47, -0.05, -0.71, 0.14, -0.28, -0.39, 0.02, -0.60, -0.18]
const VI = [0.040, 0.025, 0.090, 0.060, 0.030, 0.110, 0.020, 0.050, 0.035, 0.080, 0.045, 0.070, 0.028, 0.100, 0.033, 0.055, 0.065, 0.024, 0.085, 0.042]
const XM = [1.2, 0.4, 2.1, 0.0, 1.0, 2.6, 0.3, 1.5, 0.9, 2.2, 0.1, 1.8, 0.7, 2.4, 0.2, 1.3, 1.6, 0.5, 2.0, 1.1]
const ZM = Float64[0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0, 0]
const AI = [12, 8, 15, 20, 5, 9, 14, 11, 7, 18] .* 1.0; const BI = [38, 42, 35, 30, 45, 41, 36, 39, 43, 32] .* 1.0
const CI = [18, 12, 20, 22, 9, 15, 16, 17, 10, 24] .* 1.0; const DI = [32, 38, 30, 28, 41, 35, 34, 33, 40, 26] .* 1.0
const DAT = (yi=YI, vi=VI, xm=XM, zm=ZM)

quiet(f) = with_logger(f, NullLogger())
text(x) = sprint(show, MIME"text/plain"(), x)
norm(s) = strip(join(rstrip.(split(s, '\n')), '\n'))
same(x, key) = norm(text(x)) == norm(O[key])
function errmsg(f)
    try
        quiet(f); return "no error"
    catch e
        return sprint(showerror, e)
    end
end
function warnings(f)
    logs, _ = Test.collect_test_logs(f; min_level=Logging.Warn)
    String[string(l.message) for l in logs]
end
mat(v) = reduce(vcat, [permutedims(Float64.(r)) for r in v])

const U = quiet(() -> rma(YI, VI))
const M = quiet(() -> rma(YI, VI; mods="~ xm + zm", data=DAT))
const L1 = leave1out(U)

@testset "overnight smoke fixes (R 5.3-4)" begin
    @testset "list.rma indexing, head, tail, coercion" begin
        @test same(L1[1:2, :], "subset")
        @test same(head(L1, 3), "head")
        @test same(tail(L1, 3), "tail")
        @test same(as_matrix(head(L1, 3)), "as_matrix")
        @test same(as_data_frame(head(L1, 3)), "as_df_listrma")
    end
    @testset "anova, vif and coef tables" begin
        @test same(as_data_frame(anova(M)), "as_df_anova")
        la = anova(M; btt=[[2], [3]])
        @test same(as_data_frame(la), "as_df_listanova")
        @test same(la, "print_listanova")
        @test same(as_data_frame(vif(M)), "as_df_vif")
        @test same(coef(summary(U)), "coef_summary")
        @test same(quiet(() -> coef(permutest(M; iter=50, seed=1))), "coef_permutest")
    end
    @testset "escalc assignment and cbind of a single value" begin
        e = escalc("OR"; ai=AI, bi=BI, ci=CI, di=DI); e.yi2 = 1
        @test same(e, "escalc_assign")
        e = escalc("OR"; ai=AI, bi=BI, ci=CI, di=DI)
        @test same(cbind(e; z=1), "escalc_cbind")
    end
    @testset "formula and selmodel confint" begin
        @test formula(M) == O["formula"]
        @test formula(U) === nothing
        s = quiet(() -> selmodel(U; type="beta"))
        @test same(quiet(() -> confint(s)), "confint_selmodel")
    end
    @testset "vif(sim=)" begin
        v = vif(M; sim=20, seed=1)
        @test same(v, "vif_print")
        @test isapprox(v["sim"][1:5, :], mat(O["vif_sim_head"]); rtol=1e-8)
        @test v["prop"] ≈ Float64.(O["vif_prop"])
        v3 = vif(quiet(() -> rma(YI, VI; mods=hcat(XM, ZM))); sim=20, seed=3)
        @test isapprox(v3["sim"][1:3, :], mat(O["vif_sim_head_X"]); rtol=1e-8)
        @test v3["prop"] ≈ Float64.(O["vif_prop_X"])
        @test occursin("Argument 'sim' must be >= 2.", errmsg(() -> vif(M; sim=1)))
    end
    @testset "messages" begin
        @test errmsg(() -> fsn(["a", "b"]; vi=[1.0, 2.0])) == O["err_fsn_chr"]
        @test errmsg(() -> fsn([1 2; 3 4]; vi=[1.0, 2.0])) == O["err_fsn_matrix"]
        @test errmsg(() -> regtest(["a", "b", "c"]; vi=[1.0, 2, 3])) == O["err_regtest_chr"]
        @test errmsg(() -> ranktest([1 2; 3 4]; vi=[1.0, 2.0])) == O["err_ranktest_matrix"]
        @test errmsg(() -> tes(["a", "b", "c"]; vi=[1.0, 2, 3])) == O["err_tes_chr"]
        @test errmsg(() -> hettest(["a", "b", "c"]; vi=[1.0, 2, 3])) == O["err_hettest_chr"]
        w = warnings(() -> rma(YI, VI; optbeta=true))
        @test O["warn_optbeta"] in w
    end
end
