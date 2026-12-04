# SPDX-License-Identifier: GPL-2.0-only
# Behaviours closed by the Julia integrator after Wave 1, through the user path: the R-named call, and its REPL
# display (show(io, MIME"text/plain"(), obj)) compared with the text R prints (metafor 5.3-4).
# Covers: rma(...; digits=) kept by the fit, and not leaking to another fit with equal coefficients; predict() digits
# (own and inherited) and addx; profile() returning a typed result shown as R's table; AIC()/BIC()/fitstats() tables
# with model names; update()/formula() on any fit (the fitters record their call); btt= as a regular expression in
# rma(); exported typed result names; load_dataset() as a DataFrame with R's factor levels.
# Oracle: oracle_tr/integrator_w1.json (oracle_tr/make_integrator_w1.R; simulated data and the metadat datasets).
# Text is compared exactly. Run: julia --project=. test/port/runtests_integrator.jl  (INTEGRATOR_PKG=1: package)

using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
if get(ENV, "INTEGRATOR_PKG", "") == "1"
    using Metafor
else
    include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
    using .Metafor
end
import DataFrames

const R = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "integrator_w1.json"))
shown(x) = sprint(show, MIME"text/plain"(), x)
chomp1(s) = endswith(s, "\n") ? s[1:end-1] : s
same(x, id) = chomp1(shown(x)) == R[id]
quiet(f) = with_logger(f, NullLogger())

# the simulated data of make_integrator_w1.R (rounded there and stored with the oracle)
function sim_data()
    D = R["data"]
    (study=Int.(D["study"]), id=Int.(D["id"]), x=Float64.(D["x"]), x2=Float64.(D["x2"]), vi=Float64.(D["vi"]),
     yi=Float64.(D["yi"]))
end
const D = sim_data()

@testset "fit digits are the fit's own" begin
    r_d2 = rma(D.yi, D.vi; data=D, digits=2)
    r_def = rma(D.yi, D.vi; data=D)
    @test same(r_d2, "fit_digits2")
    @test same(r_def, "fit_default")              # equal coefficients, default digits (N4)
    @test same(predict(r_d2), "pred_inherit_d2")  # R: predict() digits default to x$digits
    @test same(predict(r_def), "pred_default")
end

@testset "predict(): digits and addx" begin
    rm = rma(D.yi, D.vi; mods="~ x", data=D)
    @test same(predict(rm; newmods=[-1, 0, 1], digits=3), "pred_mods_d3")
    @test same(predict(rm; newmods=[-1, 0.5], addx=true), "pred_mods_addx")
    # two predictions with equal values keep their own digits
    p3 = predict(rm; newmods=[-1, 0, 1], digits=3); p4 = predict(rm; newmods=[-1, 0, 1])
    @test chomp1(shown(p3)) == R["pred_mods_d3"]
    @test chomp1(shown(p4)) != R["pred_mods_d3"]
end

@testset "profile(): typed result with R's display" begin
    r_ml = rma(D.yi, D.vi; data=D, method="ML")
    pu = quiet(() -> profile(r_ml; steps=5))
    @test pu isa ProfileRma
    @test same(pu, "profile_uni")
    @test haskey(pu, "ll") && length(pu["tau2"]) == 5
    mv = rma_mv(D.yi, D.vi; random="~ 1 | study/id", data=D)
    @test same(rma_mv(D.yi, D.vi; random="~ 1 | study/id", data=D, digits=2), "mv_digits2")   # rma.mv digits=
    pm = quiet(() -> profile(mv; sigma2=1, steps=4))
    @test pm isa ProfileRma
    @test same(pm, "profile_mv_s1")
end

@testset "AIC(), BIC(), fitstats() of several models" begin
    r_ml = rma(D.yi, D.vi; data=D, method="ML")
    r_fe = rma(D.yi, D.vi; data=D, method="FE")
    nm = ["r_ml", "r_fe"]
    a = AIC(r_ml, r_fe; names=nm)
    @test a isa ICTable
    @test same(a, "aic2")
    @test a.df == [2, 1] && a.AIC == [AIC(r_ml), AIC(r_fe)]
    @test same(AIC(r_ml, r_fe; correct=true, names=nm), "aicc2")
    @test same(BIC(r_ml, r_fe; names=nm), "bic2")
    @test same(fitstats(r_ml, r_fe; names=nm), "fitstats2")
    @test_throws ArgumentError AIC(r_ml, r_fe; names=["one"])
    # without names the rows are numbered (Julia cannot see the argument names)
    @test startswith(split(shown(AIC(r_ml, r_fe)), "\n")[2], "1 ")
end

@testset "update() and formula() on any fit" begin
    r_ml = rma(D.yi, D.vi; data=D, method="ML")
    @test same(update(r_ml, "~ . + x"), "update_uni_mods")
    @test same(update(r_ml; method="DL"), "update_uni_method")
    rm = rma(D.yi, D.vi; mods="~ x", data=D)
    # formula() is not exported (StatsModels has its own); R's deparse() spacing via deparse_formula()
    @test deparse_formula(Metafor.formula(rm)) == R["formula_rm"]
    @test same(update(rm, "~ . + x2"), "update_rm_x2")
    mv = rma_mv(D.yi, D.vi; random="~ 1 | study/id", data=D)
    @test same(quiet(() -> update(mv; method="ML")), "update_mv_ml")
end

@testset "btt= is a regular expression in rma()" begin
    @test same(rma(D.yi, D.vi; mods="~ x + x2", data=D, btt="^x\$"), "btt_regex")
end

@testset "emmprep(): R's inputs of emmeans::qdrg() for rma.uni and rma.mv" begin
    bcg = load_dataset("dat.bcg")
    eb = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcg)
    dat = merge(Metafor.Tables.columntable(bcg), (yi=collect(eb.yi), vi=collect(eb.vi)))
    re = rma(dat.yi, dat.vi; mods="~ ablat + alloc", data=dat, test="knha", measure="RR")
    E = R["emm_uni"]
    txt = Ref("")
    out = mktemp() do path, io
        e = redirect_stdout(io) do
            emmprep(re; verbose=true)
        end
        flush(io); txt[] = read(path, String); e
    end
    @test isapprox(out.bhat, Float64.(E["bhat"]); rtol=1e-8)
    @test out.names == String.(E["names"])
    @test isapprox(out.V, permutedims(reduce(hcat, Float64.(r) for r in E["V"])); rtol=1e-8)
    @test out.tran == E["tran"]
    @test isapprox(out.sigma, E["sigma"]; rtol=1e-8)
    @test out.df == E["df"]
    @test chomp1(txt[]) == E["verbose"]
    me = rma_mv(dat.yi, dat.vi; mods="~ ablat", random="~ 1 | trial", data=dat, measure="RR")
    M = R["emm_mv"]
    e2 = emmprep(me)
    @test isapprox(e2.bhat, Float64.(M["bhat"]); rtol=1e-6)
    @test e2.sigma == M["sigma"] && e2.tran == M["tran"] && e2.df == Inf && M["df"] == "Inf"
    @test e2.formula isa AbstractString
end

@testset "typed result names are exported" begin
    for n in (:RResult, :TrimfillRma, :RobustRma, :RegtestResult, :RanktestResult, :FsnResult, :TesResult, :HcResult,
              :HettestResult, :CumulRma, :InflRma, :ProfileRma, :SummaryRmaMv, :SummarySelmodel, :ICTable,
              :load_dataset, :list_datasets, :dataset_info, :vcv_phylo)
        @test Base.isexported(Metafor, n)
    end
end

@testset "load_dataset(): a DataFrame with R's values and factor levels" begin
    bcg = load_dataset("dat.bcg")
    @test bcg isa DataFrames.DataFrame
    E = R["bcg"]
    @test DataFrames.names(bcg) == String.(E["names"])
    @test collect(bcg.tpos) == Float64.(E["tpos"])
    @test collect(bcg.author) == String.(E["author"])
    @test collect(bcg.alloc) == String.(E["alloc"])
    du = load_dataset("dumouchel1994")
    for (n, f) in R["dumouchel_factors"]
        @test DataFrames.colmetadata(du, n, "levels") == String.(f["levels"])
        @test collect(du[!, n]) == String.(f["values"])
    end
    # a DataFrame works as data= for escalc() and rma()
    es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=bcg)
    @test length(es.yi) == 13
    @test rma(es.yi, es.vi).k == 13
    @test "dat.bcg" in list_datasets()
    @test dataset_info("dat.bcg")["name"] == "dat.bcg"
end
