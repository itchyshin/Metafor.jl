# SPDX-License-Identifier: GPL-2.0-only
# j32 (lane jl-emm-frames-14dec): (1) the call recorded for a selection model names R's S3 method selmodel.rma.uni, and update() refits through it;
# (2) formula() of a selection model returns the formula of the model it was made from (x$formula.mods), so emmprep() builds a grid.
# Oracle: oracle_j32_emmframes/oracle-j32-emmframes.json (R 4.6.0, metafor 5.3-4; made by make_j32_emmframes.R).
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. test/port/runtests_j32_emmframes.jl   (from the repository root)
using Test, Logging, JSON
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const EF = Metafor
const EF_O = JSON.parsefile(joinpath(@__DIR__, "oracle_j32_emmframes", "oracle-j32-emmframes.json"))["cases"]
ef_quiet(f) = with_logger(f, NullLogger())
ef_v(v) = v isa AbstractVector ? Float64[Float64(z) for z in v] : Float64[Float64(v)]

b = load_dataset("dat.bcg"); es = escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
D = Dict{Symbol,Any}(:yi => collect(es.yi), :vi => collect(es.vi), :ablat => Float64.(b.ablat))
fit(; kw...) = rma_uni(D[:yi], D[:vi]; data=D, measure="RR", method="ML", kw...)

@testset "j32 selection-model call and formula" begin
    res_ml, res_int = fit(mods="~ ablat"), fit()
    s1 = ef_quiet(() -> selmodel(res_ml; type="logistic"))
    s2 = ef_quiet(() -> selmodel(res_int; type="halfnorm"))
    @testset "call names the S3 method" begin
        for (id, s) in (("call_s1", s1), ("call_s2", s2))
            c = EF.rcall(s)
            @test c !== nothing
            @test replace(String(nameof(c.fn)), "_" => ".") == EF_O[id]["fn"]            # selmodel.rma.uni
            @test String.([p.first for p in c.args]) == String.(EF_O[id]["argnames"])    # x, type
        end
        @test String(nameof(EF.rcall(res_ml).fn)) == "rma_uni"
    end
    @testset "update() of a selection model refits through the recorded call" begin
        u1 = ef_quiet(() -> update(s1; type="halfnorm"))
        @test String(nameof(EF.rcall(u1).fn)) == "selmodel_rma_uni"
        @test isapprox(vec(u1.beta), ef_v(EF_O["beta_u1"]); rtol=1e-6, atol=1e-8)
        @test isapprox(u1.delta[1], ef_v(EF_O["delta_u1"])[1]; rtol=1e-6, atol=1e-8)
    end
    @testset "formula()" begin
        @test replace(something(EF.formula_rma(s1), "NULL"), r"\s" => "") == EF_O["formula"]["s1_mods"]
        @test EF.formula_rma(s1; type="yi") === nothing
        @test EF.formula_rma(s2) === nothing                                           # no moderators: R gives NULL
        @test replace(something(EF.formula_rma(res_ml), "NULL"), r"\s" => "") == EF_O["formula"]["res_ml"]
        # R also gives NULL for a selection model made from a REML fit; that case is not claimed here (see the lane report)
    end
    @testset "emmprep() of a selection model with moderators" begin
        g = ef_quiet(() -> emmprep(s1))
        @test g isa EmmGrid && g.levels[1].first == "ablat"
    end
end
