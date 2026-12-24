# SPDX-License-Identifier: GPL-2.0-only
# j31 (lane jl-emm-deep-13dec): the arguments that emmprep() hands to emmeans::qdrg(), which R keeps in the emmGrid it
# returns (g@model.info$call: formula as extracted from the fit, the data of the fit after subset and NA removal or the
# `data` argument, coef, vcov, df, sigma and the extra arguments such as `tran`). The port keeps them in `g.call`.
# Oracle: oracle_j31_emmdeep/oracle-j31-emmdeep.json (R 4.6.0, metafor 5.3-4, emmeans 2.0.3; made by
# oracle_j31_emmdeep/make_j31_emmdeep.R, which wraps emmeans::qdrg and stores list(...)).
# Run: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. test/port/runtests_j31_emmdeep.jl   (from the repository root)

using Test, Logging
using JSON
isdefined(Main, :Metafor) || include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const EDM = Metafor

const ED_O = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_emmdeep", "oracle-j31-emmdeep.json"))["cases"]
ed_quiet(f) = with_logger(f, NullLogger())
ed_v(v) = v isa AbstractVector ? Float64[parse(Float64, strip(z)) for z in v] : Float64[parse(Float64, strip(v))]

const ED_B = load_dataset("dat.bcg")
const ED_ES = escalc("RR"; ai=ED_B.tpos, bi=ED_B.tneg, ci=ED_B.cpos, di=ED_B.cneg)
ed_data(; na=false) = Dict{Symbol,Any}(:yi => collect(ED_ES.yi), :vi => collect(ED_ES.vi),
    :ablat => (a = Union{Missing,Float64}[Float64(z) for z in ED_B.ablat]; na && (a[[3, 9]] .= missing); a),
    :alloc => String.(ED_B.alloc), :year => Int.(ED_B.year), :trial => Int.(ED_B.trial))
const ED_D = ed_data(); const ED_DNA = ed_data(na=true)
const ED_FITS = Dict{String,Function}(
    "inter" => () -> rma_uni(ED_D[:yi], ED_D[:vi]; mods="~ ablat * alloc", data=ED_D, measure="RR"),
    "intonly" => () -> rma_uni(ED_D[:yi], ED_D[:vi]; data=ED_D, measure="RR"),
    "nadrop" => () -> rma_uni(ED_DNA[:yi], ED_DNA[:vi]; mods="~ ablat + alloc", data=ED_DNA, measure="RR"),
    "subset" => () -> rma_uni(ED_D[:yi], ED_D[:vi]; mods="~ ablat", data=ED_D, measure="RR", subset=ED_D[:year] .> 1950),
    "ls" => () -> rma_uni(ED_D[:yi], ED_D[:vi]; mods="~ ablat", scale="~ alloc", data=ED_D, measure="RR"),
    "mv" => () -> rma_mv(ED_D[:yi], ED_D[:vi]; mods="~ alloc", random="~ 1 | trial", data=ED_D, measure="RR"),
    # R: selmodel(rma(yi, vi, data = dat.hackshaw1998, method = "ML"), type = "logistic"); the selection model keeps the
    # data, subset and not.na of the input model (R: res <- x), so emmprep() builds a grid on its rows
    "sel" => () -> (h = load_dataset("dat.hackshaw1998"); hd = Dict{Symbol,Any}(Symbol(n) => collect(getproperty(h, Symbol(n))) for n in ("yi", "vi", "study"));
                    selmodel(rma_uni(hd[:yi], hd[:vi]; data=hd, method="ML"); type="logistic")))
ed_kw(a) = Pair{Symbol,Any}[Symbol(k) => (k == "data" ? ED_D : k == "tran" ? v : parse(Float64, strip(v))) for (k, v) in a]
ed_nrow(d) = d isa AbstractDict ? length(first(values(d))) : EDM.nrow(d)
ed_tol(id) = id in ("ls", "mv", "sel") ? (rtol=1e-6, atol=1e-8) : (rtol=1e-10, atol=1e-12)    # REML fits: iterative tolerance

@testset "j31 emmprep: the arguments handed to emmeans::qdrg (R: g@model.info\$call)" begin
    for (id, c) in sort(collect(ED_O); by=first)
        id in ("errors", "sel_mods") && continue
        @testset "$id" begin
            g = ed_quiet(() -> emmprep(ED_FITS[c["fit"]](); ed_kw(c["args"])...))
            @test g isa EmmGrid
            cl = g.call
            @test collect(String.(keys(cl))) == String.(c["argnames"])
            @test replace(cl.formula, r"\s" => "") == replace(c["formula"], r"\s" => "")
            @test replace(g.formula, r"\s" => "") == replace(c["terms"], r"\s" => "")     # the expanded terms, as before
            @test ed_nrow(cl.data) == c["data_nrow"]
            @test g.names == (c["coef_names"] isa AbstractVector ? String.(c["coef_names"]) : [String(c["coef_names"])])
            t = ed_tol(id)
            @test isapprox(cl.coef, ed_v(c["coef"]); rtol=t.rtol, atol=t.atol)
            @test isapprox(vec(cl.vcov), ed_v(c["vcov"]); rtol=t.rtol, atol=t.atol)
            @test cl.df == ed_v(c["df"])[1]
            @test isapprox(cl.sigma, ed_v(c["sigma"])[1]; rtol=t.rtol, atol=t.atol)
            c["args"] isa AbstractDict && haskey(c["args"], "tran") && @test cl.tran == c["args"]["tran"]
            if haskey(c, "emm")                           # emmeans(g, ~1) of the selection model
                s = emmeans(g, "~1")
                @test s.names == String.(c["emm"]["names"])
                @test isapprox(s["emmean"], ed_v(c["emm"]["emmean"]); rtol=t.rtol, atol=t.atol)
                @test isapprox(s["SE"], ed_v(c["emm"]["SE"]); rtol=t.rtol, atol=t.atol)
                @test isapprox(s["asymp.LCL"], ed_v(c["emm"]["lcl"]); rtol=t.rtol, atol=t.atol)
                @test isapprox(s["asymp.UCL"], ed_v(c["emm"]["ucl"]); rtol=t.rtol, atol=t.atol)
            end
        end
    end
    # R: formula() of a selection model is x$formula.mods of the input model (here ~ablat), so emmprep() builds the grid.
    # The port's formula_rma() returns nothing for every selection model (tr_rma_model_object_utilities.jl, edited by
    # another lane at the time); the fix is the pending patch planning/w5/jl-emm-deep-13dec/formula_rma-selmodel.patch.
    # Until it is applied, these checks are recorded as broken.
    @testset "selection model with moderators (pending patch)" begin
        c = ED_O["sel_mods"]
        xs = ed_quiet(() -> EDM.selmodel(rma_uni(ED_D[:yi], ED_D[:vi]; mods="~ ablat", data=ED_D, method="ML", measure="RR"); type="logistic"))
        if EDM.formula_rma(xs) === nothing
            @test_broken EDM.formula_rma(xs) == c["formula"]
        else
            @test replace(EDM.formula_rma(xs), r"\s" => "") == c["formula"]
            g = ed_quiet(() -> emmprep(xs))
            @test g isa EmmGrid && g.levels[1].first == "ablat"
            @test isapprox(Float64(g.levels[1].second[1]), ed_v(c["levels_ablat"])[1]; rtol=1e-10)
            s = emmeans(g, "~ablat")
            @test isapprox(s["emmean"], ed_v(c["emmean"]); rtol=1e-6, atol=1e-8)
            @test isapprox(s["SE"], ed_v(c["SE"]); rtol=1e-6, atol=1e-8)
        end
    end
end
