# SPDX-License-Identifier: GPL-2.0-only
# J31 lane jl-regtestresult-deep-13dec (13 December 2026): the result of regtest() holds R's 13 elements and nothing else
# (model, predictor, zval, pval, dfs, ddf, method, digits, ret.fit, fit, est, ci.lb, ci.ub). R's class "regtest" does not inherit
# from the model, so the fields of the auxiliary model are reached through `fit` only. For model = "lm", `fit` holds the parts of
# R's "lm" object (lm.wfit on LINPACK dqrdc2 / dqrsl): coefficients, residuals, fitted.values, effects, weights, rank, assign,
# qr (qr, qraux, pivot, tol, rank), df.residual and the model frame (yi, X, (weights)).
# Oracle: oracle_j31_regtestresult/oracle-j31-regtestresult.json (make_j31_regtestresult.R, live R 4.6 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j31_regtestresult.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_regtestresult", "oracle-j31-regtestresult.json"))
yi = Float64.(O["yi"]); vi = Float64.(O["vi"]); ablat = Float64.(O["ablat"])
yiNA = copy(yi); yiNA[[2, 5]] .= NaN
num(v) = v isa AbstractVector ? Float64[z isa Number ? z : NaN for z in v] : Float64[v]
close_(a, b; rtol=1e-10, atol=1e-12) = length(num(a)) == length(num(b)) && all(isapprox.(num(a), num(b); rtol=rtol, atol=atol))
txt(lines) = strip(join(rstrip.(String.(lines)), "\n"), '\n')

function chk_names(r, o)
    @test sort(collect(keys(r))) == sort(String.(o["names"]))
    @test Set(propertynames(r)) == Set(Symbol.(replace.(String.(o["names"]), "." => "_")))
    @test !hasproperty(r, :beta) && !hasproperty(r, :tau2) && !hasproperty(r, :X)
end
function chk_lm(r, o)
    f = r["fit"]; of = o["fit"]
    @test close_(f.coefficients, of["coefficients"])
    @test close_(f.residuals, of["residuals"])
    @test close_(f.fitted_values, of["fitted_values"])
    @test close_(f.effects, of["effects"])
    @test close_(f.weights, of["weights"])
    @test f.rank == of["rank"] && f.df_residual == of["df_residual"] && f.assign == Int.(of["assign"])
    @test size(f.qr.qr) == Tuple(of["qr_dim"]) && close_(vec(f.qr.qr), of["qr"])
    @test close_(f.qr.qraux, of["qraux"]) && f.qr.pivot == Int.(of["pivot"]) && f.qr.tol == of["tol"] && f.qr.rank == of["qr_rank"]
    @test sort(collect(keys(f.model))) == sort(String.(of["model_names"]))
    @test close_(f.model["yi"], of["model_yi"]) && close_(vec(f.model["X"]), of["model_X"]) && close_(f.model["(weights)"], of["model_w"])
    @test close_(r["zval"], o["zval"]) && close_(r["pval"], o["pval"]) && r["dfs"] == o["dfs"]
    if o["est"] === nothing
        @test r["est"] === nothing
    else
        @test close_(r["est"], o["est"]) && close_(r["ci.lb"], o["ci_lb"]) && close_(r["ci.ub"], o["ci_ub"])
    end
    @test txt(split(MP.rtext_regtest(r; ret_fit=true), '\n')) == txt(o["text"])
end

@testset "regtest result: R's elements only; lm fit as R's lm object" begin
    fit0 = quiet(() -> MP.rma_uni(yi, vi)); D = Dict{Symbol,Any}(:yi => yi, :vi => vi, :ablat => ablat)
    fitm = quiet(() -> MP.rma_uni(D[:yi], D[:vi]; mods="~ ablat", data=D))          # R: rma(yi, vi, mods = ~ ablat)
    fitna = quiet(() -> MP.rma_uni(yiNA, vi))
    for (k, r) in ("lm_sei" => quiet(() -> MP.regtest(fit0; model="lm")),
                   "lm_vi" => quiet(() -> MP.regtest(fit0; model="lm", predictor="vi")),
                   "lm_mods" => quiet(() -> MP.regtest(fitm; model="lm")),
                   "lm_na" => quiet(() -> MP.regtest(fitna; model="lm")),
                   "lm_vec" => quiet(() -> MP.regtest(yi; vi=vi, model="lm")))
        @testset "$k" begin
            chk_names(r, O[k]); chk_lm(r, O[k])
        end
    end
    for (k, r) in ("rma_sei" => quiet(() -> MP.regtest(fit0)), "rma_vec" => quiet(() -> MP.regtest(yi; vi=vi)))
        @testset "$k" begin
            chk_names(r, O[k])
            @test r["fit"] isa MP.RmaUni && r.fit === r["fit"]
            @test close_(r["zval"], O[k]["zval"]; rtol=1e-6, atol=1e-8) && close_(r["pval"], O[k]["pval"]; rtol=1e-6, atol=1e-8)   # REML: kind B
            @test txt(split(MP.rtext_regtest(r; ret_fit=true), '\n')) == txt(O[k]["text"])
        end
    end
end
