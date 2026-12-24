# SPDX-License-Identifier: GPL-2.0-only
# J26 (11 December 2026): the auxiliary fit of regtest() keeps the study labels of the model (R: fit$slab, fit$slab.null),
# unless studies were removed for NAs (then R's x$yi has lost its "slab" attribute: labels 1..k', slab.null TRUE).
# Oracle: oracle_j26/oracle-j26a.json (make_j26a.R, live R 4.6 / metafor 5.3-4).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j26_regtest_slab.jl
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
O = JSON.parsefile(joinpath(@__DIR__, "oracle_j26", "oracle-j26a.json"))
yi = Float64.(O["yi"]); vi = Float64.(O["vi"]); slab = String.(O["slab"]); ablat = Float64.(O["ablat"])
yiNA = copy(yi); yiNA[[2, 5]] .= NaN
fitof(r) = r["fit"]
chk(r, o) = (@test string.(fitof(r).slab) == string.(o["slab"]); @test fitof(r).slab_null === o["slab_null"];
             @test r["zval"] ≈ o["zval"] rtol = 1e-6 atol = 1e-8; @test r["pval"] ≈ o["pval"] rtol = 1e-6 atol = 1e-8)
@testset "regtest auxiliary fit slab" begin
    xn = quiet(() -> MP.rma_uni(yi, vi; slab=slab)); x0 = quiet(() -> MP.rma_uni(yi, vi))
    chk(quiet(() -> MP.regtest(xn; ret_fit=true)), O["named"])
    chk(quiet(() -> MP.regtest(x0; ret_fit=true)), O["default"])
    chk(quiet(() -> MP.regtest(quiet(() -> MP.rma_uni(yiNA, vi)); ret_fit=true)), O["na"])
    chk(quiet(() -> MP.regtest(xn; predictor="vi", ret_fit=true)), O["predvi"])
    chk(quiet(() -> MP.regtest(quiet(() -> MP.rma_uni(yi, vi; mods=reshape(ablat, :, 1), slab=slab)); ret_fit=true)), O["mods"])
    chk(quiet(() -> MP.regtest(yi; vi=vi, ret_fit=true)), O["vector"])
end
