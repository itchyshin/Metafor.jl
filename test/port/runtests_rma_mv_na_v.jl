# SPDX-License-Identifier: GPL-2.0-only
# rma_mv(): which rows count as missing because of NAs in V (R: .anyNAv() in misc.func.hidden.rma.mv.r, 5.3-4).
# R checks row i of V only over the columns whose diagonal is not NA. A row whose own variance is NA is dropped,
# but its NA covariances must not knock out the rows it is correlated with. Before the fix the port scanned the
# whole row, so rma_mv() dropped too many rows (dat.craft2003 via rcalc(): k = 48 instead of R's 51).
# Run: julia --project=. test/port/runtests_rma_mv_na_v.jl   (from the repository root)
using Test, Metafor

@testset "rma_mv: NA rows of V follow R's .anyNAv()" begin
    yi = [0.1, 0.3, 0.2, 0.5, 0.4]
    V = [0.04 0.01 0 0 NaN; 0.01 0.05 0 0 NaN; 0 0 0.03 0 NaN; 0 0 0 0.06 NaN; NaN NaN NaN NaN NaN]
    res = @test_logs (:warn, r"1 row with NAs omitted") match_mode=:any rma_mv(yi, V)
    # R 5.3-4: rma.mv(yi, V) with the same V (row/column 5 all NA): k = 4
    @test res.k == 4
    @test res.beta[1] ≈ 0.25151515151515152 rtol = 1e-10
    @test res.se[1] ≈ 0.10730867399773196 rtol = 1e-10
    @test res.QE ≈ 1.8484848484848491 rtol = 1e-10
end
