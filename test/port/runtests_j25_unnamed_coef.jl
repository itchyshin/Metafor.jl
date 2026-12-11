# SPDX-License-Identifier: GPL-2.0-only
# J25 (11 December 2026): a model whose coefficients all have no name (mods = <matrix without column names>,
# intercept = FALSE). R 4.6.0 / metafor 5.3-4, BCG log risk ratios (escalc("RR")), m <- matrix(ablat, ncol = 1):
#   x <- rma(yi, vi, mods = m, intercept = FALSE); names(coef(x)) is NULL, but the printed table and coef(summary(x))
#   carry the row name "1" ("1", "2" for cbind(ablat, year)).
#   print(x):   "1   -0.0230  0.0050  -4.6194  <.0001  -0.0328  -0.0132  *** "
#   print(robust(x, cluster = trial)): "1   -0.0230  0.0032   -7.1650   12   <.0001   -0.0300   -0.0160   *** "
#   rma.mv(yi, vi, mods = m, intercept = FALSE, random = ~ 1 | trial): "1   -0.0226  0.0032  -7.0546  <.0001  -0.0289  -0.0163  *** "
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j25_unnamed_coef.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
shown(x) = [strip(l) for l in split(sprint(show, MIME"text/plain"(), x), "\n") if !isempty(strip(l))]

b = MP.load_dataset("dat.bcg"); e = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
m1 = reshape(Float64.(b.ablat), :, 1); m2 = hcat(Float64.(b.ablat), Float64.(b.year))
x = quiet(() -> MP.rma_uni(e.yi, e.vi; mods=m1, intercept=false))
x2 = quiet(() -> MP.rma_uni(e.yi, e.vi; mods=m2, intercept=false))
xm = quiet(() -> MP.rma_mv(e.yi, e.vi; mods=m1, intercept=false, random=["~ 1 | trial"], data=(trial=b.trial,)))
r = MP.robust(x; cluster=b.trial)

@testset "unnamed coefficients are shown as 1, 2, ..." begin
    @test "1   -0.0230  0.0050  -4.6194  <.0001  -0.0328  -0.0132  ***" in shown(x)
    @test "1   -0.0230  0.0050  -4.6194  <.0001  -0.0328  -0.0132  ***" in shown(MP.summary(x))
    @test MP.coef(MP.summary(x)).rownames == ["1"]
    @test MP.coef(MP.summary(x2)).rownames == ["1", "2"]
    @test any(startswith(l, "1   -0.0290  0.0072  -4.0480") for l in shown(x2))
    @test any(startswith(l, "2    0.0001  0.0001   1.0043") for l in shown(x2))
    @test "1   -0.0230  0.0032   -7.1650   12   <.0001   -0.0300   -0.0160   ***" in shown(r)
    @test "1   -0.0226  0.0032  -7.0546  <.0001  -0.0289  -0.0163  ***" in shown(xm)
    @test MP.coef(MP.summary(xm)).rownames == ["1"]
end
