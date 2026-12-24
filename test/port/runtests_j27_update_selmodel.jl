# SPDX-License-Identifier: GPL-2.0-only
# J27 (12 Dec 2026): update() on rma.ls (Fls-add-year) and selmodel fits, against a live R 5.3-4 oracle (oracle_j27/make_update_selmodel.R).
# The older comparison (update/Fls-add-year, SummarySelmodel) failed on beta / se of a flat likelihood. R's own beta[1] moves by 3e-5 relative
# under a 1e-13..1e-10 relative jitter of yi (se of that intercept is about 32), so the test compares what R holds stable: the log-likelihood,
# the model text, and for the selection model beta, tau^2 and delta (R stable to 1e-8). se of a selection model comes from a numerical Hessian
# and is not compared. Also: update() must reproduce the direct fit bit for bit.
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j27_update_selmodel.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
include(joinpath(@__DIR__, "oracle_j27", "update_selmodel_oracle.jl"))
b = MP.load_dataset("dat.bcg"); e = MP.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
dat = (ablat=Float64.(b.ablat), year=Float64.(b.year))

@testset "update() of an rma.ls fit" begin
    x = quiet(() -> MP.rma_uni(e.yi, e.vi; mods="~ ablat", scale="~ year", data=dat))
    u = quiet(() -> MP.update(x, "~ . + year"))
    d = quiet(() -> MP.rma_uni(e.yi, e.vi; mods="~ ablat + year", scale="~ year", data=dat))
    @test u.beta == d.beta && u.alpha == d.alpha
    @test isapprox(MP.logLik(u), O_LS.ll; rtol=1e-9)
    @test u.k == O_LS.k && u.p == O_LS.p
    @test replace(string(MP.formula(u)), " " => "") == replace(O_LS.formula, " " => "")
end

@testset "update() of a selmodel fit" begin
    h = MP.load_dataset("dat.hackshaw1998")
    r = MP.rma_uni(Float64.(h.yi), Float64.(h.vi))
    s = MP.selmodel(r; type="halfnorm")
    @test MP.formula(s) === nothing
    v = MP.update(s; type="negexp")
    @test v isa MP.RmaUniSelmodel
    @test isapprox(v.beta[1], O_SEL.beta; rtol=1e-8)
    @test isapprox(v.tau2, O_SEL.tau2; rtol=1e-8)
    @test isapprox(v.delta[1], O_SEL.delta; rtol=1e-8)
    @test isapprox(MP.logLik(v), O_SEL.ll; rtol=1e-9)
    @test occursin("type = \"halfnorm\"", string(MP.update(s; evaluate=false)))
end
