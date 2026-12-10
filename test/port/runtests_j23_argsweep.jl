# SPDX-License-Identifier: GPL-2.0-only
# J23 (9 December 2026): small port faults found by the Julia argument sweep (lane jl-argsweep-r4-j23). Expected values are
# what R 4.6.0 / metafor 5.3-4 returns for the same calls (dat.bcg, RR; dat.konstantopoulos2011):
#   confint(rma(yi, vi), digits=2)$digits, predict(.., digits=2)$digits, permutest(.., digits=2)$digits: nine values, all 2
#   rma.mv(yi, vi, random=~1|district/school)$vc.fix$tau2 (also rho, gamma2, phi): NA, length one
#   confint(matreg, parm=2), fsn(verbose=TRUE), profile(parallel=, ncpus=), rbind(deparse.level=), radial(arc.res=50) run
# Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j23_argsweep.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())

ai = [4.0, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27]; bi = [119.0, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886]
ci = [11.0, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29]; di = [128.0, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825]
ablat = [44.0, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33]
dat = MP.escalc("RR"; ai=ai, bi=bi, ci=ci, di=di)
yi = dat.yi; vi = dat.vi

@testset "J23 digits element holds nine values (R .get.digits)" begin
    r = quiet(() -> MP.rma(yi, vi))
    @test collect(MP.confint(r; digits=2).digits) == fill(2.0, 9)
    @test collect(MP.predict(r; digits=2).digits) == fill(2.0, 9)
    @test collect(MP.confint(r).digits) == fill(4.0, 9)
    m = quiet(() -> MP.rma(yi, vi; mods=reshape(ablat, :, 1)))
    @test collect(MP.permutest(m; exact=false, iter=50, digits=2).digits) == fill(2.0, 9)
    r3 = quiet(() -> MP.rma(yi, vi; digits=3))
    @test collect(MP.confint(r3).digits) == fill(3.0, 9)
end

@testset "J23 rma.mv vc.fix holds NA for components the model lacks" begin
    f = quiet(() -> MP.rma_mv(yi, vi; random="~ 1 | trial", data=(trial=collect(1.0:13),)))
    @test length(f.vc_fix.tau2) == 1 && isnan(f.vc_fix.tau2[1])
    @test length(f.vc_fix.sigma2) == 1 && f.vc_fix.sigma2[1] == false
    @test isempty(getfield(f, :vc_fix).tau2)
end

@testset "J23 keywords R accepts" begin
    @test quiet(() -> MP.fsn(collect(Float64, yi); vi=collect(Float64, vi), verbose=true)) !== nothing
    @test quiet(() -> MP.rbind(MP.rsubset(dat, 1:3), MP.rsubset(dat, 4:6); deparse_level=0)) !== nothing
    @test quiet(() -> MP.radial(quiet(() -> MP.rma(yi, vi)); draw=false, arc_res=50)) !== nothing
end

@testset "J23b unnamed digits vector, NA digits, arc_res NaN, parallel check (R 5.3-4)" begin
    r = quiet(() -> MP.rma(yi, vi))
    d9 = [2, 3, 4, 1, 2, 3, 4, 5, 6]
    @test collect(MP.confint(r; digits=d9).digits) == fill(2.0, 9)         # R: first value for all nine
    @test occursin("0.31 ", sprint(show, MIME("text/plain"), MP.confint(r; digits=d9)))
    @test collect(MP.predict(r; digits=d9).digits) == fill(2.0, 9)
    @test collect(MP.confint(r; digits=(est=1,)).digits)[1] == 1.0          # named digits still work
    @test_throws ErrorException MP.confint(r; digits=missing)
    @test_throws ErrorException MP.predict(r; digits=NaN)
    @test_throws ArgumentError MP.radial(r; draw=false, arc_res=NaN)
    @test_throws ArgumentError quiet(() -> MP.profile(r; steps=3, plot=false, progbar=false, parallel="foo"))
end
