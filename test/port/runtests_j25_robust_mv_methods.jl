# SPDX-License-Identifier: GPL-2.0-only
# J25 (11 December 2026): methods called on robust(<rma.mv fit>).
# R 4.6.0 / metafor 5.3-4:
#   dat <- dat.konstantopoulos2011; x <- rma.mv(yi, vi, random = ~ 1 | district/school, data = dat)
#   r <- robust(x, cluster = dat$district)
#   rstandard(r), rstudent(r), dfbetas(r), baujat(r), regtest(r), fsn(r), tes(r), gosh(r), update(r):
#       Method not available for objects of class "robust.rma".
#   influence(r), blup(r), leave1out(r), cumul(r), permutest(r), trimfill(r), hc(r), selmodel(r), reporter(r):
#       no applicable method for '<fn>' applied to an object of class "c('robust.rma', 'rma', 'rma.mv')"
#   hatvalues(r), cooks.distance(r), residuals(r), weights(r), ranef(r), fitted(r) work (a numeric vector / list).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j25_robust_mv_methods.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())

d = MP.load_dataset("dat.konstantopoulos2011")
x = quiet(() -> MP.rma_mv(d.yi, d.vi; data=d, random=["~ 1 | district/school"]))
r = quiet(() -> MP.robust(x; cluster=d.district))
errtxt(e) = e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e)
msg(f, o=r) = try; quiet(() -> f(o)); "no error"; catch e; e isa InterruptException && rethrow(); errtxt(e); end

@testset "robust(rma.mv): methods that R does not have say robust.rma" begin
    na = "Method not available for objects of class \"robust.rma\"."
    nm(fn) = "no applicable method for '$fn' applied to an object of class \"c('robust.rma', 'rma', 'rma.mv')\""
    for (fn, f) in (("rstandard", MP.rstandard), ("rstudent", MP.rstudent), ("dfbetas", MP.dfbetas), ("baujat", MP.baujat),
                    ("regtest", MP.regtest), ("fsn", MP.fsn), ("tes", MP.tes), ("gosh", MP.gosh), ("update", MP.update))
        @test msg(f) == na
    end
    for (fn, f) in (("influence", MP.influence), ("blup", MP.blup), ("leave1out", MP.leave1out), ("cumul", MP.cumul),
                    ("permutest", MP.permutest), ("trimfill", MP.trimfill), ("hc", MP.hc), ("selmodel", MP.selmodel),
                    ("reporter", MP.reporter))
        @test msg(f) == nm(fn)
    end
end

@testset "robust(rma.mv): methods that R has still work" begin
    @test length(MP.hatvalues(r)) == 56
    @test length(MP.cooks_distance(r)) == 56
    @test length(MP.residuals(r)) == 56
    @test length(MP.fitted(r)) == 56
end

@testset "plain rma.mv: the same calls keep their rma.mv text" begin
    @test msg(MP.influence, x) == "no applicable method for 'influence' applied to an object of class \"c('rma.mv', 'rma')\""
    @test msg(MP.regtest, x) == "Method not available for objects of class \"rma.mv\"."
    @test length(MP.rstandard(x).resid) == 56
end
