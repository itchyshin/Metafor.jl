# SPDX-License-Identifier: GPL-2.0-only
# selmodel(control = list(optimizer = ...)): an unknown optimizer name is R's match.arg() error (22 December 2026).
# Before this file selmodel(type = "stepcon", control = (optimizer = "bogus",)) fitted with solnp and only warned,
# where R 4.6.0 / metafor 5.3-4 stops in `optimizer <- match.arg(con$optimizer, c("optim", "nlminb", ...))` before
# the stepcon reset. As match.arg(), a unique prefix of a name is completed ("nlmi" is "nlminb"), an ambiguous one
# ("opt") and an empty string are errors, and names differ by case ("NLMINB" is an error).
# Reference (R 4.6.0, metafor 5.3-4, dat.bcg, escalc(measure = "RR"), rma(yi, vi), selmodel(x, type, control =
# list(optimizer = o)) for type beta, stepfun, stepcon and negexp): the error text below for "bogus", "", "NLMINB" and
# "opt"; a fit for "nlmi", "Nelder", "sol", "L-BFGS" and "optimP"; "'arg' must be of length 1" for
# c("optim", "nlminb"); "'arg' must be NULL or a character vector" for 3.
using Test, Logging
using Metafor
const MU = Metafor
const R_MATCH_ARG = "'arg' should be one of “optim”, “nlminb”, “uobyqa”, “newuoa”, “bobyqa”, “nloptr”, “nlm”, “hjk”, “nmk”, “mads”, “ucminf”, “lbfgsb3c”, “subplex”, “BBoptim”, “optimParallel”, “solnp”, “alabama”, “constrOptim.nl”, “auglag”, “Nelder-Mead”, “BFGS”, “CG”, “L-BFGS-B”, “SANN”, “Brent”, “Rcgmin”, “Rvmmin”"
quiet(f) = with_logger(f, NullLogger())
caught(f) = try quiet(f); nothing catch e; e end

b = MU.load_dataset("dat.bcg"); es = MU.escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
x = quiet(() -> MU.rma(Float64.(es.yi), Float64.(es.vi)))
args(ty) = ty in ("stepfun", "stepcon") ? (type=ty, steps=[0.05, 1.0]) : (type=ty,)

@testset "selmodel: unknown optimizer names stop as R's match.arg()" begin
    for ty in ("beta", "stepfun", "stepcon", "negexp"), o in ("bogus", "", "NLMINB", "opt")
        e = caught(() -> MU.selmodel(x; args(ty)..., control=(optimizer=o,)))
        @testset "$ty, optimizer = \"$o\"" begin
            @test e isa ArgumentError
            @test e isa ArgumentError && e.msg == R_MATCH_ARG
        end
    end
    e = caught(() -> MU.selmodel(x; type="beta", control=(optimizer=["optim", "nlminb"],)))
    @test e isa ArgumentError && e.msg == "'arg' must be of length 1"
    e = caught(() -> MU.selmodel(x; type="beta", control=(optimizer=3,)))
    @test e isa ArgumentError && e.msg == "'arg' must be NULL or a character vector"
end

@testset "selmodel: a unique prefix of an optimizer name is completed" begin
    vals(f) = vcat(vec(f.beta), f.tau2, vec(f.delta), f.ll)
    for (short, full) in (("nlmi", "nlminb"), ("Nelder", "Nelder-Mead"), ("sol", "solnp"), ("L-BFGS", "L-BFGS-B"))
        fs = caught(() -> MU.selmodel(x; type="beta", control=(optimizer=short,)))
        ff = quiet(() -> MU.selmodel(x; type="beta", control=(optimizer=full,)))
        @test !(fs isa Exception) && vals(quiet(() -> MU.selmodel(x; type="beta", control=(optimizer=short,)))) == vals(ff)
    end
    # "optimP" is optimParallel in R, which the port does not translate: its own message, not match.arg()'s
    @test caught(() -> MU.selmodel(x; type="beta", control=(optimizer="optimP",))) isa MU.NotImplementedInPort
    # a known name that type = "stepcon" cannot use is still reset to solnp with R's warning, and fits
    lg = Test.TestLogger(min_level=Logging.Warn)
    f = with_logger(() -> MU.selmodel(x; type="stepcon", steps=[0.05, 1.0], control=(optimizer="Nelder-Mead",)), lg)
    @test any(r -> occursin("Can only use optimizers 'solnp', 'nloptr', 'constrOptim.nl', or 'auglag' when type='stepcon' (resetting to 'solnp').", string(r.message)), lg.logs)
    @test isfinite(f.ll)
end
