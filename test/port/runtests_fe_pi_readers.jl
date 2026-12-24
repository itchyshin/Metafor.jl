# SPDX-License-Identifier: GPL-2.0-only
# predict() of an FE / EE / CE fit shows no pi.lb / pi.ub, as in R, but the package's own plots read the stored bounds.
# With an FE, EE or CE fit these calls must run, as they do in R 5.3-4 (each was run there on 22 December 2026).
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
quiet(f) = with_logger(f, NullLogger())
dat = Metafor.load_dataset("dat.bcg"); tab = (ai=dat.tpos, bi=dat.tneg, ci=dat.cpos, di=dat.cneg)
es = escalc("RR"; tab...); ablat = Float64.(dat.ablat); at = collect(10.0:10:60)
@testset "plots of fixed-effect fits: $m" for m in ("FE", "EE", "CE")
    f0 = rma(; measure="RR", tab..., method=m); f1 = rma(es.yi, es.vi; mods=ablat, method=m)
    p = predict(f0)
    @test p.pi_lb === nothing && p.pi_ub === nothing
    calls = ["regplot" => () -> regplot(f1), "regplot pi" => () -> regplot(f1; pi=true), "regplot piout" => () -> regplot(f1; label="piout", pi=true),
             "regplot pred" => () -> regplot(f1; pi=true, pred=predict(f1; newmods=at), xvals=at), "labbe ci" => () -> labbe(f0; ci=true),
             "forest shade" => () -> forest(f0; predstyle="shade"), "forest bar" => () -> forest(f0; predstyle="bar"),
             "addpoly" => () -> addpoly(f0; row=-1, addpred=true),
             "addpoly predict" => () -> addpoly(p; rows=-1, addpred=true)]
    for (n, g) in calls
        @testset "$n" begin
            @test (quiet(g); true)
        end
    end
end
