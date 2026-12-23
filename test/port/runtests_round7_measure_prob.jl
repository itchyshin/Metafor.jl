# SPDX-License-Identifier: GPL-2.0-only
# Two warnings about extra arguments, compared with R 5.3-4 on 23 December 2026 (dat.bcg, RR).
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
b = Metafor.load_dataset("dat.bcg"); d = escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
extra(names...) = (:warn, "Extra argument$(length(names) > 1 ? "s" : "") ($(join(["'$n'" for n in names], ", "))) disregarded.")

@testset "rstudent, cooks_distance, dfbetas: a 'measure' of the user is warned about and has no effect" begin
    # R: rstudent(res, measure="all") gives "Extra argument ('measure') disregarded." and the usual result; so do the other two;
    # 'btt', 'digits', 'time', 'code1' and 'code2' give no warning; influence() has its own 'measure'
    u = rma_uni(d.yi, d.vi; mods="~ablat", data=(ablat=Float64.(b.ablat),))
    for f in (rstudent, cooks_distance, dfbetas)
        want = @test_logs f(u)
        for m in ("all", "x", "dfbetas")
            got = @test_logs extra("measure") f(u; measure=m)
            @test typeof(got) == typeof(want) && repr(got) == repr(want)
        end
        @test repr(@test_logs extra("foo", "measure", "cluster") f(u; foo=1, measure="all", cluster=1)) == repr(want)
        @test_logs f(u; btt=2)
        @test_logs f(u; digits=2)
        @test_logs f(u; code1=nothing)
    end
    @test_logs influence(u; measure="all")
end

@testset "predict: 'prob' is an argument of its own" begin
    # R: predict(res, prob=0.5) gives no warning; with addz=TRUE, foo=2 it warns about these two only
    dd = (trial=b.trial,)
    for fit in (rma_mv(d.yi, d.vi; random="~ 1 | trial", data=dd), rma_uni(d.yi, d.vi))
        want = @test_logs predict(fit)
        got = @test_logs predict(fit; prob=0.5)
        @test repr(got) == repr(want)
        @test_logs extra("addz", "foo") predict(fit; prob=0.5, addz=true, foo=2)
    end
end
