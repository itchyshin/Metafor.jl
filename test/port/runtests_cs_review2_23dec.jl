# SPDX-License-Identifier: GPL-2.0-only
# Second review of anova() and predict() of robust(..., clubSandwich = TRUE) fits: faults found by about 1,500 random calls compared with
# live R (metafor 5.3-4, clubSandwich 0.6.1). Oracle: oracle_cs_review2_23dec/{make_oracle.R,oracle.json}.
#  - predict(level = 0) and predict(level = 100): linear_contrast() stops, so R gives its "Could not obtain the linear contrast(s)" error;
#  - rma.uni: print(), anova() and predict() use the digits given to robust(), else those of the fit; the original fit keeps its own;
#  - rma.uni: the printed result for coef_test = "saddlepoint" (one NA for all degrees of freedom) stopped with a BoundsError;
#  - coef_test = "saddlepoint" with vcov = "CR1p" and as many clusters as coefficients: R's error text.
using Test, Logging, JSON
isdefined(Main, :Metafor) || @eval using Metafor
const MP = Main.Metafor
const ORC = JSON.parsefile(joinpath(@__DIR__, "oracle_cs_review2_23dec", "oracle.json"))

struct WarnLog <: Logging.AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::WarnLog) = Logging.Warn
Logging.shouldlog(::WarnLog, args...) = true
Logging.catch_exceptions(::WarnLog) = false
Logging.handle_message(l::WarnLog, level, message, args...; kwargs...) = (push!(l.msgs, string(message)); nothing)
function capture(f)
    lg = WarnLog(String[]); res = nothing; err = nothing
    with_logger(lg) do
        try
            res = f()
        catch e
            err = hasproperty(e, :msg) ? string(e.msg) : sprint(showerror, e)
        end
    end
    res, err, lg.msgs
end
quiet(f) = with_logger(f, NullLogger())
lines(s) = filter(!isempty, rstrip.(split(s, '\n')))
shown(v) = lines(sprint(show, MIME"text/plain"(), v))

d = (yi=[0.1, 0.5, -0.2, 0.4, 0.3, 0.6, 0.0, 0.25], vi=[0.05, 0.1, 0.04, 0.08, 0.05, 0.03, 0.09, 0.06], x1=[1.0, 2, 3, 1, 5, 2, 4, 3],
     cl=[1, 1, 2, 2, 3, 3, 4, 4], cl2=[1, 1, 1, 1, 2, 2, 2, 2], es=collect(1:8))
uni(; kw...) = MP.rma_uni(d.yi, d.vi; mods="~ x1", data=d, tau2=0.05, kw...)
mv(; kw...) = MP.rma_mv(d.yi, d.vi; mods="~ x1", random="~ 1 | cl/es", data=d, sigma2=[0.05, 0.02], kw...)
fits = Dict("uni" => uni(), "uni3" => uni(digits=3), "mv" => mv(), "mv3" => mv(digits=3))
rb(f; kw...) = quiet(() -> MP.robust(fits[f]; cluster=d.cl, clubSandwich=true, kw...))

function check(id, f)
    o = ORC[id]
    res, err, ws = capture(f)
    @testset "$id" begin
        @test err == get(o, "error", nothing)
        @test ws == o["warnings"]
        if err === nothing && haskey(o, "print")
            haskey(o, "ci.lb") && @test isapprox(res.ci_lb, Float64.(o["ci.lb"]); rtol=1e-8) && isapprox(res.ci_ub, Float64.(o["ci.ub"]); rtol=1e-8)
            @test shown(res) == lines(join(o["print"], "\n"))
        end
    end
end

@testset "robust(clubSandwich = TRUE): second review" begin
    before = Dict(f => shown(x) for (f, x) in fits)
    for f in ("uni", "mv")
        for (l, s) in ((0, "0"), (100, "100"), (0.4, "0.4"), (99.9, "99.9"))
            check("$(f)_level_$s", () -> MP.predict(rb(f); newmods=[1.0, 2.0], level=l))
        end
        check("$(f)_level_0_z", () -> MP.predict(rb(f; coef_test="z"); newmods=[1.0], level=0))
        check("$(f)_CR1p_saddle", () -> MP.robust(fits[f]; cluster=d.cl2, clubSandwich=true, vcov="CR1p", coef_test="saddlepoint"))
        check("$(f)_saddle_print", () -> rb(f; coef_test="saddlepoint"))
    end
    for f in ("uni", "uni3", "mv", "mv3"), dg in ("none", "2", "6")
        r = dg == "none" ? rb(f) : rb(f; digits=parse(Int, dg))
        check("$(f)_digits_$(dg)_print", () -> r)
        check("$(f)_digits_$(dg)_btt", () -> MP.anova(r; btt=2))
        check("$(f)_digits_$(dg)_X", () -> MP.anova(r; X=[1.0, 2.0]))
        check("$(f)_digits_$(dg)_predict", () -> MP.predict(r; newmods=[1.0, 2.0]))
        check("$(f)_digits_$(dg)_predict5", () -> MP.predict(r; newmods=[1.0, 2.0], digits=5))
    end
    # the calls leave the fits, and their digits, alone
    for (f, x) in fits
        @test shown(x) == before[f]
    end
end
