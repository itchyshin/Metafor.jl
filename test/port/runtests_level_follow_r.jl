# SPDX-License-Identifier: GPL-2.0-only
# The confidence level in the methods that take or inherit one, against R at levels 0, 1, 10, 40, 50, 60, 95, 99.9
# and 100.
#
# R's fit functions store the level already converted to the tail probability (level = 95 is stored as 0.05), and
# most methods that work on a fit pass the stored value through R's .level() a second time. A tail probability of
# 0.5 or less passes unchanged, so a fit with a level of 50 or more behaves as expected. A fit with a level below
# 50 does not: with level = 40 the stored value is 0.6, .level(0.6) is 0.4, and predict(), confint(), blup(),
# ranef(), hc() and predict() of an rma.mv, robust, rma.mh, rma.peto, location-scale or rma.glmm fit return the
# 60% interval. With level = 0 the stored value 1 is read as "1 percent" (a 1% interval), and with level = 100 the
# stored 0 becomes 1 (an interval of width zero). This port follows R in all of them. Up to 22 December 2026 these
# methods used the stored value as it was and returned the level% interval.
#
# Reference: level_follow_r_22dec.tsv, written by R 4.6.0 with metafor 5.3-4 on macOS arm64 as hexadecimal doubles
# (432 cases less the two that call hc() with a 'level' argument, which R's hc() ignores and this port rejects). The
# inputs are short decimal numbers and integer counts, the same doubles in both languages. Tolerance: 1e-10
# relative (measured: at most 1.6e-12), and 1e-7 for the selection model, whose fit ends at an optimiser's stopping
# point (measured: 1.1e-8).
using Test, Logging
using Metafor

const LV_REF = let d = Dict{String,String}()
    for line in eachline(joinpath(@__DIR__, "level_follow_r_22dec.tsv"))
        (startswith(line, "#") || !occursin('\t', line)) && continue
        t, v = split(line, '\t'; limit=2); d[String(t)] = String(v)
    end
    d
end
lv_num(s) = (u = lowercase(s); u in ("na", "nan") ? NaN : u == "inf" ? Inf : u == "-inf" ? -Inf : parse(Float64, s))
lv_fl!(o, x::Union{Nothing,Missing}) = push!(o, NaN)
lv_fl!(o, x::Real) = push!(o, Float64(x))
lv_fl!(o, v::Union{AbstractArray,Tuple}) = (for z in v; lv_fl!(o, z); end; o)
lv_same(a, b, tol) = (isnan(a) && isnan(b)) || a == b || (isfinite(a) && isfinite(b) && abs(a - b) <= tol * max(abs(a), abs(b)))
# Location-scale, rma_mv and rma_glmm fits are iterative. Where R's order of arithmetic is used (macOS with Apple
# silicon) they equal R to 1e-10 like the rest. Elsewhere the optimiser ends a little away from R's point and the
# intervals move with it: with the three switches off the largest gaps of this file are 3.1e-5 (location-scale),
# 2.4e-8 (rma_mv) and 1.4e-6 (rma_glmm), the same cases that differ on Linux x86-64. The tolerance there is 1e-4, 1e-6
# and 1e-5. The level fault is far larger: level = 10 gave the interval of level 90.
function lv_iter_tol(tag)
    startswith(tag, "ls.") && return Metafor.LsROrder.ON[] ? 1e-10 : 1e-4
    (startswith(tag, "mv.") || startswith(tag, "arg.mv.")) && return Metafor.MvROrder.ON[] ? 1e-10 : 1e-6
    startswith(tag, "glmm.") && return Metafor.GlmmROrder.ON[] ? 1e-10 : 1e-5
    1e-10
end
# true when the port's values (or its error, where R stops too) agree with R's line for this tag
function lv_ok(tag, f)
    ref = LV_REF[tag]
    got = try
        with_logger(NullLogger()) do; lv_fl!(Float64[], f()); end
    catch
        nothing
    end
    startswith(ref, "ERROR") && return got === nothing
    got === nothing && return false
    want = lv_num.(split(ref))
    tol = startswith(tag, "sel.") ? 1e-7 : lv_iter_tol(tag)
    length(got) == length(want) && all(lv_same(a, b, tol) for (a, b) in zip(got, want))
end

@testset "confidence level of a fit in the methods that inherit it, against R" begin
    yi = [0.1, 0.5, 0.3, 0.9, -0.2, 0.45, 0.05, 0.6]; vi = [0.05, 0.02, 0.04, 0.03, 0.06, 0.01, 0.08, 0.025]
    x = [1.0, 2, 3, 4, 5, 6, 7, 8]
    T = (ai=[12, 5, 30, 7, 10, 3], bi=[20, 45, 12, 93, 90, 17], ci=[8, 9, 25, 10, 80, 5], di=[25, 41, 20, 90, 92, 15])
    idd = (id=collect(1:8),)
    col(a) = reshape(collect(Float64, a), :, 1)
    pr(q) = [q.ci_lb, q.ci_ub, q.pi_lb, q.pi_ub]
    prc(q) = [q.ci_lb, q.ci_ub]
    rnd(q) = vec(permutedims(q.random[:, 2:3]))
    fixd(q) = vec(q.fixed)
    quiet(f) = with_logger(f, NullLogger())
    seen = 0
    for l in (0, 1, 10, 40, 50, 60, 95, 99.9, 100)
        f = quiet(() -> rma_uni(yi, vi; level=l)); fm = quiet(() -> rma_uni(yi, vi; mods=col(x), level=l))
        ff = quiet(() -> rma_uni(yi, vi; method="EE", level=l))
        ls() = rma_uni(yi, vi; scale="~ x", data=(x=x,), level=l)
        mv(; k...) = rma_mv(yi, vi; random="~ 1 | id", data=idd, level=l, k...)
        g = quiet(() -> rma_uni(yi, vi))
        cases = Pair{String,Function}[
            "fit" => () -> [f.ci_lb, f.ci_ub],
            "predict" => () -> pr(predict(f)),
            "predict.transf" => () -> pr(predict(f; transf=exp)),
            "predict.newmods" => () -> pr(predict(fm; newmods=3)),
            "predict.mods" => () -> (q = predict(fm); [q.ci_lb[[1, 8]], q.ci_ub[[1, 8]], q.pi_lb[[1, 8]], q.pi_ub[[1, 8]]]),
            "predict.ee" => () -> prc(predict(ff)),
            "predict.knha" => () -> pr(predict(rma_uni(yi, vi; test="knha", level=l))),
            "confint" => () -> rnd(confint(f)),
            "confint.fixed" => () -> fixd(confint(f; fixed=true, random=false)),
            "confint.mods.fixed" => () -> fixd(confint(fm; fixed=true, random=false)),
            "blup" => () -> (q = blup(f); [q.pi_lb, q.pi_ub]),
            "ranef" => () -> (q = ranef(f); [q.pi_lb, q.pi_ub]),
            "cumul" => () -> (q = cumul(f); [q.ci_lb, q.ci_ub]),
            "leave1out" => () -> (q = leave1out(f); [q.ci_lb, q.ci_ub]),
            "regtest" => () -> (q = regtest(f); [q.est, q.ci_lb, q.ci_ub]),
            "trimfill" => () -> (q = trimfill(f); [q.k0, q.ci_lb, q.ci_ub]),
            "hc" => () -> (q = hc(f); [q.beta, q.se, q.ci_lb, q.ci_ub]),
            "robust" => () -> (q = robust(f; cluster=collect(1:8)); [q.ci_lb, q.ci_ub, pr(predict(q))]),
            "robust.mods" => () -> (q = robust(fm; cluster=[1, 1, 2, 2, 3, 3, 4, 4]); [q.ci_lb, q.ci_ub, pr(predict(q; newmods=3))]),
            "robust.confint" => () -> fixd(confint(robust(f; cluster=collect(1:8)); fixed=true, random=false)),
            "ls.fit" => () -> (q = ls(); [q.ci_lb, q.ci_ub, q.ci_lb_alpha, q.ci_ub_alpha]),
            "ls.predict" => () -> (q = ls(); u = predict(q; newscale=3); w = predict(q);
                                   [u.ci_lb, u.ci_ub, w.ci_lb[1], w.ci_ub[1], w.pi_lb[1], w.pi_ub[1]]),
            "ls.confint" => () -> (m = confint(ls(); alpha=2).random; [m[1, 2], m[1, 3]]),
            "ls.confint.fixed" => () -> fixd(confint(ls(); fixed=true)),
            "mh" => () -> (q = rma_mh(; T..., level=l);
                           [q.ci_lb, q.ci_ub, prc(predict(q)), cumul(q).ci_lb[3], leave1out(q).ci_lb[3], fixd(confint(q))]),
            "mh.transf" => () -> prc(predict(rma_mh(; T..., level=l); transf=exp)),
            "peto" => () -> (q = rma_peto(; T..., level=l);
                             [q.ci_lb, q.ci_ub, prc(predict(q)), cumul(q).ci_lb[3], leave1out(q).ci_lb[3], fixd(confint(q))]),
            "mv.fit" => () -> prc(mv()),
            "mv.predict" => () -> pr(predict(mv())),
            "mv.predict.newmods" => () -> pr(predict(mv(mods=col(x)); newmods=3)),
            "mv.predict.transf" => () -> pr(predict(mv(); transf=exp)),
            "mv.confint" => () -> (m = confint(mv()).random; [m[1, 2], m[1, 3]]),
            "mv.confint.fixed" => () -> fixd(confint(mv(); fixed=true, random=false)),
            "mv.ranef" => () -> (u = ranef(mv()); u = u isa AbstractDict ? u["id"] : (hasproperty(u, :id) ? u.id : u[1]); [u.pi_lb, u.pi_ub]),
            "mv.robust" => () -> (u = robust(mv(); cluster=collect(1:8)); [u.ci_lb, u.ci_ub, pr(predict(u))]),
            "sel" => () -> (q = selmodel(rma_uni(yi, vi; method="ML", level=l); type="stepfun", steps=[0.05, 1]);
                            [q.ci_lb, q.ci_ub, q.ci_lb_delta[2], q.ci_ub_delta[2], pr(predict(q))]),
            "glmm" => () -> (q = rma_glmm(; T..., measure="OR", model="UM.FS", level=l); [q.ci_lb, q.ci_ub, pr(predict(q))]),
            # a 'level' argument on a fit with the default level
            "arg.predict" => () -> pr(predict(g; level=l)),
            "arg.confint" => () -> rnd(confint(g; level=l)),
            "arg.blup" => () -> (q = blup(g; level=l); [q.pi_lb, q.pi_ub]),
            "arg.ranef" => () -> (q = ranef(g; level=l); [q.pi_lb, q.pi_ub]),
            "arg.mv.predict" => () -> pr(predict(rma_mv(yi, vi; random="~ 1 | id", data=idd); level=l)),
            "arg.mh.predict" => () -> prc(predict(rma_mh(; T...); level=l)),
            "arg.mh.confint" => () -> fixd(confint(rma_mh(; T...); level=l)),
            "arg.regtest" => () -> (q = regtest(g; level=l); [q.ci_lb, q.ci_ub]),
            # the same level in the fit and in the call
            "both.predict" => () -> pr(predict(f; level=l)),
        ]
        ltag = isinteger(l) ? string(Int(l)) : string(l)
        @testset "level = $ltag: $name" for (name, fn) in cases
            @test lv_ok("$name.$ltag", fn)
            seen += 1
        end
    end
    @test seen == length(LV_REF)      # every line of the reference file is used
end
