# SPDX-License-Identifier: GPL-2.0-only
# Faults found by the sweep on unusual data of 22 December 2026, each against R on the input that showed it.
#
# 1. labbe() of an rma.uni fit with measure "AS" or "IRSD": R's fit stores add = 0 for these measures when the call
#    gives no 'add', so the arm-level values of a study with a zero cell are computed without an increment. The port
#    added 1/2 (wrong x, y and point sizes for every study with a zero cell).
# 2. rma_mh() with measure "RD" or "RR" when every study has all events in both groups (or the like): the variance
#    of the estimate rounds to a tiny negative number. R returns the estimate with se NaN and the warning "NaNs
#    produced"; the port stopped with a DomainError, and leave1out(), cumul() and rstudent() lost the whole row.
# 3. print of an rma.mh fit, measure "OR", when the Cochran-Mantel-Haenszel or Tarone statistic is missing: R 5.3-4
#    prints "CMH = NA, df = 1, p-val = NA" and "X^2 = NA, df = -1, p-val = NA"; the port printed "test value not
#    computable for these data".
# 4. coef(summary(x)) of a selmodel fit: R returns the tables beta and delta; the port had no method.
# 5. forest(): when the plot limits are equal after rounding (all estimates equal, or a very small scale), R's plot
#    window widens them (to -1, 1 at zero, else by 40 percent of the value) and forest() returns that range as xlim;
#    the port returned the collapsed range.
#
# Reference: sweep22dec_r.tsv, written by R 4.6.0 with metafor 5.3-4 on macOS arm64 as hexadecimal doubles; the
# inputs are integer counts and short decimal numbers. Tolerance 1e-10 relative (measured: bit for bit in all but
# sums of rounding size).
using Test, Logging
using Metafor

const SW_REF, SW_TXT = let d = Dict{String,Tuple{String,String}}(), t = Dict{String,Vector{String}}()
    for line in eachline(joinpath(@__DIR__, "sweep22dec_r.tsv"))
        (startswith(line, "#") || !occursin('\t', line)) && continue
        tag, v = split(line, '\t'; limit=2)
        if startswith(v, "|")
            push!(get!(t, String(tag), String[]), rstrip(v[2:end]))
        else
            w = ""
            occursin("\t[W: ", v) && ((v, w) = split(v, "\t[W: "); w = chop(w))
            d[String(tag)] = (String(v), String(w))
        end
    end
    d, t
end
struct SwLog <: AbstractLogger; msgs::Vector{String}; end
Logging.min_enabled_level(::SwLog) = Logging.Warn
Logging.shouldlog(::SwLog, a...) = true
Logging.handle_message(l::SwLog, level, msg, a...; kw...) = (s = string(msg); s in l.msgs || push!(l.msgs, s); nothing)
sw_num(s) = (u = lowercase(s); u in ("na", "nan") ? NaN : u == "inf" ? Inf : u == "-inf" ? -Inf : parse(Float64, s))
sw_fl!(o, x::Union{Nothing,Missing}) = push!(o, NaN)
sw_fl!(o, x::Real) = push!(o, Float64(x))
sw_fl!(o, v::Union{AbstractArray,Tuple}) = (for z in v; sw_fl!(o, z); end; o)
sw_same(a, b) = (isnan(a) && isnan(b)) || a == b || (isfinite(a) && isfinite(b) && abs(a - b) <= 1e-10 * max(abs(a), abs(b)))
# true when the port's values agree with R's line for this tag and, with warn = true, its warnings are R's
function sw_ok(tag, f; warn::Bool=false)
    ref, refw = SW_REF[tag]
    lg = SwLog(String[])
    got = try
        with_logger(lg) do; sw_fl!(Float64[], f()); end
    catch
        nothing
    end
    startswith(ref, "ERROR") && return got === nothing
    got === nothing && return false
    want = sw_num.(split(ref))
    length(got) == length(want) && all(sw_same(a, b) for (a, b) in zip(got, want)) && (!warn || join(lg.msgs, " | ") == refw)
end
# the printed text of x, without trailing blank lines, against R's
function sw_text(tag, x)
    io = IOBuffer(); with_logger(() -> show(io, MIME("text/plain"), x), NullLogger())
    strip_end(v) = (v = rstrip.(v); while !isempty(v) && isempty(v[end]); pop!(v); end; v)
    strip_end(split(String(take!(io)), "\n")) == strip_end(copy(SW_TXT[tag]))
end
quiet(f) = with_logger(f, NullLogger())

@testset "sweep of 22 December 2026 against R" begin

@testset "labbe(): no increment for AS and IRSD unless the fit was given one (R: x\$add)" begin
    lb(q) = [q.x, q.y, q.cex]
    ai = [0, 5, 8]; bi = [20, 25, 30]; ci = [3, 6, 9]; di = [22, 28, 31]
    x1i = [0, 5, 8]; x2i = [3, 0, 9]; t1i = [100, 120, 150]; t2i = [110, 130, 140]
    for m in ("AS", "RR", "OR", "RD")
        @test sw_ok("labbe.$m", () -> lb(labbe(rma_uni(; measure=m, ai=ai, bi=bi, ci=ci, di=di); draw=false)))
        @test sw_ok("labbe.c0.$m", () -> lb(labbe(rma_uni(; measure=m, ai=[4, 5, 8], bi=bi, ci=[0, 6, 9], di=di); draw=false)))
    end
    for m in ("IRSD", "IRR", "IRD")
        @test sw_ok("labbe.$m", () -> lb(labbe(rma_uni(; measure=m, x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i); draw=false)))
    end
    for m in ("RR", "OR", "RD")
        @test sw_ok("labbe.mh.$m", () -> lb(labbe(rma_mh(; measure=m, ai=ai, bi=bi, ci=ci, di=di); draw=false)))
    end
    @test sw_ok("labbe.AS.add", () -> lb(labbe(rma_uni(; measure="AS", ai=ai, bi=bi, ci=ci, di=di); add=1 / 2, draw=false)))
    @test sw_ok("labbe.AS.fitadd", () -> lb(labbe(rma_uni(; measure="AS", ai=ai, bi=bi, ci=ci, di=di, add=1 / 2, to="all"); draw=false)))
    @test sw_ok("labbe.IRSD.fitadd", () -> lb(labbe(rma_uni(; measure="IRSD", x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, add=1 / 2, to="only0"); draw=false)))
end

@testset "rma_mh(), RD and RR: a variance that rounds below zero gives se NaN and R's warning" begin
    f4(q) = [q.beta, q.se, q.zval, q.pval, q.ci_lb, q.ci_ub, q.QE, q.QEp]
    A = (ai=[10, 15, 9, 16], bi=[0, 0, 0, 0], ci=[24, 36, 9, 21], di=[0, 0, 0, 0])
    for (n, kw) in (("d", (;)), ("add0", (add=0,)), ("drop00F", (drop00=false,)), ("corrF", (correct=false,)),
                    ("toall", (to="all",)), ("toif0all", (to="if0all",)))
        @test sw_ok("mh.RD.$n", () -> f4(rma_mh(; A..., measure="RD", kw...)); warn=true)
    end
    @test sw_ok("mh.RR.allev", () -> f4(rma_mh(; measure="RR", ai=[7, 22, 13], bi=[0, 0, 0], ci=[5, 40, 11], di=[0, 0, 0])); warn=true)
    @test sw_ok("mh.RR.allev.add0", () -> f4(rma_mh(; measure="RR", ai=[7, 22, 13], bi=[0, 0, 0], ci=[5, 40, 11], di=[0, 0, 0], add=0)); warn=true)
    @test sw_ok("mh.RD.sub", () -> f4(rma_mh(; measure="RD", ai=[0, 0], bi=[39, 23], ci=[27, 19], di=[0, 0])); warn=true)
    l10(q) = [q.estimate, q.se, q.zval, q.pval, q.ci_lb, q.ci_ub, q.Q, q.Qp, q.I2, q.H2]
    T = (ai=[8, 0, 0], bi=[1, 39, 23], ci=[2, 27, 19], di=[0, 0, 0])
    @test sw_ok("mh.l1o.RD", () -> l10(leave1out(rma_mh(; T..., measure="RD"))))
    @test sw_ok("mh.cumul.RR", () -> l10(cumul(rma_mh(; measure="RR", ai=[7, 5, 0], bi=[0, 0, 5], ci=[2, 2, 8], di=[0, 6, 0]))))
    @test sw_ok("mh.cumul.RD", () -> (q = cumul(rma_mh(; T..., measure="RD")); [q.estimate, q.se, q.zval, q.pval, q.ci_lb, q.ci_ub]))
    @test sw_ok("mh.rstudent.RD", () -> (q = rstudent(rma_mh(; T..., measure="RD")); [q.resid, q.se, q.z]))
end

@testset "print of an rma.mh fit: a missing CMH or Tarone statistic is printed as NA (R 5.3-4)" begin
    B = (ai=[0, 0, 0, 0, 0], bi=[30, 45, 30, 63, 40], ci=[24, 17, 16, 13, 15], di=[24, 17, 21, 18, 18])
    bi = [20, 25, 30]; ci = [3, 6, 9]; di = [22, 28, 31]
    @test sw_text("print.mh.a0", quiet(() -> rma_mh(; B..., measure="OR")))
    @test sw_text("print.mh.00", quiet(() -> rma_mh(; measure="OR", ai=[0, 0, 0], bi=[30, 45, 30], ci=[0, 0, 0], di=[24, 17, 21], drop00=false)))
    @test sw_text("summary.mh.a0", quiet(() -> summary(rma_mh(; B..., measure="OR"))))
    @test sw_text("print.mh.ok", quiet(() -> rma_mh(; measure="OR", ai=[3, 5, 8], bi=bi, ci=ci, di=di)))
    @test sw_text("print.mh.one", quiet(() -> rma_mh(; measure="OR", ai=[3, 0, 0], bi=bi, ci=ci, di=di)))
end

@testset "coef(summary(x)) of a selmodel fit: the tables beta and delta" begin
    yi = [0.1, 0.5, 0.3, 0.9, -0.2, 0.45, 0.05, 0.6]; vi = [0.05, 0.02, 0.04, 0.03, 0.06, 0.01, 0.08, 0.025]
    sel() = quiet(() -> selmodel(rma_uni(yi, vi; method="ML"); type="stepfun", steps=[0.025, 1.0]))
    # the fit ends at an optimiser's stopping point: the table is compared with the fit's own fields, and the fit's
    # fields with R at 1e-6
    q = coef(summary(sel())); s = sel()
    @test q.beta.names == ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"] == q.delta.names
    @test q.beta.rownames == ["intrcpt"]
    @test q.delta.rownames == ["delta.1", "delta.2"]
    @test isequal(q.beta.columns, Any[s.beta, s.se, s.zval, s.pval, s.ci_lb, s.ci_ub])
    @test isequal(q.delta.columns, Any[s.delta, s.se_delta, s.zval_delta, s.pval_delta, s.ci_lb_delta, s.ci_ub_delta])
    want = sw_num.(split(SW_REF["coef.sum.sel"][1])); got = sw_fl!(Float64[], [q.beta.columns, q.delta.columns])
    @test length(got) == length(want) && all((isnan(a) && isnan(b)) || isapprox(a, b; rtol=1e-6, atol=1e-8) for (a, b) in zip(got, want))
    @test isequal(coef(summary(sel()); type="delta").columns, q.delta.columns)
    @test isequal(coef(summary(sel()); type="beta").columns, q.beta.columns)
    one = quiet(() -> selmodel(rma_uni(yi, vi; method="ML"); type="logistic"))
    @test coef(summary(one)).delta.rownames == ["delta"]      # R: one selection parameter is the row "delta"
end

@testset "forest(): limits that are equal after rounding are widened as R's plot window does" begin
    y5 = [0.1, 0.5, 0.3, 0.9, -0.2]; v5 = [0.05, 0.02, 0.04, 0.03, 0.06]
    fx(q) = [q.xlim, q.alim, q.at]
    @test sw_ok("forest.tiny", () -> fx(forest(rma_uni(y5 .* 1e-8, v5 .* 1e-16); draw=false)))
    @test sw_ok("forest.eq100", () -> fx(forest(rma_uni(fill(0.5, 4), [0.1, 0.2, 0.3, 0.4]; level=100); draw=false)))
    @test sw_ok("forest.eq0", () -> fx(forest(rma_uni(fill(0.0, 4), [0.1, 0.2, 0.3, 0.4]; level=100); draw=false)))
    @test sw_ok("forest.eqneg100", () -> fx(forest(rma_uni(fill(-2.0, 4), [0.1, 0.2, 0.3, 0.4]; level=100); draw=false)))
    @test sw_ok("forest.near", () -> fx(forest(rma_uni(fill(-0.07334, 3), fill(1e-13, 3)); draw=false)))
    @test sw_ok("forest.plain", () -> fx(forest(rma_uni(y5, v5); draw=false)))
    @test sw_ok("forest.default.eq", () -> fx(forest(fill(0.5, 4); vi=zeros(4), draw=false)))
    @test sw_ok("forest.cumul.tiny", () -> fx(forest(cumul(rma_uni(y5 .* 1e-8, v5 .* 1e-16)); draw=false)))
    # R's rule itself (GScale): zero, equal, nearly equal, and an ordinary range
    @test Metafor.plot_usr([0.0, 0.0], [1.0, 2.0]; xaxs="i", yaxs="i") == [-1.0, 1.0, 1.0, 2.0]
    @test Metafor.plot_usr([0.5, 0.5], [1.0, 2.0]; xaxs="i", yaxs="i")[1:2] == [0.5 - 0.4 * 0.5, 0.5 + 0.4 * 0.5]
    @test Metafor.plot_usr([1.0, 1.0 + 4 * eps()], [1.0, 2.0]; xaxs="i", yaxs="i")[1:2] ==
          [1.0 - 1e-2 * (1.0 + 4 * eps()), (1.0 + 4 * eps()) + 1e-2 * (1.0 + 4 * eps())]
    @test Metafor.plot_usr([1.0, 2.0], [1.0, 2.0]; xaxs="i", yaxs="i") == [1.0, 2.0, 1.0, 2.0]
end

end
