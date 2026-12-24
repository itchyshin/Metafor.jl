# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm() with add = 0 and a study without events (or with events only): I^2, H^2 and the warning about infinite
# values, against R.
#
# 1. With add = 0 the logit or log of such a study is infinite. R's escalc() recodes it to NA with the warning "Some
#    'yi' and/or 'vi' values equal to +-Inf. Recoded to NAs.", and that warning reaches the caller of rma.glmm(). The
#    port gave only "Some yi/vi values are NA.".
# 2. I^2 and H^2 are computed from the studies with a finite yi: vt = (k.yi - p) / tr(P). When their number equals
#    the number of coefficients this is 0 / tr(P), and tr(P) is zero up to rounding. R returns NaN (printed NA) when
#    the trace of its P is exactly zero, I^2 = 100 with H^2 = Inf when it is a positive rounding residue, and
#    I^2 = 100 with H^2 = -Inf when it is a negative one. The port returned 100 and Inf in every such fit. It now forms
#    P as R does (.invcalc(), R's matrix products) where R's order of arithmetic is available (macOS arm64, see
#    COMPATIBILITY.md) and returns R's value there. Elsewhere the three outcomes are possible, but which one a fit
#    gets is not R's to the bit, so only the form is tested.
#
# Reference: glmm_i2_saturated_r_22dec.tsv (100 seeded tables: 40 PLO and 20 IRLN with one finite study, 30 PLO with
# two finite studies and one moderator, 10 PLO with two finite studies and no moderator as a control) and the five
# fits below, R 4.6.0 with metafor 5.3-4 and lme4 2.0-1 on macOS arm64. Of the 90 tables with as many finite studies
# as coefficients R gives NaN in 22, H^2 = Inf in 41 and H^2 = -Inf in 27. Inputs are integer counts.
using Test, Logging
using Metafor

struct I2Log <: AbstractLogger; msgs::Vector{String}; end
Logging.min_enabled_level(::I2Log) = Logging.Warn
Logging.shouldlog(::I2Log, a...) = true
Logging.handle_message(l::I2Log, level, msg, a...; kw...) = (push!(l.msgs, string(msg)); nothing)
i2num(s) = (u = lowercase(s); u in ("na", "nan") ? NaN : u == "inf" ? Inf : u == "-inf" ? -Inf : parse(Float64, s))
i2val(v) = v === missing ? NaN : Float64(v)
i2same(a, b; tol=1e-9) = (isnan(a) && isnan(b)) || a == b || (isfinite(a) && isfinite(b) && abs(a - b) <= tol * max(abs(a), abs(b)))
const I2_RORDER = Metafor._lsr_on()      # R's order of arithmetic for .invcalc() and the matrix products

@testset "rma_glmm(add = 0): I^2, H^2 and the warning about infinite values, against R" begin
    @testset "the warning of escalc() reaches the caller" begin
        for (kw, inf) in (((measure="PLO", xi=[0, 41, 0, 25, 5], ni=[30, 41, 60, 25, 10], add=0), true),
                          ((measure="IRLN", xi=[0, 0, 0, 7], ti=[30, 41, 60, 25], add=0), true),
                          ((measure="IRR", x1i=[0, 5, 8, 3], x2i=[3, 0, 9, 0], t1i=[100, 120, 150, 90], t2i=[110, 130, 140, 95], add=0), true),
                          ((measure="PLO", xi=[0, 41, 0, 25, 5], ni=[30, 41, 60, 25, 10]), false),
                          ((measure="PLO", xi=[3, 4, 9, 2, 5], ni=[30, 41, 60, 25, 10], add=0), false))
            lg = I2Log(String[])
            with_logger(() -> rma_glmm(; kw...), lg)
            @test ("Some 'yi' and/or 'vi' values equal to +-Inf. Recoded to NAs." in lg.msgs) == inf
            # R's order: the recoding first, then "Some yi/vi values are NA."
            inf && @test findfirst(==("Some 'yi' and/or 'vi' values equal to +-Inf. Recoded to NAs."), lg.msgs) <
                         findfirst(==("Some yi/vi values are NA."), lg.msgs)
        end
    end

    @testset "five fits of the sweep" begin
        g(q) = i2val.([q.beta[1], q.tau2, q.I2, q.H2])
        fit(; kw...) = with_logger(() -> rma_glmm(; kw...), NullLogger())
        # (call, R's beta, tau2, I2, H2)
        ref = [
            ((measure="PLO", xi=[0, 41, 0, 25, 5], ni=[30, 41, 60, 25, 10], add=0), [-0x1.64dab6a29edcap-4, 0x1.33e31c9a48437p+8, NaN, NaN]),
            ((measure="PLO", xi=[0, 0, 0, 7], ni=[30, 41, 60, 25], add=0), [-0x1.9ad1a9ca82e5p+2, 0x1.c48378831369dp+3, NaN, NaN]),
            ((measure="IRLN", xi=[0, 0, 0, 7], ti=[30, 41, 60, 25], add=0), [-0x1.95a897cfbb0ep+2, 0x1.8807ff6310ad1p+3, 0x1.9p+6, Inf]),
            ((measure="IRR", x1i=[0, 5, 8, 3], x2i=[3, 0, 9, 0], t1i=[100, 120, 150, 90], t2i=[110, 130, 140, 95], add=0), [0x1.54048b7ef03a6p-1, 0x1.1dd119c114cd4p+1, 0x1.9p+6, Inf]),
            # two finite studies, no moderator: an ordinary value (control)
            ((measure="PLO", xi=[0, 3, 0, 7], ni=[30, 41, 60, 25], add=0), [-0x1.e1c05d909d548p+1, 0x1.3ca43fc47d085p+2, 0x1.7aa527f4b0788p+6, 0x1.2bb295e02424dp+4]),
        ]
        for (i, (kw, want)) in enumerate(ref)
            got = g(fit(; kw...))
            @test all(i2same(a, b; tol=1e-5) for (a, b) in zip(got[1:2], want[1:2]))      # estimates: the tolerance of the glmm fits
            if I2_RORDER || i == 5
                @test all(i2same(a, b; tol=1e-5) for (a, b) in zip(got[3:4], want[3:4]))
            else
                @test isnan(got[3]) ? isnan(got[4]) : (isapprox(got[3], 100; rtol=1e-12) && isinf(got[4]))
            end
        end
    end

    @testset "100 seeded tables" begin
        nsat = 0
        for line in eachline(joinpath(@__DIR__, "glmm_i2_saturated_r_22dec.tsv"))
            startswith(line, "#") && continue
            f = split(line, '\t')
            xi = parse.(Int, split(f[3])); ni = parse.(Int, split(f[4]))
            mods = f[5] == "-" ? nothing : reshape(parse.(Float64, split(f[5])), :, 1)
            want = i2num.(split(f[6]))
            r = with_logger(NullLogger()) do
                f[2] == "PLO" ? rma_glmm(; measure="PLO", xi=xi, ni=ni, mods=mods, add=0) :
                                rma_glmm(; measure="IRLN", xi=xi, ti=ni, mods=mods, add=0)
            end
            got = i2val.([r.tau2, r.I2, r.H2])
            sat = !startswith(f[1], "plo2-")
            nsat += sat
            if I2_RORDER || !sat
                # I^2 near 100 moves in its last bit with tau2 (1e-5 class); the NaN / Inf / -Inf outcome is exact
                @test i2same(got[2], want[2]; tol=1e-9) && i2same(got[3], want[3]; tol=1e-4)
            else
                @test isnan(got[2]) ? isnan(got[3]) : (isapprox(got[2], 100; rtol=1e-9) && isinf(got[3]))
            end
        end
        @test nsat == 90
    end
end
