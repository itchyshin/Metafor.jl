# SPDX-License-Identifier: GPL-2.0-only
# escalc() warning side of the 10 Dec 2026 independent check (planning/w5/check-jl-r24-10dec.md), E1-E3:
#   E1  "NaNs produced" missing on success paths (AS, PHI, ZPHI, PBIT, ... with a negative add)
#   E2  IR/IRLN/IRS/IRFT with a vector add shorter than the number of rows to adjust
#   E3  "NaNs produced" emitted by R before an error (negative n) and from the ti/ri/ai conversions
# Warning counts and texts: live R metafor 5.3-4 (R_LIBS=Rlib-5.3-4), each case run with withCallingHandlers.
# Run: julia --project=. test/port/runtests_j24_escalc_warnings.jl   (from the repository root)

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor

const NaNw = (:warn, "NaNs produced")
const REPL = (:warn, "number of items to replace is not a multiple of replacement length")
const LONG = (:warn, "longer object length is not a multiple of shorter object length")
const INF = (:warn, "Some 'yi' and/or 'vi' values equal to +-Inf. Recoded to NAs.")

# the ArgumentError message (nothing if no error)
errmsg(f) = try f(); nothing catch e; e isa ArgumentError ? e.msg : rethrow() end

isna(x) = ismissing(x) || isnan(x)

const A4 = [0.0, 0, 0, 3]; const B4 = [0.0, 30, 10, 0]; const C4 = [0.0, 5, 0, 0]; const D4 = [0.0, 0, 17, 20]
const A2 = [6.0, 0]; const B2 = [24.0, 30]; const C2 = [4.0, 0]; const D2 = [24.0, 40]
const A3 = [6.0, 12, 5, 0]; const B3 = [24.0, 33, 17, 10]; const C3 = [4.0, 15, 8, 3]; const D3 = [24.0, 35, 17, 9]

@testset "E1 NaNs produced on success paths (2x2 tables, add = -0.5)" begin
    # AS: sqrt() then asin() of the group proportions
    @test_logs NaNw NaNw escalc("AS"; ai=A2, bi=B2, ci=C2, di=D2, add=-0.5)
    @test_logs NaNw NaNw NaNw NaNw escalc("AS"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5)
    @test_logs NaNw escalc("AS"; ai=A3, bi=B3, ci=C3, di=D3, add=-0.5)
    @test_logs NaNw NaNw NaNw NaNw escalc("AS"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5, to="all")
    @test_logs NaNw NaNw escalc("AS"; ai=A4, bi=B4, ci=C4, di=D4, add=(-0.5, 0.0), to="all")
    # PHI / ZPHI: sqrt() in yi and the elementwise sqrt() in the vtype = "LS" variance
    @test_logs NaNw NaNw escalc("PHI"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5, to="all")
    @test_logs NaNw NaNw escalc("PHI"; ai=A2, bi=B2, ci=C2, di=D2, add=-0.5)
    @test_logs NaNw NaNw INF escalc("ZPHI"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5, to="all")
    @test_logs NaNw NaNw escalc("ZPHI"; ai=A2, bi=B2, ci=C2, di=D2, add=-0.5)
    # PBIT: qnorm() of the two proportions
    @test_logs NaNw NaNw escalc("PBIT"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5, to="all")
    @test_logs NaNw NaNw escalc("PBIT"; ai=A2, bi=B2, ci=C2, di=D2, add=-0.5)
    # YUY (two sqrt() calls), OR2D (two log() calls), MPRR / MPOR / MPORC
    @test_logs NaNw NaNw escalc("YUY"; ai=A3, bi=B3, ci=C3, di=D3, add=-0.5)
    @test_logs NaNw NaNw escalc("OR2D"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5, to="all")
    @test_logs NaNw escalc("MPRR"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5, to="all")
    @test_logs NaNw escalc("MPOR"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5, to="all")
    @test_logs NaNw NaNw escalc("MPORC"; ai=A4, bi=B4, ci=C4, di=D4, add=-0.5, to="all")
    # no spurious warning
    @test_logs escalc("AS"; ai=A4, bi=B4, ci=C4, di=D4, add=0.5, to="all")
    @test_logs escalc("PBIT"; ai=A4, bi=B4, ci=C4, di=D4, add=0.5, to="all")
    @test_logs escalc("YUY"; ai=A2, bi=B2, ci=C2, di=D2, add=-0.5)
end

@testset "E1 NaNs produced on success paths (proportions and rates, add < 0)" begin
    xi = [0.0, 3, 10, 5]; ni = [10.0, 10, 10, 6]
    @test_logs NaNw escalc("PLN"; xi, ni, add=-0.5)
    @test_logs NaNw escalc("PLO"; xi, ni, add=-0.5, to="all")
    @test_logs NaNw INF escalc("PLO"; xi, ni, add=-1.0, to="all")
    @test_logs NaNw escalc("PRZ"; xi, ni, add=-0.5)
    @test_logs NaNw NaNw escalc("PAS"; xi, ni, add=-0.5)
    @test_logs NaNw NaNw escalc("PFT"; xi, ni, add=-1.0, to="all")
    @test_logs escalc("PFT"; xi, ni, add=0.5)
    ti = [10.0, 10, 10, 4]
    @test_logs NaNw escalc("IRLN"; xi, ti, add=-0.5)
    @test_logs NaNw escalc("IRFT"; xi, ti, add=-0.5)
    @test_logs NaNw NaNw escalc("IRSD"; x1i=[0.0, 3, 5, 0], x2i=[0.0, 4, 0, 2], t1i=[10.0, 10, 12, 11], t2i=[10.0, 12, 12, 11], add=-0.5, to="all")
end

@testset "E2 vector add shorter than the rows to adjust (to = only0)" begin
    xi = [0.0, 3, 10, 5]; ti = [10.0, 10, 10, 4]
    for m in ("IR", "IRLN", "IRS", "IRFT")
        @test_logs REPL escalc(m; xi, ti, add=(0.5, missing))
    end
    @test_logs LONG REPL escalc("IR"; xi=[0.0, 3, 0, 5], ti, add=(0.5, 0.0, 0.1), to="only0")   # 2 rows, 3 add values
    @test_logs REPL escalc("IR"; xi=[0.0, 3, 0, 5], ti, add=(0.5, 0.0, 0.1, 0.2), to="only0")    # 2 rows, 4 add values
    @test_logs escalc("IR"; xi=[0.0, 3, 0, 5], ti, add=(0.5, 0.2), to="only0")                    # 2 rows, 2 add values
    @test_logs escalc("IR"; xi, ti, add=(0.5, missing), to="all")
    # the same assignment in the 2x2 and two-group rate code
    ai = [0.0, 6, 12, 5]; bi = [10.0, 24, 33, 17]; ci = [3.0, 4, 15, 8]; di = [10.0, 24, 35, 17]
    @test_logs REPL REPL REPL REPL escalc("RR"; ai, bi, ci, di, add=(0.5, 0.0), to="only0")
    @test_logs REPL REPL escalc("IRSD"; x1i=[0.0, 3, 5, 2], x2i=[1.0, 4, 2, 2], t1i=[10.0, 10, 12, 11], t2i=[10.0, 12, 12, 11], add=(0.5, 0.2), to="only0")
end

@testset "E3 NaNs produced before an error and from the ti / ri / ai conversions" begin
    # negative group sizes: the conversion sqrt() warns before the size check stops the call
    nb = (n1i=[-10.0, 5, 5], n2i=[-10.0, 5, 5], m1i=[1.0, 2, 3], m2i=[2.0, 3, 1], sd1i=[1.0, 1, 1], sd2i=[1.0, 1, 1])
    for m in ("SMD", "RPB", "RBIS", "D2OR", "D2ORN", "D2ORL", "CLESN", "AUCN")
        msg = @test_logs NaNw errmsg(() -> escalc(m; nb...))
        @test msg == "One or more group sizes are <= 0."
    end
    mx = (n1i=[1.0, 5, 5], n2i=[0.0, 5, 5], m1i=[1.0, 2, 3], m2i=[2.0, 3, 1], sd1i=[1.0, 1, 1], sd2i=[1.0, 1, 1])
    for m in ("SMD", "RPB", "RBIS", "D2OR", "D2ORN", "D2ORL")
        msg = @test_logs NaNw errmsg(() -> escalc(m; mx...))
        @test msg == "One or more group sizes are <= 0."
    end
    msg = @test_logs errmsg(() -> escalc("CLESN"; mx...))      # R: no warning here (pooled variance is positive)
    @test msg == "One or more group sizes are <= 0."
    # no warning when only one n is negative (1/n1 + 1/n2 is not negative)
    msg = @test_logs errmsg(() -> escalc("SMD"; n1i=[-10.0, 5, 5], n2i=[10.0, 5, 5], m1i=[1.0, 2, 3], m2i=[2.0, 3, 1], sd1i=[1.0, 1, 1], sd2i=[1.0, 1, 1]))
    @test msg == "One or more group sizes are <= 0."
    msg = @test_logs errmsg(() -> escalc("SMD"; n1i=[10.0, 5, 5], n2i=[10.0, 5, 5], m1i=[1.0, 2, 3], m2i=[2.0, 3, 1], sd1i=[-1.0, -1, 1], sd2i=[-1.0, 1, 1]))
    @test msg == "One or more standard deviations are negative."
    # SMCC: sqrt(1/ni)
    for ni in ([-10.0, -10, 5], [-10.0, 10, 5])
        msg = @test_logs NaNw errmsg(() -> escalc("SMCC"; m1i=[1.0, 2, 3], m2i=[2.0, 3, 1], sd1i=[1.0, 1, 1], sd2i=[1.0, 1, 1], ni, ri=[0.5, 0.5, 0.5]))
        @test msg == "One or more sample sizes are <= 0."
    end
    msg = @test_logs NaNw errmsg(() -> escalc("SMCC"; ti=[1.0, 2, 3], ni=[-10.0, 10, 5]))
    @test msg == "One or more sample sizes are <= 0."
    @test_logs escalc("SMCC"; ti=[1.0, 2, 3], ni=[10.0, 10, 5])
    # ti / ri given: sqrt(1/n1i + 1/n2i), sqrt(hi), sqrt(1 - ri^2)
    msg = @test_logs NaNw NaNw errmsg(() -> escalc("SMD"; ti=[1.0, 2, 3], n1i=[-10.0, 10, 1], n2i=[-10.0, 10, 0]))
    @test msg == "One or more group sizes are <= 0."
    msg = @test_logs NaNw NaNw errmsg(() -> escalc("SMD"; ri=[0.3, 0.5, 0.5], n1i=[-10.0, 10, 1], n2i=[-10.0, 10, 0]))
    @test msg == "One or more group sizes are <= 0."
    r = @test_logs NaNw escalc("SMD"; ri=[1.2, 0.5, 0.5], n1i=[10.0, 10, 10], n2i=[10.0, 10, 10])
    @test isna(r.yi[1]) && isna(r.vi[1]) && isapprox(r.yi[2], 1.0490491; atol=1e-7) && isapprox(r.vi[3], 0.2275126; atol=1e-7)
    r = @test_logs NaNw escalc("SMD"; ri=[0.3, 2, 0.5], n1i=[10.0, 10, 10], n2i=[10.0, 10, 10], m1i=[1.0, 2, 3], m2i=[2.0, 3, 1], sd1i=[1.0, 1, 1], sd2i=[1.0, 1, 1])
    @test isapprox(r.yi[1], 0.57142206; atol=1e-7) && isapprox(r.yi[2], -0.95764643; atol=1e-7) && isapprox(r.vi[3], 0.2275126; atol=1e-7)
    @test_logs escalc("SMD"; ti=[1.0, 2, 3], n1i=[10.0, 10, 10], n2i=[10.0, 10, 10])
    # COR: sqrt(ti^2 + ni - 2)
    msg = @test_logs NaNw errmsg(() -> escalc("COR"; ti=[0.1, 2, 3], ni=[0.0, -10, 10]))
    @test msg == "One or more sample sizes are <= 0."
    @test_logs escalc("COR"; ti=[1.0, 2, 3], ni=[10.0, 10, 10])
    # CLESN / AUCN: qnorm(ai)
    for m in ("CLESN", "AUCN")
        msg = @test_logs NaNw errmsg(() -> escalc(m; ai=[1.2, 0.5, -0.1], n1i=[10.0, 10, 10], n2i=[10.0, 10, 10]))
        @test msg == "One or more AUC values are < 0 or > 1."
    end
    for m in ("CLES", "AUC")      # R: no qnorm() here, hence no warning
        msg = @test_logs errmsg(() -> escalc(m; ai=[1.2, 0.5, -0.1], n1i=[10.0, 10, 10], n2i=[10.0, 10, 10]))
        @test msg == "One or more AUC values are < 0 or > 1."
    end
    @test_logs escalc("CLESN"; ai=[0.7, 0.5, 0.1], n1i=[10.0, 10, 10], n2i=[10.0, 10, 10])
end
