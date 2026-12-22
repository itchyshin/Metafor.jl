# SPDX-License-Identifier: GPL-2.0-only
# trimfill(): a residual that is exactly 0 or ties in absolute value is ranked as R ranks it (R 4.6.0, metafor 5.3-4, macOS arm64).
#
# With two studies left, the pooled mean of rma(method = "DL" or "EE") is -0.5078125 in R to the last bit, so two centred values
# tie in absolute value and rank(..., ties.method = "first") puts the first one first. The port formed (X'WX)^-1 by LAPACK
# (tau^2 and the mean one unit in the last place off), the tie broke the other way, and k0 was 1, not 2 (Q0: R stops with
# "missing value where TRUE/FALSE needed" at the second pass, the port returned a number). R values: trimfill_ro22_r.R.
using Test, Logging
using Metafor
include("xfail_off_arm64_mac.jl")

@testset "trimfill: ties of centred values as R" begin
    on_mac = Sys.isapple() && Sys.ARCH === :aarch64
    run(yi, vi, m, est) = try
        t = with_logger(NullLogger()) do; trimfill(rma(yi, vi; method=m); estimator=est); end
        (Int(t["k0"]), t["fit"].beta[1])
    catch e
        sprint(showerror, e)
    end
    vi = [.125, 16, .125]
    a = ([.375, 1.609375, -1.390625], "DL"); b = ([-.265625, .421875, -1.40625], "EE")
    # macOS arm64 follows R's order of arithmetic, so the tie breaks as in R; elsewhere these are strict expected failures
    xf = ["a.L0", "a.Q0", "b.L0", "b.Q0"]
    r = run(a[1], vi, a[2], "L0");  xf_test(xf, "a.L0", r[1] == 2); on_mac && @test r[2] == -0x1.63ffffffffffbp+0
    r = run(a[1], vi, a[2], "R0");  @test r[1] == 0; @test r[2] ≈ -0x1.b0c1958fc158ep-2 rtol=1e-14
    xf_test(xf, "a.Q0", run(a[1], vi, a[2], "Q0") == "missing value where TRUE/FALSE needed")
    r = run(b[1], vi, b[2], "L0");  xf_test(xf, "b.L0", r[1] == 2); on_mac && @test r[2] == -0x1.67fffffffffffp+0
    r = run(b[1], vi, b[2], "R0");  @test r[1] == 0; @test r[2] ≈ -0x1.a97e817e817e9p-1 rtol=1e-14   # k0 = 0: the fit is rma()'s own
    xf_test(xf, "b.Q0", run(b[1], vi, b[2], "Q0") == "missing value where TRUE/FALSE needed")
end
