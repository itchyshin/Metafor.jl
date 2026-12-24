# SPDX-License-Identifier: GPL-2.0-only
# Ruling 4 (21 December 2026): the old pinned case of J24 U4 for the non-R-order path of rma.ls.
#
# Commit 6340b437 (20 December 2026) changed test/port/runtests_j24_names_digits.jl to expect the scale intercept lower limit
# printed as -9.24 when the R-order path of rma.ls (src/port/ls_rorder.jl) is on; that is what R 5.3-4 prints when it refits the
# 15-digit yi and vi stored in that file. Before that commit the file pinned -9.25 (10 December 2026), the value R prints for its
# full-precision escalc inputs and the value the portable arithmetic of the port prints for the stored 15-digit inputs.
# This file keeps that old pinned case as its own test: it switches the R-order path off for the fit (Metafor.ls_rorder!(false),
# the same effect as METAFOR_LS_VECLIB=0), so it checks the same arithmetic on every host, and it puts the switch back afterwards.
# On a host where the path is already off (anything but macOS arm64 with R's libraries) the switch is a no-op.
# The inputs and the other expected lines are those of J24 U4 in runtests_j24_names_digits.jl, unchanged.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j24_non_rorder_pinned.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
quiet(f) = with_logger(f, NullLogger())
cleantxt(s) = [strip(l) for l in split(s, "\n") if !isempty(strip(l))]
shown(x) = cleantxt(sprint(show, MIME"text/plain"(), x))

# BCG, log risk ratios (escalc("RR")): yi, vi, ablat, as stored (about 15 significant digits) in runtests_j24_names_digits.jl
yi = [-0.889311333920205, -1.58538865720143, -1.34807314829969, -1.44155119002131, -0.217547322211296, -0.786115585818864, -1.62089822359839, 0.011952333523841, -0.469417648738149, -1.37134480347278, -0.339358828338391, 0.445913400571379, -0.01731394821688]
vi = [0.325584765003961, 0.194581121398144, 0.415367965367965, 0.0200100319022476, 0.0512101721696309, 0.00690561845590876, 0.223017247572315, 0.00396157929781773, 0.056434210463249, 0.0730247936130289, 0.0124122139715597, 0.532505845200153, 0.0714046596839863]
ablat = Float64.([44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33])
DB = (ablat=ablat,)

@testset "J24 U4 scale summary, R-order path off: the pinned -9.25 (ruling 4)" begin
    was = MP.LsROrder.ON[]
    ts = try
        was && MP.ls_rorder!(false)
        @test !MP.LsROrder.ON[]
        g = quiet(() -> MP.rma(yi, vi; mods="~ablat", scale="~ablat", data=DB, digits=2))
        shown(MP.summary(g))
    finally
        was && MP.ls_rorder!(true)
    end
    @test MP.LsROrder.ON[] == was   # the switch is back where it was
    @test ts[2:3] == ["logLik  deviance       AIC       BIC      AICc", "-8.09     16.17     24.17     25.77     30.84"]
    @test "QE(df = 11) = 30.73, p-val < .01" in ts
    @test "intrcpt      0.25  0.25   1.00  0.32  -0.24   0.74" in ts
    # the limit -9.245 sits on a rounding boundary: with Julia 1.10 on x86-64 Linux the other digit is printed (xfail_off_arm64_mac.jl)
    xf_test(xf_list(String[], ["u4-scale"]), "u4-scale", "intrcpt     -2.54  3.42  -0.74  0.46  -9.25   4.16" in ts)
end
