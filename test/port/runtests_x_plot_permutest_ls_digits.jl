# SPDX-License-Identifier: GPL-2.0-only
# Lane jl-x-partly (19 December 2026): plot_permutest of a location-scale fit, the two argument-sweep rows "alpha" and "QS"
# (record argsweep_plot_permutest_fresh, 14 of 16: "trace: call 7 / 11 (density) x: value at 69: R=-0.0110851747701872 port=-0.011085087015048747").
# Finding: the port is not at fault. The sweep's R side fitted R's doubles; the port side was fed the same inputs rounded to 15 significant digits
# (data-jl-argsweep.json). R 4.6.0 / metafor 5.3-4 fed the rounded inputs returns -0.011085087015048747, the port's number, and the port fed
# R's doubles returns R's -0.011085174770187219. This file pins both: the permutation values that plot_permutest passes to density() equal R's
# bit for bit for 17-digit inputs and for 15-digit inputs.
# The bit-for-bit match rests on rma.ls in R's order of arithmetic (default on macOS arm64, COMPATIBILITY.md); it needs that path (the default).
# Sensitivity seen while writing this file: R fed its own inputs after a %.17g text round trip (one ulp off in places) moves the scale panel by up
# to 3.5e-7, four times the sweep row's gap of 8.8e-8.
# Expected numbers: oracle_x_plot_permutest_ls_digits/*.txt, written by make-oracle.R in that folder (R 4.6.0 / metafor 5.3-4, 19 December 2026).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_x_plot_permutest_ls_digits.jl
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORC = joinpath(@__DIR__, "oracle_x_plot_permutest_ls_digits")
quiet(f) = with_logger(f, NullLogger())
include(joinpath(@__DIR__, "xfail_off_arm64_mac.jl"))   # strict expected failures off macOS arm64 (XFAIL-OFF-ARM64-MAC-22dec.md)
# Bit-for-bit equality with R holds on macOS arm64 only: R 4.6.1 on x86-64 Linux gives other permutation values for the same
# call (1e-11 relative in zval.perm, 1e-8 in zval.alpha.perm), and the port reaches R's bits only on the R-order path of rma.ls.
const XF_BITS = xf_list(["zb-17", "za-17", "all-17", "zb-15", "za-15", "all-15"])
rd(name) = parse.(Float64, readlines(joinpath(ORC, name)))

# BCG, log risk ratios of the first six trials (escalc("RR")), as R holds them (17 significant digits) and as the sweep's data file holds them (15)
const IN = Dict(
    17 => ([-0.88931133392020545, -1.5853886572014306, -1.3480731482996933, -1.4415511900213054, -0.21754732221129558, -0.78611558581886398],
           [0.32558476500396133, 0.19458112139814385, 0.41536796536796539, 0.020010031902247573, 0.051210172169630863, 0.0069056184559087574]),
    15 => ([-0.889311333920205, -1.58538865720143, -1.34807314829969, -1.44155119002131, -0.217547322211296, -0.786115585818864],
           [0.325584765003961, 0.194581121398144, 0.415367965367965, 0.0200100319022476, 0.0512101721696309, 0.00690561845590876]))
const ABLAT = Float64[44, 55, 42, 52, 13, 44]

# the "x" of every density() call in the trace, in call order
densx(tr) = [Float64.(c.args["x"]) for c in tr if c.fn == "density"]

@testset "plot_permutest, rma.ls: values passed to density() equal R's, inputs with $dg digits" for dg in (17, 15)
    yi, vi = IN[dg]
    u = quiet(() -> MP.rma_uni(yi, vi; scale="~ ablat", data=(yi=yi, vi=vi, ablat=ABLAT)))
    pm = quiet(() -> MP.permutest(u; exact=true))
    zb = rd("zval-perm-1-in$dg.txt"); za = rd("zval-alpha-perm-2-in$dg.txt"); qs = rd("QS-perm-in$dg.txt")
    @test length(za) == 360 && length(zb) == 64
    # R: plot(pmL6, alpha=2): the panels of the location intercept and of the scale coefficient of ablat
    dA = densx(quiet(() -> MP.plot_permutest(pm; draw=false, alpha=2)).trace)
    @test length(dA) == 2
    xf_test(XF_BITS, "zb-$dg", dA[1] == zb)
    xf_test(XF_BITS, "za-$dg", dA[2] == za)
    # R: plot(pmL6, QS=TRUE): the same two panels plus the omnibus QS panel
    dQ = densx(quiet(() -> MP.plot_permutest(pm; draw=false, QS=true)).trace)
    @test length(dQ) == 3
    xf_test(XF_BITS, "all-$dg", count(==(zb), dQ) == 1 && count(==(za), dQ) == 1 && count(==(qs), dQ) == 1)
end

@testset "the two inputs differ where the sweep row differs" begin
    # element 69 of the scale panel: R's doubles against the 15-digit inputs (the two numbers of the sweep row)
    @test rd("zval-alpha-perm-2-in17.txt")[69] == -0.011085174770187219
    @test rd("zval-alpha-perm-2-in15.txt")[69] == -0.011085087015048747
end
