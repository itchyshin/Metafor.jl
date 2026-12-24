# SPDX-License-Identifier: GPL-2.0-only
# The bandwidth of density(): R's bw.nrd0(), bit for bit (22 December 2026).
# Before this file the port's bandwidth differed from R's in the last bit for 2 of 14 samples on macOS arm64, so the x grid of
# the density differed there. bw.nrd0(x) is 0.9 * min(sd(x), IQR(x) / 1.34) * length(x)^(-0.2): the port took the standard
# deviation from Julia's pairwise sums and the power from Julia's own `^`, where R uses the loop of cov.c and the C library's pow().
# Oracle: oracle_density_bw/oracle.tsv, written by make-oracle.R in that folder (R 4.6.0 on macOS arm64; inputs are integers over
# a power of two, results in hexadecimal). R's sd() adds in C's long double, which is a double on arm64 macOS and has 64 bits of
# significand on x86, so R itself is not the same everywhere: R 4.6.1 on x86-64 Linux (oracle-linux-x86_64.tsv, same script)
# differs from R on arm64 macOS in 11 of the 120 bandwidths, by up to 37 units in the last place. The port follows R's long
# double on each (`_plot_r_sd`): bit for bit against the macOS oracle on arm64 macOS and against the Linux oracle on x86-64
# Linux (110 of 120 there before). On a platform that was not measured the comparison is with the macOS oracle to 64 units
# in the last place, the size of R's own platform difference.
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_density_bw_r.jl
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ARM64_MAC_BW = Sys.isapple() && Sys.ARCH === :aarch64
const LINUX_X64_BW = Sys.islinux() && Sys.ARCH === :x86_64
rows = [split(l, '\t') for l in readlines(joinpath(@__DIR__, "oracle_density_bw", LINUX_X64_BW ? "oracle-linux-x86_64.tsv" : "oracle.tsv")) if !startswith(l, "#") && !startswith(l, "id\t")]
same(a, b) = (ARM64_MAC_BW || LINUX_X64_BW) ? a === b : abs(a - b) <= 64 * eps(abs(b))

@testset "bw.nrd0 and the bandwidth of density() equal R's" begin
    @test length(rows) == 120
    nbw = 0; nd1 = 0; nd2 = 0
    for r in rows
        sc = parse(Float64, r[2]); x = parse.(Int, split(r[3])) ./ sc
        bw = parse(Float64, r[4]); dbw = parse(Float64, r[5])
        @test bw === dbw                                      # R: density(x)$bw is bw.nrd0(x)
        nbw += same(MP._plot_bw_nrd0(x), bw)
        nd1 += same(MP.r_density(x).bw, dbw)
        nd2 += same(MP._plot_density(x).x[1], minimum(x) - 3 * dbw)   # the grid of the preddist density starts at min(x) - 3 bw
    end
    @info "bandwidth equal to R" bw_nrd0=nbw r_density=nd1 preddist_density=nd2 of=120
    @test nbw == 120
    @test nd1 == 120
    @test nd2 == 120
end
