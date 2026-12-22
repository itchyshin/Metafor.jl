# SPDX-License-Identifier: GPL-2.0-only
# escalc(measure = "R2F" / "ZR2F") against R on bit-identical inputs (22 December 2026).
# Before this file the sampling variance was up to 1.5e-10 (relative) from R. Cause: the variance is the difference of
# two moments of a density on 10^5 points, and the port took that density (R's df(x, df1, df2, ncp), nmath dnf / dnbeta)
# from Distributions' logpdf of the beta and Poisson distributions, which is about 1e-13 from R's dbeta() and
# dpois_raw(); the difference of the two moments magnifies that. On arm64 macOS the port now uses translations of R's
# own routines (RNmath: bd0, dbinom_raw, lbeta, dbeta, dnbeta, dnf) and adds in R's order (sum() runs from the first element).
# Oracle: oracle_escalc_r2f/oracle.tsv, written by make-oracle.R in that folder (R 4.6.0, metafor 5.3-4, macOS arm64;
# inputs are integers, results in hexadecimal).
# Bit for bit on macOS arm64, where R's compiled code and the port fuse the same products and sums.
# R itself is not the same on every platform here: R's dnbeta() and sum() add in C's long double, which is a double
# on arm64 macOS and has 64 bits of significand on x86. R 4.6.1 on x86-64 Linux (oracle-linux-x86_64.tsv, same script)
# is up to 1.1e-13 from R on arm64 macOS in df(), 1.0e-13 in dbeta(log = TRUE), and 4.2e-11 in the R2F variance (all
# 40 rows differ). On x86-64 Linux the port is compared with R on x86-64 Linux: the outcomes, the Fisher z values and
# dbeta()/lbeta() bit for bit; the variance to 1e-11 (measured 1.3e-12; there escalc keeps the earlier computation,
# because the translation in doubles is 4.2e-11 from R on that platform, and R's long double sums are not
# reproduced); the translation of df() in doubles to 5e-13 (measured 1.1e-13). On a platform that was not measured
# the comparison is with the macOS numbers to the size of R's own platform difference (density 1e-12, variance 1e-9).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_escalc_r2f_r.jl
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const R2F_ARM64_MAC = Sys.isapple() && Sys.ARCH === :aarch64
const R2F_LINUX_X64 = Sys.islinux() && Sys.ARCH === :x86_64
const R2F_SUFFIX = R2F_LINUX_X64 ? "-linux-x86_64" : ""
const R2F_ROWS = Dict{Tuple{String,String},Vector{String}}()
for l in readlines(joinpath(@__DIR__, "oracle_escalc_r2f", "oracle$R2F_SUFFIX.tsv"))
    startswith(l, "#") && continue
    f = split(l, '\t')
    R2F_ROWS[(String(f[1]), String(f[2]))] = String.(split(strip(f[3])))
end
hexs(k1, k2) = parse.(Float64, R2F_ROWS[(k1, k2)])
ints(k) = parse.(Int, R2F_ROWS[("in", k)])
nsame(a, b) = count(i -> a[i] === b[i], eachindex(b))
relgap(a, b) = maximum(abs.(a .- b) ./ abs.(b))

@testset "R's df(x, df1, df2, ncp), dbeta(log = TRUE) and lbeta" begin
    N = MP.RNmath
    r2 = ints("r2") ./ 1000; mi = Float64.(ints("mi")); ni = Float64.(ints("ni")); idx = ints("idx")
    R2s = MP._plot_seq(0.0001, 0.9999, 10^5)
    tot = 0; eq = 0; worst = 0.0
    for i in eachindex(r2)
        want = hexs("dnf", string(i))
        Fval = (ni[i] - mi[i] - 1) / mi[i] * r2[i] / (1 - r2[i])
        got = [N._dnf(Fval, mi[i], ni[i] - mi[i] - 1, (mi[i] + ni[i] - mi[i]) * R2s[j] / (1 - R2s[j])) for j in idx]
        tot += length(want); eq += nsame(got, want)
        worst = max(worst, maximum(abs(got[j] - want[j]) / max(abs(want[j]), floatmin()) for j in eachindex(want) if want[j] != got[j]; init=0.0))
    end
    @info "dnf" points=tot bitwise_equal=eq largest_relative_gap=worst
    @test tot == 1000
    R2F_ARM64_MAC ? (@test eq == tot) : (@test worst <= (R2F_LINUX_X64 ? 5e-13 : 1e-12))
    ab = hexs("in", "ab"); xs = [1, 13, 250, 500, 801, 999] ./ 1000
    tot = 0; eq = 0; worst = 0.0
    for j in 1:(length(ab) ÷ 2)
        a = ab[2j - 1]; b = ab[2j]
        want = hexs("dbeta", string(j))
        got = vcat([N._dbeta_log(x, a, b) for x in xs], N._lbeta(a, b))
        tot += length(want); eq += nsame(got, want); worst = max(worst, relgap(got, want))
    end
    @info "dbeta, lbeta" values=tot bitwise_equal=eq largest_relative_gap=worst
    (R2F_ARM64_MAC || R2F_LINUX_X64) ? (@test eq == tot) : (@test worst <= 1e-12)
end

@testset "escalc R2F and ZR2F equal R" begin
    r2 = ints("r2") ./ 1000; mi = ints("mi"); ni = ints("ni")
    for m in ("R2F", "ZR2F")
        e = MP.escalc(m; r2i=r2, mi=mi, ni=ni)
        yi = Float64.(e.yi); vi = Float64.(e.vi)
        wy = hexs("escalc", m * ".yi"); wv = hexs("escalc", m * ".vi")
        @info m rows=length(wv) yi_bitwise=nsame(yi, wy) vi_bitwise=nsame(vi, wv) vi_largest_relative_gap=relgap(vi, wv) yi_largest_relative_gap=relgap(yi, wy)
        if R2F_ARM64_MAC
            @test yi == wy
            @test vi == wv
        elseif R2F_LINUX_X64
            @test yi == wy
            @test relgap(vi, wv) <= 1e-11
        else
            @test relgap(yi, wy) <= 4 * eps()
            @test relgap(vi, wv) <= 1e-9
        end
    end
end

# R's transf.rtoz() is atanh(); the port computed 1/2 * log((1 + r) / (1 - r)), which differs in the last bit for part
# of the values (oracle-rtoz.tsv, make-oracle-rtoz.R). All Fisher z outcomes of escalc() share the helper.
@testset "Fisher z outcomes: atanh as R's transf.rtoz" begin
    rows = Dict{Tuple{String,String},Vector{String}}()
    for l in readlines(joinpath(@__DIR__, "oracle_escalc_r2f", "oracle-rtoz$R2F_SUFFIX.tsv"))
        startswith(l, "#") && continue
        f = split(l, '\t'); rows[(String(f[1]), String(f[2]))] = String.(split(strip(f[3])))
    end
    I(k) = parse.(Int, rows[("in", k)]); H(k) = parse.(Float64, rows[("escalc", k)])
    e = MP.escalc("ZCOR"; ri=I("ri") ./ 1000, ni=I("ni"))
    @info "ZCOR" rows=length(H("ZCOR.yi")) yi_bitwise=nsame(Float64.(e.yi), H("ZCOR.yi")) vi_bitwise=nsame(Float64.(e.vi), H("ZCOR.vi"))
    (R2F_ARM64_MAC || R2F_LINUX_X64) ? (@test Float64.(e.yi) == H("ZCOR.yi")) : (@test relgap(Float64.(e.yi), H("ZCOR.yi")) <= 4 * eps())
    @test Float64.(e.vi) == H("ZCOR.vi")
    e = MP.escalc("ZR2"; r2i=I("r2") ./ 1000, mi=I("mi"), ni=I("n2"))
    @info "ZR2" rows=length(H("ZR2.yi")) yi_bitwise=nsame(Float64.(e.yi), H("ZR2.yi")) vi_bitwise=nsame(Float64.(e.vi), H("ZR2.vi"))
    (R2F_ARM64_MAC || R2F_LINUX_X64) ? (@test Float64.(e.yi) == H("ZR2.yi")) : (@test relgap(Float64.(e.yi), H("ZR2.yi")) <= 4 * eps())
    @test Float64.(e.vi) == H("ZR2.vi")
end
