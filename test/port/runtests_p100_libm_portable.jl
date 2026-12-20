# RNmath (src/port/rmath_nmath.jl) calls the system libm for exp, log, log1p, expm1, pow and lgamma.  Off macOS it named "libm",
# which glibc Linux cannot load (libm.so is a linker script there: "invalid ELF header"), so every caller of RNmath.qchisq failed on
# Ubuntu (9 test files on Totoro, 20 Dec 2026).  This file checks that the library name loads and that each wrapper returns a value
# on any platform, and that macOS still uses libSystem (its results are unchanged; runtests_rmath_qgamma.jl holds the bit-level check).
using Test
using Libdl
isdefined(Main, :Metafor) || @eval using Metafor
const RN = Main.Metafor.RNmath

@testset "RNmath libm is loadable on this platform" begin
    Sys.isapple() && @test RN._LIBM == "libSystem.B.dylib"
    Sys.islinux() && @test RN._LIBM == "libm.so.6"
    h = Libdl.dlopen(RN._LIBM; throw_error=false)
    @test h !== nothing
    for s in (:exp, :log, :log1p, :expm1, :pow, :lgamma)
        @test Libdl.dlsym(h, s; throw_error=false) !== nothing
    end
    # each wrapper against Julia's own function (the system libm may differ in the last bit, so 4 ulp)
    near(a, b) = abs(a - b) <= 4 * eps(abs(b))
    @test near(RN._exp(1.3), exp(1.3))
    @test near(RN._log(7.25), log(7.25))
    @test near(RN._log1p(1e-9), log1p(1e-9))
    @test near(RN._expm1(1e-9), expm1(1e-9))
    @test near(RN._pow(2.5, 3.5), 2.5^3.5)
    @test near(RN._lgamma(4.5), log(11.631728396567448))   # Γ(4.5)
    # the public entry point the confint refits use
    q = RN.qchisq(0.95, 1.0)
    @test abs(q - 3.841458820694124) <= 1e-12 * q
end
