# SPDX-License-Identifier: GPL-2.0-only
# escalc(): NA (missing) and NaN in one argument at a time, every measure with k = 3 (R 4.6.0, metafor 5.3-4).
#
# R recodes (yi, vi) to NA only where an input is a true NaN; escalc("COR", ri = .5, ni = NaN) is NA but ni = NA gives yi = .5 (vi NA).
# The port carries R's NA payload and does the same. Each line of escalc_na_nan22_r.tsv: measure, case, arguments, R's yi and vi
# (NA, NaN, Inf or a hexadecimal double). The pattern of NA / NaN / finite entries must be R's for every measure; the values are compared
# exactly except for the measures whose last bit depends on the platform's libm (asin, qnorm, gamma functions, the tetrachoric
# root), where they are compared to 1e-12; off macOS arm64, where R's values come from, that holds for every measure (log() differs in the last bit).
using Test, Logging
using Metafor

const _LIBM = Set(["AS", "PAS", "PBIT", "RTET", "SMCC", "SMCR", "SMCRH", "SMD", "SMD1", "SMD1H", "SMDH", "UCOR"])
_etok(v) = ismissing(v) ? "NA" : isnan(v) ? ((reinterpret(UInt64, Float64(v)) & 0xFFFFFFFF) == 1954 ? "NA" : "NaN") :
           isinf(v) ? (v > 0 ? "Inf" : "-Inf") : "N"
_rtok(s) = s in ("NA", "NaN", "Inf", "-Inf") ? s : "N"
_rval(s) = s in ("NA", "NaN") ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

@testset "escalc: NA and NaN in one argument, every measure" begin
    lines = readlines(joinpath(@__DIR__, "escalc_na_nan22_r.tsv"))
    @test length(lines) > 500
    for l in lines
        f = split(l, '\t'); m = String(f[1])
        args = Dict{Symbol,Any}()
        for x in f[3:(end - 1)]
            n, v = split(x, '='); args[Symbol(n)] = [s == "NA" ? missing : parse(Float64, s) for s in split(v, ',')]
        end
        ry, rv = split(f[end], ' ')
        e = with_logger(NullLogger()) do; escalc(m; args...); end
        ryv = split(ry, ','); rvv = split(rv, ',')
        @test _etok.(e.yi) == _rtok.(ryv)
        @test _etok.(e.vi) == _rtok.(rvv)
        for (a, s) in ((e.yi, ryv), (e.vi, rvv)), i in eachindex(s)
            (s[i] in ("NA", "NaN", "Inf", "-Inf")) && continue
            if m in _LIBM || !(Sys.isapple() && Sys.ARCH === :aarch64)
                @test isapprox(a[i], _rval(s[i]); rtol=1e-12)
            else
                @test a[i] == _rval(s[i])
            end
        end
    end
end
