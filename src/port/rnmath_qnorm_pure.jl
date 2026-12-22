# SPDX-License-Identifier: GPL-2.0-only (this translation; the original is GPL-2.0-or-later, see below)
#
# R's qnorm(p) for 0 < p < 1 (lower tail, mean 0, sd 1, not on the log scale) in Julia, so that selmodel's R-order path does
# not need an installed R. Included by sel_rorder.jl; used by `_selr_qnorm` when R's libR.dylib is not found. When the
# library is found it is still the one that is called.
#
# Credits and sources
#   * R 4.6.0, src/nmath/qnorm.c (qnorm5), Copyright (C) 1998 Ross Ihaka, 2000-2023 The R Core Team; GPL-2.0-or-later.
#   * The algorithm is AS 241: Wichura, M. J. (1988), The percentage points of the normal distribution, Applied
#     Statistics 37, 477-484 (routine PPND16).
#
# Target of bitwise agreement: Rf_qnorm5 of libR.dylib of arm64 R 4.6.0. Its compiler contracts a * b + c inside one C
# expression into one fused multiply-add; read from the disassembly of that function, every step of the two Horner
# polynomials of each branch and `0.180625 - q * q` are fused, and nothing else is. `fma` is written exactly there; no
# @fastmath, @simd or muladd. log() is the system libm's, as in R.
# Not covered: r = sqrt(-log(min(p, 1 - p))) > 27 (p below 2.3e-317, never a step of a selection model): `nothing`.
# Measured agreement: src/port/PROVENANCE-rlapack-pure.md.
function _selr_qnorm_pure(p::Float64)
    (0.0 < p < 1.0) || return nothing
    q = p - 0.5
    if abs(q) <= 0.425                      # 0.075 <= p <= 0.925
        r = fma(-q, q, 0.180625)
        num = fma(r, 2509.0809287301226727, 33430.575583588128105)
        num = fma(num, r, 67265.770927008700853)
        num = fma(num, r, 45921.953931549871457)
        num = fma(num, r, 13731.693765509461125)
        num = fma(num, r, 1971.5909503065514427)
        num = fma(num, r, 133.14166789178437745)
        num = fma(num, r, 3.387132872796366608)
        den = fma(r, 5226.495278852854561, 28729.085735721942674)
        den = fma(den, r, 39307.89580009271061)
        den = fma(den, r, 21213.794301586595867)
        den = fma(den, r, 5394.1960214247511077)
        den = fma(den, r, 687.1870074920579083)
        den = fma(den, r, 42.313330701600911252)
        den = fma(den, r, 1.0)
        return (q * num) / den
    end
    lp = SelROrder.llog(q > 0 ? (0.5 - p + 0.5) : p)
    r = sqrt(-lp)
    if r <= 5.0
        r += -1.6
        num = fma(r, 7.7454501427834140764e-4, 0.0227238449892691845833)
        num = fma(num, r, 0.24178072517745061177)
        num = fma(num, r, 1.27045825245236838258)
        num = fma(num, r, 3.64784832476320460504)
        num = fma(num, r, 5.7694972214606914055)
        num = fma(num, r, 4.6303378461565452959)
        num = fma(num, r, 1.42343711074968357734)
        den = fma(r, 1.05075007164441684324e-9, 5.475938084995344946e-4)
        den = fma(den, r, 0.0151986665636164571966)
        den = fma(den, r, 0.14810397642748007459)
        den = fma(den, r, 0.68976733498510000455)
        den = fma(den, r, 1.6763848301838038494)
        den = fma(den, r, 2.05319162663775882187)
        den = fma(den, r, 1.0)
        val = num / den
    elseif r <= 27.0
        r += -5.0
        num = fma(r, 2.01033439929228813265e-7, 2.71155556874348757815e-5)
        num = fma(num, r, 0.0012426609473880784386)
        num = fma(num, r, 0.026532189526576123093)
        num = fma(num, r, 0.29656057182850489123)
        num = fma(num, r, 1.7848265399172913358)
        num = fma(num, r, 5.4637849111641143699)
        num = fma(num, r, 6.6579046435011037772)
        den = fma(r, 2.04426310338993978564e-15, 1.4215117583164458887e-7)
        den = fma(den, r, 1.8463183175100546818e-5)
        den = fma(den, r, 7.868691311456132591e-4)
        den = fma(den, r, 0.0148753612908506148525)
        den = fma(den, r, 0.13692988092273580531)
        den = fma(den, r, 0.59983220655588793769)
        den = fma(den, r, 1.0)
        val = num / den
    else
        return nothing
    end
    return q < 0.0 ? -val : val
end
