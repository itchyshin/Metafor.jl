# SPDX-License-Identifier: GPL-2.0-only
#
# Translation of the parts of R's random number generator used by metafor's permutest(): the default
# "Mersenne-Twister" generator with R's set.seed() scrambling (src/main/RNG.c), unif_rand(), and the
# default "Rejection" sampling of R >= 3.6.0 (R_unif_index() and do_sample() in src/main/random.c).
# R is GPL-2 | GPL-3; this file carries the package label GPL-2.0-only. Mersenne-Twister by M. Matsumoto and T. Nishimura.
# Fact check (2026-12-02): R's RNG.c carries only a copyright line of Matsumoto and Nishimura and a request to email and cite
# them; it is not a BSD-style licence text, and no such claim is made here. The terms of that code are as R ships it
# (R is GPL-2 | GPL-3); nothing more is claimed.

"""
    RRngCore

R's RNG for `permutest()`, `gosh()` and `qqnorm()`: `set_seed(s)`, `unif_rand()`, `runif(n)`, `sample_replace(x, n)`,
`sample_perm(n)` (0-based), `sample_noreplace(n, size)`, `sample_prob_replace(prob, size)`, `rnorm(n)`, `qnorm(p)`,
`seed_draw()` (= `as.integer(runif(1)*2e9)`). The state is global, like R's
`.Random.seed`; unseeded use seeds from the clock (not reproducible, as in R).
"""
module RRngCore

const N = 624
const M = 397
const MATRIX_A = 0x9908b0df
const UPPER = 0x80000000
const LOWER = 0x7fffffff
const I2_32M1 = 2.328306437080797e-10

mutable struct RState
    mt::Vector{UInt32}
    mti::Int
    seeded::Bool
end
const S = RState(zeros(UInt32, N), N + 1, false)

function set_seed(seed::Integer)
    s = UInt32(mod(Int64(seed), 2^32))
    for _ in 1:50
        s = 0x00010dcd * s + 0x00000001        # 69069 * s + 1 (mod 2^32)
    end
    w = Vector{UInt32}(undef, N + 1)
    for j in 1:N+1
        s = 0x00010dcd * s + 0x00000001
        w[j] = s
    end
    S.mt = w[2:end]; S.mti = N; S.seeded = true
    nothing
end

function _sgenrand(seed::UInt32)
    for i in 1:N
        S.mt[i] = seed & 0xffff0000
        seed = 0x00010dcd * seed + 0x00000001
        S.mt[i] |= (seed & 0xffff0000) >> 16
        seed = 0x00010dcd * seed + 0x00000001
    end
    S.mti = N
end

function _genrand()
    S.seeded || set_seed(Int64(round(time() * 1e6)) % 2^32)
    mt = S.mt
    if S.mti >= N
        S.mti == N + 1 && _sgenrand(UInt32(4357))
        mag(y) = (y & 0x00000001) != 0 ? MATRIX_A : 0x00000000
        for kk in 1:N-M
            y = (mt[kk] & UPPER) | (mt[kk+1] & LOWER)
            mt[kk] = mt[kk+M] ⊻ (y >> 1) ⊻ mag(y)
        end
        for kk in N-M+1:N-1
            y = (mt[kk] & UPPER) | (mt[kk+1] & LOWER)
            mt[kk] = mt[kk+(M-N)] ⊻ (y >> 1) ⊻ mag(y)
        end
        y = (mt[N] & UPPER) | (mt[1] & LOWER)
        mt[N] = mt[M] ⊻ (y >> 1) ⊻ mag(y)
        S.mti = 0
    end
    y = mt[S.mti+1]
    S.mti += 1
    y ⊻= y >> 11
    y ⊻= (y << 7) & 0x9d2c5680
    y ⊻= (y << 15) & 0xefc60000
    y ⊻= y >> 18
    Float64(y) * 2.3283064365386963e-10
end

function unif_rand()
    v = _genrand()
    v <= 0.0 && return 0.5 * I2_32M1
    1.0 - v <= 0.0 && return 1.0 - 0.5 * I2_32M1
    v
end
runif(n::Integer=1) = [unif_rand() for _ in 1:n]

function _rbits(bits::Int)
    v = Int64(0)
    n = 0
    while n <= bits
        v1 = Int64(floor(unif_rand() * 65536))
        v = 65536 * v + v1
        n += 16
    end
    Float64(v & ((Int64(1) << bits) - 1))
end

"R: R_unif_index(dn), sample.kind = \"Rejection\"."
function unif_index(dn::Real)
    dn <= 0 && return 0.0
    bits = Int(ceil(log2(dn)))
    while true
        dv = _rbits(bits)
        dn > dv && return dv
    end
end

sample_replace(x::AbstractVector, size::Integer) = [x[Int(unif_index(length(x))) + 1] for _ in 1:size]

"R: sample(n), 0-based."
function sample_perm(n::Integer)
    x = collect(0:n-1); out = Int[]; m = n
    for _ in 1:n
        j = Int(unif_index(m)) + 1
        push!(out, x[j])
        x[j] = x[m]; m -= 1
    end
    out
end

seed_draw() = Int(trunc(unif_rand() * 2e9))

"R: sample.int(n, size) without replacement and without `prob` (n <= 1e7), 1-based."
function sample_noreplace(n::Integer, size::Integer)
    size > n && throw(ArgumentError("cannot take a sample larger than the population when 'replace = FALSE'"))
    x = collect(0:n-1); out = Vector{Int}(undef, size); m = n
    for i in 1:size
        j = Int(unif_index(m)) + 1
        out[i] = x[j] + 1
        x[j] = x[m]; m -= 1
    end
    out
end

"R: revsort(a, ib, n) from src/main/sort.c (heapsort into descending order, `ib` sorted alongside)."
function _revsort!(a::Vector{Float64}, ib::Vector{Int})
    n = length(a)
    n <= 1 && return nothing
    l = (n >> 1) + 1; ir = n
    while true
        if l > 1
            l -= 1
            ra = a[l]; ii = ib[l]
        else
            ra = a[ir]; ii = ib[ir]
            a[ir] = a[1]; ib[ir] = ib[1]
            ir -= 1
            if ir == 1
                a[1] = ra; ib[1] = ii
                return nothing
            end
        end
        i = l; j = l << 1
        while j <= ir
            j < ir && a[j] > a[j+1] && (j += 1)
            if ra > a[j]
                a[i] = a[j]; ib[i] = ib[j]
                i = j; j += j
            else
                j = ir + 1
            end
        end
        a[i] = ra; ib[i] = ii
    end
end

"""
R: sample.int(length(prob), size, replace = TRUE, prob = prob), 1-based: FixupProb() and ProbSampleReplace() of
src/main/random.c (Walker's alias method, used by R only when more than 200 probabilities exceed 0.1 / n, is not
translated).
"""
function sample_prob_replace(prob::AbstractVector{<:Real}, size::Integer)
    n = length(prob)
    p = Float64.(prob)
    all(isfinite, p) || throw(ArgumentError("NA in probability vector"))
    any(<(0), p) && throw(ArgumentError("negative probability"))
    s = sum(v for v in p if v > 0; init=0.0)
    s == 0 && throw(ArgumentError("too few positive probabilities"))
    p ./= s
    count(v -> n * v > 0.1, p) > 200 && error("sample_prob_replace: Walker's alias method is not translated")
    perm = collect(1:n)
    _revsort!(p, perm)
    for i in 2:n
        p[i] += p[i-1]
    end
    out = Vector{Int}(undef, size)
    for i in 1:size
        rU = unif_rand()
        j = 1
        while j < n && !(rU <= p[j])
            j += 1
        end
        out[i] = perm[j]
    end
    out
end

# ------------------------------------------------------------------------------------------------ normal deviates
# R's qnorm5(p, 0, 1, lower = TRUE, log = FALSE) for 0 < p < 1 (src/nmath/qnorm.c: Wichura's algorithm AS 241) and
# norm_rand() for the default normal.kind = "Inversion" (src/nmath/snorm.c). The Horner steps are fused multiply-adds
# on arm64, where R's C compiler contracts a * b + c, and the logarithm is the platform's C library one, so that the
# deviates agree with R's bit for bit there.
const _LIBM = Sys.isapple() ? "/usr/lib/libSystem.B.dylib" : Sys.islinux() ? "libm.so.6" : ""
_clog(x::Float64) = isempty(_LIBM) ? log(x) : ccall((:log, _LIBM), Float64, (Float64,), x)
const _FMA = Sys.ARCH === :aarch64
@inline _ma(a::Float64, b::Float64, c::Float64) = _FMA ? fma(a, b, c) : a * b + c
@inline function _horner(r::Float64, c::NTuple{8,Float64})
    v = c[1]
    for i in 2:8
        v = _ma(v, r, c[i])
    end
    v
end

const _QN_A = (2509.0809287301226727, 33430.575583588128105, 67265.770927008700853, 45921.953931549871457,
               13731.693765509461125, 1971.5909503065514427, 133.14166789178437745, 3.387132872796366608)
const _QN_B = (5226.495278852854561, 28729.085735721942674, 39307.89580009271061, 21213.794301586595867,
               5394.1960214247511077, 687.1870074920579083, 42.313330701600911252, 1.0)
const _QN_C = (7.7454501427834140764e-4, 0.0227238449892691845833, 0.24178072517745061177, 1.27045825245236838258,
               3.64784832476320460504, 5.7694972214606914055, 4.6303378461565452959, 1.42343711074968357734)
const _QN_D = (1.05075007164441684324e-9, 5.475938084995344946e-4, 0.0151986665636164571966, 0.14810397642748007459,
               0.68976733498510000455, 1.6763848301838038494, 2.05319162663775882187, 1.0)
const _QN_E = (2.01033439929228813265e-7, 2.71155556874348757815e-5, 0.0012426609473880784386, 0.026532189526576123093,
               0.29656057182850489123, 1.7848265399172913358, 5.4637849111641143699, 6.6579046435011037772)
const _QN_F = (2.04426310338993978564e-15, 1.4215117583164458887e-7, 1.8463183175100546818e-5, 7.868691311456132591e-4,
               0.0148753612908506148525, 0.13692988092273580531, 0.59983220655588793769, 1.0)

"R: qnorm(p) for a probability strictly between 0 and 1 (0 and 1 give -Inf and Inf)."
function qnorm(p::Float64)
    isnan(p) && return NaN
    (p < 0 || p > 1) && return NaN
    p == 0 && return -Inf
    p == 1 && return Inf
    q = p - 0.5
    if abs(q) <= 0.425
        r = _ma(-q, q, 0.180625)
        return q * _horner(r, _QN_A) / _horner(r, _QN_B)
    end
    r = sqrt(-_clog(q > 0 ? 1 - p : p))
    val = if r <= 5.0
        r += -1.6
        _horner(r, _QN_C) / _horner(r, _QN_D)
    elseif r >= 816
        r * 1.414213562373095048801688724209698079
    else
        r += -5.0
        _horner(r, _QN_E) / _horner(r, _QN_F)
    end
    q < 0.0 ? -val : val
end

"R: norm_rand() (inversion: two uniform draws per deviate)."
function norm_rand()
    u = unif_rand()
    u = trunc(134217728 * u) + unif_rand()
    qnorm(u / 134217728)
end

"R: rnorm(n)."
rnorm(n::Integer=1) = [norm_rand() for _ in 1:n]

end # module
