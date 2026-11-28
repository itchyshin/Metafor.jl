# SPDX-License-Identifier: GPL-2.0-or-later
#
# Port of the parts of R's random number generator used by metafor's permutest(): the default
# "Mersenne-Twister" generator with R's set.seed() scrambling (src/main/RNG.c), unif_rand(), and the
# default "Rejection" sampling of R >= 3.6.0 (R_unif_index() and do_sample() in src/main/random.c).
# R is GPL-2 | GPL-3; this file is GPL-2.0-or-later. Mersenne-Twister by M. Matsumoto and T. Nishimura.

"""
    W4RRNG

R's RNG for `permutest()`: `set_seed(s)`, `unif_rand()`, `runif(n)`, `sample_replace(x, n)`,
`sample_perm(n)` (0-based), `seed_draw()` (= `as.integer(runif(1)*2e9)`). The state is global, like R's
`.Random.seed`; unseeded use seeds from the clock (not reproducible, as in R).
"""
module W4RRNG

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

end # module
