# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, round 2: small translations of R base/stats/grDevices functions that metafor's plots call and whose
# values appear in the recorded graphics calls: hist.default (breaks, counts, density), density.default
# (bw.nrd0, binned estimate by FFT on 512 points, approx), colour helpers (rgb, colorRamp, colorRampPalette),
# fmtx() with R's drop0trailing rule, R's approx(), and recorder methods `hist!` and `density!`.
# R sources: R 4.6.0 graphics::hist.default, stats::density.default, bw.nrd0, grDevices::colorRamp (GPL-2+, R Core Team).
# Included after plot_trace.jl (needs `Recorder`).

# ----------------------------------------------------------------------------- statistics helpers

# R: quantile(x, p) with type 7, transcribed from stats::quantile.default of R 4.6 (fuzz = 0 for type 7;
# qs[i] <- (1 - h) * qs[i] + h * x[hi[i]]). Statistics.quantile is not used: it interpolates as a + h * (b - a),
# which differs from R by up to ~70 ulp on simulated inputs (test/port/runtests_basefn_r.jl).
function _plot_quantile7(x::AbstractVector, p::Real)
    s = sort(collect(Float64, x)); n = length(s)
    index = 1 + (n - 1) * p
    lo = floor(Int, index); hi = ceil(Int, index)
    qs = s[lo]
    (index > lo && s[hi] != qs) || return qs
    h = index - lo
    (1 - h) * qs + h * s[hi]
end

# The significand of C's `long double`, in which R's cov.c adds: 53 bits on arm64 macOS (a double), 64 on x86 (x87
# extended), 113 otherwise (arm64 Linux). Measured against R on arm64 macOS and on x86-64 Linux only.
const _R_LDOUBLE_BITS = Sys.isapple() && Sys.ARCH === :aarch64 ? 53 : Sys.ARCH in (:x86_64, :i686) ? 64 : 113
# R: sd(x), that is sqrt(var(x)) with cov.c: the mean in long double, refined by a second pass and stored as a
# double; then the deviations, their products and the sum in long double. With 53 bits this is `_r_sd`
# (rma_glmm.jl); otherwise the long double additions are done with BigFloat at that precision, which rounds each
# operation as the hardware does.
function _plot_r_sd(x::Vector{Float64})
    _R_LDOUBLE_BITS == 53 && return _r_sd(x)
    n = length(x)
    v = setprecision(BigFloat, _R_LDOUBLE_BITS) do
        s = BigFloat(0)
        for z in x
            s += z
        end
        tmp = s / n
        if isfinite(Float64(tmp))
            s = BigFloat(0)
            for z in x
                s += z - tmp
            end
            tmp = tmp + s / n
        end
        xm = BigFloat(Float64(tmp))      # stored as a double, used as a long double
        s = BigFloat(0)
        for z in x
            d = z - xm
            s += d * d
        end
        Float64(s / (n - 1))
    end
    return sqrt(v)
end

# R: bw.nrd0(x)
# sd() is R's loop (cov.c: a mean refined by a second pass, then the squared deviations added in order; `_plot_r_sd`)
# and the power is the C library's pow(), as R's `^`: Julia's std() adds in pairs and Julia's `^` is its
# own routine, and each differs from R in the last bit for part of the samples (test/port/runtests_density_bw_r.jl).
function _plot_bw_nrd0(x::AbstractVector)
    length(x) < 2 && throw(ErrorException("need at least 2 data points"))
    xf = collect(Float64, x)
    hi = _plot_r_sd(xf)
    lo = min(hi, (_plot_quantile7(xf, 0.75) - _plot_quantile7(xf, 0.25)) / 1.34)
    if lo == 0
        lo = hi
        lo == 0 && (lo = abs(xf[1]))
        lo == 0 && (lo = 1.0)
    end
    n = Float64(length(xf))
    0.9 * lo * (_clibm_ok() ? ccall((:pow, _CLIBM), Float64, (Float64, Float64), n, -0.2) : n^(-0.2))
end

# ----------------------------------------------------------------------------- hist.default

"""
    r_hist(x; breaks="Sturges") -> NamedTuple(breaks, counts, density, mids)

R's `hist(x, breaks = breaks, plot = FALSE)` (graphics::hist.default of R 4.6, `include.lowest`, `right`, `fuzz = 1e-7`).
`breaks` is "Sturges", a single number (passed to `pretty(range(x), n, min.n = 1)`) or a vector of break points.
"""
function r_hist(x0::AbstractVector; breaks="Sturges")
    x = Float64[v for v in x0 if !ismissing(v) && isfinite(v)]
    n = length(x)
    local brk::Vector{Float64}
    use_br = false
    if breaks isa AbstractVector && length(breaks) > 1
        brk = sort(collect(Float64, breaks)); use_br = true
    else
        nb = breaks
        if breaks isa AbstractString
            lowercase(breaks) == "sturges" || throw(ArgumentError("only breaks = \"Sturges\" is supported for a character value; use a number or a vector of breaks"))
            nb = ceil(log2(n) + 1)
        elseif breaks isa AbstractVector
            nb = breaks[1]
        end
        (isfinite(nb) && nb >= 1) || throw(ArgumentError("invalid number of 'breaks'"))
        brk = _r_pretty(minimum(x), maximum(x); n=Int(nb), min_n=1)
        length(brk) <= 1 && throw(ErrorException("hist.default: pretty() error"))
    end
    nB = length(brk)
    h = diff(brk)
    (!use_br && any(h .<= 0)) && throw(ErrorException("'breaks' are not strictly increasing"))
    diddle = 1e-7 * (nB > 5 ? median(h) : nB <= 3 ? (maximum(x) - minimum(x)) : minimum(h[h .> 0]))
    fuzz = vcat(-diddle, fill(diddle, nB - 1))
    fb = brk .+ fuzz
    counts = zeros(Int, nB - 1)
    for xi in x
        lo = 1; hi = nB
        if fb[lo] <= xi && (xi < fb[hi] || xi == fb[hi])
            while hi - lo >= 2
                nw = (hi + lo) ÷ 2
                if xi > fb[nw]
                    lo = nw
                else
                    hi = nw
                end
            end
            counts[lo] += 1
        end
    end
    sum(counts) < n && throw(ErrorException("some 'x' not counted; maybe 'breaks' do not span range of 'x'"))
    dens = counts ./ (n .* h)
    mids = 0.5 .* (brk[2:end] .+ brk[1:end-1])
    (breaks=brk, counts=counts, density=dens, mids=mids)
end

# ----------------------------------------------------------------------------- FFT (radix 2; length(y) = 2 * 512)

function _plot_fft(z::Vector{ComplexF64}; inverse::Bool=false)
    n = length(z)
    (n & (n - 1) == 0) || throw(ArgumentError("length must be a power of 2"))
    a = copy(z)
    j = 0
    for i in 1:n-1
        bit = n >> 1
        while j & bit != 0
            j ⊻= bit; bit >>= 1
        end
        j ⊻= bit
        if i < j
            tmp = a[i+1]; a[i+1] = a[j+1]; a[j+1] = tmp
        end
    end
    len = 2
    sgn = inverse ? 1.0 : -1.0
    while len <= n
        ang = sgn * 2π / len
        # twiddle factors computed directly (no recurrence) for accuracy
        half = len ÷ 2
        w = [cis(ang * k) for k in 0:half-1]
        for s in 1:len:n
            for k in 0:half-1
                u = a[s+k]; v = a[s+k+half] * w[k+1]
                a[s+k] = u + v; a[s+k+half] = u - v
            end
        end
        len <<= 1
    end
    a
end

# R: .Call(C_BinDist, x, weights, lo, up, n)
function _plot_bindist(x::Vector{Float64}, w::Vector{Float64}, xlo, xhi, n::Int)
    y = zeros(2n)
    ixmin = 0; ixmax = n - 2
    xdelta = (xhi - xlo) / (n - 1)
    for i in eachindex(x)
        isfinite(x[i]) || continue
        xpos = (x[i] - xlo) / xdelta
        ix = floor(Int, xpos)
        fx = xpos - ix
        wi = w[i]
        if ixmin <= ix <= ixmax
            y[ix+1] += wi * (1 - fx)
            y[ix+2] += wi * fx
        elseif ix == -1
            y[1] += wi * fx
        elseif ix == ixmax + 1
            y[ix+1] += wi * (1 - fx)
        end
    end
    y
end

# R: approx(xords, kords, xout) (linear, rule = 1)
function _plot_approx(xs::Vector{Float64}, ys::Vector{Float64}, xout::Vector{Float64})
    n = length(xs)
    out = fill(NaN, length(xout))
    for (m, v) in enumerate(xout)
        isnan(v) && continue
        (v < xs[1] || v > xs[n]) && continue
        i = 1; j = n
        while i < j - 1
            ij = (i + j) ÷ 2
            v < xs[ij] ? (j = ij) : (i = ij)
        end
        if v == xs[j]
            out[m] = ys[j]
        elseif v == xs[i]
            out[m] = ys[i]
        else
            out[m] = ys[i] + (ys[j] - ys[i]) * ((v - xs[i]) / (xs[j] - xs[i]))
        end
    end
    out
end

# R: dnorm(x, sd = bw)
_plot_dnorm0(x, sd) = (z = x / sd; exp(-0.5 * z * z) * (1 / sqrt(2π)) / sd)

"""
    r_density(x; adjust=1, na_rm=false, n=512) -> NamedTuple(x, y, bw)

R's `density(x, adjust = adjust)` (Gaussian kernel, `bw.nrd0`, `cut = 3`, binned approximation by FFT, `old.coords = FALSE`
as in R >= 4.4).
"""
function r_density(x0::AbstractVector; adjust=1.0, na_rm::Bool=false, n_user::Int=512)
    xa = Float64[ismissing(v) ? NaN : float(v) for v in x0]
    if any(isnan, xa)
        na_rm || throw(ErrorException("'x' contains missing values"))
        xa = xa[.!isnan.(xa)]
    end
    N = length(xa)
    x = xa[isfinite.(xa)]
    nx = length(x)
    w = fill(1 / nx, nx)
    totMass = nx / N
    n = max(n_user, 512)
    n > 512 && (n = 2^ceil(Int, log2(n)))
    nx < 2 && throw(ErrorException("need at least 2 points to select a bandwidth automatically"))
    bw = _plot_bw_nrd0(x)
    isfinite(bw) || throw(ErrorException("non-finite 'bw'"))
    bw = adjust * bw
    bw <= 0 && throw(ErrorException("'bw' is not positive."))
    from = minimum(x) - 3 * bw
    to = maximum(x) + 3 * bw
    lo = from - 4 * bw
    up = to + 4 * bw
    y = _plot_bindist(x, w, lo, up, n) .* totMass
    kords = _plot_seq_int(0.0, ((2n - 1) / (n - 1)) * (up - lo), 2n)      # R: seq.int()
    for j in (n+2):(2n)
        kords[j] = -kords[2n - j + 2]
    end
    kords = [_plot_dnorm0(k, bw) for k in kords]
    fy = _plot_fft(ComplexF64.(y))
    fk = _plot_fft(ComplexF64.(kords))
    prod = fy .* conj.(fk)
    inv = _plot_fft(prod; inverse=true)
    kd = [max(0.0, real(inv[i]) / length(y)) for i in 1:n]
    xords = _plot_seq_int(lo, up, n)
    xo = _plot_seq_int(from, to, n_user)
    (x=xo, y=_plot_approx(xords, kd, xo), bw=bw)
end

# ----------------------------------------------------------------------------- recorder methods

"""
    hist!(r, x; breaks, plot=false) -> hist result

Record R's `hist(x, breaks = , plot = FALSE)` and return its value (see [`r_hist`](@ref)).
"""
function hist!(r::Recorder, x::AbstractVector; breaks="Sturges", kw...)
    h = r_hist(x; breaks=breaks)
    args = Dict{String,Any}("x" => _plot_val(collect(Float64, x)), "breaks" => breaks isa AbstractVector ? _plot_val(breaks) : breaks, "plot" => false)
    push!(r.calls, TraceCall("hist", args, nothing))
    h
end

"""
    density!(r, x; adjust=1, na_rm=true) -> density result (x, y, bw)
"""
function density!(r::Recorder, x::AbstractVector; adjust=1.0, na_rm::Bool=true, kw...)
    d = r_density(x; adjust=adjust, na_rm=na_rm)
    args = Dict{String,Any}("x" => _plot_val(collect(Float64, x)), "adjust" => float(adjust), "na.rm" => na_rm)
    push!(r.calls, TraceCall("density", args, nothing))
    d
end

# ----------------------------------------------------------------------------- colours

const _PLOT_COLNAMES = Dict("black" => (0, 0, 0), "white" => (255, 255, 255), "red" => (255, 0, 0), "blue" => (0, 0, 255),
                          "green" => (0, 255, 0), "gray" => (190, 190, 190), "grey" => (190, 190, 190),
                          "firebrick" => (178, 34, 34), "dodgerblue" => (30, 144, 255), "darkgray" => (169, 169, 169),
                          "lightgray" => (211, 211, 211), "darkgrey" => (169, 169, 169), "lightgrey" => (211, 211, 211))

# R: col2rgb(col) as integers 0..255
function _plot_col2rgb(c::AbstractString)
    if startswith(c, "#") && length(c) >= 7
        return (parse(Int, c[2:3]; base=16), parse(Int, c[4:5]; base=16), parse(Int, c[6:7]; base=16))
    end
    m = match(r"^gr[ae]y(\d+)$", c)
    if m !== nothing
        g = round(Int, parse(Int, m[1]) * 255 / 100)
        return (g, g, g)
    end
    haskey(_PLOT_COLNAMES, c) || throw(ArgumentError("unknown colour name '$c' (extend _PLOT_COLNAMES)"))
    _PLOT_COLNAMES[c]
end

_plot_hex2(v::Integer) = uppercase(string(clamp(Int(v), 0, 255), base=16, pad=2))

# R: rgb(r, g, b, maxColorValue = 1) with optional alpha: values scaled with (unsigned int)(255*x + 0.5)
function _plot_rgb01(r, g, b, a=nothing)
    sc(v) = trunc(Int, 255 * v + 0.5)
    s = "#" * _plot_hex2(sc(r)) * _plot_hex2(sc(g)) * _plot_hex2(sc(b))
    a === nothing ? s : s * _plot_hex2(sc(a))
end

# R: rgb(r, g, b, maxColorValue = 255): values coerced to integer (truncation)
_plot_rgb255(r, g, b) = "#" * _plot_hex2(trunc(Int, r)) * _plot_hex2(trunc(Int, g)) * _plot_hex2(trunc(Int, b))

# `a * b + c` as the compiled C code of R evaluates it: one fused multiply-add where the compiler contracts the
# expression (arm64, where the instruction is in the base set), a rounded product and a sum elsewhere (x86-64 builds)
const _PLOT_FUSED = Sys.ARCH === :aarch64
@inline _plot_fma(a::Float64, b::Float64, c::Float64) = _PLOT_FUSED ? fma(a, b, c) : a * b + c

# R: seq.int(from, to, length.out = n) for doubles, as density.default() calls it. The C code (do_seq) computes
# from + i * by, which is one fused multiply-add on arm64, so it differs there from seq.default (`_plot_seq`).
function _plot_seq_int(from::Float64, to::Float64, n::Integer)
    out = _plot_seq(from, to, n)
    (n > 2 && from != to) || return out
    by = (to - from) / (n - 1)
    for i in 1:n-2
        out[i+1] = _plot_fma(Float64(i), by, from)
    end
    out
end

# R: colorRamp(colors)(x) (rgb space, linear), x in [0,1]; returns 0..255 values
function _plot_colorramp(colors::Vector{String})
    cols = [_plot_col2rgb(c) ./ 255 for c in colors]
    length(cols) == 1 && (cols = [cols[1], cols[1]])
    nc = length(cols)
    xs = nc == 1 ? [0.0, 1.0] : _plot_seq(0.0, 1.0, nc)
    function f(t::Real)
        # R's approxfun (linear, rule = 1 gives NA outside [0,1])
        (t < 0 || t > 1) && return (NaN, NaN, NaN)
        i = 1; j = nc
        while i < j - 1
            ij = (i + j) ÷ 2
            t < xs[ij] ? (j = ij) : (i = ij)
        end
        function ch(k)
            t == xs[j] && return cols[j][k]
            t == xs[i] && return cols[i][k]
            _plot_fma(cols[j][k] - cols[i][k], (t - xs[i]) / (xs[j] - xs[i]), cols[i][k])   # as R's compiled approx1()
        end
        (ch(1) * 255, ch(2) * 255, ch(3) * 255)
    end
    f
end

# R: colorRampPalette(colors)(n)
function _plot_colorramppalette(colors::Vector{String}, n::Integer)
    f = _plot_colorramp(colors)
    ts = _plot_seq(0.0, 1.0, n)
    [(v = f(t); any(isnan, v) ? missing : _plot_rgb255(v...)) for t in ts]
end

# R: col2rgb(col)/255 -> rgb(.., alpha)
function _plot_colalpha(col::AbstractString, alpha::Real)
    c = _plot_col2rgb(col) ./ 255
    _plot_rgb01(c[1], c[2], c[3], alpha)
end

# ----------------------------------------------------------------------------- number formatting (R: fmtx)

"""
    r_fmtx(x, digits; drop0=false)

R's `fmtx(x, digits)` (`formatC(format = "f")`). `drop0 = true` mimics `drop0ifint = TRUE` with an *integer*
`digits` (R drops trailing zeros of the decimals only when `digits` is of type integer, e.g. `2L`): "0.50" -> "0.5", "2.00" -> "2".
NA/NaN give "NA".
"""
function r_fmtx(x, digits::Integer; drop0::Bool=false)
    vals = x isa AbstractVector ? x : [x]
    out = String[]
    for v in vals
        if ismissing(v) || (v isa AbstractFloat && isnan(v))
            push!(out, "NA"); continue
        end
        s = _fixed(Float64(v), Int(digits))
        if drop0 && occursin('.', s)
            s = replace(s, r"0+$" => "")
            endswith(s, ".") && (s = s[1:end-1])
        end
        push!(out, s)
    end
    out
end

# R: digits given as integer (2L) or double (2): drop0trailing applies only to integers
_plot_isint(d) = d isa Integer
_plot_dig(d) = Int(d)

# R: seq(from, to, length.out = n) via approx(c(a, b), n = n)$y (plot.cumul.rma)
function _plot_approx_n(a, b, n::Integer)
    _plot_approx([1.0, 2.0], [float(a), float(b)], _plot_seq(1.0, 2.0, n))
end
