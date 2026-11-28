# SPDX-License-Identifier: GPL-2.0-or-later
# Support for measure = "RTET". Re-implementations of the numerical pieces R relies on:
#   * bivariate normal probabilities (mvtnorm::pmvnorm, bivariate case, accuracy ~1e-15)
#   * stats::optimize()  (Brent's fmin, R's optimize.c)
#   * stats::optim(method = "Nelder-Mead", hessian = TRUE)  (R's nmmin and optimhess in optim.c)
# so that the iteration path, and hence the result, follows R's. Algorithms from R (GPL-2.0-or-later).

using LinearAlgebra: cholesky, Symmetric, isposdef

# --- mvtnorm::pmvnorm() for the bivariate case, ported from mvtnorm's mvt.f (GPL) ---
# For two dimensions pmvnorm (GenzBretz) is deterministic: MVTDST -> MVSORT (variable
# reordering + Cholesky) -> MVSPCL (2-d nonsingular case) -> MVBVN -> MVBVU
# (Drezner & Wesolowsky 1989, as modified by Genz & Ge).
const _MVW = (
    (0.1713244923791705, 0.3607615730481384, 0.4679139345726904),
    (0.4717533638651177e-01, 0.1069393259953183, 0.1600783285433464, 0.2031674267230659,
     0.2334925365383547, 0.2491470458134029),
    (0.1761400713915212e-01, 0.4060142980038694e-01, 0.6267204833410906e-01,
     0.8327674157670475e-01, 0.1019301198172404, 0.1181945319615184, 0.1316886384491766,
     0.1420961093183821, 0.1491729864726037, 0.1527533871307259))
const _MVX = (
    (-0.9324695142031522, -0.6612093864662647, -0.2386191860831970),
    (-0.9815606342467191, -0.9041172563704750, -0.7699026741943050, -0.5873179542866171,
     -0.3678314989981802, -0.1252334085114692),
    (-0.9931285991850949, -0.9639719272779138, -0.9122344282513259, -0.8391169718222188,
     -0.7463319064601508, -0.6360536807265150, -0.5108670019508271, -0.3737060887154196,
     -0.2277858511416451, -0.7652652113349733e-01))


# --- libm and R nmath pieces, so that function values agree with R to the last bit ---
# R (and mvtnorm's Fortran) call the platform libm; Julia's own exp/sin/asin/log differ from it in the last
# bit for a few percent of arguments, which the near-flat tetrachoric likelihood amplifies (optimizer path).
const _LIBM = Sys.isapple() ? "/usr/lib/libSystem.B.dylib" : Sys.iswindows() ? "msvcrt" : "libm.so.6"
_lexp(x::Float64) = ccall((:exp, _LIBM), Float64, (Float64,), x)
_llog(x::Float64) = ccall((:log, _LIBM), Float64, (Float64,), x)
_lsin(x::Float64) = ccall((:sin, _LIBM), Float64, (Float64,), x)
_lasin(x::Float64) = ccall((:asin, _LIBM), Float64, (Float64,), x)

# R's pnorm5(x, 0, 1, lower = TRUE, log = FALSE) (Cody 1969, pnorm.c)
function _pnorm(x::Float64)
    isnan(x) && return x
    a = (2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249, 0.065682337918207449113)
    b = (47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956)
    c = (0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979, 597.27027639480026226,
         2494.5375852903726711, 6848.1904505362823326, 11602.651437647350124, 9842.7148383839780218,
         1.0765576773720192317e-8)
    d = (22.266688044328115691, 235.38790178262499861, 1519.377599407554805, 6485.558298266760755,
         18615.571640885098091, 34900.952721145977266, 38912.003286093271411, 19685.429676859990727)
    p = (0.21589853405795699, 0.1274011611602473639, 0.022235277870649807, 0.001421619193227893466,
         2.9112874951168792e-5, 0.02307344176494017303)
    q = (1.28426009614491121, 0.468238212480865118, 0.0659881378689285515, 0.00378239633202758244,
         7.29751555083966205e-5)
    y = abs(x)
    if y <= 0.67448975
        if y > eps(Float64) * 0.5
            xsq = x * x
            xnum = a[5] * xsq; xden = xsq
            for i in 1:3
                xnum = (xnum + a[i]) * xsq
                xden = (xden + b[i]) * xsq
            end
        else
            xnum = 0.0; xden = 0.0
        end
        temp = x * (xnum + a[4]) / (xden + b[4])
        return 0.5 + temp
    elseif y <= 5.656854249492380195206754896838
        xnum = c[9] * y; xden = y
        for i in 1:7
            xnum = (xnum + c[i]) * y
            xden = (xden + d[i]) * y
        end
        temp = (xnum + c[8]) / (xden + d[8])
        xsq = trunc(y * 16) / 16
        del = (y - xsq) * (y + xsq)
        cum = _lexp(-xsq * xsq * 0.5) * _lexp(-del * 0.5) * temp
        return x > 0 ? 1.0 - cum : cum
    elseif -37.5193 < x < 8.2924
        xsq = 1.0 / (x * x)
        xnum = p[6] * xsq; xden = xsq
        for i in 1:4
            xnum = (xnum + p[i]) * xsq
            xden = (xden + q[i]) * xsq
        end
        temp = xsq * (xnum + p[5]) / (xden + q[5])
        temp = (0.398942280401432677939946059934 - temp) / y
        xsq = trunc(x * 16) / 16
        del = (x - xsq) * (x + xsq)
        cum = _lexp(-xsq * xsq * 0.5) * _lexp(-del * 0.5) * temp
        return x > 0 ? 1.0 - cum : cum
    else
        return x > 0 ? 1.0 : 0.0
    end
end

# R's qnorm5(p, 0, 1, lower = TRUE, log = FALSE) (Wichura 1988, AS 241)
# Horner with fused multiply-adds (R's nmath is compiled with FP contraction on arm64)
_fhorner(r, c...) = foldl((acc, ck) -> fma(acc, r, ck), c[2:end]; init = c[1])
function _rqnorm(p::Float64)
    (isnan(p) || p < 0 || p > 1) && return NaN
    p == 0 && return -Inf
    p == 1 && return Inf
    q = p - 0.5
    if abs(q) <= 0.425
        r = fma(-q, q, 0.180625)
        return q * _fhorner(r, 2509.0809287301226727, 33430.575583588128105, 67265.770927008700853,
                  45921.953931549871457, 13731.693765509461125, 1971.5909503065514427,
                  133.14166789178437745, 3.387132872796366608) /
               _fhorner(r, 5226.495278852854561602, 28729.085735721942674, 39307.89580009271061,
                  21213.794301586595867, 5394.1960214247511077, 687.1870074920579083,
                  42.313330701600911252, 1.0)
    end
    r = q < 0 ? p : 1 - p
    r = sqrt(-_llog(r))
    if r <= 5.0
        r += -1.6
        val = _fhorner(r, 7.7454501427834140764e-4, 0.0227238449892691845833, 0.24178072517745061177,
                 1.27045825245236838258, 3.64784832476320460504, 5.7694972214606914055,
                 4.6303378461565452959, 1.42343711074968357734) /
              _fhorner(r, 1.05075007164441684324e-9, 5.475938084995344946e-4, 0.0151986665636164571966,
                 0.14810397642748007459, 0.68976733498510000455, 1.6763848301838038494,
                 2.05319162663775882187, 1.0)
    else
        r += -5.0
        val = _fhorner(r, 2.01033439929228813265e-7, 2.71155556874348757815e-5, 0.0012426609473880784386,
                 0.026532189526576123093, 0.29656057182850489123, 1.7848265399172913358,
                 5.4637849111641143699, 6.6579046435011037772) /
              _fhorner(r, 2.04426310338993978564e-15, 1.4215117583164458887e-7, 1.8463183175100546818e-5,
                 7.868691311456132591e-4, 0.0148753612908506148525, 0.13692988092273580531,
                 0.59983220655588793769, 1.0)
    end
    return q < 0 ? -val : val
end

# MVBVU: P(X > sh, Y > sk) for standard bivariate normal with correlation r.
# gfortran contracts a*b + c into fused multiply-adds (arm64); the fma calls below mirror the fusions GCC makes,
# which is needed to reproduce mvtnorm's values bit for bit.
function _mvbvu(sh, sk, r)
    TWOPI = 6.283185307179586
    ar = abs(r)
    if ar < 0.3
        ng, lg = 1, 3
    elseif ar < 0.75
        ng, lg = 2, 6
    else
        ng, lg = 3, 10
    end
    W = _MVW[ng]; X = _MVX[ng]
    h = sh; k = sk; hk = h * k
    bvn = 0.0
    if ar < 0.925
        hs = fma(h, h, k * k) / 2
        asr = _lasin(r)
        for i in 1:lg
            sn = _lsin(asr * (X[i] + 1) / 2)
            bvn = fma(W[i], _lexp(fma(sn, hk, -hs) / fma(-sn, sn, 1.0)), bvn)
            sn = _lsin(asr * (-X[i] + 1) / 2)
            bvn = fma(W[i], _lexp(fma(sn, hk, -hs) / fma(-sn, sn, 1.0)), bvn)
        end
        bvn = fma(_pnorm(-h), _pnorm(-k), bvn * asr / (2 * TWOPI))
    else
        if r < 0
            k = -k
            hk = -hk
        end
        if ar < 1
            as = (1 - r) * (1 + r)
            a = sqrt(as)
            bs = (h - k)^2
            c = (4 - hk) / 8
            d = (12 - hk) / 16
            bvn = a * _lexp(-(bs / as + hk) / 2) *
                  (1 - c * (bs - as) * (1 - d * bs / 5) / 3 + c * d * as * as / 5)
            if hk > -160
                b = sqrt(bs)
                bvn = fma(-(_lexp(-hk / 2) * sqrt(TWOPI) * _pnorm(-b / a) * b),
                          1 - c * bs * (1 - d * bs / 5) / 3, bvn)
            end
            a = a / 2
            for i in 1:lg
                xs = (a * (X[i] + 1))^2
                rs = sqrt(1 - xs)
                z = fma(-_lexp(-(bs / xs + hk) / 2), fma(c * xs, fma(d, xs, 1.0), 1.0),
                        _lexp(-bs / (2 * xs) - hk / (1 + rs)) / rs)
                bvn = fma(a * W[i], z, bvn)
                xs = as * (-X[i] + 1)^2 / 4
                rs = sqrt(1 - xs)
                z = _lexp(-hk * xs / (2 * (1 + rs)^2)) / rs - fma(c * xs, fma(d, xs, 1.0), 1.0)
                bvn = fma(a * W[i] * _lexp(-(bs / xs + hk) / 2), z, bvn)
            end
            bvn = -bvn / TWOPI
        end
        if r > 0
            bvn = bvn + _pnorm(-max(h, k))
        else
            bvn = -bvn
            if k > h
                if h < 0
                    bvn = bvn + _pnorm(k) - _pnorm(h)
                else
                    bvn = bvn + _pnorm(-h) - _pnorm(-k)
                end
            end
        end
    end
    return bvn
end

# MVBVN for the cases occurring here (INFIN in {0, 1}); lower/upper are 2-vectors
function _mvbvn(lower, upper, infin, c)
    i1, i2 = infin
    if i1 == 1 && i2 == 0
        return _mvbvu(lower[1], -upper[2], -c)
    elseif i1 == 0 && i2 == 1
        return _mvbvu(-upper[1], lower[2], -c)
    elseif i1 == 1 && i2 == 1
        return _mvbvu(lower[1], lower[2], c)
    elseif i1 == 0 && i2 == 0
        return _mvbvu(-upper[1], -upper[2], c)
    else
        error("unsupported INFIN combination")
    end
end

# MVLIMS
function _mvlims(a, b, infin)
    lo = 0.0; up = 1.0
    if infin >= 0
        infin != 0 && (lo = _pnorm(a))
        infin != 1 && (up = _pnorm(b))
    end
    return lo, max(up, lo)
end

# pmvnorm(lower, upper, corr = [1 rho; rho 1]) with every limit infinite on one side:
# lower[i] = -Inf (infin 0) or upper[i] = +Inf (infin 1); the other limit is finite.
function _pmvnorm2(lower, upper, rho)
    infin = (isinf(upper[1]) ? 1 : 0, isinf(upper[2]) ? 1 : 0)
    A = [infin[1] != 0 ? lower[1] : 0.0, infin[2] != 0 ? lower[2] : 0.0]
    B = [infin[1] != 1 ? upper[1] : 0.0, infin[2] != 1 ? upper[2] : 0.0]
    inf = [infin[1], infin[2]]
    # MVSORT (n = 2, pivot = TRUE, nonsingular): variable with the smaller probability first
    lo1, up1 = _mvlims(A[1], B[1], inf[1])
    d1 = up1 - lo1
    lo2, up2 = _mvlims(A[2], B[2], inf[2])
    d2 = up2 - lo2
    if d1 >= d2   # DEMIN(=1) >= d1 always selects 1 first; then 2 replaces it if DEMIN >= d2
        # j = 1 sets DEMIN = d1 (since 1 >= d1); j = 2 wins if d1 >= d2
        A[1], A[2] = A[2], A[1]; B[1], B[2] = B[2], B[1]; inf[1], inf[2] = inf[2], inf[1]
    end
    # Cholesky factor: COV(1) = 1, COV(2) = rho, COV(3) = 1 - rho^2 -> sqrt
    c2 = rho
    c3 = fma(-rho, rho, 1.0)
    cv = sqrt(c3)
    A[2] /= cv; B[2] /= cv
    c2 /= cv
    # MVSPCL (2-d nonsingular)
    r = sqrt(fma(c2, c2, 1.0))
    inf[2] != 0 && (A[2] /= r)
    inf[2] != 1 && (B[2] /= r)
    c2 /= r
    return _mvbvn(A, B, inf, c2)
end

# R's Brent_fmin (optimize.c). Non-finite values are replaced by floatmax, as in R's fcn1.
function _optimize(f, ax, bx; tol=eps()^0.25)
    ff(x) = (val = f(x); isfinite(val) ? val : floatmax(Float64))
    c = (3 - sqrt(5.0)) * 0.5
    epsr = sqrt(eps())
    a, b = ax, bx
    v = a + c * (b - a); w = v; x = v
    d = 0.0; e = 0.0
    fx = ff(x); fv = fx; fw = fx
    tol3 = tol / 3
    while true
        xm = (a + b) * 0.5
        tol1 = fma(epsr, abs(x), tol3)    # R's C code is compiled with fused multiply-add (arm64)
        t2 = tol1 * 2
        abs(x - xm) <= t2 - (b - a) * 0.5 && break
        p = 0.0; q = 0.0; r = 0.0
        if abs(e) > tol1
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = fma(x - v, q, -((x - w) * r))
            q = (q - r) * 2
            if q > 0; p = -p; else; q = -q; end
            r = e
            e = d
        end
        u = 0.0
        if abs(p) >= abs(q * 0.5 * r) || p <= q * (a - x) || p >= q * (b - x)
            e = x < xm ? b - x : a - x
            d = c * e
        else
            d = p / q
            u = x + d
            if u - a < t2 || b - u < t2
                d = tol1
                x >= xm && (d = -d)
            end
        end
        u = abs(d) >= tol1 ? x + d : d > 0 ? x + tol1 : x - tol1
        fu = ff(u)
        if fu <= fx
            u < x ? (b = x) : (a = x)
            v = w; w = x; x = u
            fv = fw; fw = fx; fx = fu
        else
            u < x ? (a = u) : (b = u)
            if fu <= fw || w == x
                v = w; fv = fw
                w = u; fw = fu
            elseif fu <= fv || v == x || v == w
                v = u; fv = fu
            end
        end
    end
    return x
end

# R's nmmin (optim.c), defaults alpha=1, beta=0.5, gamma=2, reltol=sqrt(eps), abstol=-Inf, maxit=500
function _nelder_mead(fn, B0; reltol=sqrt(eps()), abstol=-Inf, maxit=500)
    alpha, bet, gamm, big = 1.0, 0.5, 2.0, 1.0e35
    n = length(B0)
    B = copy(B0)
    f = fn(B)
    isfinite(f) || error("function cannot be evaluated at initial parameters")
    funcount = 1
    convtol = reltol * (abs(f) + reltol)
    n1 = n + 1; C = n + 2
    P = zeros(n1, C)           # P[1:n, j] vertex coordinates, P[n1, j] its function value
    P[n1, 1] = f
    P[1:n, 1] = B
    L = 1
    size = 0.0
    step = maximum(0.1 * abs(B[i]) for i in 1:n)
    step == 0.0 && (step = 0.1)
    for j in 2:n1
        P[1:n, j] = B
        trystep = step
        while P[j-1, j] == B[j-1]
            P[j-1, j] = B[j-1] + trystep
            trystep *= 10
        end
        size += trystep
    end
    oldsize = size
    calcvert = true
    while true
        if calcvert
            for j in 1:n1
                if j != L
                    B = P[1:n, j]
                    f = fn(B); isfinite(f) || (f = big)
                    funcount += 1
                    P[n1, j] = f
                end
            end
            calcvert = false
        end
        VL = P[n1, L]; VH = VL; H = L
        for j in 1:n1
            if j != L
                f = P[n1, j]
                if f < VL; L = j; VL = f; end
                if f > VH; H = j; VH = f; end
            end
        end
        (VH <= VL + convtol || VL <= abstol) && break
        for i in 1:n
            temp = -P[i, H]
            for j in 1:n1
                temp += P[i, j]
            end
            P[i, C] = temp / n
        end
        B = [(1.0 + alpha) * P[i, C] - alpha * P[i, H] for i in 1:n]
        f = fn(B); isfinite(f) || (f = big)
        funcount += 1
        VR = f
        if VR < VL
            P[n1, C] = f
            for i in 1:n
                f = gamm * B[i] + (1 - gamm) * P[i, C]
                P[i, C] = B[i]
                B[i] = f
            end
            f = fn(B); isfinite(f) || (f = big)
            funcount += 1
            if f < VR
                P[1:n, H] = B
                P[n1, H] = f
            else
                P[1:n, H] = P[1:n, C]
                P[n1, H] = VR
            end
        else
            if VR < VH
                P[1:n, H] = B
                P[n1, H] = VR
            end
            B = [(1 - bet) * P[i, H] + bet * P[i, C] for i in 1:n]
            f = fn(B); isfinite(f) || (f = big)
            funcount += 1
            if f < P[n1, H]
                P[1:n, H] = B
                P[n1, H] = f
            elseif VR >= VH
                calcvert = true
                size = 0.0
                for j in 1:n1
                    if j != L
                        for i in 1:n
                            P[i, j] = bet * (P[i, j] - P[i, L]) + P[i, L]
                            size += abs(P[i, j] - P[i, L])
                        end
                    end
                end
                if size < oldsize
                    oldsize = size
                else
                    break   # R: fail = 10, polytope size not decreasing in shrink
                end
            end
        end
        funcount <= maxit || break
    end
    return P[1:n, L], P[n1, L]
end

# R's optimhess() with numerical gradients (ndeps = 1e-3)
function _optimhess(fn, par; ndeps=1e-3)
    n = length(par)
    function grad(p)
        df = zeros(n)
        x = copy(p)
        for i in 1:n
            x[i] = p[i] + ndeps; v1 = fn(x)
            x[i] = p[i] - ndeps; v2 = fn(x)
            df[i] = (v1 - v2) / (2 * ndeps)
            isfinite(df[i]) || error("non-finite finite-difference value [$i]")
            x[i] = p[i]
        end
        return df
    end
    H = zeros(n, n)
    dpar = copy(par)
    for i in 1:n
        dpar[i] += ndeps;     d1 = grad(dpar)
        dpar[i] -= 2 * ndeps; d2 = grad(dpar)
        for j in 1:n
            H[i, j] = (d1[j] - d2[j]) / (2 * ndeps)
        end
        dpar[i] += ndeps
    end
    for i in 1:n, j in 1:i-1
        H[i, j] = H[j, i] = 0.5 * (H[i, j] + H[j, i])
    end
    return H
end

# .rtet(): tetrachoric correlation and its sampling variance (returns (yi, vi))
function _rtet(ai, bi, ci, di; maxcor=0.9999)
    ni = ai + bi + ci + di
    # zero margin: r_tet defined as 0 with infinite variance
    ((ai + bi) == 0 || (ci + di) == 0 || (ai + ci) == 0 || (bi + di) == 0) && return (0.0, Inf)
    (bi == 0 && ci == 0) && return (1.0, 0.0)
    (ai == 0 && di == 0) && return (-1.0, 0.0)

    function nll(par; fixcut=false)
        rho, cut_row, cut_col = par[1], par[2], par[3]
        abs(rho) > maxcor && (rho = sign(rho) * maxcor)
        if fixcut
            cut_row = _rqnorm((ai + bi) / ni)
            cut_col = _rqnorm((ai + ci) / ni)
        end
        pa = _pmvnorm2((-Inf, -Inf), (cut_col, cut_row), rho)
        pb = _pmvnorm2((cut_col, -Inf), (Inf, cut_row), rho)
        pc = _pmvnorm2((-Inf, cut_row), (cut_col, Inf), rho)
        pd = _pmvnorm2((cut_col, cut_row), (Inf, Inf), rho)
        (pa <= 0 || pb <= 0 || pc <= 0 || pd <= 0) && return Inf
        return -(ai * _llog(pa) + bi * _llog(pb) + ci * _llog(pc) + di * _llog(pd))
    end

    local rho0, par, Hs
    try
        rho0 = _optimize(r -> nll([r, 0.0, 0.0]; fixcut=true), -1.0, 1.0)
        par, _ = _nelder_mead(p -> nll(p), [rho0, _rqnorm((ai + bi) / ni), _rqnorm((ai + ci) / ni)])
        Hs = _optimhess(p -> nll(p), par)
    catch err
        @warn "Could not estimate tetrachoric correlation coefficient." exception=err
        return (NaN, NaN)
    end
    vi = NaN
    if isposdef(Symmetric(Hs))
        vi = inv(cholesky(Symmetric(Hs)))[1, 1]
    else
        @warn "Could not estimate sampling variance of tetrachoric correlation coefficient."
    end
    yi = par[1]
    (bi == 0 || ci == 0) && (yi = 1.0)
    (ai == 0 || di == 0) && (yi = -1.0)
    return (yi, vi)
end
