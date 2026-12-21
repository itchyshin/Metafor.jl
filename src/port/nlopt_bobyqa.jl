# SPDX-License-Identifier: LGPL-2.1-or-later
# NLopt combines several free/open-source nonlinear optimization
# libraries by various authors.  See the COPYING, COPYRIGHT, and README
# files in the subdirectories for the original copyright and licensing
# information of these packages.
#
# The compiled NLopt library, i.e. the combined work of all of the
# included optimization routines, is licensed under the conjunction of
# all of these licensing terms. By default, the most restrictive terms
# are for the code in the "luksan" directory, which is licensed under
# the GNU Lesser General Public License (GNU LGPL), version 2.1 or
# later (see luksan/COPYRIGHT). That means that, by default, the compiled
# NLopt library is governed by the terms of the LGPL.
#
# ---------------------------------------------------------------------------
#
# However, NLopt also offers the option to be built without the code in
# the "luksan" directory. In this case, NLopt, including any modifications
# to the abovementioned packages, are licensed under the standard "MIT License:"
#
# Copyright (c) 2007-2024 Massachusetts Institute of Technology
#
# Permission is hereby granted, free of charge, to any person obtaining
# a copy of this software and associated documentation files (the
# "Software"), to deal in the Software without restriction, including
# without limitation the rights to use, copy, modify, merge, publish,
# distribute, sublicense, and/or sell copies of the Software, and to
# permit persons to whom the Software is furnished to do so, subject to
# the following conditions:
#
# The above copyright notice and this permission notice shall be
# included in all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
# EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
# MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
# NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
# LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
# OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
# WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

# Native port of NLopt 2.10.1 BOBYQA.
# Algorithm: M. J. D. Powell (2009), DAMTP 2009/NA06.
# C conversion, rescaling and stopping: S. G. Johnson and the NLopt project.
# Core generated mechanically from the Python rendering of the pinned NLopt C.
# Preserve the plain double arithmetic and workspace aliasing of the pinned R build.
module NloptBobyqa

const SUCCESS = 1
const INVALID_ARGS = -2
const _P = 4096

mutable struct Stopping
    minf_max::Float64
    ftol_rel::Float64
    ftol_abs::Float64
    xtol_rel::Float64
    xtol_abs::Union{Nothing,Vector{Float64}}
    maxeval::Int
    nevals::Int
    maxtime::Float64
    started::UInt64
end

# C ternary semantics for NaN and ties.
_min2(a, b) = a <= b ? a : b
_max2(a, b) = a >= b ? a : b
_sqrt(x) = x < 0 ? NaN : sqrt(x)
nlopt_isinf(x) = isinf(x)
nlopt_stop_forced(::Stopping) = false
nlopt_stop_time(s::Stopping) = s.maxtime > 0 && (time_ns() - s.started) / 1e9 >= s.maxtime
nlopt_stop_evals(s) = s.maxeval > 0 && s.nevals >= s.maxeval

function nlopt_stop_ftol(s, f, oldf)
    nlopt_isinf(oldf) && return false
    diff = abs(f - oldf)
    return diff < s.ftol_abs || diff < s.ftol_rel * (abs(f) + abs(oldf)) * 0.5 ||
           (s.ftol_rel > 0 && f == oldf)
end

# SPDX-License-Identifier: LGPL-2.1-or-later
# NLopt 2.10.1 BOBYQA core. Powell algorithm; C conversion and NLopt changes by S. G. Johnson.
# Generated from the archived Python rendering with translate_core.py.

function update_(n, npt, bmat, zmat, ndim, vlag, beta, denom, knew, w)
    local alpha, bmat_dim1, bmat_offset, d__1, d__2, d__3, i__, i__1, i__2, j, jp, k
    local nptm, one, tau, temp, tempa, tempb, zero, zmat_dim1, zmat_offset, ztest
    zmat_dim1 = npt[1]
    zmat_offset = (1 + zmat_dim1)
    bmat_dim1 = ndim[1]
    bmat_offset = (1 + bmat_dim1)
    one = 1.0
    zero = 0.0
    nptm = ((npt[1] - n[1]) - 1)
    ztest = zero
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        i__2 = nptm
        j = 1
        while (j <= i__2)
            d__2 = ztest
            d__3 = (begin (d__1 = zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1]); abs(d__1) end)
            ztest = _max2(d__2, d__3)
            j = (j + 1)
        end
        k = (k + 1)
    end
    ztest = (ztest * 1e-20)
    i__2 = nptm
    j = 2
    while (j <= i__2)
        if ((begin (d__1 = zmat[(((knew[1] + (j * zmat_dim1)) - zmat_offset) + _P) + 1]); abs(d__1) end) > ztest)
            d__1 = zmat[(((knew[1] + zmat_dim1) - zmat_offset) + _P) + 1]
            d__2 = zmat[(((knew[1] + (j * zmat_dim1)) - zmat_offset) + _P) + 1]
            temp = _sqrt(((d__1 * d__1) + (d__2 * d__2)))
            tempa = (zmat[(((knew[1] + zmat_dim1) - zmat_offset) + _P) + 1] / temp)
            tempb = (zmat[(((knew[1] + (j * zmat_dim1)) - zmat_offset) + _P) + 1] / temp)
            i__1 = npt[1]
            i__ = 1
            while (i__ <= i__1)
                temp = ((tempa * zmat[(((i__ + zmat_dim1) - zmat_offset) + _P) + 1]) + (tempb * zmat[(((i__ + (j * zmat_dim1)) - zmat_offset) + _P) + 1]))
                zmat[(((i__ + (j * zmat_dim1)) - zmat_offset) + _P) + 1] = ((tempa * zmat[(((i__ + (j * zmat_dim1)) - zmat_offset) + _P) + 1]) - (tempb * zmat[(((i__ + zmat_dim1) - zmat_offset) + _P) + 1]))
                zmat[(((i__ + zmat_dim1) - zmat_offset) + _P) + 1] = temp
                i__ = (i__ + 1)
            end
        end
        zmat[(((knew[1] + (j * zmat_dim1)) - zmat_offset) + _P) + 1] = zero
        j = (j + 1)
    end
    i__2 = npt[1]
    i__ = 1
    while (i__ <= i__2)
        w[((i__ - 1) + _P) + 1] = (zmat[(((knew[1] + zmat_dim1) - zmat_offset) + _P) + 1] * zmat[(((i__ + zmat_dim1) - zmat_offset) + _P) + 1])
        i__ = (i__ + 1)
    end
    alpha = w[((knew[1] - 1) + _P) + 1]
    tau = vlag[((knew[1] - 1) + _P) + 1]
    vlag[((knew[1] - 1) + _P) + 1] = (vlag[((knew[1] - 1) + _P) + 1] - one)
    temp = _sqrt(denom[1])
    tempb = (zmat[(((knew[1] + zmat_dim1) - zmat_offset) + _P) + 1] / temp)
    tempa = (tau / temp)
    i__2 = npt[1]
    i__ = 1
    while (i__ <= i__2)
        zmat[(((i__ + zmat_dim1) - zmat_offset) + _P) + 1] = ((tempa * zmat[(((i__ + zmat_dim1) - zmat_offset) + _P) + 1]) - (tempb * vlag[((i__ - 1) + _P) + 1]))
        i__ = (i__ + 1)
    end
    i__2 = n[1]
    j = 1
    while (j <= i__2)
        jp = (npt[1] + j)
        w[((jp - 1) + _P) + 1] = bmat[(((knew[1] + (j * bmat_dim1)) - bmat_offset) + _P) + 1]
        tempa = (((alpha * vlag[((jp - 1) + _P) + 1]) - (tau * w[((jp - 1) + _P) + 1])) / denom[1])
        tempb = ((((-beta[1]) * w[((jp - 1) + _P) + 1]) - (tau * vlag[((jp - 1) + _P) + 1])) / denom[1])
        i__1 = jp
        i__ = 1
        while (i__ <= i__1)
            bmat[(((i__ + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = ((bmat[(((i__ + (j * bmat_dim1)) - bmat_offset) + _P) + 1] + (tempa * vlag[((i__ - 1) + _P) + 1])) + (tempb * w[((i__ - 1) + _P) + 1]))
            if (i__ > npt[1])
                bmat[(((jp + ((i__ - npt[1]) * bmat_dim1)) - bmat_offset) + _P) + 1] = bmat[(((i__ + (j * bmat_dim1)) - bmat_offset) + _P) + 1]
            end
            i__ = (i__ + 1)
        end
        j = (j + 1)
    end
end

function rescue_(n, npt, xl, xu, stop, calfun, calfun_data, xbase, xpt, fval, xopt, gopt, hq, pq, bmat, zmat, ndim, sl, su, delta, kopt, vlag, ptsaux, ptsid, w)
    local beta, bmat_dim1, bmat_offset, bsum, d__1, d__2, d__3, d__4, den, denom, diff, distsq
    local dsqmin, f, fbase, half, hdiag, i__, i__1, i__2, i__3, ih, ihp, ihq
    local ip, iq, iw, j, jp, jpn, k, knew, kold, kpt, np, nptm
    local nrem, one, sfrac, sum, sumpq, temp, vlmxsq, vquad, winc, xp, xpt_dim1, xpt_offset
    local xq, zero, zmat_dim1, zmat_offset
    beta = [0.0]
    denom = [0.0]
    knew = [0]
    xp = 0.0
    xq = 0.0
    ihp = 0
    zmat_dim1 = npt[1]
    zmat_offset = (1 + zmat_dim1)
    xpt_dim1 = npt[1]
    xpt_offset = (1 + xpt_dim1)
    bmat_dim1 = ndim[1]
    bmat_offset = (1 + bmat_dim1)
    half = 0.5
    one = 1.0
    zero = 0.0
    np = (n[1] + 1)
    sfrac = (half / Float64(np))
    nptm = (npt[1] - np)
    sumpq = zero
    winc = zero
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        distsq = zero
        i__2 = n[1]
        j = 1
        while (j <= i__2)
            xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] = (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] - xopt[((j - 1) + _P) + 1])
            d__1 = xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1]
            distsq = (distsq + (d__1 * d__1))
            j = (j + 1)
        end
        sumpq = (sumpq + pq[((k - 1) + _P) + 1])
        w[(((ndim[1] + k) - 1) + _P) + 1] = distsq
        winc = _max2(winc, distsq)
        i__2 = nptm
        j = 1
        while (j <= i__2)
            zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1] = zero
            j = (j + 1)
        end
        k = (k + 1)
    end
    ih = 0
    i__2 = n[1]
    j = 1
    while (j <= i__2)
        w[((j - 1) + _P) + 1] = ((half * sumpq) * xopt[((j - 1) + _P) + 1])
        i__1 = npt[1]
        k = 1
        while (k <= i__1)
            w[((j - 1) + _P) + 1] = (w[((j - 1) + _P) + 1] + (pq[((k - 1) + _P) + 1] * xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1]))
            k = (k + 1)
        end
        i__1 = j
        i__ = 1
        while (i__ <= i__1)
            ih = (ih + 1)
            hq[((ih - 1) + _P) + 1] = ((hq[((ih - 1) + _P) + 1] + (w[((i__ - 1) + _P) + 1] * xopt[((j - 1) + _P) + 1])) + (w[((j - 1) + _P) + 1] * xopt[((i__ - 1) + _P) + 1]))
            i__ = (i__ + 1)
        end
        j = (j + 1)
    end
    i__1 = n[1]
    j = 1
    while (j <= i__1)
        xbase[((j - 1) + _P) + 1] = (xbase[((j - 1) + _P) + 1] + xopt[((j - 1) + _P) + 1])
        sl[((j - 1) + _P) + 1] = (sl[((j - 1) + _P) + 1] - xopt[((j - 1) + _P) + 1])
        su[((j - 1) + _P) + 1] = (su[((j - 1) + _P) + 1] - xopt[((j - 1) + _P) + 1])
        xopt[((j - 1) + _P) + 1] = zero
        d__1 = delta[1]
        d__2 = su[((j - 1) + _P) + 1]
        ptsaux[((((j << 1) + 1) - 3) + _P) + 1] = _min2(d__1, d__2)
        d__1 = (-delta[1])
        d__2 = sl[((j - 1) + _P) + 1]
        ptsaux[((((j << 1) + 2) - 3) + _P) + 1] = _max2(d__1, d__2)
        if ((ptsaux[((((j << 1) + 1) - 3) + _P) + 1] + ptsaux[((((j << 1) + 2) - 3) + _P) + 1]) < zero)
            temp = ptsaux[((((j << 1) + 1) - 3) + _P) + 1]
            ptsaux[((((j << 1) + 1) - 3) + _P) + 1] = ptsaux[((((j << 1) + 2) - 3) + _P) + 1]
            ptsaux[((((j << 1) + 2) - 3) + _P) + 1] = temp
        end
        if ((begin (d__2 = ptsaux[((((j << 1) + 2) - 3) + _P) + 1]); abs(d__2) end) < (half * (begin (d__1 = ptsaux[((((j << 1) + 1) - 3) + _P) + 1]); abs(d__1) end)))
            ptsaux[((((j << 1) + 2) - 3) + _P) + 1] = (half * ptsaux[((((j << 1) + 1) - 3) + _P) + 1])
        end
        i__2 = ndim[1]
        i__ = 1
        while (i__ <= i__2)
            bmat[(((i__ + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = zero
            i__ = (i__ + 1)
        end
        j = (j + 1)
    end
    fbase = fval[((kopt[1] - 1) + _P) + 1]
    ptsid[((1 - 1) + _P) + 1] = sfrac
    i__2 = n[1]
    j = 1
    while (j <= i__2)
        jp = (j + 1)
        jpn = (jp + n[1])
        ptsid[((jp - 1) + _P) + 1] = (Float64(j) + sfrac)
        if (jpn <= npt[1])
            ptsid[((jpn - 1) + _P) + 1] = ((Float64(j) / Float64(np)) + sfrac)
            temp = (one / (ptsaux[((((j << 1) + 1) - 3) + _P) + 1] - ptsaux[((((j << 1) + 2) - 3) + _P) + 1]))
            bmat[(((jp + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = ((-temp) + (one / ptsaux[((((j << 1) + 1) - 3) + _P) + 1]))
            bmat[(((jpn + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = (temp + (one / ptsaux[((((j << 1) + 2) - 3) + _P) + 1]))
            bmat[((((j * bmat_dim1) + 1) - bmat_offset) + _P) + 1] = ((-bmat[(((jp + (j * bmat_dim1)) - bmat_offset) + _P) + 1]) - bmat[(((jpn + (j * bmat_dim1)) - bmat_offset) + _P) + 1])
            zmat[((((j * zmat_dim1) + 1) - zmat_offset) + _P) + 1] = (_sqrt(2.0) / (begin (d__1 = (ptsaux[((((j << 1) + 1) - 3) + _P) + 1] * ptsaux[((((j << 1) + 2) - 3) + _P) + 1])); abs(d__1) end))
            zmat[(((jp + (j * zmat_dim1)) - zmat_offset) + _P) + 1] = ((zmat[((((j * zmat_dim1) + 1) - zmat_offset) + _P) + 1] * ptsaux[((((j << 1) + 2) - 3) + _P) + 1]) * temp)
            zmat[(((jpn + (j * zmat_dim1)) - zmat_offset) + _P) + 1] = (((-zmat[((((j * zmat_dim1) + 1) - zmat_offset) + _P) + 1]) * ptsaux[((((j << 1) + 1) - 3) + _P) + 1]) * temp)
        else
            bmat[((((j * bmat_dim1) + 1) - bmat_offset) + _P) + 1] = ((-one) / ptsaux[((((j << 1) + 1) - 3) + _P) + 1])
            bmat[(((jp + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = (one / ptsaux[((((j << 1) + 1) - 3) + _P) + 1])
            d__1 = ptsaux[((((j << 1) + 1) - 3) + _P) + 1]
            bmat[((((j + npt[1]) + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = ((-half) * (d__1 * d__1))
        end
        j = (j + 1)
    end
    if (npt[1] >= (n[1] + np))
        i__2 = npt[1]
        k = (np << 1)
        while (k <= i__2)
            iw = trunc(Int, ((Float64((k - np)) - half) / Float64(n[1])))
            ip = ((k - np) - (iw * n[1]))
            iq = (ip + iw)
            if (iq > n[1])
                iq = (iq - n[1])
            end
            ptsid[((k - 1) + _P) + 1] = ((Float64(ip) + (Float64(iq) / Float64(np))) + sfrac)
            temp = (one / (ptsaux[((((ip << 1) + 1) - 3) + _P) + 1] * ptsaux[((((iq << 1) + 1) - 3) + _P) + 1]))
            zmat[(((((k - np) * zmat_dim1) + 1) - zmat_offset) + _P) + 1] = temp
            zmat[((((ip + 1) + ((k - np) * zmat_dim1)) - zmat_offset) + _P) + 1] = (-temp)
            zmat[((((iq + 1) + ((k - np) * zmat_dim1)) - zmat_offset) + _P) + 1] = (-temp)
            zmat[(((k + ((k - np) * zmat_dim1)) - zmat_offset) + _P) + 1] = temp
            k = (k + 1)
        end
    end
    nrem = npt[1]
    kold = 1
    knew[1] = kopt[1]
    @label L80
    i__2 = n[1]
    j = 1
    while (j <= i__2)
        temp = bmat[(((kold + (j * bmat_dim1)) - bmat_offset) + _P) + 1]
        bmat[(((kold + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = bmat[(((knew[1] + (j * bmat_dim1)) - bmat_offset) + _P) + 1]
        bmat[(((knew[1] + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = temp
        j = (j + 1)
    end
    i__2 = nptm
    j = 1
    while (j <= i__2)
        temp = zmat[(((kold + (j * zmat_dim1)) - zmat_offset) + _P) + 1]
        zmat[(((kold + (j * zmat_dim1)) - zmat_offset) + _P) + 1] = zmat[(((knew[1] + (j * zmat_dim1)) - zmat_offset) + _P) + 1]
        zmat[(((knew[1] + (j * zmat_dim1)) - zmat_offset) + _P) + 1] = temp
        j = (j + 1)
    end
    ptsid[((kold - 1) + _P) + 1] = ptsid[((knew[1] - 1) + _P) + 1]
    ptsid[((knew[1] - 1) + _P) + 1] = zero
    w[(((ndim[1] + knew[1]) - 1) + _P) + 1] = zero
    nrem = (nrem - 1)
    if (knew[1] != kopt[1])
        temp = vlag[((kold - 1) + _P) + 1]
        vlag[((kold - 1) + _P) + 1] = vlag[((knew[1] - 1) + _P) + 1]
        vlag[((knew[1] - 1) + _P) + 1] = temp
        update_(n, npt, view(bmat, (bmat_offset - bmat_offset) + 1:lastindex(bmat)), view(zmat, (zmat_offset - zmat_offset) + 1:lastindex(zmat)), ndim, view(vlag, (1 - 1) + 1:lastindex(vlag)), beta, denom, knew, view(w, (1 - 1) + 1:lastindex(w)))
        if (nrem == 0)
            @goto L350
        end
        i__2 = npt[1]
        k = 1
        while (k <= i__2)
            w[(((ndim[1] + k) - 1) + _P) + 1] = (begin (d__1 = w[(((ndim[1] + k) - 1) + _P) + 1]); abs(d__1) end)
            k = (k + 1)
        end
    end
    @label L120
    dsqmin = zero
    i__2 = npt[1]
    k = 1
    while (k <= i__2)
        if (w[(((ndim[1] + k) - 1) + _P) + 1] > zero)
            if ((dsqmin == zero) || (w[(((ndim[1] + k) - 1) + _P) + 1] < dsqmin))
                knew[1] = k
                dsqmin = w[(((ndim[1] + k) - 1) + _P) + 1]
            end
        end
        k = (k + 1)
    end
    if (dsqmin == zero)
        @goto L260
    end
    i__2 = n[1]
    j = 1
    while (j <= i__2)
        w[(((npt[1] + j) - 1) + _P) + 1] = xpt[(((knew[1] + (j * xpt_dim1)) - xpt_offset) + _P) + 1]
        j = (j + 1)
    end
    i__2 = npt[1]
    k = 1
    while (k <= i__2)
        sum = zero
        if (k == kopt[1])
        else
            if (ptsid[((k - 1) + _P) + 1] == zero)
                i__1 = n[1]
                j = 1
                while (j <= i__1)
                    sum = (sum + (w[(((npt[1] + j) - 1) + _P) + 1] * xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1]))
                    j = (j + 1)
                end
            else
                ip = trunc(Int, ptsid[((k - 1) + _P) + 1])
                if (ip > 0)
                    sum = (w[(((npt[1] + ip) - 1) + _P) + 1] * ptsaux[((((ip << 1) + 1) - 3) + _P) + 1])
                end
                iq = trunc(Int, ((Float64(np) * ptsid[((k - 1) + _P) + 1]) - Float64((ip * np))))
                if (iq > 0)
                    iw = 1
                    if (ip == 0)
                        iw = 2
                    end
                    sum = (sum + (w[(((npt[1] + iq) - 1) + _P) + 1] * ptsaux[(((iw + (iq << 1)) - 3) + _P) + 1]))
                end
            end
        end
        w[((k - 1) + _P) + 1] = ((half * sum) * sum)
        k = (k + 1)
    end
    i__2 = npt[1]
    k = 1
    while (k <= i__2)
        sum = zero
        i__1 = n[1]
        j = 1
        while (j <= i__1)
            sum = (sum + (bmat[(((k + (j * bmat_dim1)) - bmat_offset) + _P) + 1] * w[(((npt[1] + j) - 1) + _P) + 1]))
            j = (j + 1)
        end
        vlag[((k - 1) + _P) + 1] = sum
        k = (k + 1)
    end
    beta[1] = zero
    i__2 = nptm
    j = 1
    while (j <= i__2)
        sum = zero
        i__1 = npt[1]
        k = 1
        while (k <= i__1)
            sum = (sum + (zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1] * w[((k - 1) + _P) + 1]))
            k = (k + 1)
        end
        beta[1] = (beta[1] - (sum * sum))
        i__1 = npt[1]
        k = 1
        while (k <= i__1)
            vlag[((k - 1) + _P) + 1] = (vlag[((k - 1) + _P) + 1] + (sum * zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1]))
            k = (k + 1)
        end
        j = (j + 1)
    end
    bsum = zero
    distsq = zero
    i__1 = n[1]
    j = 1
    while (j <= i__1)
        sum = zero
        i__2 = npt[1]
        k = 1
        while (k <= i__2)
            sum = (sum + (bmat[(((k + (j * bmat_dim1)) - bmat_offset) + _P) + 1] * w[((k - 1) + _P) + 1]))
            k = (k + 1)
        end
        jp = (j + npt[1])
        bsum = (bsum + (sum * w[((jp - 1) + _P) + 1]))
        i__2 = ndim[1]
        ip = (npt[1] + 1)
        while (ip <= i__2)
            sum = (sum + (bmat[(((ip + (j * bmat_dim1)) - bmat_offset) + _P) + 1] * w[((ip - 1) + _P) + 1]))
            ip = (ip + 1)
        end
        bsum = (bsum + (sum * w[((jp - 1) + _P) + 1]))
        vlag[((jp - 1) + _P) + 1] = sum
        d__1 = xpt[(((knew[1] + (j * xpt_dim1)) - xpt_offset) + _P) + 1]
        distsq = (distsq + (d__1 * d__1))
        j = (j + 1)
    end
    beta[1] = ((((half * distsq) * distsq) + beta[1]) - bsum)
    vlag[((kopt[1] - 1) + _P) + 1] = (vlag[((kopt[1] - 1) + _P) + 1] + one)
    denom[1] = zero
    vlmxsq = zero
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        if (ptsid[((k - 1) + _P) + 1] != zero)
            hdiag = zero
            i__2 = nptm
            j = 1
            while (j <= i__2)
                d__1 = zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1]
                hdiag = (hdiag + (d__1 * d__1))
                j = (j + 1)
            end
            d__1 = vlag[((k - 1) + _P) + 1]
            den = ((beta[1] * hdiag) + (d__1 * d__1))
            if (den > denom[1])
                kold = k
                denom[1] = den
            end
        end
        d__3 = vlag[((k - 1) + _P) + 1]
        d__1 = vlmxsq
        d__2 = (d__3 * d__3)
        vlmxsq = _max2(d__1, d__2)
        k = (k + 1)
    end
    if (denom[1] <= (vlmxsq * 0.01))
        w[(((ndim[1] + knew[1]) - 1) + _P) + 1] = ((-w[(((ndim[1] + knew[1]) - 1) + _P) + 1]) - winc)
        @goto L120
    end
    @goto L80
    @label L260
    i__1 = npt[1]
    kpt = 1
    while (kpt <= i__1)
        if (ptsid[((kpt - 1) + _P) + 1] == zero)
            @goto L340
        end
        if nlopt_stop_forced(stop)
            return (-5)
        else
            if nlopt_stop_evals(stop)
                return 5
            else
                if nlopt_stop_time(stop)
                    return 6
                end
            end
        end
        ih = 0
        i__2 = n[1]
        j = 1
        while (j <= i__2)
            w[((j - 1) + _P) + 1] = xpt[(((kpt + (j * xpt_dim1)) - xpt_offset) + _P) + 1]
            xpt[(((kpt + (j * xpt_dim1)) - xpt_offset) + _P) + 1] = zero
            temp = (pq[((kpt - 1) + _P) + 1] * w[((j - 1) + _P) + 1])
            i__3 = j
            i__ = 1
            while (i__ <= i__3)
                ih = (ih + 1)
                hq[((ih - 1) + _P) + 1] = (hq[((ih - 1) + _P) + 1] + (temp * w[((i__ - 1) + _P) + 1]))
                i__ = (i__ + 1)
            end
            j = (j + 1)
        end
        pq[((kpt - 1) + _P) + 1] = zero
        ip = trunc(Int, ptsid[((kpt - 1) + _P) + 1])
        iq = trunc(Int, ((Float64(np) * ptsid[((kpt - 1) + _P) + 1]) - Float64((ip * np))))
        if (ip > 0)
            xp = ptsaux[((((ip << 1) + 1) - 3) + _P) + 1]
            xpt[(((kpt + (ip * xpt_dim1)) - xpt_offset) + _P) + 1] = xp
        end
        if (iq > 0)
            xq = ptsaux[((((iq << 1) + 1) - 3) + _P) + 1]
            if (ip == 0)
                xq = ptsaux[((((iq << 1) + 2) - 3) + _P) + 1]
            end
            xpt[(((kpt + (iq * xpt_dim1)) - xpt_offset) + _P) + 1] = xq
        end
        vquad = fbase
        if (ip > 0)
            ihp = fld((ip + (ip * ip)), 2)
            vquad = (vquad + (xp * (gopt[((ip - 1) + _P) + 1] + ((half * xp) * hq[((ihp - 1) + _P) + 1]))))
        end
        if (iq > 0)
            ihq = fld((iq + (iq * iq)), 2)
            vquad = (vquad + (xq * (gopt[((iq - 1) + _P) + 1] + ((half * xq) * hq[((ihq - 1) + _P) + 1]))))
            if (ip > 0)
                iw = trunc(Int, (_max2(ihp, ihq) - (begin (i__3 = (ip - iq)); abs(i__3) end)))
                vquad = (vquad + ((xp * xq) * hq[((iw - 1) + _P) + 1]))
            end
        end
        i__3 = npt[1]
        k = 1
        while (k <= i__3)
            temp = zero
            if (ip > 0)
                temp = (temp + (xp * xpt[(((k + (ip * xpt_dim1)) - xpt_offset) + _P) + 1]))
            end
            if (iq > 0)
                temp = (temp + (xq * xpt[(((k + (iq * xpt_dim1)) - xpt_offset) + _P) + 1]))
            end
            vquad = (vquad + (((half * pq[((k - 1) + _P) + 1]) * temp) * temp))
            k = (k + 1)
        end
        i__3 = n[1]
        i__ = 1
        while (i__ <= i__3)
            d__3 = xl[((i__ - 1) + _P) + 1]
            d__4 = (xbase[((i__ - 1) + _P) + 1] + xpt[(((kpt + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1])
            d__1 = _max2(d__3, d__4)
            d__2 = xu[((i__ - 1) + _P) + 1]
            w[((i__ - 1) + _P) + 1] = _min2(d__1, d__2)
            if (xpt[(((kpt + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1] == sl[((i__ - 1) + _P) + 1])
                w[((i__ - 1) + _P) + 1] = xl[((i__ - 1) + _P) + 1]
            end
            if (xpt[(((kpt + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1] == su[((i__ - 1) + _P) + 1])
                w[((i__ - 1) + _P) + 1] = xu[((i__ - 1) + _P) + 1]
            end
            i__ = (i__ + 1)
        end
        stop.nevals += 1
        f = calfun(n[1], view(w, (1 - 1) + 1:lastindex(w)), calfun_data)
        fval[((kpt - 1) + _P) + 1] = f
        if (f < fval[((kopt[1] - 1) + _P) + 1])
            kopt[1] = kpt
        end
        if nlopt_stop_forced(stop)
            return (-5)
        else
            if (f < stop.minf_max)
                return 2
            else
                if nlopt_stop_evals(stop)
                    return 5
                else
                    if nlopt_stop_time(stop)
                        return 6
                    end
                end
            end
        end
        diff = (f - vquad)
        i__3 = n[1]
        i__ = 1
        while (i__ <= i__3)
            gopt[((i__ - 1) + _P) + 1] = (gopt[((i__ - 1) + _P) + 1] + (diff * bmat[(((kpt + (i__ * bmat_dim1)) - bmat_offset) + _P) + 1]))
            i__ = (i__ + 1)
        end
        i__3 = npt[1]
        k = 1
        while (k <= i__3)
            sum = zero
            i__2 = nptm
            j = 1
            while (j <= i__2)
                sum = (sum + (zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1] * zmat[(((kpt + (j * zmat_dim1)) - zmat_offset) + _P) + 1]))
                j = (j + 1)
            end
            temp = (diff * sum)
            if (ptsid[((k - 1) + _P) + 1] == zero)
                pq[((k - 1) + _P) + 1] = (pq[((k - 1) + _P) + 1] + temp)
            else
                ip = trunc(Int, ptsid[((k - 1) + _P) + 1])
                iq = trunc(Int, ((Float64(np) * ptsid[((k - 1) + _P) + 1]) - Float64((ip * np))))
                ihq = fld(((iq * iq) + iq), 2)
                if (ip == 0)
                    d__1 = ptsaux[((((iq << 1) + 2) - 3) + _P) + 1]
                    hq[((ihq - 1) + _P) + 1] = (hq[((ihq - 1) + _P) + 1] + (temp * (d__1 * d__1)))
                else
                    ihp = fld(((ip * ip) + ip), 2)
                    d__1 = ptsaux[((((ip << 1) + 1) - 3) + _P) + 1]
                    hq[((ihp - 1) + _P) + 1] = (hq[((ihp - 1) + _P) + 1] + (temp * (d__1 * d__1)))
                    if (iq > 0)
                        d__1 = ptsaux[((((iq << 1) + 1) - 3) + _P) + 1]
                        hq[((ihq - 1) + _P) + 1] = (hq[((ihq - 1) + _P) + 1] + (temp * (d__1 * d__1)))
                        iw = trunc(Int, (_max2(ihp, ihq) - (begin (i__2 = (iq - ip)); abs(i__2) end)))
                        hq[((iw - 1) + _P) + 1] = (hq[((iw - 1) + _P) + 1] + ((temp * ptsaux[((((ip << 1) + 1) - 3) + _P) + 1]) * ptsaux[((((iq << 1) + 1) - 3) + _P) + 1]))
                    end
                end
            end
            k = (k + 1)
        end
        ptsid[((kpt - 1) + _P) + 1] = zero
        @label L340
        kpt = (kpt + 1)
    end
    @label L350
    return 1
end

function altmov_(n, npt, xpt, xopt, bmat, zmat, ndim, sl, su, kopt, knew, adelt, xnew, xalt, alpha, cauchy, glag, hcol, w)
    local bigstp, bmat_dim1, bmat_offset, const__, csave, curv, d__1, d__2, d__3, d__4, dderiv, diff
    local distsq, ggfree, gw, ha, half, i__, i__1, i__2, ibdsav, iflag, ilbd, isbd
    local iubd, j, k, ksav, one, predsq, presav, scale, slbd, step, stpsav, subd
    local sumin, temp, tempa, tempb, tempd, vlag, wfixsq, wsqsav, xpt_dim1, xpt_offset, zero, zmat_dim1
    local zmat_offset
    curv = [0.0]
    ggfree = [0.0]
    ksav = 0
    step = 0.0
    csave = 0.0
    ibdsav = 0
    stpsav = 0.0
    zmat_dim1 = npt[1]
    zmat_offset = (1 + zmat_dim1)
    xpt_dim1 = npt[1]
    xpt_offset = (1 + xpt_dim1)
    bmat_dim1 = ndim[1]
    bmat_offset = (1 + bmat_dim1)
    half = 0.5
    one = 1.0
    zero = 0.0
    const__ = (one + _sqrt(2.0))
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        hcol[((k - 1) + _P) + 1] = zero
        k = (k + 1)
    end
    i__1 = ((npt[1] - n[1]) - 1)
    j = 1
    while (j <= i__1)
        temp = zmat[(((knew[1] + (j * zmat_dim1)) - zmat_offset) + _P) + 1]
        i__2 = npt[1]
        k = 1
        while (k <= i__2)
            hcol[((k - 1) + _P) + 1] = (hcol[((k - 1) + _P) + 1] + (temp * zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1]))
            k = (k + 1)
        end
        j = (j + 1)
    end
    alpha[1] = hcol[((knew[1] - 1) + _P) + 1]
    ha = (half * alpha[1])
    i__2 = n[1]
    i__ = 1
    while (i__ <= i__2)
        glag[((i__ - 1) + _P) + 1] = bmat[(((knew[1] + (i__ * bmat_dim1)) - bmat_offset) + _P) + 1]
        i__ = (i__ + 1)
    end
    i__2 = npt[1]
    k = 1
    while (k <= i__2)
        temp = zero
        i__1 = n[1]
        j = 1
        while (j <= i__1)
            temp = (temp + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * xopt[((j - 1) + _P) + 1]))
            j = (j + 1)
        end
        temp = (hcol[((k - 1) + _P) + 1] * temp)
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            glag[((i__ - 1) + _P) + 1] = (glag[((i__ - 1) + _P) + 1] + (temp * xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1]))
            i__ = (i__ + 1)
        end
        k = (k + 1)
    end
    presav = zero
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        if (k == kopt[1])
            @goto L80
        end
        dderiv = zero
        distsq = zero
        i__2 = n[1]
        i__ = 1
        while (i__ <= i__2)
            temp = (xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
            dderiv = (dderiv + (glag[((i__ - 1) + _P) + 1] * temp))
            distsq = (distsq + (temp * temp))
            i__ = (i__ + 1)
        end
        subd = (adelt[1] / _sqrt(distsq))
        slbd = (-subd)
        ilbd = 0
        iubd = 0
        sumin = _min2(one, subd)
        i__2 = n[1]
        i__ = 1
        while (i__ <= i__2)
            temp = (xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
            if (temp > zero)
                if ((slbd * temp) < (sl[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]))
                    slbd = ((sl[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]) / temp)
                    ilbd = (-i__)
                end
                if ((subd * temp) > (su[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]))
                    d__1 = sumin
                    d__2 = ((su[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]) / temp)
                    subd = _max2(d__1, d__2)
                    iubd = i__
                end
            else
                if (temp < zero)
                    if ((slbd * temp) > (su[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]))
                        slbd = ((su[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]) / temp)
                        ilbd = i__
                    end
                    if ((subd * temp) < (sl[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]))
                        d__1 = sumin
                        d__2 = ((sl[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]) / temp)
                        subd = _max2(d__1, d__2)
                        iubd = (-i__)
                    end
                end
            end
            i__ = (i__ + 1)
        end
        if (k == knew[1])
            diff = (dderiv - one)
            step = slbd
            vlag = (slbd * (dderiv - (slbd * diff)))
            isbd = ilbd
            temp = (subd * (dderiv - (subd * diff)))
            if (abs(temp) > abs(vlag))
                step = subd
                vlag = temp
                isbd = iubd
            end
            tempd = (half * dderiv)
            tempa = (tempd - (diff * slbd))
            tempb = (tempd - (diff * subd))
            if ((tempa * tempb) < zero)
                temp = ((tempd * tempd) / diff)
                if (abs(temp) > abs(vlag))
                    step = (tempd / diff)
                    vlag = temp
                    isbd = 0
                end
            end
        else
            step = slbd
            vlag = (slbd * (one - slbd))
            isbd = ilbd
            temp = (subd * (one - subd))
            if (abs(temp) > abs(vlag))
                step = subd
                vlag = temp
                isbd = iubd
            end
            if (subd > half)
                if (abs(vlag) < 0.25)
                    step = half
                    vlag = 0.25
                    isbd = 0
                end
            end
            vlag = (vlag * dderiv)
        end
        temp = ((step * (one - step)) * distsq)
        predsq = ((vlag * vlag) * ((vlag * vlag) + ((ha * temp) * temp)))
        if (predsq > presav)
            presav = predsq
            ksav = k
            stpsav = step
            ibdsav = isbd
        end
        @label L80
        k = (k + 1)
    end
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        temp = (xopt[((i__ - 1) + _P) + 1] + (stpsav * (xpt[(((ksav + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])))
        d__3 = su[((i__ - 1) + _P) + 1]
        d__1 = sl[((i__ - 1) + _P) + 1]
        d__2 = _min2(d__3, temp)
        xnew[((i__ - 1) + _P) + 1] = _max2(d__1, d__2)
        i__ = (i__ + 1)
    end
    if (ibdsav < 0)
        xnew[(((-ibdsav) - 1) + _P) + 1] = sl[(((-ibdsav) - 1) + _P) + 1]
    end
    if (ibdsav > 0)
        xnew[((ibdsav - 1) + _P) + 1] = su[((ibdsav - 1) + _P) + 1]
    end
    bigstp = (adelt[1] + adelt[1])
    iflag = 0
    @label L100
    wfixsq = zero
    ggfree[1] = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        w[((i__ - 1) + _P) + 1] = zero
        d__1 = (xopt[((i__ - 1) + _P) + 1] - sl[((i__ - 1) + _P) + 1])
        d__2 = glag[((i__ - 1) + _P) + 1]
        tempa = _min2(d__1, d__2)
        d__1 = (xopt[((i__ - 1) + _P) + 1] - su[((i__ - 1) + _P) + 1])
        d__2 = glag[((i__ - 1) + _P) + 1]
        tempb = _max2(d__1, d__2)
        if ((tempa > zero) || (tempb < zero))
            w[((i__ - 1) + _P) + 1] = bigstp
            d__1 = glag[((i__ - 1) + _P) + 1]
            ggfree[1] = (ggfree[1] + (d__1 * d__1))
        end
        i__ = (i__ + 1)
    end
    if (ggfree[1] == zero)
        cauchy[1] = zero
        @goto L200
    end
    @label L120
    temp = ((adelt[1] * adelt[1]) - wfixsq)
    if (temp > zero)
        wsqsav = wfixsq
        step = _sqrt((temp / ggfree[1]))
        ggfree[1] = zero
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            if (w[((i__ - 1) + _P) + 1] == bigstp)
                temp = (xopt[((i__ - 1) + _P) + 1] - (step * glag[((i__ - 1) + _P) + 1]))
                if (temp <= sl[((i__ - 1) + _P) + 1])
                    w[((i__ - 1) + _P) + 1] = (sl[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
                    d__1 = w[((i__ - 1) + _P) + 1]
                    wfixsq = (wfixsq + (d__1 * d__1))
                else
                    if (temp >= su[((i__ - 1) + _P) + 1])
                        w[((i__ - 1) + _P) + 1] = (su[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
                        d__1 = w[((i__ - 1) + _P) + 1]
                        wfixsq = (wfixsq + (d__1 * d__1))
                    else
                        d__1 = glag[((i__ - 1) + _P) + 1]
                        ggfree[1] = (ggfree[1] + (d__1 * d__1))
                    end
                end
            end
            i__ = (i__ + 1)
        end
        if ((wfixsq > wsqsav) && (ggfree[1] > zero))
            @goto L120
        end
    end
    gw = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        if (w[((i__ - 1) + _P) + 1] == bigstp)
            w[((i__ - 1) + _P) + 1] = ((-step) * glag[((i__ - 1) + _P) + 1])
            d__3 = su[((i__ - 1) + _P) + 1]
            d__4 = (xopt[((i__ - 1) + _P) + 1] + w[((i__ - 1) + _P) + 1])
            d__1 = sl[((i__ - 1) + _P) + 1]
            d__2 = _min2(d__3, d__4)
            xalt[((i__ - 1) + _P) + 1] = _max2(d__1, d__2)
        else
            if (w[((i__ - 1) + _P) + 1] == zero)
                xalt[((i__ - 1) + _P) + 1] = xopt[((i__ - 1) + _P) + 1]
            else
                if (glag[((i__ - 1) + _P) + 1] > zero)
                    xalt[((i__ - 1) + _P) + 1] = sl[((i__ - 1) + _P) + 1]
                else
                    xalt[((i__ - 1) + _P) + 1] = su[((i__ - 1) + _P) + 1]
                end
            end
        end
        gw = (gw + (glag[((i__ - 1) + _P) + 1] * w[((i__ - 1) + _P) + 1]))
        i__ = (i__ + 1)
    end
    curv[1] = zero
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        temp = zero
        i__2 = n[1]
        j = 1
        while (j <= i__2)
            temp = (temp + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * w[((j - 1) + _P) + 1]))
            j = (j + 1)
        end
        curv[1] = (curv[1] + ((hcol[((k - 1) + _P) + 1] * temp) * temp))
        k = (k + 1)
    end
    if (iflag == 1)
        curv[1] = (-curv[1])
    end
    if ((curv[1] > (-gw)) && (curv[1] < ((-const__) * gw)))
        scale = ((-gw) / curv[1])
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            temp = (xopt[((i__ - 1) + _P) + 1] + (scale * w[((i__ - 1) + _P) + 1]))
            d__3 = su[((i__ - 1) + _P) + 1]
            d__1 = sl[((i__ - 1) + _P) + 1]
            d__2 = _min2(d__3, temp)
            xalt[((i__ - 1) + _P) + 1] = _max2(d__1, d__2)
            i__ = (i__ + 1)
        end
        d__1 = ((half * gw) * scale)
        cauchy[1] = (d__1 * d__1)
    else
        d__1 = (gw + (half * curv[1]))
        cauchy[1] = (d__1 * d__1)
    end
    if (iflag == 0)
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            glag[((i__ - 1) + _P) + 1] = (-glag[((i__ - 1) + _P) + 1])
            w[(((n[1] + i__) - 1) + _P) + 1] = xalt[((i__ - 1) + _P) + 1]
            i__ = (i__ + 1)
        end
        csave = cauchy[1]
        iflag = 1
        @goto L100
    end
    if (csave > cauchy[1])
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            xalt[((i__ - 1) + _P) + 1] = w[(((n[1] + i__) - 1) + _P) + 1]
            i__ = (i__ + 1)
        end
        cauchy[1] = csave
    end
    @label L200
    return
end

function trsbox_(n, npt, xpt, xopt, gopt, hq, pq, sl, su, delta, xnew, d__, gnew, xbdi, s, hs, hred, dsq, crvmin)
    local angbd, angt, beta, blen, cth, d__1, d__2, d__3, d__4, delsq, dhd, dhs
    local dredg, dredsq, ds, ggsav, gredsq, half, i__, i__1, i__2, iact, ih, isav
    local itcsav, iterc, itermax, iu, j, k, nact, one, onemin, qred, rdnext, rdprev
    local redmax, rednew, redsav, resid, sdec, shs, sredg, ssq, stepsq, sth, stplen, temp
    local tempa, tempb, xpt_dim1, xpt_offset, xsav, xsum, zero
    isav = [0]
    temp = [0.0]
    iact = 0
    xsav = 0.0
    angbd = 0.0
    dredg = 0.0
    sredg = 0.0
    ggsav = 0.0
    dredsq = 0.0
    gredsq = 0.0
    itcsav = 0
    rdnext = 0.0
    itermax = 0
    xpt_dim1 = npt[1]
    xpt_offset = (1 + xpt_dim1)
    half = 0.5
    one = 1.0
    onemin = (-1.0)
    zero = 0.0
    iterc = 0
    nact = 0
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        xbdi[((i__ - 1) + _P) + 1] = zero
        if (xopt[((i__ - 1) + _P) + 1] <= sl[((i__ - 1) + _P) + 1])
            if (gopt[((i__ - 1) + _P) + 1] >= zero)
                xbdi[((i__ - 1) + _P) + 1] = onemin
            end
        else
            if (xopt[((i__ - 1) + _P) + 1] >= su[((i__ - 1) + _P) + 1])
                if (gopt[((i__ - 1) + _P) + 1] <= zero)
                    xbdi[((i__ - 1) + _P) + 1] = one
                end
            end
        end
        if (xbdi[((i__ - 1) + _P) + 1] != zero)
            nact = (nact + 1)
        end
        d__[((i__ - 1) + _P) + 1] = zero
        gnew[((i__ - 1) + _P) + 1] = gopt[((i__ - 1) + _P) + 1]
        i__ = (i__ + 1)
    end
    delsq = (delta[1] * delta[1])
    qred = zero
    crvmin[1] = onemin
    @label L20
    beta = zero
    @label L30
    stepsq = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        if (xbdi[((i__ - 1) + _P) + 1] != zero)
            s[((i__ - 1) + _P) + 1] = zero
        else
            if (beta == zero)
                s[((i__ - 1) + _P) + 1] = (-gnew[((i__ - 1) + _P) + 1])
            else
                s[((i__ - 1) + _P) + 1] = ((beta * s[((i__ - 1) + _P) + 1]) - gnew[((i__ - 1) + _P) + 1])
            end
        end
        d__1 = s[((i__ - 1) + _P) + 1]
        stepsq = (stepsq + (d__1 * d__1))
        i__ = (i__ + 1)
    end
    if (stepsq == zero)
        @goto L190
    end
    if (beta == zero)
        gredsq = stepsq
        itermax = ((iterc + n[1]) - nact)
    end
    if ((gredsq * delsq) <= ((qred * 0.0001) * qred))
        @goto L190
    end
    @goto L210
    @label L50
    resid = delsq
    ds = zero
    shs = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        if (xbdi[((i__ - 1) + _P) + 1] == zero)
            d__1 = d__[((i__ - 1) + _P) + 1]
            resid = (resid - (d__1 * d__1))
            ds = (ds + (s[((i__ - 1) + _P) + 1] * d__[((i__ - 1) + _P) + 1]))
            shs = (shs + (s[((i__ - 1) + _P) + 1] * hs[((i__ - 1) + _P) + 1]))
        end
        i__ = (i__ + 1)
    end
    if (resid <= zero)
        @goto L90
    end
    temp[1] = _sqrt(((stepsq * resid) + (ds * ds)))
    if (ds < zero)
        blen = ((temp[1] - ds) / stepsq)
    else
        blen = (resid / (temp[1] + ds))
    end
    stplen = blen
    if (shs > zero)
        d__1 = blen
        d__2 = (gredsq / shs)
        stplen = _min2(d__1, d__2)
    end
    iact = 0
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        if (s[((i__ - 1) + _P) + 1] != zero)
            xsum = (xopt[((i__ - 1) + _P) + 1] + d__[((i__ - 1) + _P) + 1])
            if (s[((i__ - 1) + _P) + 1] > zero)
                temp[1] = ((su[((i__ - 1) + _P) + 1] - xsum) / s[((i__ - 1) + _P) + 1])
            else
                temp[1] = ((sl[((i__ - 1) + _P) + 1] - xsum) / s[((i__ - 1) + _P) + 1])
            end
            if (temp[1] < stplen)
                stplen = temp[1]
                iact = i__
            end
        end
        i__ = (i__ + 1)
    end
    sdec = zero
    if (stplen > zero)
        iterc = (iterc + 1)
        temp[1] = (shs / stepsq)
        if ((iact == 0) && (temp[1] > zero))
            crvmin[1] = _min2(crvmin[1], temp[1])
            if (crvmin[1] == onemin)
                crvmin[1] = temp[1]
            end
        end
        ggsav = gredsq
        gredsq = zero
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            gnew[((i__ - 1) + _P) + 1] = (gnew[((i__ - 1) + _P) + 1] + (stplen * hs[((i__ - 1) + _P) + 1]))
            if (xbdi[((i__ - 1) + _P) + 1] == zero)
                d__1 = gnew[((i__ - 1) + _P) + 1]
                gredsq = (gredsq + (d__1 * d__1))
            end
            d__[((i__ - 1) + _P) + 1] = (d__[((i__ - 1) + _P) + 1] + (stplen * s[((i__ - 1) + _P) + 1]))
            i__ = (i__ + 1)
        end
        d__1 = (stplen * (ggsav - ((half * stplen) * shs)))
        sdec = _max2(d__1, zero)
        qred = (qred + sdec)
    end
    if (iact > 0)
        nact = (nact + 1)
        xbdi[((iact - 1) + _P) + 1] = one
        if (s[((iact - 1) + _P) + 1] < zero)
            xbdi[((iact - 1) + _P) + 1] = onemin
        end
        d__1 = d__[((iact - 1) + _P) + 1]
        delsq = (delsq - (d__1 * d__1))
        if (delsq <= zero)
            @goto L90
        end
        @goto L20
    end
    if (stplen < blen)
        if (iterc == itermax)
            @goto L190
        end
        if (sdec <= (qred * 0.01))
            @goto L190
        end
        beta = (gredsq / ggsav)
        @goto L30
    end
    @label L90
    crvmin[1] = zero
    @label L100
    if (nact >= (n[1] - 1))
        @goto L190
    end
    dredsq = zero
    dredg = zero
    gredsq = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        if (xbdi[((i__ - 1) + _P) + 1] == zero)
            d__1 = d__[((i__ - 1) + _P) + 1]
            dredsq = (dredsq + (d__1 * d__1))
            dredg = (dredg + (d__[((i__ - 1) + _P) + 1] * gnew[((i__ - 1) + _P) + 1]))
            d__1 = gnew[((i__ - 1) + _P) + 1]
            gredsq = (gredsq + (d__1 * d__1))
            s[((i__ - 1) + _P) + 1] = d__[((i__ - 1) + _P) + 1]
        else
            s[((i__ - 1) + _P) + 1] = zero
        end
        i__ = (i__ + 1)
    end
    itcsav = iterc
    @goto L210
    @label L120
    iterc = (iterc + 1)
    temp[1] = ((gredsq * dredsq) - (dredg * dredg))
    if (temp[1] <= ((qred * 0.0001) * qred))
        @goto L190
    end
    temp[1] = _sqrt(temp[1])
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        if (xbdi[((i__ - 1) + _P) + 1] == zero)
            s[((i__ - 1) + _P) + 1] = (((dredg * d__[((i__ - 1) + _P) + 1]) - (dredsq * gnew[((i__ - 1) + _P) + 1])) / temp[1])
        else
            s[((i__ - 1) + _P) + 1] = zero
        end
        i__ = (i__ + 1)
    end
    sredg = (-temp[1])
    angbd = one
    iact = 0
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        if (xbdi[((i__ - 1) + _P) + 1] == zero)
            tempa = ((xopt[((i__ - 1) + _P) + 1] + d__[((i__ - 1) + _P) + 1]) - sl[((i__ - 1) + _P) + 1])
            tempb = ((su[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1]) - d__[((i__ - 1) + _P) + 1])
            if (tempa <= zero)
                nact = (nact + 1)
                xbdi[((i__ - 1) + _P) + 1] = onemin
                @goto L100
            else
                if (tempb <= zero)
                    nact = (nact + 1)
                    xbdi[((i__ - 1) + _P) + 1] = one
                    @goto L100
                end
            end
            d__1 = d__[((i__ - 1) + _P) + 1]
            d__2 = s[((i__ - 1) + _P) + 1]
            ssq = ((d__1 * d__1) + (d__2 * d__2))
            d__1 = (xopt[((i__ - 1) + _P) + 1] - sl[((i__ - 1) + _P) + 1])
            temp[1] = (ssq - (d__1 * d__1))
            if (temp[1] > zero)
                temp[1] = (_sqrt(temp[1]) - s[((i__ - 1) + _P) + 1])
                if ((angbd * temp[1]) > tempa)
                    angbd = (tempa / temp[1])
                    iact = i__
                    xsav = onemin
                end
            end
            d__1 = (su[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
            temp[1] = (ssq - (d__1 * d__1))
            if (temp[1] > zero)
                temp[1] = (_sqrt(temp[1]) + s[((i__ - 1) + _P) + 1])
                if ((angbd * temp[1]) > tempb)
                    angbd = (tempb / temp[1])
                    iact = i__
                    xsav = one
                end
            end
        end
        i__ = (i__ + 1)
    end
    @goto L210
    @label L150
    shs = zero
    dhs = zero
    dhd = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        if (xbdi[((i__ - 1) + _P) + 1] == zero)
            shs = (shs + (s[((i__ - 1) + _P) + 1] * hs[((i__ - 1) + _P) + 1]))
            dhs = (dhs + (d__[((i__ - 1) + _P) + 1] * hs[((i__ - 1) + _P) + 1]))
            dhd = (dhd + (d__[((i__ - 1) + _P) + 1] * hred[((i__ - 1) + _P) + 1]))
        end
        i__ = (i__ + 1)
    end
    redmax = zero
    isav[1] = 0
    redsav = zero
    iu = trunc(Int, ((angbd * 17.0) + 3.1))
    i__1 = iu
    i__ = 1
    while (i__ <= i__1)
        angt = ((angbd * Float64(i__)) / Float64(iu))
        sth = ((angt + angt) / (one + (angt * angt)))
        temp[1] = (shs + (angt * (((angt * dhd) - dhs) - dhs)))
        rednew = (sth * (((angt * dredg) - sredg) - ((half * sth) * temp[1])))
        if (rednew > redmax)
            redmax = rednew
            isav[1] = i__
            rdprev = redsav
        else
            if (i__ == (isav[1] + 1))
                rdnext = rednew
            end
        end
        redsav = rednew
        i__ = (i__ + 1)
    end
    if (isav[1] == 0)
        @goto L190
    end
    if (isav[1] < iu)
        temp[1] = ((rdnext - rdprev) / (((redmax + redmax) - rdprev) - rdnext))
        angt = ((angbd * (Float64(isav[1]) + (half * temp[1]))) / Float64(iu))
    end
    cth = ((one - (angt * angt)) / (one + (angt * angt)))
    sth = ((angt + angt) / (one + (angt * angt)))
    temp[1] = (shs + (angt * (((angt * dhd) - dhs) - dhs)))
    sdec = (sth * (((angt * dredg) - sredg) - ((half * sth) * temp[1])))
    if (sdec <= zero)
        @goto L190
    end
    dredg = zero
    gredsq = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        gnew[((i__ - 1) + _P) + 1] = ((gnew[((i__ - 1) + _P) + 1] + ((cth - one) * hred[((i__ - 1) + _P) + 1])) + (sth * hs[((i__ - 1) + _P) + 1]))
        if (xbdi[((i__ - 1) + _P) + 1] == zero)
            d__[((i__ - 1) + _P) + 1] = ((cth * d__[((i__ - 1) + _P) + 1]) + (sth * s[((i__ - 1) + _P) + 1]))
            dredg = (dredg + (d__[((i__ - 1) + _P) + 1] * gnew[((i__ - 1) + _P) + 1]))
            d__1 = gnew[((i__ - 1) + _P) + 1]
            gredsq = (gredsq + (d__1 * d__1))
        end
        hred[((i__ - 1) + _P) + 1] = ((cth * hred[((i__ - 1) + _P) + 1]) + (sth * hs[((i__ - 1) + _P) + 1]))
        i__ = (i__ + 1)
    end
    qred = (qred + sdec)
    if ((iact > 0) && (isav[1] == iu))
        nact = (nact + 1)
        xbdi[((iact - 1) + _P) + 1] = xsav
        @goto L100
    end
    if (sdec > (qred * 0.01))
        @goto L120
    end
    @label L190
    dsq[1] = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        d__3 = (xopt[((i__ - 1) + _P) + 1] + d__[((i__ - 1) + _P) + 1])
        d__4 = su[((i__ - 1) + _P) + 1]
        d__1 = _min2(d__3, d__4)
        d__2 = sl[((i__ - 1) + _P) + 1]
        xnew[((i__ - 1) + _P) + 1] = _max2(d__1, d__2)
        if (xbdi[((i__ - 1) + _P) + 1] == onemin)
            xnew[((i__ - 1) + _P) + 1] = sl[((i__ - 1) + _P) + 1]
        end
        if (xbdi[((i__ - 1) + _P) + 1] == one)
            xnew[((i__ - 1) + _P) + 1] = su[((i__ - 1) + _P) + 1]
        end
        d__[((i__ - 1) + _P) + 1] = (xnew[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
        d__1 = d__[((i__ - 1) + _P) + 1]
        dsq[1] = (dsq[1] + (d__1 * d__1))
        i__ = (i__ + 1)
    end
    return
    @label L210
    ih = 0
    i__1 = n[1]
    j = 1
    while (j <= i__1)
        hs[((j - 1) + _P) + 1] = zero
        i__2 = j
        i__ = 1
        while (i__ <= i__2)
            ih = (ih + 1)
            if (i__ < j)
                hs[((j - 1) + _P) + 1] = (hs[((j - 1) + _P) + 1] + (hq[((ih - 1) + _P) + 1] * s[((i__ - 1) + _P) + 1]))
            end
            hs[((i__ - 1) + _P) + 1] = (hs[((i__ - 1) + _P) + 1] + (hq[((ih - 1) + _P) + 1] * s[((j - 1) + _P) + 1]))
            i__ = (i__ + 1)
        end
        j = (j + 1)
    end
    i__2 = npt[1]
    k = 1
    while (k <= i__2)
        if (pq[((k - 1) + _P) + 1] != zero)
            temp[1] = zero
            i__1 = n[1]
            j = 1
            while (j <= i__1)
                temp[1] = (temp[1] + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * s[((j - 1) + _P) + 1]))
                j = (j + 1)
            end
            temp[1] = (temp[1] * pq[((k - 1) + _P) + 1])
            i__1 = n[1]
            i__ = 1
            while (i__ <= i__1)
                hs[((i__ - 1) + _P) + 1] = (hs[((i__ - 1) + _P) + 1] + (temp[1] * xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1]))
                i__ = (i__ + 1)
            end
        end
        k = (k + 1)
    end
    if (crvmin[1] != zero)
        @goto L50
    end
    if (iterc > itcsav)
        @goto L150
    end
    i__2 = n[1]
    i__ = 1
    while (i__ <= i__2)
        hred[((i__ - 1) + _P) + 1] = hs[((i__ - 1) + _P) + 1]
        i__ = (i__ + 1)
    end
    @goto L120
end

function prelim_(n, npt, x, xl, xu, rhobeg, stop, calfun, calfun_data, xbase, xpt, fval, gopt, hq, pq, bmat, zmat, ndim, sl, su, kopt)
    local bmat_dim1, bmat_offset, d__1, d__2, d__3, d__4, diff, f, fbeg, half, i__, i__1
    local i__2, ih, ipt, itemp, j, jpt, k, nf, nfm, nfx, np, one
    local recip, rhosq, stepa, stepb, temp, two, xpt_dim1, xpt_offset, zero, zmat_dim1, zmat_offset
    nf = [0]
    nfm = [0]
    ipt = 0
    jpt = 0
    fbeg = 0.0
    stepa = 0.0
    stepb = 0.0
    zmat_dim1 = npt[1]
    zmat_offset = (1 + zmat_dim1)
    xpt_dim1 = npt[1]
    xpt_offset = (1 + xpt_dim1)
    bmat_dim1 = ndim[1]
    bmat_offset = (1 + bmat_dim1)
    half = 0.5
    one = 1.0
    two = 2.0
    zero = 0.0
    rhosq = (rhobeg[1] * rhobeg[1])
    recip = (one / rhosq)
    np = (n[1] + 1)
    i__1 = n[1]
    j = 1
    while (j <= i__1)
        xbase[((j - 1) + _P) + 1] = x[((j - 1) + _P) + 1]
        i__2 = npt[1]
        k = 1
        while (k <= i__2)
            xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] = zero
            k = (k + 1)
        end
        i__2 = ndim[1]
        i__ = 1
        while (i__ <= i__2)
            bmat[(((i__ + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = zero
            i__ = (i__ + 1)
        end
        j = (j + 1)
    end
    i__2 = fld((n[1] * np), 2)
    ih = 1
    while (ih <= i__2)
        hq[((ih - 1) + _P) + 1] = zero
        ih = (ih + 1)
    end
    i__2 = npt[1]
    k = 1
    while (k <= i__2)
        pq[((k - 1) + _P) + 1] = zero
        i__1 = (npt[1] - np)
        j = 1
        while (j <= i__1)
            zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1] = zero
            j = (j + 1)
        end
        k = (k + 1)
    end
    nf[1] = 0
    @label L50
    nfm[1] = nf[1]
    nfx = (nf[1] - n[1])
    nf[1] = (nf[1] + 1)
    if (nfm[1] <= (n[1] << 1))
        if ((nfm[1] >= 1) && (nfm[1] <= n[1]))
            stepa = rhobeg[1]
            if (su[((nfm[1] - 1) + _P) + 1] == zero)
                stepa = (-stepa)
            end
            xpt[(((nf[1] + (nfm[1] * xpt_dim1)) - xpt_offset) + _P) + 1] = stepa
        else
            if (nfm[1] > n[1])
                stepa = xpt[((((nf[1] - n[1]) + (nfx * xpt_dim1)) - xpt_offset) + _P) + 1]
                stepb = (-rhobeg[1])
                if (sl[((nfx - 1) + _P) + 1] == zero)
                    d__1 = (two * rhobeg[1])
                    d__2 = su[((nfx - 1) + _P) + 1]
                    stepb = _min2(d__1, d__2)
                end
                if (su[((nfx - 1) + _P) + 1] == zero)
                    d__1 = ((-two) * rhobeg[1])
                    d__2 = sl[((nfx - 1) + _P) + 1]
                    stepb = _max2(d__1, d__2)
                end
                xpt[(((nf[1] + (nfx * xpt_dim1)) - xpt_offset) + _P) + 1] = stepb
            end
        end
    else
        itemp = fld((nfm[1] - np), n[1])
        jpt = ((nfm[1] - (itemp * n[1])) - n[1])
        ipt = (jpt + itemp)
        if (ipt > n[1])
            itemp = jpt
            jpt = (ipt - n[1])
            ipt = itemp
        end
        xpt[(((nf[1] + (ipt * xpt_dim1)) - xpt_offset) + _P) + 1] = xpt[((((ipt + 1) + (ipt * xpt_dim1)) - xpt_offset) + _P) + 1]
        xpt[(((nf[1] + (jpt * xpt_dim1)) - xpt_offset) + _P) + 1] = xpt[((((jpt + 1) + (jpt * xpt_dim1)) - xpt_offset) + _P) + 1]
    end
    i__1 = n[1]
    j = 1
    while (j <= i__1)
        d__3 = xl[((j - 1) + _P) + 1]
        d__4 = (xbase[((j - 1) + _P) + 1] + xpt[(((nf[1] + (j * xpt_dim1)) - xpt_offset) + _P) + 1])
        d__1 = _max2(d__3, d__4)
        d__2 = xu[((j - 1) + _P) + 1]
        x[((j - 1) + _P) + 1] = _min2(d__1, d__2)
        if (xpt[(((nf[1] + (j * xpt_dim1)) - xpt_offset) + _P) + 1] == sl[((j - 1) + _P) + 1])
            x[((j - 1) + _P) + 1] = xl[((j - 1) + _P) + 1]
        end
        if (xpt[(((nf[1] + (j * xpt_dim1)) - xpt_offset) + _P) + 1] == su[((j - 1) + _P) + 1])
            x[((j - 1) + _P) + 1] = xu[((j - 1) + _P) + 1]
        end
        j = (j + 1)
    end
    stop.nevals += 1
    f = calfun(n[1], view(x, (1 - 1) + 1:lastindex(x)), calfun_data)
    fval[((nf[1] - 1) + _P) + 1] = f
    if (nf[1] == 1)
        fbeg = f
        kopt[1] = 1
    else
        if (f < fval[((kopt[1] - 1) + _P) + 1])
            kopt[1] = nf[1]
        end
    end
    if (nf[1] <= ((n[1] << 1) + 1))
        if ((nf[1] >= 2) && (nf[1] <= (n[1] + 1)))
            gopt[((nfm[1] - 1) + _P) + 1] = ((f - fbeg) / stepa)
            if (npt[1] < (nf[1] + n[1]))
                bmat[((((nfm[1] * bmat_dim1) + 1) - bmat_offset) + _P) + 1] = ((-one) / stepa)
                bmat[(((nf[1] + (nfm[1] * bmat_dim1)) - bmat_offset) + _P) + 1] = (one / stepa)
                bmat[((((npt[1] + nfm[1]) + (nfm[1] * bmat_dim1)) - bmat_offset) + _P) + 1] = ((-half) * rhosq)
            end
        else
            if (nf[1] >= (n[1] + 2))
                ih = fld((nfx * (nfx + 1)), 2)
                temp = ((f - fbeg) / stepb)
                diff = (stepb - stepa)
                hq[((ih - 1) + _P) + 1] = ((two * (temp - gopt[((nfx - 1) + _P) + 1])) / diff)
                gopt[((nfx - 1) + _P) + 1] = (((gopt[((nfx - 1) + _P) + 1] * stepb) - (temp * stepa)) / diff)
                if ((stepa * stepb) < zero)
                    if (f < fval[(((nf[1] - n[1]) - 1) + _P) + 1])
                        fval[((nf[1] - 1) + _P) + 1] = fval[(((nf[1] - n[1]) - 1) + _P) + 1]
                        fval[(((nf[1] - n[1]) - 1) + _P) + 1] = f
                        if (kopt[1] == nf[1])
                            kopt[1] = (nf[1] - n[1])
                        end
                        xpt[((((nf[1] - n[1]) + (nfx * xpt_dim1)) - xpt_offset) + _P) + 1] = stepb
                        xpt[(((nf[1] + (nfx * xpt_dim1)) - xpt_offset) + _P) + 1] = stepa
                    end
                end
                bmat[((((nfx * bmat_dim1) + 1) - bmat_offset) + _P) + 1] = ((-(stepa + stepb)) / (stepa * stepb))
                bmat[(((nf[1] + (nfx * bmat_dim1)) - bmat_offset) + _P) + 1] = ((-half) / xpt[((((nf[1] - n[1]) + (nfx * xpt_dim1)) - xpt_offset) + _P) + 1])
                bmat[((((nf[1] - n[1]) + (nfx * bmat_dim1)) - bmat_offset) + _P) + 1] = ((-bmat[((((nfx * bmat_dim1) + 1) - bmat_offset) + _P) + 1]) - bmat[(((nf[1] + (nfx * bmat_dim1)) - bmat_offset) + _P) + 1])
                zmat[((((nfx * zmat_dim1) + 1) - zmat_offset) + _P) + 1] = (_sqrt(two) / (stepa * stepb))
                zmat[(((nf[1] + (nfx * zmat_dim1)) - zmat_offset) + _P) + 1] = (_sqrt(half) / rhosq)
                zmat[((((nf[1] - n[1]) + (nfx * zmat_dim1)) - zmat_offset) + _P) + 1] = ((-zmat[((((nfx * zmat_dim1) + 1) - zmat_offset) + _P) + 1]) - zmat[(((nf[1] + (nfx * zmat_dim1)) - zmat_offset) + _P) + 1])
            end
        end
    else
        ih = (fld((ipt * (ipt - 1)), 2) + jpt)
        zmat[((((nfx * zmat_dim1) + 1) - zmat_offset) + _P) + 1] = recip
        zmat[(((nf[1] + (nfx * zmat_dim1)) - zmat_offset) + _P) + 1] = recip
        zmat[((((ipt + 1) + (nfx * zmat_dim1)) - zmat_offset) + _P) + 1] = (-recip)
        zmat[((((jpt + 1) + (nfx * zmat_dim1)) - zmat_offset) + _P) + 1] = (-recip)
        temp = (xpt[(((nf[1] + (ipt * xpt_dim1)) - xpt_offset) + _P) + 1] * xpt[(((nf[1] + (jpt * xpt_dim1)) - xpt_offset) + _P) + 1])
        hq[((ih - 1) + _P) + 1] = ((((fbeg - fval[(((ipt + 1) - 1) + _P) + 1]) - fval[(((jpt + 1) - 1) + _P) + 1]) + f) / temp)
    end
    if nlopt_stop_forced(stop)
        return (-5)
    else
        if (f < stop.minf_max)
            return 2
        else
            if nlopt_stop_evals(stop)
                return 5
            else
                if nlopt_stop_time(stop)
                    return 6
                end
            end
        end
    end
    if (nf[1] < npt[1])
        @goto L50
    end
    return 1
end

function bobyqb_(n, npt, x, xl, xu, rhobeg, rhoend, stop, calfun, calfun_data, minf, xbase, xpt, fval, xopt, gopt, hq, pq, bmat, zmat, ndim, sl, su, xnew, xalt, d__, vlag, w)
    local adelt, alpha, bdtest, bdtol, beta, biglsq, bmat_dim1, bmat_offset, bsum, cauchy, crvmin, curv
    local d__1, d__2, d__3, d__4, delsq, delta, den, denom, densav, diff, diffa, diffb
    local diffc, dist, distsq, dnorm, dsq, dx, errbig, f, fopt, fracsq, frhosq, fsave
    local gisq, gqsq, half, hdiag, i__, i__1, i__2, i__3, ih, ip, itest, j
    local jj, jp, k, kbase, knew, kopt, ksav, nfsav, nh, np, nptm, nresc
    local ntrits, one, pqold, ratio, rc, rc2, rho, scaden, sum, suma, sumb, sumpq
    local sumw, sumz, temp, ten, tenth, two, vquad, xoptsq, xpt_dim1, xpt_offset, zero, zmat_dim1
    local zmat_offset
    adelt = [0.0]
    alpha = [0.0]
    beta = [0.0]
    cauchy = [0.0]
    crvmin = [0.0]
    delta = [0.0]
    denom = [0.0]
    dsq = [0.0]
    errbig = [0.0]
    knew = [0]
    kopt = [0]
    diffc = 0.0
    alpha = [0.0]
    adelt = [0.0]
    ratio = 0.0
    cauchy = [0.0]
    rc = 1
    zmat_dim1 = npt[1]
    zmat_offset = (1 + zmat_dim1)
    xpt_dim1 = npt[1]
    xpt_offset = (1 + xpt_dim1)
    bmat_dim1 = ndim[1]
    bmat_offset = (1 + bmat_dim1)
    half = 0.5
    one = 1.0
    ten = 10.0
    tenth = 0.1
    two = 2.0
    zero = 0.0
    np = (n[1] + 1)
    nptm = (npt[1] - np)
    nh = fld((n[1] * np), 2)
    rc2 = prelim_(n, npt, view(x, (1 - 1) + 1:lastindex(x)), view(xl, (1 - 1) + 1:lastindex(xl)), view(xu, (1 - 1) + 1:lastindex(xu)), rhobeg, stop, calfun, calfun_data, view(xbase, (1 - 1) + 1:lastindex(xbase)), view(xpt, (xpt_offset - xpt_offset) + 1:lastindex(xpt)), view(fval, (1 - 1) + 1:lastindex(fval)), view(gopt, (1 - 1) + 1:lastindex(gopt)), view(hq, (1 - 1) + 1:lastindex(hq)), view(pq, (1 - 1) + 1:lastindex(pq)), view(bmat, (bmat_offset - bmat_offset) + 1:lastindex(bmat)), view(zmat, (zmat_offset - zmat_offset) + 1:lastindex(zmat)), ndim, view(sl, (1 - 1) + 1:lastindex(sl)), view(su, (1 - 1) + 1:lastindex(su)), kopt)
    xoptsq = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        xopt[((i__ - 1) + _P) + 1] = xpt[(((kopt[1] + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1]
        d__1 = xopt[((i__ - 1) + _P) + 1]
        xoptsq = (xoptsq + (d__1 * d__1))
        i__ = (i__ + 1)
    end
    fsave = fval[((1 - 1) + _P) + 1]
    if (rc2 != 1)
        rc = rc2
        @goto L720
    end
    kbase = 1
    rho = rhobeg[1]
    delta[1] = rho
    nresc = stop.nevals
    ntrits = 0
    diffa = zero
    diffb = zero
    itest = 0
    nfsav = stop.nevals
    @label L20
    if (kopt[1] != kbase)
        ih = 0
        i__1 = n[1]
        j = 1
        while (j <= i__1)
            i__2 = j
            i__ = 1
            while (i__ <= i__2)
                ih = (ih + 1)
                if (i__ < j)
                    gopt[((j - 1) + _P) + 1] = (gopt[((j - 1) + _P) + 1] + (hq[((ih - 1) + _P) + 1] * xopt[((i__ - 1) + _P) + 1]))
                end
                gopt[((i__ - 1) + _P) + 1] = (gopt[((i__ - 1) + _P) + 1] + (hq[((ih - 1) + _P) + 1] * xopt[((j - 1) + _P) + 1]))
                i__ = (i__ + 1)
            end
            j = (j + 1)
        end
        if (stop.nevals > npt[1])
            i__2 = npt[1]
            k = 1
            while (k <= i__2)
                temp = zero
                i__1 = n[1]
                j = 1
                while (j <= i__1)
                    temp = (temp + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * xopt[((j - 1) + _P) + 1]))
                    j = (j + 1)
                end
                temp = (pq[((k - 1) + _P) + 1] * temp)
                i__1 = n[1]
                i__ = 1
                while (i__ <= i__1)
                    gopt[((i__ - 1) + _P) + 1] = (gopt[((i__ - 1) + _P) + 1] + (temp * xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1]))
                    i__ = (i__ + 1)
                end
                k = (k + 1)
            end
        end
    end
    @label L60
    trsbox_(n, npt, view(xpt, (xpt_offset - xpt_offset) + 1:lastindex(xpt)), view(xopt, (1 - 1) + 1:lastindex(xopt)), view(gopt, (1 - 1) + 1:lastindex(gopt)), view(hq, (1 - 1) + 1:lastindex(hq)), view(pq, (1 - 1) + 1:lastindex(pq)), view(sl, (1 - 1) + 1:lastindex(sl)), view(su, (1 - 1) + 1:lastindex(su)), delta, view(xnew, (1 - 1) + 1:lastindex(xnew)), view(d__, (1 - 1) + 1:lastindex(d__)), view(w, (1 - 1) + 1:lastindex(w)), view(w, (np - 1) + 1:lastindex(w)), view(w, ((np + n[1]) - 1) + 1:lastindex(w)), view(w, ((np + (n[1] << 1)) - 1) + 1:lastindex(w)), view(w, ((np + (n[1] * 3)) - 1) + 1:lastindex(w)), dsq, crvmin)
    d__1 = delta[1]
    d__2 = _sqrt(dsq[1])
    dnorm = _min2(d__1, d__2)
    if (dnorm < (half * rho))
        ntrits = (-1)
        d__1 = (ten * rho)
        distsq = (d__1 * d__1)
        if (stop.nevals <= (nfsav + 2))
            @goto L650
        end
        d__1 = _max2(diffa, diffb)
        errbig[1] = _max2(d__1, diffc)
        frhosq = ((rho * 0.125) * rho)
        if ((crvmin[1] > zero) && (errbig[1] > (frhosq * crvmin[1])))
            @goto L650
        end
        bdtol = (errbig[1] / rho)
        i__1 = n[1]
        j = 1
        while (j <= i__1)
            bdtest = bdtol
            if (xnew[((j - 1) + _P) + 1] == sl[((j - 1) + _P) + 1])
                bdtest = w[((j - 1) + _P) + 1]
            end
            if (xnew[((j - 1) + _P) + 1] == su[((j - 1) + _P) + 1])
                bdtest = (-w[((j - 1) + _P) + 1])
            end
            if (bdtest < bdtol)
                curv = hq[((fld((j + (j * j)), 2) - 1) + _P) + 1]
                i__2 = npt[1]
                k = 1
                while (k <= i__2)
                    d__1 = xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1]
                    curv = (curv + (pq[((k - 1) + _P) + 1] * (d__1 * d__1)))
                    k = (k + 1)
                end
                bdtest = (bdtest + ((half * curv) * rho))
                if (bdtest < bdtol)
                    @goto L650
                end
            end
            j = (j + 1)
        end
        @goto L680
    end
    ntrits = (ntrits + 1)
    @label L90
    if (dsq[1] <= (xoptsq * 0.001))
        fracsq = (xoptsq * 0.25)
        sumpq = zero
        i__1 = npt[1]
        k = 1
        while (k <= i__1)
            sumpq = (sumpq + pq[((k - 1) + _P) + 1])
            sum = ((-half) * xoptsq)
            i__2 = n[1]
            i__ = 1
            while (i__ <= i__2)
                sum = (sum + (xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1] * xopt[((i__ - 1) + _P) + 1]))
                i__ = (i__ + 1)
            end
            w[(((npt[1] + k) - 1) + _P) + 1] = sum
            temp = (fracsq - (half * sum))
            i__2 = n[1]
            i__ = 1
            while (i__ <= i__2)
                w[((i__ - 1) + _P) + 1] = bmat[(((k + (i__ * bmat_dim1)) - bmat_offset) + _P) + 1]
                vlag[((i__ - 1) + _P) + 1] = ((sum * xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1]) + (temp * xopt[((i__ - 1) + _P) + 1]))
                ip = (npt[1] + i__)
                i__3 = i__
                j = 1
                while (j <= i__3)
                    bmat[(((ip + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = ((bmat[(((ip + (j * bmat_dim1)) - bmat_offset) + _P) + 1] + (w[((i__ - 1) + _P) + 1] * vlag[((j - 1) + _P) + 1])) + (vlag[((i__ - 1) + _P) + 1] * w[((j - 1) + _P) + 1]))
                    j = (j + 1)
                end
                i__ = (i__ + 1)
            end
            k = (k + 1)
        end
        i__3 = nptm
        jj = 1
        while (jj <= i__3)
            sumz = zero
            sumw = zero
            i__2 = npt[1]
            k = 1
            while (k <= i__2)
                sumz = (sumz + zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1])
                vlag[((k - 1) + _P) + 1] = (w[(((npt[1] + k) - 1) + _P) + 1] * zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1])
                sumw = (sumw + vlag[((k - 1) + _P) + 1])
                k = (k + 1)
            end
            i__2 = n[1]
            j = 1
            while (j <= i__2)
                sum = (((fracsq * sumz) - (half * sumw)) * xopt[((j - 1) + _P) + 1])
                i__1 = npt[1]
                k = 1
                while (k <= i__1)
                    sum = (sum + (vlag[((k - 1) + _P) + 1] * xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1]))
                    k = (k + 1)
                end
                w[((j - 1) + _P) + 1] = sum
                i__1 = npt[1]
                k = 1
                while (k <= i__1)
                    bmat[(((k + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = (bmat[(((k + (j * bmat_dim1)) - bmat_offset) + _P) + 1] + (sum * zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1]))
                    k = (k + 1)
                end
                j = (j + 1)
            end
            i__1 = n[1]
            i__ = 1
            while (i__ <= i__1)
                ip = (i__ + npt[1])
                temp = w[((i__ - 1) + _P) + 1]
                i__2 = i__
                j = 1
                while (j <= i__2)
                    bmat[(((ip + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = (bmat[(((ip + (j * bmat_dim1)) - bmat_offset) + _P) + 1] + (temp * w[((j - 1) + _P) + 1]))
                    j = (j + 1)
                end
                i__ = (i__ + 1)
            end
            jj = (jj + 1)
        end
        ih = 0
        i__2 = n[1]
        j = 1
        while (j <= i__2)
            w[((j - 1) + _P) + 1] = (((-half) * sumpq) * xopt[((j - 1) + _P) + 1])
            i__1 = npt[1]
            k = 1
            while (k <= i__1)
                w[((j - 1) + _P) + 1] = (w[((j - 1) + _P) + 1] + (pq[((k - 1) + _P) + 1] * xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1]))
                xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] = (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] - xopt[((j - 1) + _P) + 1])
                k = (k + 1)
            end
            i__1 = j
            i__ = 1
            while (i__ <= i__1)
                ih = (ih + 1)
                hq[((ih - 1) + _P) + 1] = ((hq[((ih - 1) + _P) + 1] + (w[((i__ - 1) + _P) + 1] * xopt[((j - 1) + _P) + 1])) + (xopt[((i__ - 1) + _P) + 1] * w[((j - 1) + _P) + 1]))
                bmat[((((npt[1] + i__) + (j * bmat_dim1)) - bmat_offset) + _P) + 1] = bmat[((((npt[1] + j) + (i__ * bmat_dim1)) - bmat_offset) + _P) + 1]
                i__ = (i__ + 1)
            end
            j = (j + 1)
        end
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            xbase[((i__ - 1) + _P) + 1] = (xbase[((i__ - 1) + _P) + 1] + xopt[((i__ - 1) + _P) + 1])
            xnew[((i__ - 1) + _P) + 1] = (xnew[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
            sl[((i__ - 1) + _P) + 1] = (sl[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
            su[((i__ - 1) + _P) + 1] = (su[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
            xopt[((i__ - 1) + _P) + 1] = zero
            i__ = (i__ + 1)
        end
        xoptsq = zero
    end
    if (ntrits == 0)
        @goto L210
    end
    @goto L230
    @label L190
    nfsav = stop.nevals
    kbase = kopt[1]
    rc2 = rescue_(n, npt, view(xl, (1 - 1) + 1:lastindex(xl)), view(xu, (1 - 1) + 1:lastindex(xu)), stop, calfun, calfun_data, view(xbase, (1 - 1) + 1:lastindex(xbase)), view(xpt, (xpt_offset - xpt_offset) + 1:lastindex(xpt)), view(fval, (1 - 1) + 1:lastindex(fval)), view(xopt, (1 - 1) + 1:lastindex(xopt)), view(gopt, (1 - 1) + 1:lastindex(gopt)), view(hq, (1 - 1) + 1:lastindex(hq)), view(pq, (1 - 1) + 1:lastindex(pq)), view(bmat, (bmat_offset - bmat_offset) + 1:lastindex(bmat)), view(zmat, (zmat_offset - zmat_offset) + 1:lastindex(zmat)), ndim, view(sl, (1 - 1) + 1:lastindex(sl)), view(su, (1 - 1) + 1:lastindex(su)), delta, kopt, view(vlag, (1 - 1) + 1:lastindex(vlag)), view(w, (1 - 1) + 1:lastindex(w)), view(w, ((n[1] + np) - 1) + 1:lastindex(w)), view(w, ((ndim[1] + np) - 1) + 1:lastindex(w)))
    xoptsq = zero
    if (kopt[1] != kbase)
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            xopt[((i__ - 1) + _P) + 1] = xpt[(((kopt[1] + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1]
            d__1 = xopt[((i__ - 1) + _P) + 1]
            xoptsq = (xoptsq + (d__1 * d__1))
            i__ = (i__ + 1)
        end
    end
    if (rc2 != 1)
        rc = rc2
        @goto L720
    end
    nresc = stop.nevals
    if (nfsav < stop.nevals)
        nfsav = stop.nevals
        @goto L20
    end
    if (ntrits > 0)
        @goto L60
    end
    @label L210
    altmov_(n, npt, view(xpt, (xpt_offset - xpt_offset) + 1:lastindex(xpt)), view(xopt, (1 - 1) + 1:lastindex(xopt)), view(bmat, (bmat_offset - bmat_offset) + 1:lastindex(bmat)), view(zmat, (zmat_offset - zmat_offset) + 1:lastindex(zmat)), ndim, view(sl, (1 - 1) + 1:lastindex(sl)), view(su, (1 - 1) + 1:lastindex(su)), kopt, knew, adelt, view(xnew, (1 - 1) + 1:lastindex(xnew)), view(xalt, (1 - 1) + 1:lastindex(xalt)), alpha, cauchy, view(w, (1 - 1) + 1:lastindex(w)), view(w, (np - 1) + 1:lastindex(w)), view(w, ((ndim[1] + 1) - 1) + 1:lastindex(w)))
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        d__[((i__ - 1) + _P) + 1] = (xnew[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
        i__ = (i__ + 1)
    end
    @label L230
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        suma = zero
        sumb = zero
        sum = zero
        i__2 = n[1]
        j = 1
        while (j <= i__2)
            suma = (suma + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * d__[((j - 1) + _P) + 1]))
            sumb = (sumb + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * xopt[((j - 1) + _P) + 1]))
            sum = (sum + (bmat[(((k + (j * bmat_dim1)) - bmat_offset) + _P) + 1] * d__[((j - 1) + _P) + 1]))
            j = (j + 1)
        end
        w[((k - 1) + _P) + 1] = (suma * ((half * suma) + sumb))
        vlag[((k - 1) + _P) + 1] = sum
        w[(((npt[1] + k) - 1) + _P) + 1] = suma
        k = (k + 1)
    end
    beta[1] = zero
    i__1 = nptm
    jj = 1
    while (jj <= i__1)
        sum = zero
        i__2 = npt[1]
        k = 1
        while (k <= i__2)
            sum = (sum + (zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1] * w[((k - 1) + _P) + 1]))
            k = (k + 1)
        end
        beta[1] = (beta[1] - (sum * sum))
        i__2 = npt[1]
        k = 1
        while (k <= i__2)
            vlag[((k - 1) + _P) + 1] = (vlag[((k - 1) + _P) + 1] + (sum * zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1]))
            k = (k + 1)
        end
        jj = (jj + 1)
    end
    dsq[1] = zero
    bsum = zero
    dx = zero
    i__2 = n[1]
    j = 1
    while (j <= i__2)
        d__1 = d__[((j - 1) + _P) + 1]
        dsq[1] = (dsq[1] + (d__1 * d__1))
        sum = zero
        i__1 = npt[1]
        k = 1
        while (k <= i__1)
            sum = (sum + (w[((k - 1) + _P) + 1] * bmat[(((k + (j * bmat_dim1)) - bmat_offset) + _P) + 1]))
            k = (k + 1)
        end
        bsum = (bsum + (sum * d__[((j - 1) + _P) + 1]))
        jp = (npt[1] + j)
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            sum = (sum + (bmat[(((jp + (i__ * bmat_dim1)) - bmat_offset) + _P) + 1] * d__[((i__ - 1) + _P) + 1]))
            i__ = (i__ + 1)
        end
        vlag[((jp - 1) + _P) + 1] = sum
        bsum = (bsum + (sum * d__[((j - 1) + _P) + 1]))
        dx = (dx + (d__[((j - 1) + _P) + 1] * xopt[((j - 1) + _P) + 1]))
        j = (j + 1)
    end
    beta[1] = ((((dx * dx) + (dsq[1] * (((xoptsq + dx) + dx) + (half * dsq[1])))) + beta[1]) - bsum)
    vlag[((kopt[1] - 1) + _P) + 1] = (vlag[((kopt[1] - 1) + _P) + 1] + one)
    if (ntrits == 0)
        d__1 = vlag[((knew[1] - 1) + _P) + 1]
        denom[1] = ((d__1 * d__1) + (alpha[1] * beta[1]))
        if ((denom[1] < cauchy[1]) && (cauchy[1] > zero))
            i__2 = n[1]
            i__ = 1
            while (i__ <= i__2)
                xnew[((i__ - 1) + _P) + 1] = xalt[((i__ - 1) + _P) + 1]
                d__[((i__ - 1) + _P) + 1] = (xnew[((i__ - 1) + _P) + 1] - xopt[((i__ - 1) + _P) + 1])
                i__ = (i__ + 1)
            end
            cauchy[1] = zero
            @goto L230
        end
        d__1 = vlag[((knew[1] - 1) + _P) + 1]
        if (denom[1] <= (half * (d__1 * d__1)))
            if (stop.nevals > nresc)
                @goto L190
            end
            rc = (-4)
            @goto L720
        end
    else
        delsq = (delta[1] * delta[1])
        scaden = zero
        biglsq = zero
        knew[1] = 0
        i__2 = npt[1]
        k = 1
        while (k <= i__2)
            if (k == kopt[1])
                @goto L350
            end
            hdiag = zero
            i__1 = nptm
            jj = 1
            while (jj <= i__1)
                d__1 = zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1]
                hdiag = (hdiag + (d__1 * d__1))
                jj = (jj + 1)
            end
            d__1 = vlag[((k - 1) + _P) + 1]
            den = ((beta[1] * hdiag) + (d__1 * d__1))
            distsq = zero
            i__1 = n[1]
            j = 1
            while (j <= i__1)
                d__1 = (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] - xopt[((j - 1) + _P) + 1])
                distsq = (distsq + (d__1 * d__1))
                j = (j + 1)
            end
            d__3 = (distsq / delsq)
            d__1 = one
            d__2 = (d__3 * d__3)
            temp = _max2(d__1, d__2)
            if ((temp * den) > scaden)
                scaden = (temp * den)
                knew[1] = k
                denom[1] = den
            end
            d__3 = vlag[((k - 1) + _P) + 1]
            d__1 = biglsq
            d__2 = (temp * (d__3 * d__3))
            biglsq = _max2(d__1, d__2)
            @label L350
            k = (k + 1)
        end
        if (scaden <= (half * biglsq))
            if (stop.nevals > nresc)
                @goto L190
            end
            rc = (-4)
            @goto L720
        end
    end
    @label L360
    i__2 = n[1]
    i__ = 1
    while (i__ <= i__2)
        d__3 = xl[((i__ - 1) + _P) + 1]
        d__4 = (xbase[((i__ - 1) + _P) + 1] + xnew[((i__ - 1) + _P) + 1])
        d__1 = _max2(d__3, d__4)
        d__2 = xu[((i__ - 1) + _P) + 1]
        x[((i__ - 1) + _P) + 1] = _min2(d__1, d__2)
        if (xnew[((i__ - 1) + _P) + 1] == sl[((i__ - 1) + _P) + 1])
            x[((i__ - 1) + _P) + 1] = xl[((i__ - 1) + _P) + 1]
        end
        if (xnew[((i__ - 1) + _P) + 1] == su[((i__ - 1) + _P) + 1])
            x[((i__ - 1) + _P) + 1] = xu[((i__ - 1) + _P) + 1]
        end
        i__ = (i__ + 1)
    end
    if nlopt_stop_forced(stop)
        rc = (-5)
    else
        if nlopt_stop_evals(stop)
            rc = 5
        else
            if nlopt_stop_time(stop)
                rc = 6
            end
        end
    end
    if (rc != 1)
        @goto L720
    end
    stop.nevals += 1
    f = calfun(n[1], view(x, (1 - 1) + 1:lastindex(x)), calfun_data)
    if (ntrits == (-1))
        fsave = f
        rc = 4
        if (fsave < fval[((kopt[1] - 1) + _P) + 1])
            minf[1] = f
            return rc
        end
        @goto L720
    end
    if (f < stop.minf_max)
        minf[1] = f
        return 2
    end
    fopt = fval[((kopt[1] - 1) + _P) + 1]
    vquad = zero
    ih = 0
    i__2 = n[1]
    j = 1
    while (j <= i__2)
        vquad = (vquad + (d__[((j - 1) + _P) + 1] * gopt[((j - 1) + _P) + 1]))
        i__1 = j
        i__ = 1
        while (i__ <= i__1)
            ih = (ih + 1)
            temp = (d__[((i__ - 1) + _P) + 1] * d__[((j - 1) + _P) + 1])
            if (i__ == j)
                temp = (half * temp)
            end
            vquad = (vquad + (hq[((ih - 1) + _P) + 1] * temp))
            i__ = (i__ + 1)
        end
        j = (j + 1)
    end
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        d__1 = w[(((npt[1] + k) - 1) + _P) + 1]
        vquad = (vquad + ((half * pq[((k - 1) + _P) + 1]) * (d__1 * d__1)))
        k = (k + 1)
    end
    diff = ((f - fopt) - vquad)
    diffc = diffb
    diffb = diffa
    diffa = abs(diff)
    if (dnorm > rho)
        nfsav = stop.nevals
    end
    if (ntrits > 0)
        if (vquad >= zero)
            rc = (-4)
            @goto L720
        end
        ratio = ((f - fopt) / vquad)
        if (ratio <= tenth)
            d__1 = (half * delta[1])
            delta[1] = _min2(d__1, dnorm)
        else
            if (ratio <= 0.7)
                d__1 = (half * delta[1])
                delta[1] = _max2(d__1, dnorm)
            else
                d__1 = (half * delta[1])
                d__2 = (dnorm + dnorm)
                delta[1] = _max2(d__1, d__2)
            end
        end
        if (delta[1] <= (rho * 1.5))
            delta[1] = rho
        end
        if (f < fopt)
            ksav = knew[1]
            densav = denom[1]
            delsq = (delta[1] * delta[1])
            scaden = zero
            biglsq = zero
            knew[1] = 0
            i__1 = npt[1]
            k = 1
            while (k <= i__1)
                hdiag = zero
                i__2 = nptm
                jj = 1
                while (jj <= i__2)
                    d__1 = zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1]
                    hdiag = (hdiag + (d__1 * d__1))
                    jj = (jj + 1)
                end
                d__1 = vlag[((k - 1) + _P) + 1]
                den = ((beta[1] * hdiag) + (d__1 * d__1))
                distsq = zero
                i__2 = n[1]
                j = 1
                while (j <= i__2)
                    d__1 = (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] - xnew[((j - 1) + _P) + 1])
                    distsq = (distsq + (d__1 * d__1))
                    j = (j + 1)
                end
                d__3 = (distsq / delsq)
                d__1 = one
                d__2 = (d__3 * d__3)
                temp = _max2(d__1, d__2)
                if ((temp * den) > scaden)
                    scaden = (temp * den)
                    knew[1] = k
                    denom[1] = den
                end
                d__3 = vlag[((k - 1) + _P) + 1]
                d__1 = biglsq
                d__2 = (temp * (d__3 * d__3))
                biglsq = _max2(d__1, d__2)
                k = (k + 1)
            end
            if (scaden <= (half * biglsq))
                knew[1] = ksav
                denom[1] = densav
            end
        end
    end
    update_(n, npt, view(bmat, (bmat_offset - bmat_offset) + 1:lastindex(bmat)), view(zmat, (zmat_offset - zmat_offset) + 1:lastindex(zmat)), ndim, view(vlag, (1 - 1) + 1:lastindex(vlag)), beta, denom, knew, view(w, (1 - 1) + 1:lastindex(w)))
    ih = 0
    pqold = pq[((knew[1] - 1) + _P) + 1]
    pq[((knew[1] - 1) + _P) + 1] = zero
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        temp = (pqold * xpt[(((knew[1] + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1])
        i__2 = i__
        j = 1
        while (j <= i__2)
            ih = (ih + 1)
            hq[((ih - 1) + _P) + 1] = (hq[((ih - 1) + _P) + 1] + (temp * xpt[(((knew[1] + (j * xpt_dim1)) - xpt_offset) + _P) + 1]))
            j = (j + 1)
        end
        i__ = (i__ + 1)
    end
    i__2 = nptm
    jj = 1
    while (jj <= i__2)
        temp = (diff * zmat[(((knew[1] + (jj * zmat_dim1)) - zmat_offset) + _P) + 1])
        i__1 = npt[1]
        k = 1
        while (k <= i__1)
            pq[((k - 1) + _P) + 1] = (pq[((k - 1) + _P) + 1] + (temp * zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1]))
            k = (k + 1)
        end
        jj = (jj + 1)
    end
    fval[((knew[1] - 1) + _P) + 1] = f
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        xpt[(((knew[1] + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1] = xnew[((i__ - 1) + _P) + 1]
        w[((i__ - 1) + _P) + 1] = bmat[(((knew[1] + (i__ * bmat_dim1)) - bmat_offset) + _P) + 1]
        i__ = (i__ + 1)
    end
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        suma = zero
        i__2 = nptm
        jj = 1
        while (jj <= i__2)
            suma = (suma + (zmat[(((knew[1] + (jj * zmat_dim1)) - zmat_offset) + _P) + 1] * zmat[(((k + (jj * zmat_dim1)) - zmat_offset) + _P) + 1]))
            jj = (jj + 1)
        end
        if nlopt_isinf(suma)
            rc = (-4)
            @goto L720
        end
        sumb = zero
        i__2 = n[1]
        j = 1
        while (j <= i__2)
            sumb = (sumb + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * xopt[((j - 1) + _P) + 1]))
            j = (j + 1)
        end
        temp = (suma * sumb)
        i__2 = n[1]
        i__ = 1
        while (i__ <= i__2)
            w[((i__ - 1) + _P) + 1] = (w[((i__ - 1) + _P) + 1] + (temp * xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1]))
            i__ = (i__ + 1)
        end
        k = (k + 1)
    end
    i__2 = n[1]
    i__ = 1
    while (i__ <= i__2)
        gopt[((i__ - 1) + _P) + 1] = (gopt[((i__ - 1) + _P) + 1] + (diff * w[((i__ - 1) + _P) + 1]))
        i__ = (i__ + 1)
    end
    if (f < fopt)
        kopt[1] = knew[1]
        xoptsq = zero
        ih = 0
        i__2 = n[1]
        j = 1
        while (j <= i__2)
            xopt[((j - 1) + _P) + 1] = xnew[((j - 1) + _P) + 1]
            d__1 = xopt[((j - 1) + _P) + 1]
            xoptsq = (xoptsq + (d__1 * d__1))
            i__1 = j
            i__ = 1
            while (i__ <= i__1)
                ih = (ih + 1)
                if (i__ < j)
                    gopt[((j - 1) + _P) + 1] = (gopt[((j - 1) + _P) + 1] + (hq[((ih - 1) + _P) + 1] * d__[((i__ - 1) + _P) + 1]))
                end
                gopt[((i__ - 1) + _P) + 1] = (gopt[((i__ - 1) + _P) + 1] + (hq[((ih - 1) + _P) + 1] * d__[((j - 1) + _P) + 1]))
                i__ = (i__ + 1)
            end
            j = (j + 1)
        end
        i__1 = npt[1]
        k = 1
        while (k <= i__1)
            temp = zero
            i__2 = n[1]
            j = 1
            while (j <= i__2)
                temp = (temp + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * d__[((j - 1) + _P) + 1]))
                j = (j + 1)
            end
            temp = (pq[((k - 1) + _P) + 1] * temp)
            i__2 = n[1]
            i__ = 1
            while (i__ <= i__2)
                gopt[((i__ - 1) + _P) + 1] = (gopt[((i__ - 1) + _P) + 1] + (temp * xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1]))
                i__ = (i__ + 1)
            end
            k = (k + 1)
        end
        if nlopt_stop_ftol(stop, f, fopt)
            rc = 3
            @goto L720
        end
    end
    if (ntrits > 0)
        i__2 = npt[1]
        k = 1
        while (k <= i__2)
            vlag[((k - 1) + _P) + 1] = (fval[((k - 1) + _P) + 1] - fval[((kopt[1] - 1) + _P) + 1])
            w[((k - 1) + _P) + 1] = zero
            k = (k + 1)
        end
        i__2 = nptm
        j = 1
        while (j <= i__2)
            sum = zero
            i__1 = npt[1]
            k = 1
            while (k <= i__1)
                sum = (sum + (zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1] * vlag[((k - 1) + _P) + 1]))
                k = (k + 1)
            end
            i__1 = npt[1]
            k = 1
            while (k <= i__1)
                w[((k - 1) + _P) + 1] = (w[((k - 1) + _P) + 1] + (sum * zmat[(((k + (j * zmat_dim1)) - zmat_offset) + _P) + 1]))
                k = (k + 1)
            end
            j = (j + 1)
        end
        i__1 = npt[1]
        k = 1
        while (k <= i__1)
            sum = zero
            i__2 = n[1]
            j = 1
            while (j <= i__2)
                sum = (sum + (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] * xopt[((j - 1) + _P) + 1]))
                j = (j + 1)
            end
            w[(((k + npt[1]) - 1) + _P) + 1] = w[((k - 1) + _P) + 1]
            w[((k - 1) + _P) + 1] = (sum * w[((k - 1) + _P) + 1])
            k = (k + 1)
        end
        gqsq = zero
        gisq = zero
        i__1 = n[1]
        i__ = 1
        while (i__ <= i__1)
            sum = zero
            i__2 = npt[1]
            k = 1
            while (k <= i__2)
                sum = ((sum + (bmat[(((k + (i__ * bmat_dim1)) - bmat_offset) + _P) + 1] * vlag[((k - 1) + _P) + 1])) + (xpt[(((k + (i__ * xpt_dim1)) - xpt_offset) + _P) + 1] * w[((k - 1) + _P) + 1]))
                k = (k + 1)
            end
            if (xopt[((i__ - 1) + _P) + 1] == sl[((i__ - 1) + _P) + 1])
                d__2 = zero
                d__3 = gopt[((i__ - 1) + _P) + 1]
                d__1 = _min2(d__2, d__3)
                gqsq = (gqsq + (d__1 * d__1))
                d__1 = _min2(zero, sum)
                gisq = (gisq + (d__1 * d__1))
            else
                if (xopt[((i__ - 1) + _P) + 1] == su[((i__ - 1) + _P) + 1])
                    d__2 = zero
                    d__3 = gopt[((i__ - 1) + _P) + 1]
                    d__1 = _max2(d__2, d__3)
                    gqsq = (gqsq + (d__1 * d__1))
                    d__1 = _max2(zero, sum)
                    gisq = (gisq + (d__1 * d__1))
                else
                    d__1 = gopt[((i__ - 1) + _P) + 1]
                    gqsq = (gqsq + (d__1 * d__1))
                    gisq = (gisq + (sum * sum))
                end
            end
            vlag[(((npt[1] + i__) - 1) + _P) + 1] = sum
            i__ = (i__ + 1)
        end
        itest = (itest + 1)
        if (gqsq < (ten * gisq))
            itest = 0
        end
        if (itest >= 3)
            i__1 = trunc(Int, _max2(npt[1], nh))
            i__ = 1
            while (i__ <= i__1)
                if (i__ <= n[1])
                    gopt[((i__ - 1) + _P) + 1] = vlag[(((npt[1] + i__) - 1) + _P) + 1]
                end
                if (i__ <= npt[1])
                    pq[((i__ - 1) + _P) + 1] = w[(((npt[1] + i__) - 1) + _P) + 1]
                end
                if (i__ <= nh)
                    hq[((i__ - 1) + _P) + 1] = zero
                end
                itest = 0
                i__ = (i__ + 1)
            end
        end
    end
    if (ntrits == 0)
        @goto L60
    end
    if (f <= (fopt + (tenth * vquad)))
        @goto L60
    end
    d__3 = (two * delta[1])
    d__4 = (ten * rho)
    d__1 = (d__3 * d__3)
    d__2 = (d__4 * d__4)
    distsq = _max2(d__1, d__2)
    @label L650
    knew[1] = 0
    i__1 = npt[1]
    k = 1
    while (k <= i__1)
        sum = zero
        i__2 = n[1]
        j = 1
        while (j <= i__2)
            d__1 = (xpt[(((k + (j * xpt_dim1)) - xpt_offset) + _P) + 1] - xopt[((j - 1) + _P) + 1])
            sum = (sum + (d__1 * d__1))
            j = (j + 1)
        end
        if (sum > distsq)
            knew[1] = k
            distsq = sum
        end
        k = (k + 1)
    end
    if (knew[1] > 0)
        dist = _sqrt(distsq)
        if (ntrits == (-1))
            d__1 = (tenth * delta[1])
            d__2 = (half * dist)
            delta[1] = _min2(d__1, d__2)
            if (delta[1] <= (rho * 1.5))
                delta[1] = rho
            end
        end
        ntrits = 0
        d__2 = (tenth * dist)
        d__1 = _min2(d__2, delta[1])
        adelt[1] = _max2(d__1, rho)
        dsq[1] = (adelt[1] * adelt[1])
        @goto L90
    end
    if (ntrits == (-1))
        @goto L680
    end
    if (ratio > zero)
        @goto L60
    end
    if (_max2(delta[1], dnorm) > rho)
        @goto L60
    end
    @label L680
    if (rho > rhoend[1])
        delta[1] = (half * rho)
        ratio = (rho / rhoend[1])
        if (ratio <= 16.0)
            rho = rhoend[1]
        else
            if (ratio <= 250.0)
                rho = (_sqrt(ratio) * rhoend[1])
            else
                rho = (tenth * rho)
            end
        end
        delta[1] = _max2(delta[1], rho)
        ntrits = 0
        nfsav = stop.nevals
        @goto L60
    end
    if (ntrits == (-1))
        @goto L360
    end
    @label L720
    i__1 = n[1]
    i__ = 1
    while (i__ <= i__1)
        d__3 = xl[((i__ - 1) + _P) + 1]
        d__4 = (xbase[((i__ - 1) + _P) + 1] + xopt[((i__ - 1) + _P) + 1])
        d__1 = _max2(d__3, d__4)
        d__2 = xu[((i__ - 1) + _P) + 1]
        x[((i__ - 1) + _P) + 1] = _min2(d__1, d__2)
        if (xopt[((i__ - 1) + _P) + 1] == sl[((i__ - 1) + _P) + 1])
            x[((i__ - 1) + _P) + 1] = xl[((i__ - 1) + _P) + 1]
        end
        if (xopt[((i__ - 1) + _P) + 1] == su[((i__ - 1) + _P) + 1])
            x[((i__ - 1) + _P) + 1] = xu[((i__ - 1) + _P) + 1]
        end
        i__ = (i__ + 1)
    end
    f = fval[((kopt[1] - 1) + _P) + 1]
    minf[1] = f
    return rc
end

function _compute_rescaling(dx)
    s = ones(length(dx))
    if any(!=(dx[1]), dx)
        for i in 2:length(dx)
            s[i] = dx[i] / dx[1]
        end
    end
    return s
end

function _default_initial_step(x, lb, ub)
    dx = zeros(length(x))
    for i in eachindex(x)
        step = Inf
        if !nlopt_isinf(ub[i]) && !nlopt_isinf(lb[i]) && (ub[i] - lb[i]) * 0.25 < step && ub[i] > lb[i]
            step = (ub[i] - lb[i]) * 0.25
        end
        if !nlopt_isinf(ub[i]) && ub[i] - x[i] < step && ub[i] > x[i]
            step = (ub[i] - x[i]) * 0.75
        end
        if !nlopt_isinf(lb[i]) && x[i] - lb[i] < step && x[i] > lb[i]
            step = (x[i] - lb[i]) * 0.75
        end
        if nlopt_isinf(step)
            if !nlopt_isinf(ub[i]) && abs(ub[i] - x[i]) < abs(step)
                step = (ub[i] - x[i]) * 1.1
            end
            if !nlopt_isinf(lb[i]) && abs(x[i] - lb[i]) < abs(step)
                step = (x[i] - lb[i]) * 1.1
            end
        end
        if nlopt_isinf(step) || abs(step) < floatmin(Float64)
            step = x[i]
        end
        dx[i] = nlopt_isinf(step) || iszero(step) ? 1.0 : step
    end
    return dx
end

function _bobyqa!(x, npt, lb, ub, dx, stop, f)
    n = length(x)
    minf = [0.0]
    s = _compute_rescaling(dx)
    any(v -> iszero(v) || !isfinite(v), s) && return INVALID_ARGS, minf[1]

    x ./= s
    slb = lb ./ s
    sub = ub ./ s
    for i in eachindex(x)
        if slb[i] > sub[i]
            slb[i], sub[i] = sub[i], slb[i]
        end
    end
    rhobeg = abs(dx[1] / s[1])
    rhoend = stop.xtol_rel * rhobeg
    if stop.xtol_abs !== nothing
        for i in eachindex(x)
            absolute = stop.xtol_abs[i] / abs(s[i])
            if rhoend < absolute
                rhoend = absolute
            end
        end
    end
    np = n + 1
    n + 2 <= npt <= div((n + 2) * np, 2) || return INVALID_ARGS, minf[1]
    ndim = npt + n
    ixb = 1
    ixp = ixb + n
    ifv = ixp + n * npt
    ixo = ifv + npt
    igo = ixo + n
    ihq = igo + n
    ipq = ihq + div(n * np, 2)
    ibmat = ipq + npt
    izmat = ibmat + ndim * n
    isl = izmat + npt * (npt - np)
    isu = isl + n
    ixn = isu + n
    ixa = ixn + n
    id = ixa + n
    ivl = id + n
    iw = ivl + ndim
    work = zeros((npt + 5) * (npt + n) + div(3 * n * (n + 5), 2) + 2 * _P)
    for j in eachindex(x)
        width = sub[j] - slb[j]
        width < rhobeg + rhobeg && return INVALID_ARGS, minf[1]
        jsl = _P + isl + j - 1
        jsu = jsl + n
        work[jsl] = slb[j] - x[j]
        work[jsu] = sub[j] - x[j]
        if work[jsl] >= -rhobeg
            if work[jsl] >= 0
                x[j] = slb[j]
                work[jsl] = 0
                work[jsu] = width
            else
                x[j] = slb[j] + rhobeg
                work[jsl] = -rhobeg
                work[jsu] = _max2(sub[j] - x[j], rhobeg)
            end
        elseif work[jsu] <= rhobeg
            if work[jsu] <= 0
                x[j] = sub[j]
                work[jsl] = -width
                work[jsu] = 0
            else
                x[j] = sub[j] - rhobeg
                work[jsl] = _min2(slb[j] - x[j], -rhobeg)
                work[jsu] = rhobeg
            end
        end
    end

    # Offsets are relative to a padded pointer. Views must share the storage
    # because some C offsets read neighboring segments on the same work array.
    points = (_P + 1):(_P + n)
    pad(z) = vcat(zeros(_P), z, zeros(_P))
    xpad = pad(x)
    workptr(i) = view(work, i:lastindex(work))
    rescale_fun(nn, xv, data) = f(view(xv, points) .* s)
    status = bobyqb_([n], [npt], xpad, pad(slb), pad(sub), [rhobeg], [rhoend],
                     stop, rescale_fun, nothing, minf, workptr(ixb), workptr(ixp),
                     workptr(ifv), workptr(ixo), workptr(igo), workptr(ihq), workptr(ipq),
                     workptr(ibmat), workptr(izmat), [ndim], workptr(isl), workptr(isu),
                     workptr(ixn), workptr(ixa), workptr(id), workptr(ivl), workptr(iw))
    x .= view(xpad, points) .* s
    return status, minf[1]
end

function nlopt_bobyqa(x0, fun; lb=fill(-Inf, length(x0)), ub=fill(Inf, length(x0)),
                      xtol_rel=0.0, ftol_rel=0.0, ftol_abs=0.0, xtol_abs=nothing,
                      maxeval=0, stopval=-Inf, maxtime=0.0, dx=nothing)
    x = collect(Float64, x0)
    n = length(x)
    length(lb) == n == length(ub) || throw(DimensionMismatch("bounds and start must have the same length"))
    xtol_abs === nothing || length(xtol_abs) == n || throw(DimensionMismatch("xtol_abs and start must have the same length"))
    if n == 0 || any(i -> lb[i] > ub[i] || x[i] < lb[i] || x[i] > ub[i], eachindex(x))
        return (; status=INVALID_ARGS, solution=x, objective=Inf, iterations=0)
    end
    stop = Stopping(stopval, ftol_rel, ftol_abs, xtol_rel,
                    xtol_abs === nothing ? nothing : collect(Float64, xtol_abs), maxeval, 0, maxtime, time_ns())
    start_step = dx === nothing ? _default_initial_step(x, lb, ub) : collect(Float64, dx)
    length(start_step) == n || throw(DimensionMismatch("dx and start must have the same length"))
    status, objective = _bobyqa!(x, 2 * n + 1, lb, ub, start_step, stop, fun)
    return (; status, solution=x, objective, iterations=stop.nevals)
end

function nloptr_bobyqa(x0, fun; lb=fill(-Inf, length(x0)), ub=fill(Inf, length(x0)),
                       xtol_rel=1e-4, ftol_rel=0.0, ftol_abs=0.0, xtol_abs=zeros(length(x0)),
                       maxeval=100, stopval=-Inf, maxtime=0.0)
    fun(copy(x0))
    any(isnan, x0) && throw(ArgumentError("x0 contains NA"))
    any(x0 .< lb) && throw(ArgumentError("at least one element in x0 < lb"))
    any(x0 .> ub) && throw(ArgumentError("at least one element in x0 > ub"))
    isnan(fun(copy(x0))) && throw(ArgumentError("objective in x0 returns NA"))
    if xtol_abs isa Number || (xtol_abs !== nothing && length(xtol_abs) == 1)
        xtol_abs = fill(Float64(xtol_abs isa Number ? xtol_abs : only(xtol_abs)), length(x0))
    end
    return nlopt_bobyqa(x0, fun; lb, ub, xtol_rel, ftol_rel, ftol_abs, xtol_abs, maxeval, stopval, maxtime)
end

end
