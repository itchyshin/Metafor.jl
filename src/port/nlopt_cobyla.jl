# /* cobyla : contrained optimization by linear approximation */
#
# /*
#  * Copyright (c) 1992, Michael J. D. Powell (M.J.D.Powell@damtp.cam.ac.uk)
#  * Copyright (c) 2004, Jean-Sebastien Roy (js@jeannot.org)
#  *
#  * Permission is hereby granted, free of charge, to any person obtaining a
#  * copy of this software and associated documentation files (the
#  * "Software"), to deal in the Software without restriction, including
#  * without limitation the rights to use, copy, modify, merge, publish,
#  * distribute, sublicense, and/or sell copies of the Software, and to
#  * permit persons to whom the Software is furnished to do so, subject to
#  * the following conditions:
#  *
#  * The above copyright notice and this permission notice shall be included
#  * in all copies or substantial portions of the Software.
#  *
#  * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
#  * OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#  * MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
#  * IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
#  * CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
#  * TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
#  * SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#  */
#
# /*
#  * This software is a C version of COBYLA2, a contrained optimization by linear
#  * approximation package developed by Michael J. D. Powell in Fortran.
#  *
#  * The original source code can be found at :
#  * http://plato.la.asu.edu/topics/problems/nlores.html
#  *
#  * Original RCS id
#  * static char const rcsid[] =
#  *  "	@(#) $Jeannot: cobyla.c,v 1.11 2004/04/18 09:51:36 js Exp $";
#  *
#  */
#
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

# Julia translation of NLopt v2.10.1 COBYLA. Upstream notices follow.
module NativeCobyla
export minimize
const NLOPT_SUCCESS = 1
const NLOPT_MINF_MAX_REACHED = 2
const NLOPT_FTOL_REACHED = 3
const NLOPT_XTOL_REACHED = 4
const NLOPT_MAXEVAL_REACHED = 5
const NLOPT_MAXTIME_REACHED = 6
const NLOPT_ROUNDOFF_LIMITED = -4
const NLOPT_FORCED_STOP = -5
const HUGE_VAL = Inf
truth(x) = !iszero(x)
MIN2(a,b) = a <= b ? a : b
MAX2(a,b) = a >= b ? a : b
fabs(x) = abs(x)
nlopt_isinf(x) = isinf(x)
struct Offset{T}
    data::Vector{T}
    origin::Int
end
Base.getindex(a::Offset, i::Integer) = a.data[a.origin + i]
Base.setindex!(a::Offset, v, i::Integer) = (a.data[a.origin + i] = v)
Base.:+(a::Offset, i::Integer) = Offset(a.data,a.origin+i)
Base.:-(a::Offset, i::Integer) = Offset(a.data,a.origin-i)
lcg_urand(seed,a,b) = (seed[] = seed[] * UInt32(1103515245) + UInt32(12345); a + seed[] * (b-a) / typemax(UInt32))
nlopt_stop_forced(s) = false
nlopt_stop_evals(s) = s.maxeval > 0 && s.nevals_p[] >= s.maxeval
nlopt_stop_time(s) = s.maxtime > 0 && (time_ns()-s.started)/1e9 >= s.maxtime
function nlopt_stop_ftol(s, f, old)
    isinf(old) && return false
    abs(f-old) < s.ftol_abs || abs(f-old) < s.ftol_rel * (abs(f)+abs(old))*0.5 || (s.ftol_rel > 0 && f == old)
end
# Generated translation of NLopt v2.10.1 src/algs/cobyla/cobyla.c.
# Copyright (c) 1992 Michael J. D. Powell and (c) 2004 Jean-Sebastien Roy.
# See LICENSE-NLOPT-COBYLA. Retains the source labels and floating-point order.
function cobylb(n, m, mpp, x, minf, rhobeg, rhoend, stop, lb, ub, iprint, con, sim, simi, datmat, a, vsig, veta, sigbar, dx, w, iact, calcfc, state)
    local sim_dim1
    local sim_offset
    local simi_dim1
    local simi_offset
    local datmat_dim1
    local datmat_offset
    local a_dim1
    local a_offset
    local i__1
    local i__2
    local i__3
    local d__1
    local d__2
    local alpha
    local delta
    local denom
    local tempa
    local barmu
    local beta
    cmin = 0.0
    cmax = 0.0
    local cvmaxm
    local dxsign
    prerem = 0.0
    local edgmax
    local pareta
    prerec = 0.0
    local phimin
    parsig = 0.0
    local gamma_
    local phi
    local rho
    sum = 0.0
    local ratio
    local vmold
    local parmu
    local error
    local vmnew
    local resmax
    local cvmaxp
    local resnew
    local trured
    local temp
    local wsig
    f = Ref(0.0)
    local weta
    local i__
    local j
    local k
    local l
    local idxnew
    iflag = 0
    local iptemp
    local isdirn
    local izdota
    local ivmc
    local ivmd
    local mp
    local np
    local iz
    local ibrnch
    local nbest
    ifull = Ref(0)
    local iptem
    local jdrop
    rc = NLOPT_SUCCESS
    seed = Ref(UInt32((n[] + m[])))
    local feasible
    minf[] = HUGE_VAL
    a_dim1 = n[]
    a_offset = (1 + (a_dim1 * 1))
    a -= a_offset
    simi_dim1 = n[]
    simi_offset = (1 + (simi_dim1 * 1))
    simi -= simi_offset
    sim_dim1 = n[]
    sim_offset = (1 + (sim_dim1 * 1))
    sim -= sim_offset
    datmat_dim1 = mpp[]
    datmat_offset = (1 + (datmat_dim1 * 1))
    datmat -= datmat_offset
    x -= 1
    con -= 1
    vsig -= 1
    veta -= 1
    sigbar -= 1
    dx -= 1
    w -= 1
    iact -= 1
    lb -= 1
    ub -= 1
    iptem = MIN2(n[], 4)
    iptemp = (iptem + 1)
    np = (n[] + 1)
    mp = (m[] + 1)
    alpha = .25
    beta = 2.1
    gamma_ = .5
    delta = 1.1
    rho = rhobeg[]
    parmu = 0.
    if truth((iprint[] >= 2))
        nothing
    end
    temp = (1. / rho)
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        local rhocur
        sim[(i__ + (np * sim_dim1))] = x[i__]
        i__2 = n[]
        j = 1
        while truth((j <= i__2))
            sim[(i__ + (j * sim_dim1))] = 0.
            simi[(i__ + (j * simi_dim1))] = 0.
            j += 1
        end
        rhocur = rho
        if truth(((x[i__] + rhocur) > ub[i__]))
            if truth(((x[i__] - rhocur) >= lb[i__]))
                rhocur = (-rhocur)
            else
                if truth(((ub[i__] - x[i__]) > (x[i__] - lb[i__])))
                    rhocur = (0.5 * (ub[i__] - x[i__]))
                else
                    rhocur = (0.5 * (x[i__] - lb[i__]))
                end
            end
        end
        sim[(i__ + (i__ * sim_dim1))] = rhocur
        simi[(i__ + (i__ * simi_dim1))] = (1.0 / rhocur)
        i__ += 1
    end
    jdrop = np
    ibrnch = 0
    @label L40
    if truth(nlopt_stop_forced(stop))
        rc = NLOPT_FORCED_STOP
    else
        if truth((stop.nevals_p[] > 0))
            if truth(nlopt_stop_evals(stop))
                rc = NLOPT_MAXEVAL_REACHED
            else
                if truth(nlopt_stop_time(stop))
                    rc = NLOPT_MAXTIME_REACHED
                end
            end
        end
    end
    if truth((rc != NLOPT_SUCCESS))
        @goto L600
    end
    stop.nevals_p[] += 1
    if truth(calcfc(n[], m[], (x + 1), f, (con + 1), state))
        if truth((iprint[] >= 1))
            nothing
        end
        rc = NLOPT_FORCED_STOP
        @goto L600
    end
    resmax = 0.
    feasible = 1
    if truth((m[] > 0))
        i__1 = m[]
        k = 1
        while truth((k <= i__1))
            d__1 = resmax
            d__2 = (-con[k])
            resmax = MAX2(d__1, d__2)
            if truth((d__2 > state.con_tol[(k - 1)]))
                feasible = 0
            end
            k += 1
        end
    end
    if truth((truth((f[] < stop.minf_max)) && truth(feasible)))
        rc = NLOPT_MINF_MAX_REACHED
        @goto L620
    end
    if truth((truth((stop.nevals_p[] == (iprint[] - 1))) || truth((iprint[] == 3))))
        nothing
        i__1 = iptem
        nothing
        i__ = 1
        while truth((i__ <= i__1))
            if truth((i__ > 1))
                nothing
            end
            nothing
            i__ += 1
        end
        if truth((iptem < n[]))
            i__1 = n[]
            i__ = iptemp
            while truth((i__ <= i__1))
                if truth(!truth(((i__ - 1) % 4)))
                    nothing
                end
                nothing
                i__ += 1
            end
        end
        nothing
    end
    con[mp] = f[]
    con[mpp[]] = resmax
    if truth((ibrnch == 1))
        @goto L440
    end
    i__1 = mpp[]
    k = 1
    while truth((k <= i__1))
        datmat[(k + (jdrop * datmat_dim1))] = con[k]
        k += 1
    end
    if truth((stop.nevals_p[] > np))
        @goto L130
    end
    if truth((jdrop <= n[]))
        if truth((datmat[(mp + (np * datmat_dim1))] <= f[]))
            x[jdrop] = sim[(jdrop + (np * sim_dim1))]
        else
            rhocur = (x[jdrop] - sim[(jdrop + (np * sim_dim1))])
            sim[(jdrop + (np * sim_dim1))] = x[jdrop]
            i__1 = mpp[]
            k = 1
            while truth((k <= i__1))
                datmat[(k + (jdrop * datmat_dim1))] = datmat[(k + (np * datmat_dim1))]
                datmat[(k + (np * datmat_dim1))] = con[k]
                k += 1
            end
            i__1 = jdrop
            k = 1
            while truth((k <= i__1))
                sim[(jdrop + (k * sim_dim1))] = (-rhocur)
                temp = 0.
                i__2 = jdrop
                i__ = k
                while truth((i__ <= i__2))
                    temp -= simi[(i__ + (k * simi_dim1))]
                    i__ += 1
                end
                simi[(jdrop + (k * simi_dim1))] = temp
                k += 1
            end
        end
    end
    if truth((stop.nevals_p[] <= n[]))
        jdrop = stop.nevals_p[]
        x[jdrop] += sim[(jdrop + (jdrop * sim_dim1))]
        @goto L40
    end
    @label L130
    ibrnch = 1
    @label L140
    phimin = (datmat[(mp + (np * datmat_dim1))] + (parmu * datmat[(mpp[] + (np * datmat_dim1))]))
    nbest = np
    i__1 = n[]
    j = 1
    while truth((j <= i__1))
        temp = (datmat[(mp + (j * datmat_dim1))] + (parmu * datmat[(mpp[] + (j * datmat_dim1))]))
        if truth((temp < phimin))
            nbest = j
            phimin = temp
        else
            if truth((truth((temp == phimin)) && truth((parmu == 0.))))
                if truth((datmat[(mpp[] + (j * datmat_dim1))] < datmat[(mpp[] + (nbest * datmat_dim1))]))
                    nbest = j
                end
            end
        end
        j += 1
    end
    if truth((nbest <= n[]))
        i__1 = mpp[]
        i__ = 1
        while truth((i__ <= i__1))
            temp = datmat[(i__ + (np * datmat_dim1))]
            datmat[(i__ + (np * datmat_dim1))] = datmat[(i__ + (nbest * datmat_dim1))]
            datmat[(i__ + (nbest * datmat_dim1))] = temp
            i__ += 1
        end
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            temp = sim[(i__ + (nbest * sim_dim1))]
            sim[(i__ + (nbest * sim_dim1))] = 0.
            sim[(i__ + (np * sim_dim1))] += temp
            tempa = 0.
            i__2 = n[]
            k = 1
            while truth((k <= i__2))
                sim[(i__ + (k * sim_dim1))] -= temp
                tempa -= simi[(k + (i__ * simi_dim1))]
                k += 1
            end
            simi[(nbest + (i__ * simi_dim1))] = tempa
            i__ += 1
        end
    end
    error = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        i__2 = n[]
        j = 1
        while truth((j <= i__2))
            temp = 0.
            if truth((i__ == j))
                temp += (-1.)
            end
            i__3 = n[]
            k = 1
            while truth((k <= i__3))
                if truth((sim[(k + (j * sim_dim1))] != 0))
                    temp += (simi[(i__ + (k * simi_dim1))] * sim[(k + (j * sim_dim1))])
                end
                k += 1
            end
            d__1 = error
            d__2 = fabs(temp)
            error = MAX2(d__1, d__2)
            j += 1
        end
        i__ += 1
    end
    if truth((error > .1))
        if truth((iprint[] >= 1))
            nothing
        end
        rc = NLOPT_ROUNDOFF_LIMITED
        @goto L600
    end
    i__2 = mp
    k = 1
    while truth((k <= i__2))
        con[k] = (-datmat[(k + (np * datmat_dim1))])
        i__1 = n[]
        j = 1
        while truth((j <= i__1))
            w[j] = (datmat[(k + (j * datmat_dim1))] + con[k])
            j += 1
        end
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            temp = 0.
            i__3 = n[]
            j = 1
            while truth((j <= i__3))
                temp += (w[j] * simi[(j + (i__ * simi_dim1))])
                j += 1
            end
            if truth((k == mp))
                temp = (-temp)
            end
            a[(i__ + (k * a_dim1))] = temp
            i__ += 1
        end
        k += 1
    end
    iflag = 1
    parsig = (alpha * rho)
    pareta = (beta * rho)
    i__1 = n[]
    j = 1
    while truth((j <= i__1))
        wsig = 0.
        weta = 0.
        i__2 = n[]
        i__ = 1
        while truth((i__ <= i__2))
            d__1 = simi[(j + (i__ * simi_dim1))]
            wsig += (d__1 * d__1)
            d__1 = sim[(i__ + (j * sim_dim1))]
            weta += (d__1 * d__1)
            i__ += 1
        end
        vsig[j] = (1. / sqrt(wsig))
        veta[j] = sqrt(weta)
        if truth((truth((vsig[j] < parsig)) || truth((veta[j] > pareta))))
            iflag = 0
        end
        j += 1
    end
    if truth((truth((ibrnch == 1)) || truth((iflag == 1))))
        @goto L370
    end
    jdrop = 0
    temp = pareta
    i__1 = n[]
    j = 1
    while truth((j <= i__1))
        if truth((veta[j] > temp))
            jdrop = j
            temp = veta[j]
        end
        j += 1
    end
    if truth((jdrop == 0))
        i__1 = n[]
        j = 1
        while truth((j <= i__1))
            if truth((vsig[j] < temp))
                jdrop = j
                temp = vsig[j]
            end
            j += 1
        end
    end
    temp = ((gamma_ * rho) * vsig[jdrop])
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        dx[i__] = (temp * simi[(jdrop + (i__ * simi_dim1))])
        i__ += 1
    end
    cvmaxp = 0.
    cvmaxm = 0.
    i__1 = mp
    k = 1
    while truth((k <= i__1))
        sum = 0.
        i__2 = n[]
        i__ = 1
        while truth((i__ <= i__2))
            sum += (a[(i__ + (k * a_dim1))] * dx[i__])
            i__ += 1
        end
        if truth((k < mp))
            temp = datmat[(k + (np * datmat_dim1))]
            d__1 = cvmaxp
            d__2 = ((-sum) - temp)
            cvmaxp = MAX2(d__1, d__2)
            d__1 = cvmaxm
            d__2 = (sum - temp)
            cvmaxm = MAX2(d__1, d__2)
        end
        k += 1
    end
    dxsign = 1.
    if truth(((parmu * (cvmaxp - cvmaxm)) > (sum + sum)))
        dxsign = (-1.)
    end
    temp = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        dx[i__] = ((dxsign * dx[i__]) * lcg_urand(seed, 0.01, 1))
        xi = sim[(i__ + (np * sim_dim1))]
        @label fixdx
        if truth(((xi + dx[i__]) > ub[i__]))
            dx[i__] = (-dx[i__])
        end
        if truth(((xi + dx[i__]) < lb[i__]))
            if truth(((xi - dx[i__]) <= ub[i__]))
                dx[i__] = (-dx[i__])
            else
                dx[i__] *= 0.5
                @goto fixdx
            end
        end
        sim[(i__ + (jdrop * sim_dim1))] = dx[i__]
        temp += (simi[(jdrop + (i__ * simi_dim1))] * dx[i__])
        i__ += 1
    end
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        simi[(jdrop + (i__ * simi_dim1))] /= temp
        i__ += 1
    end
    i__1 = n[]
    j = 1
    while truth((j <= i__1))
        if truth((j != jdrop))
            temp = 0.
            i__2 = n[]
            i__ = 1
            while truth((i__ <= i__2))
                temp += (simi[(j + (i__ * simi_dim1))] * dx[i__])
                i__ += 1
            end
            i__2 = n[]
            i__ = 1
            while truth((i__ <= i__2))
                simi[(j + (i__ * simi_dim1))] -= (temp * simi[(jdrop + (i__ * simi_dim1))])
                i__ += 1
            end
        end
        x[j] = (sim[(j + (np * sim_dim1))] + dx[j])
        j += 1
    end
    @goto L40
    @label L370
    iz = 1
    izdota = (iz + (n[] * n[]))
    ivmc = (izdota + n[])
    isdirn = (ivmc + mp)
    idxnew = (isdirn + n[])
    ivmd = (idxnew + n[])
    rc = trstlp(n, m, (a + a_offset), (con + 1), Ref(rho), (dx + 1), ifull, (iact + 1), (w + iz), (w + izdota), (w + ivmc), (w + isdirn), (w + idxnew), (w + ivmd))
    if truth((rc != NLOPT_SUCCESS))
        @goto L600
    end
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        xi = sim[(i__ + (np * sim_dim1))]
        if truth(((xi + dx[i__]) > ub[i__]))
            dx[i__] = (ub[i__] - xi)
        end
        if truth(((xi + dx[i__]) < lb[i__]))
            dx[i__] = (xi - lb[i__])
        end
        i__ += 1
    end
    if truth((ifull[] == 0))
        temp = 0.
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            d__1 = dx[i__]
            temp += (d__1 * d__1)
            i__ += 1
        end
        if truth((temp < ((rho * .25) * rho)))
            ibrnch = 1
            @goto L550
        end
    end
    resnew = 0.
    con[mp] = 0.
    i__1 = mp
    k = 1
    while truth((k <= i__1))
        sum = con[k]
        i__2 = n[]
        i__ = 1
        while truth((i__ <= i__2))
            sum -= (a[(i__ + (k * a_dim1))] * dx[i__])
            i__ += 1
        end
        if truth((k < mp))
            resnew = MAX2(resnew, sum)
        end
        k += 1
    end
    barmu = 0.
    prerec = (datmat[(mpp[] + (np * datmat_dim1))] - resnew)
    if truth((prerec > 0.))
        barmu = (sum / prerec)
    end
    if truth((parmu < (barmu * 1.5)))
        parmu = (barmu * 2.)
        if truth((iprint[] >= 2))
            nothing
        end
        phi = (datmat[(mp + (np * datmat_dim1))] + (parmu * datmat[(mpp[] + (np * datmat_dim1))]))
        i__1 = n[]
        j = 1
        while truth((j <= i__1))
            temp = (datmat[(mp + (j * datmat_dim1))] + (parmu * datmat[(mpp[] + (j * datmat_dim1))]))
            if truth((temp < phi))
                @goto L140
            end
            if truth((truth((temp == phi)) && truth((parmu == 0.))))
                if truth((datmat[(mpp[] + (j * datmat_dim1))] < datmat[(mpp[] + (np * datmat_dim1))]))
                    @goto L140
                end
            end
            j += 1
        end
    end
    prerem = ((parmu * prerec) - sum)
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        x[i__] = (sim[(i__ + (np * sim_dim1))] + dx[i__])
        i__ += 1
    end
    ibrnch = 1
    @goto L40
    @label L440
    vmold = (datmat[(mp + (np * datmat_dim1))] + (parmu * datmat[(mpp[] + (np * datmat_dim1))]))
    vmnew = (f[] + (parmu * resmax))
    trured = (vmold - vmnew)
    if truth((truth((parmu == 0.)) && truth((f[] == datmat[(mp + (np * datmat_dim1))]))))
        prerem = prerec
        trured = (datmat[(mpp[] + (np * datmat_dim1))] - resmax)
    end
    ratio = 0.
    if truth((trured <= 0.))
        ratio = 1.
    end
    jdrop = 0
    i__1 = n[]
    j = 1
    while truth((j <= i__1))
        temp = 0.
        i__2 = n[]
        i__ = 1
        while truth((i__ <= i__2))
            temp += (simi[(j + (i__ * simi_dim1))] * dx[i__])
            i__ += 1
        end
        temp = fabs(temp)
        if truth((temp > ratio))
            jdrop = j
            ratio = temp
        end
        sigbar[j] = (temp * vsig[j])
        j += 1
    end
    edgmax = (delta * rho)
    l = 0
    i__1 = n[]
    j = 1
    while truth((j <= i__1))
        if truth((truth((sigbar[j] >= parsig)) || truth((sigbar[j] >= vsig[j]))))
            temp = veta[j]
            if truth((trured > 0.))
                temp = 0.
                i__2 = n[]
                i__ = 1
                while truth((i__ <= i__2))
                    d__1 = (dx[i__] - sim[(i__ + (j * sim_dim1))])
                    temp += (d__1 * d__1)
                    i__ += 1
                end
                temp = sqrt(temp)
            end
            if truth((temp > edgmax))
                l = j
                edgmax = temp
            end
        end
        j += 1
    end
    if truth((l > 0))
        jdrop = l
    end
    if truth((jdrop == 0))
        @goto L550
    end
    temp = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        sim[(i__ + (jdrop * sim_dim1))] = dx[i__]
        temp += (simi[(jdrop + (i__ * simi_dim1))] * dx[i__])
        i__ += 1
    end
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        simi[(jdrop + (i__ * simi_dim1))] /= temp
        i__ += 1
    end
    i__1 = n[]
    j = 1
    while truth((j <= i__1))
        if truth((j != jdrop))
            temp = 0.
            i__2 = n[]
            i__ = 1
            while truth((i__ <= i__2))
                temp += (simi[(j + (i__ * simi_dim1))] * dx[i__])
                i__ += 1
            end
            i__2 = n[]
            i__ = 1
            while truth((i__ <= i__2))
                simi[(j + (i__ * simi_dim1))] -= (temp * simi[(jdrop + (i__ * simi_dim1))])
                i__ += 1
            end
        end
        j += 1
    end
    i__1 = mpp[]
    k = 1
    while truth((k <= i__1))
        datmat[(k + (jdrop * datmat_dim1))] = con[k]
        k += 1
    end
    if truth((truth((trured > 0.)) && truth((trured >= (prerem * .1)))))
        if truth((truth((truth((trured >= (prerem * 0.9))) && truth((trured <= (prerem * 1.1))))) && truth(iflag)))
            rho *= 2.0
        end
        @goto L140
    end
    @label L550
    if truth((iflag == 0))
        ibrnch = 0
        @goto L140
    end
    fbest = (truth((ifull[] == 1)) ? f[] : datmat[(mp + (np * datmat_dim1))])
    if truth((truth((fbest < minf[])) && truth(nlopt_stop_ftol(stop, fbest, minf[]))))
        rc = NLOPT_FTOL_REACHED
        @goto L600
    end
    minf[] = fbest
    if truth((rho > rhoend))
        rho *= .5
        if truth((rho <= (rhoend * 1.5)))
            rho = rhoend
        end
        if truth((parmu > 0.))
            denom = 0.
            i__1 = mp
            k = 1
            while truth((k <= i__1))
                cmin = datmat[(k + (np * datmat_dim1))]
                cmax = cmin
                i__2 = n[]
                i__ = 1
                while truth((i__ <= i__2))
                    d__1 = cmin
                    d__2 = datmat[(k + (i__ * datmat_dim1))]
                    cmin = MIN2(d__1, d__2)
                    d__1 = cmax
                    d__2 = datmat[(k + (i__ * datmat_dim1))]
                    cmax = MAX2(d__1, d__2)
                    i__ += 1
                end
                if truth((truth((k <= m[])) && truth((cmin < (cmax * .5)))))
                    temp = (MAX2(cmax, 0.) - cmin)
                    if truth((denom <= 0.))
                        denom = temp
                    else
                        denom = MIN2(denom, temp)
                    end
                end
                k += 1
            end
            if truth((denom == 0.))
                parmu = 0.
            else
                if truth(((cmax - cmin) < (parmu * denom)))
                    parmu = ((cmax - cmin) / denom)
                end
            end
        end
        if truth((iprint[] >= 2))
            nothing
        end
        if truth((iprint[] == 2))
            nothing
            nothing
            i__1 = iptem
            i__ = 1
            while truth((i__ <= i__1))
                if truth((i__ > 1))
                    nothing
                end
                nothing
                i__ += 1
            end
            if truth((iptem < n[]))
                i__1 = n[]
                i__ = iptemp
                while truth((i__ <= i__1))
                    if truth(!truth(((i__ - 1) % 4)))
                        nothing
                    end
                    nothing
                    i__ += 1
                end
            end
            nothing
        end
        @goto L140
    else
        rc = (truth((rhoend > 0)) ? NLOPT_XTOL_REACHED : NLOPT_ROUNDOFF_LIMITED)
    end
    if truth((iprint[] >= 1))
        nothing
    end
    if truth((ifull[] == 1))
        @goto L620
    end
    @label L600
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        x[i__] = sim[(i__ + (np * sim_dim1))]
        i__ += 1
    end
    f[] = datmat[(mp + (np * datmat_dim1))]
    resmax = datmat[(mpp[] + (np * datmat_dim1))]
    @label L620
    minf[] = f[]
    if truth((iprint[] >= 1))
        nothing
        i__1 = iptem
        nothing
        i__ = 1
        while truth((i__ <= i__1))
            if truth((i__ > 1))
                nothing
            end
            nothing
            i__ += 1
        end
        if truth((iptem < n[]))
            i__1 = n[]
            i__ = iptemp
            while truth((i__ <= i__1))
                if truth(!truth(((i__ - 1) % 4)))
                    nothing
                end
                nothing
                i__ += 1
            end
        end
        nothing
    end
    return rc
end

function trstlp(n, m, a, b, rho, dx, ifull, iact, z__, zdota, vmultc, sdirn, dxnew, vmultd)
    local a_dim1
    local a_offset
    local z_dim1
    local z_offset
    local i__1
    local i__2
    local d__1
    local d__2
    local alpha
    local tempa
    local beta
    local optnew
    local stpful
    local sum
    local tot
    local acca
    local accb
    local ratio
    local vsave
    local zdotv
    local zdotw
    local dd
    local sd
    local sp
    local ss
    resold = 0.0
    local zdvabs
    local zdwabs
    local sumabs
    local resmax
    local optold
    local spabs
    local temp
    local step
    local icount
    local i__
    local j
    local k
    local isave
    local kk
    local kl
    local kp
    local kw
    local nact
    icon = 0
    local mcon
    nactx = 0
    z_dim1 = n[]
    z_offset = (1 + (z_dim1 * 1))
    z__ -= z_offset
    a_dim1 = n[]
    a_offset = (1 + (a_dim1 * 1))
    a -= a_offset
    b -= 1
    dx -= 1
    iact -= 1
    zdota -= 1
    vmultc -= 1
    sdirn -= 1
    dxnew -= 1
    vmultd -= 1
    ifull[] = 1
    mcon = m[]
    nact = 0
    resmax = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        i__2 = n[]
        j = 1
        while truth((j <= i__2))
            z__[(i__ + (j * z_dim1))] = 0.
            j += 1
        end
        z__[(i__ + (i__ * z_dim1))] = 1.
        dx[i__] = 0.
        i__ += 1
    end
    if truth((m[] >= 1))
        i__1 = m[]
        k = 1
        while truth((k <= i__1))
            if truth((b[k] > resmax))
                resmax = b[k]
                icon = k
            end
            k += 1
        end
        i__1 = m[]
        k = 1
        while truth((k <= i__1))
            iact[k] = k
            vmultc[k] = (resmax - b[k])
            k += 1
        end
    end
    if truth((resmax == 0.))
        @goto L480
    end
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        sdirn[i__] = 0.
        i__ += 1
    end
    @label L60
    optold = 0.
    icount = 0
    @label L70
    if truth((mcon == m[]))
        optnew = resmax
    else
        optnew = 0.
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            optnew -= (dx[i__] * a[(i__ + (mcon * a_dim1))])
            i__ += 1
        end
    end
    if truth((truth((icount == 0)) || truth((optnew < optold))))
        optold = optnew
        nactx = nact
        icount = 3
    else
        if truth((nact > nactx))
            nactx = nact
            icount = 3
        else
            icount -= 1
            if truth((icount == 0))
                @goto L490
            end
        end
    end
    if truth((icon <= nact))
        @goto L260
    end
    kk = iact[icon]
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        dxnew[i__] = a[(i__ + (kk * a_dim1))]
        i__ += 1
    end
    tot = 0.
    k = n[]
    @label L100
    if truth((k > nact))
        sp = 0.
        spabs = 0.
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            temp = (z__[(i__ + (k * z_dim1))] * dxnew[i__])
            sp += temp
            spabs += fabs(temp)
            i__ += 1
        end
        acca = (spabs + (fabs(sp) * .1))
        accb = (spabs + (fabs(sp) * .2))
        if truth((truth((spabs >= acca)) || truth((acca >= accb))))
            sp = 0.
        end
        if truth((tot == 0.))
            tot = sp
        else
            kp = (k + 1)
            temp = sqrt(((sp * sp) + (tot * tot)))
            alpha = (sp / temp)
            beta = (tot / temp)
            tot = temp
            i__1 = n[]
            i__ = 1
            while truth((i__ <= i__1))
                temp = ((alpha * z__[(i__ + (k * z_dim1))]) + (beta * z__[(i__ + (kp * z_dim1))]))
                z__[(i__ + (kp * z_dim1))] = ((alpha * z__[(i__ + (kp * z_dim1))]) - (beta * z__[(i__ + (k * z_dim1))]))
                z__[(i__ + (k * z_dim1))] = temp
                i__ += 1
            end
        end
        k -= 1
        @goto L100
    end
    if truth((tot != 0.))
        nact += 1
        zdota[nact] = tot
        vmultc[icon] = vmultc[nact]
        vmultc[nact] = 0.
        @goto L210
    end
    ratio = (-1.)
    k = nact
    @label L130
    zdotv = 0.
    zdvabs = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        temp = (z__[(i__ + (k * z_dim1))] * dxnew[i__])
        zdotv += temp
        zdvabs += fabs(temp)
        i__ += 1
    end
    acca = (zdvabs + (fabs(zdotv) * .1))
    accb = (zdvabs + (fabs(zdotv) * .2))
    if truth((truth((zdvabs < acca)) && truth((acca < accb))))
        temp = (zdotv / zdota[k])
        if truth((truth((temp > 0.)) && truth((iact[k] <= m[]))))
            tempa = (vmultc[k] / temp)
            if truth((truth((ratio < 0.)) || truth((tempa < ratio))))
                ratio = tempa
            end
        end
        if truth((k >= 2))
            kw = iact[k]
            i__1 = n[]
            i__ = 1
            while truth((i__ <= i__1))
                dxnew[i__] -= (temp * a[(i__ + (kw * a_dim1))])
                i__ += 1
            end
        end
        vmultd[k] = temp
    else
        vmultd[k] = 0.
    end
    k -= 1
    if truth((k > 0))
        @goto L130
    end
    if truth((ratio < 0.))
        @goto L490
    end
    i__1 = nact
    k = 1
    while truth((k <= i__1))
        d__1 = 0.
        d__2 = (vmultc[k] - (ratio * vmultd[k]))
        vmultc[k] = MAX2(d__1, d__2)
        k += 1
    end
    if truth((icon < nact))
        isave = iact[icon]
        vsave = vmultc[icon]
        k = icon
        @label L170
        kp = (k + 1)
        kw = iact[kp]
        sp = 0.
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            sp += (z__[(i__ + (k * z_dim1))] * a[(i__ + (kw * a_dim1))])
            i__ += 1
        end
        d__1 = zdota[kp]
        temp = sqrt(((sp * sp) + (d__1 * d__1)))
        alpha = (zdota[kp] / temp)
        beta = (sp / temp)
        zdota[kp] = (alpha * zdota[k])
        zdota[k] = temp
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            temp = ((alpha * z__[(i__ + (kp * z_dim1))]) + (beta * z__[(i__ + (k * z_dim1))]))
            z__[(i__ + (kp * z_dim1))] = ((alpha * z__[(i__ + (k * z_dim1))]) - (beta * z__[(i__ + (kp * z_dim1))]))
            z__[(i__ + (k * z_dim1))] = temp
            i__ += 1
        end
        iact[k] = kw
        vmultc[k] = vmultc[kp]
        k = kp
        if truth((k < nact))
            @goto L170
        end
        iact[k] = isave
        vmultc[k] = vsave
    end
    temp = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        temp += (z__[(i__ + (nact * z_dim1))] * a[(i__ + (kk * a_dim1))])
        i__ += 1
    end
    if truth((temp == 0.))
        @goto L490
    end
    zdota[nact] = temp
    vmultc[icon] = 0.
    vmultc[nact] = ratio
    @label L210
    iact[icon] = iact[nact]
    iact[nact] = kk
    if truth((truth((mcon > m[])) && truth((kk != mcon))))
        k = (nact - 1)
        sp = 0.
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            sp += (z__[(i__ + (k * z_dim1))] * a[(i__ + (kk * a_dim1))])
            i__ += 1
        end
        d__1 = zdota[nact]
        temp = sqrt(((sp * sp) + (d__1 * d__1)))
        alpha = (zdota[nact] / temp)
        beta = (sp / temp)
        zdota[nact] = (alpha * zdota[k])
        zdota[k] = temp
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            temp = ((alpha * z__[(i__ + (nact * z_dim1))]) + (beta * z__[(i__ + (k * z_dim1))]))
            z__[(i__ + (nact * z_dim1))] = ((alpha * z__[(i__ + (k * z_dim1))]) - (beta * z__[(i__ + (nact * z_dim1))]))
            z__[(i__ + (k * z_dim1))] = temp
            i__ += 1
        end
        iact[nact] = iact[k]
        iact[k] = kk
        temp = vmultc[k]
        vmultc[k] = vmultc[nact]
        vmultc[nact] = temp
    end
    if truth((mcon > m[]))
        @goto L320
    end
    kk = iact[nact]
    temp = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        temp += (sdirn[i__] * a[(i__ + (kk * a_dim1))])
        i__ += 1
    end
    temp += (-1.)
    temp /= zdota[nact]
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        sdirn[i__] -= (temp * z__[(i__ + (nact * z_dim1))])
        i__ += 1
    end
    @goto L340
    @label L260
    if truth((icon < nact))
        isave = iact[icon]
        vsave = vmultc[icon]
        k = icon
        @label L270
        kp = (k + 1)
        kk = iact[kp]
        sp = 0.
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            sp += (z__[(i__ + (k * z_dim1))] * a[(i__ + (kk * a_dim1))])
            i__ += 1
        end
        d__1 = zdota[kp]
        temp = sqrt(((sp * sp) + (d__1 * d__1)))
        alpha = (zdota[kp] / temp)
        beta = (sp / temp)
        zdota[kp] = (alpha * zdota[k])
        zdota[k] = temp
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            temp = ((alpha * z__[(i__ + (kp * z_dim1))]) + (beta * z__[(i__ + (k * z_dim1))]))
            z__[(i__ + (kp * z_dim1))] = ((alpha * z__[(i__ + (k * z_dim1))]) - (beta * z__[(i__ + (kp * z_dim1))]))
            z__[(i__ + (k * z_dim1))] = temp
            i__ += 1
        end
        iact[k] = kk
        vmultc[k] = vmultc[kp]
        k = kp
        if truth((k < nact))
            @goto L270
        end
        iact[k] = isave
        vmultc[k] = vsave
    end
    nact -= 1
    if truth((mcon > m[]))
        @goto L320
    end
    temp = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        temp += (sdirn[i__] * z__[(i__ + ((nact + 1) * z_dim1))])
        i__ += 1
    end
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        sdirn[i__] -= (temp * z__[(i__ + ((nact + 1) * z_dim1))])
        i__ += 1
    end
    @goto L340
    @label L320
    temp = (1. / zdota[nact])
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        sdirn[i__] = (temp * z__[(i__ + (nact * z_dim1))])
        i__ += 1
    end
    @label L340
    dd = (rho[] * rho[])
    sd = 0.
    ss = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        if truth((((d__1 = dx[i__]); fabs(d__1)) >= (rho[] * 1e-6)))
            d__2 = dx[i__]
            dd -= (d__2 * d__2)
        end
        sd += (dx[i__] * sdirn[i__])
        d__1 = sdirn[i__]
        ss += (d__1 * d__1)
        i__ += 1
    end
    if truth((dd <= 0.))
        @goto L490
    end
    temp = sqrt((ss * dd))
    if truth((fabs(sd) >= (temp * 1e-6)))
        temp = sqrt(((ss * dd) + (sd * sd)))
    end
    stpful = (dd / (temp + sd))
    step = stpful
    if truth((mcon == m[]))
        acca = (step + (resmax * .1))
        accb = (step + (resmax * .2))
        if truth((truth((step >= acca)) || truth((acca >= accb))))
            @goto L480
        end
        step = MIN2(step, resmax)
    end
    if truth(nlopt_isinf(step))
        return NLOPT_ROUNDOFF_LIMITED
    end
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        dxnew[i__] = (dx[i__] + (step * sdirn[i__]))
        i__ += 1
    end
    if truth((mcon == m[]))
        resold = resmax
        resmax = 0.
        i__1 = nact
        k = 1
        while truth((k <= i__1))
            kk = iact[k]
            temp = b[kk]
            i__2 = n[]
            i__ = 1
            while truth((i__ <= i__2))
                temp -= (a[(i__ + (kk * a_dim1))] * dxnew[i__])
                i__ += 1
            end
            resmax = MAX2(resmax, temp)
            k += 1
        end
    end
    k = nact
    @label L390
    zdotw = 0.
    zdwabs = 0.
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        temp = (z__[(i__ + (k * z_dim1))] * dxnew[i__])
        zdotw += temp
        zdwabs += fabs(temp)
        i__ += 1
    end
    acca = (zdwabs + (fabs(zdotw) * .1))
    accb = (zdwabs + (fabs(zdotw) * .2))
    if truth((truth((zdwabs >= acca)) || truth((acca >= accb))))
        zdotw = 0.
    end
    vmultd[k] = (zdotw / zdota[k])
    if truth((k >= 2))
        kk = iact[k]
        i__1 = n[]
        i__ = 1
        while truth((i__ <= i__1))
            dxnew[i__] -= (vmultd[k] * a[(i__ + (kk * a_dim1))])
            i__ += 1
        end
        k -= 1
        @goto L390
    end
    if truth((mcon > m[]))
        d__1 = 0.
        d__2 = vmultd[nact]
        vmultd[nact] = MAX2(d__1, d__2)
    end
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        dxnew[i__] = (dx[i__] + (step * sdirn[i__]))
        i__ += 1
    end
    if truth((mcon > nact))
        kl = (nact + 1)
        i__1 = mcon
        k = kl
        while truth((k <= i__1))
            kk = iact[k]
            sum = (resmax - b[kk])
            sumabs = (resmax + ((d__1 = b[kk]); fabs(d__1)))
            i__2 = n[]
            i__ = 1
            while truth((i__ <= i__2))
                temp = (a[(i__ + (kk * a_dim1))] * dxnew[i__])
                sum += temp
                sumabs += fabs(temp)
                i__ += 1
            end
            acca = (sumabs + (fabs(sum) * .1))
            accb = (sumabs + (fabs(sum) * .2))
            if truth((truth((sumabs >= acca)) || truth((acca >= accb))))
                sum = 0.
            end
            vmultd[k] = sum
            k += 1
        end
    end
    ratio = 1.
    icon = 0
    i__1 = mcon
    k = 1
    while truth((k <= i__1))
        if truth((vmultd[k] < 0.))
            temp = (vmultc[k] / (vmultc[k] - vmultd[k]))
            if truth((temp < ratio))
                ratio = temp
                icon = k
            end
        end
        k += 1
    end
    temp = (1. - ratio)
    i__1 = n[]
    i__ = 1
    while truth((i__ <= i__1))
        dx[i__] = ((temp * dx[i__]) + (ratio * dxnew[i__]))
        i__ += 1
    end
    i__1 = mcon
    k = 1
    while truth((k <= i__1))
        d__1 = 0.
        d__2 = ((temp * vmultc[k]) + (ratio * vmultd[k]))
        vmultc[k] = MAX2(d__1, d__2)
        k += 1
    end
    if truth((mcon == m[]))
        resmax = (resold + (ratio * (resmax - resold)))
    end
    if truth((icon > 0))
        @goto L70
    end
    if truth((step == stpful))
        @goto L500
    end
    @label L480
    mcon = (m[] + 1)
    icon = mcon
    iact[mcon] = mcon
    vmultc[mcon] = 0.
    @goto L60
    @label L490
    if truth((mcon == m[]))
        @goto L480
    end
    ifull[] = 0
    @label L500
    return NLOPT_SUCCESS
end

function initial_step(x, l, u)
    step = Inf
    if isfinite(u) && isfinite(l) && u > l
        step = (u-l)*0.25
    end
    if isfinite(u) && u-x < step && u > x
        step = (u-x)*0.75
    end
    if isfinite(l) && x-l < step && x > l
        step = (x-l)*0.75
    end
    if isinf(step)
        if isfinite(u) && abs(u-x) < abs(step)
            step = (u-x)*1.1
        end
        if isfinite(l) && abs(x-l) < abs(step)
            step = (x-l)*1.1
        end
    end
    if isinf(step) || abs(step) < floatmin(Float64)
        step = x
    end
    isinf(step) || step == 0 ? 1.0 : step
end

function minimize(objective, x0; inequality=x->Float64[], constraint_tolerance=nothing,
                  lower=fill(-Inf,length(x0)), upper=fill(Inf,length(x0)),
                  initial_steps=nothing, maxeval=100, xtol_rel=1e-4,
                  xtol_abs=zeros(length(x0)), ftol_rel=0.0, ftol_abs=0.0,
                  stopval=-Inf, maxtime=0.0)
    n=length(x0)
    length(lower)==length(upper)==length(xtol_abs)==n || throw(DimensionMismatch("COBYLA bounds and tolerances must match the starting vector"))
    all(lower .<= x0 .<= upper) || throw(ArgumentError("COBYLA start must lie within bounds"))
    n==0 && return (; solution=Float64[], objective=objective(Float64[]), status=1, evaluations=1)
    free = findall(lower .!= upper)
    if length(free) < n
        function expand(reduced)
            point = Float64.(x0)
            point[free] = reduced
            return point
        end
        reduced_step = initial_steps === nothing ? nothing : initial_steps[free]
        result = minimize(reduced -> objective(expand(reduced)), x0[free];
            inequality=reduced -> inequality(expand(reduced)), constraint_tolerance,
            lower=lower[free], upper=upper[free], initial_steps=reduced_step,
            maxeval, xtol_rel, xtol_abs=xtol_abs[free], ftol_rel, ftol_abs, stopval, maxtime)
        return merge(result, (;solution=expand(result.solution)))
    end
    steps = initial_steps === nothing ? initial_step.(x0,lower,upper) : Float64.(initial_steps)
    length(steps)==n || throw(DimensionMismatch("COBYLA initial steps must match the starting vector"))
    all(isfinite,steps) && all(!iszero,steps) || throw(ArgumentError("COBYLA initial steps must be nonzero and finite"))
    scale = all(==(steps[1]),steps) ? ones(n) : steps ./ steps[1]
    all(isfinite,scale) && all(!iszero,scale) || throw(ArgumentError("invalid COBYLA scaling"))
    lb,ub = min.(lower./scale,upper./scale), max.(lower./scale,upper./scale)
    x=Float64.(x0)./scale
    rho=abs(steps[1]/scale[1])
    rhoend=max(xtol_rel*rho,maximum(xtol_abs./abs.(scale)))
    g0=inequality(Float64.(x0))
    ng=length(g0)
    tol = constraint_tolerance === nothing ? fill(1e-8,ng) : Float64.(constraint_tolerance)
    length(tol)==ng || throw(DimensionMismatch("one tolerance is required per inequality constraint"))
    m=ng+count(isfinite,lb)+count(isfinite,ub)
    state=(;con_tol=Offset(vcat(tol,zeros(m-ng)),1))
    stop=(;nevals_p=Ref(0), minf_max=Float64(stopval), maxeval, ftol_rel,ftol_abs,maxtime,started=time_ns())
    best = copy(Float64.(x0))
    best_value = Ref(Inf)
    function evaluate(n,m,y,f,c,state)
        point=[clamp(y[i-1],lb[i],ub[i])*scale[i] for i in 1:n]
        f[]=objective(point)
        if ng==0 && f[] < best_value[] && all(lower .<= point .<= upper)
            best_value[]=f[]
            best .= point
        end
        g=inequality(point)
        length(g)==ng || throw(DimensionMismatch("COBYLA inequality count changed"))
        for i in 1:ng
            c[i-1]=-g[i]
        end
        i=ng
        for j in 1:n
            if isfinite(lb[j])
                c[i]=y[j-1]-lb[j]
                i+=1
            end
            if isfinite(ub[j])
                c[i]=ub[j]-y[j-1]
                i+=1
            end
        end
        false
    end
    w=Offset(zeros(n*(3*n+2*m+11)+4*m+6),0)
    p=m+2
    icon=1
    isim=icon+p
    isimi=isim+n*n+n
    idatm=isimi+n*n
    ia=idatm+n*p+p
    ivsig=ia+m*n+n
    iveta=ivsig+n
    isigb=iveta+n
    idx=isigb+n
    iwork=idx+n
    value=Ref(Inf)
    status=cobylb(Ref(n),Ref(m),Ref(p),Offset(x,1),value,Ref(rho),rhoend,stop,
        Offset(lb,1),Offset(ub,1),Ref(0),w+icon,w+isim,w+isimi,w+idatm,w+ia,
        w+ivsig,w+iveta,w+isigb,w+idx,w+iwork,Offset(zeros(Int,m+1),1),evaluate,state)
    if ng==0
        return (;solution=best,objective=best_value[],status,evaluations=stop.nevals_p[])
    end
    (;solution=clamp.(x.*scale,lower,upper),objective=value[],status,evaluations=stop.nevals_p[])
end
end
