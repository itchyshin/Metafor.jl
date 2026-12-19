# SPDX-License-Identifier: GPL-2.0-only
#
# Translation of QUADPACK dqagie / dqk15i / dqelg / dqpsrt as used by R's integrate() for infinite ranges
# (R: src/appl/integrate.c, R Core Team, GPL-2+). Needed so that the selection-model likelihood
# (integrals over the density in selmodel) is evaluated with the same quadrature (and thus the same
# integration error) as R.

const _QK15_XGK = (0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                   0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                   0.58608723546769113029414483825873, 0.405845151377397166906606412076961,
                   0.207784955007898467600689403773245, 0.0)
const _QK15_WGK = (0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                   0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                   0.16900472663926790282658342659855, 0.190350578064785409913256402421014,
                   0.204432940075298892414161999234649, 0.209482141084727828012999174891714)
const _QK15_WG = (0.0, 0.129484966168869693270611432679082, 0.0, 0.27970539148927666790146777142378,
                  0.0, 0.381830050505118944950369775488975, 0.0, 0.417959183673469387755102040816327)

# 15-point transformed Gauss-Kronrod rule on (a,b) subset of (0,1]; inf == 2 means (-Inf, Inf)
# fused = true: the Gauss-Kronrod sums as the compiled rdqk15i of R 4.6.0 on macOS arm64 evaluates them (clang contracts
# `sum += w * v` into a fused multiply-add: resg, resk, resabs and resasc; read from the disassembly of libR.dylib), and
# the power in the error estimate by the system libm. Used by selmodel()'s R-order path (sel_rorder.jl).
function _dqk15i(f, boun, inf, a, b, fused::Bool=false)
    epmach = eps(Float64); uflow = floatmin(Float64)
    dinf = min(1, inf)
    centr = (a + b) / 2; hlgth = (b - a) / 2
    fv(t) = (x = boun + dinf * (1 - t) / t; inf == 2 ? f(x) + f(-x) : f(x))
    fc = fv(centr) / centr / centr
    resg = _QK15_WG[8] * fc
    resk = _QK15_WGK[8] * fc
    resabs = abs(resk)
    fv1 = zeros(7); fv2 = zeros(7)
    for j in 1:7
        absc = hlgth * _QK15_XGK[j]
        absc1 = centr - absc; absc2 = centr + absc
        v1 = fv(absc1) / absc1 / absc1
        v2 = fv(absc2) / absc2 / absc2
        fv1[j] = v1; fv2[j] = v2
        fsum = v1 + v2
        if fused
            resg = fma(_QK15_WG[j], fsum, resg)
            resk = fma(_QK15_WGK[j], fsum, resk)
            resabs = fma(_QK15_WGK[j], abs(v1) + abs(v2), resabs)
        else
            resg += _QK15_WG[j] * fsum
            resk += _QK15_WGK[j] * fsum
            resabs += _QK15_WGK[j] * (abs(v1) + abs(v2))
        end
    end
    reskh = resk * 0.5
    resasc = _QK15_WGK[8] * abs(fc - reskh)
    for j in 1:7
        resasc = fused ? fma(_QK15_WGK[j], abs(fv1[j] - reskh) + abs(fv2[j] - reskh), resasc) :
                         resasc + _QK15_WGK[j] * (abs(fv1[j] - reskh) + abs(fv2[j] - reskh))
    end
    result = resk * hlgth
    resasc *= hlgth; resabs *= hlgth
    abserr = abs((resk - resg) * hlgth)
    if resasc != 0 && abserr != 0
        abserr = resasc * min(1.0, fused ? SelROrder.lpow(abserr * 200 / resasc, 1.5) : (abserr * 200 / resasc)^1.5)
    end
    if resabs > uflow / (epmach * 50)
        abserr = max(epmach * 50 * resabs, abserr)
    end
    return result, abserr, resabs, resasc
end

# dqpsrt: maintain the descending ordering of error estimates; returns (maxerr, ermax, nrmax)
function _dqpsrt!(limit, last, maxerr, elist, iord, nrmax)
    if last <= 2
        iord[1] = 1; iord[2] = 2
    else
        errmax = elist[maxerr]
        if nrmax > 1
            ido = nrmax - 1
            for _ in 1:ido
                isucc = iord[nrmax - 1]
                errmax <= elist[isucc] && break
                iord[nrmax] = isucc
                nrmax -= 1
            end
        end
        jupbn = last > limit ÷ 2 + 2 ? limit + 3 - last : last
        errmin = elist[last]
        jbnd = jupbn - 1
        ibeg = nrmax + 1
        placed = false
        i = ibeg
        if ibeg <= jbnd
            for ii in ibeg:jbnd
                i = ii
                isucc = iord[i]
                if errmax >= elist[isucc]
                    placed = true
                    break
                end
                iord[i - 1] = isucc
            end
        end
        if !placed
            iord[jbnd] = maxerr
            iord[jupbn] = last
        else
            iord[i - 1] = maxerr
            k = jbnd
            done = false
            for _ in i:jbnd
                isucc = iord[k]
                if errmin < elist[isucc]
                    iord[k + 1] = last
                    done = true
                    break
                end
                iord[k + 1] = isucc
                k -= 1
            end
            done || (iord[i] = last)
        end
    end
    maxerr = iord[nrmax]
    return maxerr, elist[maxerr], nrmax
end

# dqelg: epsilon algorithm; epstab, res3la are 1-based work arrays; returns (n, result, abserr, nres)
function _dqelg!(n, epstab, res3la, nres)
    epmach = eps(Float64); oflow = floatmax(Float64)
    nres += 1
    abserr = oflow
    result = epstab[n]
    if n >= 3
        limexp = 50
        epstab[n + 2] = epstab[n]
        newelm = (n - 1) ÷ 2
        epstab[n] = oflow
        num = n
        k1 = n
        converged = false
        for i in 1:newelm
            k2 = k1 - 1; k3 = k1 - 2
            res = epstab[k1 + 2]
            e0 = epstab[k3]; e1 = epstab[k2]; e2 = res
            e1abs = abs(e1)
            delta2 = e2 - e1; err2 = abs(delta2)
            tol2 = max(abs(e2), e1abs) * epmach
            delta3 = e1 - e0; err3 = abs(delta3)
            tol3 = max(e1abs, abs(e0)) * epmach
            if err2 <= tol2 && err3 <= tol3
                result = res
                abserr = err2 + err3
                abserr = max(abserr, epmach * 5 * abs(result))
                return n, result, abserr, nres
            end
            e3 = epstab[k1]
            epstab[k1] = e1
            delta1 = e1 - e3; err1 = abs(delta1)
            tol1 = max(e1abs, abs(e3)) * epmach
            if err1 <= tol1 || err2 <= tol2 || err3 <= tol3
                n = i + i - 1
                break
            end
            ss = 1 / delta1 + 1 / delta2 - 1 / delta3
            epsinf = abs(ss * e1)
            if epsinf <= 1e-4
                n = i + i - 1
                break
            end
            res = e1 + 1 / ss
            epstab[k1] = res
            k1 -= 2
            error = err2 + abs(res - e2) + err3
            if error <= abserr
                abserr = error
                result = res
            end
        end
        n == limexp && (n = 2 * (limexp ÷ 2) - 1)
        ib = iseven(num) ? 2 : 1
        ie = newelm + 1
        for _ in 1:ie
            ib2 = ib + 2
            epstab[ib] = epstab[ib2]
            ib = ib2
        end
        if num != n
            indx = num - n + 1
            for i in 1:n
                epstab[i] = epstab[indx]
                indx += 1
            end
        end
        if nres >= 4
            abserr = abs(result - res3la[3]) + abs(result - res3la[2]) + abs(result - res3la[1])
            res3la[1] = res3la[2]; res3la[2] = res3la[3]; res3la[3] = result
        else
            res3la[nres] = result
            abserr = oflow
        end
    end
    abserr = max(abserr, epmach * 5 * abs(result))
    return n, result, abserr, nres
end

"""
    _qagi(f; epsabs, epsrel, limit=100) -> (value, abserr, ier)

R's `integrate(f, -Inf, Inf, subdivisions=limit, rel.tol=epsrel, abs.tol=epsabs)` (QUADPACK dqagie with
inf = 2). `ier != 0` corresponds to a non-zero error code of R's integrate().
"""
function _qagi(f; epsabs=eps(Float64)^0.25, epsrel=eps(Float64)^0.25, limit::Int=100, fused::Bool=false)
    epmach = eps(Float64); uflow = floatmin(Float64); oflow = floatmax(Float64)
    inf = 2; boun = 0.0
    alist = zeros(limit + 1); blist = zeros(limit + 1); rlist = zeros(limit + 1); elist = zeros(limit + 1)
    iord = zeros(Int, limit + 1)
    rlist2 = zeros(52); res3la = zeros(3)
    alist[1] = 0.0; blist[1] = 1.0
    ier = 0
    result, abserr, defabs, resabs = _dqk15i(f, boun, inf, 0.0, 1.0, fused)
    last = 1
    rlist[1] = result; elist[1] = abserr; iord[1] = 1
    dres = abs(result)
    errbnd = max(epsabs, epsrel * dres)
    abserr <= 100 * epmach * defabs && abserr > errbnd && (ier = 2)
    limit == 1 && (ier = 1)
    if ier != 0 || (abserr <= errbnd && abserr != resabs) || abserr == 0
        return result, abserr, ier
    end
    rlist2[1] = result
    errmax = abserr; maxerr = 1; area = result; errsum = abserr; abserr = oflow
    nrmax = 1; nres = 0; ktmin = 0; numrl2 = 2
    extrap = false; noext = false
    ierro = 0; iroff1 = iroff2 = iroff3 = 0
    ksgn = (dres >= (1 - 50 * epmach) * defabs) ? 1 : -1
    small = 0.0; erlarg = 0.0; ertest = 0.0; correc = 0.0
    goto_115 = false
    last = 1
    for l in 2:limit
        last = l
        a1 = alist[maxerr]; b1 = (alist[maxerr] + blist[maxerr]) / 2
        a2 = b1; b2 = blist[maxerr]
        erlast = errmax
        area1, error1, resabs1, defab1 = _dqk15i(f, boun, inf, a1, b1, fused)
        area2, error2, resabs2, defab2 = _dqk15i(f, boun, inf, a2, b2, fused)
        area12 = area1 + area2; erro12 = error1 + error2
        errsum = errsum + erro12 - errmax
        area = area + area12 - rlist[maxerr]
        if !(defab1 == error1 || defab2 == error2)
            if abs(rlist[maxerr] - area12) <= 1e-5 * abs(area12) && erro12 >= errmax * 0.99
                extrap ? (iroff2 += 1) : (iroff1 += 1)
            end
            last > 10 && erro12 > errmax && (iroff3 += 1)
        end
        rlist[maxerr] = area1; rlist[last] = area2
        errbnd = max(epsabs, epsrel * abs(area))
        (iroff1 + iroff2 >= 10 || iroff3 >= 20) && (ier = 2)
        iroff2 >= 5 && (ierro = 3)
        last == limit && (ier = 1)
        max(abs(a1), abs(b2)) <= (1 + 100 * epmach) * (abs(a2) + 1000 * uflow) && (ier = 4)
        if error2 > error1
            alist[maxerr] = a2; alist[last] = a1; blist[last] = b1
            rlist[maxerr] = area2; rlist[last] = area1
            elist[maxerr] = error2; elist[last] = error1
        else
            alist[last] = a2; blist[maxerr] = b1; blist[last] = b2
            elist[maxerr] = error1; elist[last] = error2
        end
        maxerr, errmax, nrmax = _dqpsrt!(limit, last, maxerr, elist, iord, nrmax)
        if errsum <= errbnd
            goto_115 = true
            break
        end
        ier != 0 && break
        if last == 2
            small = 0.375; erlarg = errsum; ertest = errbnd; rlist2[2] = area
            continue
        end
        noext && continue
        erlarg -= erlast
        abs(b1 - a1) > small && (erlarg += erro12)
        if !extrap
            abs(blist[maxerr] - alist[maxerr]) > small && continue
            extrap = true
            nrmax = 2
        end
        skip = false
        if ierro != 3 && erlarg > ertest
            id = nrmax
            jupbnd = last > 2 + limit ÷ 2 ? limit + 3 - last : last
            for _ in id:jupbnd
                maxerr = iord[nrmax]; errmax = elist[maxerr]
                if abs(blist[maxerr] - alist[maxerr]) > small
                    skip = true
                    break
                end
                nrmax += 1
            end
        end
        skip && continue
        numrl2 += 1
        rlist2[numrl2] = area
        numrl2, reseps, abseps, nres = _dqelg!(numrl2, rlist2, res3la, nres)
        ktmin += 1
        ktmin > 5 && abserr < errsum * 1e-3 && (ier = 5)
        if abseps < abserr
            ktmin = 0; abserr = abseps; result = reseps; correc = erlarg
            ertest = max(epsabs, epsrel * abs(reseps))
            abserr <= ertest && break
        end
        numrl2 == 1 && (noext = true)
        ier == 5 && break
        maxerr = iord[1]; errmax = elist[maxerr]; nrmax = 1; extrap = false
        small *= 0.5; erlarg = errsum
    end
    if !goto_115
        # L100: set final result and error estimate
        if abserr == oflow
            goto_115 = true
        else
            if ier + ierro != 0
                ierro == 3 && (abserr += correc)
                ier == 0 && (ier = 3)
                if result == 0 || area == 0
                    if abserr > errsum
                        goto_115 = true
                    elseif area == 0
                        return result, abserr, ier > 2 ? ier - 1 : ier
                    end
                elseif abserr / abs(result) > errsum / abs(area)
                    goto_115 = true
                end
            end
            if !goto_115
                # L110: test on divergence
                if !(ksgn == -1 && max(abs(result), abs(area)) <= defabs * 0.01)
                    if 0.01 > result / area || result / area > 100 || errsum > abs(area)
                        ier = 6
                    end
                end
                return result, abserr, ier > 2 ? ier - 1 : ier
            end
        end
    end
    # L115
    result = 0.0
    for i in 1:last
        result += rlist[i]
    end
    abserr = errsum
    return result, abserr, ier > 2 ? ier - 1 : ier
end
