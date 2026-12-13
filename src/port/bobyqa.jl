# SPDX-License-Identifier: GPL-2.0-only (this translation)
#
# minqa::bobyqa() (minqa 1.2.8): M. J. D. Powell's BOBYQA, bound-constrained minimisation without derivatives by
# quadratic interpolation, translated statement by statement from the Fortran (subroutines BOBYQA, BOBYQB, PRELIM,
# TRSBOX, ALTMOV, UPDATE) together with minqa's R wrapper bobyqa() / commonArgs() and its C++ glue (calfun, rval).
#
# Credits and sources
#   * M. J. D. Powell, "The BOBYQA algorithm for bound constrained optimization without derivatives", Report
#     DAMTP 2009/NA06, University of Cambridge (2009). The Fortran code is his (January 2009); Powell placed it in
#     the public domain without restrictions.
#   * minqa (Douglas Bates, Katharine M. Mullen, John C. Nash, Ravi Varadhan; GPL-2): the R interface, the
#     defaults (npt = min(n+2, 2n) moved into [n+2, (n+1)(n+2)/2], i.e. n+2; rhobeg = min(0.95, 0.2 max|par|), rhoend = 1e-6 rhobeg,
#     maxfun = 10000), the extra objective evaluations (checkObj before the Fortran call, fval = fn(par) after it),
#     non-finite objective values replaced by the largest double, and the mapping of the error codes.
#   * The translation is written from Powell's published Fortran; the work array W of BOBYQB keeps the Fortran
#     aliasing (TRSBOX writes GNEW into W(1:N), which BOBYQB reads at its label 60).
#
# Not translated: subroutine RESCUE, which BOBYQB calls only when rounding errors have damaged the denominator of
# the updating formula (Powell: "not invoked in most applications"). When BOBYQB would call it, `_bq_bobyqa`
# throws `BobyqaRescueNotPorted`; the caller decides what to do (see `_l4_stage1_bobyqa` in glmm_lme4.jl).
# Printing (IPRINT) is not translated.
#
# Floating point: minqa.so (minqa 1.2.8 as built by CRAN for arm64 macOS with gfortran) contracts multiply-adds into
# fused multiply-add instructions. To reproduce R's iterates bit for bit, the statements that gfortran fuses are
# written here with `fma` in the same association, read off the disassembly of minqa.so (a product used once is
# fused into its add or subtract; a product that the compiler shares between expressions is not). Other builds of
# minqa (x86_64 without FMA) round differently; the algorithm is the same.
#
# Verification: test/port/runtests_j29_glmm_bobyqa.jl compares the full sequence of evaluated points with the
# sequence of R's minqa::bobyqa on several objectives (exact agreement expected for exactly computed objectives).

"Raised when BOBYQB would call Powell's RESCUE, which is not translated."
struct BobyqaRescueNotPorted <: Exception end
Base.showerror(io::IO, ::BobyqaRescueNotPorted) = print(io, "bobyqa: subroutine RESCUE is not ported")

# minqa calfun: a non-finite x is an error, a non-finite objective is replaced by the largest double
function _bq_calfun(fn, x::Vector{Float64}, nf::Base.RefValue{Int})
    for v in x
        isfinite(v) || throw(ErrorException("non-finite x values not allowed in calfun"))
    end
    nf[] += 1
    f = Float64(fn(copy(x)))
    return isfinite(f) ? f : floatmax(Float64)
end

# ---------------------------------------------------------------------------------------------- PRELIM

function _bq_prelim!(fn, cnt, n, npt, x, xl, xu, rhobeg, maxfun, xbase, xpt, fval, gopt, hq, pq, bmat, zmat, ndim,
                     sl, su)
    half = 0.5; one = 1.0; two = 2.0; zero = 0.0
    rhosq = rhobeg * rhobeg
    recip = one / rhosq
    np = n + 1
    for j in 1:n
        xbase[j] = x[j]
        for k in 1:npt
            xpt[k, j] = zero
        end
        for i in 1:ndim
            bmat[i, j] = zero
        end
    end
    for ih in 1:((n * np) ÷ 2)
        hq[ih] = zero
    end
    for k in 1:npt
        pq[k] = zero
        for j in 1:(npt - np)
            zmat[k, j] = zero
        end
    end
    nf = 0
    kopt = 0
    stepa = zero; stepb = zero; fbeg = zero; ipt = 0; jpt = 0
    while true                                              # label 50
        nfm = nf
        nfx = nf - n
        nf = nf + 1
        if nfm <= 2 * n
            if nfm >= 1 && nfm <= n
                stepa = rhobeg
                su[nfm] == zero && (stepa = -stepa)
                xpt[nf, nfm] = stepa
            elseif nfm > n
                stepa = xpt[nf - n, nfx]
                stepb = -rhobeg
                sl[nfx] == zero && (stepb = min(two * rhobeg, su[nfx]))
                su[nfx] == zero && (stepb = max(-two * rhobeg, sl[nfx]))
                xpt[nf, nfx] = stepb
            end
        else
            itemp = (nfm - np) ÷ n
            jpt = nfm - itemp * n - n
            ipt = jpt + itemp
            if ipt > n
                itemp = jpt
                jpt = ipt - n
                ipt = itemp
            end
            xpt[nf, ipt] = xpt[ipt + 1, ipt]
            xpt[nf, jpt] = xpt[jpt + 1, jpt]
        end
        for j in 1:n
            x[j] = min(max(xl[j], xbase[j] + xpt[nf, j]), xu[j])
            xpt[nf, j] == sl[j] && (x[j] = xl[j])
            xpt[nf, j] == su[j] && (x[j] = xu[j])
        end
        f = _bq_calfun(fn, x, cnt)
        fval[nf] = f
        if nf == 1
            fbeg = f
            kopt = 1
        elseif f < fval[kopt]
            kopt = nf
        end
        if nf <= 2 * n + 1
            if nf >= 2 && nf <= n + 1
                gopt[nfm] = (f - fbeg) / stepa
                if npt < nf + n
                    bmat[1, nfm] = -one / stepa
                    bmat[nf, nfm] = one / stepa
                    bmat[npt + nfm, nfm] = -half * rhosq
                end
            elseif nf >= n + 2
                ih = (nfx * (nfx + 1)) ÷ 2
                temp = (f - fbeg) / stepb
                diff = stepb - stepa
                hq[ih] = two * (temp - gopt[nfx]) / diff
                gopt[nfx] = fma(gopt[nfx], stepb, -(temp * stepa)) / diff
                if stepa * stepb < zero
                    if f < fval[nf - n]
                        fval[nf] = fval[nf - n]
                        fval[nf - n] = f
                        kopt == nf && (kopt = nf - n)
                        xpt[nf - n, nfx] = stepb
                        xpt[nf, nfx] = stepa
                    end
                end
                bmat[1, nfx] = -(stepa + stepb) / (stepa * stepb)
                bmat[nf, nfx] = -half / xpt[nf - n, nfx]
                bmat[nf - n, nfx] = -bmat[1, nfx] - bmat[nf, nfx]
                zmat[1, nfx] = sqrt(two) / (stepa * stepb)
                zmat[nf, nfx] = sqrt(half) / rhosq
                zmat[nf - n, nfx] = -zmat[1, nfx] - zmat[nf, nfx]
            end
        else
            ih = (ipt * (ipt - 1)) ÷ 2 + jpt
            zmat[1, nfx] = recip
            zmat[nf, nfx] = recip
            zmat[ipt + 1, nfx] = -recip
            zmat[jpt + 1, nfx] = -recip
            temp = xpt[nf, ipt] * xpt[nf, jpt]
            hq[ih] = (fbeg - fval[ipt + 1] - fval[jpt + 1] + f) / temp
        end
        (nf < npt && nf < maxfun) || break
    end
    return nf, kopt
end

# ---------------------------------------------------------------------------------------------- TRSBOX

function _bq_trsbox!(n, npt, xpt, xopt, gopt, hq, pq, sl, su, delta, xnew, d, gnew, xbdi, s, hs, hred)
    half = 0.5; one = 1.0; onemin = -1.0; zero = 0.0
    iterc = 0
    nact = 0
    for i in 1:n
        xbdi[i] = zero
        if xopt[i] <= sl[i]
            gopt[i] >= zero && (xbdi[i] = onemin)
        elseif xopt[i] >= su[i]
            gopt[i] <= zero && (xbdi[i] = one)
        end
        xbdi[i] != zero && (nact = nact + 1)
        d[i] = zero
        gnew[i] = gopt[i]
    end
    delsq = delta * delta
    qred = zero
    crvmin = onemin
    beta = zero; stepsq = zero; gredsq = zero; itermax = 0; resid = zero; ds = zero; shs = zero; blen = zero
    stplen = zero; iact = 0; sdec = zero; ggsav = zero; dredsq = zero; dredg = zero; itcsav = 0; sredg = zero
    angbd = zero; xsav = zero; dhs = zero; dhd = zero; redmax = zero; isav = 0; redsav = zero; iu = 0
    rdprev = zero; rdnext = zero; angt = zero; cth = zero; sth = zero; temp = zero
    @label L20
    beta = zero
    @label L30
    stepsq = zero
    for i in 1:n
        if xbdi[i] != zero
            s[i] = zero
        elseif beta == zero
            s[i] = -gnew[i]
        else
            s[i] = fma(beta, s[i], -gnew[i])
        end
        stepsq = stepsq + s[i] * s[i]                       # not fused in minqa.so (disassembly)
    end
    stepsq == zero && @goto L190
    if beta == zero
        gredsq = stepsq
        itermax = iterc + n - nact
    end
    gredsq * delsq <= 1.0e-4 * qred * qred && @goto L190
    @goto L210
    @label L50
    resid = delsq
    ds = zero
    shs = zero
    for i in 1:n
        if xbdi[i] == zero
            resid = fma(-d[i], d[i], resid)
            ds = fma(s[i], d[i], ds)
            shs = fma(s[i], hs[i], shs)
        end
    end
    resid <= zero && @goto L90
    temp = sqrt(fma(stepsq, resid, ds * ds))
    if ds < zero
        blen = (temp - ds) / stepsq
    else
        blen = resid / (temp + ds)
    end
    stplen = blen
    if shs > zero
        stplen = min(blen, gredsq / shs)
    end
    iact = 0
    for i in 1:n
        if s[i] != zero
            xsum = xopt[i] + d[i]
            if s[i] > zero
                temp = (su[i] - xsum) / s[i]
            else
                temp = (sl[i] - xsum) / s[i]
            end
            if temp < stplen
                stplen = temp
                iact = i
            end
        end
    end
    sdec = zero
    if stplen > zero
        iterc = iterc + 1
        temp = shs / stepsq
        if iact == 0 && temp > zero
            crvmin = min(crvmin, temp)
            crvmin == onemin && (crvmin = temp)
        end
        ggsav = gredsq
        gredsq = zero
        for i in 1:n
            gnew[i] = fma(stplen, hs[i], gnew[i])
            xbdi[i] == zero && (gredsq = fma(gnew[i], gnew[i], gredsq))
            d[i] = fma(stplen, s[i], d[i])
        end
        sdec = max(stplen * fma(-(half * stplen), shs, ggsav), zero)
        qred = qred + sdec
    end
    if iact > 0
        nact = nact + 1
        xbdi[iact] = one
        s[iact] < zero && (xbdi[iact] = onemin)
        delsq = fma(-d[iact], d[iact], delsq)
        delsq <= zero && @goto L90
        @goto L20
    end
    if stplen < blen
        iterc == itermax && @goto L190
        sdec <= 0.01 * qred && @goto L190
        beta = gredsq / ggsav
        @goto L30
    end
    @label L90
    crvmin = zero
    @label L100
    nact >= n - 1 && @goto L190
    dredsq = zero
    dredg = zero
    gredsq = zero
    for i in 1:n
        if xbdi[i] == zero
            dredsq = fma(d[i], d[i], dredsq)
            dredg = fma(d[i], gnew[i], dredg)
            gredsq = fma(gnew[i], gnew[i], gredsq)
            s[i] = d[i]
        else
            s[i] = zero
        end
    end
    itcsav = iterc
    @goto L210
    @label L120
    iterc = iterc + 1
    temp = fma(gredsq, dredsq, -(dredg * dredg))
    temp <= 1.0e-4 * qred * qred && @goto L190
    temp = sqrt(temp)
    for i in 1:n
        if xbdi[i] == zero
            s[i] = fma(dredg, d[i], -(dredsq * gnew[i])) / temp
        else
            s[i] = zero
        end
    end
    sredg = -temp
    angbd = one
    iact = 0
    for i in 1:n
        if xbdi[i] == zero
            tempa = xopt[i] + d[i] - sl[i]
            tempb = su[i] - xopt[i] - d[i]
            if tempa <= zero
                nact = nact + 1
                xbdi[i] = onemin
                @goto L100
            elseif tempb <= zero
                nact = nact + 1
                xbdi[i] = one
                @goto L100
            end
            ssq = fma(d[i], d[i], s[i] * s[i])
            temp = fma(-(xopt[i] - sl[i]), xopt[i] - sl[i], ssq)
            if temp > zero
                temp = sqrt(temp) - s[i]
                if angbd * temp > tempa
                    angbd = tempa / temp
                    iact = i
                    xsav = onemin
                end
            end
            temp = fma(-(su[i] - xopt[i]), su[i] - xopt[i], ssq)
            if temp > zero
                temp = sqrt(temp) + s[i]
                if angbd * temp > tempb
                    angbd = tempb / temp
                    iact = i
                    xsav = one
                end
            end
        end
    end
    @goto L210
    @label L150
    shs = zero
    dhs = zero
    dhd = zero
    for i in 1:n
        if xbdi[i] == zero
            shs = fma(s[i], hs[i], shs)
            dhs = fma(d[i], hs[i], dhs)
            dhd = fma(d[i], hred[i], dhd)
        end
    end
    redmax = zero
    isav = 0
    redsav = zero
    iu = trunc(Int, fma(17.0, angbd, 3.1))                 # Fortran: IU=17.0D0*ANGBD+3.1D0 (integer assignment)
    for i in 1:iu
        angt = angbd * Float64(i) / Float64(iu)
        sth = (angt + angt) / (one + angt * angt)
        temp = fma(angt, fma(angt, dhd, -dhs) - dhs, shs)
        rednew = sth * fma(-(half * sth), temp, fma(angt, dredg, -sredg))
        if rednew > redmax
            redmax = rednew
            isav = i
            rdprev = redsav
        elseif i == isav + 1
            rdnext = rednew
        end
        redsav = rednew
    end
    isav == 0 && @goto L190
    if isav < iu
        temp = (rdnext - rdprev) / (redmax + redmax - rdprev - rdnext)
        angt = angbd * fma(half, temp, Float64(isav)) / Float64(iu)
    end
    cth = (one - angt * angt) / (one + angt * angt)       # angt^2 shared: not fused
    sth = (angt + angt) / (one + angt * angt)
    temp = fma(angt, fma(angt, dhd, -dhs) - dhs, shs)
    sdec = sth * fma(-(half * sth), temp, fma(angt, dredg, -sredg))
    sdec <= zero && @goto L190
    dredg = zero
    gredsq = zero
    for i in 1:n
        gnew[i] = fma(cth - one, hred[i], gnew[i]) + sth * hs[i]
        if xbdi[i] == zero
            d[i] = fma(cth, d[i], sth * s[i])
            dredg = fma(d[i], gnew[i], dredg)
            gredsq = fma(gnew[i], gnew[i], gredsq)
        end
        hred[i] = fma(cth, hred[i], sth * hs[i])
    end
    qred = qred + sdec
    if iact > 0 && isav == iu
        nact = nact + 1
        xbdi[iact] = xsav
        @goto L100
    end
    sdec > 0.01 * qred && @goto L120
    @label L190
    dsq = zero
    for i in 1:n
        xnew[i] = max(min(xopt[i] + d[i], su[i]), sl[i])
        xbdi[i] == onemin && (xnew[i] = sl[i])
        xbdi[i] == one && (xnew[i] = su[i])
        d[i] = xnew[i] - xopt[i]
        dsq = fma(d[i], d[i], dsq)
    end
    return dsq, crvmin
    # The following instructions multiply the current S-vector by the second derivative matrix of the
    # quadratic model, putting the product in HS (Powell's label 210).
    @label L210
    ih = 0
    for j in 1:n
        hs[j] = zero
        for i in 1:j
            ih = ih + 1
            i < j && (hs[j] = fma(hq[ih], s[i], hs[j]))
            hs[i] = fma(hq[ih], s[j], hs[i])
        end
    end
    for k in 1:npt
        if pq[k] != zero
            temp = zero
            for j in 1:n
                temp = fma(xpt[k, j], s[j], temp)
            end
            temp = temp * pq[k]
            for i in 1:n
                hs[i] = fma(temp, xpt[k, i], hs[i])
            end
        end
    end
    crvmin != zero && @goto L50
    iterc > itcsav && @goto L150
    for i in 1:n
        hred[i] = hs[i]
    end
    @goto L120
end

# ---------------------------------------------------------------------------------------------- ALTMOV

function _bq_altmov!(n, npt, xpt, xopt, bmat, zmat, ndim, sl, su, kopt, knew, adelt, xnew, xalt, glag, hcol, w)
    half = 0.5; one = 1.0; zero = 0.0
    con = one + sqrt(2.0)
    for k in 1:npt
        hcol[k] = zero
    end
    for j in 1:(npt - n - 1)
        temp = zmat[knew, j]
        for k in 1:npt
            hcol[k] = fma(temp, zmat[k, j], hcol[k])
        end
    end
    alpha = hcol[knew]
    ha = half * alpha
    for i in 1:n
        glag[i] = bmat[knew, i]
    end
    for k in 1:npt
        temp = zero
        for j in 1:n
            temp = fma(xpt[k, j], xopt[j], temp)
        end
        temp = hcol[k] * temp
        for i in 1:n
            glag[i] = fma(temp, xpt[k, i], glag[i])
        end
    end
    presav = zero
    ksav = 0; stpsav = zero; ibdsav = 0
    for k in 1:npt
        k == kopt && continue
        dderiv = zero
        distsq = zero
        for i in 1:n
            temp = xpt[k, i] - xopt[i]
            dderiv = fma(glag[i], temp, dderiv)
            distsq = fma(temp, temp, distsq)
        end
        subd = adelt / sqrt(distsq)
        slbd = -subd
        ilbd = 0
        iubd = 0
        sumin = min(one, subd)
        for i in 1:n
            temp = xpt[k, i] - xopt[i]
            if temp > zero
                if slbd * temp < sl[i] - xopt[i]
                    slbd = (sl[i] - xopt[i]) / temp
                    ilbd = -i
                end
                if subd * temp > su[i] - xopt[i]
                    subd = max(sumin, (su[i] - xopt[i]) / temp)
                    iubd = i
                end
            elseif temp < zero
                if slbd * temp > su[i] - xopt[i]
                    slbd = (su[i] - xopt[i]) / temp
                    ilbd = i
                end
                if subd * temp < sl[i] - xopt[i]
                    subd = max(sumin, (sl[i] - xopt[i]) / temp)
                    iubd = -i
                end
            end
        end
        if k == knew
            diff = dderiv - one
            step = slbd
            vlag = slbd * (dderiv - slbd * diff)                # diff*slbd is shared: not fused
            isbd = ilbd
            temp = subd * (dderiv - subd * diff)
            if abs(temp) > abs(vlag)
                step = subd
                vlag = temp
                isbd = iubd
            end
            tempd = half * dderiv
            tempa = tempd - diff * slbd
            tempb = tempd - diff * subd
            if tempa * tempb < zero
                temp = tempd * tempd / diff
                if abs(temp) > abs(vlag)
                    step = tempd / diff
                    vlag = temp
                    isbd = 0
                end
            end
        else
            step = slbd
            vlag = slbd * (one - slbd)
            isbd = ilbd
            temp = subd * (one - subd)
            if abs(temp) > abs(vlag)
                step = subd
                vlag = temp
                isbd = iubd
            end
            if subd > half
                if abs(vlag) < 0.25
                    step = half
                    vlag = 0.25
                    isbd = 0
                end
            end
            vlag = vlag * dderiv
        end
        temp = step * (one - step) * distsq
        predsq = vlag * vlag * fma(ha * temp, temp, vlag * vlag)
        if predsq > presav
            presav = predsq
            ksav = k
            stpsav = step
            ibdsav = isbd
        end
    end
    for i in 1:n
        temp = fma(stpsav, xpt[ksav, i] - xopt[i], xopt[i])
        xnew[i] = max(sl[i], min(su[i], temp))
    end
    ibdsav < 0 && (xnew[-ibdsav] = sl[-ibdsav])
    ibdsav > 0 && (xnew[ibdsav] = su[ibdsav])
    bigstp = adelt + adelt
    iflag = 0
    cauchy = zero; csave = zero; step = zero
    while true                                              # label 100
        wfixsq = zero
        ggfree = zero
        for i in 1:n
            w[i] = zero
            tempa = min(xopt[i] - sl[i], glag[i])
            tempb = max(xopt[i] - su[i], glag[i])
            if tempa > zero || tempb < zero
                w[i] = bigstp
                ggfree = fma(glag[i], glag[i], ggfree)
            end
        end
        if ggfree == zero
            cauchy = zero
            return alpha, cauchy                            # GOTO 200
        end
        while true                                          # label 120
            temp = adelt * adelt - wfixsq                       # adelt^2 hoisted: not fused
            temp > zero || break
            wsqsav = wfixsq
            step = sqrt(temp / ggfree)
            ggfree = zero
            for i in 1:n
                if w[i] == bigstp
                    temp = fma(-step, glag[i], xopt[i])
                    if temp <= sl[i]
                        w[i] = sl[i] - xopt[i]
                        wfixsq = fma(w[i], w[i], wfixsq)
                    elseif temp >= su[i]
                        w[i] = su[i] - xopt[i]
                        wfixsq = fma(w[i], w[i], wfixsq)
                    else
                        ggfree = fma(glag[i], glag[i], ggfree)
                    end
                end
            end
            (wfixsq > wsqsav && ggfree > zero) || break
        end
        gw = zero
        for i in 1:n
            if w[i] == bigstp
                w[i] = -step * glag[i]
                xalt[i] = max(sl[i], min(su[i], xopt[i] + w[i]))
            elseif w[i] == zero
                xalt[i] = xopt[i]
            elseif glag[i] > zero
                xalt[i] = sl[i]
            else
                xalt[i] = su[i]
            end
            gw = fma(glag[i], w[i], gw)
        end
        curv = zero
        for k in 1:npt
            temp = zero
            for j in 1:n
                temp = fma(xpt[k, j], w[j], temp)
            end
            curv = fma(hcol[k] * temp, temp, curv)
        end
        iflag == 1 && (curv = -curv)
        if curv > -gw && curv < -con * gw
            scale = -gw / curv
            for i in 1:n
                temp = fma(scale, w[i], xopt[i])
                xalt[i] = max(sl[i], min(su[i], temp))
            end
            cauchy = (half * gw * scale)^2
        else
            cauchy = (gw + half * curv)^2
        end
        if iflag == 0
            for i in 1:n
                glag[i] = -glag[i]
                w[n + i] = xalt[i]
            end
            csave = cauchy
            iflag = 1
            continue                                        # GOTO 100
        end
        break
    end
    if csave > cauchy
        for i in 1:n
            xalt[i] = w[n + i]
        end
        cauchy = csave
    end
    return alpha, cauchy
end

# ---------------------------------------------------------------------------------------------- UPDATE

function _bq_update!(n, npt, bmat, zmat, ndim, vlag, beta, denom, knew, w)
    one = 1.0; zero = 0.0
    nptm = npt - n - 1
    ztest = zero
    for k in 1:npt, j in 1:nptm
        ztest = max(ztest, abs(zmat[k, j]))
    end
    ztest = 1.0e-20 * ztest
    for j in 2:nptm
        if abs(zmat[knew, j]) > ztest
            temp = sqrt(fma(zmat[knew, 1], zmat[knew, 1], zmat[knew, j] * zmat[knew, j]))
            tempa = zmat[knew, 1] / temp
            tempb = zmat[knew, j] / temp
            for i in 1:npt
                temp = fma(tempa, zmat[i, 1], tempb * zmat[i, j])
                zmat[i, j] = fma(tempa, zmat[i, j], -(tempb * zmat[i, 1]))
                zmat[i, 1] = temp
            end
        end
        zmat[knew, j] = zero
    end
    for i in 1:npt
        w[i] = zmat[knew, 1] * zmat[i, 1]
    end
    alpha = w[knew]
    tau = vlag[knew]
    vlag[knew] = vlag[knew] - one
    temp = sqrt(denom)
    tempb = zmat[knew, 1] / temp
    tempa = tau / temp
    for i in 1:npt
        zmat[i, 1] = fma(tempa, zmat[i, 1], -(tempb * vlag[i]))
    end
    for j in 1:n
        jp = npt + j
        w[jp] = bmat[knew, j]
        tempa = fma(alpha, vlag[jp], -(tau * w[jp])) / denom
        tempb = fma(-beta, w[jp], -(tau * vlag[jp])) / denom
        for i in 1:jp
            bmat[i, j] = fma(tempb, w[i], fma(tempa, vlag[i], bmat[i, j]))
            i > npt && (bmat[jp, i - npt] = bmat[i, j])
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------- BOBYQB

# Returns (f, ierr) and leaves the final point in x. ierr as minqa's Fortran: 0 normal, 320 cancellation in a
# denominator, 390 maxfun reached, 430 a trust region step failed to reduce Q.
function _bq_bobyqb!(fn, cnt, n, npt, x, xl, xu, rhobeg, rhoend, maxfun, w)
    half = 0.5; one = 1.0; ten = 10.0; tenth = 0.1; two = 2.0; zero = 0.0
    np = n + 1
    nptm = npt - np
    nh = (n * np) ÷ 2
    ndim = npt + n
    xbase = zeros(n); xpt = zeros(npt, n); fval = zeros(npt); xopt = zeros(n); gopt = zeros(n); hq = zeros(nh)
    pq = zeros(npt); bmat = zeros(ndim, n); zmat = zeros(npt, max(nptm, 0)); sl = zeros(n); su = zeros(n)
    xnew = zeros(n); xalt = zeros(n); d = zeros(n); vlag = zeros(ndim)
    # SL and SU as set by the driver BOBYQA (they arrive in w[1:2n] of this function's caller)
    for j in 1:n
        sl[j] = w.sl[j]; su[j] = w.su[j]
    end
    W = w.w
    ierr = 0
    nf, kopt = _bq_prelim!(fn, cnt, n, npt, x, xl, xu, rhobeg, maxfun, xbase, xpt, fval, gopt, hq, pq, bmat, zmat,
                           ndim, sl, su)
    xoptsq = zero
    for i in 1:n
        xopt[i] = xpt[kopt, i]
        xoptsq = fma(xopt[i], xopt[i], xoptsq)
    end
    fsave = fval[1]
    f = zero
    kbase = 1; rho = zero; delta = zero; nresc = 0; ntrits = 0; diffa = zero; diffb = zero; diffc = zero; itest = 0
    nfsav = 0; dsq = zero; crvmin = zero; dnorm = zero; distsq = zero; knew = 0; adelt = zero; alpha = zero
    cauchy = zero; beta = zero; denom = zero; ratio = zero; vquad = zero; diff = zero; fopt = zero
    if nf < npt
        ierr = 390
        @goto L720
    end
    kbase = 1
    rho = rhobeg
    delta = rho
    nresc = nf
    ntrits = 0
    diffa = zero
    diffb = zero
    itest = 0
    nfsav = nf
    @label L20
    if kopt != kbase
        ih = 0
        for j in 1:n
            for i in 1:j
                ih = ih + 1
                i < j && (gopt[j] = fma(hq[ih], xopt[i], gopt[j]))
                gopt[i] = fma(hq[ih], xopt[j], gopt[i])
            end
        end
        if nf > npt
            for k in 1:npt
                temp = zero
                for j in 1:n
                    temp = fma(xpt[k, j], xopt[j], temp)
                end
                temp = pq[k] * temp
                for i in 1:n
                    gopt[i] = fma(temp, xpt[k, i], gopt[i])
                end
            end
        end
    end
    @label L60
    dsq, crvmin = _bq_trsbox!(n, npt, xpt, xopt, gopt, hq, pq, sl, su, delta, xnew, d, view(W, 1:n),
                              view(W, np:(np + n - 1)), view(W, (np + n):(np + 2n - 1)),
                              view(W, (np + 2n):(np + 3n - 1)), view(W, (np + 3n):(np + 4n - 1)))
    dnorm = min(delta, sqrt(dsq))
    if dnorm < half * rho
        ntrits = -1
        distsq = (ten * rho)^2
        nf <= nfsav + 2 && @goto L650
        errbig = max(diffa, diffb, diffc)
        frhosq = 0.125 * rho * rho
        (crvmin > zero && errbig > frhosq * crvmin) && @goto L650
        bdtol = errbig / rho
        for j in 1:n
            bdtest = bdtol
            xnew[j] == sl[j] && (bdtest = W[j])
            xnew[j] == su[j] && (bdtest = -W[j])
            if bdtest < bdtol
                curv = hq[(j + j * j) ÷ 2]
                for k in 1:npt
                    curv = fma(pq[k], xpt[k, j] * xpt[k, j], curv)
                end
                bdtest = fma(half * curv, rho, bdtest)
                bdtest < bdtol && @goto L650
            end
        end
        @goto L680
    end
    ntrits = ntrits + 1
    @label L90
    if dsq <= 1.0e-3 * xoptsq
        fracsq = 0.25 * xoptsq
        sumpq = zero
        for k in 1:npt
            sumpq = sumpq + pq[k]
            sum_ = -half * xoptsq
            for i in 1:n
                sum_ = fma(xpt[k, i], xopt[i], sum_)
            end
            W[npt + k] = sum_
            temp = fma(-half, sum_, fracsq)
            for i in 1:n
                W[i] = bmat[k, i]
                vlag[i] = fma(sum_, xpt[k, i], temp * xopt[i])
                ip = npt + i
                for j in 1:i
                    bmat[ip, j] = fma(vlag[i], W[j], fma(W[i], vlag[j], bmat[ip, j]))
                end
            end
        end
        for jj in 1:nptm
            sumz = zero
            sumw = zero
            for k in 1:npt
                sumz = sumz + zmat[k, jj]
                vlag[k] = W[npt + k] * zmat[k, jj]
                sumw = sumw + vlag[k]
            end
            for j in 1:n
                sum_ = fma(fracsq, sumz, -(half * sumw)) * xopt[j]
                for k in 1:npt
                    sum_ = fma(vlag[k], xpt[k, j], sum_)
                end
                W[j] = sum_
                for k in 1:npt
                    bmat[k, j] = fma(sum_, zmat[k, jj], bmat[k, j])
                end
            end
            for i in 1:n
                ip = i + npt
                temp = W[i]
                for j in 1:i
                    bmat[ip, j] = fma(temp, W[j], bmat[ip, j])
                end
            end
        end
        ih = 0
        for j in 1:n
            W[j] = -half * sumpq * xopt[j]
            for k in 1:npt
                W[j] = fma(pq[k], xpt[k, j], W[j])
                xpt[k, j] = xpt[k, j] - xopt[j]
            end
            for i in 1:j
                ih = ih + 1
                hq[ih] = fma(xopt[i], W[j], fma(W[i], xopt[j], hq[ih]))
                bmat[npt + i, j] = bmat[npt + j, i]
            end
        end
        for i in 1:n
            xbase[i] = xbase[i] + xopt[i]
            xnew[i] = xnew[i] - xopt[i]
            sl[i] = sl[i] - xopt[i]
            su[i] = su[i] - xopt[i]
            xopt[i] = zero
        end
        xoptsq = zero
    end
    ntrits == 0 && @goto L210
    @goto L230
    @label L190
    throw(BobyqaRescueNotPorted())
    @label L210
    alpha, cauchy = _bq_altmov!(n, npt, xpt, xopt, bmat, zmat, ndim, sl, su, kopt, knew, adelt, xnew, xalt,
                                view(W, 1:n), view(W, np:(np + npt - 1)), view(W, (ndim + 1):(ndim + 2n)))
    for i in 1:n
        d[i] = xnew[i] - xopt[i]
    end
    @label L230
    for k in 1:npt
        suma = zero
        sumb = zero
        sum_ = zero
        for j in 1:n
            suma = fma(xpt[k, j], d[j], suma)
            sumb = fma(xpt[k, j], xopt[j], sumb)
            sum_ = fma(bmat[k, j], d[j], sum_)
        end
        W[k] = suma * fma(half, suma, sumb)
        vlag[k] = sum_
        W[npt + k] = suma
    end
    beta = zero
    for jj in 1:nptm
        sum_ = zero
        for k in 1:npt
            sum_ = fma(zmat[k, jj], W[k], sum_)
        end
        beta = fma(-sum_, sum_, beta)
        for k in 1:npt
            vlag[k] = fma(sum_, zmat[k, jj], vlag[k])
        end
    end
    dsq = zero
    bsum = zero
    dx = zero
    for j in 1:n
        dsq = fma(d[j], d[j], dsq)
        sum_ = zero
        for k in 1:npt
            sum_ = fma(W[k], bmat[k, j], sum_)
        end
        bsum = fma(sum_, d[j], bsum)
        jp = npt + j
        for i in 1:n
            sum_ = fma(bmat[jp, i], d[i], sum_)
        end
        vlag[jp] = sum_
        bsum = fma(sum_, d[j], bsum)
        dx = fma(d[j], xopt[j], dx)
    end
    beta = fma(dsq, xoptsq + dx + dx + half * dsq, dx * dx) + beta - bsum   # as fused in minqa.so
    vlag[kopt] = vlag[kopt] + one
    if ntrits == 0
        denom = fma(alpha, beta, vlag[knew] * vlag[knew])
        if denom < cauchy && cauchy > zero
            for i in 1:n
                xnew[i] = xalt[i]
                d[i] = xnew[i] - xopt[i]
            end
            cauchy = zero
            @goto L230
        end
        if denom <= half * vlag[knew]^2
            nf > nresc && @goto L190
            ierr = 320
            @goto L720
        end
    else
        delsq = delta * delta
        scaden = zero
        biglsq = zero
        knew = 0
        for k in 1:npt
            k == kopt && continue
            hdiag = zero
            for jj in 1:nptm
                hdiag = fma(zmat[k, jj], zmat[k, jj], hdiag)
            end
            den = fma(beta, hdiag, vlag[k] * vlag[k])
            distsq = zero
            for j in 1:n
                distsq = fma(xpt[k, j] - xopt[j], xpt[k, j] - xopt[j], distsq)
            end
            temp = max(one, (distsq / delsq)^2)
            if temp * den > scaden
                scaden = temp * den
                knew = k
                denom = den
            end
            biglsq = max(biglsq, temp * vlag[k]^2)
        end
        if scaden <= half * biglsq
            nf > nresc && @goto L190
            ierr = 320
            @goto L720
        end
    end
    @label L360
    for i in 1:n
        x[i] = min(max(xl[i], xbase[i] + xnew[i]), xu[i])
        xnew[i] == sl[i] && (x[i] = xl[i])
        xnew[i] == su[i] && (x[i] = xu[i])
    end
    if nf >= maxfun
        ierr = 390
        @goto L720
    end
    nf = nf + 1
    f = _bq_calfun(fn, x, cnt)
    if ntrits == -1
        fsave = f
        @goto L720
    end
    fopt = fval[kopt]
    vquad = zero
    ih = 0
    for j in 1:n
        vquad = fma(d[j], gopt[j], vquad)
        for i in 1:j
            ih = ih + 1
            temp = d[i] * d[j]
            i == j && (temp = half * temp)
            vquad = fma(hq[ih], temp, vquad)
        end
    end
    for k in 1:npt
        vquad = fma(half * pq[k], W[npt + k] * W[npt + k], vquad)
    end
    diff = f - fopt - vquad
    diffc = diffb
    diffb = diffa
    diffa = abs(diff)
    dnorm > rho && (nfsav = nf)
    if ntrits > 0
        if vquad >= zero
            ierr = 430
            @goto L720
        end
        ratio = (f - fopt) / vquad
        if ratio <= tenth
            delta = min(half * delta, dnorm)
        elseif ratio <= 0.7
            delta = max(half * delta, dnorm)
        else
            delta = max(half * delta, dnorm + dnorm)
        end
        delta <= 1.5 * rho && (delta = rho)
        if f < fopt
            ksav = knew
            densav = denom
            delsq = delta * delta
            scaden = zero
            biglsq = zero
            knew = 0
            for k in 1:npt
                hdiag = zero
                for jj in 1:nptm
                    hdiag = fma(zmat[k, jj], zmat[k, jj], hdiag)
                end
                den = fma(beta, hdiag, vlag[k] * vlag[k])
                distsq = zero
                for j in 1:n
                    distsq = fma(xpt[k, j] - xnew[j], xpt[k, j] - xnew[j], distsq)
                end
                temp = max(one, (distsq / delsq)^2)
                if temp * den > scaden
                    scaden = temp * den
                    knew = k
                    denom = den
                end
                biglsq = max(biglsq, temp * vlag[k]^2)
            end
            if scaden <= half * biglsq
                knew = ksav
                denom = densav
            end
        end
    end
    _bq_update!(n, npt, bmat, zmat, ndim, vlag, beta, denom, knew, W)
    ih = 0
    pqold = pq[knew]
    pq[knew] = zero
    for i in 1:n
        temp = pqold * xpt[knew, i]
        for j in 1:i
            ih = ih + 1
            hq[ih] = fma(temp, xpt[knew, j], hq[ih])
        end
    end
    for jj in 1:nptm
        temp = diff * zmat[knew, jj]
        for k in 1:npt
            pq[k] = fma(temp, zmat[k, jj], pq[k])
        end
    end
    fval[knew] = f
    for i in 1:n
        xpt[knew, i] = xnew[i]
        W[i] = bmat[knew, i]
    end
    for k in 1:npt
        suma = zero
        for jj in 1:nptm
            suma = fma(zmat[knew, jj], zmat[k, jj], suma)
        end
        sumb = zero
        for j in 1:n
            sumb = fma(xpt[k, j], xopt[j], sumb)
        end
        temp = suma * sumb
        for i in 1:n
            W[i] = fma(temp, xpt[k, i], W[i])
        end
    end
    for i in 1:n
        gopt[i] = fma(diff, W[i], gopt[i])
    end
    if f < fopt
        kopt = knew
        xoptsq = zero
        ih = 0
        for j in 1:n
            xopt[j] = xnew[j]
            xoptsq = fma(xopt[j], xopt[j], xoptsq)
            for i in 1:j
                ih = ih + 1
                i < j && (gopt[j] = fma(hq[ih], d[i], gopt[j]))
                gopt[i] = fma(hq[ih], d[j], gopt[i])
            end
        end
        for k in 1:npt
            temp = zero
            for j in 1:n
                temp = fma(xpt[k, j], d[j], temp)
            end
            temp = pq[k] * temp
            for i in 1:n
                gopt[i] = fma(temp, xpt[k, i], gopt[i])
            end
        end
    end
    if ntrits > 0
        for k in 1:npt
            vlag[k] = fval[k] - fval[kopt]
            W[k] = zero
        end
        for j in 1:nptm
            sum_ = zero
            for k in 1:npt
                sum_ = fma(zmat[k, j], vlag[k], sum_)
            end
            for k in 1:npt
                W[k] = fma(sum_, zmat[k, j], W[k])
            end
        end
        for k in 1:npt
            sum_ = zero
            for j in 1:n
                sum_ = fma(xpt[k, j], xopt[j], sum_)
            end
            W[k + npt] = W[k]
            W[k] = sum_ * W[k]
        end
        gqsq = zero
        gisq = zero
        for i in 1:n
            sum_ = zero
            for k in 1:npt
                sum_ = fma(xpt[k, i], W[k], fma(bmat[k, i], vlag[k], sum_))
            end
            if xopt[i] == sl[i]
                gqsq = fma(min(zero, gopt[i]), min(zero, gopt[i]), gqsq)
                gisq = fma(min(zero, sum_), min(zero, sum_), gisq)
            elseif xopt[i] == su[i]
                gqsq = fma(max(zero, gopt[i]), max(zero, gopt[i]), gqsq)
                gisq = fma(max(zero, sum_), max(zero, sum_), gisq)
            else
                gqsq = fma(gopt[i], gopt[i], gqsq)
                gisq = fma(sum_, sum_, gisq)
            end
            vlag[npt + i] = sum_
        end
        itest = itest + 1
        gqsq < ten * gisq && (itest = 0)
        if itest >= 3
            for i in 1:max(npt, nh)
                i <= n && (gopt[i] = vlag[npt + i])
                i <= npt && (pq[i] = W[npt + i])
                i <= nh && (hq[i] = zero)
                itest = 0
            end
        end
    end
    ntrits == 0 && @goto L60
    f <= fma(tenth, vquad, fopt) && @goto L60
    distsq = max((two * delta)^2, (ten * rho)^2)
    @label L650
    knew = 0
    for k in 1:npt
        sum_ = zero
        for j in 1:n
            sum_ = fma(xpt[k, j] - xopt[j], xpt[k, j] - xopt[j], sum_)
        end
        if sum_ > distsq
            knew = k
            distsq = sum_
        end
    end
    if knew > 0
        dist = sqrt(distsq)
        if ntrits == -1
            delta = min(tenth * delta, half * dist)
            delta <= 1.5 * rho && (delta = rho)
        end
        ntrits = 0
        adelt = max(min(tenth * dist, delta), rho)
        dsq = adelt * adelt
        @goto L90
    end
    ntrits == -1 && @goto L680
    ratio > zero && @goto L60
    max(delta, dnorm) > rho && @goto L60
    @label L680
    if rho > rhoend
        delta = half * rho
        ratio = rho / rhoend
        if ratio <= 16.0
            rho = rhoend
        elseif ratio <= 250.0
            rho = sqrt(ratio) * rhoend
        else
            rho = tenth * rho
        end
        delta = max(delta, rho)
        ntrits = 0
        nfsav = nf
        @goto L60
    end
    ntrits == -1 && @goto L360
    @label L720
    if fval[kopt] <= fsave
        for i in 1:n
            x[i] = min(max(xl[i], xbase[i] + xopt[i]), xu[i])
            xopt[i] == sl[i] && (x[i] = xl[i])
            xopt[i] == su[i] && (x[i] = xu[i])
        end
        f = fval[kopt]
    end
    return f, ierr
end

# ---------------------------------------------------------------------------------------------- BOBYQA (driver)

# Fortran BOBYQA: checks NPT and the bound ranges, sets SL and SU and moves x away from bounds closer than RHOBEG.
function _bq_driver!(fn, cnt, n, npt, x, xl, xu, rhobeg, rhoend, maxfun)
    np = n + 1
    (npt < n + 2 || npt > ((n + 2) * np) ÷ 2) && return 0.0, 10
    ndim = npt + n
    sl = zeros(n); su = zeros(n)
    zero = 0.0
    for j in 1:n
        temp = xu[j] - xl[j]
        temp < rhobeg + rhobeg && return 0.0, 20
        sl[j] = xl[j] - x[j]
        su[j] = xu[j] - x[j]
        if sl[j] >= -rhobeg
            if sl[j] >= zero
                x[j] = xl[j]
                sl[j] = zero
                su[j] = temp
            else
                x[j] = xl[j] + rhobeg
                sl[j] = -rhobeg
                su[j] = max(xu[j] - x[j], rhobeg)
            end
        elseif su[j] <= rhobeg
            if su[j] <= zero
                x[j] = xu[j]
                sl[j] = -temp
                su[j] = zero
            else
                x[j] = xu[j] - rhobeg
                sl[j] = min(xl[j] - x[j], -rhobeg)
                su[j] = rhobeg
            end
        end
    end
    # work space of BOBYQB beyond the named arrays: indices up to NDIM + 2N (ALTMOV) and NP + 4N - 1 (TRSBOX)
    W = zeros(max(2 * ndim + 2n, np + 5n))
    return _bq_bobyqb!(fn, cnt, n, npt, x, xl, xu, rhobeg, rhoend, maxfun, (sl=sl, su=su, w=W))
end

"""
    _bq_bobyqa(fn, par; lower=-Inf, upper=Inf, npt=nothing, rhobeg=nothing, rhoend=nothing, maxfun=10000)
        -> (par, fval, feval, ierr, msg)

`minqa::bobyqa(par, fn, lower, upper, control)`: evaluates `fn(par)` once (minqa's `checkObj`), runs Powell's
BOBYQA, and evaluates `fn` once more at the returned point (minqa's `fval`). `ierr` and `msg` follow minqa
(0 "Normal exit from bobyqa", 1 maxfun, 2 npt, 3 trust region step, 4 bound range, 5 cancellation).
"""
function _bq_bobyqa(fn, par::AbstractVector{<:Real}; lower=-Inf, upper=Inf, npt=nothing, rhobeg=nothing,
                    rhoend=nothing, maxfun::Integer=10000)
    x = Float64.(collect(par))
    n = length(x)
    all(isfinite, x) || throw(ErrorException("all(is.finite(par)) is not TRUE"))
    npt_ = npt === nothing ? min(n + 2, 2n) : Int(npt)
    npt_ = max(n + 2, min(npt_, ((n + 1) * (n + 2)) ÷ 2))
    rb = rhobeg === nothing ? min(0.95, 0.2 * maximum(abs.(x))) : Float64(rhobeg)
    re = rhoend === nothing ? 1e-6 * rb : Float64(rhoend)
    (0 < re && re <= rb) || throw(ErrorException("0 < ctrl\$rhoend is not TRUE"))
    checkobj = fn(copy(x))
    lo = lower isa Real ? fill(Float64(lower), n) : Float64.(collect(lower))
    up = upper isa Real ? fill(Float64(upper), n) : Float64.(collect(upper))
    (length(lo) == n && length(up) == n && all(lo .< up)) || throw(ErrorException("length(lower) == n, length(upper) == n, all(lower < upper) are not all TRUE"))
    any((x .< lo) .| (x .> up)) && throw(ErrorException("Starting values violate bounds"))
    rng = up .- lo
    if any(rng .< 2 * rb)
        rb = 0.2 * minimum(rng)                             # minqa warns: "Changing rhobeg"
    end
    # minqa: with all bounds finite and force.start = FALSE, a start closer than rhobeg to a bound is moved
    if all(isfinite, up) && all(isfinite, lo)
        i = rng .< rb
        any(i) && (x[i] .= lo[i] .+ rb)
        i = rng .< rb
        any(i) && (x[i] .= up[i] .- rb)
    end
    cnt = Ref(0)
    _, ierr = _bq_driver!(fn, cnt, n, npt_, x, lo, up, rb, re, Int(maxfun))
    fval = Float64(fn(copy(x)))                              # minqa rval(): fval = fn(par)
    msg = "Normal exit from bobyqa"
    code = ierr
    if ierr == 10
        code = 2; msg = "bobyqa -- NPT is not in the required interval"
    elseif ierr == 320
        code = 5; msg = "bobyqa detected too much cancellation in denominator"
    elseif ierr == 390
        code = 1; msg = "bobyqa -- maximum number of function evaluations exceeded"
    elseif ierr == 430
        code = 3; msg = "bobyqa -- a trust region step failed to reduce q"
    elseif ierr == 20
        code = 4; msg = "bobyqa -- one of the box constraint ranges is too small (< 2*RHOBEG)"
    end
    return (par=x, fval=fval, feval=cnt[], ierr=code, msg=msg, checkobj=checkobj)
end
