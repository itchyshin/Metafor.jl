# SPDX-License-Identifier: GPL-2.0-only (this translation; see the LICENCE note below for the original)
#
# R's optim(method = "L-BFGS-B") with gr = NULL (R's own central-difference gradient): a routine-by-
# routine Julia translation of L-BFGS-B version 2.3 as shipped in R 4.6.0 (src/appl/lbfgsb.c), of the
# C driver lbfgsb() (src/appl/optim.c), and of fminfn()/fmingr() and the L-BFGS-B branch of optim()
# (src/library/stats/src/optim.c, R code in src/library/stats/R/optim.R).
#
# Credits and sources
#   * L-BFGS-B (version 2.3, NEOS, November 1994, latest revision April 1997) by Ciyou Zhu, Richard H.
#     Byrd and Jorge Nocedal (in collaboration with P. Lu-Chen); Optimization Technology Center,
#     Argonne National Laboratory and Northwestern University. References: Byrd, Lu, Nocedal and Zhu
#     (1995), "A limited memory algorithm for bound constrained optimization", SIAM J. Sci. Comput.
#     16, 1190-1208; Zhu, Byrd, Lu and Nocedal (1994), Tech. Report NAM-11, Northwestern University.
#     The line search is MINPACK-2 dcsrch/dcstep (J. J. More' and D. J. Thuente; Argonne National
#     Laboratory).
#   * The C text (an f2c translation of the Fortran, with later hand modifications: static variables,
#     no file output, the 'static'/'isave' re-arrangements) is by the R Core Team,
#     src/appl/lbfgsb.c, Copyright (C) 2000-2023 The R Core Team, of R 4.6.0 (R is GPL-2 | GPL-3; the
#     C file's own header grants GPL version 2 or (at your option) any later version).
#   * LINPACK dpofa and dtrsl (Cleve Moler, University of New Mexico, Argonne National Laboratory;
#     G. W. Stewart, University of Maryland, Argonne National Laboratory; "this version dated
#     08/14/78"), as modified for R (src/appl/dpofa.f: "Modified 2002-05-20 for R to add a tolerance of
#     positive definiteness", eps = 1e-14). BLAS ddot/daxpy/dcopy/dscal are written out in the
#     operation order of the reference BLAS.
#
# LICENCE OF THE ORIGINAL L-BFGS-B CODE: as stated in the header comment of lbfgsb.c of R 4.6.0:
# "The code for method 'L-BFGS-B' is based on Fortran code by Zhu, Byrd, Lu-Chen and Nocedal obtained
# from Netlib (file 'opt/lbfgs_bcm.shar'). The Fortran files contained no copyright information."
# No licence of the original authors is therefore recorded in the R sources; this translation follows
# R's GPL-2-or-later C file. See NOTICE and PROVENANCE.md.
#
# Faithfulness: the arithmetic and the order of decisions are those of the C code. Variable names are
# kept. The Fortran reverse communication of setulb/mainlb with the driver lbfgsb() is folded into a
# single call of mainlb! (the driver's actions at 'FG_START', 'FG_LNSRCH' and 'NEW_X' are performed
# in place, in the same order); lnsrlb!/dcsrch keep their own re-entrant task protocol. The C `max`
# and `min` macros ((a < b) ? b : a and (a > b) ? b : a) are reproduced (_cmax, _cmin) so NaN
# handling is R's. Printing (trace) is not translated: R's default trace = 0 gives iprint = -1.
# No @fastmath, @simd or muladd anywhere (R on arm64 contracts a*b+c into fma; not reproduced).

module OptimLbfgsb

# nothing is exported (Base only; no package is used); use OptimLbfgsb.optim_lbfgsb

# ---------------------------------------------------------------------------------------------
# C macros and BLAS kernels (reference BLAS operation order)
# ---------------------------------------------------------------------------------------------

@inline _cmax(a, b) = (a < b) ? b : a      # #define max(a, b) (a < b)?(b):(a)
@inline _cmin(a, b) = (a > b) ? b : a      # #define min(a, b) (a > b)?(b):(a)
@inline _isfinite(x) = isfinite(x)         # R_FINITE

function _ddot(n::Int, x, y)
    dtemp = 0.0
    n <= 0 && return dtemp
    for i in 1:n
        dtemp = dtemp + x[i] * y[i]
    end
    return dtemp
end

function _daxpy!(n::Int, da::Float64, x, y)
    n <= 0 && return nothing
    da == 0.0 && return nothing
    for i in 1:n
        y[i] = y[i] + da * x[i]
    end
    return nothing
end

function _dcopy!(n::Int, x, y)
    for i in 1:n
        y[i] = x[i]
    end
    return nothing
end

function _dscal!(n::Int, da::Float64, x)
    for i in 1:n
        x[i] = da * x[i]
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# LINPACK dpofa and dtrsl (src/appl/dpofa.f, src/appl/dtrsl.f)
# ---------------------------------------------------------------------------------------------

# dpofa(a, lda, n, info): Cholesky factor (upper, a = r'r) of the leading n x n block of `a`.
function dpofa!(a, n::Int)
    eps = 1.0e-14
    for j in 1:n
        s = 0.0
        jm1 = j - 1
        for k in 1:jm1
            t = a[k, j] - _ddot(k - 1, view(a, 1:(k - 1), k), view(a, 1:(k - 1), j))
            t = t / a[k, k]
            a[k, j] = t
            s = s + t * t
        end
        s = a[j, j] - s
        if s <= eps * abs(a[j, j])
            return j
        end
        a[j, j] = sqrt(s)
    end
    return 0
end

# dtrsl(t, ldt, n, b, job, info): job = 00 t lower, t*x=b; 01 t upper, t*x=b; 10 t lower,
# trans(t)*x=b; 11 t upper, trans(t)*x=b.  b is a vector of length n (overwritten by x).
function dtrsl!(t, n::Int, b, job::Int)
    for info in 1:n
        if t[info, info] == 0.0
            return info
        end
    end
    kase = 1
    if job % 10 != 0
        kase = 2
    end
    if (job % 100) ÷ 10 != 0
        kase = kase + 2
    end
    if kase == 1
        b[1] = b[1] / t[1, 1]
        if n >= 2
            for j in 2:n
                temp = -b[j - 1]
                _daxpy!(n - j + 1, temp, view(t, j:n, j - 1), view(b, j:n))
                b[j] = b[j] / t[j, j]
            end
        end
    elseif kase == 2
        b[n] = b[n] / t[n, n]
        if n >= 2
            for jj in 2:n
                j = n - jj + 1
                temp = -b[j + 1]
                _daxpy!(j, temp, view(t, 1:j, j + 1), view(b, 1:j))
                b[j] = b[j] / t[j, j]
            end
        end
    elseif kase == 3
        b[n] = b[n] / t[n, n]
        if n >= 2
            for jj in 2:n
                j = n - jj + 1
                b[j] = b[j] - _ddot(jj - 1, view(t, (j + 1):n, j), view(b, (j + 1):n))
                b[j] = b[j] / t[j, j]
            end
        end
    else
        b[1] = b[1] / t[1, 1]
        if n >= 2
            for j in 2:n
                b[j] = b[j] - _ddot(j - 1, view(t, 1:(j - 1), j), view(b, 1:(j - 1)))
                b[j] = b[j] / t[j, j]
            end
        end
    end
    return 0
end

# ---------------------------------------------------------------------------------------------
# State of mainlb (the C `static` variables) and of dcsrch
# ---------------------------------------------------------------------------------------------

mutable struct MainState
    prjctd::Bool
    cnstnd::Bool
    boxed::Bool
    updatd::Bool
    nintol::Int
    iback::Int
    nskip::Int
    head::Int
    col::Int
    itail::Int
    iter::Int
    iupdat::Int
    nint::Int
    nfgv::Int
    info::Int
    ifun::Int
    iword::Int
    nfree::Int
    nact::Int
    ileave::Int
    nenter::Int
    theta::Float64
    fold::Float64
    tol::Float64
    dnorm::Float64
    epsmch::Float64
    gd::Float64
    stpmx::Float64
    sbgnrm::Float64
    stp::Float64
    gdold::Float64
    dtd::Float64
    xstep::Float64
end

MainState() = MainState(false, false, true, false,
                        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

mutable struct DcsrchState        # the `static` variables of dcsrch
    stage::Int
    brackt::Bool
    ginit::Float64
    gtest::Float64
    gx::Float64
    gy::Float64
    finit::Float64
    fx::Float64
    fy::Float64
    stx::Float64
    sty::Float64
    stmin::Float64
    stmax::Float64
    width::Float64
    width1::Float64
end

DcsrchState() = DcsrchState(0, false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

# ---------------------------------------------------------------------------------------------
# active
# ---------------------------------------------------------------------------------------------

function active!(n, l, u, nbd, x, iwhere, s::MainState)
    nbdd = 0
    s.prjctd = false
    s.cnstnd = false
    s.boxed = true
    # Project the initial x to the feasible set if necessary.
    for i in 1:n
        if nbd[i] > 0
            if nbd[i] <= 2 && x[i] <= l[i]
                if x[i] < l[i]
                    s.prjctd = true
                    x[i] = l[i]
                end
                nbdd += 1
            elseif nbd[i] >= 2 && x[i] >= u[i]
                if x[i] > u[i]
                    s.prjctd = true
                    x[i] = u[i]
                end
                nbdd += 1
            end
        end
    end
    # Initialize iwhere and assign values to cnstnd and boxed.
    for i in 1:n
        if nbd[i] != 2
            s.boxed = false
        end
        if nbd[i] == 0
            iwhere[i] = -1                  # this variable is always free
        else
            s.cnstnd = true
            if nbd[i] == 2 && u[i] - l[i] <= 0.0
                iwhere[i] = 3               # this variable is always fixed
            else
                iwhere[i] = 0
            end
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# bmv
# ---------------------------------------------------------------------------------------------

# Product of the 2m x 2m middle matrix of the compact L-BFGS formula with the 2col vector v -> p.
function bmv!(m, sy, wt, col, v, p)
    if col == 0
        return 0
    end
    # PART I: solve [ D^(1/2) O ; -L*D^(-1/2) J ] [p1; p2] = [v1; v2]  (J p2 = v2 + L D^(-1) v1)
    p[col + 1] = v[col + 1]
    for i in 2:col
        i2 = col + i
        sum_ = 0.0
        for k in 1:(i - 1)
            sum_ += sy[i, k] * v[k] / sy[k, k]
        end
        p[i2] = v[i2] + sum_
    end
    info = dtrsl!(wt, col, view(p, (col + 1):(2 * col)), 11)
    if info != 0
        return info
    end
    # solve D^(1/2) p1 = v1
    for i in 1:col
        p[i] = v[i] / sqrt(sy[i, i])
    end
    # PART II: solve J^T p2 = p2
    info = dtrsl!(wt, col, view(p, (col + 1):(2 * col)), 1)
    if info != 0
        return info
    end
    # compute p1 = -D^(-1/2)(p1 - D^(-1/2) L' p2) = -D^(-1/2) p1 + D^(-1) L' p2
    for i in 1:col
        p[i] = -p[i] / sqrt(sy[i, i])
    end
    for i in 1:col
        sum_ = 0.0
        for k in (i + 1):col
            sum_ += sy[k, i] * p[col + k] / sy[i, i]
        end
        p[i] += sum_
    end
    return 0
end

# ---------------------------------------------------------------------------------------------
# hpsolb
# ---------------------------------------------------------------------------------------------

function hpsolb!(n, t, iorder, iheap)
    if iheap == 0
        # Rearrange the elements t(1) to t(n) to form a heap.
        for k in 2:n
            ddum = t[k]
            indxin = iorder[k]
            # Add ddum to the heap.
            i = k
            while i > 1
                j = i ÷ 2
                if ddum < t[j]
                    t[i] = t[j]
                    iorder[i] = iorder[j]
                    i = j
                else
                    break
                end
            end
            t[i] = ddum
            iorder[i] = indxin
        end
    end
    # Assign to 'out' the value of t(1), the least member of the heap, and rearrange the remaining
    # members to form a heap as elements 1 to n-1 of t.
    if n > 1
        i = 1
        out = t[1]
        indxou = iorder[1]
        ddum = t[n]
        indxin = iorder[n]
        # Restore the heap
        while true
            j = i + i
            if j <= n - 1
                if t[j + 1] < t[j]
                    j += 1
                end
                if t[j] < ddum
                    t[i] = t[j]
                    iorder[i] = iorder[j]
                    i = j
                    continue
                end
            end
            break
        end
        t[i] = ddum
        iorder[i] = indxin
        # Put the least member in t(n).
        t[n] = out
        iorder[n] = indxou
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# cauchy: generalized Cauchy point.  Returns info; sets s.nint (as the C code does).
# ---------------------------------------------------------------------------------------------

function cauchy!(n, x, l, u, nbd, g, iorder, iwhere, t, d, xcp, m, wy, ws, sy, wt,
                 s::MainState, p, c, wbp, v)
    theta = s.theta
    col = s.col
    head = s.head
    sbgnrm = s.sbgnrm
    epsmch = s.epsmch
    info = 0

    bkmin = 0.0; dibp = 0.0; dibp2 = 0.0; zibp = 0.0; neggi = 0.0; tsum = 0.0
    f1 = 0.0; f2 = 0.0; f2_org__ = 0.0; dt = 0.0; tj = 0.0; tj0 = 0.0
    tl = 0.0; tu = 0.0; dtm = 0.0; wmc = 0.0; wmp = 0.0; wmw = 0.0
    ibp = 0; iter = 0; nfree = 0; nleft = 0; nbreak = 0; ibkmin = 0; pointr = 0
    bnded = true
    xlower = false; xupper = false
    col2 = 0

    # Check the status of the variables, reset iwhere(i) if necessary; compute the Cauchy direction d
    # and the breakpoints t; initialize the derivative f1 and the vector p = W'd (for theta = 1).
    if sbgnrm <= 0.0
        _dcopy!(n, x, xcp)
        return 0
    end
    bnded = true
    nfree = n + 1
    nbreak = 0
    ibkmin = 0
    bkmin = 0.0
    col2 = col << 1
    f1 = 0.0

    # We set p to zero and build it up as we determine d.
    for i in 1:col2
        p[i] = 0.0
    end

    # In the following loop we determine for each variable its bound status and its breakpoint, and
    # update p accordingly.  Smallest breakpoint is identified.
    for i in 1:n
        neggi = -g[i]
        if iwhere[i] != 3 && iwhere[i] != -1
            # if x(i) is not a constant and has bounds, compute the difference between x(i) and its bounds.
            if nbd[i] <= 2
                tl = x[i] - l[i]
            end
            if nbd[i] >= 2
                tu = u[i] - x[i]
            end
            # If a variable is close enough to a bound we treat it as at bound.
            xlower = nbd[i] <= 2 && tl <= 0.0
            xupper = nbd[i] >= 2 && tu <= 0.0
            # reset iwhere(i).
            iwhere[i] = 0
            if xlower
                if neggi <= 0.0
                    iwhere[i] = 1
                end
            elseif xupper
                if neggi >= 0.0
                    iwhere[i] = 2
                end
            else
                if abs(neggi) <= 0.0
                    iwhere[i] = -3
                end
            end
        end
        pointr = head
        if iwhere[i] != 0 && iwhere[i] != -1
            d[i] = 0.0
        else
            d[i] = neggi
            f1 -= neggi * neggi
            # calculate p := p - W'e_i* (g_i).
            for j in 1:col
                p[j] += wy[i, pointr] * neggi
                p[col + j] += ws[i, pointr] * neggi
                pointr = pointr % m + 1
            end
            if nbd[i] <= 2 && nbd[i] != 0 && neggi < 0.0
                # x(i) + d(i) is bounded; compute t(i).
                nbreak += 1
                iorder[nbreak] = i
                t[nbreak] = tl / (-neggi)
                if nbreak == 1 || t[nbreak] < bkmin
                    bkmin = t[nbreak]
                    ibkmin = nbreak
                end
            elseif nbd[i] >= 2 && neggi > 0.0
                # x(i) + d(i) is bounded; compute t(i).
                nbreak += 1
                iorder[nbreak] = i
                t[nbreak] = tu / neggi
                if nbreak == 1 || t[nbreak] < bkmin
                    bkmin = t[nbreak]
                    ibkmin = nbreak
                end
            else
                # x(i) + d(i) is not bounded.
                nfree -= 1
                iorder[nfree] = i
                if abs(neggi) > 0.0
                    bnded = false
                end
            end
        end
    end

    # The indices of the nonzero components of d are now stored in iorder(1),...,iorder(nbreak) and
    # iorder(nfree),...,iorder(n).  The smallest of the nbreak breakpoints is in t(ibkmin)=bkmin.
    if theta != 1.0
        # complete the initialization of p for theta not= one.
        _dscal!(col, theta, view(p, (col + 1):(2 * col)))
    end
    # Initialize GCP xcp = x.
    _dcopy!(n, x, xcp)
    if nbreak == 0 && nfree == n + 1
        # d is a zero vector, return with the initial xcp as GCP.
        return 0
    end
    # Initialize c = W'(xcp - x) = 0.
    for j in 1:col2
        c[j] = 0.0
    end

    # Initialize derivative f2.
    f2 = -theta * f1
    f2_org__ = f2
    if col > 0
        info = bmv!(m, sy, wt, col, p, v)
        if info != 0
            return info
        end
        f2 -= _ddot(col2, v, p)
    end
    dtm = -f1 / f2
    tsum = 0.0
    s.nint = 1

    # If there are no breakpoints, locate the GCP and return.
    if nbreak == 0
        @goto L888
    end
    nleft = nbreak
    iter = 1
    tj = 0.0
    # ------------------- the beginning of the loop -------------------------
    @label L777
    # Find the next smallest breakpoint; compute dt = t(nleft) - t(nleft + 1).
    tj0 = tj
    if iter == 1
        # Since we already have the smallest breakpoint we need not do heapsort yet.
        tj = bkmin
        ibp = iorder[ibkmin]
    else
        if iter == 2
            # Replace the already used smallest breakpoint with the breakpoint numbered nbreak > nlast,
            # before heapsort call.
            if ibkmin != nbreak
                t[ibkmin] = t[nbreak]
                iorder[ibkmin] = iorder[nbreak]
            end
        end
        # Update heap structure of breakpoints (if iter=2, initialize heap).
        hpsolb!(nleft, t, iorder, iter - 2)
        tj = t[nleft]
        ibp = iorder[nleft]
    end
    dt = tj - tj0

    # If a minimizer is within this interval, locate the GCP and return.
    if dtm < dt
        @goto L888
    end
    # Otherwise fix one variable and reset the corresponding component of d to zero.
    tsum += dt
    nleft -= 1
    iter += 1
    dibp = d[ibp]
    d[ibp] = 0.0
    if dibp > 0.0
        zibp = u[ibp] - x[ibp]
        xcp[ibp] = u[ibp]
        iwhere[ibp] = 2
    else
        zibp = l[ibp] - x[ibp]
        xcp[ibp] = l[ibp]
        iwhere[ibp] = 1
    end
    if nleft == 0 && nbreak == n
        # all n variables are fixed, return with xcp as GCP.
        dtm = dt
        @goto L999
    end
    # Update the derivative information.
    s.nint += 1
    dibp2 = dibp * dibp
    # Update f1 and f2.  temporarily set f1 and f2 for col=0.
    f1 += dt * f2 + dibp2 - theta * dibp * zibp
    f2 -= theta * dibp2
    if col > 0
        # update c = c + dt*p.
        _daxpy!(col2, dt, p, c)
        # choose wbp, the row of W corresponding to the breakpoint encountered.
        pointr = head
        for j in 1:col
            wbp[j] = wy[ibp, pointr]
            wbp[col + j] = theta * ws[ibp, pointr]
            pointr = pointr % m + 1
        end
        # compute (wbp)Mc, (wbp)Mp, and (wbp)M(wbp)'.
        info = bmv!(m, sy, wt, col, wbp, v)
        if info != 0
            return info
        end
        wmc = _ddot(col2, c, v)
        wmp = _ddot(col2, p, v)
        wmw = _ddot(col2, wbp, v)
        # update p = p - dibp*wbp.
        d__1 = -dibp
        _daxpy!(col2, d__1, wbp, p)
        # complete updating f1 and f2 while col > 0.
        f1 += dibp * wmc
        f2 += (2.0 * dibp * wmp - dibp2 * wmw)
    end
    d__1 = epsmch * f2_org__
    if f2 < d__1
        f2 = d__1
    end
    if nleft > 0
        dtm = -f1 / f2
        @goto L777           # to repeat the loop for unsearched intervals.
    elseif bnded
        f1 = 0.0
        f2 = 0.0
        dtm = 0.0
    else
        dtm = -f1 / f2
    end
    # ------------------- the end of the loop ------------------------------
    @label L888
    if dtm <= 0.0
        dtm = 0.0
    end
    tsum += dtm
    # Move free variables (i.e., the ones w/o breakpoints) and the variables whose breakpoints
    # haven't been reached.
    _daxpy!(n, tsum, d, xcp)
    @label L999
    # Update c = c + dtm*p = W'(x^c - x) which will be used in computing r = Z'(B(x^c - x) + g).
    if col > 0
        _daxpy!(col2, dtm, p, c)
    end
    return 0
end

# ---------------------------------------------------------------------------------------------
# cmprlb: r = -Z'B(xcp - xk) - Z'g (using wa(2m+1) = W'(xcp - x) from cauchy).  Returns info.
# ---------------------------------------------------------------------------------------------

function cmprlb!(n, m, x, g, ws, wy, sy, wt, z, r, wa, indx, s::MainState)
    theta = s.theta
    col = s.col
    head = s.head
    nfree = s.nfree
    info = 0
    if !s.cnstnd && col > 0
        for i in 1:n
            r[i] = -g[i]
        end
    else
        n_f = nfree
        for i in 1:n_f
            k = indx[i]
            r[i] = -theta * (z[k] - x[k]) - g[k]
        end
        info = bmv!(m, sy, wt, col, view(wa, (2 * m + 1):(4 * m)), view(wa, 1:(2 * m)))
        if info != 0
            return -8
        end
        pointr = head
        for j in 1:col
            a1 = wa[j]
            a2 = theta * wa[col + j]
            for i in 1:n_f
                k = indx[i]
                r[i] += wy[k, pointr] * a1 + ws[k, pointr] * a2
            end
            pointr = pointr % m + 1
        end
    end
    return 0
end

# ---------------------------------------------------------------------------------------------
# errclb: check the validity of the input data.  Returns (task, info, k) (task = "" if no error).
# ---------------------------------------------------------------------------------------------

function errclb(n, m, factr, l, u, nbd, task::String)
    info = 0
    k = 0
    if n <= 0
        task = "ERROR: N .LE. 0"
    end
    if m <= 0
        task = "ERROR: M .LE. 0"
    end
    if factr < 0.0
        task = "ERROR: FACTR .LT. 0"
    end
    # Check the validity of the arrays nbd(i), u(i), and l(i).
    for i in 1:n
        if nbd[i] < 0 || nbd[i] > 3
            task = "ERROR: INVALID NBD"
            info = -6
            k = i
        end
        if nbd[i] == 2
            if l[i] > u[i]
                task = "ERROR: NO FEASIBLE SOLUTION"
                info = -7
                k = i
            end
        end
    end
    return task, info, k
end

# ---------------------------------------------------------------------------------------------
# formk: LEL^T factorization of the indefinite matrix K.  `wn` and `wn1` are 2m x 2m.  Returns info.
# ---------------------------------------------------------------------------------------------

function formk!(n, nsub, ind, nenter, ileave, indx2, iupdat, updatd, wn, wn1, m, ws, wy, sy,
                theta, col, head)
    upcl = 0
    # Form the lower triangular part of WN1 = [Y' ZZ'Y  L_a'+R_z'; L_a+R_z  S'AA'S] where L_a is the
    # strictly lower triangular part of S'AA'Y and R_z is the upper triangular part of S'ZZ'Y.
    if updatd
        if iupdat > m
            # shift old part of WN1.
            for jy in 1:(m - 1)
                js = m + jy
                i__2 = m - jy
                for q in 0:(i__2 - 1)
                    wn1[jy + q, jy] = wn1[jy + 1 + q, jy + 1]
                end
                for q in 0:(i__2 - 1)
                    wn1[js + q, js] = wn1[js + 1 + q, js + 1]
                end
                i__2 = m - 1
                for q in 0:(i__2 - 1)
                    wn1[m + 1 + q, jy] = wn1[m + 2 + q, jy + 1]
                end
            end
        end
        # put new rows in blocks (1,1), (2,1) and (2,2).
        pbegin = 1
        pend = nsub
        dbegin = nsub + 1
        dend = n
        iy = col
        is_ = m + col
        ipntr = head + col - 1
        if ipntr > m
            ipntr -= m
        end
        jpntr = head
        for jy in 1:col
            js = m + jy
            temp1 = 0.0
            temp2 = 0.0
            temp3 = 0.0
            # compute element jy of row 'col' of Y'ZZ'Y
            for k in pbegin:pend
                k1 = ind[k]
                temp1 += wy[k1, ipntr] * wy[k1, jpntr]
            end
            # compute elements jy of row 'col' of L_a and S'AA'S
            for k in dbegin:dend
                k1 = ind[k]
                temp2 += ws[k1, ipntr] * ws[k1, jpntr]
                temp3 += ws[k1, ipntr] * wy[k1, jpntr]
            end
            wn1[iy, jy] = temp1
            wn1[is_, js] = temp2
            wn1[is_, jy] = temp3
            jpntr = jpntr % m + 1
        end
        # put new column in block (2,1).
        jy = col
        jpntr = head + col - 1
        if jpntr > m
            jpntr -= m
        end
        ipntr = head
        for i in 1:col
            is_ = m + i
            temp3 = 0.0
            # compute element i of column 'col' of R_z
            for k in pbegin:pend
                k1 = ind[k]
                temp3 += ws[k1, ipntr] * wy[k1, jpntr]
            end
            ipntr = ipntr % m + 1
            wn1[is_, jy] = temp3
        end
        upcl = col - 1
    else
        upcl = col
    end
    # modify the old parts in blocks (1,1) and (2,2) due to changes in the set of free variables.
    ipntr = head
    for iy in 1:upcl
        is_ = m + iy
        jpntr = head
        for jy in 1:iy
            js = m + jy
            temp1 = 0.0
            temp2 = 0.0
            temp3 = 0.0
            temp4 = 0.0
            for k in 1:nenter
                k1 = indx2[k]
                temp1 += wy[k1, ipntr] * wy[k1, jpntr]
                temp2 += ws[k1, ipntr] * ws[k1, jpntr]
            end
            for k in ileave:n
                k1 = indx2[k]
                temp3 += wy[k1, ipntr] * wy[k1, jpntr]
                temp4 += ws[k1, ipntr] * ws[k1, jpntr]
            end
            wn1[iy, jy] = wn1[iy, jy] + temp1 - temp3
            wn1[is_, js] = wn1[is_, js] - temp2 + temp4
            jpntr = jpntr % m + 1
        end
        ipntr = ipntr % m + 1
    end
    # modify the old parts in block (2,1).
    ipntr = head
    for is_ in (m + 1):(m + upcl)
        jpntr = head
        for jy in 1:upcl
            temp1 = 0.0
            temp3 = 0.0
            for k in 1:nenter
                k1 = indx2[k]
                temp1 += ws[k1, ipntr] * wy[k1, jpntr]
            end
            for k in ileave:n
                k1 = indx2[k]
                temp3 += ws[k1, ipntr] * wy[k1, jpntr]
            end
            if is_ <= jy + m
                wn1[is_, jy] += temp1 - temp3
            else
                wn1[is_, jy] += -temp1 + temp3
            end
            jpntr = jpntr % m + 1
        end
        ipntr = ipntr % m + 1
    end
    # Form the upper triangle of WN = [D+Y' ZZ'Y/theta  -L_a'+R_z'; -L_a +R_z  S'AA'S*theta]
    m2 = m << 1
    for iy in 1:col
        is_ = col + iy
        is1 = m + iy
        for jy in 1:iy
            js = col + jy
            js1 = m + jy
            wn[jy, iy] = wn1[iy, jy] / theta
            wn[js, is_] = wn1[is1, js1] * theta
        end
        for jy in 1:(iy - 1)
            wn[jy, is_] = -wn1[is1, jy]
        end
        for jy in iy:col
            wn[jy, is_] = wn1[is1, jy]
        end
        wn[iy, iy] += sy[iy, iy]
    end
    # Form the upper triangle of WN = [LL'  L^-1(-L_a'+R_z'); (-L_a +R_z)L'^-1  S'AA'S*theta];
    # first Cholesky factor (1,1) block of wn to get LL' with L' stored in the upper triangle of wn.
    info = dpofa!(wn, col)
    if info != 0
        return -1
    end
    # then form L^-1(-L_a'+R_z') in the (1,2) block.
    col2 = col << 1
    for js in (col + 1):col2
        info = dtrsl!(wn, col, view(wn, 1:col, js), 11)
    end
    # Form S'AA'S*theta + (L^-1(-L_a'+R_z'))'L^-1(-L_a'+R_z') in the upper triangle of (2,2) block of wn.
    for is_ in (col + 1):col2
        for js in is_:col2
            wn[is_, js] += _ddot(col, view(wn, 1:col, is_), view(wn, 1:col, js))
        end
    end
    # Cholesky factorization of (2,2) block of wn.
    info = dpofa!(view(wn, (col + 1):(2 * col), (col + 1):(2 * col)), col)
    if info != 0
        return -2
    end
    return 0
end

# ---------------------------------------------------------------------------------------------
# formt: T = theta*SS + L*D^(-1)*L' in the upper triangle of wt and its Cholesky factor.  Returns info.
# ---------------------------------------------------------------------------------------------

function formt!(m, wt, sy, ss, col, theta)
    # Form the upper half of T = theta*SS + L*D^(-1)*L', store T in the upper triangle of wt.
    for j in 1:col
        wt[1, j] = theta * ss[1, j]
    end
    for i in 2:col
        for j in i:col
            k1 = min(i, j) - 1
            ddum = 0.0
            for k in 1:k1
                ddum += sy[i, k] * sy[j, k] / sy[k, k]
            end
            wt[i, j] = ddum + theta * ss[i, j]
        end
    end
    # Cholesky factorize T to J*J' with J' stored in the upper triangle of wt.
    info = dpofa!(wt, col)
    if info != 0
        info = -3
    end
    return info
end

# ---------------------------------------------------------------------------------------------
# freev: count the entering and leaving variables, find the free and active sets at the GCP.
# Updates s.nfree, s.nenter, s.ileave; returns wrk.
# ---------------------------------------------------------------------------------------------

function freev!(n, indx, indx2, iwhere, s::MainState)
    s.nenter = 0
    s.ileave = n + 1
    if s.iter > 0 && s.cnstnd
        # count the entering and leaving variables.
        for i in 1:s.nfree
            k = indx[i]
            if iwhere[k] > 0
                s.ileave -= 1
                indx2[s.ileave] = k
            end
        end
        for i in (s.nfree + 1):n
            k = indx[i]
            if iwhere[k] <= 0
                s.nenter += 1
                indx2[s.nenter] = k
            end
        end
    end
    wrk = s.ileave < n + 1 || s.nenter > 0 || s.updatd
    # Find the index set of free and active variables at the GCP.
    s.nfree = 0
    iact = n + 1
    for i in 1:n
        if iwhere[i] <= 0
            s.nfree += 1
            indx[s.nfree] = i
        else
            iact -= 1
            indx[iact] = i
        end
    end
    return wrk
end

# ---------------------------------------------------------------------------------------------
# dcstep / dcsrch (MINPACK-2)
# ---------------------------------------------------------------------------------------------

# Returns the updated (stx, fx, dx, sty, fy, dy, stp, brackt); fp, dp are unchanged.
function dcstep(stx, fx, dx, sty, fy, dy, stp, fp, dp, brackt, stpmin, stpmax)
    sgnd = dp * (dx / abs(dx))
    stpf = 0.0
    # First case: A higher function value. The minimum is bracketed.  If the cubic step is closer to
    # stx than the quadratic step, the cubic step is taken, otherwise the average of the cubic and
    # quadratic steps is taken.
    if fp > fx
        theta = (fx - fp) * 3.0 / (stp - stx) + dx + dp
        d__1 = abs(theta); d__2 = abs(dx)
        d__1 = _cmax(d__1, d__2); d__2 = abs(dp)
        s = _cmax(d__1, d__2)
        d__1 = theta / s
        gamm = s * sqrt(d__1 * d__1 - dx / s * (dp / s))
        if stp < stx
            gamm = -gamm
        end
        p = gamm - dx + theta
        q = gamm - dx + gamm + dp
        r__ = p / q
        stpc = stx + r__ * (stp - stx)
        stpq = stx + dx / ((fx - fp) / (stp - stx) + dx) / 2.0 * (stp - stx)
        if abs(stpc - stx) < abs(stpq - stx)
            stpf = stpc
        else
            stpf = stpc + (stpq - stpc) / 2.0
        end
        brackt = true
    # Second case: A lower function value and derivatives of opposite sign. The minimum is bracketed.
    # If the cubic step is farther from stp than the secant step, the cubic step is taken, otherwise
    # the secant step is taken.
    elseif sgnd < 0.0
        theta = (fx - fp) * 3.0 / (stp - stx) + dx + dp
        d__1 = abs(theta); d__2 = abs(dx)
        d__1 = _cmax(d__1, d__2); d__2 = abs(dp)
        s = _cmax(d__1, d__2)
        d__1 = theta / s
        gamm = s * sqrt(d__1 * d__1 - dx / s * (dp / s))
        if stp > stx
            gamm = -gamm
        end
        p = gamm - dp + theta
        q = gamm - dp + gamm + dx
        r__ = p / q
        stpc = stp + r__ * (stx - stp)
        stpq = stp + dp / (dp - dx) * (stx - stp)
        if abs(stpc - stp) > abs(stpq - stp)
            stpf = stpc
        else
            stpf = stpq
        end
        brackt = true
    # Third case: A lower function value, derivatives of the same sign, and the magnitude of the
    # derivative decreases.
    elseif abs(dp) < abs(dx)
        # The cubic step is computed only if the cubic tends to infinity in the direction of the step
        # or if the minimum of the cubic is beyond stp. Otherwise the cubic step is defined to be the
        # secant step.
        theta = (fx - fp) * 3.0 / (stp - stx) + dx + dp
        d__1 = abs(theta); d__2 = abs(dx)
        d__1 = _cmax(d__1, d__2); d__2 = abs(dp)
        s = _cmax(d__1, d__2)
        # The case gamm = 0 only arises if the cubic does not tend to infinity in the direction of the step.
        d__1 = theta / s
        d__1 = d__1 * d__1 - dx / s * (dp / s)
        gamm = d__1 < 0 ? 0.0 : s * sqrt(d__1)
        if stp > stx
            gamm = -gamm
        end
        p = gamm - dp + theta
        q = gamm + (dx - dp) + gamm
        r__ = p / q
        if r__ < 0.0 && gamm != 0.0
            stpc = stp + r__ * (stx - stp)
        elseif stp > stx
            stpc = stpmax
        else
            stpc = stpmin
        end
        stpq = stp + dp / (dp - dx) * (stx - stp)
        if brackt
            # A minimizer has been bracketed. If the cubic step is closer to stp than the secant step,
            # the cubic step is taken, otherwise the secant step is taken.
            if abs(stpc - stp) < abs(stpq - stp)
                stpf = stpc
            else
                stpf = stpq
            end
            d__1 = stp + (sty - stp) * 0.66
            if stp > stx
                stpf = _cmin(d__1, stpf)
            else
                stpf = _cmax(d__1, stpf)
            end
        else
            # A minimizer has not been bracketed. If the cubic step is farther from stp than the
            # secant step, the cubic step is taken, otherwise the secant step is taken.
            if abs(stpc - stp) > abs(stpq - stp)
                stpf = stpc
            else
                stpf = stpq
            end
            stpf = _cmin(stpmax, stpf)
            stpf = _cmax(stpmin, stpf)
        end
    # Fourth case: A lower function value, derivatives of the same sign, and the magnitude of the
    # derivative does not decrease. If the minimum is not bracketed, the step is either stpmin or
    # stpmax, otherwise the cubic step is taken.
    else
        if brackt
            theta = (fp - fy) * 3.0 / (sty - stp) + dy + dp
            d__1 = abs(theta); d__2 = abs(dy)
            d__1 = _cmax(d__1, d__2); d__2 = abs(dp)
            s = _cmax(d__1, d__2)
            d__1 = theta / s
            gamm = s * sqrt(d__1 * d__1 - dy / s * (dp / s))
            if stp > sty
                gamm = -gamm
            end
            p = gamm - dp + theta
            q = gamm - dp + gamm + dy
            r__ = p / q
            stpc = stp + r__ * (sty - stp)
            stpf = stpc
        elseif stp > stx
            stpf = stpmax
        else
            stpf = stpmin
        end
    end
    # Update the interval which contains a minimizer.
    if fp > fx
        sty = stp
        fy = fp
        dy = dp
    else
        if sgnd < 0.0
            sty = stx
            fy = fx
            dy = dx
        end
        stx = stp
        fx = fp
        dx = dp
    end
    # Compute the new step.
    stp = stpf
    return stx, fx, dx, sty, fy, dy, stp, brackt
end

# dcsrch: finds a step that satisfies a sufficient decrease and a curvature condition.  `task` is
# the (mutable) task string `csave`; returns the new stp.
function dcsrch!(f, g, stp, ftol, gtol, xtol, stpmin, stpmax, task::Base.RefValue{String},
                 st::DcsrchState)
    # Initialization block.
    if startswith(task[], "START")
        # Check the input arguments for errors.
        if stp < stpmin;     task[] = "ERROR: STP .LT. STPMIN"; end
        if stp > stpmax;     task[] = "ERROR: STP .GT. STPMAX"; end
        if g >= 0.0;         task[] = "ERROR: INITIAL G .GE. ZERO"; end
        if ftol < 0.0;       task[] = "ERROR: FTOL .LT. ZERO"; end
        if gtol < 0.0;       task[] = "ERROR: GTOL .LT. ZERO"; end
        if xtol < 0.0;       task[] = "ERROR: XTOL .LT. ZERO"; end
        if stpmin < 0.0;     task[] = "ERROR: STPMIN .LT. ZERO"; end
        if stpmax < stpmin;  task[] = "ERROR: STPMAX .LT. STPMIN"; end
        # Exit if there are errors on input.
        if startswith(task[], "ERROR")
            return stp
        end
        # Initialize local variables.
        st.brackt = false
        st.stage = 1
        st.finit = f
        st.ginit = g
        st.gtest = ftol * st.ginit
        st.width = stpmax - stpmin
        st.width1 = st.width / 0.5
        # The variables stx, fx, gx contain the values of the step, function, and derivative at the best
        # step.  The variables sty, fy, gy contain the value of the step, function, and derivative at
        # sty.  The variables stp, f, g contain the values of the step, function, and derivative at stp.
        st.stx = 0.0; st.fx = st.finit; st.gx = st.ginit
        st.sty = 0.0; st.fy = st.finit; st.gy = st.ginit
        st.stmin = 0.0
        st.stmax = stp + stp * 4.0
        task[] = "FG"
        return stp
    end
    # If psi(stp) <= 0 and f'(stp) >= 0 for some step, then the algorithm enters the second stage.
    ftest = st.finit + stp * st.gtest
    if st.stage == 1 && f <= ftest && g >= 0.0
        st.stage = 2
    end
    # Test for warnings.
    if st.brackt && (stp <= st.stmin || stp >= st.stmax)
        task[] = "WARNING: ROUNDING ERRORS PREVENT PROGRESS"
    end
    if st.brackt && st.stmax - st.stmin <= xtol * st.stmax
        task[] = "WARNING: XTOL TEST SATISFIED"
    end
    if stp == stpmax && f <= ftest && g <= st.gtest
        task[] = "WARNING: STP = STPMAX"
    end
    if stp == stpmin && (f > ftest || g >= st.gtest)
        task[] = "WARNING: STP = STPMIN"
    end
    # Test for convergence.
    if f <= ftest && abs(g) <= gtol * (-st.ginit)
        task[] = "CONVERGENCE"
    end
    # Test for termination.
    if startswith(task[], "WARN") || startswith(task[], "CONV")
        return stp
    end

    # A modified function is used to predict the step during the first stage if a lower function value
    # has been obtained but the decrease is not sufficient.
    if st.stage == 1 && f <= st.fx && f > ftest
        # Define the modified function and derivative values.
        fm = f - stp * st.gtest
        fxm = st.fx - st.stx * st.gtest
        fym = st.fy - st.sty * st.gtest
        gm = g - st.gtest
        gxm = st.gx - st.gtest
        gym = st.gy - st.gtest
        # Call dcstep to update stx, sty, and to compute the new step.
        st.stx, fxm, gxm, st.sty, fym, gym, stp, st.brackt =
            dcstep(st.stx, fxm, gxm, st.sty, fym, gym, stp, fm, gm, st.brackt, st.stmin, st.stmax)
        # Reset the function and derivative values for f.
        st.fx = fxm + st.stx * st.gtest
        st.fy = fym + st.sty * st.gtest
        st.gx = gxm + st.gtest
        st.gy = gym + st.gtest
    else
        # Call dcstep to update stx, sty, and to compute the new step.
        st.stx, st.fx, st.gx, st.sty, st.fy, st.gy, stp, st.brackt =
            dcstep(st.stx, st.fx, st.gx, st.sty, st.fy, st.gy, stp, f, g, st.brackt, st.stmin, st.stmax)
    end
    # Decide if a bisection step is needed.
    if st.brackt
        if abs(st.sty - st.stx) >= st.width1 * 0.66
            stp = st.stx + (st.sty - st.stx) * 0.5
        end
        st.width1 = st.width
        st.width = abs(st.sty - st.stx)
    end
    # Set the minimum and maximum steps allowed for stp.
    if st.brackt
        st.stmin = _cmin(st.stx, st.sty)
        st.stmax = _cmax(st.stx, st.sty)
    else
        st.stmin = stp + (stp - st.stx) * 1.1
        st.stmax = stp + (stp - st.stx) * 4.0
    end
    # Force the step to be within the bounds stpmax and stpmin.
    if stp < stpmin; stp = stpmin; end
    if stp > stpmax; stp = stpmax; end

    # If further progress is not possible, let stp be the best point obtained during the search.
    if (st.brackt && (stp <= st.stmin || stp >= st.stmax)) ||
       (st.brackt && (st.stmax - st.stmin <= xtol * st.stmax))
        stp = st.stx
    end
    # Obtain another function and derivative.
    task[] = "FG"
    return stp
end

# ---------------------------------------------------------------------------------------------
# lnsrlb: line search (dcsrch safeguarded so that all trial points lie in the feasible region).
# The scalars that the C routine passes by pointer live in `s` (MainState).  f is read-only.
# ---------------------------------------------------------------------------------------------

function lnsrlb!(n, l, u, nbd, x, f, g, d, r, t, z, s::MainState, task::Base.RefValue{String},
                 csave::Base.RefValue{String}, st::DcsrchState)
    # For dcsrch():
    stpmin = 0.0
    ftol = 0.001
    gtol = 0.9
    xtol = 0.1

    a1 = 0.0
    a2 = 0.0
    if startswith(task[], "FG_LN")
        @goto L556
    end
    s.dtd = _ddot(n, d, d)
    s.dnorm = sqrt(s.dtd)
    # Determine the maximum step length.
    s.stpmx = 1e10
    if s.cnstnd
        if s.iter == 0
            s.stpmx = 1.0
        else
            for i in 1:n
                a1 = d[i]
                if nbd[i] != 0
                    if a1 < 0.0 && nbd[i] <= 2
                        a2 = l[i] - x[i]
                        if a2 >= 0.0
                            s.stpmx = 0.0
                        elseif a1 * s.stpmx < a2
                            s.stpmx = a2 / a1
                        end
                    elseif a1 > 0.0 && nbd[i] >= 2
                        a2 = u[i] - x[i]
                        if a2 <= 0.0
                            s.stpmx = 0.0
                        elseif a1 * s.stpmx > a2
                            s.stpmx = a2 / a1
                        end
                    end
                end
            end
        end
    end
    if s.iter == 0 && !s.boxed
        d1 = 1.0 / s.dnorm
        s.stp = _cmin(d1, s.stpmx)
    else
        s.stp = 1.0
    end
    _dcopy!(n, x, t)
    _dcopy!(n, g, r)
    s.fold = f
    s.ifun = 0
    s.iback = 0
    csave[] = "START"
    @label L556
    s.gd = _ddot(n, g, d)
    if s.ifun == 0
        s.gdold = s.gd
        if s.gd >= 0.0
            # the directional derivative >= 0.  Line search is impossible.
            s.info = -4
            return nothing
        end
    end
    s.stp = dcsrch!(f, s.gd, s.stp, ftol, gtol, xtol, stpmin, s.stpmx, csave, st)
    s.xstep = s.stp * s.dnorm
    if !startswith(csave[], "CONV") && !startswith(csave[], "WARN")
        task[] = "FG_LNSRCH"
        s.ifun += 1
        s.nfgv += 1
        s.iback = s.ifun - 1
        if s.stp == 1.0
            _dcopy!(n, z, x)
        else
            for i in 1:n
                x[i] = s.stp * d[i] + t[i]
            end
        end
    else
        task[] = "NEW_X"
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# matupd: update matrices WS and WY and form the middle matrix in B.  Updates s.itail, s.col, s.head,
# s.theta from s.iupdat.
# ---------------------------------------------------------------------------------------------

function matupd!(n, m, ws, wy, sy, ss, d, r, s::MainState, rr, dr, stp, dtd)
    # Set pointers for matrices WS and WY.
    if s.iupdat <= m
        s.col = s.iupdat
        s.itail = (s.head + s.iupdat - 2) % m + 1
    else
        s.itail = s.itail % m + 1
        s.head = s.head % m + 1
    end
    col = s.col
    # Update matrices WS and WY.
    _dcopy!(n, d, view(ws, 1:n, s.itail))
    _dcopy!(n, r, view(wy, 1:n, s.itail))
    # Set theta=yy/ys.
    s.theta = rr / dr
    # Form the middle matrix in B.  update the upper triangle of SS, and the lower triangle of SY:
    if s.iupdat > m
        # move old information
        for j in 1:(col - 1)
            _dcopy!(j, view(ss, 2:(j + 1), j + 1), view(ss, 1:j, j))
            i__2 = col - j
            _dcopy!(i__2, view(sy, (j + 1):(j + i__2), j + 1), view(sy, j:(j + i__2 - 1), j))
        end
    end
    # add new information: the last row of SY and the last column of SS:
    pointr = s.head
    for j in 1:(col - 1)
        sy[col, j] = _ddot(n, d, view(wy, 1:n, pointr))
        ss[j, col] = _ddot(n, view(ws, 1:n, pointr), d)
        pointr = pointr % m + 1
    end
    if stp == 1.0
        ss[col, col] = dtd
    else
        ss[col, col] = stp * stp * dtd
    end
    sy[col, col] = dr
    return nothing
end

# ---------------------------------------------------------------------------------------------
# projgr: infinity norm of the projected gradient.
# ---------------------------------------------------------------------------------------------

function projgr(n, l, u, nbd, x, g)
    sbgnrm = 0.0
    for i in 1:n
        gi = g[i]
        if nbd[i] != 0
            if gi < 0.0
                if nbd[i] >= 2
                    d__1 = x[i] - u[i]
                    if gi < d__1
                        gi = d__1
                    end
                end
            else
                if nbd[i] <= 2
                    d__1 = x[i] - l[i]
                    if gi > d__1
                        gi = d__1
                    end
                end
            end
        end
        d__1 = abs(gi)
        if sbgnrm < d__1
            sbgnrm = d__1
        end
    end
    return sbgnrm
end

# ---------------------------------------------------------------------------------------------
# subsm: subspace minimization (direct primal method).  x is the Cauchy point on entry, the subspace
# minimizer on exit; d is the reduced gradient on entry.  Returns info; sets s.iword.
# ---------------------------------------------------------------------------------------------

function subsm!(n, m, nsub, ind, l, u, nbd, x, d, ws, wy, s::MainState, wv, wn)
    theta = s.theta
    col = s.col
    head = s.head
    ibd = 0
    ns = nsub
    if ns <= 0
        return 0
    end
    # Compute wv = W'Zd.
    pointr = head
    for i in 1:col
        temp1 = 0.0
        temp2 = 0.0
        for j in 1:ns
            k = ind[j]
            temp1 += wy[k, pointr] * d[j]
            temp2 += ws[k, pointr] * d[j]
        end
        wv[i] = temp1
        wv[col + i] = theta * temp2
        pointr = pointr % m + 1
    end
    # Compute wv:=K^(-1)wv.
    m2 = m << 1
    col2 = col << 1
    info = dtrsl!(wn, col2, view(wv, 1:col2), 11)
    if info != 0
        return info
    end
    for i in 1:col
        wv[i] = -wv[i]
    end
    info = dtrsl!(wn, col2, view(wv, 1:col2), 1)
    if info != 0
        return info
    end
    # Compute d = (1/theta)d + (1/theta**2)Z'W wv.
    pointr = head
    for jy in 1:col
        js = col + jy
        for i in 1:ns
            k = ind[i]
            d[i] += (wy[k, pointr] * wv[jy] / theta + ws[k, pointr] * wv[js])
        end
        pointr = pointr % m + 1
    end
    for i in 1:ns
        d[i] /= theta
    end
    # Backtrack to the feasible region.
    alpha = 1.0
    temp1 = alpha
    temp2 = 0.0
    for i in 1:ns
        k = ind[i]
        dk = d[i]
        if nbd[k] != 0
            if dk < 0.0 && nbd[k] <= 2
                temp2 = l[k] - x[k]
                if temp2 >= 0.0
                    temp1 = 0.0
                elseif dk * alpha < temp2
                    temp1 = temp2 / dk
                end
            elseif dk > 0.0 && nbd[k] >= 2
                temp2 = u[k] - x[k]
                if temp2 <= 0.0
                    temp1 = 0.0
                elseif dk * alpha > temp2
                    temp1 = temp2 / dk
                end
            end
            if temp1 < alpha
                alpha = temp1
                ibd = i
            end
        end
    end
    if alpha < 1.0
        dk = d[ibd]
        k = ind[ibd]
        if dk > 0.0
            x[k] = u[k]
            d[ibd] = 0.0
        elseif dk < 0.0
            x[k] = l[k]
            d[ibd] = 0.0
        end
    end
    for i in 1:ns
        x[ind[i]] += alpha * d[i]
    end
    s.iword = (alpha < 1.0) ? 1 : 0
    return 0
end

# ---------------------------------------------------------------------------------------------
# mainlb + the driver lbfgsb() of src/appl/optim.c (reverse communication folded in).
#
# fg! must evaluate f at x (R: fminfn; error if not finite) and fill g (R: fmingr), returning f.
# Returns (task, f, nfgv, fail): `fail` and `task` as set by the C driver lbfgsb().
# ---------------------------------------------------------------------------------------------

function mainlb!(fg!, n::Int, m::Int, x, l, u, nbd, factr::Float64, pgtol::Float64, maxit::Int)
    # work arrays (S_alloc: zeroed)
    ws = zeros(n, m)
    wy = zeros(n, m)
    sy = zeros(m, m)
    ss = zeros(m, m)
    wt = zeros(m, m)
    wn = zeros(2 * m, 2 * m)
    snd = zeros(2 * m, 2 * m)
    z = zeros(n)
    r = zeros(n)
    d = zeros(n)
    t = zeros(n)
    wa = zeros(8 * m)
    indx = zeros(Int, n)
    iwhere = zeros(Int, n)
    indx2 = zeros(Int, n)
    g = zeros(n)
    wa_p = view(wa, 1:(2 * m))
    wa_c = view(wa, (2 * m + 1):(4 * m))
    wa_wbp = view(wa, (4 * m + 1):(6 * m))
    wa_v = view(wa, (6 * m + 1):(8 * m))

    s = MainState()
    st = DcsrchState()
    taskr = Ref("START")
    csave = Ref("")
    f = 0.0               # uninitialised in the C driver
    fail = 0
    iterd = 0             # `iter` of the driver lbfgsb()
    ddum = 0.0
    dr = 0.0
    rr = 0.0
    wrk = false

    # --- the START block of mainlb
    s.epsmch = eps(Float64)           # DBL_EPSILON
    s.fold = 0.0
    s.dnorm = 0.0
    s.gd = 0.0
    s.sbgnrm = 0.0
    s.stp = 0.0
    s.xstep = 0.0
    s.stpmx = 0.0
    s.gdold = 0.0
    s.dtd = 0.0
    # Initialize counters and scalars when task='START'.
    s.col = 0
    s.head = 1
    s.theta = 1.0
    s.iupdat = 0
    s.updatd = false
    s.iback = 0
    s.itail = 0
    s.ifun = 0
    s.iword = 0
    s.nact = 0
    s.ileave = 0
    s.nenter = 0
    s.iter = 0
    s.nfgv = 0
    s.nint = 0
    s.nintol = 0
    s.nskip = 0
    s.nfree = n
    s.tol = factr * s.epsmch
    s.info = 0
    # Check the input arguments for errors.
    etask, einfo, ek = errclb(n, m, factr, l, u, nbd, taskr[])
    taskr[] = etask
    if einfo != 0
        s.info = einfo
    end
    if startswith(taskr[], "ERROR")
        return (taskr[], f, 0, 52)
    end
    # Initialize iwhere & project x onto the feasible set.
    active!(n, l, u, nbd, x, iwhere, s)

    # Compute f0 and g0.
    taskr[] = "FG_START"
    # return to the driver to calculate f and g
    f = fg!(x, g)
    # L111:
    s.nfgv = 1
    # Compute the infinity norm of the (-) projected gradient.
    s.sbgnrm = projgr(n, l, u, nbd, x, g)
    if s.sbgnrm <= pgtol
        taskr[] = "CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL"
        @goto L999
    end
    # ----------------- the beginning of the loop --------------------------
    @label L222
    s.iword = -1

    if !s.cnstnd && s.col > 0
        # skip the search for GCP.
        _dcopy!(n, x, z)
        wrk = s.updatd
        s.nint = 0
        @goto L333
    end
    # Compute the Generalized Cauchy Point (GCP).
    s.info = cauchy!(n, x, l, u, nbd, g, indx2, iwhere, t, d, z, m, wy, ws, sy, wt, s,
                     wa_p, wa_c, wa_wbp, wa_v)
    if s.info != 0
        # singular triangular system detected; refresh the lbfgs memory.
        s.info = 0
        s.col = 0
        s.head = 1
        s.theta = 1.0
        s.iupdat = 0
        s.updatd = false
        @goto L222
    end
    s.nintol += s.nint
    # Count the entering and leaving variables for iter > 0; find the index set of free and active
    # variables at the GCP.
    wrk = freev!(n, indx, indx2, iwhere, s)
    s.nact = n - s.nfree
    @label L333
    # If there are no free variables or B=theta*I, then skip the subspace minimization.
    if s.nfree == 0 || s.col == 0
        @goto L555
    end
    # Subspace minimization.
    # Form the LEL^T factorization of the indefinite matrix K.
    if wrk
        s.info = formk!(n, s.nfree, indx, s.nenter, s.ileave, indx2, s.iupdat, s.updatd, wn, snd,
                        m, ws, wy, sy, s.theta, s.col, s.head)
    end
    if s.info != 0
        # nonpositive definiteness in Cholesky factorization; refresh the lbfgs memory and restart.
        s.info = 0
        s.col = 0
        s.head = 1
        s.theta = 1.0
        s.iupdat = 0
        s.updatd = false
        @goto L222
    end
    # compute r=-Z'B(xcp-xk)-Z'g (using wa(2m+1)=W'(xcp-x) from 'cauchy').
    s.info = cmprlb!(n, m, x, g, ws, wy, sy, wt, z, r, wa, indx, s)
    if s.info == 0
        # call the direct method.
        s.info = subsm!(n, m, s.nfree, indx, l, u, nbd, z, r, ws, wy, s, wa_p, wn)
    end
    # L444:
    if s.info != 0
        # singular triangular system detected; refresh the lbfgs memory and restart the iteration.
        s.info = 0
        s.col = 0
        s.head = 1
        s.theta = 1.0
        s.iupdat = 0
        s.updatd = false
        @goto L222
    end
    @label L555
    # Line search and optimality tests.  Generate the search direction d:=z-x.
    for i in 1:n
        d[i] = z[i] - x[i]
    end
    @label L666
    lnsrlb!(n, l, u, nbd, x, f, g, d, r, t, z, s, taskr, csave, st)
    if s.info != 0 || s.iback >= 20
        # restore the previous iterate.
        _dcopy!(n, t, x)
        _dcopy!(n, r, g)
        f = s.fold
        if s.col == 0
            # abnormal termination.
            if s.info == 0
                s.info = -9
                # restore the actual number of f and g evaluations etc.
                s.nfgv -= 1
                s.ifun -= 1
                s.iback -= 1
            end
            taskr[] = "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH"
            s.iter += 1
            @goto L999
        else
            # refresh the lbfgs memory and restart the iteration.
            if s.info == 0
                s.nfgv -= 1
            end
            s.info = 0
            s.col = 0
            s.head = 1
            s.theta = 1.0
            s.iupdat = 0
            s.updatd = false
            taskr[] = "RESTART_FROM_LNSRCH"
            @goto L222
        end
    elseif startswith(taskr[], "FG_LN")
        # return to the driver for calculating f and g; reenter at 666.
        f = fg!(x, g)
        @goto L666
    else
        # calculate and print out the quantities related to the new X.
        s.iter += 1
        # Compute the infinity norm of the projected (-)gradient.
        s.sbgnrm = projgr(n, l, u, nbd, x, g)
        # --- the driver: task = "NEW_X"
        iterd += 1
        if iterd > maxit
            fail = 1
            return (taskr[], f, s.nfgv, fail)
        end
    end
    # L777: Test for termination.
    if s.sbgnrm <= pgtol
        taskr[] = "CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL"
        @goto L999
    end
    d__1 = abs(s.fold)
    d__2 = abs(f)
    d__1 = _cmax(d__1, d__2)
    ddum = _cmax(d__1, 1.0)
    if s.fold - f <= s.tol * ddum
        # terminate the algorithm.
        taskr[] = "CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH"
        if s.iback >= 10
            s.info = -5
        end
        @goto L999
    end
    # Compute d=newx-oldx, r=newg-oldg, rr=y'y and dr=y's.
    for i in 1:n
        r[i] = g[i] - r[i]
    end
    rr = _ddot(n, r, r)
    if s.stp == 1.0
        dr = s.gd - s.gdold
        ddum = -s.gdold
    else
        dr = (s.gd - s.gdold) * s.stp
        _dscal!(n, s.stp, d)
        ddum = -s.gdold * s.stp
    end
    if dr <= s.epsmch * ddum
        # skip the L-BFGS update.
        s.nskip += 1
        s.updatd = false
        @goto L888
    end
    # Update the L-BFGS matrix.
    s.updatd = true
    s.iupdat += 1
    # Update matrices WS and WY and form the middle matrix in B.
    matupd!(n, m, ws, wy, sy, ss, d, r, s, rr, dr, s.stp, s.dtd)
    # Form the upper half of the pds T = theta*SS + L*D^(-1)*L'; store T in the upper triangle of wt;
    # Cholesky factorize T to J*J' with J' stored in the upper triangle of wt.
    s.info = formt!(m, wt, sy, ss, s.col, s.theta)
    if s.info != 0
        # nonpositive definiteness in Cholesky factorization in formt(); refresh and restart.
        s.info = 0
        s.col = 0
        s.head = 1
        s.theta = 1.0
        s.iupdat = 0
        s.updatd = false
        @goto L222
    end
    @label L888
    # -------------------- the end of the loop -----------------------------
    @goto L222
    @label L999
    # The driver's classification of the final task.
    tk = taskr[]
    if startswith(tk, "FG")
        # cannot happen here
        fail = 52
    elseif startswith(tk, "NEW_X")
        fail = 0
    elseif startswith(tk, "WARN")
        fail = 51
    elseif startswith(tk, "CONV")
        fail = 0
    elseif startswith(tk, "ERROR")
        fail = 52
    else
        fail = 52
    end
    return (tk, f, s.nfgv, fail)
end

# ---------------------------------------------------------------------------------------------
# optim() glue: fminfn, fmingr (numerical gradient with bounds), the L-BFGS-B branch of optim().
# ---------------------------------------------------------------------------------------------

function _rep_len(x, n::Int, what::String; strict::Bool)
    if x isa Number
        return fill(Float64(x), n)
    end
    v = Float64[Float64(e) for e in x]
    if strict
        length(v) == n || throw(ErrorException("'$what' is of the wrong length"))
        return v
    end
    isempty(v) && n > 0 && throw(ArgumentError("'$what' must have length >= 1"))
    return Float64[v[mod1(i, length(v))] for i in 1:n]      # rep_len
end

function _scalar_value(v, check_length::Bool)
    if v isa Number
        return Float64(v)
    elseif v isa AbstractArray
        if check_length && length(v) != 1
            throw(ErrorException("objective function in optim evaluates to length $(length(v)) not 1"))
        end
        return Float64(v[1])
    end
    return Float64(v)
end

"""
    optim_lbfgsb(fn, par; lower=-Inf, upper=Inf, maxit=100, factr=1e7, pgtol=0.0, lmm=5,
                 ndeps=1e-3, parscale=1.0, fnscale=1.0)
        -> (par, value, counts=(nfn, ngr), convergence, message)

R's `optim(par, fn, method = "L-BFGS-B", lower, upper, control = list(maxit, factr, pgtol, lmm,
ndeps, parscale, fnscale))` with `gr = NULL` (finite-difference gradient with `ndeps`, truncated at
the bounds as in R's `fmingr`).  `lower`, `upper`, `ndeps`, `parscale` are scalars or vectors
(recycled).  `fn` receives a fresh `Vector{Float64}` on every call.
"""
function optim_lbfgsb(fn, par::Vector{Float64}; lower=-Inf, upper=Inf, maxit=100, factr=1e7,
                      pgtol=0.0, lmm=5, ndeps=1e-3, parscale=1.0, fnscale=1.0)
    npar = length(par)
    lowerv = _rep_len(lower, npar, "lower"; strict=false)
    upperv = _rep_len(upper, npar, "upper"; strict=false)
    ndepsv = _rep_len(ndeps, npar, "ndeps"; strict=true)
    pscale = _rep_len(parscale, npar, "parscale"; strict=true)
    fnscale_ = Float64(fnscale)
    maxit_ = Int(maxit)
    m = Int(lmm)
    factr_ = Float64(factr)
    pgtol_ = Float64(pgtol)

    # fminfn
    function fminfn(p::AbstractVector{Float64})
        x = Vector{Float64}(undef, npar)
        for i in 1:npar
            if !_isfinite(p[i])
                throw(ErrorException("non-finite value supplied by optim"))
            end
            x[i] = p[i] * pscale[i]
        end
        val = _scalar_value(fn(x), true) / fnscale_
        return val
    end

    dpar = Float64[par[i] / pscale[i] for i in 1:npar]
    lo = Vector{Float64}(undef, npar)
    up = Vector{Float64}(undef, npar)
    nbd = zeros(Int, npar)
    for i in 1:npar
        lo[i] = lowerv[i] / pscale[i]
        up[i] = upperv[i] / pscale[i]
        if !_isfinite(lo[i])
            if !_isfinite(up[i])
                nbd[i] = 0
            else
                nbd[i] = 3
            end
        else
            if !_isfinite(up[i])
                nbd[i] = 1
            else
                nbd[i] = 2
            end
        end
    end

    # fmingr, numerical derivatives with usebounds = 1
    function fmingr(p::AbstractVector{Float64}, df::AbstractVector{Float64})
        x = Vector{Float64}(undef, npar)
        for i in 1:npar
            x[i] = p[i] * pscale[i]
        end
        for i in 1:npar
            eps_ = ndepsv[i]
            epsused = eps_
            tmp = p[i] + eps_
            if tmp > up[i]
                tmp = up[i]
                epsused = tmp - p[i]
            end
            x[i] = tmp * pscale[i]
            val1 = _scalar_value(fn(copy(x)), false) / fnscale_
            tmp = p[i] - eps_
            if tmp < lo[i]
                tmp = lo[i]
                eps_ = p[i] - tmp
            end
            x[i] = tmp * pscale[i]
            val2 = _scalar_value(fn(copy(x)), false) / fnscale_
            df[i] = (val1 - val2) / (epsused + eps_)
            if !_isfinite(df[i])
                throw(ErrorException("non-finite finite-difference value [$(i)]"))
            end
            x[i] = p[i] * pscale[i]
        end
        return nothing
    end

    # driver lbfgsb() of src/appl/optim.c
    if npar == 0
        # not handled in setulb
        val = fminfn(up)
        return (par=Float64[], value=val * fnscale_, counts=(1, 0), convergence=0,
                message="NOTHING TO DO")
    end
    function fg!(x, g)
        f = fminfn(x)
        if !_isfinite(f)
            throw(ErrorException("L-BFGS-B needs finite values of 'fn'"))
        end
        fmingr(x, g)
        return f
    end
    task, f, nfgv, fail = mainlb!(fg!, npar, m, dpar, lo, up, nbd, factr_, pgtol_, maxit_)
    outpar = Float64[dpar[i] * pscale[i] for i in 1:npar]
    return (par=outpar, value=f * fnscale_, counts=(nfgv, nfgv), convergence=fail, message=task)
end

end # module OptimLbfgsb
