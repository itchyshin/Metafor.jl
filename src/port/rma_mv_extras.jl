# SPDX-License-Identifier: GPL-2.0-only
# rma_mv(): helpers for vccon, control nearpd and restart (round JLFIX12).
#
# Translated from metafor R/misc.func.hidden.rma.mv.r (.chkvccon and the vccon averaging inside .ll.rma.mv) and
# R/rma.mv.r (restart), metafor 5.3-4, Copyright (C) Wolfgang Viechtbauer; and from Matrix::nearPD() (Matrix package,
# R/nearPD.R), Copyright (C) Jens Oehlschlaegel, Martin Maechler and the Matrix authors. GPL-2 or later.

# R: for (id in unique(ids)) x[ids == id] <- mean(x[ids == id]) -- a shorter `ids` is recycled (logical indexing); a
# longer one selects positions beyond the end of x, which are NA in R, so the mean of such a group is NA
function _mv_vccon_avg(x::AbstractVector, ids::AbstractVector)
    x = Float64.(collect(x)); n = length(x); m = length(ids)
    for id in unique(ids)
        if m >= n
            sel = [i for i in 1:m if ids[i] == id]
            vals = [i <= n ? x[i] : NaN for i in sel]
        else
            sel = [i for i in 1:n if ids[mod1(i, m)] == id]
            vals = x[sel]
        end
        mu = isempty(vals) ? NaN : MvROrder.ON[] ? _r_mean(Float64.(vals)) : sum(vals) / length(vals)
        for i in sel
            i <= n && (x[i] = mu)
        end
    end
    return x
end

# R: .chkvccon(ids, vcvals) on the user's sigma2 / tau2 / rho / gamma2 / phi values (NaN = estimate): values in one
# group are replaced by their mean without the missing ones (all missing stays missing)
function _mv_chkvccon(ids, vcvals, vcname::AbstractString)
    (ids === nothing || vcvals === nothing) && return vcvals
    vals = Float64[ismissing(z) ? NaN : float(z) for z in (vcvals isa AbstractVector ? vcvals : [vcvals])]
    length(ids) == length(vals) ||
        throw(ArgumentError("Length of 'vccon\$$vcname' ($(length(ids))) does not match the length of $vcname ($(length(vals)))."))
    for id in unique(ids)
        sel = findall(==(id), ids)
        nn = filter(!isnan, vals[sel])
        vals[sel] .= isempty(nn) ? NaN : sum(nn) / length(nn)
    end
    return vals
end

# Matrix::nearPD(x) with its defaults (corr=FALSE, keepDiag=FALSE, do2eigen=TRUE, doSym=FALSE, doDykstra=TRUE,
# eig.tol=1e-6, conv.tol=1e-7, posd.tol=1e-8, maxit=100, conv.norm.type="I"), returning the matrix
# Matrix::nearPD() in R's arithmetic (opt-in, METAFOR_MV_VECLIB): eigen() = DSYEVR of R's LAPACK, products by vecLib, norm(, "I") = dlange
function _nearpd_r(x::Matrix{Float64}; keepDiag::Bool=false, eig_tol=1e-6, conv_tol=1e-7, posd_tol=1e-8, maxit::Int=100)
    R = MvROrder
    n = size(x, 2)
    issym = all(abs(x[i, j] - x[j, i]) <= 100 * eps(Float64) * max(1.0, abs(x[i, j])) for i in 1:n, j in 1:n)
    issym || (x = (x .+ x') ./ 2)
    diagX0 = [x[i, i] for i in 1:n]
    D_S = zeros(n, n); X = copy(x)
    iter = 0; converged = false
    function nrmI(A)      # dlange('I'): row sums accumulated over the columns in order, then the maximum
        w = zeros(n)
        for j in 1:n, i in 1:n
            w[i] += abs(A[i, j])
        end
        return maximum(w)
    end
    while iter < maxit && !converged
        Y = X
        Rm = Y .- D_S
        d, Q = R.symeig(Rm)
        pp = d .> eig_tol * d[1]
        any(pp) || throw(ErrorException("Matrix seems negative semi-definite"))
        Qp = Q[:, pp]
        X = R.tcrossprod(Qp .* d[pp]', Qp)
        D_S = X .- Rm
        keepDiag && for i in 1:n; X[i, i] = diagX0[i]; end
        conv = nrmI(Y .- X) / nrmI(Y)
        iter += 1
        converged = conv <= conv_tol
    end
    converged || @warn "'nearPD()' did not converge in $iter iterations"
    d, Q = R.symeig(X)
    Eps = posd_tol * abs(d[1])
    if d[n] < Eps
        d = [di < Eps ? Eps : di for di in d]
        o_diag = [X[i, i] for i in 1:n]
        X = R.mm(Q, d .* Matrix(Q'))
        D = sqrt.(max.(Eps, o_diag) ./ [X[i, i] for i in 1:n])
        X = (D .* X) .* D'
    end
    keepDiag && for i in 1:n; X[i, i] = diagX0[i]; end
    for jj in 1:n, ii in (jj + 1):n; X[ii, jj] = X[jj, ii]; end     # as.matrix() of the dpoMatrix: the upper triangle is what is stored
    return X
end

function _nearpd(x::AbstractMatrix; keepDiag::Bool=false, eig_tol=1e-6, conv_tol=1e-7, posd_tol=1e-8, maxit::Int=100)
    x = Matrix{Float64}(x)
    n = size(x, 2)
    # R's DSYEVR is needed for R's bits; without R's library (PURE) the arithmetic is the one used before the R-order paths
    MvROrder.ON[] && !MvROrder.PURE[] && return _nearpd_r(x; keepDiag=keepDiag, eig_tol=eig_tol, conv_tol=conv_tol, posd_tol=posd_tol, maxit=maxit)
    # R: ensureSymmetry = !isSymmetric(x) (tolerance 100 * .Machine$double.eps), then symmpart(x)
    issym = all(abs(x[i, j] - x[j, i]) <= 100 * eps(Float64) * max(1.0, abs(x[i, j])) for i in 1:n, j in 1:n)
    issym || (x = (x .+ x') ./ 2)
    diagX0 = [x[i, i] for i in 1:n]
    D_S = zeros(n, n)
    X = copy(x)
    iter = 0; converged = false
    nrmI(A) = maximum(sum(abs.(A); dims=2))
    while iter < maxit && !converged
        Y = X
        R = Y .- D_S
        e = eigen(Symmetric((R .+ R') ./ 2))
        d = reverse(e.values); Q = e.vectors[:, end:-1:1]          # R: decreasing order
        pp = d .> eig_tol * d[1]
        any(pp) || throw(ErrorException("Matrix seems negative semi-definite"))
        Qp = Q[:, pp]
        X = (Qp .* d[pp]') * Qp'
        D_S = X .- R
        keepDiag && for i in 1:n; X[i, i] = diagX0[i]; end
        conv = nrmI(Y .- X) / nrmI(Y)
        iter += 1
        converged = conv <= conv_tol
    end
    converged || @warn "'nearPD()' did not converge in $iter iterations"
    e = eigen(Symmetric((X .+ X') ./ 2))
    d = reverse(e.values); Q = e.vectors[:, end:-1:1]
    Eps = posd_tol * abs(d[1])
    if d[n] < Eps
        d = [di < Eps ? Eps : di for di in d]
        o_diag = [X[i, i] for i in 1:n]
        X = Q * (d .* Q')
        D = sqrt.(max.(Eps, o_diag) ./ [X[i, i] for i in 1:n])
        X = D .* X .* D'
    end
    keepDiag && for i in 1:n; X[i, i] = diagX0[i]; end
    return X
end

# R: the variance components of the last rma.mv() objective evaluation (outside Hessian computations), kept in the
# .metafor environment and used as starting values by rma.mv(restart=TRUE)
const _MV_LAST_PARS = Ref{Any}(nothing)
