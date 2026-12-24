# SPDX-License-Identifier: GPL-2.0-only
#
# Group "robust" (submodule RobustCore): robust() for rma.uni and rma.mv fits, translated from metafor 5.3-4
# (pinned commit 0031b3e: robust.r, robust.rma.uni.r, robust.rma.mv.r), including clubSandwich=TRUE. For that
# branch the clubSandwich 0.6.x computations metafor calls (vcovCR, coef_test, conf_int, Wald_test with
# constrain_zero) are translated too. Original R code Copyright (C) Wolfgang Viechtbauer (metafor) and
# James E. Pustejovsky (clubSandwich, GPL-3). Distributed with the package under GPL-2.0-only (SPDX line above). The clubSandwich translations in this file are derived from GPL-3 code: OPEN owner/adviser question, see NOTICE.
#
# The core `robust_fit(F, cluster; ...)` works on a Dict F of R-named model quantities (see `fit_dict`), so it
# can be checked against R apart from the model fit. Results are Dict{String,Any} keyed by R's names.
# Include inside Metafor (`include("robust_methods.jl")`) or after it in Main; both resolve `..Metafor`.

module RobustCore

using LinearAlgebra, Distributions
using ..Metafor
using ..Metafor: RmaUni, RmaMv, _invcalc, _zeroin2

export robust_fit, robust_dict, fit_dict, RobustError

const EPS = eps(Float64)
const DMAX = floatmax(Float64)

struct RobustError <: Exception
    msg::String
end
Base.showerror(io::IO, e::RobustError) = print(io, e.msg)

# ---------------------------------------------------------------- R helpers

# R's chol(): upper R with R'R = A, reading the upper triangle
_cholU(A) = Matrix(cholesky(Symmetric(Matrix{Float64}(A), :U)).U)
function _chol2inv_chol(A)
    U = _cholU(A)
    Ui = inv(UpperTriangular(U))
    return Matrix(Ui * Ui')
end

# clubSandwich:::matrix_power (eigen(symmetric=TRUE) reads the lower triangle; values <= 1e-12 set to 0)
function _matrix_power(x, p; tol=-12)
    E = eigen(Symmetric(Matrix{Float64}(x), :L))
    vp = [v > 10.0^tol ? v^p : 0.0 for v in E.values]
    return E.vectors * (vp .* E.vectors')
end

# R's solve(A) with its computational-singularity check (dgecon on the LU factors, tol = eps)
function _solve_r(A)
    A = Matrix{Float64}(A)
    F = lu(A; check=false)
    issuccess(F) || throw(RobustError("Lapack routine dgesv: system is exactly singular"))
    anorm = opnorm(A, 1)
    rc = LinearAlgebra.LAPACK.gecon!('1', copy(F.factors), anorm)
    rc >= EPS || throw(RobustError("system is computationally singular: reciprocal condition number = $rc"))
    return inv(F)
end

function _match_arg(arg, choices)
    arg in choices && return arg
    hits = [c for c in choices if arg isa AbstractString && !isempty(arg) && startswith(c, arg)]
    length(hits) == 1 && return hits[1]
    throw(RobustError("'arg' should be one of " * join(["“" * c * "”" for c in choices], ", ")))
end

# R: pt() and qt() return NaN (with the warning "NaNs produced", see _cs_dfwarn) for df <= 0
_pt2(t, df) = (isnan(t) || isnan(df) || df <= 0) ? NaN : (isinf(df) ? 2 * ccdf(Normal(), abs(t)) : 2 * ccdf(TDist(df), abs(t)))
_qt(p, df) = (isnan(df) || df <= 0) ? NaN : (isinf(df) ? quantile(Normal(), p) : quantile(TDist(df), p))
_qt_up(p, df) = (isnan(df) || df <= 0) ? NaN : (isinf(df) ? cquantile(Normal(), p) : cquantile(TDist(df), p))
_cs_dfwarn(df) = (any(d -> !isnan(d) && d <= 0, df) && @warn "NaNs produced"; nothing)
# pt() of a missing t value gives NaN without a warning
_cs_ptwarn(t, df) = (any(((a, d),) -> !isnan(a) && !isnan(d) && d <= 0, zip(t, df isa Number ? fill(df, length(t)) : df)) && @warn "NaNs produced"; nothing)
# R: sqrt() of a negative number is NaN with the warning "NaNs produced" (one warning per call); a / 0 is Inf or NaN
_cs_sqrt(v::AbstractVector) = (any(<(0), v) && @warn "NaNs produced"; [a < 0 ? NaN : sqrt(a) for a in v])
_cs_sqrt(a::Real) = _cs_sqrt([float(a)])[1]
function _pf_up(F, d1, d2)
    (isnan(F) || isnan(d1) || isnan(d2) || d2 <= 0) && return NaN
    isinf(d2) && return ccdf(Chisq(d1), F * d1)
    return ccdf(FDist(d1, d2), F)
end
_rmax0(v) = isnan(v) ? NaN : max(0.0, v)
_isna(c) = c === nothing || c === missing || (c isa AbstractFloat && isnan(c))
_label(v) = v isa Real && isinteger(v) ? string(Int(v)) : string(v)
_levels(cl) = sort(unique(cl))

"""metafor:::.get.digits (without the .digits / mfopt overrides)."""
function get_digits(digits, xdigits)
    names = ["est", "se", "test", "pval", "ci", "var", "sevar", "fit", "het"]
    res = xdigits isa AbstractDict ? Dict{String,Any}(string(k) => v for (k, v) in xdigits) :
          Dict{String,Any}(n => (xdigits === nothing ? 4 : xdigits) for n in names)
    if digits !== nothing
        if digits isa AbstractDict
            for (nm, val) in digits
                hits = [n for n in keys(res) if startswith(n, string(nm))]
                length(hits) == 1 && (res[hits[1]] = val)
            end
        else
            d0 = first(digits)
            res = Dict{String,Any}(n => d0 for n in names)
        end
    end
    haskey(res, "pval") && res["pval"] <= 1 && (res["pval"] = 2)
    return res
end

# R's uniroot(f, c(lower, upper))$root: f(lower), f(upper) truncated to +-DBL_MAX, non-finite values replaced
function _uniroot_r(f, lower, upper; tol=EPS^0.25, maxiter=1000)
    fl = f(lower); fu = f(upper)
    (isnan(fl) || isnan(fu)) && throw(RobustError("f.lower or f.upper is NA"))
    fl = clamp(fl, -DMAX, DMAX); fu = clamp(fu, -DMAX, DMAX)
    sign(fl) * sign(fu) > 0 && throw(RobustError("f() values at end points not of opposite sign"))
    fcn(x) = (v = f(x); isfinite(v) ? v : (v == -Inf ? -DMAX : DMAX))
    return _zeroin2(fcn, lower, upper, fl, fu, tol, maxiter)[1]
end

# ---------------------------------------------------------------- clubSandwich vcovCR state

mutable struct CSState
    F::Dict{String,Any}
    J::Int; N::Int; p::Int
    X_list::Vector{Matrix{Float64}}
    W_list::Vector{Matrix{Float64}}
    XW_list::Vector{Matrix{Float64}}
    Theta_list::Vector{Matrix{Float64}}
    w_scale::Float64
    inverse_var::Bool
    type::String
    adjustments::Any
    E_list::Vector{Matrix{Float64}}
    bread::Matrix{Float64}
    v_scale::Float64
    vcov::Matrix{Float64}
end

function _adjust(type, est, a)
    type == "CR0" && return [copy(e) for e in est]
    type in ("CR1", "CR1p", "CR1S") && return [e .* a for e in est]
    return [e * aj for (e, aj) in zip(est, a)]
end

function cs_state(F, cluster, type)
    X = Matrix{Float64}(F["X"]); k, p = size(X)
    levs = _levels(cluster)
    J = length(levs)
    J < 2 && throw(RobustError("Cluster-robust variance estimation will not work when the data only includes a single cluster."))
    idx = [findall(==(lv), cluster) for lv in levs]
    X_list = [X[s, :] for s in idx]
    local W_list, w_scale, inverse_var, target, wi_raw
    if F["class"] == "rma.uni"
        vi = Vector{Float64}(F["vi"]); tau2 = float(first(F["tau2"]))
        if F["weighted"]
            wi = F["weights"] === nothing ? 1 ./ (vi .+ tau2) : Vector{Float64}(F["weights"])
        else
            wi = ones(k)
        end
        wi_raw = wi
        w_scale = sum(wi) / length(wi)
        wn = wi ./ w_scale
        W_list = [Matrix(Diagonal(wn[s])) for s in idx]
        inverse_var = F["weights"] === nothing && F["weighted"]
        target = [Matrix(Diagonal((vi .+ tau2)[s])) for s in idx]
    else
        M = Matrix{Float64}(F["M"])
        target = [M[s, s] for s in idx]
        W_list = F["W"] === nothing ? [_chol2inv_chol(v) for v in target] : [Matrix{Float64}(F["W"])[s, s] for s in idx]
        w_scale = 1.0
        inverse_var = F["W"] === nothing
        wi_raw = Float64[]
    end
    XW_list = [Matrix(x' * w) for (x, w) in zip(X_list, W_list)]
    Theta_list = inverse_var ? [_chol2inv_chol(w) for w in W_list] : target
    adjustments = nothing
    if type == "CR2"
        UWU = sum(uw * u for (uw, u) in zip(XW_list, X_list))
        M_U = _matrix_power(UWU, -1)
        Theta_chol = [_cholU(th) for th in Theta_list]
        if inverse_var
            IH = [Matrix(1.0I, size(u, 1), size(u, 1)) - u * M_U * uw for (u, uw) in zip(X_list, XW_list)]
            G_list = [a * ih * b * a' for (a, b, ih) in zip(Theta_chol, Theta_list, IH)]
        else
            H_jj = [u * M_U * uw for (u, uw) in zip(X_list, XW_list)]
            uwTwu = sum(uw * th * uw' for (uw, th) in zip(XW_list, Theta_list))
            MUWTWUM = M_U * uwTwu * M_U
            G_list = [v * (th - h * th - th * h' + u * MUWTWUM * u') * v'
                      for (th, h, u, v) in zip(Theta_list, H_jj, X_list, Theta_chol)]
        end
        adjustments = [v' * _matrix_power(g, -0.5) * v for (v, g) in zip(Theta_chol, G_list)]
    elseif type == "CR3"
        XWX = sum(xw * x for (xw, x) in zip(XW_list, X_list))
        Mi = _chol2inv_chol(XWX)
        IH = [Matrix(1.0I, size(x, 1), size(x, 1)) - x * Mi * xw for (x, xw) in zip(X_list, XW_list)]
        adjustments = [_solve_r(a) for a in IH]
    elseif type == "CR1"
        adjustments = _cs_sqrt(J / (J - 1))
    elseif type == "CR1p"
        adjustments = _cs_sqrt(J / (J - p))
    elseif type == "CR1S"
        adjustments = _cs_sqrt(J * (k - 1) / ((J - 1) * (k - p)))
    end
    E_list = _adjust(type, XW_list, adjustments)
    ei = Vector{Float64}(F["yi"]) .- X * Vector{Float64}(F["beta"])
    comps = reduce(hcat, [e * ei[s] for (e, s) in zip(E_list, idx)])
    v_scale = float(k)
    meat = (comps * comps') .* (w_scale^2 / v_scale)
    # bread
    if F["class"] == "rma.uni"
        XWX = F["weighted"] ? X' * (wi_raw .* X) : X' * X
        bread = _chol2inv_chol(XWX) .* k
    elseif get(F, "robust", false)
        # clubSandwich::bread.rma.mv() of a robust.rma object: X'WX from the model matrix and the weight matrices of the clusters,
        # because vb is no longer the model-based var-cov matrix
        bread = _chol2inv_chol(sum(xw * x for (xw, x) in zip(XW_list, X_list))) .* k
    elseif F["W"] === nothing
        s2w = get(F, "s2w", nothing); s2w = s2w === nothing ? 1.0 : float(s2w)
        bread = k .* Matrix{Float64}(F["vb"]) ./ s2w
    else
        Wf = Matrix{Float64}(F["W"])
        bread = _chol2inv_chol(X' * Wf * X) .* k
    end
    vcov = bread * meat * bread ./ v_scale
    return CSState(F, J, k, p, X_list, W_list, XW_list, Theta_list, w_scale, inverse_var, type, adjustments,
                   E_list, bread, v_scale, vcov)
end

# get_GH(): G list and H array (p x u x J when inverse_var, else 3 x p x u x J)
function cs_GH(cs::CSState)
    M = cs.bread ./ cs.v_scale
    M_U = cs.w_scale .* M
    M_U_ct = Matrix(_cholU(M_U)')
    ME = [M * e for e in cs.E_list]
    G = [me * Matrix(_cholU(th)') for (me, th) in zip(ME, cs.Theta_list)]
    p, J = cs.p, cs.J
    u = size(cs.X_list[1], 2)
    if cs.inverse_var
        H = Array{Float64}(undef, p, u, J)
        for j in 1:J
            H[:, :, j] = ME[j] * cs.X_list[j] * M_U_ct
        end
    else
        H = Array{Float64}(undef, 3, p, u, J)
        MEU = [me * x for (me, x) in zip(ME, cs.X_list)]
        TWU = [t * w * x for (t, w, x) in zip(cs.Theta_list, cs.W_list, cs.X_list)]
        for j in 1:J
            H[1, :, :, j] = MEU[j] * M_U_ct
            H[2, :, :, j] = ME[j] * TWU[j] * M_U_ct
        end
        S = sum(uw * twu for (uw, twu) in zip(cs.XW_list, TWU))
        Omega_ct = Matrix(_cholU(M_U * S * M_U)')
        for j in 1:J
            H[3, :, :, j] = MEU[j] * Omega_ct
        end
    end
    return G, H
end

function _P_array(G, H)
    if ndims(H) == 3
        p, u, J = size(H)
        P = Array{Float64}(undef, J, J, p)
        for i in 1:p
            h = H[i, :, :]
            Pi = -(h' * h)
            for j in 1:J
                Pi[j, j] += sum(abs2, G[j][i, :])
            end
            P[:, :, i] = Pi
        end
    else
        _, p, u, J = size(H)
        P = Array{Float64}(undef, J, J, p)
        for i in 1:p
            h1 = H[1, i, :, :]; h2 = H[2, i, :, :]; h3 = H[3, i, :, :]
            uf = h1' * h2
            Pi = h3' * h3 - uf - uf'
            for j in 1:J
                Pi[j, j] += sum(abs2, G[j][i, :])
            end
            P[:, :, i] = Pi
        end
    end
    return P
end

function _P_array_all(G, H)
    if ndims(H) == 3
        q, u, J = size(H)
        P = fill(NaN, q, q, J, J)
        for i in 1:q, j in i:q
            tmp = -(H[i, :, :]' * H[j, :, :])
            for l in 1:J
                tmp[l, l] += sum(G[l][i, :] .* G[l][j, :])
            end
            P[i, j, :, :] = tmp
            j > i && (P[j, i, :, :] = tmp')
        end
    else
        _, q, u, J = size(H)
        u == 1 && throw(RobustError("replacement diagonal has wrong length"))
        P = fill(NaN, q, q, J, J)
        for i in 1:q, j in i:q
            tmp = H[3, i, :, :]' * H[3, j, :, :] - H[1, i, :, :]' * H[2, j, :, :] - H[2, i, :, :]' * H[1, j, :, :]
            for l in 1:J
                tmp[l, l] += sum(G[l][i, :] .* G[l][j, :])
            end
            P[i, j, :, :] = tmp
            j > i && (P[j, i, :, :] = tmp')
        end
    end
    return P
end

function _satterthwaite(P)
    np = size(P, 3)
    V = [2 * sum(abs2, P[:, :, i]) for i in 1:np]
    E = [tr(P[:, :, i]) for i in 1:np]
    return 2 .* E .^ 2 ./ V
end

function _saddlepoint_pval(t, Q; eps=1e-10)
    abs(t) < eps && return (NaN, 1.0)
    eig = max.(0.0, reverse(eigvals(Symmetric(Matrix(Q), :L))))
    g = vcat(1.0, -t^2 .* eig ./ sum(eig))
    s_eq(s) = sum(g ./ (1 .- 2 .* g .* s))
    lo, hi = t^2 < 1 ? (1 / (2 * minimum(g)), 0.0) : (0.0, 1 / (2 * maximum(g)))
    s = _uniroot_r(s_eq, lo, hi)
    if abs(s) > 0.01
        r = sign(s) * sqrt(sum(log.(1 .- 2 .* g .* s)))
        q = s * sqrt(2 * sum(g .^ 2 ./ (1 .- 2 .* g .* s) .^ 2))
        pv = 1 - cdf(Normal(), r) - pdf(Normal(), r) * (1 / r - 1 / q)
    else
        pv = 0.5 - sum(g .^ 3) / (3 * sqrt(pi) * sum(g .^ 2)^1.5)
    end
    return (s, pv)
end

function _hotelling(Q, q, nu)
    delta = isnan(nu) ? NaN : max((nu - q + 1) / nu, 0.0)
    df = nu - q + 1
    Fs = delta * Q / q
    pv = df > 0 ? _pf_up(Fs, q, df) : NaN
    return Dict{String,Any}("Fstat" => Fs, "delta" => delta, "df_num" => float(q), "df_denom" => df, "p_val" => pv)
end

_wres(F, d, q, dd, p) = Dict{String,Any}("Fstat" => F, "delta" => d, "df_num" => float(q), "df_denom" => float(dd), "p_val" => p)

function _wald_testing(C, beta, cs::CSState, test)
    q = size(C, 1)
    G, H = cs_GH(cs)
    J, p, vcov = cs.J, cs.p, cs.vcov
    local P, Om
    if test in ("HTA", "HTB", "HTZ", "EDF", "EDT")
        G = [C * g for g in G]
        if ndims(H) == 3
            Hn = Array{Float64}(undef, q, size(H, 2), size(H, 3))
            for j in 1:size(H, 3)
                Hn[:, :, j] = C * H[:, :, j]
            end
        else
            Hn = Array{Float64}(undef, 3, q, size(H, 3), size(H, 4))
            for i in 1:3, j in 1:size(H, 4)
                Hn[i, :, :, j] = C * H[i, :, :, j]
            end
        end
        P = _P_array_all(G, Hn)
        Omega = [tr(P[a, b, :, :]) for a in 1:q, b in 1:q]
        Om = _matrix_power(Omega, -0.5)
    end
    inv_v = try
        _chol2inv_chol(C * vcov * C')
    catch
        throw(RobustError("Variance-covariance matrix of the contrast is not positive definite. The test cannot be computed."))
    end
    Cb = C * beta
    Q = dot(Cb, inv_v * Cb)
    test == "chi-sq" && return _wres(Q / q, 1.0, q, Inf, ccdf(Chisq(q), Q))
    if test in ("Naive-F", "Naive-Fp")
        dd = test == "Naive-F" ? J - 1 : J - p
        isnan(Q) || _cs_dfwarn(dd)     # R: pf() with df2 <= 0
        return _wres(Q / q, 1.0, q, dd, _pf_up(Q / q, q, dd))
    end
    JJ = size(P, 3)
    B = Array{Float64}(undef, q, q, JJ, JJ)
    for j in 1:JJ, l in 1:JJ
        B[:, :, j, l] = Om * P[:, :, j, l] * Om
    end
    if test in ("HTA", "HTB")
        Cov = fill(NaN, q, q, q, q)
        for s in 1:q, t in 1:s, u in 1:s, v in 1:(u == s ? t : u)
            temp = sum(B[s, v, :, :] .* B[t, u, :, :]) + sum(B[s, u, :, :] .* B[t, v, :, :])
            for (a, b, c, d) in ((s, t, u, v), (s, t, v, u), (t, s, u, v), (t, s, v, u),
                                 (u, v, s, t), (u, v, t, s), (v, u, s, t), (v, u, t, s))
                Cov[a, b, c, d] = temp
            end
        end
        Var = [Cov[s, t, s, t] for s in 1:q, t in 1:q]
        if test == "HTA"
            nu = 2 * sum(Var) / sum(Cov .^ 2)
        else
            low = falses(q, q, q, q)
            for s in 1:q, t in 1:s, u in 1:s, v in 1:(u == s ? t : u)
                low[s, t, u, v] = true
            end
            lt = [s >= t for s in 1:q, t in 1:q]
            nu = 2 * sum(Var[lt]) / sum(Cov[low] .^ 2)
        end
        return _hotelling(Q, q, nu)
    end
    if test == "HTZ"
        Var = Matrix{Float64}(undef, q, q)
        for s in 1:q, t in 1:s
            temp = sum(B[s, t, :, :] .* B[t, s, :, :]) + sum(B[s, s, :, :] .* B[t, t, :, :])
            Var[s, t] = temp; Var[t, s] = temp
        end
        return _hotelling(Q, q, q * (q + 1) / sum(Var))
    end
    A = Om * C * vcov * C' * Om'
    E = eigen(Symmetric(A, :L))
    vals = reverse(E.values); vecs = E.vectors[:, end:-1:1]
    Xv = vecs' * Om
    df_eig = [1 / sum(abs2, [dot(Xv[r, :], P[:, :, j, l] * Xv[r, :]) for j in 1:JJ, l in 1:JJ]) for r in 1:q]
    if test == "EDF"
        df4 = max.(df_eig, 4.1)
        EQ = sum(df4 ./ (df4 .- 2))
        VQ = 2 * sum(df4 .^ 2 .* (df4 .- 1) ./ ((df4 .- 2) .^ 2 .* (df4 .- 4)))
        if q * VQ > 2 * EQ^2
            delta = (EQ^2 * (q - 2) + 2 * q * VQ) / (EQ * (VQ + EQ^2))
            df = 4 + 2 * EQ^2 * (q + 2) / (q * VQ - 2 * EQ^2)
        else
            delta = q / EQ; df = Inf
        end
        Fs = delta * Q / q
        return _wres(Fs, delta, q, df, _pf_up(Fs, q, df))
    end
    t_j = (vecs' * Om * C * beta) ./ sqrt.(vals)
    a_j = df_eig .- 0.5
    b_j = 48 .* a_j .^ 2
    c_j = sqrt.(a_j .* log.(1 .+ t_j .^ 2 ./ df_eig))
    z_j = c_j .+ (c_j .^ 3 .+ 3 .* c_j) ./ b_j .- (4 .* c_j .^ 7 .+ 33 .* c_j .^ 5 .+ 240 .* c_j .^ 3 .+ 855 .* c_j) ./
          (10 .* b_j .^ 2 .+ 8 .* b_j .* c_j .^ 4 .+ 1000 .* b_j)
    Fs = sum(z_j .^ 2) / length(z_j)
    return _wres(Fs, 1.0, q, Inf, ccdf(Chisq(q), Fs * q))
end

# ---------------------------------------------------------------- tests recomputed from a stored clubSandwich state
# R: anova() and predict() of a robust(..., clubSandwich = TRUE) fit call clubSandwich::linear_contrast() and Wald_test() with
# vcov = x$vb (the stored vcovCR object), so the Satterthwaite (or other) degrees of freedom are worked out afresh for the
# contrasts asked for. `cs` is the CSState robust_fit() built (cs_state() on the original fit, the cluster variable and x$vbest).

# the G list and H array of get_GH() for the contrasts C (the rows of C replace the coefficients).
# R: linear_contrast() multiplies the 3-index array H of an inverse-variance fit by C (array_multiply()), but for the 4-index array
# (weights other than inverse variance: weighted = FALSE, 'weights', 'W') its array_multiply() gets a 3-d slice and stops with
# "non-conformable arguments" (clubSandwich 0.6.1), so Satterthwaite degrees of freedom of a contrast are not available there.
# With a single coefficient the product does run, and its first element is recycled over the clusters.
function _cs_contrast_GH(cs::CSState, C)
    G, H = cs_GH(cs)
    (ndims(H) == 3 || size(H, 2) == 1) || throw(RobustError("non-conformable arguments"))
    G = [C * g for g in G]
    ndims(H) == 3 || return G, [C[i, 1] * H[a, 1, 1, 1] for a in 1:3, i in axes(C, 1), u in 1:1, j in axes(H, 4)]
    Hn = Array{Float64}(undef, size(C, 1), size(H, 2), size(H, 3))
    for j in 1:size(H, 3)
        Hn[:, :, j] = C * H[:, :, j]
    end
    return G, Hn
end

"""
    cs_contrast(cs, beta, C, test; level=0.95, p_values=true) -> Dict

clubSandwich::linear_contrast(obj, vcov = <the stored vcovCR>, contrasts = C, test = test, p_values = p_values, level = level):
"Est", "SE", "df", "CI_L", "CI_U", "p_val" (one value per row of `C`). `test` is one of "z", "naive-t", "naive-tp",
"Satterthwaite"; R stops for "saddlepoint".
"""
function cs_contrast(cs::CSState, beta, C, test; level=0.95, p_values::Bool=true)
    (level <= 0 || level >= 1) && throw(RobustError("Confidence level must be between 0 and 1."))
    C = Matrix{Float64}(C)
    test == "saddlepoint" && throw(RobustError("test = 'saddlepoint' is not currently supported  because saddlepoint confidence intervals do not have a closed-form solution."))
    test = _match_arg(test, ["z", "naive-t", "naive-tp", "Satterthwaite"])
    est = C * Vector{Float64}(beta)
    V = C * cs.vcov * C'
    SE = _cs_sqrt(diag(V))
    J = cs.J; p = cs.p
    df = if test == "Satterthwaite"
        G, H = _cs_contrast_GH(cs, C)
        _satterthwaite(_P_array(G, H))
    else
        fill(Dict("z" => Inf, "naive-t" => J - 1.0, "naive-tp" => float(J - p))[test], size(C, 1))
    end
    _cs_dfwarn(df)
    crit = _qt.(1 - (1 - level) / 2, df)
    out = Dict{String,Any}("Est" => est, "SE" => SE, "df" => df, "CI_L" => est .- SE .* crit, "CI_U" => est .+ SE .* crit)
    if p_values
        tstat = est ./ SE
        _cs_ptwarn(tstat, df)
        out["p_val"] = _pt2.(tstat, df)
    end
    return out
end

"""
    cs_wald(cs, beta, C, test) -> Dict

clubSandwich::Wald_test(obj, constraints = C, vcov = <the stored vcovCR>, test = test): "Fstat", "delta", "df_num",
"df_denom", "p_val". `beta` is coef(obj), as R reads it from the object (anova() moves it by 'rhs' first).
"""
function cs_wald(cs::CSState, beta, C, test)
    test = _match_arg(test, ["chi-sq", "Naive-F", "Naive-Fp", "HTA", "HTB", "HTZ", "EDF", "EDT"])
    return _wald_testing(Matrix{Float64}(C), Vector{Float64}(beta), cs, test)
end

function _nested_ok(cluster, facs)
    for fac in facs
        seen = Dict{Any,Any}()
        for (f, c) in zip(fac, cluster)
            haskey(seen, f) && seen[f] != c && return false
            seen[f] = c
        end
    end
    return true
end

# ---------------------------------------------------------------- robust()

const OKDOTS = ("vcov", "coef_test", "conf_test", "wald_test", "verbose")

"""
    robust_fit(F, cluster; adjust=true, clubSandwich=false, digits=nothing, kw...) -> (Dict, warnings)

robust.rma.uni / robust.rma.mv on a Dict `F` of R-named model quantities ("class", "X", "yi", "beta", "vb",
"k", "k.all", "p", "m", "btt", "int.only", "level", "not.na", "subset", "digits"; rma.uni: "vi", "tau2",
"weighted", "weights"; rma.mv: "M", "W", "nest_factors"). `cluster` has one value per row of the original data.
`kw` are R's `...`: vcov, coef_test, conf_test, wald_test (clubSandwich=true only), verbose.
"""
function robust_fit(F::AbstractDict, cluster; adjust=true, clubSandwich::Bool=false, digits=nothing, kw...)
    wl = String[]
    ddd = Dict{String,Any}(string(k) => v for (k, v) in kw)
    sc = get(F, "subclass", nothing)
    F["class"] == "rma.uni" && sc in ("rma.ls", "rma.gen", "rma.uni.selmodel") &&
        throw(RobustError("Method not available for objects of class \"$sc\"."))
    (get(F, "yi", nothing) === nothing || get(F, "X", nothing) === nothing) &&
        throw(RobustError("Information needed for the method is not available in the model object."))
    cluster === nothing && throw(RobustError("Must specify the 'cluster' variable."))
    dig = get_digits(digits, get(F, "digits", nothing))
    lv = float(F["level"])
    level = lv == 0 ? 1.0 : (lv >= 1 ? (100 - lv) / 100 : (lv > 0.5 ? 1 - lv : lv))
    extra = sort([k for k in keys(ddd) if !(k in OKDOTS)])
    if !isempty(extra)
        msg = "Extra argument" * (length(extra) > 1 ? "s " : " ") * "(" * join(["'$e'" for e in extra], ", ") * ") disregarded."
        push!(wl, msg); @warn msg
    end
    cl = collect(Any, cluster)
    length(cl) == F["k.all"] || throw(RobustError("Length of the variable specified via 'cluster' ($(length(cl))) does not correspond to the size of the original dataset ($(F["k.all"]))."))
    sub = get(F, "subset", nothing)
    sub === nothing || (cl = cl[Bool.(sub)])
    cl = cl[Bool.(F["not.na"])]
    any(_isna, cl) && throw(RobustError("No missing values allowed in 'cluster' variable."))
    isempty(cl) && throw(RobustError("Cannot find 'cluster' variable (or it has zero length)."))
    n = length(unique(cl))
    p = Int(F["p"])
    dfs0 = n - p
    !clubSandwich && dfs0 <= 0 && throw(RobustError("Number of clusters ($n) must be larger than the number of fixed effects ($p)."))
    X = Matrix{Float64}(F["X"]); yi = Vector{Float64}(F["yi"]); beta = vec(Vector{Float64}(F["beta"]))
    k = size(X, 1)
    btt = Int.(collect(F["btt"]))
    m = Int(F["m"])
    res = Dict{String,Any}()
    local vb, se, zval, pval, ci_lb, ci_ub, QM, QMdf, QMp, vbest, meat, cluster_o, dfs
    if clubSandwich
        vt = _match_arg(get(ddd, "vcov", "CR2"), ["CR0", "CR1", "CR1p", "CR1S", "CR2", "CR3"])
        ct = _match_arg(get(ddd, "coef_test", "Satterthwaite"), ["z", "naive-t", "naive-tp", "Satterthwaite", "saddlepoint"])
        if get(ddd, "conf_test", nothing) === nothing
            cft = ct
            if cft == "saddlepoint"
                cft = "Satterthwaite"
                msg = "Cannot use 'saddlepoint' for conf_test() - using 'Satterthwaite' instead."
                push!(wl, msg); @warn msg
            end
        else
            cft = _match_arg(ddd["conf_test"], ["z", "naive-t", "naive-tp", "Satterthwaite"])
        end
        wt = _match_arg(get(ddd, "wald_test", "HTZ"), ["chi-sq", "Naive-F", "Naive-Fp", "HTA", "HTB", "HTZ", "EDF", "EDT"])
        cs = try
            if F["class"] == "rma.mv"
                get(F, "withR", false) == true && throw(RobustError("withR"))
                _nested_ok(cl, get(F, "nest_factors", Any[])) || throw(RobustError("not nested"))
            end
            cs_state(F, cl, vt)
        catch e
            (e isa RobustError || e isa LinearAlgebra.PosDefException || e isa LinearAlgebra.SingularException ||
             e isa ArgumentError) || rethrow()
            throw(RobustError("Could not obtain the cluster-robust variance-covariance matrix (use verbose=TRUE for more details)."))
        end
        vb = cs.vcov; J = cs.J
        SE = _cs_sqrt(diag(vb)); tstat = beta ./ SE
        P = (ct in ("Satterthwaite", "saddlepoint") || cft == "Satterthwaite") ? _P_array(cs_GH(cs)...) : nothing
        coef = Dict{String,Any}("beta" => copy(beta), "SE" => SE, "tstat" => tstat)
        if ct == "z"
            coef["df_z"] = fill(Inf, p); coef["p_z"] = _pt2.(tstat, Inf)
        elseif ct == "naive-t"
            coef["df_t"] = fill(J - 1.0, p); _cs_ptwarn(tstat, J - 1.0); coef["p_t"] = _pt2.(tstat, J - 1.0)
        elseif ct == "naive-tp"
            coef["df_tp"] = fill(float(J - p), p); _cs_ptwarn(tstat, float(J - p)); coef["p_tp"] = _pt2.(tstat, float(J - p))
        elseif ct == "Satterthwaite"
            coef["df_Satt"] = _satterthwaite(P); _cs_ptwarn(tstat, coef["df_Satt"]); coef["p_Satt"] = _pt2.(tstat, coef["df_Satt"])
        else
            sp = try
                [_saddlepoint_pval(tstat[i], P[:, :, i]) for i in 1:p]
            catch e     # R: try(coef_test()); eigen() stops for infinite values (CR1p with as many clusters as coefficients)
                e isa InterruptException && rethrow()
                throw(RobustError("Could not obtain the cluster-robust tests (use verbose=TRUE for more details)."))
            end
            coef["saddlepoint"] = [s for (s, _) in sp]; coef["p_saddle"] = [pv for (_, pv) in sp]
        end
        clevel = 1 - level
        dfc = cft == "Satterthwaite" ? _satterthwaite(P) :
              fill(Dict("z" => Inf, "naive-t" => J - 1.0, "naive-tp" => float(J - p))[cft], p)
        _cs_dfwarn(dfc)
        crit = _qt.(1 - (1 - clevel) / 2, dfc)
        conf = Dict{String,Any}("beta" => copy(beta), "SE" => SE, "df" => dfc, "CI_L" => beta .- SE .* crit,
                                "CI_U" => beta .+ SE .* crit)
        if F["int.only"]
            wald = NaN
        else
            wald = try
                C = Matrix{Float64}(I, p, p)[btt, :]
                w = _wald_testing(C, beta, cs, wt); w["test"] = wt; w
            catch e
                msg = "Could not obtain the cluster-robust omnibus Wald test (use verbose=TRUE for more details)."
                push!(wl, msg); @warn msg
                Dict{String,Any}("Fstat" => NaN, "df_num" => NaN, "df_denom" => NaN)
            end
        end
        se = SE
        zval = [isinf(t) ? NaN : t for t in tstat]
        pval = Dict("z" => "p_z", "naive-t" => "p_t", "naive-tp" => "p_tp", "Satterthwaite" => "p_Satt", "saddlepoint" => "p_saddle")[ct]
        pval = coef[pval]
        dfs = ct == "saddlepoint" ? [NaN] :
              Float64.(coef[Dict("z" => "df_z", "naive-t" => "df_t", "naive-tp" => "df_tp", "Satterthwaite" => "df_Satt")[ct]])
        ci_lb = conf["CI_L"]; ci_ub = conf["CI_U"]
        if F["int.only"]
            QM = _rmax0(zval[1]^2); QMdf = [1.0, dfs[1]]; QMp = pval[1]
        else
            QM = _rmax0(wald["Fstat"]); QMdf = [float(wald["df_num"]), _rmax0(wald["df_denom"])]
            QMp = get(wald, "p_val", nothing)
        end
        res["sandwiches"] = Dict{String,Any}("coef_test" => coef, "conf_int" => conf, "Wald_test" => wald)
        res["coef_test"] = ct; res["conf_test"] = cft; res["wald_test"] = wt
        vbest = vt; meat = NaN; cluster_o = cl
    else
        ocl = sortperm(cl; alg=MergeSort)
        Xo = X[ocl, :]
        if F["class"] == "rma.uni"
            if F["weighted"]
                if F["weights"] === nothing
                    wi = (1 ./ (Vector{Float64}(F["vi"]) .+ float(first(F["tau2"]))))[ocl]
                    bread = Matrix{Float64}(F["vb"]) * (Xo' .* wi')
                else
                    A = Vector{Float64}(F["weights"])[ocl]
                    bread = _invcalc(Xo, A) * (Xo' .* A')
                end
            else
                bread = _invcalc(Xo, ones(k)) * Xo'
            end
        else
            if F["W"] === nothing
                Wm = try
                    _chol2inv_chol(Matrix{Float64}(F["M"])[ocl, ocl])
                catch
                    throw(RobustError("Cannot invert marginal var-cov matrix."))
                end
                bread = Matrix{Float64}(F["vb"]) * Xo' * Wm
            else
                A = Matrix{Float64}(F["W"])[ocl, ocl]
                bread = _chol2inv_chol(Xo' * A * Xo) * Xo' * A
            end
        end
        ei = (yi .- X * beta)[ocl]
        cl_o = cl[ocl]
        meat_o = zeros(k, k)
        for lvv in unique(cl_o)
            s = findall(==(lvv), cl_o)
            meat_o[s, s] = ei[s] * ei[s]'
        end
        vb = bread * meat_o * bread'
        vbest = "CR0"
        if adjust === true
            vb = (n / dfs0) .* vb; vbest = "CR1"
        end
        if adjust isa AbstractString && adjust in ("Stata", "Stata1")
            vb = (n / (n - 1) * (k - 1) / (k - p)) .* vb; vbest = "CR1.S1"
        end
        if adjust isa AbstractString && adjust == "Stata2"
            vb = (n / (n - 1)) .* vb; vbest = "CR1.S2"
        end
        is0 = [vb[i, i] < 100 * EPS for i in 1:size(vb, 1)]   # R: diag(vb), all coefficients (p may count only estimated ones)
        vb[is0, :] .= NaN; vb[:, is0] .= NaN
        se = sqrt.(diag(vb))
        zval = beta ./ se
        pval = _pt2.(zval, float(dfs0))
        crit = _qt_up(level / 2, float(dfs0))
        ci_lb = beta .- crit .* se; ci_ub = beta .+ crit .* se
        QM = try
            bb = beta[btt]; dot(bb, _chol2inv_chol(vb[btt, btt]) * bb)
        catch
            NaN
        end
        if isnan(QM)
            msg = "Could not obtain the cluster-robust omnibus Wald test."
            push!(wl, msg); @warn msg
        end
        QM = QM / m
        QMdf = [float(m), float(dfs0)]
        QMp = _pf_up(QM, m, float(dfs0))
        meat = fill(NaN, k, k)
        meat[ocl, ocl] = meat_o
        cluster_o = cl_o
        dfs = float(dfs0)
    end
    levs = _levels(cluster_o)
    res["digits"] = dig; res["ddf"] = dfs; res["dfs"] = dfs; res["vb"] = vb; res["se"] = se; res["zval"] = zval
    res["pval"] = pval; res["ci.lb"] = ci_lb; res["ci.ub"] = ci_ub; res["QM"] = QM; res["QMdf"] = QMdf
    res["QMp"] = QMp; res["n"] = n
    res["tcl"] = Dict{String,Any}("names" => [_label(l) for l in levs], "counts" => [count(==(l), cluster_o) for l in levs])
    res["test"] = "t"; res["vbest"] = vbest; res["s2w"] = 1.0
    res["robumethod"] = clubSandwich ? "clubSandwich" : "default"; res["cluster"] = cl; res["meat"] = meat
    return res, wl
end

# ---------------------------------------------------------------- adapters for this version's model structs

# R's x$subset: a logical vector over the rows of the original data (NULL when no row was left out). The fits of this
# version keep the original row numbers of the rows they use in `ids`.
function _subset_mask(ids, kall)
    (length(ids) == kall || isempty(ids) || maximum(ids) > kall) && return nothing
    m = falses(kall); m[ids] .= true
    return m
end

"""Dict F (R names) that robust_fit() reads, from an RmaUni or RmaMv of this version."""
function fit_dict(x::RmaUni)
    return Dict{String,Any}("class" => "rma.uni", "X" => x.X, "yi" => x.yi, "beta" => x.beta, "vb" => x.vb,
        "k" => x.k, "k.all" => x.k_all, "p" => x.p, "m" => x.m, "btt" => x.btt, "int.only" => x.int_only,
        "level" => x.level, "not.na" => x.not_na, "subset" => _subset_mask(x.ids, x.k_all), "digits" => nothing, "s2w" => x.s2w,
        "vi" => x.vi, "tau2" => x.tau2, "weighted" => x.weighted, "weights" => x.weights,
        "subclass" => (string(nameof(typeof(x))) == "RmaLs" ? "rma.ls" : nothing))
end

function fit_dict(x::RmaMv)
    facs = Any[]
    x.withG && !isempty(x.g_codes) && push!(facs, x.g_codes[end])
    x.withH && !isempty(x.h_codes) && push!(facs, x.h_codes[end])
    x.withS && append!(facs, x.s_codes)
    # R's k.all of an rma.mv fit counts the rows before 'subset' (this version's k_all counts them after it)
    kall = Metafor._mv_kfull(x)
    return Dict{String,Any}("class" => "rma.mv", "X" => x.X, "yi" => x.yi, "beta" => x.beta, "vb" => x.vb,
        "k" => x.k, "k.all" => kall, "p" => x.p, "m" => x.m, "btt" => x.btt, "int.only" => x.int_only,
        "level" => x.level, "not.na" => x.not_na, "subset" => _subset_mask(x.ids, kall), "digits" => nothing, "s2w" => x.s2w,
        "M" => x.M, "W" => x.W, "withR" => x.withR, "nest_factors" => facs, "robust" => x.robust !== nothing)
end

"""
    robust_dict(x, cluster; adjust=true, clubSandwich=false, digits=nothing, kw...) -> Dict{String,Any}

R's robust() for an RmaUni or RmaMv fit; the result Dict has R's names (the warnings were issued while computing; R's object keeps no "warnings" element).
"""
function robust_dict(x, cluster; adjust=true, clubSandwich::Bool=false, digits=nothing, kw...)
    r, _ = robust_fit(fit_dict(x), cluster; adjust=adjust, clubSandwich=clubSandwich, digits=digits, kw...)
    return r
end

end # module RobustCore
