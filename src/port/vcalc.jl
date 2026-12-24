# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S3: vcalc(), construction of the var-cov matrix of dependent sampling errors.
# Translated from metafor R/vcalc.r (5.3-4), Copyright (C) Wolfgang Viechtbauer.
# Returns a dense Matrix{Float64} (R's `sparse=FALSE`).

# a variable argument: vector, or column name (Symbol/String) looked up in `data`
function _vc_get(x, data, k=nothing)
    x === nothing && return nothing
    if x isa Symbol || (x isa AbstractString)
        data === nothing && throw(ArgumentError("Variable '$x' given by name but no 'data' were supplied."))
        v = try
            data[Symbol(x)]
        catch
            throw(ArgumentError("Could not find variable '$x' in 'data'."))
        end
        return collect(v)
    end
    return collect(x)
end

_vc_ismat(x) = x isa NamedTuple && haskey(x, :mat) && haskey(x, :names)
_vc_isvec(x) = x isa Real || (x isa AbstractVector && all(e -> e isa Real, x))

# Matrix::nearPD(x, corr=TRUE): Higham (2002) alternating projections with Dykstra's correction, then the eigenvalue floor
function _vc_nearpd_corr(x::AbstractMatrix; eig_tol=1e-6, conv_tol=1e-7, posd_tol=1e-8, maxit=100)
    x = (x + x') / 2
    n = size(x, 2)
    D_S = zeros(n, n); X = copy(x)
    iter = 0; converged = false
    nrm(a) = maximum(sum(abs, a, dims=2))
    while iter < maxit && !converged
        Y = X
        R = Y - D_S
        e = eigen(Symmetric(R, :L))      # R: eigen(symmetric = TRUE) reads the lower triangle (LAPACK dsyevr, uplo = "L")
        ord = sortperm(e.values, rev=true)
        d = e.values[ord]; Q = e.vectors[:, ord]
        p = d .> eig_tol * d[1]
        any(p) || throw(ErrorException("Matrix seems negative semi-definite"))
        Qp = Q[:, p]
        X = (Qp .* d[p]') * Qp'
        D_S = X - R
        for i in 1:n
            X[i, i] = 1.0
        end
        conv = nrm(Y - X) / nrm(Y)
        iter += 1
        converged = conv <= conv_tol
    end
    e = eigen(Symmetric(X, :L))
    ord = sortperm(e.values, rev=true)
    d = e.values[ord]; Q = e.vectors[:, ord]
    Eps = posd_tol * abs(d[1])
    if d[n] < Eps
        d = [v < Eps ? Eps : v for v in d]
        o_diag = diag(X)
        X = Q * (d .* Q')
        D = sqrt.(max.(Eps, o_diag) ./ diag(X))
        X = D .* X .* D'
    end
    for i in 1:n                         # R: if (corr) diag(X) <- 1 (also after the eigenvalue floor)
        X[i, i] = 1.0
    end
    return Matrix(Symmetric(X, :U))      # R: the result is a dpoMatrix (x = as.vector(X)); as.matrix() mirrors the upper triangle
end

# R's x^y for real numbers: a negative base with a non-integer exponent gives NaN (Julia's ^ throws a DomainError)
_vc_rpow(x::Real, y::Real) = (x < 0 && isfinite(y) && y != trunc(y)) ? NaN : float(x)^y

"""
    vcalc(vi, cluster; subgroup, obs, type, time1, time2, grp1, grp2, w1, w2, data, rho, phi,
          rvars, checkpd=true) -> Matrix{Float64}

R's `vcalc()`: the `k x k` var-cov matrix of the sampling errors, block-diagonal over
`cluster` (given by position or as `cluster = ...`). Variable arguments are vectors, or column names (`Symbol`)
of `data` (a `NamedTuple`, `Dict`, an [`Escalc`](@ref) or a table); `vi` may be a scalar (recycled). `rho` is a scalar (within-construct correlation when only
`obs` is given, between-construct correlation when only `type` is given, a 2-vector `[within, between]`
when both are given) and `phi` the autocorrelation for `time1`/`time2`. `rvars` (column names of
`data`, or a `k x m` matrix) gives the correlation matrices of each cluster directly; as in R, the
blocks are then assembled in order of first appearance of the clusters, so rows must be sorted by
cluster. `rho` may also be a labelled matrix `(mat=M, names=[...])` or a two-element Vector of those (R's list). `nearpd=true`
replaces a non positive definite block by Matrix::nearPD(corr=TRUE); `sparse=true` is accepted and returns the same dense matrix.
"""
function vcalc(vi=nothing, cluster_=nothing; cluster=nothing, subgroup=nothing, obs=nothing, type=nothing, time1=nothing,
               time2=nothing, grp1=nothing, grp2=nothing, w1=nothing, w2=nothing, data=nothing, rho=nothing, phi=nothing,
               rvars=nothing, checkpd::Bool=true, nearpd::Bool=false, sparse::Bool=false)
    # R: vcalc(vi, cluster = study, obs = esid, data = dat): 'cluster' may be given by position or by name
    (cluster !== nothing && cluster_ !== nothing) && throw(ArgumentError("Specify 'cluster' either by position or by name, not both."))
    cluster === nothing && (cluster = cluster_)
    data = _fit_data(data)
    return _vcalc(vi, cluster; subgroup=subgroup, obs=obs, type=type, time1=time1, time2=time2, grp1=grp1,
                  grp2=grp2, w1=w1, w2=w2, data=data, rho=rho, phi=phi, rvars=rvars, checkpd=checkpd,
                  nearpd=nearpd, sparse=sparse)
end

function _vcalc(vi, cluster; subgroup=nothing, obs=nothing, type=nothing, time1=nothing, time2=nothing,
               grp1=nothing, grp2=nothing, w1=nothing, w2=nothing, data=nothing, rho=nothing, phi=nothing,
               rvars=nothing, checkpd::Bool=true, nearpd::Bool=false, sparse::Bool=false)
    # sparse=true: R returns a Matrix::sparseMatrix; this version returns the same values as a dense Matrix{Float64}.
    vi === nothing && throw(ArgumentError("Must specify the 'vi' variable."))
    cluster === nothing && throw(ArgumentError("Must specify the 'cluster' variable."))
    (data === nothing && rvars !== nothing && !(rvars isa AbstractMatrix)) &&
        throw(ArgumentError("Must specify the 'data' argument when using 'rvars'."))

    vi = vi isa Number ? vi : _tovec(_vc_get(vi, data))
    cluster = _vc_get(cluster, data)
    if vi isa Number
        length(cluster) > 1 && (vi = fill(float(vi), length(cluster)))
        vi isa Number && (vi = [float(vi)])
    end
    k = length(vi)
    k == 1 && throw(ErrorException("Processing terminated since k = 1."))
    # NA is `missing` or NaN (this version's NA convention for numeric vectors)
    _vc_hasna(v) = any(ismissing, v) || (eltype(v) <: Union{Missing,Real} && any(x -> !ismissing(x) && isnan(x), v))
    _vc_hasna(cluster) && throw(ArgumentError("No missing values allowed in 'cluster' variable."))
    length(cluster) == k || throw(ArgumentError("Length of the variable specified via 'cluster' ($(length(cluster))) does not match the length of 'vi' ($k)."))

    if subgroup !== nothing
        sg = _vc_get(subgroup, data)
        _vc_hasna(sg) && throw(ArgumentError("No missing values allowed in 'subgroup' variable."))
        length(sg) == k || throw(ArgumentError("Length of the variable specified via 'subgroup' ($(length(sg))) does not match the length of 'vi' ($k)."))
        cluster = [string(c, ".", s) for (c, s) in zip(cluster, sg)]
    end
    ucluster = unique(cluster)
    n = length(ucluster)

    if rvars === nothing
        type_spec = type !== nothing; obs_spec = obs !== nothing
        grp1_spec = grp1 !== nothing; grp2_spec = grp2 !== nothing
        time1_spec = time1 !== nothing; time2_spec = time2 !== nothing
        wt1_spec = w1 !== nothing; wt2_spec = w2 !== nothing
        chk(name, v) = (any(ismissing, v) || (eltype(v) <: Real && any(isnan, v))) &&
            throw(ArgumentError("No missing values allowed in '$name' variable."))
        lenchk(name, v) = length(v) == k ||
            throw(ArgumentError("Length of the variable specified via '$name' ($(length(v))) does not match the length of 'vi' ($k)."))

        # type and obs
        if type_spec
            rho === nothing && throw(ArgumentError("Must specify 'rho' when 'type' is specified."))
            typev = _vc_get(type, data)
        else
            typev = fill(1, k)
        end
        chk("type", typev); lenchk("type", typev)
        if obs_spec
            rho === nothing && throw(ArgumentError("Must specify 'rho' when 'obs' is specified."))
            obsv = _vc_get(obs, data)
        else
            obsv = fill(1, k)
        end
        chk("obs", obsv); lenchk("obs", obsv)

        (grp2_spec && !grp1_spec) && throw(ArgumentError("Either specify only 'grp1', both 'grp1' and 'grp2', or neither."))
        g1 = grp1_spec ? _vc_get(grp1, data) : fill(1, k)
        g2 = grp2_spec ? _vc_get(grp2, data) : fill(2, k)
        chk("grp1", g1); chk("grp2", g2); lenchk("grp1", g1); lenchk("grp2", g2)

        (time2_spec && !time1_spec) && throw(ArgumentError("Either specify only 'time1', both 'time1' and 'time2', or neither."))
        (time2_spec && !grp2_spec) && throw(ArgumentError("Must specify 'grp2' when 'time2' is specified."))
        t1 = time1_spec ? _vc_get(time1, data) : fill(1, k)
        t2 = time2_spec ? _vc_get(time2, data) : t1
        if time1_spec || time2_spec
            phi === nothing && throw(ArgumentError("Must specify 'phi' when 'time1' and/or 'time2' is specified."))
        else
            phi = 1.0
        end
        abs(phi) > 1 && throw(ArgumentError("Value of argument 'phi' must be in [-1,1]."))
        chk("time1", t1); chk("time2", t2); lenchk("time1", t1); lenchk("time2", t2)
        (all(x -> x isa Real, t1) && all(x -> x isa Real, t2)) || throw(ArgumentError("Variable 'time1'/'time2' must be a numeric variable."))
        t1 = Float64.(t1); t2 = Float64.(t2)

        (wt2_spec && !wt1_spec) && throw(ArgumentError("Either specify only 'w1', both 'w1' and 'w2', or neither."))
        (wt2_spec && !grp2_spec) && throw(ArgumentError("Must specify 'grp2' when 'w2' is specified."))
        ww1 = wt1_spec ? Float64.(_vc_get(w1, data)) : fill(1.0, k)
        ww2 = wt2_spec ? Float64.(_vc_get(w2, data)) : ww1
        chk("w1", ww1); chk("w2", ww2); lenchk("w1", ww1); lenchk("w2", ww2)

        # rho -> [obs part, type part]; each is a scalar or a labelled matrix (NamedTuple (mat=, names=)); R: .is.vector / is.matrix / list
        rho !== nothing && !(_vc_isvec(rho) || _vc_ismat(rho) || rho isa Union{AbstractVector,Tuple}) &&
            throw(ArgumentError("Argument 'rho' must either be a vector, a matrix, or a list."))
        if type_spec && obs_spec
            if _vc_isvec(rho)
                length(rho) != 2 && throw(ArgumentError("When 'type' and 'obs' are both specified, 'rho' must specify both the within- and between-construct correlations."))
                rho_l = Any[float(rho[1]), float(rho[2])]
            elseif _vc_ismat(rho)
                throw(ArgumentError("When 'type' and 'obs' are both specified, 'rho' must specify both the within- and between-construct correlations."))
            else
                length(rho) != 2 && throw(ArgumentError("When 'type' and 'obs' are both specified and 'rho' is a list, then it must have two elements."))
                rho_l = Any[rho[1], rho[2]]
            end
        elseif type_spec
            if _vc_isvec(rho)
                length(rho) != 1 && throw(ArgumentError("When only 'type' is specified, 'rho' must be a scalar."))
                rho_l = Any[0.0, float(first(rho))]
            elseif _vc_ismat(rho)
                rho_l = Any[0.0, rho]
            else
                length(rho) != 1 && throw(ArgumentError("When only 'type' is specified, 'rho' must have a single list element."))
                rho_l = Any[0.0, rho[1]]
            end
        elseif obs_spec
            if _vc_isvec(rho)
                length(rho) != 1 && throw(ArgumentError("When only 'obs' is specified, 'rho' must be a scalar."))
                rho_l = Any[float(first(rho)), 0.0]
            elseif _vc_ismat(rho)
                rho_l = Any[rho, 0.0]
            else
                length(rho) != 1 && throw(ArgumentError("When only 'obs' is specified, 'rho' must have a single list element."))
                rho_l = Any[rho[1], 0.0]
            end
        else
            rho_l = Any[0.0, 0.0]
        end
        obss = string.(obsv); types = string.(typev)
        function _rho_lab(r, vals)
            if r isa Real
                u = unique(vals); nu = length(u)
                m = fill(float(r), nu, nu)
                for i in 1:nu
                    m[i, i] = 1.0
                end
                return (m, Dict(l => i for (i, l) in enumerate(u)))
            end
            size(r.mat, 1) == size(r.mat, 2) || throw(ArgumentError("All matrices specified via 'rho' argument must be square matrices."))
            return (Matrix{Float64}(r.mat), Dict(string(l) => i for (i, l) in enumerate(r.names)))
        end
        rho_obs_m, idx_obs = _rho_lab(rho_l[1], obss)
        rho_type_m, idx_type = _rho_lab(rho_l[2], types)
        (any(x -> abs(x) > 1, rho_obs_m) || any(x -> abs(x) > 1, rho_type_m)) &&
            throw(ArgumentError("All correlations specified via 'rho' must be in [-1,1]."))
        all(o -> haskey(idx_obs, o), unique(obss)) || throw(ErrorException("There are 'obs' values with no corresponding row/column in the correlation matrix."))
        all(t -> haskey(idx_type, t), unique(types)) || throw(ErrorException("There are 'type' values with no corresponding row/column in the correlation matrix."))

        # R's  ifelse(g1[ci]==g1[cj], ifelse(t1[ci]==t1[cj], 1, phi^abs(t1[ci]-t1[cj])), 0)
        tf(ga, gb, ta, tb) = ga == gb ? (ta == tb ? 1.0 : _vc_rpow(phi, abs(ta - tb))) : 0.0
        R = zeros(k, k)
        for cl in ucluster
            cl_i = findall(==(cl), cluster)
            k_c = length(cl_i)
            R_c = zeros(k_c, k_c)
            for i in 1:k_c
                R_c[i, i] = 1.0
            end
            if k_c > 1
                for i in 2:k_c, j in 1:i
                    ci = cl_i[i]; cj = cl_i[j]
                    r0 = types[ci] == types[cj] ? (obss[ci] == obss[cj] ? 1.0 : rho_obs_m[idx_obs[obss[ci]], idx_obs[obss[cj]]]) : rho_type_m[idx_type[types[ci]], idx_type[types[cj]]]
                    num = tf(g1[ci], g1[cj], t1[ci], t1[cj]) * sqrt(1 / ww1[ci] * 1 / ww1[cj]) -
                          tf(g1[ci], g2[cj], t1[ci], t2[cj]) * sqrt(1 / ww1[ci] * 1 / ww2[cj]) -
                          tf(g2[ci], g1[cj], t2[ci], t1[cj]) * sqrt(1 / ww2[ci] * 1 / ww1[cj]) +
                          tf(g2[ci], g2[cj], t2[ci], t2[cj]) * sqrt(1 / ww2[ci] * 1 / ww2[cj])
                    dci = sqrt(1 / ww1[ci] + 1 / ww2[ci] - 2 * tf(g1[ci], g2[ci], t1[ci], t2[ci]) * sqrt(1 / ww1[ci] * 1 / ww2[ci]))
                    dcj = sqrt(1 / ww1[cj] + 1 / ww2[cj] - 2 * tf(g1[cj], g2[cj], t1[cj], t2[cj]) * sqrt(1 / ww1[cj] * 1 / ww2[cj]))
                    R_c[i, j] = r0 * num / (dci * dcj)
                end
                for i in 1:k_c, j in (i + 1):k_c
                    R_c[i, j] = R_c[j, i]
                end
            end
            R[cl_i, cl_i] = R_c
        end
    else
        # ---- rvars: correlation matrices given by the data
        for (nm, v) in (("type", type), ("obs", obs), ("grp1", grp1), ("grp2", grp2), ("time1", time1), ("time2", time2),
                        ("w1", w1), ("w2", w2), ("rho", rho), ("phi", phi))
            v !== nothing && @warn "Argument '$nm' ignored for when 'rvars' is specified."
        end
        rv = if rvars isa AbstractMatrix
            Float64[ismissing(x) ? NaN : float(x) for x in rvars]
        else
            data === nothing && throw(ArgumentError("Must specify the 'data' argument when using 'rvars'."))
            cols = try
                [_tovec(data[Symbol(c)]) for c in rvars]
            catch
                throw(ArgumentError("Could not find all variables specified via 'rvars' in 'data'."))
            end
            reduce(hcat, cols)
        end
        size(rv, 1) == k || throw(ArgumentError("The 'rvars' do not have the same number of rows as 'vi'."))
        kmax = maximum(count(==(c), cluster) for c in ucluster)
        kmax > size(rv, 2) && throw(ArgumentError("There are $(size(rv, 2)) variables specified via 'rvars', but there are clusters with more rows."))
        kmax != size(rv, 2) && throw(ArgumentError("There are $(size(rv, 2)) variables specified via 'rvars', but no cluster with this many rows."))
        R = zeros(k, k)
        pos = 0
        for cl in ucluster
            idx = findall(==(cl), cluster)
            kc = length(idx)
            x = rv[idx, 1:kc]
            any(isnan, [x[i, j] for i in 1:kc for j in 1:i]) && @warn "There are missing values in 'rvals' for cluster $cl."
            for i in 1:kc, j in (i + 1):kc
                x[i, j] = x[j, i]
            end
            R[(pos + 1):(pos + kc), (pos + 1):(pos + kc)] = x   # R's bldiag(): blocks in order of the clusters
            pos += kc
        end
    end

    if checkpd || nearpd
        for cl in ucluster
            idx = findall(==(cl), cluster)
            Ri = R[idx, idx]
            if !any(isnan, Ri) && !_chkpd(Ri)
                if nearpd
                    Rn = try
                        _vc_nearpd_corr(Ri)
                    catch
                        nothing
                    end
                    if Rn === nothing
                        @warn "Using nearPD() failed in cluster $cl."
                    else
                        (!any(isnan, Rn) && !_chkpd(Rn)) && @warn "The var-cov matrix still appears to be not positive definite in cluster $cl even after nearPD()."
                        R[idx, idx] = Rn
                    end
                else
                    @warn "The var-cov matrix appears to be not positive definite in cluster $cl."
                end
            end
        end
    end

    # R: sqrt(vi) of a negative variance is NaN with one "NaNs produced" warning (the row and column become NA)
    any(v -> !isnan(v) && v < 0, vi) && @warn "NaNs produced"
    s = [!isnan(v) && v < 0 ? NaN : sqrt(v) for v in vi]
    V = Matrix{Float64}(undef, k, k)
    for j in 1:k, i in 1:k
        V[i, j] = (s[i] * R[i, j]) * s[j]      # S %*% R %*% S
    end
    return V
end
