# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S3: robust() for rma_mv objects (cluster-robust sandwich estimator, clubSandwich = FALSE).
# Translated from metafor R/robust.r and R/robust.rma.mv.r (5.3-4), Copyright (C) Wolfgang Viechtbauer.

function robust end

# R's  order(x)  for a vector of numbers or strings (stable)
_order(x) = sortperm(x; alg=MergeSort)

"""
    _pilot_robust_mv(x::RmaMv, cluster; adjust=true, clubSandwich=false) -> RmaMv

The slice S3 version (kept for reference and for the pilot check; `robust` now uses RobustCore).

Cluster-robust inference (sandwich estimator) for an [`rma_mv`](@ref) fit, as `robust.rma.mv()` with
`clubSandwich = FALSE`. `cluster` has one value per row of the original data. `adjust = true` applies
the factor `n / (n - p)` (CR1), `"Stata"`/`"Stata1"`/`"Stata2"` the Stata variants. Tests and confidence
intervals use `t` distributions with `n - p` degrees of freedom. `clubSandwich = true` (CR2, Satterthwaite
degrees of freedom) is not translated and raises `NotImplementedInPort`. The returned object has
`test == "t"`, `dfs == n - p` and `robust = (n, tcl, vbest, robumethod, cluster, meat)`.
"""
function _pilot_robust_mv(x::RmaMv, cluster; adjust=true, clubSandwich::Bool=false)
    clubSandwich && throw(NotImplementedInPort("robust(clubSandwich=true) (CR2 / Satterthwaite) needs the clubSandwich package and is not available."))
    cl = collect(cluster)
    length(cl) == x.k_all || throw(ArgumentError("Length of the variable specified via 'cluster' ($(length(cl))) does not correspond to the size of the original dataset ($(x.k_all))."))
    cl = cl[x.not_na]
    any(ismissing, cl) && throw(ArgumentError("No missing values allowed in 'cluster' variable."))
    isempty(cl) && throw(ArgumentError("Cannot find 'cluster' variable (or it has zero length)."))
    ucl = unique(cl)
    n = length(ucl)
    dfs = n - x.p
    dfs <= 0 && throw(ArgumentError("Number of clusters ($n) must be larger than the number of fixed effects ($(x.p))."))

    ocl = _order(cl)
    cl_o = cl[ocl]
    Mo = x.M[ocl, ocl]
    W = _chol2inv(Mo)
    W === nothing && throw(ErrorException("Cannot invert marginal var-cov matrix."))
    Xo = x.X[ocl, :]
    bread = x.vb * (Xo' * W)

    ei = (x.yi .- x.X * x.beta)[ocl]
    # block-diagonal meat in cluster order (clusters in order of first appearance in the sorted vector)
    k = x.k
    meat_o = zeros(k, k)
    ucl_o = unique(cl_o)
    for c in ucl_o
        idx = findall(==(c), cl_o)
        meat_o[idx, idx] = ei[idx] * ei[idx]'
    end
    vb = bread * meat_o * bread'
    vbest = "CR0"
    if adjust === true
        vb = (n / dfs) * vb
        vbest = "CR1"
    end
    if adjust isa AbstractString && (adjust == "Stata" || adjust == "Stata1")
        vb = (n / (n - 1) * (x.k - 1) / (x.k - x.p)) * vb
        vbest = "CR1.S1"
    end
    if adjust isa AbstractString && adjust == "Stata2"
        vb = (n / (n - 1)) * vb
        vbest = "CR1.S2"
    end
    vb = (vb .+ vb') ./ 2     # R's as.matrix() symmetrisation is implicit in chol(); keep exact symmetry
    is0 = [vb[i, i] < 100 * eps(Float64) for i in 1:size(vb, 1)]   # R: diag(vb) (x.p counts only estimated coefficients)
    vb[is0, :] .= NaN; vb[:, is0] .= NaN

    beta = x.beta
    se = sqrt.([vb[i, i] for i in 1:size(vb, 1)])
    zval = beta ./ se
    pval = [_pt_two_sided(z, dfs) for z in zval]
    crit = _qt_upper(x.level / 2, dfs)
    ci_lb = beta .- crit .* se; ci_ub = beta .+ crit .* se
    QM = try
        bb = beta[x.btt]
        dot(bb, cholesky(Symmetric(vb[x.btt, x.btt])) \ bb)
    catch
        @warn "Could not obtain the cluster-robust omnibus Wald test."
        NaN
    end
    QM = QM / x.m
    QMp = _pf_upper(QM, x.m, dfs)
    meat = zeros(k, k)
    meat[ocl, ocl] = meat_o
    tcl = Dict(string(c) => count(==(c), cl_o) for c in ucl_o)
    base = NamedTuple(f => getfield(x, f) for f in fieldnames(RmaMv))
    new = (ddf=fill(float(dfs), length(x.beta)), dfs=float(dfs), vb=vb, se=se, zval=zval, pval=pval, ci_lb=ci_lb, ci_ub=ci_ub,
           QM=QM, QMdf=(x.m, float(dfs)), QMp=QMp, test="t", s2w=1.0,
           robust=(n=n, tcl=tcl, vbest=vbest, robumethod="default", cluster=cl, meat=meat))
    return RmaMv(; merge(base, new)...)
end

# ---------------------------------------------------------------- All options, rma.uni and rma.mv
include("robust_methods.jl")   # submodule RobustCore (core on R-named Dicts, clubSandwich=true maths)

function _robust_dict_call(x, cluster; kw...)
    try
        return RobustCore.robust_dict(x, cluster; kw...)
    catch e
        e isa RobustCore.RobustError && throw(ArgumentError(e.msg))   # R stop() -> ArgumentError (pilot convention)
        rethrow()
    end
end

"""
    robust(x::RmaUni, cluster; adjust=true, clubSandwich=false, digits=nothing, vcov, coef_test, conf_test, wald_test)
        -> Dict{String,Any}

R's `robust.rma.uni()`: cluster-robust tests and confidence intervals. `cluster` has one value per row of the
original data. `adjust`: `true` (CR1), `false` (CR0), `"Stata"`/`"Stata1"`/`"Stata2"`. `clubSandwich=true`:
CR2 (or `vcov=` "CR0", "CR1", "CR1p", "CR1S", "CR3") with Satterthwaite (or `coef_test=`, `conf_test=`,
`wald_test=`) tests, computed as the R package clubSandwich does. The cluster variable can also be given by keyword, as
in R's `robust(res, cluster = study)`. Returns a [`RobustRma`](@ref) with R's names ("ci.lb", "QMdf", ...) that also
answers the fields of the fit (`r.tau2`) and displays as R's print() does.
"""
function robust(x::RmaUni, cl=nothing; cluster=nothing, kw...)
    x = _uni_replace(x)                # the result holds elements of the fit: its own copies (uni_classes.jl)
    r = _robust_dict_call(x, _robust_cluster(cl, cluster); kw...)
    # R: .get.digits(digits, xdigits = x$digits, dmiss = missing(digits)): the digits of the fit, replaced by 'digits' if given
    xdig = _dig_nt(_fit_digits(x))
    xdig === nothing || (r["digits"] = Dict{String,Any}(String(k) => v for (k, v) in
        pairs(merge(_RDIGITS, xdig, something(_dig_nt(get(kw, :digits, nothing)), (;))))))
    # R: the robust.rma object is the rma.uni fit with the tests replaced, so every element of the fit is an element of the
    # result too (tau2, QE, k, yi, X, ...); the elements robust() computed keep their robust values. The fields that are the
    # port's own (the user's control list, the coefficient names) are not elements of R's object.
    for p in propertynames(x)
        p in (:user_control, :coefnames) && continue
        k = replace(String(p), "_" => ".")
        haskey(r, k) || (r[k] = getproperty(x, p))
    end
    # R: robust() keeps the digits of the fit and 'digits' replaces them. Done here for clubSandwich = TRUE only: print(), anova() and
    # predict() of these fits read r["digits"] (see _as_uni()).
    if r["robumethod"] == "clubSandwich"
        dg = merge(_RDIGITS, something(_dig_nt(_fit_digits(x)), (;)), something(_dig_nt(get(kw, :digits, nothing)), (;)))
        r["digits"] = RobustCore.get_digits(nothing, Dict{String,Any}(String(k) => v for (k, v) in pairs(dg)))
    end
    haskey(r, "b") || (r["b"] = copy(x.beta))
    return RobustRma(r, x)
end

# R: robust(x, cluster, ...): the cluster variable given by position or by keyword (not both)
function _robust_cluster(cl, cluster)
    cl !== nothing && cluster !== nothing && throw(ArgumentError("Specify the 'cluster' variable either by position or by keyword, not both."))
    return cl === nothing ? cluster : cl
end

"""
    robust(x::RmaMv, cluster; adjust=true, clubSandwich=false, digits=nothing, kw...) -> RmaMv

R's `robust.rma.mv()` with all options (see the RmaUni method). The returned RmaMv carries the robust
estimates in its usual fields and `robust = (n, tcl, vbest, robumethod, cluster, meat, wrapfit)`, where `wrapfit` is the
full Dict of R-named results (including `sandwiches` for clubSandwich=true).
"""
function robust(x::RmaMv, cl=nothing; cluster=nothing, kw...)
    r = _robust_dict_call(x, _robust_cluster(cl, cluster); kw...)
    p = length(x.beta)
    dd = r["ddf"]
    ddf = dd isa Number ? [float(dd)] : (length(dd) == p ? Float64.(dd) : fill(NaN, p))   # R: x$ddf <- dfs (one value unless clubSandwich)
    qd = r["QMdf"]
    QMdf = (isnan(qd[1]) ? x.m : Int(qd[1]), float(qd[2]))
    QMp = r["QMp"] === nothing ? missing : r["QMp"]
    tcl = Dict(n => c for (n, c) in zip(r["tcl"]["names"], r["tcl"]["counts"]))
    # R copies on assignment: the robust fit gets its own arrays
    base = NamedTuple(f => (v = getfield(x, f); v isa Union{AbstractArray,AbstractDict,NamedTuple} ? deepcopy(v) : v) for f in fieldnames(RmaMv))
    # R: robust() keeps the digits of the fit and 'digits' replaces them (.get.digits(digits, xdigits = x$digits, dmiss = FALSE)). The digits
    # are registered under the identity of `beta`, so the robust fit gets its own copy of `beta` (and of the recorded call) to leave x alone.
    dgiven = get(kw, :digits, nothing)
    xdig = _fit_digits(x)
    newdig = dgiven === nothing ? xdig : merge(something(_dig_nt(xdig), (;)), something(_dig_nt(dgiven), (;)))
    new = (beta=copy(x.beta), ddf=ddf, dfs=(dd isa Number ? float(dd) : Float64.(dd)), vb=r["vb"], se=r["se"], zval=r["zval"],
           pval=r["pval"], ci_lb=r["ci.lb"], ci_ub=r["ci.ub"], QM=r["QM"], QMdf=QMdf, QMp=QMp, test="t", s2w=1.0,
           robust=(n=r["n"], tcl=tcl, vbest=r["vbest"], robumethod=r["robumethod"], cluster=r["cluster"],
                   meat=r["meat"], wrapfit=r))
    # clubSandwich = TRUE: anova() and predict() rebuild the clubSandwich state from the original fit (its vb and s2w are replaced here)
    r["robumethod"] == "clubSandwich" && (new = merge(new, (robust=merge(new.robust, (csfit=deepcopy(RobustCore.fit_dict(x)),)),)))
    res = RmaMv(; merge(base, new)...)
    call0 = get(_FIT_CALLS, x.beta, nothing)
    call0 === nothing || (_FIT_CALLS[res.beta] = call0)
    _set_fit_digits!(res, newdig)
    return res
end
