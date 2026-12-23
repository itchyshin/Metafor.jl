# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of permutest.rma.ls() from the R package 'metafor' 5.3-4 (permutest.rma.ls.r; pinned commit
# 0031b3e). Original R code Copyright (C) Wolfgang Viechtbauer. The original is GPL (>= 2); this file is distributed with the package under GPL-2.0-only.

"""
    PermutestLs

`permutest_ls(x::RmaLs; exact, iter, btt, att, control, seed, skip_beta, skip_alpha, permci, tol)` returns a
`Dict{String,Any}` keyed by R's names (`pval`, `QMp`, `pval.alpha`, `QSp`, `exact.iter`, `Z.exact.iter`,
`QM.perm`, `zval.perm`, `beta.perm`, `QS.perm`, `zval.alpha.perm`, `alpha.perm`, ...). `exact="i"` returns
`[X.exact.iter, Z.exact.iter]`. Random draws use this version of R's generator (`seed=` reproduces R).
R quirk reproduced: with p2defn="px2" and stat="test", R compares with `x\$zval.alpha.[j]` (NULL), so
pval.alpha is NaN.
"""
module PermutestLs

using Logging
using ..Metafor
using ..Metafor: RmaLs, rma_uni, _set_btt, _perm_pvals, _perm_exact_int, _perm_iter_check, _each_uperm, _row_classes_sorted, _match_arg,
                     _nanmean_pred, RRngCore

export permutest_ls

"""
    PermFrame

R's `data.frame(beta.perm)` etc. in the value of `permutest.rma.ls()`: a matrix (one row per permutation, `AbstractMatrix{Float64}`, so every
matrix consumer keeps working) that also carries R's column names (`names(out\$alpha.perm) <- colnames(x\$Z)`). A column is reached by name as in
R's `out\$alpha.perm\$ablat`, i.e. `out["alpha.perm"].ablat` (a name with a dot is also found with `_`), or by position; `colnames(m)` gives the names.
"""
struct PermFrame <: AbstractMatrix{Float64}
    data::Matrix{Float64}
    names::Vector{String}
end
Base.size(m::PermFrame) = size(getfield(m, :data))
Base.getindex(m::PermFrame, i::Int, j::Int) = getfield(m, :data)[i, j]
Base.IndexStyle(::Type{PermFrame}) = IndexCartesian()
colnames(m::PermFrame) = getfield(m, :names)
Base.propertynames(m::PermFrame, private::Bool=false) = (Symbol.(colnames(m))..., (private ? (:data, :names) : ())...)
function Base.getproperty(m::PermFrame, s::Symbol)
    nm = colnames(m)
    j = findfirst(n -> Symbol(n) === s || Symbol(replace(n, "." => "_")) === s, nm)
    j !== nothing && return getfield(m, :data)[:, j]
    (s === :data || s === :names) && return getfield(m, s)
    throw(KeyError(String(s)))
end

_qm(v) = ismissing(v) ? NaN : float(v)

function _refit(x, yi, X, Z, intercept; btt=nothing, att=nothing, skiphes=false)
    kw = Dict{Symbol,Any}(:weights => x.weights, :intercept => intercept, :scale => Z, :link => x.link,
                          :method => x.method, :weighted => x.weighted, :test => x.test, :level => x.level,
                          :control => Metafor._fullcontrol(x), :skiphes => skiphes)
    X === nothing || (kw[:mods] = X)
    btt === nothing || (kw[:btt] = btt)
    att === nothing || (kw[:att] = att)
    any(x.alpha_fix) && (kw[:alpha] = [x.alpha_fix[j] ? x.alpha[j] : NaN for j in eachindex(x.alpha)])
    with_logger(NullLogger()) do
        rma_uni(yi, x.vi; kw...)
    end
end

_sorted(M) = M[sortperm(collect(eachrow(M)); alg=Base.Sort.DEFAULT_STABLE), :]
function _exact_iter(M)
    cls = _row_classes_sorted(M)
    cnt = [count(==(c), cls) for c in 1:maximum(cls)]
    r = factorial(big(size(M, 1)))
    for c in cnt; r = div(r, factorial(big(c))); end
    Float64(r)
end
function _each_perm_rows(f, M)
    Ms = _sorted(M)
    cls = _row_classes_sorted(Ms)
    cnt = [count(==(c), cls) for c in 1:maximum(cls)]
    rep = [findfirst(==(c), cls) for c in 1:maximum(cls)]
    _each_uperm(lab -> f(Ms[rep[lab], :]), cnt)
end

"""
    permutest_ls(x::RmaLs; exact=false, iter=1000, btt=nothing, att=nothing, control=nothing, seed=nothing,
                 skip_beta=false, skip_alpha=false, permci=false, tol=nothing, fixed=false,
                 progbar=false, digits=nothing)

Permutation test for a location-scale model. It gives permutation p-values for the location (beta)
coefficients and the scale (alpha) coefficients of a model fitted with the location-scale method, instead of relying on
normal or t approximations. Counterpart of R's `permutest()` for `rma.ls` objects.

# Arguments
- `x`: a fitted location-scale model (`RmaLs`).
- `exact`: `true` to enumerate all permutations (can be very slow for many studies); `false` (default) uses random permutations.
- `iter`: number of random permutations when `exact=false` (default 1000; must be at least 2).
- `btt`: indices of location coefficients for the omnibus test (default: all moderators).
- `att`: indices of scale coefficients for the omnibus test (default: all).
- `control`: optional settings, such as `comptol`, `alternative`, `p2defn` and `stat`.
- `seed`: random seed; this version of R's generator is used, so a seed reproduces R's draws.
- `skip_beta`, `skip_alpha`: skip the test for the location or the scale part (not both).
- `permci`: permutation confidence intervals are not available for location-scale models; `true` gives a warning.
- `tol`: tolerance for numerical comparisons of test statistics (overrides `control["comptol"]`).
- `fixed`, `progbar`, `digits`: accepted for compatibility with R's argument list; they have no effect in this version.

Returns a `Dict{String,Any}` keyed by R's element names (`pval`, `QMp`, `pval.alpha`, `QSp`, ...).
An intercept-only scale model cannot be tested (its scale part is skipped with a warning).

# Example
```julia
# made-up data: effect sizes, variances and moderators
yi = [0.10, 0.35, -0.20, 0.50, 0.28, 0.05, 0.40, 0.15, 0.22, 0.31]
vi = [0.04, 0.06, 0.03, 0.09, 0.05, 0.02, 0.08, 0.07, 0.05, 0.06]
x1 = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
x2 = [0.3, 0.9, 0.1, 0.7, 0.5, 0.2, 0.8, 0.4, 0.6, 0.0]
# location-scale model; a scale model with two or more columns is needed (R fails with one column)
fit = rma(yi, vi; mods = hcat(x1), scale = hcat(x1, x2))
res = permutest_ls(fit; iter = 500, seed = 1)
```
"""
function permutest_ls(x::RmaLs; exact=false, iter=1000, btt=nothing, att=nothing, control=nothing, seed=nothing,
                      skip_beta::Bool=false, skip_alpha::Bool=false, permci=false, tol=nothing, fixed::Bool=false,
                      progbar::Bool=false, digits=nothing)
    permci === true && @warn "Permutation-based CIs for location-scale models not currently available."
    iter = round(Int, iter)
    iter <= 1 && throw(ArgumentError("Argument 'iter' must be >= 2."))
    Zm0 = Matrix{Float64}(x.Z)
    Z_int_only = size(Zm0, 2) == 1 && all(==(1.0), Zm0)
    if Z_int_only
        skip_alpha = true
        @warn "Cannot carry out a permutation test for an intercept-only scale model."
    end
    skip_beta && skip_alpha && throw(ArgumentError("Must run permutation test for at least one part of the model."))
    con = Dict{String,Any}("comptol" => eps()^0.5, "alternative" => "two.sided", "p2defn" => "abs", "stat" => "test")
    if control !== nothing
        for (k, v) in pairs(control)
            ks = String(k)
            hits = [c for c in keys(con) if c == ks]
            isempty(hits) && (hits = [c for c in keys(con) if startswith(c, ks)])
            length(hits) == 1 && (con[hits[1]] = v)
        end
    end
    con["alternative"] = _match_arg(String(con["alternative"]), ["two.sided", "less", "greater"])
    con["p2defn"] = _match_arg(String(con["p2defn"]), ["abs", "px2"])
    con["stat"] = _match_arg(String(con["stat"]), ["test", "coef"])
    tol === nothing || (con["comptol"] = tol)
    comptol = con["comptol"]
    exact == "i" && (skip_beta = true; skip_alpha = true)
    coefnames0 = x.coefnames; alphanames0 = x.alphanames    # R: the refit below gets mods = x$X and scale = x$Z, whose column names are kept
    if btt !== nothing || att !== nothing
        bt = _set_btt(btt === nothing ? x.btt : btt, x.p, x.int_incl, x.coefnames)
        at = _set_btt(att === nothing ? x.att : att, x.q, x.Z_int_incl, x.alphanames)
        x = _refit(x, x.yi, x.X, Matrix{Float64}(x.Z), false; btt=bt, att=at)
    end
    yi = x.yi; k = x.k; p = x.p; q = x.q
    Xm = Matrix{Float64}(x.X); Zm = Matrix{Float64}(x.Z)
    X_exact_iter = x.int_only ? 2.0^k : _exact_iter(Xm)
    iexact = Any[X_exact_iter]
    draw_seed!() = (s0 = RRngCore.seed_draw(); RRngCore.set_seed(seed === nothing ? s0 : seed))
    out = Dict{String,Any}()
    bobs = x.beta; zobs = x.zval
    if !skip_beta
        X_exact = exact === true; X_iter = iter
        if X_exact || X_exact_iter <= X_iter
            X_exact = true; X_iter = _perm_exact_int(X_exact_iter, " of the location model")
        end
        X_exact || draw_seed!()
        nc = x.int_only ? 1 : p
        _perm_iter_check(X_iter)
        zp = fill(NaN, X_iter, nc); bp = fill(NaN, X_iter, nc); QMp_ = fill(NaN, X_iter)
        st!(i, r) = (bp[i, :] = r.beta; zp[i, :] = r.zval; QMp_[i] = _qm(r.QM); nothing)
        # R quirk: as.data.frame(X)[order(...),] drops a one-column X to a vector; X[perm,] then fails
        (!x.int_only && size(Xm, 2) == 1) && throw(ArgumentError("incorrect number of dimensions"))
        if x.int_only
            if X_exact
                for i in 1:X_iter
                    signs = [((i - 1) >> (j - 1)) & 1 == 0 ? 1.0 : -1.0 for j in 1:k]
                    r = try _refit(x, signs .* yi, nothing, Zm, true; btt=[1], skiphes=true) catch; continue end
                    st!(i, r)
                end
            else
                i = 1
                while i <= X_iter
                    signs = RRngCore.sample_replace([-1.0, 1.0], k)
                    r = try _refit(x, signs .* yi, nothing, Zm, true; btt=[1], skiphes=true) catch; continue end
                    st!(i, r); i += 1
                end
            end
        else
            if X_exact
                i = 0
                _each_perm_rows(Xm) do Xp
                    i += 1
                    r = try _refit(x, yi, Xp, Zm, false; btt=x.btt) catch; return end
                    st!(i, r)
                end
            else
                Xs = _sorted(Xm); i = 1
                while i <= X_iter
                    r = try _refit(x, yi, Xs[RRngCore.sample_perm(k) .+ 1, :], Zm, false; btt=x.btt) catch; continue end
                    st!(i, r); i += 1
                end
            end
        end
        if !X_exact
            bp[1, :] = bobs; zp[1, :] = zobs; QMp_[1] = _qm(x.QM)
        end
        out["pval"] = _perm_pvals(con["alternative"], con["p2defn"], con["stat"], comptol, zp, bp, zobs, bobs)
        out["QMp"] = _nanmean_pred(QMp_, e -> e >= _qm(x.QM) - comptol; obs=_qm(x.QM))
        # R: out$zval.perm <- data.frame(zval.perm); out$beta.perm <- data.frame(beta.perm); names(...) <- colnames(x$X)
        bnames = length(coefnames0) == nc ? coefnames0 : coefnames0[1:min(nc, length(coefnames0))]
        out["QM.perm"] = QMp_; out["zval.perm"] = PermFrame(zp, bnames); out["beta.perm"] = PermFrame(bp, bnames)
    else
        out["pval"] = x.pval; out["QMp"] = _qm(x.QMp); X_exact_iter = 0.0
        # R: beta.perm <- NA_real_ etc.; data.frame(NA_real_) is one NA cell whose column is named after the element
        out["QM.perm"] = NaN
        out["zval.perm"] = PermFrame(fill(NaN, 1, 1), ["zval.perm"]); out["beta.perm"] = PermFrame(fill(NaN, 1, 1), ["beta.perm"])
    end
    Z_exact_iter = Z_int_only ? NaN : _exact_iter(Zm)
    push!(iexact, Z_exact_iter)
    aobs = x.alpha; zaobs = x.zval_alpha
    if !skip_alpha
        Z_exact = exact === true; Z_iter = iter
        if Z_exact || Z_exact_iter <= Z_iter
            Z_exact = true; Z_iter = _perm_exact_int(Z_exact_iter, " of the scale model")
        end
        Z_exact || draw_seed!()
        # R quirk: a one-column Z loses its dimension in R's sorting step, so Z[perm,] fails
        size(Zm, 2) == 1 && throw(ArgumentError("incorrect number of dimensions"))
        _perm_iter_check(Z_iter)
        zap = fill(NaN, Z_iter, q); ap = fill(NaN, Z_iter, q); QSp_ = fill(NaN, Z_iter)
        sta!(i, r) = (ap[i, :] = r.alpha; zap[i, :] = r.zval_alpha; QSp_[i] = _qm(r.QS); nothing)
        if Z_exact
            i = 0
            _each_perm_rows(Zm) do Zp
                i += 1
                r = try _refit(x, yi, Xm, Zp, false; att=x.att) catch; return end
                sta!(i, r)
            end
        else
            Zs = _sorted(Zm); i = 1
            while i <= Z_iter
                r = try _refit(x, yi, Xm, Zs[RRngCore.sample_perm(k) .+ 1, :], false; att=x.att) catch; continue end
                sta!(i, r); i += 1
            end
        end
        if !Z_exact
            ap[1, :] = aobs; zap[1, :] = zaobs; QSp_[1] = _qm(x.QS)
        end
        if con["alternative"] == "two.sided" && con["p2defn"] == "px2" && con["stat"] == "test"
            pa = fill(NaN, q)          # R quirk: x$zval.alpha.[j] is NULL -> mean(logical(0)) = NaN
        else
            pa = _perm_pvals(con["alternative"], con["p2defn"], con["stat"], comptol, zap, ap, zaobs, aobs)
        end
        out["pval.alpha"] = [x.alpha_fix[j] ? NaN : pa[j] for j in 1:q]
        out["QSp"] = _nanmean_pred(QSp_, e -> e >= _qm(x.QS) - comptol; obs=_qm(x.QS))
        # R: names(out$zval.alpha.perm) <- names(out$alpha.perm) <- colnames(x$Z)
        anames = length(alphanames0) == q ? alphanames0 : alphanames0[1:min(q, length(alphanames0))]
        out["QS.perm"] = QSp_; out["zval.alpha.perm"] = PermFrame(zap, anames); out["alpha.perm"] = PermFrame(ap, anames)
    else
        out["pval.alpha"] = x.pval_alpha; out["QSp"] = NaN; Z_exact_iter = 0.0
        out["QS.perm"] = NaN
        out["zval.alpha.perm"] = PermFrame(fill(NaN, 1, 1), ["zval.alpha.perm"]); out["alpha.perm"] = PermFrame(fill(NaN, 1, 1), ["alpha.perm"])
    end
    exact == "i" && return Float64.(iexact)
    out["exact.iter"] = X_exact_iter; out["Z.exact.iter"] = Z_exact_iter
    out["skip.beta"] = skip_beta; out["skip.alpha"] = skip_alpha
    out["QM"] = _qm(x.QM); out["QS"] = _qm(x.QS); out["zval"] = x.zval; out["beta"] = x.beta
    # the remaining elements R copies from the fit (permutest.rma.ls returns them next to the permutation results)
    out["QMdf"] = x.QMdf; out["QSdf"] = x.QSdf
    out["se"] = x.se; out["ci.lb"] = x.ci_lb; out["ci.ub"] = x.ci_ub
    out["alpha"] = x.alpha; out["se.alpha"] = x.se_alpha; out["zval.alpha"] = x.zval_alpha
    out["ci.lb.alpha"] = x.ci_lb_alpha; out["ci.ub.alpha"] = x.ci_ub_alpha
    out["k"] = x.k; out["p"] = x.p; out["q"] = x.q; out["btt"] = x.btt; out["att"] = x.att
    out["m"] = x.m; out["m.alpha"] = x.m_alpha; out["test"] = x.test; out["dfs"] = x.dfs; out["ddf"] = x.ddf
    out["ddf.alpha"] = x.ddf_alpha; out["int.only"] = x.int_only; out["int.incl"] = x.int_incl
    out["Z.int.only"] = Z_int_only; out["Z.int.incl"] = x.Z_int_incl; out["permci"] = false
    out["alternative"] = con["alternative"]; out["p2defn"] = con["p2defn"]; out["stat"] = con["stat"]
    out["coefnames"] = coefnames0; out["alpha.names"] = alphanames0       # R: rownames of beta and alpha, used for the plot titles
    out["class"] = ["permutest.rma.ls", "permutest.rma.uni"]      # R: class(x), so plot_permutest() accepts the result
    for (key, v) in out                                             # R copies on assignment: no array of the fit is shared
        v isa Array && (out[key] = copy(v))     # the PermFrames are new
    end
    out
end

end # module
