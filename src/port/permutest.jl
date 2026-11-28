# SPDX-License-Identifier: GPL-2.0-or-later
#
# Slice S7: permutest() for rma.uni models.
# Ported from metafor R/permutest.rma.uni.r and R/misc.func.hidden.permutest.r (5.3-4, pinned
# commit 0031b3e), Copyright (C) Wolfgang Viechtbauer. See PROVENANCE-S4S7.md.
#
# The exact test (all 2^k sign flips for intercept-only models; all distinct row permutations of
# the model matrix otherwise) follows R's algorithm and gives R's p-values. The random-draw test
# draws from `rng` (an AbstractRNG); R's Mersenne-Twister stream under set.seed() is NOT
# reproduced (documented gap), so it only agrees with R up to Monte Carlo error.

using Random: AbstractRNG, default_rng, randperm, MersenneTwister
# W4: port of R's own generator (set.seed / runif / sample, "Rejection" sampling), so seed= reproduces R
include("w4_rrng.jl")
using .W4RRNG: W4RRNG

"""
    PermutestRmaUni

Result of [`permutest`](@ref). Fields follow R's `permutest.rma.uni` object (`.` -> `_`): `pval`
(vector, length `p`), `QMdf`, `QMp`, `beta`, `se`, `zval`, `ci_lb`, `ci_ub`, `QM`, `k`, `p`, `btt`,
`m`, `test`, `dfs`, `int_only`, `int_incl`, `exact_iter`, `exact` (whether the exact test was run),
`permci`, `alternative`, `p2defn`, `stat`, `QM_perm`, `zval_perm`, `beta_perm` (matrices,
`iter x p`; NaN where a permuted fit failed).
"""
struct PermutestRmaUni
    pval::Vector{Float64}
    QMdf::Tuple{Int,Union{Missing,Int}}
    QMp::Float64
    beta::Vector{Float64}
    se::Vector{Float64}
    zval::Vector{Float64}
    ci_lb::Vector{Float64}
    ci_ub::Vector{Float64}
    QM::Union{Missing,Float64}
    k::Int
    p::Int
    btt::Vector{Int}
    m::Int
    test::String
    dfs::Union{Missing,Int}
    int_only::Bool
    int_incl::Bool
    exact_iter::Float64
    exact::Bool
    permci::Bool
    alternative::String
    p2defn::String
    stat::String
    QM_perm::Vector{Float64}
    zval_perm::Matrix{Float64}
    beta_perm::Matrix{Float64}
    coefnames::Vector{String}
end

function Base.show(io::IO, x::PermutestRmaUni)
    print(io, "PermutestRmaUni(", x.exact ? "exact" : "random", ", iter=", size(x.zval_perm, 1),
          ", pval=", round.(x.pval; digits=6), ", QMp=", round(x.QMp; digits=6), ")")
end

# refit as R does inside permutest: .do.call(rma.uni, list(yi, vi, weights, mods, intercept, method,
# weighted, test, level, btt, tau2=ifelse(x$tau2.fix, x$tau2, NA), control=x$control, skipr2=TRUE))
function _perm_refit(x::RmaUni, yi, mods, intercept::Bool, btt; level=x.level)
    with_logger(NullLogger()) do
        rma_uni(yi, x.vi; weights=x.weights, mods=mods, intercept=intercept, method=x.method,
                weighted=x.weighted, test=x.test, level=level, btt=btt,
                tau2=(x.tau2_fix ? x.tau2 : nothing), control=x.control, skipr2=true)
    end
end

# all distinct permutations of the multiset with class counts `cnt` (R: .genuperms); calls f(perm)
# with the vector of class labels (1-based) of each position
function _each_uperm(f, cnt::Vector{Int})
    n = sum(cnt)
    cur = Vector{Int}(undef, n)
    function rec(pos)
        if pos > n
            f(cur)
            return
        end
        for c in eachindex(cnt)
            if cnt[c] > 0
                cnt[c] -= 1
                cur[pos] = c
                rec(pos + 1)
                cnt[c] += 1
            end
        end
    end
    rec(1)
end

function _perm_exact_iter(x::RmaUni)
    x.int_only && return 2.0^x.k
    classes = _row_classes(x.X)
    cnt = [count(==(c), classes) for c in 1:maximum(classes)]
    num = factorial(big(x.k))
    for c in cnt
        num = div(num, factorial(big(c)))
    end
    return Float64(num)
end

# class label (1..nclasses) of each row of X; identical rows share a label
function _row_classes(X::AbstractMatrix)
    seen = Dict{Vector{Float64},Int}()
    lab = Vector{Int}(undef, size(X, 1))
    for i in axes(X, 1)
        lab[i] = get!(seen, Float64.(X[i, :]), length(seen) + 1)
    end
    lab
end

# W4: class labels = rank of the row among the sorted distinct rows (R: X sorted by do.call(order, ...))
function _row_classes_sorted(X::AbstractMatrix)
    rows = [Float64.(X[i, :]) for i in axes(X, 1)]
    u = sort(unique(rows))
    [findfirst(==(r), u) for r in rows]
end

_isna(v) = ismissing(v) || isnan(v)
# mean(pred(v), na.rm=TRUE) as in R (comparisons with NA are NA and dropped)
function _nanmean_pred(v::AbstractVector, pred)
    s = 0; n = 0
    for e in v
        isnan(e) && continue
        n += 1
        pred(e) && (s += 1)
    end
    n == 0 ? NaN : s / n
end
function _nanmedian(v)
    w = filter(!isnan, v)
    isempty(w) ? NaN : _median(w)
end
_median(w) = (s = sort(w); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)

# the p-value block shared by the intercept-only and meta-regression branches
function _perm_pvals(alt, p2, stat, comptol, zperm, bperm, zobs, bobs)
    perm = stat == "test" ? zperm : bperm
    obs = stat == "test" ? zobs : bobs
    p = size(perm, 2)
    out = fill(NaN, p)
    for j in 1:p
        v = view(perm, :, j); o = obs[j]
        if alt == "two.sided"
            if p2 == "abs"
                out[j] = _nanmean_pred(v, e -> abs(e) >= abs(o) - comptol)
            elseif o > _nanmedian(v)
                out[j] = 2 * _nanmean_pred(v, e -> e >= o - comptol)
            else
                out[j] = 2 * _nanmean_pred(v, e -> e <= o + comptol)
            end
        elseif alt == "less"
            out[j] = _nanmean_pred(v, e -> e <= o + comptol)
        else
            out[j] = _nanmean_pred(v, e -> e >= o - comptol)
        end
    end
    out[out .> 1] .= 1.0
    out
end

# R's pmatch() against the control defaults (exact or unique partial match)
function _pmatch_control!(con::Dict{String,Any}, control)
    control === nothing && return con
    for (k, v) in pairs(control)
        ks = replace(String(k), "." => "_")
        hits = [c for c in keys(con) if c == ks]
        isempty(hits) && (hits = [c for c in keys(con) if startswith(c, ks)])
        length(hits) == 1 && (con[hits[1]] = v)
    end
    con
end

"""
    permutest(x::RmaUni; exact=false, iter=1000, btt=nothing, permci=false, control=nothing,
              rng=default_rng(), seed=nothing, tol=nothing, fixed=false) -> PermutestRmaUni

Port of R's `permutest.rma.uni()`. With `exact=true` (or when the number of exact permutations is
at most `iter`) all permutations are enumerated and the result equals R's. Otherwise `iter` random
permutations are drawn from `rng` (or from `MersenneTwister(seed)` when `seed` is given); R's own
random stream is not reproduced. `exact="i"` returns the number of iterations an exact test needs.
`permci=true` (or a vector of coefficient numbers) searches for permutation-based confidence
intervals with the same `uniroot` as R. `control` takes R's names (`comptol`, `tol`, `maxiter`,
`alternative`, `p2defn`, `stat`, `cialt`, `distfac`; `extendInt` only `"no"`). Progress bars are not
implemented.
"""
function permutest(x::RmaUni; exact=false, iter=1000, btt=nothing, permci=false, control=nothing,
                   rng::Union{Nothing,AbstractRNG}=nothing, seed=nothing, tol=nothing, fixed::Bool=false,
                   progbar::Bool=false, digits=nothing, kwargs...)
    # W4: other keywords = R's `...` (R .chkdots() warning)
    if !isempty(kwargs)
        nm = [String(a) for a in keys(kwargs)]
        @warn "Extra argument" * (length(nm) > 1 ? "s " : " ") * "(" * join(["'$a'" for a in nm], ", ") * ") disregarded."
    end
    iter = round(Int, iter)
    iter <= 1 && throw(ArgumentError("Argument 'iter' must be >= 2."))
    if btt !== nothing
        bt = _set_btt(btt, x.p, x.int_incl, x.coefnames)
        x = _perm_refit(x, x.yi, x.X, false, bt)
    end
    X_exact_iter = _perm_exact_iter(x)
    exact == "i" && return X_exact_iter == floor(X_exact_iter) && X_exact_iter < 2^53 ? Int(X_exact_iter) : X_exact_iter
    X_exact = exact === true
    X_iter = iter
    if X_exact || X_exact_iter <= X_iter
        X_exact = true
        X_iter = isfinite(X_exact_iter) ? Int(X_exact_iter) : throw(ArgumentError("Too many iterations required for an exact permutation test."))
    end
    X_iter == Inf && throw(ArgumentError("Too many iterations required for an exact permutation test."))
    # W4: random draws come from the port of R's generator unless an AbstractRNG is passed as `rng`
    # (the earlier non-R path). As in R, a seed is drawn first (as.integer(runif(1)*2e9)) and used when
    # `seed` is not given.
    use_jl = rng !== nothing
    if !X_exact && !use_jl
        s0 = W4RRNG.seed_draw()
        W4RRNG.set_seed(seed === nothing ? s0 : seed)
    end

    con = Dict{String,Any}("comptol" => eps()^0.5, "tol" => eps()^0.25, "maxiter" => 100,
                           "alternative" => "two.sided", "p2defn" => "abs", "stat" => "test",
                           "cialt" => "one.sided", "distfac" => 1, "extendInt" => "no")
    _pmatch_control!(con, control)
    con["alternative"] = _match_arg(String(con["alternative"]), ["two.sided", "less", "greater"])   # W4: R match.arg
    con["p2defn"] = _match_arg(String(con["p2defn"]), ["abs", "px2"])
    con["stat"] = _match_arg(String(con["stat"]), ["test", "coef"])
    tol === nothing || (con["comptol"] = tol)
    con["extendInt"] == "no" || throw(NotImplementedInPort("uniroot(extendInt=) is not ported for permci."))

    k, p = x.k, x.p
    yi = x.yi
    zobs = x.zval; bobs = x.beta
    QMobs = x.QM
    np = x.int_only ? 1 : p
    zperm = fill(NaN, X_iter, np); bperm = fill(NaN, X_iter, np); QMperm = fill(NaN, X_iter)
    store!(i, res) = (bperm[i, :] = res.beta; zperm[i, :] = res.zval; QMperm[i] = _na2nan(res.QM); nothing)

    if x.int_only
        if X_exact
            for i in 1:X_iter                        # expand.grid(c(1,-1), ...): first factor varies fastest
                signs = [((i - 1) >> (j - 1)) & 1 == 0 ? 1.0 : -1.0 for j in 1:k]
                res = try _perm_refit(x, signs .* yi, nothing, true, [1]) catch; continue end
                store!(i, res)
            end
        else
            i = 1
            while i <= X_iter
                signs = use_jl ? rand(rng, (-1.0, 1.0), k) : W4RRNG.sample_replace([-1.0, 1.0], k)
                res = try _perm_refit(x, signs .* yi, nothing, true, [1]) catch; continue end
                store!(i, res); i += 1
            end
        end
    else
        Xm = x.X
        if X_exact
            cls = _row_classes_sorted(Xm)       # W4: labels in R's order (sorted rows), so zval_perm rows follow R
            cnt = [count(==(c), cls) for c in 1:maximum(cls)]
            rep = [findfirst(==(c), cls) for c in 1:maximum(cls)]
            i = 0
            _each_uperm(cnt) do lab
                i += 1
                res = try _perm_refit(x, yi, Xm[rep[lab], :], false, x.btt) catch; return end
                store!(i, res)
            end
        else
            # R: X sorted by its columns (do.call(order, ...)), then X[sample(x$k),]
            Xs = Xm[sortperm(collect(eachrow(Xm)); alg=Base.Sort.DEFAULT_STABLE), :]
            i = 1
            while i <= X_iter
                perm = use_jl ? randperm(rng, k) : W4RRNG.sample_perm(k) .+ 1
                res = try _perm_refit(x, yi, Xs[perm, :], false, x.btt) catch; continue end
                store!(i, res); i += 1
            end
        end
    end
    if !X_exact                                      # first random permutation = observed data
        bperm[1, :] = bobs; zperm[1, :] = zobs; QMperm[1] = _na2nan(QMobs)
    end
    comptol = con["comptol"]
    pval = _perm_pvals(con["alternative"], con["p2defn"], con["stat"], comptol, zperm, bperm, zobs, bobs)
    QMp = _nanmean_pred(QMperm, e -> e >= QMobs - comptol)

    ci_lb = copy(x.ci_lb); ci_ub = copy(x.ci_ub)
    permci_out = false
    if permci === true || (permci isa AbstractVector{<:Real}) || (permci isa Real && !(permci isa Bool))
        level = _level(x.level)
        if 1 / X_iter > level / (con["cialt"] == "one.sided" ? 1 : 2)
            @warn "Cannot obtain $(_rnum(100 * (1 - x.level)))% permutation-based CI; number of permutations ($X_iter) too low."   # W4: R number format
        else
            if permci === true
                coefs = collect(1:p)
            else
                coefs = unique(round.(Int, permci isa Real ? [permci] : permci))
                (any(>(p), coefs) || any(<(1), coefs)) && throw(ArgumentError("Non-existent coefficients specified via 'permci'."))
            end
            permci_out = true
            ci_lb = fill(NaN, p); ci_ub = fill(NaN, p)
            obs_lb = x.ci_lb; obs_ub = x.ci_ub
            for j in coefs
                con["alternative"] = con["cialt"] == "one.sided" ? "greater" : "two.sided"
                ci_lb[j] = try
                    _uniroot_froot(v -> _permci(v, x, j, X_exact, X_iter, level, con, rng),
                             obs_lb[j] - con["distfac"] * (bobs[j] - obs_lb[j]), bobs[j];
                             tol=con["tol"], maxiter=con["maxiter"])
                catch
                    NaN
                end
                con["alternative"] = con["cialt"] == "one.sided" ? "less" : "two.sided"
                ci_ub[j] = try
                    _uniroot_froot(v -> _permci(v, x, j, X_exact, X_iter, level, con, rng),
                             bobs[j], obs_ub[j] + con["distfac"] * (obs_ub[j] - bobs[j]);
                             tol=con["tol"], maxiter=con["maxiter"])
                catch
                    NaN
                end
            end
        end
    end
    PermutestRmaUni(pval, x.QMdf, QMp, x.beta, x.se, x.zval, ci_lb, ci_ub, x.QM, x.k, x.p, x.btt, x.m,
                    x.test, x.dfs, x.int_only, x.int_incl, X_exact_iter, X_exact, permci_out,
                    con["alternative"], con["p2defn"], con["stat"], QMperm, zperm, bperm, x.coefnames)
end

_na2nan(v) = ismissing(v) ? NaN : float(v)

# W4: R's uniroot() also evaluates f at the root (f.root = f(root)); with the random permutation test every
# evaluation draws from R's RNG stream, so the extra call is needed to keep the stream in step with R
function _uniroot_froot(f, lower, upper; kw...)
    r = _uniroot(f, lower, upper; kw...)
    f(r)
    r
end

# R: .permci(); objective whose root is the permutation-based CI bound
function _permci(val, obj::RmaUni, j, exact, iter, level, con, rng)
    # R does not pass `level` here (rma.uni default); p-values do not depend on it
    res = _perm_refit(obj, obj.yi .- val .* obj.X[:, j], obj.X, false, nothing; level=95)
    pv = permutest(res; exact=exact, iter=iter, control=con, rng=rng).pval[j]
    diff = pv - level / (con["alternative"] == "two.sided" ? 1 : 2)
    diff < 0 ? diff * 10 : diff
end
