# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S2: methods for rma_uni objects: predict, confint, anova, fitstats, logLik, leave1out,
# blup, ranef, rstandard, rstudent, hatvalues, cooks_distance, influence, weights.
# Translated from metafor R/predict.rma.r, confint.rma.uni.r, anova.rma.r, fitstats.rma.r,
# leave1out.rma.uni.r, blup.rma.uni.r, ranef.rma.uni.r, rstandard.rma.uni.r, hatvalues.rma.uni.r,
# influence.rma.uni.r, weights.rma.uni.r (5.3-4), Copyright (C) Wolfgang Viechtbauer.
#
# These are generic functions of this module (not extensions of StatsBase), so that loading the
# this package next to StatsBase/Statistics does not cause method pirating.

const UniLike = Union{RmaUni,RmaLs}

for f in (:predict, :confint, :anova, :fitstats, :logLik, :leave1out, :blup, :ranef, :rstandard,
          :rstudent, :hatvalues, :cooks_distance, :influence, :weights, :coef, :vcov, :fitted, :residuals, :deviance,
          :AIC, :BIC, :nobs, :df_residual, :dfbetas)
    @eval function $f end
end

_psort(a, b) = (isnan(a) || isnan(b)) ? (a, b) : (min(a, b), max(a, b))
_sortpairs(lb, ub) = (r = _psort.(lb, ub); (first.(r), last.(r)))

function _crit(x, alpha, ddf)
    x.test in ("knha", "adhoc", "t") ? (ddf > 0 ? _qt_upper(alpha / 2, ddf) : NaN) : _qnorm_upper(alpha / 2)
end

# ---------------------------------------------------------------- predict

# side tables with the further R list elements of predict() / leave1out() results (read by getproperty, see print_s5.jl)
# Keyed by object IDENTITY (`===`), not by content: a WeakKeyDict hashes its keys by value, so two results with equal
# numbers would share (and overwrite) each other's entries. Keys are held weakly; dead entries are pruned on insert.
struct _IdWeakStore{V}
    d::Dict{UInt,Tuple{WeakRef,V}}
    lock::ReentrantLock
    nextprune::Base.RefValue{Int}
end
_IdWeakStore{V}() where {V} = _IdWeakStore{V}(Dict{UInt,Tuple{WeakRef,V}}(), ReentrantLock(), Ref(64))
function Base.setindex!(s::_IdWeakStore{V}, v, key) where {V}
    lock(s.lock) do
        if length(s.d) >= s.nextprune[]          # amortised: prune dead keys when the table has doubled
            filter!(kv -> kv[2][1].value !== nothing, s.d)
            s.nextprune[] = max(64, 2 * length(s.d))
        end
        s.d[objectid(key)] = (WeakRef(key), convert(V, v))
    end
    return v
end
function Base.get(s::_IdWeakStore, key, default)
    lock(s.lock) do
        e = get(s.d, objectid(key), nothing)
        (e === nothing || e[1].value !== key) ? default : e[2]
    end
end
Base.haskey(s::_IdWeakStore, key) = get(s, key, s) !== s

const _PRED_EXTRA = _IdWeakStore{NamedTuple}()
const _L1O_EXTRA = _IdWeakStore{NamedTuple}()

# R: .chkddd / predtype handling (quirk kept: any prefix of "default", "simple", "riley" is accepted but only the exact word acts)
function _predtype(pi_type, predtype)
    pt = predtype === nothing ? (pi_type === nothing ? "default" : lowercase(String(pi_type))) : lowercase(String(predtype))
    spec = nothing
    if any(startswith(w, pt) for w in ("default", "simple", "riley")) || occursin(r"^t[0-9]*$", pt)
        if occursin(r"^t[0-9]+$", pt)
            spec = parse(Float64, pt[2:end]); pt = "tdf"
        end
    else
        throw(ArgumentError("Unknown option specified for the 'predtype' argument."))
    end
    return pt, spec
end

_TARGS_FUNS = ()
function _istargsfun(f)
    f isa Function || return false
    return f in (transf_exp_int, transf_ilogit_int, transf_iprobit_int, transf_ztor_int, transf_iarcsin_int, transf_iahw_int,
                 transf_iabt_int, transf_dtocles_int, transf_exp_mode, transf_ilogit_mode, transf_iprobit_mode, transf_ztor_mode,
                 transf_iarcsin_mode, transf_iahw_mode, transf_iabt_mode)
end
# R: transf(z, targs). A built-in transformation takes 'targs' as a keyword, a user function as its second argument
_targscall(f, z, targs) = applicable(f, z, targs) ? f(z, targs) : f(z; targs=targs)
_takestargs(f, targs) = applicable(f, 1.0, targs) || applicable(f, 1.0; targs=targs)
function _apptransf(f, v, targs)
    # R: sapply(v, transf); a transformation that answers a one-element vector (the transf_*_int family) gives a number, a failed integral NA
    one(r) = (r isa AbstractVector && length(r) == 1) ? (ismissing(r[1]) ? NaN : r[1]) : r
    [isnan(z) ? NaN : one(targs === nothing ? f(z) : _targscall(f, z, targs)) for z in v]
end

# newmods / newscale -> design matrix (R predict.rma / predict.rma.ls)
function _newdesign(nm, p, int_incl, int_only, intercept, int_spec, what, ls)
    if nm isa AbstractString || (nm isa AbstractArray && !isempty(nm) && all(v -> v isa AbstractString, nm))
        throw(ArgumentError("Argument '$what' should only contain numeric variables."))     # R: a character vector or matrix
    end
    if !(nm isa AbstractVector || nm isa AbstractMatrix || nm isa Number)
        cls = nm isa Tuple ? "list" : nm isa DataFrames.AbstractDataFrame ? "data.frame" : string(typeof(nm))     # R: class(newmods)[1]
        throw(ArgumentError("Argument '$what' should be a vector or matrix, but is of class '$cls'."))
    end
    nm isa Number && (nm = [nm])
    ncol_ = nm isa AbstractMatrix ? size(nm, 2) : 1
    single = ncol_ == 1 && ((!int_incl && p == 1) || (int_incl && p == 2))
    if single
        k_new = length(nm); X = reshape(Float64.(vec(nm)), :, 1)
    elseif nm isa AbstractVector || size(nm, 1) == 1
        k_new = 1; X = reshape(Float64.(vec(permutedims(nm isa AbstractVector ? reshape(nm, :, 1) : nm))), 1, :)
    else
        k_new = size(nm, 1); X = Float64.(nm)
    end
    if !single && size(X, 2) == p
        int_spec && @warn "Arguments 'intercept' ignored when '$what' includes 'p' columns."
    else
        addint = ls ? (int_incl && !(int_only && size(X, 2) == 1 && size(X, 1) == 1 && X[1, 1] == 1)) : int_incl
        if addint
            X = hcat(fill(intercept ? 1.0 : 0.0, size(X, 1)), X)
        end
    end
    return X, k_new
end

# R: predict.rma() matches the names of 'newmods' to the model terms, in any order and with shortened names: a name
# matches a term when the term can be made from it by insertions only (adist() with infinite costs for substitutions
# and deletions), and the term with the fewest insertions wins. A named 'newmods' is a NamedTuple, a Dict or a vector
# of pairs here (`(year=1970, ablat=30)`, `["year" => 1970, "ablat" => 30]`); a value may be a vector (several rows).
# With one moderator R reads the names as row labels (rnames), so the values are used as they are. When one name is
# empty, R does not match by name (all(colnames(X.new) != "") fails) and reads the values by position.
_newmods_isnamed(nm) = nm isa NamedTuple || nm isa AbstractDict || (nm isa AbstractVector && !isempty(nm) && all(v -> v isa Pair, nm))
function _newmods_subseq(a::AbstractString, b::AbstractString)
    ca = collect(a); i = 1
    for c in b
        i <= length(ca) && ca[i] == c && (i += 1)
    end
    return i > length(ca)
end
function _newmods_named(nm, coefnames, p, int_incl)
    prs = nm isa NamedTuple ? [String(k) => v for (k, v) in pairs(nm)] : [String(first(q)) => last(q) for q in (nm isa AbstractDict ? collect(pairs(nm)) : nm)]
    nms = first.(prs); vals = last.(prs)
    all(v -> v isa Real || (v isa AbstractVector && all(z -> z isa Real, v)), vals) ||
        throw(ArgumentError("Argument 'newmods' should only contain numeric variables."))
    if all(v -> v isa Number, vals) && ((!int_incl && p == 1) || (int_incl && p == 2))
        return Float64[v for v in vals], String.(nms)
    end
    nr = maximum(v isa Number ? 1 : length(v) for v in vals)
    all(v -> v isa Number || length(v) == nr, vals) || throw(ArgumentError("The variables in 'newmods' are not of the same length."))
    X = reduce(hcat, [v isa Number ? fill(Float64(v), nr) : Float64.(collect(v)) for v in vals])
    X = reshape(X, nr, length(vals))
    any(isempty, nms) && return (nr == 1 ? vec(X) : X), nothing
    cm = int_incl ? coefnames[2:end] : coefnames
    pos = Int[]
    for nmj in nms
        d = [_newmods_subseq(nmj, c) ? float(length(c) - length(nmj)) : Inf for c in cm]
        all(isinf, d) && throw(ArgumentError("Could not find variable '$nmj' in the model."))
        w = findall(==(minimum(d)), d)
        length(w) > 1 && throw(ArgumentError("Could not match up variable '$nmj' uniquely to a variable in the model."))
        push!(pos, w[1])
    end
    dup = [j for j in eachindex(pos) if pos[j] in pos[1:j-1]]
    isempty(dup) || throw(ArgumentError("Found multiple matches for the same variable name ($(join(unique(nms[dup]), ", ")))."))
    if length(pos) != length(cm)
        nomatch = cm[setdiff(1:length(cm), pos)]
        length(nomatch) > 3 && throw(ArgumentError("Argument 'newmods' does not specify values for these variables: $(join(nomatch[1:3], ", ")), ..."))
        length(nomatch) > 1 && throw(ArgumentError("Argument 'newmods' does not specify values for these variables: $(join(nomatch, ", "))"))
        throw(ArgumentError("Argument 'newmods' does not specify values for this variable: $(nomatch[1])"))
    end
    return X[:, sortperm(pos)], nothing
end

# R: identical(newmods, 1) / identical(newscale, 1): the number 1 or a numeric vector holding just 1 (not a matrix)
_is_one(v) = (v isa Real && v == 1) || (v isa AbstractVector{<:Real} && length(v) == 1 && v[1] == 1)

"""
    predict(x::Rma; newmods, intercept, level, adjust=false, transf, targs, vcov=false, addx=false, newscale, addz=false, prob,
            digits, pi_type, predtype, newvi, hetvar, na_action="na.omit") -> PredictRma

Predicted values with confidence and prediction intervals (R: `predict.rma`, `predict.rma.ls`). Fields (`.` as `_`):
`pred, se, ci_lb, ci_ub, pi_lb, pi_ub, cr_lb, cr_ub, slab, method, test, transf, pred_type, ddf, pi_dist, pi_ddf, pi_se`
(and `X`, `Z`, `prob` on request). With `vcov=true` (and no `transf`) a list `(pred, vcov)` is returned.
`newvi` adds sampling variances to the prediction interval and `hetvar` (a number or a numeric vector) replaces the
heterogeneity variance in it. For an `rma_mv` fit see `predict(x::RmaMv)`, which also takes `tau2_levels` and
`gamma2_levels`.
"""
function predict(x::Rma; newmods=nothing, intercept=nothing, level=nothing, adjust=false, transf=nothing, targs=nothing,
                 vcov::Bool=false, addx::Bool=false, newscale=nothing, addz::Bool=false, prob=nothing, digits=nothing,
                 pi_type=nothing, predtype=nothing, newvi=nothing, na_action=nothing, verbose=false, _cs=_cs_ctx(x), kwargs...)
    ls = x isa RmaLs
    tst = _cs === nothing ? x.test : _cs_test(_cs)     # R: for a clubSandwich fit predict.rma sets x$test from x$coef_test
    # `na_action` stands for R's options(na.action), which predict.rma and predict.rma.ls both read ("na.omit" unless given here)
    na = _naact(na_action === nothing ? "na.omit" : na_action)
    # R: a non-numeric 'hetvar' stops; a numeric one replaces tau^2 in the prediction interval (predict.rma.ls has no
    # 'hetvar' argument, so there it is one of the disregarded extra arguments)
    hetvar = get(kwargs, :hetvar, nothing)
    if hetvar !== nothing && !ls
        (hetvar isa Real || (hetvar isa AbstractArray && eltype(hetvar) <: Real)) ||
            throw(ArgumentError("Argument 'hetvar' must be a numeric vector."))
    else
        hetvar = nothing
    end
    # R: what predict.rma / predict.rma.ls has no use for falls into '...' and is warned about (.chkdots). predict.rma takes
    # hetvar, tau2.levels and gamma2.levels (the last two are for rma.mv fits) but not newscale or addz; predict.rma.ls takes
    # newscale and addz but not verbose, hetvar, tau2.levels or gamma2.levels.
    ex = String[]
    if ls
        verbose === false || push!(ex, "verbose")
        append!(ex, [replace(string(k), "_" => ".") for k in keys(kwargs)])
    else
        newscale === nothing || push!(ex, "newscale")
        addz && push!(ex, "addz")
        append!(ex, [replace(string(k), "_" => ".") for k in keys(kwargs) if !(k in (:hetvar, :tau2_levels, :gamma2_levels))])
    end
    _warn_extra(ex)
    adjust isa Bool || throw(ArgumentError("Argument 'adjust' must be a logical."))
    alpha = _level(level === nothing ? x.level : level)     # R: .level() on the stored value as well
    transf === false && (transf = nothing)
    (targs === nothing && _istargsfun(transf) && !ls) && (targs = (tau2=x.tau2,))
    (targs === nothing && _istargsfun(transf) && ls) && (targs = nothing)
    ptype, spec_ddf = _predtype(pi_type, predtype)
    int_spec = intercept !== nothing
    icpt = intercept === nothing ? x.intercept : intercept
    if newmods !== nothing && x.int_only && !(ls && _is_one(newmods))
        throw(ArgumentError("Cannot specify new moderator values for models without moderators."))
    end
    if ls && newscale !== nothing && x.Z_int_incl && x.q == 1 && !_is_one(newscale)
        throw(ArgumentError("Cannot specify new scale values for models without scale variables."))
    end
    local X_new::Matrix{Float64}, Z_new::Matrix{Float64}
    k_new = 0; tau2_f = nothing
    pred_mui = true
    rnames = nothing                                   # R: names of a one-moderator 'newmods', used as row labels
    if newmods !== nothing
        _newmods_isnamed(newmods) && ((newmods, rnames) = _newmods_named(newmods, x.coefnames, x.p, x.int_incl))
        X_new, k_new = _newdesign(newmods, x.p, x.int_incl, x.int_only, icpt, int_spec, "newmods", ls)
        size(X_new, 2) == x.p || throw(ArgumentError("Dimensions of 'newmods' ($(size(X_new, 2))) do not the match dimensions of the model ($(x.p))."))
    end
    if ls && newscale !== nothing
        zicpt = (newmods !== nothing || intercept === nothing) ? true : intercept
        Z_new, Zk = _newdesign(newscale, x.q, x.Z_int_incl, x.Z_int_incl && x.q == 1, zicpt, int_spec, "newscale", true)
        if x.Z_int_incl && newmods !== nothing && !(size(Z_new, 2) == x.q)
            # R: with newmods the scale intercept is always 1 (handled by recomputation below)
        end
        size(Z_new, 2) == x.q || throw(ArgumentError("Dimensions of 'newscale' ($(size(Z_new, 2))) do not match the dimensions of the scale model ($(x.q))."))
    end
    if newmods === nothing
        if ls && newscale !== nothing
            k_new = Zk; addx = false; pred_mui = false
        elseif x.int_only
            k_new = 1; X_new = ones(1, 1)
        else
            k_new = x.k_f; X_new = x.X_f
        end
        if ls && newscale === nothing
            k_new = x.k_f; X_new = x.X_f; Z_new = x.Z_f
            tau2_f = x.tau2_f isa Number ? fill(x.tau2_f, x.k_f) : x.tau2_f
        end
    elseif ls
        if newscale === nothing
            Z_new = fill(NaN, k_new, x.q); tau2_f = fill(NaN, k_new); addz = false
        else
            tau2_f = [dot(Z_new[i, :], x.alpha) for i in 1:Zk]
            if x.link == "log"
                tau2_f = exp.(tau2_f)
            else
                any(tau2_f .< 0) && @warn "Negative predicted 'tau2' values constrained to 0."
                tau2_f = max.(tau2_f, 0.0)
            end
            if k_new == 1 && Zk > 1
                X_new = X_new[fill(1, Zk), :]; k_new = Zk
            end
            if length(tau2_f) == 1 && k_new > 1
                Z_new = Z_new[fill(1, k_new), :]; tau2_f = fill(tau2_f[1], k_new)
            end
            length(tau2_f) == k_new || throw(ArgumentError("Dimensions of 'newmods' ($(k_new)) do not match the dimensions of 'newscale' ($(length(tau2_f)))."))
        end
    end
    beta = _betav(x)
    local pred, vpred, ddf, crit, pi_dist
    cl(a, d) = d > 0 ? _qt_upper(a / (adjust ? 2 * k_new : 2), d) : NaN
    if pred_mui
        dfs = x.dfs isa Missing ? x.k - x.p : x.dfs
        ddf = ls ? [dfs] : fill(dfs, k_new)
        pred = [dot(X_new[i, :], beta) for i in 1:k_new]
        vpred = [X_new[i, :]' * x.vb * X_new[i, :] for i in 1:k_new]
        if _cs !== nothing
            # R: robust.rma from clubSandwich = TRUE: linear_contrast() gives the predicted values, SEs and degrees of freedom (robust_cs.jl)
            pred, se_cs, ddf = _cs_predict_lc(_cs, beta, X_new, alpha)
            vpred = se_cs .^ 2
            crit = _cs_crit(alpha / (adjust ? 2 * k_new : 2), ddf); pi_dist = "t"
        elseif x.test in ("knha", "adhoc", "t")
            crit = [cl(alpha, d) for d in ddf]; pi_dist = "t"
        else
            crit = fill(_qnorm_upper(alpha / (adjust ? 2 * k_new : 2)), k_new); pi_dist = "norm"
        end
    else
        dfa = x.ddf_alpha isa Missing ? x.k - x.q : x.ddf_alpha
        ddf = [dfa]
        pred = [dot(Z_new[i, :], x.alpha) for i in 1:k_new]
        vpred = [Z_new[i, :]' * x.va * Z_new[i, :] for i in 1:k_new]
        crit = x.test in ("knha", "adhoc", "t") ? [cl(alpha, d) for d in ddf] : fill(_qnorm_upper(alpha / (adjust ? 2 * k_new : 2)), k_new)
        pi_dist = x.test in ("knha", "adhoc", "t") ? "t" : "norm"
    end
    vpred = [v < 0 ? NaN : v for v in vpred]
    se = sqrt.(vpred)
    ci_lb = pred .- crit .* se; ci_ub = pred .+ crit .* se
    vcovpred = nothing
    pi_ddf = copy(ddf); pi_se = nothing
    pi_lb = fill(NaN, k_new); pi_ub = fill(NaN, k_new)
    probval = nothing
    if pred_mui
        if vcov
            V = X_new * x.vb * X_new'
            vcovpred = (V .+ V') ./ 2
        end
        vp = vpred
        if ptype == "simple"
            crit = fill(_qnorm_upper(alpha / (adjust ? 2 * k_new : 2)), k_new); vp = 0.0; pi_dist = "norm"
        end
        if ptype in ("riley", "t", "tdf")
            if ptype == "riley"
                pi_ddf = ls ? [x.k - x.p - x.q] : ddf .- x.parms .+ x.p
            elseif ptype == "t"
                pi_ddf = ls ? [x.k - x.p] : copy(ddf)
            else
                pi_ddf = fill(spec_ddf, k_new)
            end
            ls && ptype != "tdf" && (pi_ddf = [float(pi_ddf[1])])
            pi_ddf = [max(float(d), 1.0) for d in pi_ddf]
            crit = [cl(alpha, d) for d in pi_ddf]; pi_dist = "t"
        end
        nv = newvi === nothing ? 0.0 : (newvi isa Number ? fill(float(newvi), k_new) : collect(Float64, newvi))
        (nv isa Number || length(nv) == k_new) || throw(ArgumentError("Length of the 'newvi' argument ($(length(nv))) does not match the number of predicted values ($k_new)."))
        t2 = ls ? tau2_f : x.tau2
        if hetvar !== nothing
            hv = hetvar isa Real ? fill(float(hetvar), k_new) : collect(Float64, vec(hetvar))
            length(hv) == 1 && (hv = fill(hv[1], k_new))
            # R's message prints length(newvi) here (POSSIBLE-R-ISSUES.md); the length of 'hetvar' is reported
            length(hv) == k_new || throw(ArgumentError("Length of the 'hetvar' argument ($(length(hv))) does not match the number of predicted values ($k_new)."))
            t2 = hv
        end
        pi_se = sqrt.(vp .+ t2 .+ nv)
        pi_lb = pred .- crit .* pi_se; pi_ub = pred .+ crit .* pi_se
        if prob !== nothing
            adjust && throw(ArgumentError("Cannot use 'prob' argument when adjust=TRUE."))
            # R: grepl("<", prob) / gsub() coerce a number to text; with a vector the first element decides lower.tail (pnorm()
            # and pt() use the first value) and parse(text = ) / eval() return the value of the last element
            pvec = (prob isa AbstractVector || prob isa Tuple) ? collect(prob) : [prob]
            probs = pvec[end] isa AbstractString ? String(pvec[end]) : string(pvec[end])
            lower = occursin("<", pvec[1] isa AbstractString ? String(pvec[1]) : string(pvec[1]))
            pv = tryparse(Float64, replace(probs, r"[<=>]" => ""))
            if pv !== nothing
                probval = [begin z = (pv - pred[i]) / pi_se[i]
                    dfi = pi_ddf[length(pi_ddf) == 1 ? 1 : i]      # one value for a location-scale fit
                    pi_dist == "norm" ? (lower ? cdf(Normal(), z) : ccdf(Normal(), z)) :
                                        (lower ? cdf(TDist(dfi), z) : ccdf(TDist(dfi), z)) end for i in 1:k_new]
            end
        end
    else
        if vcov
            V = Z_new * x.va * Z_new'
            vcovpred = (V .+ V') ./ 2
        end
    end
    tf_on = transf isa Function
    if tf_on
        pred = _apptransf(transf, pred, targs); se = fill(NaN, k_new)
        ci_lb = _apptransf(transf, ci_lb, targs); ci_ub = _apptransf(transf, ci_ub, targs)
        pi_lb = _apptransf(transf, pi_lb, targs); pi_ub = _apptransf(transf, pi_ub, targs)
    end
    ci_lb, ci_ub = _sortpairs(ci_lb, ci_ub)
    pi_lb, pi_ub = _sortpairs(pi_lb, pi_ub)
    if ls && !pred_mui && x.link == "identity" && !tf_on
        any(pred .< 0) && @warn "Negative predicted 'tau2' values constrained to 0."
        pred = max.(pred, 0.0); ci_lb = [v < 0 ? 0.0 : v for v in ci_lb]; ci_ub = [v < 0 ? 0.0 : v for v in ci_ub]
    end
    # R: predict.rma.ls has no int.only shortcut: without newmods it predicts the k.f rows of the fit, and drops the rows with an NA
    fromfit = pred_mui ? (newmods === nothing && (ls || !x.int_only)) : (newscale === nothing)
    slab = fromfit ? _slabs(x) : string.(1:k_new)
    # R: x$slab (whole numbers 1..k when no labels were given) or seq_len(k.new); rnames and "" are text
    slab_int = fromfit ? (hasproperty(x, :slab_null) && x.slab_null === true) : true
    (!fromfit && pred_mui && rnames !== nothing) && (slab = rnames; slab_int = false)
    k_new == 1 && !fromfit && (rnames === nothing || !pred_mui) && (slab = [""]; slab_int = false)
    k_new == 1 && x.int_only && newmods === nothing && (slab = [""]; slab_int = false)
    not_na = trues(k_new)
    if na == :omit
        not_na = fromfit ? x.not_na : .!isnan.(pred)
    end
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    sel(v) = (v isa AbstractVector && length(v) == k_new) ? v[not_na] : v
    if na == :exclude && fromfit
        ex(v) = [x.not_na[i] ? v[i] : NaN for i in eachindex(v)]
        pred, se, ci_lb, ci_ub, pi_lb, pi_ub = ex(pred), ex(se), ex(ci_lb), ex(ci_ub), ex(pi_lb), ex(pi_ub)
        # R: pi.se is not touched by na.exclude (a number also for the rows with a missing yi)
    end
    fe = _isFE(x.method)
    # R: predict.rma drops the PI/CR when transf is a targs function; predict.rma.ls keeps them (it only drops them for FE/EE/CE and scale predictions)
    dropPI = fe || !pred_mui || (tf_on && _istargsfun(transf) && !ls)
    ex_ = Dict{Symbol,Any}()
    dropPI && (ex_[:nopi] = true)      # R: pi.lb and pi.ub are removed together with cr.lb and cr.ub (FE/EE/CE fits, scale predictions, transf_*_int / transf_*_mode)
    if !dropPI
        ex_[:cr_lb] = sel(pi_lb); ex_[:cr_ub] = sel(pi_ub)
    end
    probval !== nothing && (ex_[:prob] = sel(probval))
    addx && (ex_[:X] = X_new[not_na, :]; ex_[:Xnames] = x.coefnames)
    (ls && addz && @isdefined(Z_new)) && (ex_[:Z] = Z_new[not_na, :]; ex_[:Znames] = x.alphanames)
    slab_int && (ex_[:slab_int] = true)     # read by getproperty(::PredictRma, :slab) (print_s5.jl); not an R element
    ex_[:digits] = _digits9(digits, x)      # R: .get.digits(): nine values, the default is x$digits
    ex_[:pred_type] = pred_mui ? "location" : "scale"
    tst != "z" && (ex_[:ddf] = ddf)
    if pred_mui
        ex_[:pi_dist] = pi_dist
        pi_dist == "t" && (ex_[:pi_ddf] = pi_ddf)
        ex_[:pi_se] = pi_se
    end
    out = PredictRma(sel(pred), sel(se), sel(ci_lb), sel(ci_ub), sel(pi_lb), sel(pi_ub), String.(sel(slab)), x.method, tst, tf_on)
    _PRED_EXTRA[getfield(out, :pred)] = NamedTuple(ex_)
    if vcov && !tf_on
        vc = vcovpred[not_na, not_na]
        return RmaList((pred=out, vcov=vc), "list")
    end
    return out
end

# ---------------------------------------------------------------- confint

"""
    Confint

Result returned by `confint(x; ...)`: confidence intervals for the model coefficients and for the
heterogeneity measures. Adapted from the R help page `confint.rma` ("confint" in metafor).

# Fields
- `fixed`: matrix with columns estimate, ci_lb, ci_ub, one row per coefficient (`nothing` unless `fixed=true`).
- `random`: matrix with the same columns and one row per heterogeneity measure (tau^2, tau, I^2(%), H^2),
  or per scale coefficient for location-scale models (`nothing` if `random=false`).
- `ci_null`: whether the interval for tau^2 was set to the null value because the search range was too narrow.
- `lb_sign`, `ub_sign`: sign strings used when printing bounds that hit the edge of the search range.
- `tau2_min`: the smallest value of tau^2 allowed in the model.
- `fixed_names`, `random_names`: row names of `fixed` and `random`.
- `digits`: number of digits used when printing (`nothing` for the default).

# Example
```julia
using Metafor
yi = [0.1, 0.4, -0.2, 0.3, 0.5, 0.0]     # made-up effect sizes
vi = [0.04, 0.05, 0.03, 0.06, 0.04, 0.05]
res = rma_uni(yi, vi)
ci = confint(res)        # a Confint
ci.random                # rows tau^2, tau, I^2(%), H^2
```
"""
struct Confint
    fixed::Union{Nothing,Matrix{Float64}}     # columns: estimate, ci_lb, ci_ub
    random::Union{Nothing,Matrix{Float64}}    # rows: tau^2, tau, I^2(%), H^2; columns: estimate, ci_lb, ci_ub
    ci_null::Bool
    lb_sign::String
    ub_sign::String
    tau2_min::Float64
    fixed_names::Vector{String}
    digits::Any                               # the `digits` argument of confint(), used when printing
    random_names::Vector{String}              # row names of `random` (tau^2, tau, I^2(%), H^2 or alpha.j)
end
const _RANDOM_NAMES = ["tau^2", "tau", "I^2(%)", "H^2"]
Confint(a, b, c, d, e, f, g) = Confint(a, b, c, d, e, f, g, nothing, _RANDOM_NAMES)
Confint(a, b, c, d, e, f, g, h) = Confint(a, b, c, d, e, f, g, h, _RANDOM_NAMES)
# R (confint.rma.uni / .rma.mh / .rma.peto / .rma.ls / .rma.mv): the list holds fixed (if requested), random (if requested), digits and,
# with random, ci.null, lb.sign, ub.sign; only confint.rma.uni adds tau2.min (the port holds NaN there for the other fits).
# fixed_names and random_names are the row names of the matrices (R's dimnames), listed with private = true.
function Base.propertynames(x::Confint, private::Bool=false)
    private && return fieldnames(Confint)
    rd = getfield(x, :random) !== nothing
    out = Symbol[]
    getfield(x, :fixed) !== nothing && push!(out, :fixed)
    rd && push!(out, :random)
    push!(out, :digits)
    rd && push!(out, :ci_null, :lb_sign, :ub_sign)
    (rd && !isnan(getfield(x, :tau2_min))) && push!(out, :tau2_min)
    return Tuple(out)
end
# Base.hasproperty(x, s) is `s in propertynames(x)`, i.e. the public list above; fixed_names / random_names are readable fields
# (x.fixed_names), so hasproperty must see them as it did before the public list was cut to R's names().
Base.hasproperty(x::Confint, s::Symbol) = s in propertynames(x, true)

"""
    confint(x::Rma; level, fixed=false, random=true, type, transf, targs, control, xlim, parm, digits) -> Confint

Confidence intervals (R: `confint.rma.uni`, `.rma.mh`, `.rma.peto`, `.rma.ls`). For `rma_uni` models: tau^2, tau, I^2, H^2 by
`type` "qp" (default), "pl", "ht", "wald", "wald.log", "wald.sqrt", "genq" (default for GENQ/GENQM fits) and
optionally the coefficients (`fixed=true`). `control` may set `tol`, `maxiter`, `tau2_min`, `tau2_max`; `xlim` sets the search range.
"""
function confint(x::Rma; level=nothing, fixed=nothing, random=nothing, control=nothing, type=nothing, parm=nothing,
                 transf=nothing, targs=nothing, xlim=nothing, digits=nothing, verbose=false, alpha=nothing, kwargs...)
    parm === nothing || @warn "Argument 'parm' (currently) ignored."
    # R: an argument that the method of this class does not have falls into '...' and is warned about (once here; R repeats the
    # warning for each component it then profiles). rma.uni has no 'alpha'; rma.ls has no 'random' and no 'type'; rma.mh and
    # rma.peto have only parm, level, digits, transf and targs. 'time', 'xlim', 'extint' (and 'code1', 'code2') are R's hidden options.
    ex = String[]
    if _ismhp(x)
        for (k, v) in (("fixed", fixed), ("random", random), ("control", control), ("type", type), ("xlim", xlim),
                       ("verbose", verbose === false ? nothing : verbose), ("alpha", alpha))
            v === nothing || push!(ex, k)
        end
        hidden = (:time,)
    elseif x isa RmaLs
        random === nothing || push!(ex, "random"); type === nothing || push!(ex, "type")
        hidden = (:time, :xlim, :extint, :code1, :code2)
    else
        alpha === nothing || push!(ex, "alpha")
        hidden = (:time, :xlim, :extint)
    end
    append!(ex, [replace(string(k), "_" => ".") for k in keys(kwargs) if !(k in hidden)])
    _warn_extra(ex)
    fixed === nothing && (fixed = false); random === nothing && (random = true)
    transf === false && (transf = nothing)
    digits === nothing && (digits = _fit_digits(x))          # R: digits default x$digits
    if x isa RmaLs
        return _confint_ls(x; level=level, fixed=fixed, random=random, control=control, type=type, transf=transf, targs=targs,
                           digits=digits, verbose=verbose, alpha=alpha, xlim=xlim, kwargs...)
    elseif _ismhp(x)
        alp = _level(level === nothing ? x.level : level)     # R: .level() on the stored value as well
        crit = _qnorm_upper(alp / 2)
        beta = _betav(x)
        lb = beta .- crit .* x.se; ub = beta .+ crit .* x.se
        if transf === true && (x isa RmaPeto || x.measure in ("OR", "RR", "IRR"))
            transf = exp
        end
        if transf isa Function
            beta = _apptransf(transf, beta, targs); lb = _apptransf(transf, lb, targs); ub = _apptransf(transf, ub, targs)
        end
        lb, ub = _sortpairs(lb, ub)
        return Confint(hcat(beta, lb, ub), nothing, false, "", "", NaN, [""], _digits9(digits, x))
    end
    r = _confint_uni(x; level=level, fixed=fixed, random=random, control=control, type=type, transf=transf, targs=targs,
                     xlim=xlim, verbose=verbose)
    return Confint(r.fixed, r.random, r.ci_null, r.lb_sign, r.ub_sign, r.tau2_min, r.fixed_names, _digits9(digits, x), r.random_names)
end

function _confint_uni(x::RmaUni; level=nothing, fixed::Bool=false, random::Bool=true, control=nothing, type=nothing,
                      transf=nothing, targs=nothing, xlim=nothing, verbose=false)
    (_istargsfun(transf) && targs === nothing) && (targs = (tau2=x.tau2,))
    (!fixed && !random) && throw(ArgumentError("At least one of the arguments 'fixed' and 'random' must be TRUE."))
    ctl = Dict{Symbol,Any}(_ctrl_dict(control))
    if xlim !== nothing
        xl = xlim isa Number ? [0.0, float(xlim)] : collect(Float64, xlim)
        length(xl) == 2 || throw(ArgumentError("Argument 'xlim' should be a vector of length 1 or 2."))
        ctl[:tau2_min] = xl[1]; ctl[:tau2_max] = xl[2]
    end
    if type === nothing
        type = x.method in ("GENQ", "GENQM") ? "genq" : "qp"
    else
        type = lowercase(String(type))
        type in ("qp", "genq", "pl", "ht", "wald", "wald.log", "wald.sqrt") || throw(ArgumentError("Unknown 'type' specified."))
    end
    alpha = _level(level === nothing ? x.level : level)     # R: .level() on the stored value as well
    k, p = x.k, x.p
    res_random = nothing; res_fixed = nothing
    ci_null = false; lb_sign = ""; ub_sign = ""; con_tau2_min = NaN
    if random
        k == 1 && throw(ErrorException("Stopped because k = 1."))
        _isFE(x.method) && throw(ArgumentError("Model does not contain a random-effects component."))
        x.tau2_fix && throw(ArgumentError("Model does not contain an estimated random-effects component."))
        (type == "genq" && !(x.method in ("GENQ", "GENQM"))) &&
            throw(ArgumentError("Model must be fitted with method=\"GENQ\" or method=\"GENQM\" to use this option."))
        uc = x.user_control
        tmin_u = get(uc, :tau2_min, nothing)
        if tmin_u !== nothing && tmin_u == -minimum(x.vi)
            tmin_u = tmin_u + 0.0001
        end
        tau2_min = tmin_u === nothing ? min(0.0, x.tau2) : float(tmin_u)
        tmax_u = get(uc, :tau2_max, nothing)
        tau2_max = tmax_u === nothing ? max(100.0, x.tau2 * 10, tau2_min * 10) : float(tmax_u)
        con = Dict{Symbol,Any}(:tol => eps(Float64)^0.25, :maxiter => 1000, :tau2_min => tau2_min, :tau2_max => tau2_max)
        for (kk, vv) in ctl
            haskey(con, kk) && (con[kk] = vv)
        end
        tau2_lb = NaN; tau2_ub = NaN; lb_conv = false; ub_conv = false
        if type == "qp"
            x.allvipos || throw(ArgumentError("Cannot compute CI for tau^2 when there are non-positive sampling variances in the data."))
            crit_u = _qchisq_r(1 - alpha / 2, k - p)   # qchisq(alpha/2, k-p, lower.tail = FALSE)
            crit_l = _qchisq_r(alpha / 2, k - p)
            Y = x.yi
            QEf(t) = _QE_func(t, Y, x.vi, x.X, k)
            QE_max = QEf(con[:tau2_max])
            QE_min = try QEf(con[:tau2_min]) catch; NaN end
            if QE_min < crit_l
                tau2_lb = con[:tau2_min]; tau2_ub = con[:tau2_min]
                lb_sign = "<"; ub_sign = "<"; lb_conv = true; ub_conv = true
                con[:tau2_min] <= 0 && (ci_null = true)
            else
                if QE_max > crit_l
                    tau2_ub = con[:tau2_max]; ub_sign = ">"; ub_conv = true
                else
                    r = try _uniroot(t -> QEf(t) - crit_l, con[:tau2_min], con[:tau2_max]; tol=con[:tol], maxiter=con[:maxiter]) catch; nothing end
                    r === nothing || (tau2_ub = r; ub_conv = true)
                end
            end
            if QE_max > crit_u
                tau2_lb = con[:tau2_max]; tau2_ub = con[:tau2_max]
                lb_sign = ">"; ub_sign = ">"; lb_conv = true; ub_conv = true
            else
                if QE_min < crit_u
                    tau2_lb = con[:tau2_min]; lb_conv = true
                    con[:tau2_min] > 0 && (lb_sign = "<")
                else
                    r = try _uniroot(t -> QEf(t) - crit_u, con[:tau2_min], con[:tau2_max]; tol=con[:tol], maxiter=con[:maxiter]) catch; nothing end
                    r === nothing || (tau2_lb = r; lb_conv = true)
                end
            end
        elseif type == "genq"
            # R: the type == "genq" block of confint.rma.uni() (generalised Q-statistic CI, via CompQuadForm::farebrother)
            wts = x.weights
            wts === nothing && throw(ErrorException("Cannot extract weights from the model object."))
            A = Matrix(Diagonal(wts))
            stXAX = _invcalc(x.X, wts)
            P = A - A * x.X * stXAX * x.X' * A
            Q = x.yi' * P * x.yi
            G(t, lev, gl) = _genq_func(t, P, x.vi, Q, lev, k, p, gl)
            GENQ_tau2_max = G(con[:tau2_max], 0.0, true)
            GENQ_tau2_min = G(con[:tau2_min], 0.0, true)
            if GENQ_tau2_min > 1 - alpha / 2
                tau2_lb = con[:tau2_min]; tau2_ub = con[:tau2_min]
                lb_sign = "<"; ub_sign = "<"; lb_conv = true; ub_conv = true
                con[:tau2_min] <= 0 && (ci_null = true)
            else
                if GENQ_tau2_max < 1 - alpha / 2
                    tau2_ub = con[:tau2_max]; ub_sign = ">"; ub_conv = true
                else
                    r = try _uniroot(t -> G(t, alpha / 2, false), con[:tau2_min], con[:tau2_max]; tol=con[:tol], maxiter=con[:maxiter]) catch; nothing end
                    r === nothing || (tau2_ub = r; ub_conv = true)
                end
            end
            if GENQ_tau2_max < alpha / 2
                tau2_lb = con[:tau2_max]; tau2_ub = con[:tau2_max]
                lb_sign = ">"; ub_sign = ">"; lb_conv = true; ub_conv = true
            else
                if GENQ_tau2_min > alpha / 2
                    tau2_lb = con[:tau2_min]; lb_conv = true
                    con[:tau2_min] > 0 && (lb_sign = "<")
                else
                    r = try _uniroot(t -> G(t, alpha / 2, true), con[:tau2_min], con[:tau2_max]; tol=con[:tol], maxiter=con[:maxiter]) catch; nothing end
                    r === nothing || (tau2_lb = r; lb_conv = true)
                end
            end
        elseif type == "pl"
            con[:tau2_min] > x.tau2 && throw(ErrorException("Lower bound of interval to be searched must be <= actual value of component."))
            con[:tau2_max] < x.tau2 && throw(ErrorException("Upper bound of interval to be searched must be >= actual value of component."))
            objective = quantile(Chisq(1), 1 - alpha)
            ll_full = logLik(x)
            prof(v) = begin
                r = with_logger(NullLogger()) do
                    rma_uni(x.yi, x.vi; weights=x.weights, mods=x.X, intercept=false, method=x.method, weighted=x.weighted,
                            test=x.test, level=x.level, control=x.user_control, tau2=v, skipr2=true)
                end
                -2 * (logLik(r) - ll_full) - objective
            end
            r1 = try prof(con[:tau2_min]) catch; NaN end
            if !isnan(r1)
                if r1 < 0
                    tau2_lb = con[:tau2_min]; lb_conv = true
                    con[:tau2_min] > 0 && (lb_sign = "<")
                else
                    r = try _uniroot(prof, con[:tau2_min], x.tau2; tol=con[:tol], maxiter=con[:maxiter]) catch; nothing end
                    r === nothing || (tau2_lb = r; lb_conv = true)
                end
            end
            r2 = try prof(con[:tau2_max]) catch; NaN end
            if !isnan(r2)
                if r2 < 0
                    tau2_ub = con[:tau2_max]; ub_conv = true; ub_sign = ">"
                else
                    r = try _uniroot(prof, x.tau2, con[:tau2_max]; tol=con[:tol], maxiter=con[:maxiter]) catch; nothing end
                    r === nothing || (tau2_ub = r; ub_conv = true)
                end
            end
        elseif type == "ht"
            x.int_only || throw(ArgumentError("Method only applicable to models without moderators."))
            k <= 2 && throw(ArgumentError("Method only applicable when k > 2."))
            se_lnH = x.QE > k ? 1 / 2 * (log(x.QE) - log(k - 1)) / (sqrt(2 * x.QE) - sqrt(2 * k - 3)) :
                                sqrt(1 / (2 * (k - 2)) * (1 - 1 / (3 * (k - 2)^2)))
            crit = _qnorm_upper(alpha / 2)
            lb_conv = true; ub_conv = true
            H2_lb = exp(log(x.H2) - crit * 2 * se_lnH); H2_ub = exp(log(x.H2) + crit * 2 * se_lnH)
            I2_lb = (H2_lb - 1) / H2_lb; I2_ub = (H2_ub - 1) / H2_ub
            tau2_lb = max(0.0, I2_lb * x.vt / (1 - I2_lb)); tau2_ub = I2_ub * x.vt / (1 - I2_ub)
        else
            crit = _qnorm_upper(alpha / 2); lb_conv = true; ub_conv = true
            if type == "wald"
                tau2_lb = x.tau2 - crit * x.se_tau2; tau2_ub = x.tau2 + crit * x.se_tau2
                tau2_lb = max(get(uc, :tau2_min, 0.0), tau2_lb)
            elseif type == "wald.log"
                if x.tau2 >= 0
                    tau2_lb = exp(log(x.tau2) - crit * x.se_tau2 / x.tau2); tau2_ub = exp(log(x.tau2) + crit * x.se_tau2 / x.tau2)
                    tau2_ub = max(x.tau2, tau2_ub)
                end
            else
                if x.tau2 >= 0
                    tau2_lb = (max(0.0, sqrt(x.tau2) - crit * x.se_tau2 / (2 * sqrt(x.tau2))))^2
                    tau2_ub = (sqrt(x.tau2) + crit * x.se_tau2 / (2 * sqrt(x.tau2)))^2
                end
            end
        end
        lb_conv || @warn "Error in iterative search for the lower bound."
        ub_conv || @warn "Error in iterative search for the upper bound."
        I2_lb = 100 * tau2_lb / (x.vt + tau2_lb); I2_ub = 100 * tau2_ub / (x.vt + tau2_ub)
        H2_lb = tau2_lb / x.vt + 1; H2_ub = tau2_ub / x.vt + 1
        t2 = [x.tau2, tau2_lb, tau2_ub]
        tt = [t >= 0 ? sqrt(t) : NaN for t in t2]
        # R: I^2 and H^2 are NA when Q cannot be computed (non-positive sampling variances); the port holds NA as NaN here
        nz(v) = ismissing(v) ? NaN : float(v)
        res_random = permutedims(hcat(t2, tt, [nz(x.I2), nz(I2_lb), nz(I2_ub)], [nz(x.H2), nz(H2_lb), nz(H2_ub)]))   # 4 x 3
        con_tau2_min = con[:tau2_min]
    end
    if fixed
        crit = x.test in ("knha", "adhoc", "t") ? _qt_ddf(alpha / 2, x.ddf) : _qnorm_upper(alpha / 2)
        beta = _betav(x)
        lb = beta .- crit .* x.se; ub = beta .+ crit .* x.se
        if transf isa Function
            beta = _apptransf(transf, beta, targs); lb = _apptransf(transf, lb, targs); ub = _apptransf(transf, ub, targs)
        end
        lb, ub = _sortpairs(lb, ub)
        res_fixed = hcat(beta, lb, ub)
    end
    return Confint(res_fixed, res_random, ci_null, lb_sign, ub_sign, con_tau2_min, copy(x.coefnames))
end

# R: confint.rma.ls(): profile-likelihood CIs for the scale coefficients (refit with one alpha fixed), Wald CIs for beta
function _confint_ls(x::RmaLs; level=nothing, fixed::Bool=false, random::Bool=true, control=nothing, type=nothing, transf=nothing,
                     targs=nothing, digits=nothing, verbose=false, alpha=nothing, xlim=nothing, kwargs...)
    alp = _level(level === nothing ? x.level : level)     # R: .level() on the stored value as well
    crit = _qnorm_upper(alp / 2)
    # R (confint.rma.ls): the 'xlim' check, then the stop for optbeta fits, before anything else is computed
    (xlim !== nothing && length(xlim) != 2) && throw(ArgumentError("Argument 'xlim' should be a vector of length 2."))
    x.optbeta && throw(ErrorException("CI calculation not yet implemented for models fitted with 'optbeta=TRUE'."))
    isrand = alpha !== nothing
    if !fixed && !isrand
        free = [j for j in 1:x.q if !x.alpha_fix[j]]
        isempty(free) && throw(ErrorException("No components for which a CI can be obtained."))
        res = [_confint_ls(x; level=level, fixed=false, control=control, digits=digits, alpha=pos, xlim=xlim) for pos in free]
        length(res) == 1 && return res[1]
        # R: res.all$digits <- digits (the nine-value .get.digits() vector)
        return RmaList((; (Symbol(string(j)) => r for (j, r) in enumerate(res))..., digits=_digits9(digits, x)), "list.confint.rma")
    end
    res_random = nothing; lbs = ""; ubs = ""; rnames = _RANDOM_NAMES
    if isrand
        all(x.alpha_fix) && throw(ErrorException("Model does not contain any estimated 'alpha' components."))
        alpha isa Bool && throw(ErrorException("Must specify a number for the 'alpha' component."))
        (alpha isa AbstractVector && length(alpha) > 1) && throw(ErrorException("Can only specify one 'alpha' component."))
        pos = alpha isa AbstractVector ? Int(alpha[1]) : Int(alpha)
        (pos > x.q || pos <= 0) && throw(ErrorException("No such 'alpha' component in the model."))
        x.alpha_fix[pos] && throw(ErrorException("Specified 'alpha' component was fixed."))
        vc = x.alpha[pos]
        se = x.se_alpha[pos]
        con = Dict{Symbol,Any}(:tol => eps(Float64)^0.25, :maxiter => 1000, :eptries => 10)
        if isnan(se)
            con[:vc_min] = vc - 10 * abs(vc); con[:vc_max] = vc + 10 * abs(vc)
        else
            con[:vc_min] = max(vc - 10 * abs(vc), vc - 10 * crit * se)
            con[:vc_max] = min(vc + 10 * abs(vc), vc + 10 * crit * se)
        end
        if xlim !== nothing
            length(xlim) == 2 || throw(ArgumentError("Argument 'xlim' should be a vector of length 2."))
            con[:vc_min] = float(xlim[1]); con[:vc_max] = float(xlim[2])
        end
        merge!(con, _ctrl_dict(control))
        con[:vc_min] > vc && throw(ErrorException("Lower bound of interval to be searched must be <= estimated value of component."))
        con[:vc_max] < vc && throw(ErrorException("Upper bound of interval to be searched must be >= estimated value of component."))
        objective = _lsr_on() ? _lsr_qchisq1(alp) : quantile(Chisq(1), 1 - alp)   # R: qchisq(1 - level, df = 1)
        ml = x.method == "ML"
        ll_obj = ml ? x.fit_stats.ML[1] : x.fit_stats.REML[1]
        afix = [x.alpha_fix[j] ? x.alpha[j] : NaN for j in 1:x.q]
        function prof(val)
            aarg = copy(afix); aarg[pos] = val
            res = with_logger(NullLogger()) do
                rma_uni(x.yi, x.vi; weights=x.weights, mods=x.X, intercept=false, scale=x.Z, link=x.link, method=x.method,
                        weighted=x.weighted, test=x.test, skiphes=true, alpha=aarg)
            end
            llr = ml ? res.fit_stats.ML[1] : res.fit_stats.REML[1]
            return -2 * (llr - ll_obj) - objective
        end
        vclb = NaN; vcub = NaN; lbconv = false; ubconv = false
        epdiff = abs(con[:vc_min] - vc) / con[:eptries]
        for _ in 1:con[:eptries]
            r = try prof(con[:vc_min]) catch; nothing end
            if r !== nothing && !isnan(r)
                if r < 0
                    vclb = con[:vc_min]; lbconv = true; lbs = "<"
                else
                    root = try _uniroot(prof, con[:vc_min], vc; tol=con[:tol], maxiter=con[:maxiter]) catch; nothing end
                    root === nothing || (vclb = root; lbconv = true)
                end
                break
            end
            con[:vc_min] += epdiff
        end
        epdiff = abs(con[:vc_max] - vc) / con[:eptries]
        for _ in 1:con[:eptries]
            r = try prof(con[:vc_max]) catch; nothing end
            if r !== nothing && !isnan(r)
                if r < 0
                    vcub = con[:vc_max]; ubconv = true; ubs = ">"
                else
                    root = try _uniroot(prof, vc, con[:vc_max]; tol=con[:tol], maxiter=con[:maxiter]) catch; nothing end
                    root === nothing || (vcub = root; ubconv = true)
                end
                break
            end
            con[:vc_max] -= epdiff
        end
        lbconv || @warn "Cannot obtain lower bound of profile likelihood CI due to convergence problems."
        ubconv || @warn "Cannot obtain upper bound of profile likelihood CI due to convergence problems."
        res_random = reshape([vc, vclb, vcub], 1, 3)
        rnames = [x.q == 1 ? "alpha" : "alpha.$pos"]
    end
    res_fixed = nothing
    if fixed
        crit_b = x.test in ("knha", "adhoc", "t") ? _qt_upper(alp / 2, x.ddf) : crit
        beta = x.beta; lb = beta .- crit_b .* x.se; ub = beta .+ crit_b .* x.se
        if transf isa Function
            beta = _apptransf(transf, beta, targs); lb = _apptransf(transf, lb, targs); ub = _apptransf(transf, ub, targs)
        end
        lb, ub = _sortpairs(lb, ub)
        res_fixed = hcat(beta, lb, ub)
    end
    return Confint(res_fixed, res_random, false, lbs, ubs, NaN, copy(x.coefnames), _digits9(digits, x), rnames)
end

# ---------------------------------------------------------------- anova

"""
    AnovaWald

Result of `anova(x; btt=..., X=..., ...)`: a Wald-type omnibus test of a set of coefficients, or of
linear combinations of them. Adapted from the R help page `anova.rma` ("anova" in metafor).

# Fields
- `QM`: test statistic of the omnibus test (`missing` if not available).
- `QMdf`: its degrees of freedom, a tuple `(df1, df2)` (`df2` is `missing` for a chi-square test).
- `QMp`: p-value of the omnibus test.
- `Xb`, `se`, `zval`, `pval`: estimates, standard errors, test statistics and p-values of the
  tested linear combinations.
- `btt`: indices of the tested coefficients (`nothing` when `X` or `rhs` was used).
- `m`: number of linear combinations tested.
- `type`: kind of test, such as `"Wald"`.
- `extra`: further results (for example `k`, `p`, `test`, `hyp`, `ddf`, `digits`).

# Example
```julia
using Metafor
yi = [0.1, 0.4, -0.2, 0.3, 0.5, 0.0, 0.2, 0.6]     # made-up effect sizes
vi = [0.04, 0.05, 0.03, 0.06, 0.04, 0.05, 0.03, 0.04]
x1 = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
res = rma_uni(yi, vi; mods = reshape(x1, :, 1))
a = anova(res; btt = [2])   # an AnovaWald
a.QM, a.QMp
```
"""
struct AnovaWald
    QM::Union{Missing,Float64}
    QMdf::Union{Missing,Tuple{Int,Union{Missing,Int,Float64}}}
    QMp::Union{Missing,Float64}
    Xb::Vector{Float64}
    se::Vector{Float64}
    zval::Vector{Float64}
    pval::Vector{Float64}
    btt::Union{Nothing,Vector{Int}}
    m::Int
    type::String
    extra::NamedTuple          # k, p (q), test, hyp, ddf, QS/QSdf/QSp/att/Za (Wald.att, Wald.Za), digits, class_f
end
AnovaWald(a, b, c, d, e, f, g, h, i, j) = AnovaWald(a, b, c, d, e, f, g, h, i, j, (;))

function Base.getproperty(x::AnovaWald, s::Symbol)
    hasfield(AnovaWald, s) && return getfield(x, s)
    ex = getfield(x, :extra)
    haskey(ex, s) && return ex[s]
    s === :class && haskey(ex, :class_f) && return ex[:class_f]     # R: the element 'class' of a Wald.btt test
    throw(ErrorException("type AnovaWald has no field $s"))
end
# R (anova.rma): the elements of the returned list, by type of test
const _ANOVA_WALD_RNAMES = Dict(
    "Wald.btt" => (:QM, :QMdf, :QMp, :btt, :k, :p, :m, :test, :digits, :type, :class),
    "Wald.Xb" => (:QM, :QMdf, :QMp, :hyp, :Xb, :se, :zval, :pval, :k, :p, :m, :test, :ddf, :digits, :type),
    "Wald.att" => (:QS, :QSdf, :QSp, :att, :k, :q, :m, :test, :digits, :type),
    "Wald.Za" => (:QS, :QSdf, :QSp, :hyp, :Za, :se, :zval, :pval, :k, :q, :m, :test, :ddf, :digits, :type))
# R's names() of the anova.rma list; private = true also lists the port's own fields (Xb, se, ... of a btt test, class_f, QMdf_na)
function Base.propertynames(x::AnovaWald, private::Bool=false)
    own = (fieldnames(AnovaWald)[1:end-1]..., keys(getfield(x, :extra))...)
    rn = get(_ANOVA_WALD_RNAMES, getfield(x, :type), nothing)
    (private || rn === nothing) && return own
    return Tuple(s for s in rn if s in own || (s === :class && :class_f in own))
end
# hasproperty(x, s) is `s in propertynames(x)`, R's names only; Xb / se / zval / pval of a btt test, btt / QMdf_na of an Xb test and class_f are
# readable fields, so hasproperty must see them as it did before the public list was cut to R's names().
# (the public list also holds :class, which reads through :class_f and is not a field)
Base.hasproperty(x::AnovaWald, s::Symbol) = s in propertynames(x, true) || s in propertynames(x)
# R: class(x) of the fitted model, stored as the element 'class' of a Wald.btt test (14 Dec 2026: robust.rma and rma.uni.trimfill
# objects have their own class vectors, see _uni_rclass() in uni_classes.jl)
function _anova_rclass(x)
    x isa RmaUniSelmodel && return ["rma.uni.selmodel"; _uni_rclass(x.uni)]
    x isa RmaLs && return ["rma.ls", "rma.uni", "rma"]
    x isa RmaUni && return _uni_rclass(x)
    x isa RmaMv && return (_is_robust_mv(x) ? ["robust.rma", "rma", "rma.mv"] : ["rma.mv", "rma"])
    x isa RmaGlmm && return ["rma.glmm", "rma"]
    return ["rma.uni", "rma"]
end

"""
    AnovaLRT

Result of `anova(full, reduced; ...)`: a likelihood ratio test comparing two nested models. Adapted from
the R help page `anova.rma` ("anova" in metafor).

# Fields
- `fit_stats_f`, `fit_stats_r`: fit statistics (logLik, deviance, AIC, BIC, AICc) of the full and reduced model.
- `parms_f`, `parms_r`: number of parameters of the full and reduced model.
- `LRT`: likelihood ratio test statistic.
- `pval`: p-value of the test.
- `QE_f`, `QE_r`: residual heterogeneity test statistics of the two models.
- `tau2_f`, `tau2_r`: estimated tau^2 of the two models.
- `R2`: percentage of the heterogeneity in the reduced model that the full model accounts for.
- `method`: estimation method used for both fits.
- `extra`: further results (`class_f`, `digits`, `type`).

# Example
```julia
using Metafor
yi = [0.1, 0.4, -0.2, 0.3, 0.5, 0.0, 0.2, 0.6]     # made-up effect sizes
vi = [0.04, 0.05, 0.03, 0.06, 0.04, 0.05, 0.03, 0.04]
x1 = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
full    = rma_uni(yi, vi; mods = reshape(x1, :, 1), method = "ML")
reduced = rma_uni(yi, vi; method = "ML")
a = anova(full, reduced)   # an AnovaLRT
a.LRT, a.pval
```
"""
struct AnovaLRT
    fit_stats_f::Vector{Float64}
    fit_stats_r::Vector{Float64}
    parms_f::Int
    parms_r::Int
    LRT::Float64
    pval::Float64
    QE_f::Union{Missing,Float64}
    QE_r::Union{Missing,Float64}
    tau2_f::Float64
    tau2_r::Float64
    R2::Float64
    method::String
    extra::NamedTuple          # class_f, digits, type
end
AnovaLRT(a, b, c, d, e, f, g, h, i, j, k, l) = AnovaLRT(a, b, c, d, e, f, g, h, i, j, k, l, (;))
function Base.getproperty(x::AnovaLRT, s::Symbol)
    hasfield(AnovaLRT, s) && return getfield(x, s)
    ex = getfield(x, :extra)
    haskey(ex, s) && return ex[s]
    s === :type && return "LRT"
    throw(ErrorException("type AnovaLRT has no field $s"))
end
Base.propertynames(x::AnovaLRT, private::Bool=false) = (fieldnames(AnovaLRT)[1:end-1]..., keys(getfield(x, :extra))...)

# sigma(lm(y ~ X, weights = w))^2
function _lm_sigma2(y, X, w)
    A = hcat(ones(length(y)), X)
    A = A[:, .!_redundant(A)]
    sw = sqrt.(w)
    coef = (sw .* A) \ (sw .* y)
    dfr = length(y) - size(A, 2)
    dfr <= 0 && return NaN          # R: summary(lm())$sigma is NaN without residual degrees of freedom
    sum(w .* (y .- A * coef) .^ 2) / dfr
end

# R: p.adjust (NA values are dropped and n is the number of non-NA p-values)
const _PADJ = ("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none")
_cummax(v) = accumulate(max, v)
_cummin(v) = accumulate(min, v)
function _padjust(p::AbstractVector, method::AbstractString)
    out = collect(Float64, p)
    nna = findall(!isnan, out)
    pp = out[nna]; n = length(pp)
    (n <= 1 || method == "none") && return out
    method == "hommel" && n == 2 && (method = "hochberg")
    res = if method == "bonferroni"
        min.(1.0, n .* pp)
    elseif method == "holm"
        o = sortperm(pp); ro = invperm(o)
        min.(1.0, _cummax((n + 1 .- (1:n)) .* pp[o]))[ro]
    elseif method == "hochberg"
        o = sortperm(pp; rev=true); ro = invperm(o)
        min.(1.0, _cummin((n + 1 .- (n:-1:1)) .* pp[o]))[ro]
    elseif method in ("BH", "fdr")
        o = sortperm(pp; rev=true); ro = invperm(o)
        min.(1.0, _cummin(n ./ (n:-1:1) .* pp[o]))[ro]
    elseif method == "BY"
        q = sum(1 ./ (1:n))
        o = sortperm(pp; rev=true); ro = invperm(o)
        min.(1.0, _cummin(q * n ./ (n:-1:1) .* pp[o]))[ro]
    else  # hommel
        o = sortperm(pp); p2 = pp[o]; ro = invperm(o)
        q = fill(minimum(n .* p2 ./ (1:n)), n); pa = copy(q)
        for m in (n - 1):-1:2
            i1 = 1:(n - m + 1); i2 = (n - m + 2):n
            q1 = minimum(m .* p2[i2] ./ (2:m))
            q[i1] = min.(m .* p2[i1], q1)
            q[i2] .= q[n - m + 1]
            pa = max.(pa, q)
        end
        max.(pa, p2)[ro]
    end
    out[nna] = res
    return out
end

function _adjmethod(adjust)
    adjust === nothing && return nothing
    adjust === true && return "bonferroni"
    adjust === false && return "none"
    try
        return _matcharg(adjust, _PADJ)
    catch
        throw(ArgumentError("Unknown 'adjust' method specified (see 'help(p.adjust)' for options)."))
    end
end

# hypothesis labels of a contrast matrix (R: the loop building `hyp`)
function _hyp(M, rhs, names, d)
    m = size(M, 1)
    hyp = String[]
    for j in 1:m
        Mj = [_rround(v, d) for v in M[j, :]]
        sel = Mj .!= 0
        h = join([_rnum(Mj[i]) * "*" * names[i] for i in findall(sel)], " + ")
        h = replace(h, "1*" => ""); h = replace(h, "+ -" => "- ")
        push!(hyp, h)
    end
    if all(rhs .== 0)
        hyp = hyp .* " = 0"
    elseif length(unique(rhs)) == 1
        hyp = hyp .* (" = " .* _rnum(_rround(rhs[1], d)))
    else
        hyp = hyp .* (" = " .* [_rfmtx(v, d) for v in rhs])
    end
    return RmaList(NamedTuple{(Symbol("1"),)}((hyp,)), "data.frame")
end
_rround(v, d) = round(v; digits=d)

_expand1(v, m) = v isa Number ? fill(float(v), m) : (length(v) == 1 ? fill(float(v[1]), m) : collect(Float64, v))

function _numdesign(M, name)
    M isa AbstractString && throw(ArgumentError("Argument '$name' must be a numeric vector/matrix."))
    M isa Number && (M = [M])
    M isa AbstractVector ? reshape(Float64.(M), 1, :) : Float64.(M)
end

"""
    anova(x::Rma; btt, X, att, Z, rhs, adjust, digits, fixed, test, L, abbrev) -> AnovaWald
    anova(x1, x2; refit=false, df, test="LRT") -> AnovaLRT
    anova(x1, x2, more...; refit=false, df, test="LRT") -> AnovaLRT

Wald-type test of the coefficients `btt` (and, for location-scale models, of the scale coefficients `att`), of linear contrasts of
the location (`X`) or scale coefficients (`Z`), or a likelihood ratio test of two nested models (R: `anova.rma`).

- `more`: after two models, further models (or other values) given by position. As in R they are matched, in this order, to `btt`, `X`, `att`, `Z`, `rhs`, `adjust`, `digits` and `refit`. With two models R does not use `btt`, `X` and `rhs`, so `anova(m1, m2, m3)` is the comparison of `m1` and `m2`; a fifth or sixth model stops unless the first model is a location-scale model, and a model in the place of `adjust` or `digits` stops, with R's messages.
"""
# a 'list' in R: a vector whose elements are themselves vectors (of coefficient numbers or names); R's list(2, 3:4)
# is written [2, 3:4] (or [[2], 3:4])
_is_spec_list(v) = v isa AbstractVector && !isempty(v) && any(e -> e isa AbstractVector, v) &&
                   all(e -> e isa Union{AbstractVector,Real,AbstractString}, v)

# R: `if (is.character(btt) && length(btt) > 1L) btt <- as.list(btt)`: several names are one test per name; one name in
# a vector (an element of such a list) is that name. A tuple is read as R's list.
function _btt_names_spec(b)
    b isa Tuple && (b = Any[e isa AbstractVector ? e : [e] for e in b])
    if b isa AbstractVector && !isempty(b) && all(e -> e isa AbstractString, b)
        return length(b) == 1 ? String(b[1]) : Any[[String(e)] for e in b]
    end
    return b
end

function anova(x::Rma; btt=nothing, X=nothing, att=nothing, Z=nothing, rhs=nothing, adjust=nothing, digits=nothing,
               refit::Bool=false, fixed::Bool=false, L=nothing, abbrev::Bool=false, test=nothing, df=nothing, _cs=_cs_ctx(x))
    _ismhp(x) && throw(ArgumentError("Method not applicable to objects of class \"$(x isa RmaMh ? "rma.mh" : "rma.peto")\"."))
    btt = _btt_names_spec(btt); att = _btt_names_spec(att)
    # R: a list for 'btt' (or 'att') gives one Wald test per element, of class "list.anova.rma"
    if _is_spec_list(btt) || _is_spec_list(att)
        rhs === nothing || throw(ArgumentError("Cannot use 'rhs' argument when specifying a list for '$(_is_spec_list(btt) ? "btt" : "att")'."))
        return anova_list(x; btt=btt, att=att, adjust=adjust, digits=digits, fixed=fixed, _cs=_cs)
    end
    ls = x isa RmaLs
    L === nothing || (X = L)
    dg = _rdigits_arg(digits, x)
    att !== nothing && !ls && throw(ArgumentError("Can only specify 'att' for location-scale models."))
    Z !== nothing && !ls && throw(ArgumentError("Can only specify 'Z' for location-scale models."))
    adj = _adjmethod(adjust)
    tt = x.test in ("knha", "adhoc", "t")
    ex(extra...) = merge(NamedTuple(extra), (digits=dg,))
    if X === nothing && Z === nothing
        if ls && att !== nothing
            btt !== nothing && throw(ArgumentError("Can only specify either 'btt' or 'att', but not both."))
            a = att isa AbstractString && fixed ? findall(==(att), x.alphanames) : _set_btt(att, x.q, x.Z_int_incl, x.alphanames)
            m = length(a)
            rh = rhs === nothing ? zeros(m) : _expand1(rhs, m)
            length(rh) == m || throw(ArgumentError("Length of 'rhs' ($(length(rh))) does not match the number of coefficients tested ($m)."))
            al = copy(x.alpha); al[a] .-= rh
            QS = try _wald_form(al[a], x.va[a, a]) catch; NaN end
            if tt
                QS /= m; QSdf = (m, x.QSdf[2]); QSp = _pf_upper(QS, m, QSdf[2])
            else
                QSdf = (m, missing); QSp = _pchisq_upper(QS, m)
            end
            adj === nothing || (QSp = _padjust([QSp], adj)[1])
            return AnovaWald(_na(QS), QSdf, _na(QSp), Float64[], Float64[], Float64[], Float64[], copy(a), m, "Wald.att",
                             ex(:QS => _na(QS), :QSdf => QSdf, :QSp => _na(QSp), :att => a, :k => x.k, :q => x.q, :test => x.test))
        end
        b = if btt === nothing
            x.btt
        elseif btt isa AbstractString
            # R: grep(btt, Xnames, fixed = fixed): a regular expression, or a plain substring with fixed=TRUE
            pat = fixed ? String(btt) : _rregex(btt)
            r = findall(n -> occursin(pat, n), x.coefnames)
            isempty(r) && throw(ArgumentError("Cannot identify coefficient(s) corresponding to the specified 'btt' string."))
            r
        else
            _set_btt(btt, x.p, x.int_incl, x.coefnames)
        end
        m = length(b)
        rh = rhs === nothing ? zeros(m) : _expand1(rhs, m)
        length(rh) == m || throw(ArgumentError("Length of 'rhs' ($(length(rh))) does not match the number of coefficients tested ($m)."))
        beta = copy(_betav(x)); beta[b] .-= rh
        if _cs !== nothing
            # R: a robust.rma object from clubSandwich = TRUE: Wald_test(constraints = constrain_zero(btt)) afresh (robust_cs.jl)
            QM, QMdf, QMp = _cs_anova_btt(_cs, beta, b)
        else
        QM = try _wald_form(beta[b], x.vb[b, b]) catch; NaN end
        if tt
            QM /= m; QMdf = (m, x.QMdf[2])
            # R: pf() with df2 = 0 returns NaN (warning "NaNs produced"; no warning for an NA statistic)
            QMp = QMdf[2] > 0 ? _pf_upper(QM, m, QMdf[2]) : (isnan(QM) || @warn("NaNs produced"); NaN)
        else
            QMdf = (m, missing); QMp = _pchisq_upper(QM, m)
        end
        end
        adj === nothing || (QMp = _padjust([QMp], adj)[1])
        return AnovaWald(_na(QM), QMdf, _na(QMp), Float64[], Float64[], Float64[], Float64[], copy(b), m, "Wald.btt",
                         ex(:k => x.k, :p => x.p, :test => x.test, :class_f => _anova_rclass(x)))
    end
    if ls && Z !== nothing
        X !== nothing && throw(ArgumentError("Can only specify either 'X' or 'Z', but not both."))
        Zm = _numdesign(Z, "Z")
        (x.Z_int_incl && size(Zm, 2) == x.q - 1) && (Zm = hcat(ones(size(Zm, 1)), Zm))
        size(Zm, 2) == x.q || throw(ArgumentError("Length or number of columns of 'Z' ($(size(Zm, 2))) does not match the number of scale coefficients ($(x.q))."))
        m = size(Zm, 1)
        rh = rhs === nothing ? zeros(m) : _expand1(rhs, m)
        length(rh) == m || throw(ArgumentError("Length of 'rhs' ($(length(rh))) does not match the number of linear combinations ($m)."))
        Za = Zm * x.alpha .- rh
        vZa = Zm * x.va * Zm'
        se = sqrt.(diag(vZa)); zval = Za ./ se
        dfa = x.ddf_alpha
        pval = tt ? [(!(dfa isa Missing) && dfa > 0) ? _pt_two_sided(z, dfa) : NaN for z in zval] : [_pnorm_two_sided(z) for z in zval]
        QS = NaN; QSp = NaN; QSdf = nothing
        if rank(Zm) == m
            QS = try _wald_form(Za, vZa) catch; NaN end
            if tt
                QS /= m; QSdf = (m, x.QSdf[2]); QSp = (!(QSdf[2] isa Missing) && QSdf[2] > 0) ? _pf_upper(QS, m, QSdf[2]) : NaN
            else
                QSdf = (m, missing); QSp = _pchisq_upper(QS, m)
            end
        end
        QSdf === nothing && throw(ErrorException("object 'QSdf' not found"))
        hyp = _hyp(Zm, rh, x.alphanames, dg.est)
        adj === nothing || (pval = _padjust(pval, adj))
        return AnovaWald(_na(QS), QSdf, _na(QSp), Za, se, zval, pval, nothing, m, "Wald.Za",
                         ex(:QS => _na(QS), :QSdf => QSdf, :QSp => _na(QSp), :hyp => hyp, :Za => Za, :k => x.k, :q => x.q,
                            :test => x.test, :ddf => dfa))
    end
    Xm = _numdesign(X, "X")
    (x.int_incl && size(Xm, 2) == x.p - 1) && (Xm = hcat(ones(size(Xm, 1)), Xm))
    size(Xm, 2) == x.p || throw(ArgumentError("Length or number of columns of 'X' ($(size(Xm, 2))) does not match the number of $(ls ? "location" : "model") coefficients ($(x.p))."))
    m = size(Xm, 1)
    _cs === nothing || return _cs_anova_X(x, _cs, Xm, _betav(x), rhs, adj, dg, abbrev)   # R: robust.rma from clubSandwich = TRUE (robust_cs.jl)
    ddf = if tt
        dd = x.ddf; dd isa Missing ? fill(missing, m) : fill(dd, m)
    else
        fill(missing, m)
    end
    rh = rhs === nothing ? zeros(m) : _expand1(rhs, m)
    length(rh) == m || throw(ArgumentError("Length of 'rhs' ($(length(rh))) does not match the number of linear combinations ($m)."))
    Xb = Xm * _betav(x) .- rh
    vXb = Xm * x.vb * Xm'
    se = sqrt.(diag(vXb)); zval = Xb ./ se
    pval = tt ? [(!(d isa Missing) && d > 0) ? _pt_two_sided(z, d) : NaN for (z, d) in zip(zval, ddf)] : [_pnorm_two_sided(z) for z in zval]
    QM = NaN; QMp = NaN; QMdf = (m, missing)
    qmdf_na = true
    if rank(Xm) == m
        qmdf_na = false
        QM = try _wald_form(Xb, vXb) catch; NaN end
        if tt
            QM /= m; QMdf = (m, minimum(skipmissing(ddf))); QMp = QMdf[2] > 0 ? _pf_upper(QM, m, QMdf[2]) : NaN
        else
            QMdf = (m, missing); QMp = _pchisq_upper(QM, m)
        end
    end
    hyp = _hyp(Xm, rh, x.coefnames, dg.est)
    abbrev && (hyp = RmaList(NamedTuple{(Symbol("1"),)}((replace.(replace.(hyp[Symbol("1")], "factor(" => ""), ")" => ""),)), "data.frame"))
    adj === nothing || (pval = _padjust(pval, adj))
    qmdf_na && (QMdf = missing)
    return AnovaWald(_na(QM), QMdf, _na(QMp), Xb, se, zval, pval, nothing, m, "Wald.Xb",
                     ex(:hyp => hyp, :k => x.k, :p => x.p, :test => x.test, :ddf => ddf, :QMdf_na => qmdf_na))
end

# R: a fit given as 'digits' is a list whose elements se, test, pval, ... are matched by name into the digits vector (.get.digits); the
# check `res["pval"] <= 1` then stops unless the fit has exactly one coefficient p-value. Where R goes on, it carries a broken digits
# list; that is not copied: the digits stored with the first model are used.
function _anova_digits_model(digits)
    digits isa Rma || return digits
    length(digits.pval) == 1 || throw(ErrorException("'list' object cannot be coerced to type 'double'"))
    nothing
end

# R (anova.rma), before the two models are looked at: 'digits' is resolved, then 'att' and 'Z' are refused unless the first model is
# a location-scale model, then 'adjust' must be a p.adjust method.
function _anova2_rchecks(object; att=nothing, Z=nothing, adjust=nothing, kwargs...)
    att !== nothing && !(object isa RmaLs) && throw(ArgumentError("Can only specify 'att' for location-scale models."))
    Z !== nothing && !(object isa RmaLs) && throw(ArgumentError("Can only specify 'Z' for location-scale models."))
    (adjust === nothing || adjust isa Bool || adjust isa AbstractString) || throw(ArgumentError("Unknown 'adjust' method specified (see 'help(p.adjust)' for options)."))
    _adjmethod(adjust)
    nothing
end

# R: anova.rma(object, object2, btt, X, att, Z, rhs, adjust, digits, refit = FALSE, ...). More than two models (or any other values)
# given by position are matched, in this order, to the formal arguments after 'object2' that are not given by name; what is left
# over goes to '...' and is disregarded with R's warning. With two models R does not use btt, X and rhs, so
# anova(m1, m2, m3) is the comparison of m1 and m2; att and Z stop unless m1 is a location-scale model; a model that lands on
# adjust or digits stops; a model that lands on refit stops only where R evaluates `if (refit)`.
const _ANOVA_FORMALS = (:btt, :X, :att, :Z, :rhs, :adjust, :digits, :refit)
struct _RefitProbe <: Logging.AbstractLogger; inner::Logging.AbstractLogger; hit::Base.RefValue{Bool}; end
Logging.min_enabled_level(l::_RefitProbe) = min(Logging.Warn, Logging.min_enabled_level(l.inner))
Logging.shouldlog(l::_RefitProbe, a...) = true
function Logging.handle_message(l::_RefitProbe, level, msg, _module, group, id, file, line; kw...)
    (level == Logging.Warn && startswith(string(msg), "REML comparisons not meaningful")) && (l.hit[] = true; return nothing)
    (level >= Logging.min_enabled_level(l.inner) && Logging.shouldlog(l.inner, level, _module, group, id)) &&
        Logging.handle_message(l.inner, level, msg, _module, group, id, file, line; kw...)
    nothing
end
function anova(object::Rma, object2, more, rest...; kwargs...)
    kw = Dict{Symbol,Any}(kwargs)
    free = Symbol[f for f in _ANOVA_FORMALS if !haskey(kw, f)]
    pos = (more, rest...)
    for i in 1:min(length(pos), length(free)); kw[free[i]] = pos[i]; end
    nextra = length(pos) - min(length(pos), length(free))
    # R: .chkclass(object) comes first; the two-model methods raise R's text for these classes
    (_ismhp(object) || object isa RmaGlmm) && return anova(object, object2)
    haskey(kw, :digits) && (kw[:digits] = _anova_digits_model(kw[:digits]))
    nextra == 1 && @warn "Extra argument ('') disregarded."
    nextra > 1 && @warn "Extra arguments ('') disregarded."
    _anova2_rchecks(object; kw...)
    object2 isa Rma || throw(ArgumentError("Argument 'object2' must be an object of class \"rma\"."))
    rf = get(kw, :refit, false)
    (rf isa Real && !(rf isa Bool) && !isnan(rf)) && (rf = kw[:refit] = rf != 0)      # R: if (1) is TRUE
    if !(rf isa Bool)                      # R evaluates `if (refit)` only for an LRT of REML fits with different fixed effects
        kw[:refit] = false
        probe = _RefitProbe(Logging.current_logger(), Ref(false))
        res = with_logger(() -> anova(object, object2; kw...), probe)
        probe.hit[] && throw(ErrorException(rf isa Rma ? "the condition has length > 1" : "argument is not interpretable as logical"))
        return res
    end
    return anova(object, object2; kw...)
end

function anova(object::Rma, object2::Rma; refit::Bool=false, df=nothing, test=nothing, digits=nothing, kwargs...)
    _ismhp(object) && throw(ArgumentError("Method not applicable to objects of class \"$(object isa RmaMh ? "rma.mh" : "rma.peto")\"."))
    digits = _anova_digits_model(digits); _anova2_rchecks(object; kwargs...)
    (_ismhp(object2)) && throw(ArgumentError("Function not applicable to objects of class \"rma.mh\" or \"rma.peto\"."))
    (typeof(object) === typeof(object2) && (!(object isa RmaUni) || _uni_rclass(object) == _uni_rclass(object2))) || throw(ArgumentError("Class of 'object' must be the same as class of 'object2'."))
    tst = test === nothing ? "LRT" : _matcharg(test, ["LRT", "Wald"])
    dg = _rdigits_arg(digits, object)
    mf, mr = object, object2
    parms_f, parms_r = mf.parms, mr.parms
    df === nothing && parms_f == parms_r && throw(ArgumentError("Models have the same number of parameters."))
    if df === nothing && parms_f < parms_r
        mf, mr = object2, object
        parms_f, parms_r = mf.parms, mr.parms
    end
    (mf.yi == mr.yi && mf.vi == mr.vi) || throw(ArgumentError("The observed outcomes and/or sampling variances are not equal in the full and reduced model."))
    (tst == "Wald" && mf.method != mr.method) && throw(ArgumentError("Full and reduced model must use the same 'method' for the model fitting."))
    (_isFE(mf.method) && !_isFE(mr.method)) && throw(ArgumentError("Full model uses a fixed- and reduced model uses a random/mixed-effects model."))
    if (mf.method == "ML" && mr.method == "REML") || (mr.method == "ML" && mf.method == "REML")
        throw(ArgumentError("Mismatch between the use of $(mf.method) and $(mr.method) estimation in the full versus reduced model."))
    end
    (tst == "LRT" && (!(_isFE(mf.method) || mf.method in ("ML", "REML")) || !(_isFE(mr.method) || mr.method in ("ML", "REML")))) &&
        @warn "LRTs should be based on ML/REML estimation."
    if tst == "LRT" && mf.method == "REML" && mf.X != mr.X
        if refit
            refitml(m) = with_logger(NullLogger()) do
                m isa RmaLs && return update(m; method="ML")        # R: update(model, method="ML") for non-rma.uni models
                rma_uni(m.yi, m.vi; weights=m.weights, mods=m.X, intercept=false, method="ML", weighted=m.weighted,
                        test=m.test, level=m.level, tau2=m.tau2_fix ? m.tau2 : nothing, control=m.user_control, skipr2=true)
            end
            mf = try refitml(mf) catch; throw(ErrorException("Refitting the full model with ML estimation failed.")) end
            mr = try refitml(mr) catch; throw(ErrorException("Refitting the reduced model with ML estimation failed.")) end
            parms_f, parms_r = mf.parms, mr.parms
        else
            @warn "REML comparisons not meaningful for models with different fixed effects\n(use 'refit=TRUE' to refit both models based on ML estimation)."
        end
    end
    if tst == "Wald"
        btt = setdiff(mf.coefnames, mr.coefnames)
        isempty(btt) && throw(ArgumentError("Full and reduced models appear to contain the same moderators."))
        isempty(setdiff(mr.coefnames, mf.coefnames)) || throw(ArgumentError("There are coefficients in the reduced model that are not in the full model."))
        return anova(mf; btt=[findfirst(==(b), mf.coefnames) for b in btt], digits=digits)
    end
    # pseudo R^2 (R: NA, and no tau^2, for rma.ls models)
    if mf isa RmaLs
        R2 = NaN
    elseif _isFE(mf.method)
        lmw(m) = m.weighted ? (m.weights === nothing ? 1 ./ m.vi : m.weights) : ones(m.k)
        s2f = _lm_sigma2(mf.yi, mf.X, lmw(mf)); s2r = _lm_sigma2(mr.yi, mr.X, lmw(mr))
        R2 = 100 * max(0.0, (s2r - s2f) / s2r)
    elseif mr.tau2 == 0
        R2 = 0.0
    else
        R2 = 100 * max(0.0, (mr.tau2 - mf.tau2) / mr.tau2)
    end
    if df === nothing
        pdiff = parms_f - parms_r
    else
        parms_f += df; pdiff = df
    end
    col = mf.method == "REML" ? :REML : :ML
    fsf = getproperty(mf.fit_stats, col); fsr = getproperty(mr.fit_stats, col)
    LRT = max(0.0, fsr[2] - fsf[2])
    pval = _pchisq_upper(LRT, pdiff)
    lsm = mf isa RmaLs
    return AnovaLRT(copy(fsf), copy(fsr), parms_f, parms_r, LRT, pval, mf.QE, mr.QE, lsm ? NaN : mf.tau2, lsm ? NaN : mr.tau2, R2, mf.method,
                    (class_f=lsm ? ["rma.ls", "rma.uni", "rma"] : mf isa RmaUni ? _uni_rclass(mf) : ["rma.uni", "rma"], digits=dg, type="LRT"))
end

# R: .get.digits(digits = digits, xdigits = x$digits, dmiss = missing(digits)): the digits stored with the fit are the
# default, and an explicit `digits` is applied on top of them
function _rdigits_arg(d, x)
    # R: an unnamed numeric vector acts through its first value only; NA gives R's error from .get.digits()
    d isa AbstractVector && !(d isa AbstractVector{<:Pair}) && !isempty(d) && eltype(d) <: Union{Real,Missing} && (d = d[1])
    (d === missing || (d isa AbstractFloat && isnan(d))) && throw(ErrorException("missing value where TRUE/FALSE needed"))
    xd = try _fit_digits(x) catch; nothing end
    # _dig_nt: one number or an unnamed vector (its first value) sets all nine; names are matched as by R's pmatch()
    r = merge(_RDIGITS, something(_dig_nt(xd), (;)), something(_dig_nt(d), (;)))
    return r.pval <= 1 ? merge(r, (pval=2,)) : r
end

# R: the 'digits' element of a list.rma result: the named vector of nine values that .get.digits() returns (est, se, test,
# pval, ci, var, sevar, fit, het), held as nine numbers in that order
_digits9(d, x) = Float64[v for v in values(_rdigits_arg(d, x))]

# R: the default study labels are the whole numbers 1..k, not text
function _rslab(slab_null::Bool, slab)
    slab_null || return slab
    n = [s isa AbstractString ? tryparse(Int, s) : s for s in slab]
    return any(isnothing, n) ? slab : Int[v for v in n]
end

# ---------------------------------------------------------------- common helpers

"R-style named list returned by the result methods (class `cls`, e.g. \"list.rma\"); fields are read with `x.name`."
struct RmaList
    nt::NamedTuple
    cls::String
end
RmaList(nt::NamedTuple) = RmaList(nt, "list.rma")
function Base.getproperty(x::RmaList, s::Symbol)
    (s === :nt || s === :cls) && return getfield(x, s)
    nt = getfield(x, :nt)
    haskey(nt, s) && return nt[s]
    getfield(x, :cls) == "infl.rma.uni" && haskey(nt.inf, s) && return nt.inf[s]   # influence(x).slab etc.
    throw(KeyError(s))
end
Base.propertynames(x::RmaList, private::Bool=false) = (keys(getfield(x, :nt))..., (private ? (:nt, :cls) : ())...)
Base.keys(x::RmaList) = keys(getfield(x, :nt))
Base.haskey(x::RmaList, s::Symbol) = haskey(getfield(x, :nt), s)
Base.getindex(x::RmaList, s::Symbol) = getfield(x, :nt)[s]
Base.getindex(x::RmaList, s::AbstractString) = getfield(x, :nt)[Symbol(replace(s, "." => "_"))]
Base.length(x::RmaList) = length(getfield(x, :nt))
Base.iterate(x::RmaList, st...) = iterate(getfield(x, :nt), st...)

# rma.mh / rma.peto (defined later, in rma_mh_peto.jl): tested at run time
const RmaAny = Rma
_ismhp(x) = x isa RmaMh || x isa RmaPeto

# R: UseMethod() found no method for the class of the model ("c('rma.mh', 'rma')"); rma.mv has no blup, leave1out, cumul or influence method
# (robust() of an rma.mv fit has the classes c("robust.rma", "rma", "rma.mv"))
_is_robust_mv(x) = x isa RmaMv && x.robust !== nothing
# R: coefficients without any name (mods = a matrix without column names, intercept = FALSE) have names(coef(x)) NULL, but the
# printed table and coef(summary(x)) are data frames whose row names default to "1", "2", ...
_rowdisp(rn) = !isempty(rn) && all(isempty, rn) ? string.(1:length(rn)) : rn
_r_nomethod_msg(x, fn) = _is_robust_mv(x) ? "no applicable method for '$fn' applied to an object of class \"c('robust.rma', 'rma', 'rma.mv')\"" :
    "no applicable method for '$fn' applied to an object of class \"c('" *
    (x isa RmaMh ? "rma.mh" : x isa RmaPeto ? "rma.peto" : x isa RmaMv ? "rma.mv" : "rma.glmm") * "', 'rma')\""
# R: rstandard(), rstudent() and dfbetas() of a robust.rma object stop in .chkclass(notav = "robust.rma")
_chk_notrobust_mv(x) = _is_robust_mv(x) && throw(ArgumentError("Method not available for objects of class \"robust.rma\"."))

# R: match.arg(type, choices) (exact or unique partial match)
function _matcharg(a, choices)
    s = String(a)
    s in choices && return s
    m = [c for c in choices if startswith(c, s)]
    length(m) == 1 && s != "" && return m[1]
    throw(ArgumentError("'arg' should be one of " * join(["“" * c * "”" for c in choices], ", ")))
end

# R: options(na.action) -> :omit | :exclude | :pass | :fail
function _naact(a)
    s = replace(String(a), "na." => "")
    s in ("omit", "exclude", "pass", "fail") || throw(ArgumentError("Unknown 'na.action' specified under options()."))
    return Symbol(s)
end

_betav(x) = x.beta isa Number ? [float(x.beta)] : collect(Float64, x.beta)

# result of length k (non-NA studies) -> k.f vector (NA expanded) according to na.action; fail if NAs
function _expand_na(v, x, na_action)
    na = _naact(na_action)
    na == :omit && return v
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    out = fill(NaN, x.k_f); out[x.not_na] = v; out
end
_slab_out(x, na_action) = _naact(na_action) == :omit ? _slabs(x)[x.not_na] : _slabs(x)
# a k.f-length vector (already containing NAs) -> according to na.action
function _select_f(v, x, na_action)
    na = _naact(na_action)
    na == :omit && return v[x.not_na]
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    na == :exclude && return [x.not_na[i] ? v[i] : NaN for i in eachindex(v)]
    return v
end

# ---------------------------------------------------------------- hatvalues / weights / residuals

function _hatmatrix(x::UniLike)
    if x.weighted
        if x.weights === nothing
            wv = 1 ./ (x.vi .+ x.tau2)
            return x.X * _invcalc(x.X, wv) * (x.X' * Diagonal(wv))
        else
            return x.X * _invcalc(x.X, x.weights) * (x.X' * Diagonal(x.weights))
        end
    else
        return x.X * (_invcalc(x.X, ones(x.k)) * x.X')
    end
end

"""
    hatvalues(x; type="diagonal", na_action="na.omit")

Diagonal of the hat matrix (default) or the full matrix (`type="matrix"`). Translation of `hatvalues.rma.uni`.
"""
function hatvalues(x::Rma; type="diagonal", na_action="na.omit")
    _ismhp(x) && throw(ArgumentError(_r_nomethod_msg(x, "hatvalues")))
    type = _matcharg(type, ("diagonal", "matrix"))
    na = _naact(na_action)
    H = _hatmatrix(x)
    if type == "diagonal"
        hii = fill(NaN, x.k_f)
        hii[x.not_na] = diag(H)
        hii = [h > 1 - 10 * eps(Float64) ? 1.0 : h for h in hii]
        na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
        return na == :omit ? hii[x.not_na] : hii
    end
    Hf = fill(NaN, x.k_f, x.k_f)
    Hf[x.not_na, x.not_na] = H
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    return na == :omit ? Hf[x.not_na, x.not_na] : Hf
end

function _wvec_mhpeto(x)
    o = x.outdat
    if x isa RmaPeto
        n1 = o.ai .+ o.bi; n2 = o.ci .+ o.di; Ni = o.ai .+ o.bi .+ o.ci .+ o.di
        xt = o.ai .+ o.ci; yt = o.bi .+ o.di
        return xt .* yt .* (n1 ./ Ni) .* (n2 ./ Ni) ./ (Ni .- 1)
    end
    if x.measure in ("RR", "OR", "RD")
        Ni = o.ai .+ o.bi .+ o.ci .+ o.di
        x.measure == "OR" && return (o.bi ./ Ni) .* o.ci
        x.measure == "RR" && return (o.ci ./ Ni) .* (o.ai .+ o.bi)
        return ((o.ai .+ o.bi) ./ Ni) .* (o.ci .+ o.di)
    end
    Ti = o.t1i .+ o.t2i
    x.measure == "IRR" && return (o.x2i ./ Ti) .* o.t1i
    return (o.t1i ./ Ti) .* o.t2i
end
"""
    weights(x; type="diagonal", na_action="na.omit") -> Vector | Matrix

Weights in percent (`type="diagonal"`) or the weight matrix (R: `weights.rma.uni`, `weights.rma.mh`, `weights.rma.peto`).
"""
function weights(x::Rma; type="diagonal", na_action="na.omit")
    type = _matcharg(type, ("diagonal", "matrix"))
    na = _naact(na_action)
    if _ismhp(x)
        wi = _wvec_mhpeto(x)
    elseif x.weighted
        wi = x.weights === nothing ? 1 ./ (x.vi .+ x.tau2) : x.weights
    else
        wi = fill(1 / x.k, x.k)
    end
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in weights."))
    if type == "diagonal"
        w = fill(NaN, x.k_f); w[x.not_na] = wi ./ sum(wi) .* 100
        return na == :omit ? w[x.not_na] : w
    end
    W = fill(NaN, x.k_f, x.k_f); W[x.not_na, x.not_na] = Diagonal(wi)
    return na == :omit ? W[x.not_na, x.not_na] : W
end

"""
    rstandard(x; type="marginal", digits, na_action="na.omit") -> RmaList (resid, se, z, slab)
"""
function rstandard(x::Rma; type="marginal", digits=nothing, na_action="na.omit")
    _ismhp(x) && return _rstandard_mhp(x; digits=digits, na_action=na_action)
    _chk_notrobust_uni(x)
    type = _matcharg(type, ("marginal", "conditional"))
    na = _naact(na_action)
    (type == "conditional" && (x.weights !== nothing || !x.weighted)) &&
        throw(ArgumentError("Extraction of conditional residuals not available for models with non-standard weights."))
    H = _hatmatrix(x)
    ImH = Matrix(I, x.k, x.k) - H
    if type == "marginal"
        ei = x.yi .- x.X * x.beta
        ei = [abs(e) < 100 * eps(Float64) ? 0.0 : e for e in ei]
        ve = ImH * x.M * ImH'
        sei = sqrt.(diag(ve))
    else
        li = x.tau2 ./ (x.tau2 .+ x.vi)
        pred = li .* x.yi .+ (1 .- li) .* (x.X * x.beta)
        ei = x.yi .- pred
        sei = sqrt.(x.vi .^ 2 .* 1 ./ (x.vi .+ x.tau2) .* (1 .- diag(H)))
    end
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    return RmaList((resid=_expand_na(ei, x, na), se=_expand_na(sei, x, na), z=_expand_na(ei ./ sei, x, na),
                    slab=_rslab(hasproperty(x, :slab_null) && x.slab_null === true, _slab_out(x, na)), digits=_digits9(digits, x)), "list.rma")
end
# rma.mh / rma.peto: Pearson-type residuals of the individual yi
function _rstandard_mhp(x; digits=nothing, na_action="na.omit")
    na = _naact(na_action)
    resid = x.yi_f .- x.beta
    resid = [abs(r) < 100 * eps(Float64) ? 0.0 : r for r in resid]
    se = sqrt.(x.vi_f); z = resid ./ se
    na == :fail && any(.!x.not_na_yivi) && throw(ErrorException("Missing values in results."))
    sel(v) = na == :omit ? v[x.not_na_yivi] : v
    return RmaList((resid=sel(resid), se=sel(se), z=sel(z), slab=_rslab(hasproperty(x, :slab_null) && x.slab_null === true, sel(_slabs(x))), digits=_digits9(digits, x)), "list.rma")
end

# ---------------------------------------------------------------- coef, vcov, fitted, residuals, nobs, df.residual, fit statistics

"""
    coef(x) -> Vector | NamedTuple

Model coefficients (R: `coef.rma`); location-scale models give `(beta, alpha)`.
"""
function coef(x::RmaAny; type=nothing)
    b = _betav(x)
    (type !== nothing && String(type) == "beta") && return b
    if x isa RmaLs
        (type !== nothing && String(type) == "alpha") && return copy(x.alpha)
        return (beta=b, alpha=copy(x.alpha))
    end
    if x isa RmaUniSelmodel
        # R: coefs$delta <- c(object$delta), named "delta" (one) or "delta.1", "delta.2", ...
        (type !== nothing && String(type) == "delta") && return copy(x.delta)
        return (beta=b, delta=copy(x.delta))
    end
    return b
end

"""
    vcov(x; type="fixed", na_action="na.omit")

Variance-covariance matrix of the coefficients (`"fixed"`, `"beta"`, `"alpha"`), of the marginal distribution of the
observed outcomes (`"obs"`, `"marginal"`), of the fitted values (`"fitted"`) or of the residuals (`"resid"`).
"""
function vcov(x::RmaAny; type="fixed", na_action="na.omit")
    type = _matcharg(type, ("fixed", "beta", "alpha", "delta", "obs", "marginal", "fitted", "resid"))
    na = _naact(na_action)
    vb = copy(x.vb)                                     # changing the result must not change the fit
    if type == "fixed"
        return x isa RmaLs ? (beta=vb, alpha=copy(x.va)) : x isa RmaUniSelmodel ? (beta=vb, delta=copy(x.vd)) : vb
    elseif type == "beta"
        return vb
    elseif type == "alpha"
        x isa RmaLs || throw(ArgumentError("Can only extract var-cov matrix of alpha coefficients for location-scale models."))
        return copy(x.va)
    elseif type == "delta"
        x isa RmaUniSelmodel || throw(ArgumentError("Can only extract var-cov matrix of delta coefficients for selection models."))
        return copy(x.vd)
    elseif type in ("obs", "marginal")
        (_ismhp(x) || x isa RmaGlmm) && throw(ArgumentError("Extraction of marginal var-cov matrix not available for objects of this class."))
        out = fill(NaN, x.k_f, x.k_f); out[x.not_na, x.not_na] = x.M
        na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in data."))
        na == :omit && (out = out[x.not_na, x.not_na])
        return out
    elseif type == "fitted"
        out = x.X_f * vb * x.X_f'
        na == :omit && return out[x.not_na, x.not_na]
        if na == :exclude || na == :pass
            out[.!x.not_na, :] .= NaN; out[:, .!x.not_na] .= NaN
        end
        return out
    else  # resid
        # R: hatvalues() has no method for rma.mh and rma.peto, and that for rma.uni refuses a selection model
        _ismhp(x) && throw(ArgumentError(_r_nomethod_msg(x, "hatvalues")))
        x isa RmaUniSelmodel && throw(ArgumentError("Method not available for objects of class \"rma.uni.selmodel\"."))
        x isa RmaGlmm && _glmm_noapplicable("hatvalues")    # R: hatvalues() has no method for rma.glmm
        # R: robust.rma objects stop; an rma.mv fit takes its own hat matrix (hatvalues.rma.mv)
        ((x isa RmaMv && x.robust !== nothing) || _is_robust_uni(x)) && throw(ArgumentError("Extraction of var-cov matrix of the residuals not available for objects of this type."))
        H = x isa RmaMv ? hatvalues(x; type="matrix") : invoke(hatvalues, Tuple{Rma}, x; type="matrix")
        ImH = Matrix(I, x.k, x.k) - H
        ve = ImH * x.M * ImH'
        na == :omit && return ve
        out = fill(NaN, x.k_f, x.k_f); out[x.not_na, x.not_na] = ve
        return out
    end
end

"""
    fitted(x; na_action="na.omit")
"""
function fitted(x::RmaAny; na_action="na.omit")
    na = _naact(na_action)
    out = x.X_f * _betav(x)
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    out = _select_f(out, x, na)
    if x isa RmaLs
        sc = _select_f(x.Z_f * x.alpha, x, na)
        return (location=out, scale=sc)
    end
    return out
end

"""
    residuals(x; type="response", na_action="na.omit")

Residuals: `"response"`, `"rstandard"`, `"rstudent"`, `"pearson"`, `"cholesky"` (R: `residuals.rma`).
"""
function residuals(x::RmaAny; type="response", na_action="na.omit")
    type = _matcharg(type, ("response", "rstandard", "rstudent", "pearson", "cholesky"))
    na = _naact(na_action)
    (_ismhp(x) && type == "pearson") && (type = "rstandard")
    # R: rstandard.rma.uni() and rstudent.rma.uni() refuse a selection model
    x isa RmaUniSelmodel && type in ("rstandard", "rstudent") && throw(ArgumentError("Method not available for objects of class \"rma.uni.selmodel\"."))
    if type == "rstandard"
        return collect(Float64, invoke(rstandard, Tuple{Rma}, x; na_action=na_action).z)
    elseif type == "rstudent"
        x isa RmaLs && throw(ArgumentError("Method not available for objects of class \"rma.ls\"."))
        return collect(Float64, invoke(rstudent, Tuple{Rma}, x; na_action=na_action).z)
    end
    local out
    if type == "response"
        out = x.yi_f .- x.X_f * _betav(x)
        out = [abs(o) < 100 * eps(Float64) ? 0.0 : o for o in out]
    elseif type == "pearson"
        out = x.yi_f .- x.X_f * _betav(x)
        out = [abs(o) < 100 * eps(Float64) ? 0.0 : o for o in out]
        se = fill(NaN, x.k_f); se[x.not_na] = sqrt.(diag(x.M))
        out = out ./ se
    else
        _ismhp(x) && throw(ArgumentError("Extraction of Cholesky residuals not available for objects of class \"rma.mh\", \"rma.peto\", or \"rma.glmm\"."))
        o = x.yi .- x.X * x.beta
        o = [abs(v) < 100 * eps(Float64) ? 0.0 : v for v in o]
        C = try
            cholesky(Symmetric(inv(cholesky(Symmetric(x.M)).L * cholesky(Symmetric(x.M)).U))).U
        catch
            throw(ErrorException("Could not take Cholesky decomposition of the marginal var-cov matrix."))
        end
        tmp = C * o
        out = fill(NaN, x.k_f); out[x.not_na] = tmp
    end
    return _select_f(out, x, na)
end

"""
    df_residual(x)

Residual degrees of freedom of a fitted model: the number of studies used in the fit minus the number of
model coefficients (`k - p`). Adapted from the R function `df.residual` for metafor models.

# Arguments
- `x`: a fitted model object (for example from `rma_uni`).

# Example
```julia
using Metafor
yi = [0.1, 0.4, -0.2, 0.3, 0.5]     # made-up effect sizes
vi = [0.04, 0.05, 0.03, 0.06, 0.04]
res = rma_uni(yi, vi)
df_residual(res)    # 4 = 5 studies - 1 coefficient
```
"""
df_residual(x::RmaAny) = x.k_eff - x.p_eff

"""
    nobs(x; all=false)
"""
function nobs(x::RmaAny; all::Bool=false)
    all || return x.k
    # R: sum(object$subset), which is 0 when no subset was given (a subset that keeps every study is not told apart from none)
    nsub = hasproperty(x, :ids) && x.ids != collect(1:x.k_all) ? length(x.ids) : 0
    return (studies=x.k, data=x.k_all, subset=nsub, not_na=sum(x.not_na),
            effective=x.k_eff, df_residual=x.k_eff - x.p_eff)
end

_reml_default(x, REML) = (REML === nothing || REML isa Rma) ? x.method == "REML" : Bool(REML)

# R: chksumyi = digest(as.vector(yi)) of every fit; fitstats(), AIC() and BIC() with several models warn when they differ
function _chk_same_data(ms)
    (length(ms) > 1 && all(o -> hasproperty(o, :yi), ms)) || return nothing
    y1 = ms[1].yi
    any(o -> !isequal(vec(o.yi), vec(y1)), ms[2:end]) && @warn "Models not all fitted to the same data."
    return nothing
end

"""
    fitstats(x, others...; REML=nothing) -> Matrix (5 x n)

Fit statistics `[logLik, deviance, AIC, BIC, AICc]` based on the ML or REML likelihood (REML by default for
`method = "REML"`, else ML), one column per model.
"""
function fitstats(x::RmaAny, others::RmaAny...; REML=nothing, names=nothing)
    reml = _reml_default(x, REML)
    _chk_same_data((x, others...))
    n = 1 + length(others)
    cn = n == 1 ? (names === nothing ? String[] : _model_names(names, 1)) : _model_names(names, n)
    return FitStats(hcat((reml ? o.fit_stats.REML : o.fit_stats.ML for o in (x, others...))...), map(copy, x.fit_stats), reml, cn)
end

# a 5 x n matrix (rows ll, dev, AIC, BIC, AICc) that also answers `.ML` / `.REML` with the stats of the first model
# (the shape the pilot tests use); behaves as an ordinary matrix otherwise
"""
    FitStats

Matrix returned by `fitstats(x, others...)`: a 5 x n matrix with rows logLik, deviance, AIC, BIC, AICc and
one column per model. It behaves as an ordinary matrix, and `.ML` / `.REML` give the ML and REML fit
statistics of the first model. Adapted from the R help page `fitstats.rma` ("fitstats" in metafor).

# Fields
- `m`: the 5 x n matrix of fit statistics.
- `first`: the ML and REML statistics of the first model.
- `reml`: whether the values are based on the REML (`true`) or ML (`false`) likelihood.

# Example
```julia
using Metafor
yi = [0.1, 0.4, -0.2, 0.3, 0.5]     # made-up effect sizes
vi = [0.04, 0.05, 0.03, 0.06, 0.04]
res = rma_uni(yi, vi)
f = fitstats(res)    # a FitStats, 5 x 1
f[3, 1]              # AIC
```
"""
struct FitStats <: AbstractMatrix{Float64}
    m::Matrix{Float64}
    first::NamedTuple
    reml::Bool
    names::Vector{String}        # column names (R: the argument names; `names=` keyword), empty for the default
end
FitStats(m, first, reml) = FitStats(m, first, reml, String[])
Base.size(f::FitStats) = size(getfield(f, :m))
Base.getindex(f::FitStats, i::Int, j::Int) = getfield(f, :m)[i, j]
Base.getindex(f::FitStats, i::Int) = getfield(f, :m)[i]
function Base.getproperty(f::FitStats, s::Symbol)
    (s === :ML || s === :REML) && return getfield(getfield(f, :first), s)
    return getfield(f, s)
end

"R's \"logLik\" value: a number (`value`) with the attributes `nall`, `nobs` and `df` of the fit."
struct LogLik <: Real
    value::Float64
    nall::Int
    nobs::Int
    df::Int
end
(::Type{T})(x::LogLik) where {T<:AbstractFloat} = T(x.value)
Base.float(x::LogLik) = x.value
Base.promote_rule(::Type{LogLik}, ::Type{T}) where {T<:Real} = promote_type(Float64, T)
for f in (:+, :-, :*, :/, :^, :(==), :<, :<=)
    @eval Base.$f(a::LogLik, b::LogLik) = $f(a.value, b.value)
end
Base.:-(x::LogLik) = -x.value
Base.abs(x::LogLik) = abs(x.value)
for f in (:isnan, :isinf, :isfinite, :signbit)
    @eval Base.$f(x::LogLik) = $f(x.value)
end
Base.hash(x::LogLik, h::UInt) = hash(x.value, h)
# what worked while logLik() gave a plain Float64: rounding (also to an integer type), sign() and the like
Base.round(x::LogLik, r::RoundingMode) = round(x.value, r)
Base.Int(x::LogLik) = Int(x.value)
Base.isinteger(x::LogLik) = isinteger(x.value)
Base.sign(x::LogLik) = sign(x.value)
for f in (:zero, :one)
    @eval Base.$f(::Type{LogLik}) = $f(Float64)
    @eval Base.$f(::LogLik) = $f(Float64)
end
Base.rtoldefault(::Type{LogLik}) = Base.rtoldefault(Float64)
Base.show(io::IO, x::LogLik) = show(io, x.value)
Base.show(io::IO, ::MIME"text/plain", x::LogLik) = print(io, "'log Lik.' ", _r_as_character(round(x.value; sigdigits=7)), " (df=", x.df, ")")
nobs(x::LogLik) = x.nobs

"""
    logLik(x; REML=nothing) -> LogLik
"""
function logLik(x::RmaAny; REML=nothing)
    reml = _reml_default(x, REML)
    return LogLik(reml ? x.fit_stats.REML[1] : x.fit_stats.ML[1], x.k_eff, x.k_eff - (reml ? x.p_eff : 0), x.parms)
end
"""
    deviance(x; REML=nothing)

Deviance (-2 times the log-likelihood, relative to a saturated model) of a fitted model. Adapted from the R
help page `fitstats.rma` and the generic `deviance` for metafor models.

# Arguments
- `x`: a fitted model object (for example from `rma_uni`).
- `REML`: `true` for the REML-based value, `false` for the ML-based value; the default (`nothing`) uses REML
  when the model was fitted with `method = "REML"` and ML otherwise.

# Example
```julia
using Metafor
yi = [0.1, 0.4, -0.2, 0.3, 0.5]     # made-up effect sizes
vi = [0.04, 0.05, 0.03, 0.06, 0.04]
res = rma_uni(yi, vi)
deviance(res)
deviance(res; REML = false)
```
"""
deviance(x::RmaAny; REML=nothing) = _reml_default(x, REML) ? x.fit_stats.REML[2] : x.fit_stats.ML[2]

"""
    ICTable

Result of `AIC(m1, m2, ...)` and `BIC(m1, m2, ...)` (R: a data frame with the columns `df` and `AIC`, `AICc` or `BIC`,
one row per model). `t.df` and `t.AIC` (or `t.AICc`, `t.BIC`) give the columns, and the REPL shows R's table. The
row names are the `names` keyword; R takes them from the argument names, which a Julia function cannot see, so the
default is `"1"`, `"2"`, ...
"""
struct ICTable
    df::Vector{Int}
    value::Vector{Float64}
    crit::String
    names::Vector{String}
end
function Base.getproperty(t::ICTable, s::Symbol)
    s === Symbol(getfield(t, :crit)) && return getfield(t, :value)
    return getfield(t, s)
end
Base.propertynames(t::ICTable, private::Bool=false) = (:df, Symbol(getfield(t, :crit)), :names)
Base.getindex(t::ICTable, s::Symbol) = getproperty(t, s)

# R: print.data.frame() of the table (columns formatted with 7 significant digits, row names left aligned)
function Base.show(io::IO, ::MIME"text/plain", t::ICTable)
    rn = getfield(t, :names)
    cn = ["df", getfield(t, :crit)]
    cols = [string.(getfield(t, :df)), _rformat_num(getfield(t, :value))]
    rw = maximum(length, rn)
    w = [max(length(cn[j]), maximum(length, cols[j])) for j in 1:2]
    println(io, repeat(" ", rw), join(" " * lpad(cn[j], w[j]) for j in 1:2))
    for i in eachindex(rn)
        print(io, rpad(rn[i], rw), join(" " * lpad(cols[j][i], w[j]) for j in 1:2))
        i < length(rn) && println(io)
    end
end
Base.show(io::IO, t::ICTable) = print(io, "ICTable(", getfield(t, :crit), ", ", length(getfield(t, :df)), " models)")

# row names of a table with one column or row per model (R: the argument names)
function _model_names(names, n)
    names === nothing && return string.(1:n)
    nm = String.(string.(collect(names)))
    length(nm) == n || throw(ArgumentError("Length of 'names' ($(length(nm))) does not match the number of models ($n)."))
    return nm
end

function _ic(x, others, correct, row, name; names=nothing)
    col(o) = x.method == "REML" ? o.fit_stats.REML : o.fit_stats.ML
    if isempty(others)
        return col(x)[correct ? 5 : row]
    end
    ms = (x, others...)
    _chk_same_data(ms)
    return ICTable([o.parms for o in ms], [col(o)[correct ? 5 : row] for o in ms], name, _model_names(names, length(ms)))
end
"""
    AIC(x, others...; k=2, correct=false)

Akaike information criterion of one or more fitted models. With several models it returns an [`ICTable`](@ref)
with the number of parameters (`df`) and the criterion for each, shown as R's data frame; `names` sets its row names. Adapted from the R help page
`fitstats.rma` and the generic `AIC` for metafor models.

# Arguments
- `x`: a fitted model object (for example from `rma_uni`).
- `others...`: further fitted models to compare.
- `k`: accepted for compatibility with R but not used; the penalty is always 2.
- `correct`: if `true`, return the small-sample corrected AICc instead of AIC.

The criterion uses the REML likelihood when `x` was fitted with `method = "REML"`, otherwise ML. Models
compared by REML-based AIC should have the same fixed effects.

# Example
```julia
using Metafor
yi = [0.1, 0.4, -0.2, 0.3, 0.5, 0.0, 0.2, 0.6]     # made-up effect sizes
vi = [0.04, 0.05, 0.03, 0.06, 0.04, 0.05, 0.03, 0.04]
m1 = rma_uni(yi, vi; method = "ML")
m2 = rma_uni(yi, vi; method = "FE")
AIC(m1)                  # one number
AIC(m1, m2; names = ["m1", "m2"])   # table with columns df and AIC
AIC(m1; correct = true)  # AICc
```
"""
AIC(x::RmaAny, others::RmaAny...; k=2, correct::Bool=false, names=nothing) =
    _ic(x, others, correct, 3, correct ? "AICc" : "AIC"; names=names)

"""
    BIC(x, others...) 
"""
BIC(x::RmaAny, others::RmaAny...; names=nothing) = _ic(x, others, false, 4, "BIC"; names=names)

# ---------------------------------------------------------------- blup / ranef

_applytransf(f, v) = [isnan(z) ? NaN : f(z) for z in v]
# R: sapply(v, transf, targs). A user function takes 'targs' as its second argument, the built-in transformations as a
# keyword; R fills in list(tau2 = x$tau2) for the .int / .mode functions when 'targs' is not given.
function _applytransf(f, v, targs, x)
    targs === nothing && x isa RmaUni && _istargsfun(f) && (targs = (tau2=x.tau2,))
    targs === nothing && return _applytransf(f, v)
    return _apptransf(f, v, targs)
end

function _blup_core(x, level, na_action, ranef_, transf, digits, targs=nothing)
    (x isa RmaMh || x isa RmaPeto || (x isa RmaMv && !ranef_)) && throw(ArgumentError(_r_nomethod_msg(x, ranef_ ? "ranef" : "blup")))
    na = _naact(na_action)
    digits === nothing && (digits = _fit_digits(x))          # R: digits default x$digits
    alpha = _level(level === nothing ? x.level : level)     # R: .level() on the stored value as well
    # R: crit has one value per coefficient for robust(clubSandwich = TRUE) fits; crit * se recycles it over the studies
    crit = x.dfs isa AbstractVector ? _recycle_r(_qt_ddf(alpha / 2, x.dfs), x.k_f) : _crit(x, alpha, x.dfs isa Missing ? 0 : x.dfs)
    (x.weights !== nothing || !x.weighted) && throw(ArgumentError("Extraction of random effects not available for models with non-standard weights."))
    tf = x.tau2_f isa Number ? fill(x.tau2_f, x.k_f) : x.tau2_f
    li = [isinf(t) ? 1.0 : t / (t + v) for (t, v) in zip(tf, x.vi_f)]
    pred = fill(NaN, x.k_f); vpred = fill(NaN, x.k_f)
    for i in findall(x.not_na)
        Xi = x.X_f[i, :]
        xb = dot(Xi, x.beta); xvx = Xi' * x.vb * Xi
        if ranef_
            if _isFE(x.method)
                pred[i] = 0.0; vpred[i] = 0.0
            else
                pred[i] = li[i] * (x.yi_f[i] - xb)
                vpred[i] = li[i] * x.vi_f[i] + li[i]^2 * xvx
            end
        else
            pred[i] = li[i] * x.yi_f[i] + (1 - li[i]) * xb
            vpred[i] = li[i] == 1 ? li[i] * x.vi_f[i] : li[i] * x.vi_f[i] + (1 - li[i])^2 * xvx
        end
    end
    # R: sqrt(vpred) returns NaN (warning "NaNs produced") for a negative variance, e.g. with a negative vi
    any(v -> !isnan(v) && v < 0, vpred) && @warn "NaNs produced"
    se = [v < 0 ? NaN : sqrt(v) for v in vpred]
    pi_lb = pred .- crit .* se; pi_ub = pred .+ crit .* se
    tf_on = transf !== nothing && transf !== false
    if tf_on
        # R: blup() does not fill in 'targs' (nothing in place of the fit), unlike cumul() and leave1out()
        pred = _applytransf(transf, pred, targs, nothing); se = fill(NaN, x.k_f)
        pi_lb = _applytransf(transf, pi_lb, targs, nothing); pi_ub = _applytransf(transf, pi_ub, targs, nothing)
    end
    pi_lb, pi_ub = _sortpairs(pi_lb, pi_ub)
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    sel(v) = na == :omit ? v[x.not_na] : v
    return RmaList((pred=sel(pred), se=sel(se), pi_lb=sel(pi_lb), pi_ub=sel(pi_ub), slab=_rslab(hasproperty(x, :slab_null) && x.slab_null === true, sel(_slabs(x))), digits=_digits9(digits, x), transf=tf_on), "list.rma")
end

"""
    blup(x::RmaUni; level=nothing, transf=nothing, digits, na_action="na.omit") -> RmaList (pred, se, pi_lb, pi_ub, slab)

Best linear unbiased predictions of the study-specific true outcomes (R: `blup.rma.uni`).
"""
blup(x::Rma; level=nothing, transf=nothing, targs=nothing, digits=nothing, na_action="na.omit") = _blup_core(x, level, na_action, false, transf, digits, targs)

"""
    ranef(x::RmaUni; level=nothing, transf=nothing, digits, na_action="na.omit") -> RmaList (pred, se, pi_lb, pi_ub, slab)

Predicted random effects (R: `ranef.rma.uni`).
"""
ranef(x::Rma; level=nothing, transf=nothing, targs=nothing, digits=nothing, na_action="na.omit") = _blup_core(x, level, na_action, true, transf, digits, targs)

# ---------------------------------------------------------------- leave1out

# refit of the model on a subset (R: .do.call(rma.uni, ...) with try(); NaN results on failure)
function _l1o_stats(res, ismh::Bool)
    (beta=res.beta isa Number ? res.beta : res.beta[1], se=res.se isa Number ? res.se : res.se[1],
     zval=res.zval isa Number ? res.zval : res.zval[1], pval=res.pval isa Number ? res.pval : res.pval[1],
     ci_lb=res.ci_lb isa Number ? res.ci_lb : res.ci_lb[1], ci_ub=res.ci_ub isa Number ? res.ci_ub : res.ci_ub[1],
     QE=coalesce(res.QE, NaN), QEp=coalesce(res.QEp, NaN), tau2=ismh ? NaN : float(res.tau2), I2=coalesce(res.I2, NaN), H2=coalesce(res.H2, NaN))
end

"""
    leave1out(x; transf=nothing, digits, na_action="na.omit") -> RmaList

Leave-one-out analysis for intercept-only models (R: `leave1out.rma.uni`, `.rma.mh`, `.rma.peto`):
`estimate, se, zval (tval), pval, ci_lb, ci_ub, Q, Qp, tau2, I2, H2, slab`. Each model is refitted with the original `control`.
"""
function leave1out(x::Rma; transf=nothing, targs=nothing, digits=nothing, na_action="na.omit")
    x isa RmaMv && throw(ArgumentError(_r_nomethod_msg(x, "leave1out")))
    na = _naact(na_action)
    digits = _digits9(digits, x)                             # R: digits default x$digits
    # R accepts any 'transf' here and then fails when the result is printed ("invalid 'y' type in 'x && y'")
    (transf === nothing || transf isa Bool || transf isa Function) || throw(ArgumentError("Argument 'transf' must be a function."))
    ismh = x isa RmaMh || x isa RmaPeto
    (x isa RmaLs) && throw(ArgumentError("Method not available for objects of class \"rma.ls\"."))
    x.int_only || throw(ArgumentError("Method only applicable to models without moderators."))
    x.k == 1 && throw(ErrorException("Stopped because k = 1."))
    n = x.k
    keys_ = (:beta, :se, :zval, :pval, :ci_lb, :ci_ub, :QE, :QEp, :tau2, :I2, :H2)
    out = Dict(s => fill(NaN, n) for s in keys_)
    for i in 1:n
        mask = [j != i for j in 1:n]
        res = try
            with_logger(NullLogger()) do
                if x isa RmaMh
                    kw = x.measure in ("IRR", "IRD") ? (; x1i=x.outdat.x1i, x2i=x.outdat.x2i, t1i=x.outdat.t1i, t2i=x.outdat.t2i) :
                         (; ai=x.outdat.ai, bi=x.outdat.bi, ci=x.outdat.ci, di=x.outdat.di)
                    rma_mh(; kw..., measure=x.measure, add=x.add, to=x.to, drop00=x.drop00, correct=x.correct, level=x.level, subset=mask)
                elseif x isa RmaPeto
                    rma_peto(; ai=x.outdat.ai, bi=x.outdat.bi, ci=x.outdat.ci, di=x.outdat.di, add=x.add, to=x.to, drop00=x.drop00,
                             level=x.level, subset=mask)
                else
                    rma_uni(x.yi, x.vi; weights=x.weights, intercept=true, method=x.method, weighted=x.weighted, test=x.test,
                            level=x.level, tau2=x.tau2_fix ? x.tau2 : nothing, control=x.user_control, subset=mask, skipr2=true)
                end
            end
        catch
            continue
        end
        st = _l1o_stats(res, ismh)
        for s in keys_
            out[s][i] = getfield(st, s)
        end
    end
    beta = out[:beta]; se = out[:se]; ci_lb = out[:ci_lb]; ci_ub = out[:ci_ub]
    if transf === true && ismh && (x isa RmaPeto || x.measure in ("OR", "RR", "IRR"))
        transf = exp
    end
    tf_on = transf !== nothing && transf !== false
    if tf_on
        beta = _applytransf(transf, beta, targs, x); se = fill(NaN, n)
        ci_lb = _applytransf(transf, ci_lb, targs, x); ci_ub = _applytransf(transf, ci_ub, targs, x)
    end
    ci_lb, ci_ub = _sortpairs(ci_lb, ci_ub)
    ex(v) = na == :omit ? v : (let o = fill(NaN, x.k_f); o[x.not_na] = v; o end)
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    slab = ["-" * s for s in (na == :omit ? _slabs(x)[x.not_na] : _slabs(x))]
    nanv(v) = v
    tau2v = (!ismh && !_isFE(x.method)) ? ex(out[:tau2]) : nothing
    out_ = Leave1outRma(ex(beta), ex(se), ex(out[:zval]), ex(out[:pval]), ex(ci_lb), ex(ci_ub), ex(out[:QE]), ex(out[:QEp]),
                        tau2v, ex(out[:I2]), ex(out[:H2]), String.(slab), x.method, x.test)
    _L1O_EXTRA[getfield(out_, :estimate)] = (transf=tf_on, digits=digits)
    return out_
end

# ---------------------------------------------------------------- influence / rstudent / cooks_distance / dfbetas

"""
    influence(x::RmaUni; btt=nothing, digits, na_action="na.omit") -> RmaList

Leave-one-out diagnostics (R: `influence.rma.uni`): `inf` (`rstudent`, `dffits`, `cook_d`, `cov_r`, `tau2_del`, `QE_del`,
`hat`, `weight`, `inf`, `slab`), `dfbs` (one element per coefficient, then `slab`), `ids`, `not_na`, `is_infl`, `tau2`,
`QE`, `k`, `p`, `m`.
"""
function influence(x::Rma; btt=nothing, digits=nothing, na_action="na.omit", measure="all", _fn="influence")
    (x isa RmaMh || x isa RmaPeto || x isa RmaMv) && throw(ArgumentError(_r_nomethod_msg(x, _fn)))
    x isa RmaLs && throw(ArgumentError("Method not available for objects of class \"rma.ls\"."))
    measure == "cooks.distance" || _chk_notrobust_uni(x)     # R: influence.rma.uni() allows only this measure for robust.rma objects
    na = _naact(na_action)
    k, p = x.k, x.p
    k == 1 && throw(ErrorException("Stopped because k = 1."))
    b = _set_btt(btt, p, false, x.coefnames)
    m = length(b)
    tau2_del = fill(NaN, k); delpred = fill(NaN, k); vdelpred = fill(NaN, k); s2w_del = fill(NaN, k)
    QE_del = fill(NaN, k); dffits = fill(NaN, k); dfbs = fill(NaN, k, p); cook_d = fill(NaN, k); cov_r = fill(NaN, k)
    pred_full = x.X * x.beta
    svb = inv(Symmetric(x.vb[b, b]))
    local A, stXAX, stXX, H
    if x.weighted
        if x.weights !== nothing
            A = Diagonal(x.weights); stXAX = _invcalc(x.X, x.weights)
            H = x.X * stXAX * x.X' * A
        end
    else
        stXX = _invcalc(x.X, ones(k)); H = x.X * stXX * x.X'
    end
    hat = invoke(hatvalues, Tuple{Rma}, x)
    for i in 1:k
        res = try
            with_logger(NullLogger()) do
                rma_uni(x.yi, x.vi; weights=x.weights, mods=x.X, intercept=false, method=x.method, weighted=x.weighted,
                        test=x.test, level=x.level, tau2=x.tau2_fix ? x.tau2 : nothing, control=x.user_control,
                        subset=[j != i for j in 1:k], skipr2=true)
            end
        catch
            continue
        end
        any(res.coef_na) && continue
        tau2_del[i] = res.tau2; QE_del[i] = coalesce(res.QE, NaN)
        Xi = x.X[i, :]
        delpred[i] = dot(Xi, res.beta); vdelpred[i] = Xi' * res.vb * Xi
        s2w_del[i] = res.s2w
        if x.weighted && x.weights === nothing
            dffits[i] = (pred_full[i] - delpred[i]) / sqrt(res.s2w * hat[i] * (tau2_del[i] + x.vi[i]))
        else
            dffits[i] = (pred_full[i] - delpred[i]) / sqrt(res.s2w * diag(H * Diagonal(tau2_del[i] .+ x.vi) * H')[i])
        end
        if x.weighted
            vb_del = x.weights === nothing ? _invcalc(x.X, 1 ./ (x.vi .+ tau2_del[i])) :
                     (stXAX * x.X') * A * Diagonal(x.vi .+ tau2_del[i]) * A * x.X * stXAX
        else
            vb_del = (stXX * x.X') * Diagonal(x.vi .+ tau2_del[i]) * x.X * stXX
        end
        dfb = x.beta .- res.beta
        dfbs[i, :] = dfb ./ sqrt.(res.s2w .* diag(vb_del))
        dfb_b = x.beta[b] .- res.beta[b]
        cook_d[i] = dfb_b' * svb * dfb_b
        cov_r[i] = det(res.vb[b, b]) / det(x.vb[b, b])
    end
    resid = x.yi .- delpred
    resid = [abs(r) < 100 * eps(Float64) ? 0.0 : r for r in resid]
    seresid = sqrt.(x.vi .* s2w_del .+ vdelpred .+ tau2_del .* s2w_del)
    stresid = resid ./ seresid
    wt = invoke(weights, Tuple{Rma}, x)
    infm = fill(NaN, x.k_f, 8)
    infm[x.not_na, :] = hcat(stresid, dffits, cook_d, cov_r, tau2_del, QE_del, hat, wt)
    dfbsf = fill(NaN, x.k_f, p); dfbsf[x.not_na, :] = dfbs
    is_infl = [(abs(infm[i, 2]) > 3 * sqrt(p / (k - p)) || _pchisq_lower(infm[i, 3], m) > 0.5 || infm[i, 7] > 3 * p / k ||
                any(abs.(dfbsf[i, :]) .> 1)) for i in 1:x.k_f]   # NaN comparisons are false (R: NA -> not flagged below)
    na == :fail && any(.!x.not_na) && throw(ErrorException("Missing values in results."))
    sel(v) = na == :omit ? v[x.not_na] : v
    starv = [is_infl[i] ? "*" : "" for i in 1:x.k_f]
    slab = sel(_slabs(x))
    inf = RmaList((rstudent=sel(infm[:, 1]), dffits=sel(infm[:, 2]), cook_d=sel(infm[:, 3]), cov_r=sel(infm[:, 4]),
                   tau2_del=sel(infm[:, 5]), QE_del=sel(infm[:, 6]), hat=sel(infm[:, 7]), weight=sel(infm[:, 8]),
                   inf=sel(starv), slab=slab, digits=digits), "list.rma")
    cn = Symbol.(_r_df_names(x.coefnames))
    dfbs_l = RmaList(merge(NamedTuple{Tuple(cn)}(Tuple(sel(dfbsf[:, j]) for j in 1:p)), (slab=slab, digits=digits)), "list.rma")
    out = RmaList((inf=inf, dfbs=dfbs_l, ids=sel(x.ids), not_na=sel(x.not_na), is_infl=sel(is_infl), tau2=x.tau2, QE=x.QE,
                   k=k, p=p, m=m, digits=digits), "infl.rma.uni")
    measure == "cooks.distance" && return inf.cook_d
    measure == "dfbetas" && return dfbs_l
    if measure == "rstudent"
        return RmaList((resid=sel(_expand_na(resid, x, :exclude)), se=sel(_expand_na(seresid, x, :exclude)),
                        z=sel(_expand_na(stresid, x, :exclude)), slab=slab, digits=digits), "list.rma")
    end
    return out
end

# R make.names() for data frame column names (coefficient names)
const _R_RESERVED_WORDS = ("if", "else", "repeat", "while", "function", "for", "next", "break", "TRUE", "FALSE", "NULL", "Inf", "NaN",
                           "NA", "NA_integer_", "NA_real_", "NA_character_", "NA_complex_", "in")
function _r_make_name(n::AbstractString)
    s = String(n)
    # R (make.names): "X" goes in front when the first character is not a letter or "." (or "." is followed by a digit);
    # then every character that is not a letter, digit, "." or "_" becomes "."; a reserved word gets a trailing "."
    (isempty(s) || !(isletter(s[1]) || s[1] == '.') || (s[1] == '.' && length(s) > 1 && isdigit(s[nextind(s, 1)]))) && (s = "X" * s)
    s = map(c -> (isletter(c) || isdigit(c) || c == '.' || c == '_') ? c : '.', s)
    s in _R_RESERVED_WORDS && (s = s * ".")
    return s
end
# R: make.unique(names, sep = ".")
function _r_make_unique(v::AbstractVector{<:AbstractString})
    out = String.(v); taken = Set(out); seen = Set{String}(); cnt = Dict{String,Int}()
    for i in eachindex(out)
        nm = out[i]
        if nm in seen
            c = get(cnt, nm, 1)
            while (cand = nm * "." * string(c)) in taken
                c += 1
            end
            out[i] = cand; push!(taken, cand); cnt[nm] = c + 1
        else
            push!(seen, nm)
        end
    end
    return out
end
# R: make.names(names, unique = unique)
_r_make_names(v::AbstractVector{<:AbstractString}; unique::Bool=false) = (r = [_r_make_name(n) for n in v]; unique ? _r_make_unique(r) : r)
# R: the column names of a data frame built from a matrix with these column names (as.data.frame(): an empty name becomes
# V<j>; data.frame(): make.names(unique = TRUE) on `prefix` + name)
_r_df_names(cn, prefix::AbstractString="") = _r_make_names([prefix * (isempty(n) ? "V$j" : n) for (j, n) in enumerate(cn)]; unique=true)
_pchisq_lower(q, df) = isnan(q) ? NaN : cdf(Chisq(df), q)

"""
    rstudent(x; digits, na_action="na.omit") -> RmaList (resid, se, z, slab)

Externally standardised (studentised deleted) residuals (R: `rstudent.rma.uni`, `.rma.mh`, `.rma.peto`).
"""
function rstudent(x::Rma; digits=nothing, na_action="na.omit")
    if x isa RmaMh || x isa RmaPeto
        na = _naact(na_action)
        delpred = fill(NaN, x.k_f); vdelpred = fill(NaN, x.k_f)
        for i in 1:x.k_f
            x.not_na[i] || continue
            mask = [j != i for j in 1:x.k_f]
            res = try
                with_logger(NullLogger()) do
                    if x isa RmaMh
                        kw = x.measure in ("IRR", "IRD") ? (; x1i=x.outdat_f.x1i, x2i=x.outdat_f.x2i, t1i=x.outdat_f.t1i, t2i=x.outdat_f.t2i) :
                             (; ai=x.outdat_f.ai, bi=x.outdat_f.bi, ci=x.outdat_f.ci, di=x.outdat_f.di)
                        rma_mh(; kw..., measure=x.measure, add=x.add, to=x.to, drop00=x.drop00, correct=x.correct, level=x.level, subset=mask)
                    else
                        rma_peto(; ai=x.outdat_f.ai, bi=x.outdat_f.bi, ci=x.outdat_f.ci, di=x.outdat_f.di, add=x.add, to=x.to,
                                 drop00=x.drop00, level=x.level, subset=mask)
                    end
                end
            catch
                continue
            end
            delpred[i] = res.beta; vdelpred[i] = res.vb[1, 1]
        end
        resid = x.yi_f .- delpred
        resid = [abs(r) < 100 * eps(Float64) ? 0.0 : r for r in resid]
        seresid = sqrt.(x.vi_f .+ vdelpred); stresid = resid ./ seresid
        na == :fail && any(.!x.not_na_yivi) && throw(ErrorException("Missing values in results."))
        sel(v) = na == :omit ? v[x.not_na_yivi] : v
        return RmaList((resid=sel(resid), se=sel(seresid), z=sel(stresid), slab=_rslab(hasproperty(x, :slab_null) && x.slab_null === true, sel(_slabs(x))), digits=_digits9(digits, x)), "list.rma")
    end
    return invoke(influence, Tuple{Rma}, x; digits=digits, na_action=na_action, measure="rstudent")
end

"""
    cooks_distance(x::RmaUni; btt, na_action="na.omit") -> Vector{Float64}
"""
cooks_distance(x::Rma; btt=nothing, na_action="na.omit") = invoke(influence, Tuple{Rma}, x; btt=btt, na_action=na_action, measure="cooks.distance", _fn="cooks.distance")

"""
    dfbetas(x::RmaUni; na_action="na.omit") -> RmaList
"""
dfbetas(x::Rma; na_action="na.omit") = invoke(influence, Tuple{Rma}, x; na_action=na_action, measure="dfbetas", _fn="dfbetas")

# R: .chkdots(): the arguments that fell into '...' and are not used, in one warning (R's wording, argument names with dots)
function _warn_extra(names)
    isempty(names) && return nothing
    @warn "Extra argument" * (length(names) > 1 ? "s " : " ") * "(" * join(["'$n'" for n in names], ", ") * ") disregarded."
    return nothing
end
