# SPDX-License-Identifier: GPL-2.0-only
# Diagnostics and prediction for rma.mv fits: the pieces that need what the fit was made from (its data, R matrices,
# dist), and the full prediction interval logic of predict.rma for rma.mv.
#
# Translated from the R package metafor 5.3-4 (Wolfgang Viechtbauer; GPL-2.0-or-later):
#   predict.rma (predict.rma.r: tau2.levels / gamma2.levels, newvi, predtype "default" / "simple" / "riley" / "t" / "tN"),
#   ranef.rma.mv (the R, GEN / GDIAG and spatial parts) and the refit arguments of .cooks.distance.rma.mv,
#   .dfbetas.rma.mv, .rstudent.rma.mv and .compvif (misc.func.hidden.rma.mv.r, misc.func.hidden.vif.r).
#
# Top-level code of module Metafor; include after port/tr_other_rma_mv_extractor_diagnostic_methods.jl.
# R keeps `x$mf.r`, `x$R`, `x$dist` and the Z matrices inside the fit. The Julia RmaMv does not, so they are rebuilt
# from the call that made the fit (the recorded call, see rcall()) or, for fits from InfluenceFamily.rma_mv_with_data,
# from the data stored there.

using LinearAlgebra
using Logging: with_logger, NullLogger

# ---------------------------------------------------------------- what the fit was made from

# R: x$k.all, the number of outcomes before `subset`. The Julia fit keeps the count after subsetting, so it is
# recovered from the call that made the fit (the data, yi or V of the call); without a recorded call it is k_all.
function _mv_kfull(f::RmaMv)
    c = rcall(f)
    (c === nothing || c[:subset] === nothing) && return f.k_all
    d = c[:data]
    if d !== nothing
        cols = _fit_data(d)
        (cols !== nothing && !isempty(cols)) && return length(first(values(cols)))
    end
    yi = c[:yi]
    yi isa AbstractVector && length(yi) > 1 && return length(yi)
    V = c[:V]
    V isa AbstractMatrix && return size(V, 1)
    V isa AbstractVector && length(V) > 1 && return length(V)
    return f.k_all
end

# R: x$k.all for any fit (rma.mv: before `subset`, see above; the other fits keep that count in k_all)
_rkall(x) = x isa _PlotFitView ? _rkall(getfield(x, :fit)) : x isa RmaMv ? _mv_kfull(x) : x.k_all

# R: .getsubset(v, x$subset) for an argument with one value (or row) per row of the original data: the values of the
# rows of the fit (x.ids holds their row numbers, missing values included). Without a subset v is returned as it is.
function _rsub(v, x)
    ids = x.ids
    length(ids) == _rkall(x) && return v
    return v isa AbstractMatrix ? v[ids, :] : v[ids]
end

# R: x$R and x$dist (only those the call specified)
function _rd_fit_extras(f::RmaMv)
    c = rcall(f)
    c === nothing && return (;)
    pr = Pair{Symbol,Any}[]
    for k in (:R, :dist)
        v = c[k]
        v === nothing || push!(pr, k => v)
    end
    return (; pr...)
end

# the columns of the call's data, aligned with the rows of the fit (after `subset`, NA rows removed), or with all
# k_f rows (after `subset`) when notna=false
function _rd_data(f::RmaMv, c; notna::Bool=true)
    c === nothing && return nothing
    d = c[:data]
    d === nothing && return nothing
    cols = _fit_data(d)
    isempty(cols) && return nothing
    n = length(first(values(cols)))
    sub = c[:subset]
    idx = sub === nothing ? collect(1:n) : _subset_idx(_fit_chk_subset(_fit_getx(sub, cols, "subset")), n)
    rows = notna ? idx[f.not_na] : idx
    out = Dict{Symbol,Any}()
    for (k, v) in pairs(cols)
        (v isa AbstractVector && length(v) == n) && (out[k] = collect(v)[rows])
    end
    return out
end

_rd_nt(d) = NamedTuple{Tuple(Symbol.(collect(keys(d))))}(Tuple(collect(values(d))))

# (data, random) of a fit: from the wrapper of InfluenceFamily.rma_mv_with_data, else from the recorded call
function _rd_ctx(f::RmaMv, wrapfit)
    if wrapfit !== nothing
        wrapfit.data === nothing && return nothing
        return (data=Dict{Symbol,Any}(Symbol(k) => v for (k, v) in pairs(wrapfit.data)), random=wrapfit.random)
    end
    c = rcall(f)
    (c === nothing || c[:random] === nothing) && return nothing
    d = _rd_data(f, c)
    d === nothing && return nothing
    return (data=d, random=c[:random])
end

# R: x$R, the matrices of argument R after matching to the levels in the data and rescaling (Rscale)
function _rd_Rlist(f::RmaMv)
    c = rcall(f)
    c === nothing && throw(NotImplementedInPort("This fit has an 'R' argument but no recorded call, so the R matrices are not available."))
    Rl, Rfix, _ = with_logger(NullLogger()) do
        _mv_process_R(c[:R], f.s_names, f.s_levels, f.s_levels, f.Rscale)
    end
    return Rl, Rfix
end

# R: the refit of .compvif() for rma.mv (same model, new design matrix, all fixed components kept fixed)
function _rd_mv_refit(x::RmaMv, Xm)
    wrap = _tr_as_refit(x)
    vf = _vcfix(x)
    fixv(fx, v) = (fx === nothing || isempty(fx)) ? nothing : [fx[j] ? v[min(j, length(v))] : NaN for j in eachindex(fx)]
    ex = _rd_fit_extras(x)
    return with_logger(NullLogger()) do
        rma_mv(x.yi, x.V; mods=Xm, intercept=false, random=wrap.random, struct_=x.struct_, data=wrap.data, W=x.W,
               method=x.method, test=x.test, dfs=x.dfs, level=x.level, Rscale=x.Rscale,
               sigma2=x.withS ? fixv(vf.sigma2, x.sigma2) : nothing, tau2=x.withG ? fixv(vf.tau2, x.tau2) : nothing,
               rho=x.withG ? fixv(vf.rho, x.rho) : nothing, gamma2=x.withH ? fixv(vf.gamma2, x.gamma2) : nothing,
               phi=x.withH ? fixv(vf.phi, x.phi) : nothing, sparse=x.sparse, control=wrap.control, ex...)
    end
end

# ---------------------------------------------------------------- ranef: '~ inner | outer' terms of any structure

# GEN / GDIAG: BLUPs of the random coefficients per outer level (R returns this matrix only, dropping other terms)
function _rd_ranef_gen(f::RmaMv, ctx, ei, W)
    ctx === nothing && throw(NotImplementedInPort("ranef for struct=\"GEN\"/\"GDIAG\" needs the fit's data (a recorded call or a fit from InfluenceFamily.rma_mv_with_data)."))
    t = [t for t in _parse_random(ctx.random) if t.kind == :g][1]
    Z1, nmi, _, _ = _design("~" * t.lhs, _rd_nt(ctx.data), f.k)
    Z1 = Matrix{Float64}(Z1)
    outer = collect(_mv_getvar(ctx.data, t.outer[1]))
    lev, codes = _mv_factor(outer, "outer")
    pred = zeros(length(lev), size(Z1, 2))
    for j in eachindex(lev)
        incl = findall(==(j), codes)
        pred[j, :] = f.G * Z1[incl, :]' * W[incl, incl] * ei[incl]
    end
    pred = [abs(z) < 100 * _TR_EPS ? 0.0 : z for z in pred]
    cn = [all(z -> abs(z - 1) < 1e-8, Z1[:, j]) ? "intrcpt" : String(nmi[j]) for j in 1:size(Z1, 2)]
    # R: a numeric matrix with the outer levels as row names and the random coefficients as column names
    return RArray(Matrix{Float64}(pred); dimnames=(String.(lev), cn))
end

# ---------------------------------------------------------------- predict.rma for rma.mv

# R: pmatch(x, table, duplicates.ok=TRUE) with 0 -> missing
function _rd_pmatch(vals, table)
    out = Union{Int,Nothing}[]
    for v in string.(vals)
        i = findfirst(==(v), table)
        if i === nothing
            hits = [j for j in eachindex(table) if startswith(table[j], v)]
            i = length(hits) == 1 ? hits[1] : nothing
        end
        push!(out, i)
    end
    return out
end

# R: tau2.levels / gamma2.levels handling: numeric -> round and range check, character -> pmatch; returns indices
function _rd_levels_idx(lv, table, nlev, k_new, what, wh)
    if !(lv isa AbstractVector || lv isa Tuple)
        lv = [lv]
    end
    lv = collect(lv)
    if all(z -> z isa Real && !(z isa Bool), lv)
        lv = Int.(round.(lv))
        (any(<(1), lv) || any(>(nlev), lv)) && throw(ArgumentError("Non-existing $(what == "tau2" ? "tau^2" : "gamma^2") values specified via '$(what).levels' argument."))
        idx = lv
    else
        idx = _rd_pmatch(lv, table)
        any(isnothing, idx) && throw(ArgumentError("Non-existing levels specified via '$(what).levels' argument."))
        idx = Int.(idx)
    end
    length(idx) == 1 && (idx = fill(idx[1], k_new))
    length(idx) == k_new || throw(ArgumentError("Length of the '$(what).levels' argument ($(length(idx))) does not match the number of predicted values ($k_new)."))
    return idx
end

# R: the inner values (as.character) of the second '~ inner | outer' term for all k_f rows
function _rd_h_inner_f(x::RmaMv)
    c = rcall(x)
    c === nothing && throw(NotImplementedInPort("predict() fitted values with several gamma^2 values need the inner variable of the second term (no recorded call)."))
    d = _rd_data(x, c; notna=false)
    d === nothing && throw(NotImplementedInPort("predict() fitted values with several gamma^2 values need the fit's data."))
    t = [t for t in _parse_random(c[:random]) if t.kind == :g][2]
    return string.(_tr_lbl.(_mv_getvar(d, t.lhs)))
end

# -> NamedTuple (pred, se, ci_lb, ci_ub, pi_lb, pi_ub, pi_se, pi_dist, pi_ddf, ddf, X, tau2_level, gamma2_level)
function _rd_predict_core(x::RmaMv; newmods=nothing, intercept=nothing, tau2_levels=nothing, gamma2_levels=nothing,
                          level=nothing, adjust::Bool=false, pi_type::AbstractString="default", newvi=nothing, hetvar=nothing)
    predtype = lowercase(String(pi_type))
    spec_pi_ddf = 0.0
    if any(c -> startswith(c, predtype), ("default", "simple", "riley")) || occursin(r"^t[0-9]*$", predtype)
        if occursin(r"^t[0-9]+$", predtype)
            spec_pi_ddf = parse(Float64, predtype[2:end])
            predtype = "tdf"
        end
    else
        throw(ArgumentError("Unknown option specified for the 'predtype' argument."))
    end
    alpha = _level(level === nothing ? x.level : level)     # R (predict.rma): .level() on the stored value as well
    x.int_only && newmods !== nothing && throw(ArgumentError("Cannot specify new moderator values for models without moderators."))
    int_spec = intercept !== nothing
    intercept === nothing && (intercept = x.intercept)
    isgen = any(s -> s in ("GEN", "GDIAG"), x.struct_)
    glev = x.g_levels_f; hlev = x.h_levels_f
    # a single level given as a string or symbol is one level (R: a length-1 character vector), not its characters
    _lv1(v) = (v isa AbstractString || v isa Symbol) ? [string(v)] : v
    tl = _lv1(tau2_levels); gl = _lv1(gamma2_levels)
    local X_new, k_new
    if newmods === nothing
        if x.int_only
            if isgen || !x.withG      # (GEN / GDIAG predict the intercept once, as R)
                k_new = 1; X_new = ones(1, 1)
            elseif x.withG && x.withH
                if tl === nothing && gl === nothing
                    k_new = x.tau2s * x.gamma2s
                    X_new = ones(k_new, 1)
                    tl = x.tau2s == 1 ? fill(1, k_new) : repeat(glev; inner=x.gamma2s)
                    gl = x.gamma2s == 1 ? fill(1, k_new) : repeat(hlev; outer=x.tau2s)
                end
                ((tl !== nothing && gl === nothing) || (tl === nothing && gl !== nothing)) &&
                    throw(ArgumentError("Either specify both of 'tau2.levels' and 'gamma2.levels' or neither."))
                if tl !== nothing && gl !== nothing
                    length(tl) == length(gl) || throw(ArgumentError("Length of 'tau2.levels' and 'gamma2.levels' are not the same."))
                    k_new = length(tl); X_new = ones(k_new, 1)
                end
            else
                if tl === nothing
                    k_new = x.tau2s; X_new = ones(k_new, 1)
                    tl = x.tau2s == 1 ? fill(1, k_new) : copy(glev)
                else
                    k_new = length(tl); X_new = ones(k_new, 1)
                end
                gl = fill(1, k_new)
            end
        else
            k_new = x.k_f; X_new = x.X_f
            if !isgen                 # (GEN / GDIAG: R takes the rma.uni branch, no level handling)
                (tl !== nothing || gl !== nothing) && @warn "Arguments 'tau2.levels' and 'gamma2.levels' ignored when obtaining fitted values."
                tl = x.withG ? copy(x.g_inner_f) : nothing
                gl = nothing
                if x.withH
                    gl = x.gamma2s > 1 ? _rd_h_inner_f(x) : fill("1", k_new)
                end
            end
        end
    else
        nm = newmods
        singlemod = (nm isa AbstractVector || nm isa Number || (nm isa AbstractMatrix && size(nm, 2) == 1)) &&
                    ((!x.int_incl && x.p == 1) || (x.int_incl && x.p == 2))
        if singlemod
            X_new = reshape(Float64.(vec(nm isa Number ? [nm] : nm)), :, 1)
        elseif nm isa AbstractVector
            X_new = reshape(Float64.(nm), 1, :)
        else
            X_new = Float64.(nm)
        end
        if !(!singlemod && size(X_new, 2) == x.p)
            x.int_incl && (X_new = hcat(fill(intercept ? 1.0 : 0.0, size(X_new, 1)), X_new))
        elseif int_spec
            @warn "Arguments 'intercept' ignored when 'newmods' includes 'p' columns."
        end
        size(X_new, 2) == x.p || throw(ArgumentError("Dimensions of 'newmods' ($(size(X_new, 2))) do not the match dimensions of the model ($(x.p))."))
        k_new = size(X_new, 1)
    end
    # tau2.levels / gamma2.levels -> indices
    tidx = nothing; gidx = nothing
    if x.withG
        if x.tau2s > 1
            if tl !== nothing
                tidx = _rd_levels_idx(tl, glev, x.g_nlevels_f[1], k_new, "tau2", nothing)
            end
        else
            tidx = fill(1, k_new)
        end
    end
    if x.withH
        if x.gamma2s > 1
            if gl !== nothing
                gidx = _rd_levels_idx(gl, hlev, x.h_nlevels_f[1], k_new, "gamma2", nothing)
            end
        else
            gidx = fill(1, k_new)
        end
    end
    # R: x$p counts only the estimated coefficients of a beta= fit, so X.new may have fewer columns than x$beta
    # (R stops at `Xi.new %*% x$beta`)
    size(X_new, 2) == length(x.beta) || throw(ErrorException("non-conformable arguments"))
    # confidence intervals
    cs = _cs_ctx(x)     # R: a robust.rma object from clubSandwich = TRUE: linear_contrast() per row of X.new (robust_cs.jl)
    if cs !== nothing
        ddf = Float64[]     # (set below)
    elseif length(x.ddf) == 1
        ddf = fill(x.ddf[1], k_new)
    else
        ddf = fill(NaN, k_new)
        for j in 1:k_new
            bn0 = X_new[j, :] .!= 0
            # R: min() of nothing is Inf with the warning "no non-missing arguments to min; returning Inf" (a row of zeros)
            ddf[j] = any(bn0) ? minimum(x.ddf[bn0]) : (@warn("no non-missing arguments to min; returning Inf"); Inf)
        end
    end
    cs === nothing && (ddf = [isnan(d) ? float(x.k - x.p) : d for d in ddf])
    pred = X_new * x.beta
    vpred = [X_new[i, :]' * x.vb * X_new[i, :] for i in 1:k_new]
    ca = alpha / (adjust ? 2 * k_new : 2)
    ttest = x.test in ("knha", "adhoc", "t")
    crit = ttest ? [d > 0 ? (isinf(d) ? _qnorm_upper(ca) : _qt_upper(ca, d)) : NaN for d in ddf] : fill(_qnorm_upper(ca), k_new)   # qt(, df = Inf) is qnorm()
    pi_dist = ttest ? "t" : "norm"
    if cs !== nothing
        pred, se_cs, ddf = _cs_predict_lc(cs, x.beta, X_new, alpha)
        vpred = se_cs .^ 2
        crit = _cs_crit(ca, ddf); pi_dist = "t"
    end
    vpred = [v < 0 ? NaN : v for v in vpred]
    se = sqrt.(vpred)
    ci_lb = pred .- crit .* se; ci_ub = pred .+ crit .* se
    # prediction intervals
    if predtype == "simple"
        crit = fill(_qnorm_upper(ca), k_new); vpred = zeros(k_new); pi_dist = "norm"
    end
    pi_ddf = copy(ddf)
    if predtype in ("riley", "t", "tdf")
        predtype == "riley" && (pi_ddf = ddf .- x.parms .+ x.p)
        predtype == "tdf" && (pi_ddf = fill(spec_pi_ddf, k_new))
        pi_ddf = [d < 1 ? 1.0 : d for d in pi_ddf]
        crit = [d > 0 ? (isinf(d) ? _qnorm_upper(ca) : _qt_upper(ca, d)) : NaN for d in pi_ddf]
        pi_dist = "t"
    end
    nv = if newvi === nothing
        zeros(k_new)
    else
        v = newvi isa Number ? fill(float(newvi), k_new) : Float64.(vec(collect(newvi)))
        length(v) == 1 && (v = fill(v[1], k_new))
        length(v) == k_new || throw(ArgumentError("Length of the 'newvi' argument ($(length(v))) does not match the number of predicted values ($k_new)."))
        v
    end
    s2 = x.withS ? sum(x.sigma2) : 0.0
    if hetvar === nothing
        if !x.withG
            pi_se = sqrt.(vpred .+ s2 .+ nv)
        elseif !x.withH
            pi_se = tidx === nothing ? fill(NaN, k_new) : sqrt.(vpred .+ s2 .+ x.tau2[tidx] .+ nv)
        else
            pi_se = (tidx === nothing || gidx === nothing) ? fill(NaN, k_new) :
                    sqrt.(vpred .+ s2 .+ x.tau2[tidx] .+ x.gamma2[gidx] .+ nv)
        end
    else
        hv = hetvar isa Number ? fill(float(hetvar), k_new) : Float64.(vec(collect(hetvar)))
        length(hv) == 1 && (hv = fill(hv[1], k_new))
        length(hv) == k_new || throw(ArgumentError("Length of the 'hetvar' argument ($(length(hv))) does not match the number of predicted values ($k_new)."))
        pi_se = sqrt.(vpred .+ hv .+ nv)
    end
    pi_lb = pred .- crit .* pi_se; pi_ub = pred .+ crit .* pi_se
    # R: vpred <- 0 for predtype = "simple" and newvi <- 0 by default, so pi.se is a single value unless 'newvi', 'hetvar' or
    # the tau2 / gamma2 levels have one value per prediction
    predtype == "simple" && newvi === nothing && hetvar === nothing && (!x.withG || (x.tau2s == 1 && (!x.withH || x.gamma2s == 1))) &&
        (pi_se = pi_se[1:1])
    if x.method in ("FE", "EE", "CE") || isgen
        pi_lb = fill(NaN, k_new); pi_ub = fill(NaN, k_new)
    end
    ci_lb, ci_ub = _sortpairs(ci_lb, ci_ub)
    pi_lb, pi_ub = _sortpairs(pi_lb, pi_ub)
    t2l = (x.withG && x.tau2s > 1 && !isgen) ? (tidx === nothing ? fill(missing, k_new) : glev[tidx]) : nothing
    g2l = (x.withH && x.gamma2s > 1 && !isgen) ? (gidx === nothing ? fill(missing, k_new) : hlev[gidx]) : nothing
    return (pred=pred, se=se, ci_lb=ci_lb, ci_ub=ci_ub, pi_lb=pi_lb, pi_ub=pi_ub, pi_se=pi_se, pi_dist=pi_dist,
            pi_ddf=pi_ddf, ddf=ddf, X=X_new, tau2_level=t2l, gamma2_level=g2l,
            test=(cs === nothing ? x.test : _cs_test(cs)))
end
