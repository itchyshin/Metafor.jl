# SPDX-License-Identifier: GPL-2.0-only
# rma.mv extractor and diagnostic methods missing from the Julia translation.
#
# Translated from the R package metafor 5.3-4 (Wolfgang Viechtbauer; GPL-2.0-or-later):
#   ranef.rma.mv (ranef.rma.mv.r), weights.rma.mv (weights.rma.mv.r), and RmaMv entry points for
#   cooks.distance.rma.mv / dfbetas.rma.mv (the existing InfluenceFamily methods need a MvRefit; the methods here build
#   one from the fitted RmaMv).
# anova.rma: Wald tests of linear combinations and model comparisons for RmaMv (see the anova section).
# residuals.rma: the generic residuals(::Rma) routes "rstandard"/"rstudent" through the rma.uni methods, so a
# residuals(::RmaMv) method is added here.
#
# Top-level code of module Metafor; include after port/influence.jl (it uses InfluenceFamily.MvRefit).
# R takes na.action from options(); here it is the `na_action` keyword, as elsewhere in this version.
#
# Limits of this version (raise NotImplementedInPort): the data of the '~ inner | outer' terms or the R matrices when the fit has no recorded
# call and does not come from InfluenceFamily.rma_mv_with_data. The data, 'random', R and dist are read from the call
# that made the fit (see port/rma_mv_diagnostics.jl).

using LinearAlgebra
using Distributions: Normal, TDist, quantile

const _TR_EPS = eps(Float64)
const _TR_TTESTS = ("knha", "adhoc", "t")
const _TR_SPGEN = ("SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH", "PHYBM", "PHYPL", "PHYPD", "GEN", "GDIAG")

_tr_chol2inv(A) = inv(cholesky(Symmetric(Matrix{Float64}(A))))        # throws when A is not positive definite
_tr_zap(v) = [abs(z) < 100 * _TR_EPS ? 0.0 : z for z in v]

# metafor:::.ddf.calc(..., beta=FALSE) for one grouping variable
function _tr_ddf_re(dfs, k, p, var)
    d = dfs isa AbstractString ? String(dfs) : "contain"
    ddf = d == "residual" ? k - p : length(unique(var)) - p
    return max(ddf, 1)
end

_tr_frame(pred, se, lb, ub, rn) = (intrcpt=pred, se=se, pi_lb=lb, pi_ub=ub, rownames=String.(rn))
_tr_rows(fr, idx) = (intrcpt=fr.intrcpt[idx], se=fr.se[idx], pi_lb=fr.pi_lb[idx], pi_ub=fr.pi_ub[idx],
                     rownames=fr.rownames[idx])

_tr_lbl(v) = v isa Real && !(v isa Bool) && isinteger(v) ? string(Int(v)) : string(v)

# R: sqrt() of a negative prediction variance (G not positive definite) is NaN with a warning, not an error
_tr_sqrtna(v) = v < 0 ? NaN : sqrt(v)

# sort keys for R's order(): numbers numerically, otherwise as strings
function _tr_sortcodes(v)
    if all(z -> z isa Real, v)
        u = sort(unique(Float64.(v)))
        return [searchsortedfirst(u, Float64(z)) for z in v]
    end
    s = string.(v); u = sort(unique(s); lt=_rcoll_lt)      # R: the locale order of character values
    pos = Dict(z => i for (i, z) in enumerate(u))
    return [pos[z] for z in s]
end

# '~ inner | outer' terms of a fit: the g terms of the 'random' argument (ti = 1 for G, 2 for H)
_tr_gterm(ctx, ti) = [t for t in _parse_random(ctx.random) if t.kind == :g][ti]

function _tr_gh_term(f::RmaMv, ctx, ti, ei, W, I, Hmat, crit_z, alpha)
    st = f.struct_[ti]
    t = _tr_gterm(ctx, ti)
    outer = collect(_mv_getvar(ctx.data, t.outer[1]))
    Gm = ti == 1 ? f.G : f.H
    ol = _tr_lbl.(outer)
    oc = _tr_sortcodes(outer)
    Z2 = Float64[oc[i] == l for i in eachindex(oc), l in 1:maximum(oc)]
    sp = st in _SPSTRUCTS
    if sp
        # spatial: Z1 is the identity and G already is k x k (R: x$Z.G1 = I)
        il = nothing
        G = Gm .* (Z2 * Z2')
    else
        inner = collect(_mv_getvar(ctx.data, t.lhs))
        il = _tr_lbl.(inner)
        levs = ti == 1 ? f.g_levels_f : f.h_levels_f
        Z1 = Float64[il[i] == levs[l] for i in eachindex(il), l in eachindex(levs)]
        G = (Z1 * Gm * Z1') .* (Z2 * Z2')
    end
    GW = G * W
    pred = _tr_zap(GW * ei)
    vpred = G - (GW * (I - Hmat) * G)
    crit = crit_z
    f.test in _TR_TTESTS && (crit = -quantile(TDist(_tr_ddf_re(f.dfs, f.k, f.p, outer)), alpha / 2))
    se = _tr_sqrtna.(diag(vpred))
    if sp
        ids = string.(f.ids[f.not_na]); w = maximum(length.(ids))
        rn = [lpad(ids[i], w) * " | " * ol[i] for i in eachindex(ol)]
    else
        w = maximum(length.(il))
        rn = [lpad(il[i], w) * " | " * ol[i] for i in eachindex(il)]
    end
    keep = [!(rn[i] in rn[1:i-1]) for i in eachindex(rn)]
    fr = _tr_frame(pred[keep], se[keep], pred[keep] .- crit .* se[keep], pred[keep] .+ crit .* se[keep], rn[keep])
    vp = vpred[keep, keep]
    if sp
        return fr, vp                                      # R: r.order <- seq_len(k)
    end
    ok = oc[keep]; ik = _tr_sortcodes(inner)[keep]
    o = sortperm(collect(zip(ok, ik)); alg=MergeSort)      # R: order(outer, inner)
    return _tr_rows(fr, o), vp[o, o]
end

# R: paste0(x$formulas[[ti]], collapse="") -> "~inner | outer"
function _tr_gh_name(ctx, ti)
    t = _tr_gterm(ctx, ti)
    return "~" * replace(t.lhs, "+" => " + ") * (t.dbl ? " || " : " | ") * t.outer[1]
end

"""
    ranef(x::RmaMv; level, digits, transf, targs, verbose=false, expand=false, vcov=false, na_action="na.omit")

Best linear unbiased predictions of the random effects of an `rma_mv` fit (R: `ranef.rma.mv`). Returns an
`RmaList` whose entries are named like R's list (`"study"`, `"study/esid"`, `"~outcome | study"`); each entry is
a NamedTuple `(intrcpt, se, pi_lb, pi_ub, rownames)` (`se` is dropped when `transf` is given, as in R). With
`vcov=true` the result is `RmaList((pred=..., vcov=...))`. Models with an `R` argument, spatial structures and
`'~ inner | outer'` terms are supported; for `struct_ = "GEN"` or `"GDIAG"` R returns the matrix of random coefficients
only, here the NamedTuple `(pred, rownames, colnames)`. The `'~ inner | outer'` terms need the data the fit was made
from: a fit made with `rma_mv(...; data=...)` (read from the recorded call) or from
`InfluenceFamily.rma_mv_with_data` (method `ranef(::InfluenceFamily.MvRefit)`).
"""
ranef(x::RmaMv; kw...) = _tr_ranef(x, nothing; kw...)
ranef(x::InfluenceFamily.MvRefit; kw...) = _tr_ranef(x.fit, x; kw...)

function _tr_ranef(f::RmaMv, wrapfit; level=nothing, digits=nothing, transf=nothing, targs=nothing, verbose=false,
                   expand=false, vcov=false, na_action="na.omit")
    na = _naact(na_action)
    alpha = _level(level === nothing ? f.level : level)
    crit = f.test == "z" ? -quantile(Normal(), alpha / 2) : NaN
    f.W === nothing || throw(ArgumentError("Extraction of random effects not available for models with non-standard weights."))
    Rl, Rfix = f.withR ? _rd_Rlist(f) : (nothing, falses(f.sigma2s))
    ctx = f.withG ? _rd_ctx(f, wrapfit) : nothing
    W = _tr_chol2inv(f.M)
    stXWX = _tr_chol2inv(f.X' * W * f.X)
    Hmat = f.X * stXWX * f.X' * W
    ei = f.yi .- f.X * f.beta
    I = Matrix{Float64}(LinearAlgebra.I, f.k, f.k)
    names = String[]; frames = Any[]; vcs = Any[]
    if f.withG && f.struct_[1] in ("GEN", "GDIAG")
        return _rd_ranef_gen(f, ctx, ei, W)                # R: returns the matrix of random coefficients only
    end
    if f.withS
        for j in 1:f.sigma2s
            lev = f.s_levels[j]; nl = length(lev)
            Z = Float64[f.s_codes[j][i] == l for i in 1:f.k, l in 1:nl]
            D = Rfix[j] ? f.sigma2[j] * Rl[j] : f.sigma2[j] * Matrix{Float64}(LinearAlgebra.I, nl, nl)
            DZtW = D * Z' * W
            pred = _tr_zap(DZtW * ei)
            vpred = D - (DZtW * (I - Hmat) * Z * D)
            cj = crit
            f.test in _TR_TTESTS && (cj = -quantile(TDist(_tr_ddf_re(f.dfs, f.k, f.p, f.s_codes[j])), alpha / 2))
            se = _tr_sqrtna.(diag(vpred))
            fr = _tr_frame(pred, se, pred .- cj .* se, pred .+ cj .* se, lev)
            vj = vpred
            if na == :exclude || na == :pass
                if f.s_nlevels_f[j] != nl                  # R: rows of NA for the levels that the NA removal dropped
                    levf = f.s_levels_f[j]
                    at = [findfirst(==(l), levf) for l in lev]
                    full(v) = (w = fill(NaN, length(levf)); w[at] = v; w)
                    fr = _tr_frame(full(fr.intrcpt), full(fr.se), full(fr.pi_lb), full(fr.pi_ub), levf)
                end
            end
            na == :omit || (vj = nothing)                  # R: vcov[[j]] is only filled under na.omit
            # R: out[[j]] is assigned under na.omit, na.exclude and na.pass only; under na.fail the element of
            # a '~ 1 | id' term stays NULL (unless expand=TRUE, which assigns the expanded table)
            frj = na == :fail ? nothing : fr
            if expand
                rows = Int.(Z * collect(1:nl))
                fr = _tr_rows(fr, rows)                    # R indexes the (possibly NA-filled) table by the reduced rows
                frj = merge(fr, (rownames=_make_unique(String.(lev[rows])),))
            end
            push!(names, f.s_names[j]); push!(frames, frj); push!(vcs, vj)
        end
    end
    for (ti, with) in ((1, f.withG), (2, f.withH))
        with || continue
        st = f.struct_[ti]
        if st in ("GEN", "GDIAG")
            continue                                       # R: H term with GEN/GDIAG is skipped
        end
        ctx_t = ti == 1 ? ctx : _rd_ctx(f, wrapfit)
        ctx_t === nothing && throw(NotImplementedInPort(
            "ranef for '~ inner | outer' terms needs the fit's data: a fit made with rma_mv(; data=...) or InfluenceFamily.rma_mv_with_data."))
        fr, vp = _tr_gh_term(f, ctx_t, ti, ei, W, I, Hmat, crit, alpha)
        push!(names, _tr_gh_name(ctx_t, ti)); push!(frames, fr); push!(vcs, vp)
    end
    if transf isa Function
        tf(v) = targs === nothing ? Float64[transf(z) for z in v] : Float64[transf(z, targs) for z in v]
        frames = Any[fr === nothing ? nothing :
                     (intrcpt=tf(fr.intrcpt), pi_lb=tf(fr.pi_lb), pi_ub=tf(fr.pi_ub), rownames=fr.rownames)
                     for fr in frames]
    end
    # R: `out <- NULL` is filled only inside the loop over the random-effects terms (none in an FE fit); `lapply(out, transf)` turns that NULL into list()
    isempty(frames) && return (transf isa Function && !vcov ? RmaList((;), "list") : nothing)
    pred = RmaList(NamedTuple{Tuple(Symbol.(names))}(Tuple(frames)), "list")
    vcov || return pred
    return RmaList((pred=pred, vcov=RmaList(NamedTuple{Tuple(Symbol.(names))}(Tuple(vcs)), "list")), "list")
end

"""
    weights(x::RmaMv; type="diagonal", na_action="na.omit")

Weights of an `rma_mv` fit (R: `weights.rma.mv`): `"diagonal"` (diagonal of the weight matrix, in percent),
`"matrix"` (the weight matrix) or `"rowsum"` (row-sum weights in percent; intercept-only models). The weight
matrix is the inverse of the marginal var-cov matrix, or the user-supplied `W`.
"""
function weights(x::RmaMv; type="diagonal", na_action="na.omit")
    na = _naact(na_action)
    type = _matcharg(type, ("diagonal", "matrix", "rowsum"))
    W = x.W === nothing ? _tr_chol2inv(x.M) : Matrix{Float64}(x.W)
    nn = x.not_na
    function vecw(wi)
        w = fill(NaN, x.k_f); w[nn] = wi ./ sum(wi) .* 100
        na == :omit && (w = w[nn])
        (na == :fail && any(.!nn)) && throw(ErrorException("Missing values in weights."))
        return w
    end
    type == "diagonal" && return vecw(diag(W))
    if type == "matrix"
        Wf = fill(NaN, x.k_f, x.k_f); Wf[nn, nn] = W
        na == :omit && (Wf = Wf[nn, nn])
        (na == :fail && any(.!nn)) && throw(ErrorException("Missing values in results."))
        return Wf
    end
    x.int_only || throw(ErrorException("Row-sum weights are only meaningful for intercept-only models."))
    return vecw(vec(sum(W; dims=2)))
end
weights(x::InfluenceFamily.MvRefit; kw...) = weights(x.fit; kw...)

# ---- cooks.distance.rma.mv / dfbetas.rma.mv on a plain RmaMv: rebuild the MvRefit the refits need --------------
# The grouping variables are rebuilt from the stored integer codes (level order preserved), so the refits fit the
# same model as R's refits on the original data.
function _tr_as_refit(f::RmaMv)
    c = rcall(f)
    if c !== nothing
        # the data, 'random', R and dist come from the call that made the fit (R: x$mf.r, x$random, x$R, x$dist)
        rnd = c[:random]
        d = rnd === nothing ? nothing : _rd_data(f, c)
        (rnd === nothing || d !== nothing) &&
            return InfluenceFamily.MvRefit(f, d, rnd, c[:control], f.level)
    end
    f.withR && throw(NotImplementedInPort("cooks_distance/dfbetas for models with an 'R' argument need a fit made with rma_mv(; data=...) or InfluenceFamily.rma_mv_with_data."))
    f.withH && throw(NotImplementedInPort("cooks_distance/dfbetas for models with two '~ inner | outer' terms need a fit made with rma_mv(; data=...) or InfluenceFamily.rma_mv_with_data."))
    data = Dict{Symbol,Any}()
    random = String[]
    if f.withS
        for j in 1:f.sigma2s
            nm = Symbol("trS", j)
            data[nm] = f.s_codes[j]
            push!(random, "~ 1 | $(nm)")
        end
    end
    if f.withG
        st = f.struct_[1]
        (st in _TR_SPGEN || st == "CAR") && throw(NotImplementedInPort("cooks_distance/dfbetas for struct=\"$st\" need a fit made with rma_mv(; data=...) or InfluenceFamily.rma_mv_with_data."))
        inner = f.g_inner_f[f.not_na]
        data[:trGin] = [findfirst(==(s), f.g_levels_f) for s in inner]
        data[:trGout] = f.g_codes[2]
        push!(random, "~ trGin | trGout")
    end
    return InfluenceFamily.MvRefit(f, isempty(data) ? nothing : data, isempty(random) ? nothing : random, nothing, f.level)
end

"""
    cooks_distance(x::RmaMv; cluster, reestimate=true, btt, na_action="na.omit")

R: `cooks.distance.rma.mv` for a plain `rma_mv` fit (delegates to the InfluenceFamily method). The refits use the
data, `random`, `R`, `dist` and `W` of the call that made the fit, so models with an `R` argument, spatial and `CAR`
structures, `GEN`/`GDIAG` and two `'~ inner | outer'` terms are covered.
"""
cooks_distance(x::RmaMv; kw...) = cooks_distance(_tr_as_refit(x); kw...)

"""
    dfbetas(x::RmaMv; cluster, reestimate=true, na_action="na.omit")

R: `dfbetas.rma.mv` for a plain `rma_mv` fit (delegates to the InfluenceFamily method); same model coverage as
[`cooks_distance`](@ref).
"""
dfbetas(x::RmaMv; kw...) = (_chk_notrobust_mv(x); dfbetas(_tr_as_refit(x); kw...))

"""
    residuals(x::RmaMv; type="response", na_action="na.omit")

R: `residuals.rma` for an `rma_mv` fit: `"response"`, `"rstandard"`, `"rstudent"`, `"pearson"`, `"cholesky"`.
(The generic `residuals(::Rma)` routes "rstandard"/"rstudent" through the rma.uni methods, which do not apply to
rma.mv fits; this method uses the rma.mv ones.)
"""
residuals(x::RmaMv; kw...) = _tr_residuals(x, nothing; kw...)
residuals(x::InfluenceFamily.MvRefit; kw...) = _tr_residuals(x.fit, x; kw...)

function _tr_residuals(f::RmaMv, wrapfit; type="response", na_action="na.omit")
    type = _matcharg(type, ("response", "rstandard", "rstudent", "pearson", "cholesky"))
    na = _naact(na_action)
    # R: out <- c(rstandard(object)$z) / c(rstudent(object)$z); the NA handling is that of rstandard.rma.mv /
    # rstudent.rma.mv under the same na.action (NA rows kept under na.exclude and na.pass, error under na.fail); both
    # methods refuse a robust.rma object
    type in ("rstandard", "rstudent") && _chk_notrobust_mv(f)
    type == "rstandard" && return collect(Float64, InfluenceFamily.rstandard(f; na_action=na_action)["z"])
    type == "rstudent" && return collect(Float64, InfluenceFamily.rstudent(wrapfit === nothing ? _tr_as_refit(f) : wrapfit;
                                                                            na_action=na_action)["z"])
    nn = f.not_na
    if type == "response"
        out = _tr_zap(f.yi_f .- f.X_f * f.beta)
    elseif type == "pearson"
        out = _tr_zap(f.yi_f .- f.X_f * f.beta)
        se = fill(NaN, f.k_f); se[nn] = sqrt.(diag(f.M))
        out = out ./ se
    else
        e = _tr_zap(f.yi .- f.X * f.beta)
        L = try
            cholesky(Symmetric(_tr_chol2inv(f.M))).U               # R: chol() returns the upper factor
        catch
            throw(ErrorException("Could not take Cholesky decomposition of the marginal var-cov matrix."))
        end
        out = fill(NaN, f.k_f); out[nn] = L * e
    end
    na == :omit && (out = out[nn])
    na == :exclude && (out[.!nn] .= NaN)
    (na == :fail && any(.!nn)) && throw(ErrorException("Missing values in results."))
    return out
end

# ---- anova.rma for rma.mv fits ---------------------------------------------------------------------------------
# The generic anova(::Rma) handles btt tests of rma.mv fits; tests of linear combinations (X) need the per-row
# ddf of rma.mv (length(x$ddf) == p), and model comparisons need the rma.mv checks (V, not vi), R2/tau2 = NA and
# update(method="ML") for refit=TRUE. Those parts are translated here.

"""
    anova(x::RmaMv; btt, X, rhs, adjust, digits, fixed, L, abbrev, ...) -> AnovaWald
    anova(x1::RmaMv, x2::RmaMv; refit=false, df, test="LRT", digits) -> AnovaLRT / AnovaWald

R: `anova.rma` for `rma.mv` fits.
"""
function anova(x::RmaMv; btt=nothing, X=nothing, rhs=nothing, adjust=nothing, digits=nothing, fixed::Bool=false,
               L=nothing, abbrev::Bool=false, att=nothing, Z=nothing, kw...)
    att === nothing || throw(ArgumentError("Can only specify 'att' for location-scale models."))
    Z === nothing || throw(ArgumentError("Can only specify 'Z' for location-scale models."))
    L === nothing || (X = L)
    cs = _cs_ctx(x)     # R: a robust.rma object from clubSandwich = TRUE has its tests and degrees of freedom worked out afresh (robust_cs.jl)
    X === nothing && return invoke(anova, Tuple{Rma}, x; btt=btt, rhs=rhs, adjust=adjust, digits=digits, fixed=fixed, _cs=cs)
    dg = _rdigits_arg(digits, x)
    adj = _adjmethod(adjust)
    tt = x.test in _TR_TTESTS
    Xm = _numdesign(X, "X")
    (x.int_incl && size(Xm, 2) == x.p - 1) && (Xm = hcat(ones(size(Xm, 1)), Xm))
    size(Xm, 2) == x.p || throw(ArgumentError("Length or number of columns of 'X' ($(size(Xm, 2))) does not match the number of model coefficients ($(x.p))."))
    m = size(Xm, 1)
    rh = rhs === nothing ? zeros(m) : _expand1(rhs, m)
    length(rh) == m || throw(ArgumentError("Length of 'rhs' ($(length(rh))) does not match the number of linear combinations ($m)."))
    # R: X %*% x$beta. With coefficients fixed by 'beta', x$p counts only the estimated ones while beta has all of them,
    # so R stops here with "non-conformable arguments" (R computes ddf just before, without an error; JLFIX14)
    size(Xm, 2) == length(x.beta) || throw(ErrorException("non-conformable arguments"))
    cs === nothing || return _cs_anova_X(x, cs, Xm, x.beta, rhs, adj, dg, abbrev)
    ddf = if tt
        length(x.ddf) == 1 ? fill(x.ddf[1], m) : [minimum(x.ddf[Xm[j, :] .!= 0]) for j in 1:m]
    else
        fill(NaN, m)
    end
    Xb = Xm * x.beta .- rh
    vXb = Xm * x.vb * Xm'
    se = sqrt.(diag(vXb)); zval = Xb ./ se
    pval = tt ? [d > 0 ? _pt_two_sided(z, d) : NaN for (z, d) in zip(zval, ddf)] : [_pnorm_two_sided(z) for z in zval]
    QM = NaN; QMp = NaN; QMdf = missing
    if rank(Xm) == m
        QM = try _wald_form(Xb, vXb) catch; NaN end
        if tt
            QM /= m
            d2 = minimum(ddf)
            QMdf = (m, isinteger(d2) ? Int(d2) : d2); QMp = d2 > 0 ? _pf_upper(QM, m, d2) : NaN   # numeric 'dfs' need not be whole
        else
            QMdf = (m, missing); QMp = _pchisq_upper(QM, m)
        end
    end
    hyp = _hyp(Xm, rh, x.coefnames, dg.est)
    abbrev && (hyp = RmaList(NamedTuple{(Symbol("1"),)}((replace.(replace.(hyp[Symbol("1")], "factor(" => ""), ")" => ""),)), "data.frame"))
    adj === nothing || (pval = _padjust(pval, adj))
    return AnovaWald(_na(QM), QMdf, _na(QMp), Xb, se, zval, pval, nothing, m, "Wald.Xb",
                     (hyp=hyp, k=x.k, p=x.p, test=x.test, ddf=ddf, QMdf_na=QMdf === missing, digits=dg))
end

_tr_same(a, b) = size(a) == size(b) && isequal(a, b)

# metafor:::.is.nested
_tr_is_nested(Xf, Xr) = size(Xf, 1) == size(Xr, 1) && max(rank(Xf), rank(Xr)) == rank(hcat(Xf, Xr))

# R: update(model, method="ML") -- refit on the stored design (grouping variables rebuilt from their codes)
function _tr_refit_ml(f::RmaMv)
    wrapfit = _tr_as_refit(f)
    vf = _vcfix(f)
    fixv(fx, v) = (fx === nothing || isempty(fx)) ? nothing : [fx[j] ? v[min(j, length(v))] : NaN for j in eachindex(fx)]
    return with_logger(NullLogger()) do
        rma_mv(f.yi, f.V; mods=f.X, intercept=false, random=wrapfit.random, struct_=f.struct_, data=wrapfit.data, W=f.W,
               method="ML", test=f.test, dfs=f.dfs, level=f.level,
               sigma2=f.withS ? fixv(vf.sigma2, f.sigma2) : nothing, tau2=f.withG ? fixv(vf.tau2, f.tau2) : nothing,
               rho=f.withG ? fixv(vf.rho, f.rho) : nothing)
    end
end

function anova(object::RmaMv, object2::RmaMv; refit::Bool=false, df=nothing, test=nothing, digits=nothing, kwargs...)
    digits = _anova_digits_model(digits); _anova2_rchecks(object; kwargs...)
    _is_robust_mv(object) == _is_robust_mv(object2) || throw(ArgumentError("Class of 'object' must be the same as class of 'object2'."))
    tst = test === nothing ? "LRT" : _matcharg(test, ["LRT", "Wald"])
    dg = _rdigits_arg(digits, object)
    mf, mr = object, object2
    parms_f, parms_r = mf.parms, mr.parms
    df === nothing && parms_f == parms_r && throw(ArgumentError("Models have the same number of parameters."))
    if df === nothing && parms_f < parms_r
        mf, mr = object2, object
        parms_f, parms_r = mf.parms, mr.parms
    end
    if df === nothing
        (_tr_same(mf.yi, mr.yi) && _tr_same(mf.V, mr.V)) ||
            throw(ArgumentError("The observed outcomes and/or sampling variances/covariances are not equal in the full and reduced model."))
    else
        _tr_same(mf.yi, mr.yi) || throw(ArgumentError("The observed outcomes are not equal in the full and reduced model."))
    end
    (tst == "Wald" && mf.method != mr.method) && throw(ArgumentError("Full and reduced model must use the same 'method' for the model fitting."))
    (_isFE(mf.method) && !_isFE(mr.method)) && throw(ArgumentError("Full model uses a fixed- and reduced model uses a random/mixed-effects model."))
    if (mf.method == "ML" && mr.method == "REML") || (mr.method == "ML" && mf.method == "REML")
        throw(ArgumentError("Mismatch between the use of $(mf.method) and $(mr.method) estimation in the full versus reduced model."))
    end
    okm = ("FE", "EE", "CE", "ML", "REML")
    (tst == "LRT" && (!(mf.method in okm) || !(mr.method in okm))) && @warn "LRTs should be based on ML/REML estimation."
    if tst == "LRT" && mf.method == "REML" && !_tr_same(mf.X, mr.X)
        if refit
            mf = try _tr_refit_ml(mf) catch; throw(ErrorException("Refitting the full model with ML estimation failed.")) end
            mr = try _tr_refit_ml(mr) catch; throw(ErrorException("Refitting the reduced model with ML estimation failed.")) end
            parms_f, parms_r = mf.parms, mr.parms
        else
            @warn "REML comparisons not meaningful for models with different fixed effects\n(use 'refit=TRUE' to refit both models based on ML estimation)."
        end
    end
    (tst == "LRT" && !_tr_same(mf.X, mr.X) && !_tr_is_nested(mf.X, mr.X)) && @warn "The models being compared appear not to be nested."
    if tst == "Wald"
        btt = setdiff(mf.coefnames, mr.coefnames)
        isempty(btt) && throw(ArgumentError("Full and reduced models appear to contain the same moderators."))
        isempty(setdiff(mr.coefnames, mf.coefnames)) || throw(ArgumentError("There are coefficients in the reduced model that are not in the full model."))
        return anova(mf; btt=[findfirst(==(b), mf.coefnames) for b in btt])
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
    return AnovaLRT(copy(fsf), copy(fsr), parms_f, parms_r, LRT, pval, mf.QE, mr.QE, NaN, NaN, NaN, mf.method,
                    (class_f=["rma.mv", "rma"], digits=dg, type="LRT"))
end
