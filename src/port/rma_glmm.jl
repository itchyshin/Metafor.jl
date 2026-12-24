# SPDX-License-Identifier: GPL-2.0-only
#
# rma_glmm(): meta-analysis with generalised linear mixed-effects models (R: rma.glmm()).
# Translated from metafor R/rma.glmm.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer.
# Slice S6 (OR, UM.FS / UM.RS) completed later: conditional models CM.AL and CM.EL (glmm_cmel.jl), the measures
# IRR, PLO, IRLN, `package = "glmmTMB"` (Laplace), all `control` entries, the validation errors of R.
# The R calls to glm() are replaced by the glm.fit() replica in glmm_engine.jl, the calls to lme4::glmer() by the
# lme4 emulation in glmm_lme4.jl (PIRLS, Laplace / adaptive Gauss-Hermite deviance, the two optimisation stages,
# finite-difference Hessian), also for the experimental measures RR, PLN (log link) and RD, PR (identity link).
# `package = "glmmTMB"` uses the exact Laplace engine of glmm_engine.jl. See PROVENANCE-S6.md and
# PROVENANCE-glmm-datasets-util.md. Not translated (NotImplementedInPort): `package = "GLMMadaptive"` (not installed in
# the oracle; R's own error is reproduced), optimizer "clogit", `family=` in `...`.

using Logging: with_logger, NullLogger
using Statistics: mean, std
using LinearAlgebra: PosDefException, SingularException

# R's arithmetic for the rescaling of X (JLFIX14). R accumulates sums in a long double, which is a double on arm64
# macOS (where the oracles are made) and an 80-bit number on x86_64; here the sums are sequential doubles (Julia's
# mean / std sum pairwise, which differs from R in the last bit and can flip knife-edge glm fits, e.g. dat.lau1992 RD).
# colMeans(): sum / n
function _r_colmean(v::AbstractVector{Float64})
    s = 0.0
    for z in v
        s += z
    end
    return s / length(v)
end
# mean(): R's mean.default is sum / n refined by a second pass (summary.c); Julia's pairwise mean differs by an ulp
# on about half of random columns (761 of 1500 against R), this sequential version on none (0 of 1500).
function _r_mean(v::AbstractVector{Float64})
    n = length(v)
    m = _r_colmean(v)
    if isfinite(m)
        t = 0.0
        for z in v
            t += z - m
        end
        m += t / n
    end
    return m
end
# stats::var() / sd() = cov.c: a mean refined by a second pass, then sum((x - mean)^2) / (n - 1). On arm64 R's
# compiled loop runs its first 8 * floor(n / 8) squared deviations with a plain multiply and in-order adds, and the
# remaining n mod 8 with fused multiply-adds (checked bit for bit against R on 1500 fresh columns of length 3 to 70,
# 0 misses; the earlier plain loop missed 34 of them by 1 ulp). The oracles are made on arm64; x86_64 R differs.
function _r_var(v::AbstractVector{Float64})
    n = length(v)
    m = _r_colmean(v)
    if isfinite(m)
        s = 0.0
        for z in v
            s += z - m
        end
        m += s / n
    end
    ss = 0.0
    nb = 8 * (n ÷ 8)
    for i in 1:nb
        d = v[i] - m
        ss += d * d
    end
    for i in (nb + 1):n
        d = v[i] - m
        ss = fma(d, d, ss)
    end
    return ss / (n - 1)
end
_r_sd(v::AbstractVector{Float64}) = sqrt(_r_var(v))
# scale(): x - colMeans(x), then divided by sqrt(sum(x^2) / max(1, n - 1)) of the centred column (scale.default)
function _r_scale(v::AbstractVector{Float64})
    xc = v .- _r_colmean(v)
    ss = 0.0
    for z in xc
        ss += z^2
    end
    return xc ./ sqrt(ss / max(1, length(v) - 1))
end

"""
    RmaGlmm

Result of [`rma_glmm`](@ref) (R: class `c("rma.glmm", "rma")`). Field names follow R (`.` replaced by `_`).
NA is `missing` for scalar statistics, `NaN` in vectors.
"""
Base.@kwdef struct RmaGlmm <: Rma
    beta::Vector{Float64}
    se::Vector{Float64}
    zval::Vector{Float64}
    pval::Vector{Float64}
    ci_lb::Vector{Float64}
    ci_ub::Vector{Float64}
    vb::Matrix{Float64}
    tau2::Float64
    se_tau2::Union{Missing,Float64} = missing
    sigma2::Union{Missing,Float64} = missing
    rho::Union{Missing,Float64} = missing
    ci_lb_tau2::Union{Missing,Float64} = missing
    ci_ub_tau2::Union{Missing,Float64} = missing
    I2::Float64
    H2::Float64
    vt::Float64
    QE_Wld::Union{Missing,Float64} = missing
    QEp_Wld::Union{Missing,Float64} = missing
    QE_LRT::Union{Missing,Float64} = missing
    QEp_LRT::Union{Missing,Float64} = missing
    QE_df::Union{Missing,Int} = missing
    QM::Union{Missing,Float64} = missing
    QMdf::Tuple{Int,Union{Missing,Int}}
    QMp::Union{Missing,Float64} = missing
    k::Int
    k_f::Int
    k_yi::Int
    k_eff::Int
    k_all::Int
    p::Int
    p_eff::Int
    parms::Int
    int_only::Bool
    int_incl::Bool
    intercept::Bool
    yi::Vector{Float64}
    vi::Vector{Float64}
    X::Matrix{Float64}
    yi_f::Vector{Float64}
    vi_f::Vector{Float64}
    X_f::Matrix{Float64}
    ni::Vector{Float64}
    ni_f::Vector{Float64}
    ids::Vector{Int}
    not_na::Vector{Bool}
    not_na_yivi::Vector{Bool}
    slab::Vector{String}
    slab_null::Bool
    measure::String
    method::String
    model::String
    weighted::Bool = true
    test::String
    dfs::Union{Missing,Int} = missing
    btt::Vector{Int}
    m::Int
    digits::NamedTuple
    level::Float64
    nAGQ::Int
    add::Any = nothing
    to::Any = nothing
    drop00::Bool = true
    fit_stats::NamedTuple{(:ML, :REML),Tuple{Vector{Float64},Vector{Float64}}}
    se_warn::Bool = false
    ll_FE::Float64
    ll_QE::Float64
    ll_marginal::Float64
    coefnames::Vector{String}
    converged::Bool = true
    formula_mods::Union{Nothing,String} = nothing
    control::Any = nothing
    verbose::Int = 0
    package::String = "lme4"
    outdat::Any = nothing
    time::Float64 = 0.0
end

function Base.show(io::IO, x::RmaGlmm)
    print(io, "RmaGlmm(model=", x.model, ", method=", x.method, ", k=", x.k, ", beta=", round.(x.beta; digits=5),
          ", tau2=", round(x.tau2; digits=6), ")")
end

# `name`: the argument the column was given for (R names it in "Cannot find the object/variable ... specified for the 'ai'
# argument.")
_gl_getvec(v, data, name="data") = v === nothing ? nothing :
    (v isa Union{Symbol,AbstractString} ? _tovec(_fit_getx(Symbol(v), data, name)) : _tovec(v))

_gl_na(x) = (x isa Number && isnan(x)) ? missing : x

# R: vt <- (k.yi - p) / .tr(P). With as many studies with a finite yi as coefficients this is 0 / tr(P), and tr(P) is
# zero up to rounding: R returns NaN (I^2 and H^2 are NA) when the trace of its P is exactly zero, and 0 (I^2 = 100,
# H^2 = Inf) when it is a rounding residue. Which one it is rests on the last bit of R's own arithmetic, so P is formed
# as R forms it (.invcalc() and R's matrix products) where that arithmetic is available (macOS arm64, ls_rorder.jl).
# Elsewhere the result is 0, as it was before 22 December 2026: it equals R's in 68 of 90 seeded tables and in the
# one-study fits of test/port/runtests_rma_glmm.jl, where 0 / tr(P) of the portable arithmetic gave NaN against R's 0.
function _gl_vt_sat(Xyi, wi, P)
    _lsr_on() || return 0.0
    trP = tr(P)
    begin
        try
            k = length(wi)
            X = Matrix{Float64}(Xyi)
            W = zeros(k, k)
            for i in 1:k
                W[i, i] = wi[i]
            end
            PR = W .- MvROrder.mm(MvROrder.mm(MvROrder.mm(W, X), _lsr_invcalc(X, Vector{Float64}(wi))), MvROrder.crossprod(X, W))
            trP = 0.0
            for i in 1:k
                trP += PR[i, i]
            end
        catch
        end
    end
    return 0 / trP
end

# R: chol() of the Hessian failed: stop when it has NAs, otherwise warn and use qr.solve() (which stops when the
# matrix is singular at qr()'s tolerance 1e-7)
function _gl_qr_inv(h, what)
    lab = what == "T0" ? "ML" : what
    any(isnan, h) && throw(ErrorException("Cannot invert the Hessian for the $lab model."))
    @warn "Choleski factorization of Hessian failed. Trying inversion via QR decomposition."
    F = qr(h, ColumnNorm())
    d = abs.(diag(F.R))
    (isempty(d) || any(d .<= 1e-7 * d[1])) && throw(ErrorException("Cannot invert the Hessian for the $lab model."))
    return inv(F)
end

# ---------------------------------------------------------------- small R emulations

# R's pmatch(x, table, nomatch = 0) for strings: exact matches first, then unique partial matches
function _glmm_pmatch(xs, table)
    xs = String.(collect(xs)); table = String.(collect(table))
    res = zeros(Int, length(xs)); used = falses(length(table))
    for (i, x) in enumerate(xs)
        j = findfirst(==(x), table)
        if j !== nothing && !used[j]
            res[i] = j; used[j] = true
        end
    end
    for (i, x) in enumerate(xs)
        res[i] == 0 || continue
        isempty(x) && continue
        cand = [j for j in eachindex(table) if !used[j] && startswith(table[j], x)]
        if length(cand) == 1
            res[i] = cand[1]; used[cand[1]] = true
        end
    end
    return res
end

# R's match.arg(arg, choices) error message
function _glmm_match_arg(arg, choices::Vector{String})
    s = String(arg)
    s in choices && return s
    cand = [c for c in choices if startswith(c, s)]
    length(cand) == 1 && return cand[1]
    throw(ErrorException("'arg' should be one of " * join(["“" * c * "”" for c in choices], ", ")))
end

# control list (NamedTuple / Dict / nothing) -> Vector of (name, value)
function _glmm_control_pairs(control)
    control === nothing && return Pair{String,Any}[]
    control isa NamedTuple && return Pair{String,Any}[String(k) => v for (k, v) in pairs(control)]
    control isa AbstractDict && return Pair{String,Any}[String(k) => v for (k, v) in control]
    control isa AbstractVector && isempty(control) && return Pair{String,Any}[]
    throw(ArgumentError("'control' must be a list."))
end

# the sub-list of `control` whose (partially matched) name is `full` (R: pmatch(names(control), full, nomatch = 0))
function _glmm_sublist(pairs_, full::String)
    nm = first.(pairs_)
    pos = _glmm_pmatch(nm, [full])
    i = findfirst(==(1), pos)
    i === nothing && return Dict{String,Any}()
    v = pairs_[i].second
    return v === nothing ? Dict{String,Any}() : Dict{String,Any}(String(k) => val for (k, val) in (v isa NamedTuple ? pairs(v) : v))
end

# a sub-list entry with partial matching of the entry name
function _glmm_getpm(d::Dict{String,Any}, name::String, default)
    pos = _glmm_pmatch(collect(keys(d)), [name])
    ks = collect(keys(d))
    i = findfirst(==(1), pos)
    return i === nothing ? default : d[ks[i]]
end

const _GLMM_OPTIMIZERS = ["optim", "nlminb", "uobyqa", "newuoa", "bobyqa", "nloptr", "nlm", "hjk", "nmk", "mads", "ucminf",
                        "lbfgsb3c", "subplex", "BBoptim", "optimParallel", "clogit", "clogistic", "Nelder-Mead", "BFGS",
                        "CG", "L-BFGS-B", "SANN", "Brent", "Rcgmin", "Rvmmin"]
const _GLMM_OPTMETHODS = ["Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent"]

# R digits handling (.set.digits): scalar -> all entries; named vector -> partial names; default 4 for everything
function _glmm_digits(d)
    base = (est=4, se=4, test=4, pval=4, ci=4, var=4, sevar=4, fit=4, het=4)
    d === nothing && return base
    if d isa Real
        return map(_ -> Int(d), base)
    end
    nt = d isa NamedTuple ? d : NamedTuple(Symbol(k) => v for (k, v) in d)
    nms = string.(keys(base)); out = Dict{Symbol,Int}(keys(base) .=> values(base))
    for (k, v) in pairs(nt)
        pos = _glmm_pmatch([string(k)], nms)
        pos[1] > 0 && (out[Symbol(nms[pos[1]])] = Int(v))
    end
    return NamedTuple{keys(base)}(Tuple(out[k] for k in keys(base)))
end

"""
    rma_glmm(; ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, xi, mi, ti, ni, mods, measure, data, slab, subset,
             add=1/2, to="only0", drop00=true, intercept=true, model="UM.FS", method="ML", coding=1/2, cor=false,
             test="z", level=95, btt, nAGQ=7, verbose=false, digits, control, na_action="na.omit", kwargs...) -> RmaGlmm

Translation of R's `rma.glmm()` for the measures `"OR"` (models `"UM.FS"`, `"UM.RS"`, `"CM.EL"`, `"CM.AL"`), `"IRR"` (the
same, `"CM.AL"` becomes `"CM.EL"` as in R), `"PLO"` and `"IRLN"` (one-group outcomes), and R's experimental measures
`"RR"`, `"RD"` (models `"UM.FS"`, `"UM.RS"`) and `"PR"`, `"PLN"` (one-group outcomes; log link for RR and PLN, identity
link for RD and PR). The mixed models are fitted as `lme4::glmer()` fits them (same deviance, same two optimisation
stages, same finite-difference Hessian), so the estimates agree with R where its Nelder-Mead search stops. `mods` may be a vector,
matrix, `NamedTuple` or a formula string (with `data`). `control` is a `NamedTuple` or `Dict` with R's entries
(`optimizer`, `optmethod`, `optCtrl`, `glmCtrl`, `glmerCtrl`, `intCtrl`, `scaleX`, `evtol`, `dnchgcalc`, `dnchgprec`,
`hesspack`, `hessianCtrl`, `tau2tol`, `package`, `verbose`; partial names as in R). Arguments of `...` in R are
`vtype`, `tdist`, `outlist`, `onlyo1`, `addyi`, `addvi`, `time`, `retdat`, `family`, `retfit`, `skiphet`, `i2def`,
`link` (only the ones that matter are acted upon; other names give R's "Extra argument" warning). `link` may be
`"logit"`, `"log"` or `"identity"` for the binomial measures. `na_action` stands for `getOption("na.action")`.
"""
function rma_glmm(; kwargs...)
    res = _rma_glmm_entry(; kwargs...)
    _record_fit_call!(res, rma_glmm, (), (; kwargs...))      # R: x$call, for update() and formula()
    return res
end

function _rma_glmm_entry(; ai=nothing, bi=nothing, ci=nothing, di=nothing, n1i=nothing, n2i=nothing, x1i=nothing, x2i=nothing,
                  t1i=nothing, t2i=nothing, xi=nothing, mi=nothing, ti=nothing, ni=nothing, mods=nothing,
                  measure=nothing, data=nothing, slab=nothing, subset=nothing, add=1 / 2, to="only0",
                  drop00::Bool=true, intercept::Bool=true, model=nothing, method="ML", coding=1 / 2, cor::Bool=false,
                  test="z", level=95, btt=nothing, nAGQ::Int=7, verbose=false, digits=nothing, control=nothing,
                  na_action="na.omit", kwargs...)
    t_start = time()
    # R: if (missing(measure)) stop("Must specify the 'measure' argument.") (the default here stands for an argument not given)
    measure === nothing && throw(ErrorException("Must specify the 'measure' argument."))
    measure = String(measure)
    measure in ("OR", "IRR", "PLO", "IRLN", "PR", "RR", "RD", "PLN") || throw(ArgumentError("Unknown 'measure' specified."))
    method = String(method)
    method in ("FE", "EE", "CE", "ML") || throw(ArgumentError("Unknown 'method' specified."))
    coding in (1 / 2, 1, 0) || throw(ArgumentError("Unknown 'coding' option specified."))
    add isa AbstractVector && (add = first(add))
    to isa AbstractVector && (to = first(to))
    model_given = model !== nothing
    model = model === nothing ? "UM.FS" : String(model)
    model in ("UM.FS", "UM.RS", "CM.EL", "CM.AL") || throw(ArgumentError("Unknown 'model' specified."))
    (model == "CM.AL" && measure == "IRR") && (model = "CM.EL")
    if measure in ("PLO", "PR", "PLN", "IRLN") && model_given
        @warn "Argument 'model' not relevant for this outcome measure."
    end
    measure in ("OR", "IRR", "PLO", "IRLN") ||
        @warn "The use of this 'measure' is experimental - treat results with caution."
    (model in ("CM.EL", "CM.AL") && measure in ("RR", "RD")) &&
        throw(ArgumentError("Cannot use this measure with model='CM.EL' or model='CM.AL'."))
    na_action in ("na.omit", "na.exclude", "na.fail", "na.pass") ||
        throw(ArgumentError("Unknown 'na.action' specified under options()."))

    # ---- arguments of `...`
    ddd = Dict{Symbol,Any}(kwargs)
    known = (:vtype, :tdist, :outlist, :onlyo1, :addyi, :addvi, :time, :retdat, :family, :retfit, :skiphet, :i2def, :link)
    for kk in sort!(collect(keys(ddd)); by=string)
        kk in known || @warn "Extra argument ('$(kk)') disregarded."
    end
    vtype = get(ddd, :vtype, "LS")
    test = String(test)
    get(ddd, :tdist, nothing) === false && (test = "z")
    get(ddd, :tdist, nothing) === true && (test = "t")
    test in ("z", "t") || throw(ArgumentError("Unknown option specified for the 'test' argument."))
    onlyo1 = get(ddd, :onlyo1, false); addyi = get(ddd, :addyi, true); addvi = get(ddd, :addvi, true)
    i2def = String(get(ddd, :i2def, "1"))
    skiphet = get(ddd, :skiphet, false) === true
    digs = _glmm_digits(digits)
    verbose_in = verbose === true ? 1 : verbose === false ? 0 : Int(verbose)

    # ---- extract the data (R: arguments evaluated inside `data`; here column names given as Symbols)
    data = _fit_data(data)
    slab = _fit_getx(slab, data, "slab")
    subset = _fit_getx(_fit_chk_subset(subset), data, "subset")
    mods isa Symbol && (mods = _fit_getx(mods, data, "mods"))
    two_by_two = measure in ("OR", "RR", "RD")
    local tab::Dict{Symbol,Vector{Float64}}
    if two_by_two
        a_ = _gl_getvec(ai, data, "ai"); b_ = _gl_getvec(bi, data, "bi"); c_ = _gl_getvec(ci, data, "ci"); d_ = _gl_getvec(di, data, "di")
        n1_ = _gl_getvec(n1i, data, "n1i"); n2_ = _gl_getvec(n2i, data, "n2i")
        b_ === nothing && n1_ !== nothing && a_ !== nothing && (b_ = n1_ .- a_)
        d_ === nothing && n2_ !== nothing && c_ !== nothing && (d_ = n2_ .- c_)
        any(isnothing, (a_, b_, c_, d_)) && throw(ErrorException("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., ai, bi, ci, di or ai, n1i, ci, n2i)."))
        tab = Dict(:ai => copy(a_), :bi => copy(b_), :ci => copy(c_), :di => copy(d_))
    elseif measure == "IRR"
        v = [_gl_getvec(z, data, n) for (z, n) in zip((x1i, x2i, t1i, t2i), ("x1i", "x2i", "t1i", "t2i"))]
        any(isnothing, v) && throw(ErrorException("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., x1i, x2i, t1i, t2i)."))
        tab = Dict(:x1i => copy(v[1]), :x2i => copy(v[2]), :t1i => copy(v[3]), :t2i => copy(v[4]))
    elseif measure in ("PLO", "PR", "PLN")
        x_ = _gl_getvec(xi, data, "xi"); m_ = _gl_getvec(mi, data, "mi"); n_ = _gl_getvec(ni, data, "ni")
        m_ === nothing && n_ !== nothing && x_ !== nothing && (m_ = n_ .- x_)
        (x_ === nothing || m_ === nothing) && throw(ErrorException("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., xi, mi or xi, ni)."))
        tab = Dict(:xi => copy(x_), :mi => copy(m_))
    else
        x_ = _gl_getvec(xi, data, "xi"); t_ = _gl_getvec(ti, data, "ti")
        (x_ === nothing || t_ === nothing) && throw(ErrorException("Cannot compute outcomes. Check that all of the required information is specified\n  via the appropriate arguments (i.e., xi, ti)."))
        tab = Dict(:xi => copy(x_), :ti => copy(t_))
    end
    keys_tab = collect(keys(tab))
    k_all = length(first(values(tab)))
    slab_v = slab === nothing ? nothing : slab
    sub_idx = nothing
    if subset !== nothing
        length(subset) == 0 && throw(ArgumentError("Argument 'subset' is of length 0."))
        sub_idx = _subset_idx(subset, k_all)
        for kk in keys_tab
            tab[kk] = tab[kk][sub_idx]
        end
    end
    # R: link <- "logit" (OR, PLO), "log" (RR, PLN, IRR, IRLN), "identity" (RD, PR), unless given in `...`
    haskey(ddd, :family) && ddd[:family] !== nothing &&
        throw(NotImplementedInPort("rma_glmm(family=): a family object in `...`"))
    link = measure in ("OR", "PLO") ? :logit : measure in ("RD", "PR") ? :identity : :log
    if get(ddd, :link, nothing) !== nothing
        link = Symbol(String(ddd[:link]))
        (link in (:logit, :log, :identity) && !(measure in ("IRR", "IRLN") && link !== :log)) ||
            throw(NotImplementedInPort("rma_glmm(measure='$measure', link='$(link)')"))
    end

    # ---- yi, vi, ni
    esargs = Dict{Symbol,Any}(:add => add, :to => to, :vtype => vtype, :addyi => addyi, :addvi => addvi, :onlyo1 => onlyo1)
    two_by_two && (esargs[:drop00] = drop00)
    measure == "IRR" && (esargs[:drop00] = drop00)
    for kk in keys_tab
        esargs[kk] = _esc_na(tab[kk])
    end
    esc_log = _CollectLogger(Tuple{Logging.LogLevel,String}[])
    dat = with_logger(esc_log) do
        escalc(measure; esargs...)
    end
    # R: this warning of escalc() reaches the caller of rma.glmm() (add = 0 with a zero cell)
    any(r -> startswith(r[2], "Some 'yi' and/or 'vi' values equal to +-Inf"), esc_log.recs) &&
        @warn "Some 'yi' and/or 'vi' values equal to +-Inf. Recoded to NAs."
    yi = Float64[ismissing(v) ? NaN : v for v in dat.yi]
    vi = Float64[ismissing(v) ? NaN : v for v in dat.vi]
    ni_v = if two_by_two
        tab[:ai] .+ tab[:bi] .+ tab[:ci] .+ tab[:di]
    elseif measure == "IRR"
        tab[:t1i] .+ tab[:t2i]
    elseif measure == "IRLN"
        copy(tab[:ti])
    else
        tab[:xi] .+ tab[:mi]
    end
    ids = collect(1:k_all)

    # ---- model matrix (formulas are evaluated on the full data and subsetted afterwards)
    modsM, xnames_m, mods_formula, _ = _design(mods, data, k_all)
    xnames_m = _dotnames(xnames_m)
    formula_mods = (mods isa AbstractString) ? String(mods) : nothing
    if modsM !== nothing && size(modsM, 1) != k_all
        throw(ArgumentError("Number of rows in the model matrix ($(size(modsM, 1))) does not match the length of the the outcome vector ($(k_all))."))
    end
    mods_formula && (intercept = false)
    slab_null = slab_v === nothing
    local slab_s::Vector{String}
    if slab_null
        slab_s = string.(1:k_all)
    else
        any(z -> ismissing(z) || (z isa Real && isnan(z)), slab_v) && throw(ArgumentError("NAs in study labels."))
        length(slab_v) != k_all && throw(ArgumentError("Length of the 'slab' argument ($(length(slab_v))) does not correspond to the size of the dataset ($(k_all))."))
        slab_s = _slabtext.(slab_v)
    end
    if sub_idx !== nothing
        modsM === nothing || (modsM = modsM[sub_idx, :])
        slab_s = slab_s[sub_idx]; ids = ids[sub_idx]
    end
    anyDup = length(unique(slab_s)) != length(slab_s)
    anyDup && (slab_s = _make_unique(slab_s))
    k = length(yi)
    ni_f = copy(ni_v)

    # ---- drop00 and NAs in the table data
    if two_by_two && drop00
        id00 = ((tab[:ai] .== 0) .& (tab[:ci] .== 0)) .| ((tab[:bi] .== 0) .& (tab[:di] .== 0))
        for kk in (:ai, :bi, :ci, :di)
            tab[kk][id00] .= NaN
        end
    end
    if measure == "IRR" && drop00
        id00 = (tab[:x1i] .== 0) .& (tab[:x2i] .== 0)
        tab[:x1i][id00] .= NaN; tab[:x2i][id00] .= NaN
    end
    yi_f = copy(yi); vi_f = copy(vi)
    mods_f = modsM
    k_f = k
    has_na = falses(k)
    for kk in keys_tab
        has_na .|= isnan.(tab[kk])
    end
    modsM === nothing || (has_na .|= vec(any(isnan.(modsM); dims=2)))
    not_na = .!has_na
    if any(has_na)
        if na_action == "na.fail"
            throw(ErrorException("Missing values in studies."))
        end
        n = sum(has_na)
        @warn "$n $(n > 1 ? "studies" : "study") with NAs omitted from model fitting."
        for kk in keys_tab
            tab[kk] = tab[kk][not_na]
        end
        modsM = modsM === nothing ? nothing : modsM[not_na, :]
    end
    k = length(first(values(tab)))
    k < 1 && throw(ArgumentError("Processing terminated since k = 0."))

    # ---- NAs in yi / vi
    mods_yi = mods_f
    yivi_na = isnan.(yi) .| isnan.(vi)
    mods_yi === nothing || (yivi_na .|= vec(any(isnan.(mods_yi); dims=2)))
    not_na_yivi = .!yivi_na
    ni_y = ni_f
    if any(yivi_na)
        na_action == "na.fail" && throw(ErrorException("Missing yi/vi values."))
        yi = yi[not_na_yivi]; vi = vi[not_na_yivi]; ni_y = ni_f[not_na_yivi]
        mods_yi = mods_f === nothing ? nothing : mods_f[not_na_yivi, :]
        @warn "Some yi/vi values are NA."
    end
    k_yi = length(yi)

    # ---- X matrices
    if modsM === nothing && !intercept
        @warn "Must either include an intercept and/or moderators in the model.\nCoerced an intercept into the model."
        intercept = true
    end
    if modsM !== nothing && size(modsM, 2) == 0
        @warn "Cannot fit model with an empty model matrix. Coerced an intercept into the model."
        intercept = true
    end
    mk(M, kk) = intercept ? (M === nothing ? ones(kk, 1) : hcat(ones(kk), M)) : copy(M)
    X = mk(modsM, k); X_f = mk(mods_f, k_f); Xyi = mk(mods_yi, k_yi)
    names = vcat(intercept ? ["intrcpt"] : String[], modsM === nothing ? String[] : xnames_m)
    al = _redundant(X)
    if any(al)
        @warn "Redundant predictors dropped from the model."
        X = X[:, .!al]; X_f = X_f[:, .!al]; names = names[.!al]
    end
    # R: lm(yi ~ 0 + X.yi) stops when no study has a finite yi (add = 0 and no study with events in every cell)
    k_yi == 0 && throw(ErrorException("0 (non-NA) cases"))
    alyi = _redundant(Xyi)
    any(alyi) && (Xyi = Xyi[:, .!alyi])
    is_int = [_is_intercept(X[:, j]) for j in 1:size(X, 2)]
    if any(is_int)
        int_incl = true
        keep = .!is_int
        X = hcat(ones(k), X[:, keep]); X_f = hcat(ones(k_f), X_f[:, keep]); names = vcat(["intrcpt"], names[keep])
        intercept = true
    else
        int_incl = false
    end
    p = size(X, 2)
    # R: eigen() of the 0 x 0 cross-product stops when every predictor was dropped
    p == 0 && throw(ErrorException("0 x 0 matrix"))
    is_intyi = [_is_intercept(Xyi[:, j]) for j in 1:size(Xyi, 2)]
    any(is_intyi) && (Xyi = hcat(ones(k_yi), Xyi[:, .!is_intyi]))
    int_only = p == 1 && _is_intercept(X[:, 1])
    if method in ("FE", "EE", "CE")
        p > k && throw(ArgumentError("Number of parameters to be estimated is larger than the number of observations."))
    else
        (p + 1) > k && throw(ArgumentError("Number of parameters to be estimated is larger than the number of observations."))
    end
    btt_ = _set_btt(btt, p, int_incl, names)
    m = length(btt_)

    # ---- control
    cpairs = _glmm_control_pairs(control)
    con = Dict{String,Any}("verbose" => false, "package" => "lme4", "optimizer" => "nlminb", "optmethod" => "BFGS",
                           "scaleX" => true, "evtol" => 1e-7, "dnchgcalc" => "dFNCHypergeo", "dnchgprec" => 1e-10,
                           "hesspack" => "numDeriv", "tau2tol" => 1e-4, "ncpus" => 1, "parallel" => nothing, "cl" => nothing)
    cnames = collect(keys(con))
    cposi = _glmm_pmatch(first.(cpairs), cnames)
    for (i, pr) in enumerate(cpairs)
        cposi[i] > 0 && (con[cnames[cposi[i]]] = pr.second)
    end
    verbose_in > 0 && (con["verbose"] = verbose_in)
    vcon = con["verbose"]; vlevel = vcon === true ? 1 : vcon === false ? 0 : Int(vcon)
    optimizer = _glmm_match_arg(con["optimizer"], _GLMM_OPTIMIZERS)
    optmethod = _glmm_match_arg(con["optmethod"], _GLMM_OPTMETHODS)
    if optimizer in ("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent")
        optmethod = optimizer; optimizer = "optim"
    end
    package = _glmm_match_arg(con["package"], ["lme4", "GLMMadaptive", "glmmTMB"])
    (con["dnchgcalc"] != "dnoncenhypergeom" && con["dnchgcalc"] != "dFNCHypergeo") &&
        throw(ArgumentError("Unknown dnchgcalc method specified."))
    (optimizer in ("clogit", "clogistic") && method == "ML") &&
        throw(ArgumentError("Cannot use 'clogit' or 'clogistic' with method='ML'."))
    if package == "lme4" && measure in ("OR", "RR", "RD", "IRR") && model == "UM.RS" && method == "ML" && nAGQ > 1
        @warn "Not possible to fit RE/ME model='UM.RS' with nAGQ > 1 with glmer(). nAGQ automatically set to 1."
        nAGQ = 1
    end
    optCtrl = _glmm_sublist(cpairs, "optCtrl")
    glmCtrl = _glmm_sublist(cpairs, "glmCtrl")
    intCtrl = _glmm_sublist(cpairs, "intCtrl")
    hessianCtrl = _glmm_sublist(cpairs, "hessianCtrl")
    hesspack = _glmm_match_arg(con["hesspack"], ["numDeriv", "pracma", "calculus"])
    scaleX = con["scaleX"] === true
    evtol = Float64(con["evtol"])
    tau2tol = Float64(con["tau2tol"])
    dnchgprec = Float64(con["dnchgprec"])
    glm_eps = Float64(_glmm_getpm(glmCtrl, "epsilon", 1e-8)); glm_maxit = Int(_glmm_getpm(glmCtrl, "maxit", 25))
    int_rel = Float64(_glmm_getpm(intCtrl, "rel.tol", eps(Float64)^0.25))
    int_sub = Int(_glmm_getpm(intCtrl, "subdivisions", 100))

    # ---- required packages (R: requireNamespace); absent in the oracle library: GLMMadaptive, dfoptim, BB, optimx,
    #      lbfgsb3c, Epi, calculus
    need_pkg = (measure in ("OR", "RR", "RD", "IRR") &&
                ((model == "UM.FS" && method == "ML") || model == "UM.RS" || (model in ("CM.AL", "CM.EL") && method == "ML"))) ||
               (measure in ("PLO", "PR", "PLN", "IRLN") && method == "ML")
    need_pkg && package == "GLMMadaptive" && throw(ErrorException("Please install the 'GLMMadaptive' package to fit this model."))
    if measure == "OR" && model == "CM.EL"
        optimizer in ("hjk", "nmk", "mads") && throw(ErrorException("Please install the 'dfoptim' package to use this optimizer."))
        optimizer == "lbfgsb3c" && throw(ErrorException("Please install the 'lbfgsb3c' package to use this optimizer."))
        optimizer == "BBoptim" && throw(ErrorException("Please install the 'BB' package to use this optimizer."))
        optimizer in ("Rcgmin", "Rvmmin") && throw(ErrorException("Please install the 'optimx' package to use this optimizer."))
        optimizer == "optimParallel" && throw(NotImplementedInPort("optimizer 'optimParallel' (cluster) is not available."))
        if optimizer in ("optim", "nlminb", "uobyqa", "newuoa", "bobyqa", "nloptr", "nlm", "ucminf", "subplex")
            hesspack == "calculus" && throw(ErrorException("Please install the 'calculus' package to fit this model."))
        end
        optimizer == "clogit" && throw(NotImplementedInPort("optimizer 'clogit' crashes R 4.6.0 with survival 3.8.6 in the oracle environment (segfault from C stack overflow); it is not run and not available here."))
        optimizer == "clogistic" && throw(ErrorException("Please install the 'Epi' package to fit this model."))
    end
    _chkpd(X' * X; tol=evtol) || throw(ArgumentError("Model matrix not of full rank. Cannot fit model."))
    level_ = _level(level)

    # ---- rescale X (moderators in models with intercept)
    X_orig = copy(X)
    is_d = nothing; meanX = nothing; sdX = nothing
    if !int_only && int_incl && scaleX
        is_d = [_is_dummy(X[:, j]) for j in 1:p]
        # R: meanX <- colMeans(X[, 2:p]); sdX <- apply(X[, 2:p], 2, sd); X[, !is.d] <- apply(X[, !is.d], 2, scale)
        meanX = [_r_colmean(X[:, j]) for j in 2:p]
        sdX = [_r_sd(X[:, j]) for j in 2:p]
        for j in 1:p
            is_d[j] || (X[:, j] = _r_scale(X[:, j]))
        end
    end

    gh = _gl_hermegauss(max(nAGQ, 1))
    nagq_eff = package == "glmmTMB" ? 1 : nAGQ           # glmmTMB: Laplace
    fam = measure in ("IRR", "IRLN") ? :pois : :binom

    ll_FE = NaN; ll_QE = NaN; QEconv = false
    b2 = Float64[]; vb2 = zeros(0, 0)
    qe_glmer = false                       # the saturated model is a glmer() fit (lme4 emulation)
    beta = Float64[]; vb = zeros(0, 0); tau2 = 0.0
    sigma2 = missing; rho = missing
    se_tau2 = missing; ci_lb_tau2 = missing; ci_ub_tau2 = missing
    QE_Wld_direct = nothing
    parms = 0; p_eff = 0; k_eff = 0
    ll_ML = NaN; ll_marg = NaN
    converged = true
    se_warn = false
    method_out = method
    fe_method = method in ("FE", "EE", "CE")
    glmfit(args...; lk::Symbol=(args[1] === :pois ? :log : link), warn::Bool=true) = try
        r = _gl_glm(args...; epsilon=glm_eps, maxit=glm_maxit, link=lk)
        warn && foreach(w -> (@warn w), r.warnings)
        r
    catch e
        e isa NotImplementedInPort && rethrow()
        nothing
    end
    cannot(what) = throw(ErrorException("Cannot fit $what model (set 'verbose=TRUE' to obtain further details)."))
    lme4 = package == "lme4"
    l4ctrl = lme4 ? _l4_ctrl(_glmm_sublist(cpairs, "glmerCtrl")) : _L4Ctrl()
    # a glmer() fit: its warnings are passed on; any error is R's try-error (`nothing`)
    # lme4 2.0-1 passes the lower bounds of all parameters of a glmer() fit to its convergence check, so its test
    # "more coefficients than bounds" is never met and the check of the fixed-effect block of the Hessian is not made:
    # R gives the message about the whole Hessian only. The lme4 emulation still makes that check; its message is
    # not passed on.
    l4fe(w) = startswith(w, "fixed-effect Hessian is numerically singular") || occursin("degenerate fixed-effect Hessian", w)
    l4try(f) = try
        r = f()
        foreach(w -> (l4fe(w) || @warn w), r.warnings)
        r
    catch e
        e isa NotImplementedInPort && rethrow()
        nothing
    end

    if measure in ("OR", "RR", "RD", "IRR") && model in ("UM.FS", "UM.RS")
        # ---- unconditional models: two cells per study
        if fam === :binom
            xc = hcat(tab[:ai], tab[:ci]); nc = hcat(tab[:ai] .+ tab[:bi], tab[:ci] .+ tab[:di]); offc = zeros(k, 2)
        else
            xc = hcat(tab[:x1i], tab[:x2i]); nc = zeros(k, 2); offc = log.(hcat(tab[:t1i], tab[:t2i]))
        end
        cl = GlmmClusters(xc, nc; off=offc, fam=fam)
        x_flat = vec(permutedims(xc)); n_flat = vec(permutedims(nc)); off_flat = vec(permutedims(offc))
        group1 = repeat([1.0, 0.0], k)
        Zg = coding == 1 / 2 ? [0.5, -0.5] : coding == 1 ? [1.0, 0.0] : [0.0, 1.0]
        Xfit = repeat(X; inner=(2, 1)) .* group1
        const_ = ones(2k, 1)
        study_d = kron(Matrix{Float64}(I, k, k), ones(2, 1))
        study_g1 = study_d .* group1
        k_eff = 2k
        if model == "UM.FS"
            D_fe = k > 1 ? hcat(Xfit, study_d) : hcat(Xfit, const_)
            fe = glmfit(fam, D_fe, x_flat, n_flat, off_flat)
            fe === nothing && cannot("FE")
            ll_FE = fe.ll
            if !skiphet
                qe = k > 1 ? glmfit(fam, hcat(Xfit, study_d, study_g1), x_flat, n_flat, off_flat) : fe
                if qe === nothing
                    @warn "Cannot fit saturated model (set 'verbose=TRUE' to obtain further details)."
                else
                    QEconv = true; ll_QE = qe.ll
                    if k > 1
                        kk = qe.kept
                        kept_coef = qe.coef[kk]
                        b2 = kept_coef[(k + p + 1):end]
                        vb2 = qe.vcov[kk, kk][(k + p + 1):end, (k + p + 1):end]
                    end
                end
            end
            if fe_method
                beta = fe.coef[1:p]; vb = fe.vcov[1:p, 1:p]
                tau2 = 0.0; parms = p + k; p_eff = p + k
                ll_ML = ll_FE; ll_marg = ll_FE
            elseif lme4
                fit = l4try(() -> _l4_um_fs(fam, link, Xfit, study_d, Zg, x_flat, n_flat, off_flat, k, p, nAGQ, l4ctrl))
                fit === nothing && cannot("ML")
                beta, vb, tau2 = fit.beta, fit.vb, fit.tau2
                parms = p + k + 1; p_eff = p + k
                # R: ll.ML <- ll.QE - 1/2 * deviance(res.ML), or logLik(res.ML) when the saturated model failed
                ll_ML = !QEconv ? fit.ll : ll_QE - 0.5 * fit.dev_cond
                ll_marg = fit.ll + (nAGQ > 1 ? _gl_cell_saturated_ll(cl) : 0.0)
                converged = fit.converged
            else
                fit = _gl_fit_um_fs(cl, X, Zg, fe.coef, k, p, nagq_eff, gh)
                beta, vb, tau2 = fit.beta, fit.vb, fit.tau2
                parms = p + k + 1; p_eff = p + k
                # R: ll.ML <- ll.QE - 1/2 * deviance(res.ML); lme4's deviance() of a glmerMod is the *conditional*
                # deviance (sum of squared deviance residuals at the conditional modes), not the marginal one.
                ll_ML = package == "glmmTMB" ? fit.ll_marginal : !QEconv ? (nagq_eff > 1 ? fit.ll_marginal - _gl_cell_saturated_ll(cl) : fit.ll_marginal) : ll_QE - 0.5 * fit.dev_cond
                ll_marg = fit.ll_marginal
                converged = fit.converged
            end
        elseif lme4
            # ---- UM.RS as R fits it: three glmer() calls
            fe = k > 1 ? l4try(() -> _l4_um_rs_fe(fam, link, Xfit, const_, study_d, x_flat, n_flat, off_flat, k, p, nAGQ, l4ctrl)) : nothing
            fe === nothing && cannot("FE")
            ll_FE = fe.ll
            cellsat = nAGQ > 1 ? _gl_cell_saturated_ll(cl) : 0.0
            ll_marg = ll_FE + cellsat
            if !skiphet
                gq = glmfit(fam, hcat(Xfit, const_, study_g1), x_flat, n_flat, off_flat)     # aliasing pattern only (as in R)
                qe = gq === nothing ? nothing :
                     l4try(() -> _l4_um_rs_sat(fam, link, hcat(Xfit, const_, study_g1)[:, gq.kept], study_d, x_flat, n_flat,
                                               off_flat, k, p, nAGQ, fe.theta, l4ctrl))
                if qe === nothing
                    @warn "Cannot fit saturated model (set 'verbose=TRUE' to obtain further details)."
                else
                    ll_QE = qe.ll; b2 = qe.b2; vb2 = qe.vb2; QEconv = true; qe_glmer = true
                end
            end
            if fe_method
                beta = fe.beta; vb = fe.vb
                tau2 = 0.0; sigma2 = fe.sigma2
                parms = p + 1 + 1; p_eff = p + 1
                ll_ML = ll_FE
            else
                fit = l4try(() -> _l4_um_rs_ml(fam, link, Xfit, const_, study_d, Zg, x_flat, n_flat, off_flat, k, p, cor, l4ctrl))
                fit === nothing && cannot("ML")
                beta, vb = fit.beta, fit.vb
                tau2 = fit.tau2; sigma2 = fit.sigma2; rho = fit.rho
                parms = p + 1 + 2; p_eff = p + 1
                ll_ML = fit.ll; ll_marg = fit.ll
                converged = fit.converged
            end
        else
            fe = _gl_fit_um_rs_fe(cl, X, k, p, nagq_eff, gh)
            ll_FE = fe.ll
            if k > 1 && !skiphet
                qe = _gl_fit_um_rs_sat(cl, Xfit, const_, study_g1, k, p, nagq_eff, fe, x_flat, n_flat, off_flat, gh, glm_eps, glm_maxit)
                ll_QE = qe.ll; b2 = qe.b2; vb2 = qe.vb2; QEconv = true
            elseif k == 1 && !skiphet
                ll_QE = ll_FE; QEconv = true
            end
            ll_marg = ll_FE
            if nagq_eff > 1
                # lme4 quirk (verified against R): logLik() of a glmer fit with nAGQ > 1 omits the saturated-cell log
                # likelihood, i.e. equals the true marginal log likelihood minus ll_cellsat (< 0).
                cellsat = _gl_cell_saturated_ll(cl)
                ll_FE -= cellsat; ll_QE -= cellsat
            end
            if fe_method
                beta = fe.beta; vb = fe.vb
                tau2 = 0.0; sigma2 = fe.sigma2
                parms = p + 1 + 1; p_eff = p + 1
                ll_ML = ll_FE
            else
                fit = _gl_fit_um_rs_ml(cl, Xfit, const_, Zg, fe, k, p, cor, gh)
                beta, vb = fit.beta, fit.vb
                tau2 = fit.tau2; sigma2 = fit.sigma2; rho = fit.rho
                parms = p + 1 + 2; p_eff = p + 1
                ll_ML = fit.ll; ll_marg = fit.ll
                converged = fit.converged
            end
        end
    elseif (measure == "IRR" && model == "CM.EL") || (measure == "OR" && model in ("CM.AL", "CM.EL")) ||
           measure in ("PLO", "PR", "PLN", "IRLN")
        # ---- conditional models (and the one-group outcomes): one cell per study
        if measure == "OR"
            xc = reshape(tab[:ai], :, 1); nc = reshape(tab[:ai] .+ tab[:ci], :, 1)
            offc = reshape(log.((tab[:ai] .+ tab[:bi]) ./ (tab[:ci] .+ tab[:di])), :, 1); famc = :binom
        elseif measure == "IRR"
            xc = reshape(tab[:x1i], :, 1); nc = reshape(tab[:x1i] .+ tab[:x2i], :, 1)
            offc = reshape(log.(tab[:t1i] ./ tab[:t2i]), :, 1); famc = :binom
        elseif measure in ("PLO", "PR", "PLN")
            xc = reshape(tab[:xi], :, 1); nc = reshape(tab[:xi] .+ tab[:mi], :, 1); offc = zeros(k, 1); famc = :binom
        else
            xc = reshape(tab[:xi], :, 1); nc = zeros(k, 1); offc = reshape(log.(tab[:ti]), :, 1); famc = :pois
        end
        cl = GlmmClusters(xc, nc; off=offc, fam=famc)
        x1 = vec(xc); n1v = vec(nc); off1 = vec(offc)
        study = Matrix{Float64}(I, k, k)
        k_eff = k
        onegrp = measure in ("PLO", "PR", "PLN", "IRLN")
        linkc = onegrp ? link : :logit            # R: family = binomial in the conditional models
        fe = glmfit(famc, X, x1, n1v, off1; lk=linkc)
        fe === nothing && cannot("FE")
        ll_FE = fe.ll
        qe = nothing
        if !skiphet
            qe = k > 1 ? glmfit(famc, hcat(X, study), x1, n1v, off1; lk=linkc, warn=!onegrp) : fe
            if qe === nothing
                @warn "Cannot fit saturated model (set 'verbose=TRUE' to obtain further details)."
            else
                QEconv = true; ll_QE = qe.ll
                if k > 1
                    kk = qe.kept
                    kept_coef = qe.coef[kk]
                    b2 = kept_coef[(p + 1):end]
                    vb2 = qe.vcov[kk, kk][(p + 1):end, (p + 1):end]
                end
            end
        end
        ml_res = nothing
        if method == "ML" && lme4
            # For CM.EL this glmer() fit only gives the start of nlminb() on the exact-likelihood objective, which is not computed in
            # R's arithmetic (BiasedUrn's density and integrate() are not reproduced bit for bit); starting it from lme4-exact
            # values gains nothing and moves knife-edge fits (dat with two studies: R's nlminb stops with convergence = 1), so the
            # lme4-order path (glmm_lme4_exact.jl) is not used here.
            cmel_start = measure == "OR" && model == "CM.EL"
            # lme4's check.response.not.const: glmer() stops with "Response is constant" when all studies have the same
            # response (the proportion x/n, 0 for n = 0, of a binomial fit; the count of a Poisson fit), and rma.glmm()
            # then stops. Without it the fit runs to a boundary or returns the FE fit.
            let yresp = famc === :binom ? [n1v[i] == 0 ? 0.0 : x1[i] / n1v[i] for i in eachindex(x1)] : x1
                all(==(yresp[1]), yresp) && cannot("ML")
            end
            ml_res = l4try(() -> cmel_start ? GlmmROrder.without(() -> _l4_cond_ml(famc, linkc, X, x1, n1v, off1, k, p, nAGQ, l4ctrl)) :
                                              _l4_cond_ml(famc, linkc, X, x1, n1v, off1, k, p, nAGQ, l4ctrl))
            ml_res === nothing && cannot("ML")
            # R: ll.QE - 1/2 * deviance(res.ML); the conditional models use logLik(res.ML) when ll.QE is NA
            ll_ML = QEconv ? ll_QE - 0.5 * ml_res.dev_cond : onegrp ? NaN : ml_res.ll
            converged = ml_res.converged
            ll_marg = ml_res.ll + (nAGQ > 1 ? _gl_cell_saturated_ll(cl) : 0.0)
        elseif method == "ML"
            ml_res = _gl_fit_cond_ml(cl, X, fe.coef[1:p], p, nagq_eff, gh)
            ll_ML = package == "glmmTMB" ? ml_res.ll_marginal : !QEconv ? (nagq_eff > 1 ? ml_res.ll_marginal - _gl_cell_saturated_ll(cl) : ml_res.ll_marginal) : ll_QE - 0.5 * ml_res.dev_cond
            converged = ml_res.converged
            ll_marg = ml_res.ll_marginal
        end
        if measure == "OR" && model == "CM.EL"
            # start of the stand-in optimiser of the ML model: the exact maximum of the CM.AL likelihood (see _glmm_fit_cmel)
            ml_exact = (method == "ML" && lme4) ? _gl_fit_cond_ml(cl, X, fe.coef[1:p], p, nagq_eff, gh) : ml_res
            cres = _glmm_fit_cmel(tab, X, fe, qe, QEconv, ml_res, ml_exact, k, p, method, optimizer, optCtrl, hesspack,
                                hessianCtrl, String(con["dnchgcalc"]), dnchgprec, tau2tol, int_rel, int_sub, level_, m)
            beta = cres.beta; vb = cres.vb; tau2 = cres.tau2; parms = cres.parms; p_eff = p
            ll_FE = cres.ll_FE
            cres.ll_QE !== nothing && (ll_QE = cres.ll_QE)
            (!cres.QEconv && QEconv) && (ll_QE = NaN)
            QE_Wld_direct = cres.QE_Wld
            se_tau2 = cres.se_tau2; ci_lb_tau2 = cres.ci_lb_tau2; ci_ub_tau2 = cres.ci_ub_tau2
            se_warn = cres.se_warn
            method_out = cres.method
            QEconv = cres.QEconv
            if method == "ML"
                ll_ML = cres.ll_ML; ll_marg = cres.ll_ML
            else
                ll_ML = ll_FE
            end
            converged = cres.converged
        else
            if fe_method
                beta = fe.coef[1:p]; vb = fe.vcov[1:p, 1:p]
                tau2 = 0.0; parms = p; p_eff = p; ll_ML = ll_FE; ll_marg = ll_FE
            else
                beta, vb, tau2 = ml_res.beta, ml_res.vb, ml_res.tau2
                parms = p + 1; p_eff = p
            end
        end
    else
        throw(NotImplementedInPort("rma_glmm(measure='$measure', model='$model')"))
    end

    # ---- heterogeneity tests
    if k > 1 && QEconv
        if QE_Wld_direct !== nothing
            QE_Wld = QE_Wld_direct
        elseif !isempty(b2)
            QE_Wld = try
                if GlmmROrder.ON[] && qe_glmer
                    # R: c(t(b2.QE) %*% chol2inv(chol(vb2.QE)) %*% b2.QE), with R's own LAPACK and matrix product, for the
                    # glmer() fit of model = "UM.RS", whose vcov is R's bit for bit on this path. With a cell without
                    # events vb2.QE is singular to rounding (reciprocal condition number near 1e-16), and the Cholesky
                    # factor of another LAPACK then moves the statistic in the third digit. The saturated models of the
                    # other model types are glm() fits whose vcov is not R's to the bit; they keep the solve below.
                    bm = reshape(Vector{Float64}(b2), :, 1)
                    iV = MvROrder.chol2inv(MvROrder.chol(Matrix{Float64}(vb2)))
                    MvROrder.mm(MvROrder.mm(Matrix{Float64}(transpose(bm)), iV), bm)[1, 1]
                else
                    L = cholesky(Symmetric(vb2)).L
                    tmp = L \ b2
                    dot(tmp, tmp)
                end
            catch
                @warn "Cannot invert the Hessian for the saturated model."
                NaN
            end
        else
            QE_Wld = 0.0
        end
        QE_LRT = -2 * (ll_FE - ll_QE)
        !isnan(QE_Wld) && QE_Wld <= 0 && (QE_Wld = 0.0)
        QE_LRT <= 0 && (QE_LRT = 0.0)
        QE_df = k - p
        if QE_df > 0
            QEp_Wld = _pchisq_upper(QE_Wld, QE_df); QEp_LRT = _pchisq_upper(QE_LRT, QE_df)
        else
            QEp_Wld = 1.0; QEp_LRT = 1.0
        end
        QE_Wld = _gl_na(QE_Wld)
    else
        QE_Wld = missing; QE_LRT = missing; QEp_Wld = missing; QEp_LRT = missing; QE_df = missing
    end

    # ---- I^2 and H^2
    wi = 1 ./ vi
    W = Diagonal(wi)
    stXWX = inv(Xyi' * W * Xyi)
    P = W - W * Xyi * stXWX * Xyi' * W
    vt = i2def == "1" ? (k_yi - p == 0 ? _gl_vt_sat(Xyi, wi, P) : (k_yi - p) / tr(P)) : 1 / mean(wi)
    I2 = 100 * tau2 / (vt + tau2)
    H2 = tau2 / vt + 1

    # ---- Wald test of the moderators
    QM = try
        L = cholesky(Symmetric(vb[btt_, btt_])).L
        tmp = L \ beta[btt_]
        dot(tmp, tmp)
    catch
        @warn "Cannot invert the Hessian for the QM-test."
        NaN
    end

    # ---- scale back beta and vb
    if is_d !== nothing
        mX = zeros(p, p)
        mX[1, 1] = 1
        for j in 2:p
            mX[1, j] = -1 * (is_d[j] ? 0.0 : meanX[j - 1] / sdX[j - 1])
            mX[j, j] = is_d[j] ? 1.0 : 1 / sdX[j - 1]
        end
        beta = mX * beta
        vb = mX * vb * mX'
        X = X_orig
    end

    ddf = test == "t" ? k - p : nothing
    se = [v >= 0 ? sqrt(v) : NaN for v in diag(vb)]
    zval = beta ./ se
    if test == "t"
        QM = QM / m
        QMdf = (m, k - p)
        QMp = (k - p) > 0 ? _pf_upper(QM, m, k - p) : NaN
        pval = ddf > 0 ? [_pt_two_sided(z, ddf) for z in zval] : fill(NaN, p)
        crit = ddf > 0 ? _qt_upper(level_ / 2, ddf) : NaN
        dfs = ddf
    else
        QMdf = (m, missing)
        QMp = _pchisq_upper(QM, m)
        pval = [_pnorm_two_sided(z) for z in zval]
        crit = _qnorm_upper(level_ / 2)
        dfs = missing
    end
    ci_lb = beta .- crit .* se
    ci_ub = beta .+ crit .* se

    # ---- fit statistics
    ll_ML_ = fe_method ? ll_FE : ll_ML
    dev_ML = -2 * (ll_ML_ - ll_QE)
    AIC_ML = -2 * ll_ML_ + 2 * parms
    BIC_ML = -2 * ll_ML_ + parms * log(k_eff)
    kk_ = max(k_eff, parms + 2)
    AICc_ML = -2 * ll_ML_ + 2 * parms * kk_ / (kk_ - parms - 1)
    fit_stats = (ML=[ll_ML_, dev_ML, AIC_ML, BIC_ML, AICc_ML], REML=fill(NaN, 5))

    return RmaGlmm(; beta, se, zval, pval, ci_lb, ci_ub, vb, tau2, se_tau2, sigma2, rho, ci_lb_tau2, ci_ub_tau2, I2, H2, vt,
                   QE_Wld, QEp_Wld, QE_LRT=_gl_na(QE_LRT), QEp_LRT, QE_df, QM=_gl_na(QM), QMdf, QMp=_gl_na(QMp),
                   k, k_f, k_yi, k_eff, k_all, p, p_eff, parms, int_only, int_incl, intercept,
                   yi, vi, X, yi_f, vi_f, X_f, ni=ni_y, ni_f, ids, not_na, not_na_yivi, slab=slab_s, slab_null,
                   measure, method=method_out, model, test, dfs, btt=btt_, m, digits=digs, level=level_, nAGQ,
                   add, to, drop00, fit_stats, se_warn, ll_FE, ll_QE, ll_marginal=ll_marg, coefnames=names, converged,
                   formula_mods, control=cpairs, verbose=vlevel, package, outdat=tab, time=time() - t_start)
end

# ----------------------------------------------------------------------------------------------
# UM.FS, method="ML":  glmer(cbind(x, n-x) ~ 0 + X.fit + study + (0 + group | study), nAGQ = nAGQ)
# ----------------------------------------------------------------------------------------------
function _gl_fit_um_fs(cl, X, Zg, coef_fe, k, p, nagq, gh)
    xc = cl.x; nc = cl.n; off = cl.off
    if cl.fam === :binom
        nu0 = 0.5 .* (log.((xc[:, 1] .+ 0.5) ./ (nc[:, 1] .- xc[:, 1] .+ 0.5)) .+ log.((xc[:, 2] .+ 0.5) ./ (nc[:, 2] .- xc[:, 2] .+ 0.5)))
    else
        nu0 = 0.5 .* (log.(xc[:, 1] .+ 0.5) .- off[:, 1] .+ log.(xc[:, 2] .+ 0.5) .- off[:, 2])
    end
    base_fn = par -> hcat(X * par[1:p], zeros(k))
    zl_fn = par -> reshape(Zg .* par[p + 1], 2, 1)
    par0 = vcat(coef_fe[1:p], 0.5)
    lower = vcat(fill(-Inf, p), 0.0)
    par, nu, ll, conv = _gl_outer(cl, base_fn, zl_fn, [1, 1], par0, lower, nagq, nu0, gh)
    beta = par[1:p]; theta = par[p + 1]
    eta0 = base_fn(par) .+ nu
    eta = _gl_conditional_eta(cl, eta0, zl_fn(par))
    dev_cond = _gl_cond_deviance(cl, eta)
    V = _gl_observed_vcov(cl, base_fn, zl_fn, par, nu, [1, 1], nagq, gh)
    return (beta=beta, vb=V[1:p, 1:p], tau2=theta^2, dev_cond=dev_cond, ll_marginal=sum(ll), converged=conv)
end

# ----------------------------------------------------------------------------------------------
# UM.RS
# ----------------------------------------------------------------------------------------------
function _gl_rs_start_b0(cl)
    if cl.fam === :binom
        p0 = (sum(cl.x[:, 2]) + 0.5) / (sum(cl.n[:, 2]) + 1)
        return log(p0 / (1 - p0))
    end
    return log((sum(cl.x[:, 2]) + 0.5) / sum(exp.(cl.off[:, 2])))
end

# glmer(~ 0 + X.fit + const + (1 | study)): random study intercept; X.fit includes the group-1 dummy
function _gl_fit_um_rs_fe(cl, X, k, p, nagq, gh)
    Zi = reshape([1.0, 1.0], 2, 1)
    b0 = _gl_rs_start_b0(cl)
    base_fn = par -> hcat(X * par[1:p] .+ par[p + 1], fill(par[p + 1], k))
    zl_fn = par -> Zi .* par[p + 2]
    par0 = vcat(zeros(p), b0, 1.0)
    lower = vcat(fill(-Inf, p + 1), 0.0)
    par, _, ll, conv = _gl_outer(cl, base_fn, zl_fn, nothing, par0, lower, nagq, nothing, gh)
    V = _gl_observed_vcov(cl, base_fn, zl_fn, par, nothing, nothing, nagq, gh)
    return (beta=par[1:p], vb=V[1:p, 1:p], sigma2=par[p + 2]^2, b0=par[p + 1], theta=par[p + 2], ll=sum(ll), par=par,
            converged=conv)
end

# Saturated model of UM.RS: glmer(~ 0 + X.QE + (1 | study)), X.QE = [X.fit, const, study:group1] minus aliased
# columns. The group-1 cell of each study carries a free shift delta_i (profiled out).
function _gl_fit_um_rs_sat(cl, Xfit, const_, study_g1, k, p, nagq, fe, x_flat, n_flat, off_flat, gh, glm_eps, glm_maxit)
    Zi = reshape([1.0, 1.0], 2, 1)
    XQE = hcat(Xfit, const_, study_g1)
    glm = _gl_glm(cl.fam, XQE, x_flat, n_flat, off_flat; epsilon=glm_eps, maxit=glm_maxit)   # only used for the aliasing pattern (as in R)
    XQEk = XQE[:, glm.kept]
    a = cl.x[:, 1]; c = cl.x[:, 2]; n1 = cl.n[:, 1]; n2 = cl.n[:, 2]
    if cl.fam === :binom
        d0 = log.((a .+ 0.5) ./ (n1 .- a .+ 0.5)) .- log.((c .+ 0.5) ./ (n2 .- c .+ 0.5))
    else
        d0 = (log.(a .+ 0.5) .- cl.off[:, 1]) .- (log.(c .+ 0.5) .- cl.off[:, 2])
    end
    base_fn = par -> fill(par[1], k, 2)
    zl_fn = par -> Zi .* par[2]
    par0 = [fe.b0, fe.theta]
    par, nu, ll, _ = _gl_outer(cl, base_fn, zl_fn, [1, 0], par0, [-Inf, 0.0], nagq, d0, gh)
    Vf = _gl_observed_vcov(cl, base_fn, zl_fn, par, nu, [1, 0], nagq, gh)
    idx = vcat(1, 2 .+ (1:k))
    Vphi = Vf[idx, idx]
    A = zeros(2k, 1 + k)
    A[:, 1] .= 1.0
    for i in 1:k
        A[2i - 1, 1 + i] = 1.0
    end
    T = pinv(XQEk) * A
    coef = T * vcat(par[1], nu)
    V = T * Vphi * T'
    return (ll=sum(ll), b2=coef[(p + 2):end], vb2=V[(p + 2):end, (p + 2):end])
end

# glmer(~ 0 + X.fit + const + (group || study))  [cor=false]  or  (group | study)  [cor=true]; Laplace
function _gl_fit_um_rs_ml(cl, Xfit, const_, Zg, fe, k, p, cor, gh)
    Zm = hcat(ones(2), Zg)    # random intercept + random slope on `group`
    off = cl.off
    base_fn = par -> reshape(Xfit * par[1:p] .+ par[p + 1], 2, k)'
    if cor
        zl_fn = par -> Zm * [par[p + 2] 0.0; par[p + 3] par[p + 4]]
        par0 = vcat(fe.par[1:(p + 1)], fe.theta, 0.0, 0.5)
        lower = vcat(fill(-Inf, p + 1), 0.0, -Inf, 0.0)
    else
        zl_fn = par -> Zm .* reshape([par[p + 2], par[p + 3]], 1, 2)
        par0 = vcat(fe.par[1:(p + 1)], fe.theta, 0.5)
        lower = vcat(fill(-Inf, p + 1), 0.0, 0.0)
    end
    par, _, ll, conv = _gl_outer(cl, base_fn, zl_fn, nothing, par0, lower, 1, nothing, gh)
    V = _gl_observed_vcov(cl, base_fn, zl_fn, par, nothing, nothing, 1, gh)
    if cor
        L = [par[p + 2] 0.0; par[p + 3] par[p + 4]]
        S = L * L'
        sigma2, tau2 = S[1, 1], S[2, 2]
        rho = S[1, 2] / sqrt(tau2 * sigma2)
    else
        sigma2, tau2, rho = par[p + 2]^2, par[p + 3]^2, missing
    end
    return (beta=par[1:p], vb=V[1:p, 1:p], tau2=tau2, sigma2=sigma2, rho=rho, ll=sum(ll), converged=conv)
end

# ----------------------------------------------------------------------------------------------
# conditional / one-group ML: glmer(cbind(x, n-x) ~ 0 + X.fit + (1 | study), offset, family, nAGQ)
# ----------------------------------------------------------------------------------------------
function _gl_fit_cond_ml(cl, X, coef_fe, p, nagq, gh)
    base_fn = par -> reshape(X * par[1:p], :, 1)
    zl_fn = par -> reshape([par[p + 1]], 1, 1)
    par0 = vcat(coef_fe, 1.0)
    lower = vcat(fill(-Inf, p), 0.0)
    par, _, ll, conv = _gl_outer(cl, base_fn, zl_fn, nothing, par0, lower, nagq, nothing, gh)
    eta = _gl_conditional_eta(cl, base_fn(par), zl_fn(par))
    dev_cond = _gl_cond_deviance(cl, eta)
    V = _gl_observed_vcov(cl, base_fn, zl_fn, par, nothing, nothing, nagq, gh)
    return (beta=par[1:p], vb=V[1:p, 1:p], tau2=par[p + 1]^2, theta=par[p + 1], dev_cond=dev_cond, ll_marginal=sum(ll),
            converged=conv)
end

# ----------------------------------------------------------------------------------------------
# CM.EL (odds ratios, exact conditional likelihood): see glmm_cmel.jl
# ----------------------------------------------------------------------------------------------
function _glmm_fit_cmel(tab, X, fe, qe, QEconv, ml_res, ml_exact, k, p, method, optimizer, optCtrl, hesspack, hessianCtrl,
                      dnchgcalc, dnchgprec, tau2tol, int_rel, int_sub, level_, m_btt)
    st = [CmelStudy(tab[:ai][i], tab[:bi][i], tab[:ci][i], tab[:di][i]) for i in 1:k]
    fe_method = method in ("FE", "EE", "CE")
    # R's own path, step for step: control = list(dnchgcalc = "dnoncenhypergeom") with the default optimizer. R then
    # evaluates the density with its own routine (`_glmm_dnoncenhypergeom`, no BiasedUrn), so every step can be followed:
    # nlminb() (routine DRMNF, nlminb_drmnf.jl) on R's objective .dnchg from R's starting values, for the FE,
    # the saturated and the ML model, then numDeriv's Hessian of the same objective. Checked against R 5.3-4 run with
    # this setting (test/port/runtests_glmm_cmel_dnch.jl).
    rpath = optimizer == "nlminb" && dnchgcalc == "dnoncenhypergeom"
    rctrl = Pair{String,Float64}[String(kc) => Float64(vc) for (kc, vc) in optCtrl if vc isa Real]
    sort!(rctrl; by=first)
    rnlminb(start, f) = with_logger(NullLogger()) do
        NlminbDrmnf.nlminb(start, f; control=rctrl, trace_io=devnull)
    end
    # R: the ML nlminb() call is inside try(); an error of the objective (integrate(): non-finite function value) is
    # "Cannot fit ML model (set 'verbose=TRUE' to obtain further details)."
    rnlminb_ml(start, f) = try
        rnlminb(start, f)
    catch e
        e isa ErrorException || rethrow()
        throw(ErrorException("Cannot fit ML model (set 'verbose=TRUE' to obtain further details)."))
    end
    rdens = let ai = round.(Int, tab[:ai]), bi = round.(Int, tab[:bi]), ci = round.(Int, tab[:ci]), di = round.(Int, tab[:di])
        (i, t) -> _glmm_dnoncenhypergeom(ai[i], ai[i] + bi[i], ci[i] + di[i], ai[i] + ci[i], _cexp(_glmm_clamp_logor(t)))
    end
    # R: .dnchg(parms, random = FALSE) and .dnchg(parms, random = TRUE)
    rnll_fe(Xm, b) = (mu = Xm * b; -sum(_clog(rdens(i, mu[i])) for i in 1:k))
    function rnll_re(par)
        tau2_ = _cexp(par[p + 1]); sd_ = sqrt(tau2_); mu = X * par[1:p]; s_ = 0.0
        for i in 1:k
            # R: integrate() stops when the integrand is not finite ("non-finite function value"); the nlminb() call is inside try()
            f = t -> (tc = _glmm_clamp_logor(t); v = rdens(i, tc) * _plot_dnorm_r(tc, mu[i], sd_);
                      isfinite(v) || error("non-finite function value"); v)
            val, _, _ = _qagi(f; epsabs=int_rel, epsrel=int_rel, limit=int_sub)
            s_ += val > 0 ? _clog(val) : -Inf
        end
        -s_
    end
    # optimiser limits that R's optimisers would hit (iter.max / maxit / maxfun); this version's own optimiser is used
    maxit_lim = optimizer == "nlminb" ? _glmm_getpm(optCtrl, "iter.max", nothing) :
                optimizer == "optim" ? _glmm_getpm(optCtrl, "maxit", nothing) : nothing
    maxfun_lim = optimizer in ("uobyqa", "newuoa", "bobyqa") ? _glmm_getpm(optCtrl, "maxfun", nothing) : nothing
    conv_err(what, extra) = throw(ErrorException("Cannot fit $what model. Optimizer ($(_glmm_optimizer_label(optimizer))) did not achieve convergence ($extra)."))
    # R: numDeriv::hessian(.dnchg, x, method.args = hessianCtrl) (numderiv.jl): the whole list is numDeriv's method.args,
    # names matched exactly (eps, d, zero.tol, r, v; others kept and ignored), r = 16 unless given
    hess(fun, x) = hesspack == "pracma" ? _glmm_pracma_hessian(fun, x; h=Float64(_glmm_getpm(hessianCtrl, "h", eps(Float64)^(1 / 4)))) :
        numderiv_hessian(fun, x; method_args=numderiv_ctrl(hessianCtrl, 16))
    # FE model
    start = fe.coef[1:p]
    local bfe, nllfe, its, evals, ok
    if rpath
        rfe = rnlminb(vcat(start, 0.0), par -> rnll_fe(X, par[1:p]))
        rfe.convergence == 0 || conv_err("FE", "convergence = $(rfe.convergence)")
        bfe = rfe.par[1:p]; nllfe = rfe.objective; its = 0; evals = 0; ok = true
    else
        bfe, nllfe, its, evals, ok = _glmm_fit_fe(st, X, start)
    end
    optimizer in ("optim", "nlminb", "nloptr", "nlm", "subplex", "ucminf") || true
    if maxit_lim !== nothing && its > maxit_lim
        if optimizer == "nlminb"
            conv_err("FE", "convergence = 1")
        end
    end
    maxfun_lim !== nothing && evals > maxfun_lim && conv_err("FE", "ierr = 1")
    optimizer == "Brent" && throw(ErrorException("Cannot fit FE model (set 'verbose=TRUE' to obtain further details)."))
    ok || conv_err("FE", "convergence = 1")
    ll_FE = -nllfe
    # R: numDeriv::hessian(.dnchg, res.FE$par, method.args = list(r = 16)). With 16 Richardson steps the last
    # differences are taken at steps of 1e-6 of the estimate and R's value is dominated by rounding noise (dat.li2007:
    # se 0.01964, against 0.0272764 for the exact observed information and for R itself with r = 4; JLFIX13.md). Outside
    # R's own step-for-step path the exact Hessian (`_glmm_fe_hessian`) is used.
    hFE = rpath ? hess(b -> rnll_fe(X, b), bfe) : _glmm_fe_hessian(st, X, bfe)
    ch = try cholesky(Symmetric(hFE)) catch; nothing end
    # R: for the FE model a failed Choleski factorization is reported and the Hessian is inverted via QR
    vb_fe = ch !== nothing ? inv(ch) : fe_method ? _gl_qr_inv(hFE, method) : inv(hFE)
    # saturated model
    QE_Wld = nothing; ll_QE = nothing; QEconv_out = QEconv
    if QEconv && k > 1 && qe !== nothing
        kept = qe.kept
        study = Matrix{Float64}(I, k, k)
        XQE = hcat(X, study)[:, kept]
        b0 = qe.coef[kept]
        local bq, nllq, okq
        qconv = 1
        if rpath
            rq = rnlminb(vcat(b0, 0.0), par -> rnll_fe(XQE, par[1:(end - 1)]))
            bq = rq.par[1:(end - 1)]; nllq = rq.objective; okq = rq.convergence == 0; qconv = rq.convergence
        else
            bq, nllq, _, _, okq = _glmm_fit_fe(st, XQE, b0; maxit=100)
            if !okq
                # Newton's method fails when the Hessian is singular: a study whose table has one possible value given
                # its margins (all events in both groups, kept by drop00 = FALSE) leaves its coefficient, or a sum of
                # coefficients, without any effect on the likelihood. R fits this model with nlminb(), which leaves a
                # flat coefficient where it is and ends with code 0; the same optimiser (nlminb_drmnf.jl) is used then.
                rq = rnlminb(vcat(b0, 0.0), par -> _glmm_nll_fe(st, XQE, par[1:(end - 1)]))
                qconv = rq.convergence
                rq.convergence == 0 && ((bq, nllq, okq) = (rq.par[1:(end - 1)], rq.objective, true))
            end
        end
        if !okq
            @warn "Cannot fit saturated model. Optimizer ($(_glmm_optimizer_label(optimizer))) did not achieve convergence (convergence = $qconv)."
            QEconv_out = false
        else
            ll_QE = -nllq
            hq = rpath ? hess(b -> rnll_fe(XQE, b), bq) : _glmm_fe_hessian(st, XQE, bq)   # exact, as hFE
            p_QE = length(bq)
            is0 = [count(==(0.0), hq[:, j]) == p_QE for j in 1:p_QE]
            bq2 = bq[.!is0]; hq2 = hq[.!is0, .!is0]
            b2q = bq2[(p + 1):end]
            hA = hq2[1:p, 1:p]; hB = hq2[1:p, (p + 1):end]; hC = hq2[(p + 1):end, 1:p]; hD = hq2[(p + 1):end, (p + 1):end]
            cA = try cholesky(Symmetric(hA)) catch; nothing end
            if cA === nothing
                @warn "Cannot invert the Hessian for the saturated model."
                QE_Wld = NaN
            else
                Ivb2 = hD - hC * (inv(cA) * hB)
                QE_Wld = dot(b2q, Ivb2 * b2q)
            end
        end
    elseif QEconv && k == 1
        QE_Wld = 0.0
    end
    if fe_method
        return (beta=bfe, vb=vb_fe, tau2=0.0, parms=p, ll_FE=ll_FE, ll_QE=ll_QE, QE_Wld=QE_Wld, se_tau2=missing,
                ci_lb_tau2=missing, ci_ub_tau2=missing, se_warn=false, method=method, QEconv=QEconv_out, ll_ML=NaN, converged=true)
    end
    # ML model. R: optimizer(c(beta, log(tau2 + 0.01)), .dnchg, ...) started at the CM.AL (glmer) estimates.
    # The objective with R's integrate() tolerance (1.2e-4) is noisy, and so is its numDeriv Hessian: R's own se.tau2
    # for dat.nielweise2007 is 0.63779 with BiasedUrn and 0.64124 with control = list(dnchgcalc = "dnoncenhypergeom")
    # (0.54 percent apart, same beta and tau2 to 1e-10), so the Hessian-derived fields depend on the last digits of the
    # end point. The stand-in used here minimises with a tight integration tolerance by BFGS, started at the exact
    # maximum of the CM.AL likelihood (`ml_exact`), then evaluates the log likelihood and the Hessian with R's tolerance.
    fobj = rpath ? rnll_re : par -> _glmm_nll_re(st, X, par; rel_tol=int_rel, subdivisions=int_sub)
    ftight = par -> _glmm_nll_re(st, X, par; rel_tol=min(int_rel, 1e-9), subdivisions=max(int_sub, 200))
    local parm, parm_h, evalsm, okm
    rml = nothing
    if rpath
        # R: nlminb(start = c(beta, log(tau2 + 0.01)), .dnchg, random = TRUE, control = optCtrl) from the glmer estimates
        rml = rnlminb_ml(vcat(ml_res.beta, log(ml_res.tau2 + 0.01)), fobj)
        rml.convergence == 0 || conv_err("ML", "convergence = $(rml.convergence)")
        parm = rml.par; parm_h = parm; evalsm = 0; okm = true
    else
        # R's end point with R's default density routine (BiasedUrn) is that of nlminb() on R's noisy objective (integrate() tolerance 1.2e-4) from the glmer
        # estimates. beta, tau2 and the log likelihood are taken from R's own call with `rnll_re` (`parm`). The covariance matrix is not: R's r = 16 numDeriv
        # Hessian of that noisy objective is rounding noise, and the exact-density Hessian is not positive definite at every noisy end point, so the port keeps
        # evaluating it at the maximum of its own (tight) objective (`parm_h`, the stand-in minimiser started at the CM.AL estimates, as before).
        parm_h, _, evalsm, okm = _glmm_minimize(ftight, vcat(ml_exact.beta, log(ml_exact.tau2 + 0.01)))
        rml = optimizer == "nlminb" ? rnlminb_ml(vcat(ml_res.beta, log(ml_res.tau2 + 0.01)), rnll_re) : nothing
        parm = (rml !== nothing && rml.convergence == 0) ? rml.par : parm_h
    end
    maxfun_lim !== nothing && evalsm > maxfun_lim && conv_err("ML", "ierr = 1")
    (maxit_lim !== nothing && optimizer == "nlminb" && evalsm / (2 * length(parm) + 1) > maxit_lim) && conv_err("ML", "convergence = 1")
    if !okm && optimizer == "nlminb" && rml !== nothing && rml.convergence == 0
        # the stand-in minimiser (which only serves the Hessian) stalled, but R's own call, nlminb() on R's objective from the
        # glmer estimates, converged: its end point is the fit (R converges here too, e.g. campaign case c00297) and the
        # Hessian is taken there.
        parm_h = parm; okm = true
    elseif !okm && optimizer == "nlminb"
        # the stand-in stalled: run R's own call, nlminb(start = c(beta, log(tau2 + 0.01)), .dnchg, control = optCtrl)
        # from the glmer estimates on R's objective (the PORT routine DRMNF, nlminb_drmnf.jl), with R's convergence check
        nctrl = Pair{String,Float64}[String(kc) => Float64(vc) for (kc, vc) in optCtrl if vc isa Real]
        sort!(nctrl; by=first)
        res = with_logger(NullLogger()) do
            NlminbDrmnf.nlminb(vcat(ml_res.beta, log(ml_res.tau2 + 0.01)), fobj; control=nctrl, trace_io=devnull)
        end
        res.convergence == 0 || conv_err("ML", "convergence = $(res.convergence)")
        parm = res.par; parm_h = parm
    elseif !okm
        conv_err("ML", "convergence = 1")
    end
    nllm = fobj(parm)
    tau2eff0 = exp(parm[p + 1]) < tau2tol
    ll_ML = -nllm
    local hML
    if tau2eff0
        # R: method "T0": the coefficients and their var-cov matrix are those of the FE model, tau^2 = exp(par), se.tau2 = 0
        parm = vcat(bfe, parm[p + 1])
        hML = inv(vb_fe)
    elseif !rpath && hesspack != "pracma" && (a_ = numderiv_ctrl(hessianCtrl, nothing); haskey(a_, "r") && a_["r"] === nothing)
        # Ruling of 16 Dec 2026 (R2 read widely): R's default numDeriv Hessian of this objective (r = 16 Richardson steps)
        # is dominated by rounding and integration noise, and R's own other settings (r = 4 to 10, hesspack "pracma",
        # "calculus") contradict it (dat.bcg: QE.Wld 268.45 against 163.09, se 1e-5 to 1e-4 relative). With the default
        # hessianCtrl the port therefore takes an accurate Hessian: numDeriv's Richardson scheme with r = 4, at the end
        # point of the fit (as R evaluates its Hessian), of the objective integrated to a tight tolerance (`ftight`), so
        # that the differences are not taken of integration error. On dat.bcg this agrees with R's own r = 6, 8, 10,
        # pracma and calculus results to 1e-7 (se) and 1e-7 (se.tau2); r = 4 of R's own (loosely integrated) objective
        # is 3e-7 / 6e-6 away and fails outright on one data set where R's other settings work. An r given in
        # hessianCtrl, hesspack = "pracma" and R's step-for-step path (dnchgcalc = "dnoncenhypergeom") keep R's recipe.
        hML = numderiv_hessian(ftight, parm; method_args=numderiv_ctrl(hessianCtrl, 4))
    else
        hML = hess(fobj, parm_h)
    end
    chml = try cholesky(Symmetric(hML)) catch; nothing end
    vbf = chml === nothing ? _gl_qr_inv(hML, "ML") : inv(chml)
    vb = vbf[1:p, 1:p]
    any(diag(vb) .<= 0) && throw(ErrorException("Cannot compute var-cov matrix of the fixed effects."))
    tau2 = exp(parm[p + 1])
    se_tau2 = missing; ci_lb_tau2 = missing; ci_ub_tau2 = missing
    if !tau2eff0 && size(vbf, 1) > p && vbf[p + 1, p + 1] >= 0
        se_tau2 = sqrt(vbf[p + 1, p + 1]) * tau2
        crit = _qnorm_upper(level_ / 2)
        ci_lb_tau2 = exp(parm[p + 1] - crit * sqrt(vbf[p + 1, p + 1]))
        ci_ub_tau2 = exp(parm[p + 1] + crit * sqrt(vbf[p + 1, p + 1]))
    end
    tau2eff0 && (se_tau2 = 0.0)
    # R: unusually small / large standard errors compared with
    #    tmp <- try(rma.uni(measure="PETO", ai=ai, bi=bi, ci=ci, di=di, add=0, mods=X.fit, intercept=FALSE, skipr2=TRUE), silent=TRUE)
    # try() catches only an error of that rma.uni() call (its warnings are not muffled); a stop() of the port's rma_uni
    # is an ArgumentError / ErrorException (or a failed factorisation), anything else is a defect and propagates.
    # (Before JLFIX14 a keyword call rma_uni(yi=..., vi=...) always failed and an empty catch hid it, so the check
    # never ran.)
    se_warn = false
    tmp = try
        rma_uni(; measure="PETO", ai=tab[:ai], bi=tab[:bi], ci=tab[:ci], di=tab[:di], add=0, mods=X, intercept=false,
                skipr2=true)
    catch e
        e isa Union{ArgumentError,ErrorException,PosDefException,SingularException} || rethrow()
        nothing
    end
    if tmp !== nothing
        gvar1 = det(tmp.vb); gvar2 = det(vb)
        ratio = (gvar1 / gvar2)^(1 / (2 * m_btt))
        if !isnan(ratio) && ratio >= 100
            @warn "Standard errors of fixed effects appear to be unusually small. Treat results with caution."
            se_warn = true
        end
        if !isnan(ratio) && ratio <= 1 / 100
            @warn "Standard errors of fixed effects appear to be unusually large. Treat results with caution."
            se_warn = true
        end
    end
    return (beta=parm[1:p], vb=vb, tau2=tau2, parms=p + 1, ll_FE=ll_FE, ll_QE=ll_QE, QE_Wld=QE_Wld, se_tau2=se_tau2,
            ci_lb_tau2=ci_lb_tau2, ci_ub_tau2=ci_ub_tau2, se_warn=se_warn, method="ML", QEconv=QEconv_out, ll_ML=ll_ML,
            converged=true)
end

# marker for test/port/runtests_j30_numderiv.jl: CM.EL passes control$hessianCtrl to numDeriv as method.args
const _GLMM_HESS_METHOD_ARGS = true

_glmm_optimizer_label(o) = o in ("uobyqa", "newuoa", "bobyqa") ? "minqa::" * o : o == "nloptr" ? "nloptr::nloptr" :
                         o in ("ucminf", "subplex") ? o * "::" * o : o
