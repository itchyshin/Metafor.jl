# SPDX-License-Identifier: GPL-2.0-or-later
#
# rma_mv(), the multivariate / multilevel meta-analytic model, with logLik/predict.
# Ported from metafor R/rma.mv.r, R/misc.func.hidden.rma.mv.r (.process.G.aftersub, .process.G.afterrmna,
# .con.vcov.UN*, .con.E, .ll.rma.mv, .ddf.calc) and R/predict.rma.r (5.3-4), Copyright (C) Wolfgang Viechtbauer.
# NA is carried as NaN in vectors/matrices; scalar summary statistics use `missing` for NA.
#
# Slice S3 (pilot) ported: random = ~ 1 | a, ~ 1 | a/b, one '~ inner | outer' term with CS, HCS, UN, ID, DIAG.
# Wave W5 added: AR, HAR, CAR, SPEXP/SPGAU/SPLIN/SPRAT/SPSPH (with `dist`), GEN, GDIAG, a second
# '~ inner | outer' term (gamma2, phi), argument R with Rscale, W, sparse (accepted, dense algebra),
# cvvc, removal of inner-factor levels by NAs, and R's optim() Nelder-Mead / BFGS / CG routines.
# Not ported (raise NotImplementedInPort): optbeta/lambda1/lambda2, vccon, nearpd, restart, subset,
# phylogenetic structures, dist="gcd".

"""
    RmaMv

Result of [`rma_mv`](@ref). Field names follow R's `rma.mv` object (`.` replaced by `_`): `beta`, `se`,
`zval`, `pval`, `ci_lb`, `ci_ub`, `vb`, `sigma2`, `tau2`, `rho`, `gamma2`, `phi` (vectors; `[0.0]` for
absent components, as R's `0`), `QE`, `QEdf`, `QEp`, `QM`, `QMdf`, `QMp`, `k`, `k_f`, `k_all`, `p`,
`parms`, `test`, `dfs` (as specified; the numeric value after [`robust`](@ref)), `ddf`, `btt`, `m`,
`s_nlevels`, `s_names`, `g_names`, `g_nlevels`, `g_nlevels_f`, `g_levels_f`, `g_levels_k` (also as
`g_nlevels_k`), `g_levels_comb_k`, `h_*` (same for the second term), `G`, `H`, `V`, `M`, `X`, `yi`, `vi`,
`fit_stats` (`(ML=..., REML=...)`, each `[ll, dev, AIC, BIC, AICc]`), `struct_` (R's `struct`; two
elements), `withS/withG/withH`, `vc_fix`, `vvc` (variance-component var-cov matrix when `cvvc` was
requested, else `nothing`). `robust` is `nothing` unless the object came from [`robust`](@ref).
"""
Base.@kwdef struct RmaMv <: Rma
    beta::Vector{Float64}
    se::Vector{Float64}
    zval::Vector{Float64}
    pval::Vector{Float64}
    ci_lb::Vector{Float64}
    ci_ub::Vector{Float64}
    vb::Matrix{Float64}
    sigma2::Vector{Float64}
    tau2::Vector{Float64}
    rho::Vector{Float64}
    gamma2::Vector{Float64}
    phi::Vector{Float64}
    QE::Union{Missing,Float64}
    QEdf::Int
    QEp::Union{Missing,Float64}
    QM::Union{Missing,Float64}
    QMdf::Tuple{Int,Union{Missing,Float64}}
    QMp::Union{Missing,Float64}
    k::Int
    k_f::Int
    k_all::Int
    p::Int
    parms::Int
    int_only::Bool
    int_incl::Bool
    intercept::Bool
    allvipos::Bool
    coef_na::Vector{Bool}
    yi::Vector{Float64}
    vi::Vector{Float64}
    V::Matrix{Float64}
    X::Matrix{Float64}
    yi_f::Vector{Float64}
    X_f::Matrix{Float64}
    M::Matrix{Float64}
    G::Union{Nothing,Matrix{Float64}}
    H::Union{Nothing,Matrix{Float64}}
    not_na::Vector{Bool}
    ids::Vector{Int}
    slab::Vector{String}
    measure::String
    method::String
    weighted::Bool
    test::String
    dfs::Union{String,Float64,Vector{Float64}}
    ddf::Vector{Float64}
    s2w::Float64
    btt::Vector{Int}
    m::Int
    level::Float64
    fit_stats::NamedTuple{(:ML, :REML),Tuple{Vector{Float64},Vector{Float64}}}
    vc_fix::NamedTuple
    withS::Bool
    withG::Bool
    withH::Bool
    sigma2s::Int
    tau2s::Int
    rhos::Int
    gamma2s::Int
    phis::Int
    s_names::Vector{String}
    g_names::Vector{String}
    h_names::Vector{String}
    s_levels::Vector{Vector{String}}
    s_nlevels::Vector{Int}
    s_nlevels_f::Vector{Int}
    g_nlevels::Vector{Int}
    g_nlevels_f::Vector{Int}
    g_levels_f::Vector{String}
    g_levels_k::Vector{Int}
    g_levels_comb_k::Vector{Int}
    g_inner_f::Vector{String}
    s_codes::Vector{Vector{Int}}
    g_codes::Vector{Vector{Int}}
    struct_::Vector{String}
    coefnames::Vector{String}
    opt_res::NamedTuple
    robust::Union{Nothing,NamedTuple} = nothing
    # ---- added in wave W5 (defaults keep older constructors, e.g. robust(), working)
    h_nlevels::Vector{Int} = Int[]
    h_nlevels_f::Vector{Int} = Int[]
    h_levels_f::Vector{String} = String[]
    h_levels_k::Vector{Int} = Int[]
    h_levels_comb_k::Vector{Int} = Int[]
    vvc::Union{Nothing,Matrix{Float64}} = nothing
    W::Union{Nothing,Matrix{Float64}} = nothing
    withR::Bool = false
    Rscale::String = "cor"
    sparse::Bool = false
    h_codes::Vector{Vector{Int}} = Vector{Int}[]
end

function Base.getproperty(x::RmaMv, s::Symbol)
    s === :g_nlevels_k && return getfield(x, :g_levels_k)   # name used by the task description; R's field is g.levels.k
    s === :k_eff && return getfield(x, :k)   # rma.mv sets k.eff <- k and p.eff <- p
    s === :p_eff && return getfield(x, :p)
    return getfield(x, s)
end
Base.propertynames(x::RmaMv, private::Bool=false) = (fieldnames(RmaMv)..., :g_nlevels_k, :k_eff, :p_eff)

function Base.show(io::IO, x::RmaMv)
    print(io, "RmaMv(method=", x.method, ", k=", x.k, ", p=", x.p, ", sigma2=", round.(x.sigma2; digits=4),
          ", tau2=", round.(x.tau2; digits=4), ", rho=", round.(x.rho; digits=4), ", beta=", round.(x.beta; digits=4), ")")
end

# ---------------------------------------------------------------- helpers

_lbl(x) = x isa Real && isinteger(x) ? string(Int(x)) : string(x)

# R's factor(): sorted levels (numeric order for numbers) -> (levels, integer codes)
function _mv_factor(v, what)
    vals = collect(v)
    any(x -> ismissing(x) || (x isa Real && isnan(x)), vals) &&
        throw(ArgumentError("No NAs allowed in variables specified in the 'random' argument."))
    if all(x -> x isa Real, vals)
        u = sort(unique(Float64.(vals)))
        return [_lbl(x) for x in u], [searchsortedfirst(u, Float64(x)) for x in vals]
    end
    s = string.(vals)
    u = sort(unique(s))
    return u, [searchsortedfirst(u, x) for x in s]
end

function _mv_getvar(data, name)
    data === nothing && throw(ArgumentError("A 'random' formula was specified but no 'data' were supplied."))
    try
        return collect(data[Symbol(name)])
    catch
        throw(ArgumentError("Variable '$name' not found in 'data'."))
    end
end

const _IDENT = r"^[A-Za-z_.][A-Za-z0-9_.]*$"

# -> vector of (kind = :s/:g, lhs, outer, dbl)
function _parse_random(random)
    random === nothing && return NamedTuple[]
    rs = random isa AbstractString ? [random] : collect(random)
    terms = NamedTuple[]
    for f in rs
        f isa AbstractString || throw(ArgumentError("All elements of 'random' must be formulas (strings such as \"~ 1 | study\")."))
        s = replace(String(f), r"\s+" => "")
        startswith(s, "~") || throw(ArgumentError("Formula in 'random' must start with '~'."))
        occursin("|", s) || throw(ArgumentError("All formulas in 'random' must contain a grouping variable after the | symbol."))
        occursin("\$", s) && throw(ArgumentError("Cannot use '\$' notation in formulas in the 'random' argument (use the 'data' argument instead)."))
        occursin(":", s) && throw(ArgumentError("Cannot use ':' notation in formulas in the 'random' argument (use 'interaction()' instead)."))
        occursin("%in%", s) && throw(ArgumentError("Cannot use '%in%' notation in formulas in the 'random' argument."))
        dbl = occursin("||", s)
        s = replace(s, "||" => "|")
        parts = split(s[2:end], "|")
        length(parts) == 2 || throw(ArgumentError("Cannot parse random formula '$f'."))
        lhs, rhs = String(parts[1]), String(parts[2])
        rv = String.(split(rhs, "/"))
        for v in rv
            occursin(_IDENT, v) || throw(NotImplementedInPort("Term '$v' in the 'random' formula is not supported (only plain variable names)."))
        end
        if lhs == "1"
            push!(terms, (kind=:s, lhs=lhs, outer=rv, dbl=dbl))
        else
            length(rv) > 1 && throw(ArgumentError("Cannot use '~ inner | outer1/outer2' type terms in the 'random' argument."))
            push!(terms, (kind=:g, lhs=lhs, outer=rv, dbl=dbl))
        end
    end
    count(t -> t.kind == :g, terms) > 2 && throw(ArgumentError("Only up to two '~ inner | outer' formulas allowed in the 'random' argument."))
    return terms
end

_mv_expand1(x, n) = length(x) == 1 ? fill(float(ismissing(x[1]) ? NaN : x[1]), n) : Float64[ismissing(v) ? NaN : float(v) for v in x]

# lower-triangle (column-major) positions of an n x n matrix
_lowtri(n) = [(i, j) for j in 1:n for i in (j + 1):n]

const _SPSTRUCTS = ("SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH")
const _GENSTRUCTS = ("GEN", "GDIAG")
const _PLAINSTRUCTS = ("CS", "HCS", "UN", "AR", "HAR", "CAR", "ID", "DIAG")

# .con.vcov.UN(): var-cov matrix from variances and correlations (vccov: covariances)
function _con_vcov_UN(vars, cors; vccov::Bool=false)
    n = length(vars)
    if vccov
        G = zeros(n, n)
        for (q, (i, j)) in enumerate(_lowtri(n))
            G[i, j] = cors[q]; G[j, i] = cors[q]
        end
        for i in 1:n; G[i, i] = vars[i]; end
        return G
    end
    R = ones(n, n)
    for (q, (i, j)) in enumerate(_lowtri(n))
        R[i, j] = cors[q]; R[j, i] = cors[q]
    end
    s = sqrt.(vars)
    return (Diagonal(s) * R) * Diagonal(s)
end

# .con.vcov.UN.chol(): tcrossprod of the lower-triangular matrix with diagonal `vars` and elements `covs`
function _con_vcov_UN_chol(vars, covs)
    n = length(vars)
    L = zeros(n, n)
    for (q, (i, j)) in enumerate(_lowtri(n))
        L[i, j] = covs[q]
    end
    for i in 1:n
        L[i, i] = vars[i]
    end
    return L * L'
end

# ---------------------------------------------------------------- '~ inner | outer' terms

# What .process.G.aftersub() + .process.G.afterrmna() leave behind for one term (G or H).
struct _Term
    struct_::String
    isG::Bool
    Z1::Matrix{Float64}          # after NA removal
    Z2::Matrix{Float64}
    Z2Z2t::Matrix{Float64}
    Dmat::Union{Nothing,Matrix{Float64}}
    values::Vector{Float64}      # CAR: sorted unique inner values
    levels_r::Vector{Bool}       # inner levels removed by NA removal
    nlev::Int                    # ncol(Z1): dimension of E
    tau2s::Int
    rhos::Int
    tau2_arg::Vector{Float64}    # NaN = estimate
    rho_arg::Vector{Float64}
    chol::Bool
end

_isSP(st) = st in _SPSTRUCTS
_isGEN(st) = st in _GENSTRUCTS

_rowkey(M, i) = join((string(M[i, j]) for j in 1:size(M, 2)), " + ")

# ---- .process.G.aftersub(): everything that does not depend on which rows are NA
# innercols: vector of raw columns (one variable for the plain structures; several for SP/GEN/GDIAG, as numeric matrix `innerM`)
function _proc_aftersub(isG::Bool, st::String, inner, innerM, outer, names, tau2, rho, k)
    sp = _isSP(st); gen = _isGEN(st)
    tl = isG ? "tau2" : "gamma2"; rl = isG ? "rho" : "phi"
    nin = (sp || gen) ? size(innerM, 2) : 1
    if st in _PLAINSTRUCTS && length(names) != 2
        throw(ArgumentError("Only a single inner variable allowed for an '~ inner | outer' term when 'struct=\"$st\"'."))
    end
    values = Float64[]
    if st == "CAR"
        all(x -> x isa Real, inner) || throw(ArgumentError("Inner variable in '~ inner | outer' term must be numeric for 'struct=\"CAR\"'."))
        values = sort(unique(round.(Float64.(inner); digits=8)))
    end
    outer_lv, outer_codes = _mv_factor(outer, "outer")
    nout = length(outer_lv)
    inner_lv = String[]; inner_codes = Int[]; keys = String[]; nlev = 0
    if sp || gen
        any(isnan, innerM) && throw(ArgumentError("No NAs allowed in variables specified via the 'random' argument."))
        keys = [_rowkey(innerM, i) for i in 1:k]
        inner_lv = sort(unique(keys))
        nlev = length(inner_lv)
    else
        inner_lv, inner_codes = _mv_factor(inner, "inner")
        nlev = length(inner_lv)
    end
    # numbers of variance components / correlations
    if st in ("CS", "ID", "AR", "CAR") || sp
        tau2s = 1; rhos = 1
    elseif st in ("HCS", "DIAG", "HAR")
        tau2s = nlev; rhos = 1
    elseif st == "UN"
        tau2s = nlev; rhos = nlev > 1 ? nlev * (nlev - 1) ÷ 2 : 1
    elseif st == "GEN"
        tau2s = nin; rhos = nin > 1 ? nin * (nin - 1) ÷ 2 : 1
    else # GDIAG
        tau2s = nin; rhos = 1
    end
    tau2v = tau2 === nothing ? fill(NaN, tau2s) : _mv_expand1(tau2, tau2s)
    rhov = rho === nothing ? fill(NaN, rhos) : _mv_expand1(rho, rhos)
    length(tau2v) == tau2s || throw(ArgumentError("Length of the $tl argument ($(length(tau2v))) does not match the actual number of variance components ($tau2s)."))
    length(rhov) == rhos || throw(ArgumentError("Length of the $rl argument ($(length(rhov))) does not match the actual number of correlations ($rhos)."))
    any(x -> !isnan(x) && x < 0, tau2v) && throw(ArgumentError("Specified value(s) of $tl must be >= 0."))
    if st == "CAR" && any(x -> !isnan(x) && (x > 1 || x < 0), rhov)
        throw(ArgumentError("Specified value(s) of $rl must be in [0,1]."))
    end
    if sp && any(x -> !isnan(x) && x < 0, rhov)
        throw(ArgumentError("Specified value(s) of $rl must be >= 0."))
    end
    if !(st == "CAR" || sp) && any(x -> !isnan(x) && (x > 1 || x < -1), rhov)
        throw(ArgumentError("Specified value(s) of $rl must be in [-1,1]."))
    end
    Z1 = if st in _PLAINSTRUCTS
        nlev == 1 ? ones(k, 1) : Float64[inner_codes[i] == l ? 1.0 : 0.0 for i in 1:k, l in 1:nlev]
    elseif sp
        Matrix{Float64}(I, k, k)
    else
        Matrix{Float64}(innerM)
    end
    Z2 = nout == 1 ? ones(k, 1) : Float64[outer_codes[i] == l ? 1.0 : 0.0 for i in 1:k, l in 1:nout]
    return (; st, sp, gen, names, inner_lv, inner_codes, keys, innerM, outer_lv, outer_codes, nlev_f=nlev, nout_f=nout,
            values, tau2s, rhos, tau2=tau2v, rho=rhov, Z1, Z2, nin)
end

# distance matrix of the (non-NA) inner variables for the spatial structures
function _dist_matrix(spec, innerM_k, first_labels, st)
    if spec isa Tuple && length(spec) == 2 && spec[2] isa AbstractMatrix
        labs = string.(spec[1]); M = Matrix{Float64}(spec[2])
    elseif spec isa AbstractMatrix
        M = Float64[ismissing(x) ? NaN : float(x) for x in spec]
        labs = string.(1:size(M, 1))
    else
        meth = String(spec)
        ms = ["euclidean", "maximum", "manhattan", "gcd"]
        hit = filter(m -> startswith(m, meth), ms)
        isempty(hit) && throw(ArgumentError("Argument 'dist' must be one of 'euclidean', 'maximum', 'manhattan', or 'gcd'."))
        meth = hit[1]
        meth == "gcd" && throw(NotImplementedInPort("dist='gcd' (needs the sp package) is not ported."))
        n = size(innerM_k, 1)
        D = zeros(n, n)
        for i in 1:n, j in 1:n
            d = abs.(innerM_k[i, :] .- innerM_k[j, :])
            D[i, j] = meth == "euclidean" ? sqrt(sum(abs2, d)) : meth == "maximum" ? maximum(d) : sum(d)
        end
        return D
    end
    any(isnan, M) && throw(ArgumentError("No missing values allowed in matrices specified via 'dist'."))
    size(M, 1) == size(M, 2) || throw(ArgumentError("Distance matrices specified via 'dist' must be square matrices."))
    maximum(abs.(M .- M')) <= 100 * eps() * max(1.0, maximum(abs.(M))) || throw(ArgumentError("Distance matrices specified via 'dist' must be symmetric matrices."))
    length(unique(labs)) == length(labs) || throw(ArgumentError("Distance matrices specified via 'dist' must have unique dimension names."))
    all(l -> l in labs, first_labels) || throw(ArgumentError("There are levels in the inner variable for which there are no matching rows/columns in the corresponding 'dist' matrix."))
    idx = [findfirst(==(l), labs) for l in first_labels]
    return M[idx, idx]
end

# ---- .process.G.afterrmna(): NA rows removed -> final term
function _proc_afterna(AS, keep::AbstractVector{Bool}, tau2::Vector{Float64}, rho::Vector{Float64}, isG::Bool, distspec, chk_k1::Bool)
    st = AS.st; sp = AS.sp; gen = AS.gen
    tl = isG ? "tau2" : "gamma2"; rl = isG ? "rho" : "phi"
    tau2 = copy(tau2); rho = copy(rho)
    k = count(keep)
    nlev_f = AS.nlev_f
    outer_k = AS.outer_codes[keep]
    nout_k = length(unique(outer_k))
    levels_r = falses(nlev_f)
    inner_k = Int[]; keys_k = String[]
    if sp || gen
        keys_k = AS.keys[keep]
        nlev_k = length(unique(keys_k))
        levels_r = [!(l in keys_k) for l in AS.inner_lv]
    else
        inner_k = AS.inner_codes[keep]
        present = Set(inner_k)
        nlev_k = length(present)
        levels_r = [!(l in present) for l in 1:nlev_f]
    end
    if any(levels_r) && !(st in ("AR", "CAR") || sp || gen)
        @warn "One or more levels of inner factor (i.e., $(join(AS.inner_lv[levels_r], ", "))) removed due to NAs."
    end
    if st in ("ID", "DIAG", "GDIAG")
        rho = fill(0.0, length(rho))
    end
    if nlev_k == 1 && st in ("CS", "HCS", "AR", "HAR", "CAR") && isnan(rho[1])
        rho = [0.0]
        @warn "Inner factor has only a single level, so fixed value of $rl to 0."
    end
    if nlev_k == 1 && (sp || gen)
        throw(ErrorException("Cannot fit model since inner term only has a single level."))
    end
    # k per level of the inner factor
    levels_k = if sp || gen
        Int[count(==(l), keys_k) for l in AS.inner_lv]
    else
        Int[length(unique(outer_k[inner_k .== l])) for l in 1:nlev_f]
    end
    if st in ("HCS", "UN", "DIAG", "HAR") && chk_k1
        sel = isnan.(tau2) .& (levels_k .== 1)
        if any(sel)
            tau2[sel] .= 0.0
            @warn "Inner factor has k=1 for one or more levels. Corresponding 'tau2' value(s) fixed to 0."
        end
    end
    if nout_k == k
        if st in ("CS", "HCS", "AR", "HAR", "CAR") && isnan(rho[1])
            rho = [0.0]
            @warn "Each level of the outer factor contains only a single level of the inner factor, so fixed value of $rl to 0."
        end
        sp && throw(ErrorException("Cannot fit model since each level of the outer factor contains only a single level of the inner term."))
    end
    Z1 = AS.Z1[keep, :]
    Z2 = AS.Z2[keep, :]
    if sp
        Z1 = Z1[:, keep]
    end
    comb = Int[]
    if !(sp || gen)
        cnt = Z2' * Z1
        cm = zeros(Int, size(Z1, 2), size(Z1, 2))
        for o in axes(cnt, 1)
            pres = cnt[o, :] .> 0
            cm .+= (pres * pres')
        end
        comb = [cm[i, j] for (i, j) in _lowtri(size(Z1, 2))]
        if st == "UN" && any((comb .== 0) .& isnan.(rho))
            rho[comb .== 0] .= 0.0
            @warn "Some combinations of the levels of the inner factor never occurred. Corresponding $rl value(s) fixed to 0."
        end
        if st == "UN" && nlev_f == 1 && isnan(rho[1])
            rho = [0.0]
            @warn "Inner factor has only a single level, so fixed value of $rl to 0."
        end
    end
    # removed inner levels: tau2 / rho fixed to 0
    if any(levels_r) && st in ("HCS", "HAR", "DIAG")
        tau2[levels_r] .= 0.0
        @warn "Fixed $tl to 0 for removed level(s)."
    end
    if any(levels_r) && st == "UN"
        Gtmp = _con_vcov_UN(tau2, rho)
        Gtmp[levels_r, :] .= 0.0; Gtmp[:, levels_r] .= 0.0
        tau2[levels_r] .= 0.0
        rho = [Gtmp[i, j] for (i, j) in _lowtri(nlev_f)]
        @warn "Fixed $tl and corresponding $rl value(s) to 0 for removed level(s)."
    end
    # special handling for the bivariate model
    if nlev_f == 2 && !(sp || gen)
        if st in ("CS", "AR", "CAR") && !isnan(tau2[1]) && tau2[1] == 0
            rho = fill(0.0, length(rho))
        end
        if st in ("HCS", "UN", "HAR") && ((!isnan(tau2[1]) && tau2[1] == 0) || (!isnan(tau2[2]) && tau2[2] == 0))
            rho = fill(0.0, length(rho))
        end
    end
    Dmat = nothing; rho_init = nothing
    if sp
        innerM_k = AS.innerM[keep, :]
        first_labels = [_lbl(x) for x in AS.innerM[keep, 1]]
        Dmat = _dist_matrix(distspec, innerM_k, first_labels, st)
        lt = [Dmat[i, j] for (i, j) in _lowtri(size(Dmat, 1))]
        rho_init = quantile(lt, 0.25)
    end
    nlev_E = size(Z1, 2)
    chol = false   # set by the caller (control$cholesky)
    term_parts = (; st, Z1, Z2, Dmat, levels_r=Vector{Bool}(levels_r), nlev=nlev_E, tau2, rho, rho_init)
    info = (; nlev_k, nlev_f, nout_k, nout_f=AS.nout_f, levels_k, comb, inner_lv=AS.inner_lv, levels_r=Vector{Bool}(levels_r), nlev_k_pair=nlev_k)
    return term_parts, info
end

# ---------------------------------------------------------------- .con.E(): G or H matrix from (transformed) parameters

function _con_E(v, r, T::_Term; vctransf::Bool=true, vccov::Bool=false, cholesky::Bool=T.chol)
    st = T.struct_
    v = Float64.(v); r = Float64.(r)
    sp = _isSP(st)
    tiny = eps(Float64) * 10
    if !cholesky
        if vctransf
            v = [isnan(T.tau2_arg[i]) ? exp(v[i]) : T.tau2_arg[i] for i in eachindex(v)]
            if st == "CAR"
                r = [isnan(T.rho_arg[i]) ? 1 / (1 + exp(-r[i])) : T.rho_arg[i] for i in eachindex(r)]
            elseif sp
                r = [isnan(T.rho_arg[i]) ? exp(r[i]) : T.rho_arg[i] for i in eachindex(r)]
            else
                r = [isnan(T.rho_arg[i]) ? tanh(r[i]) : T.rho_arg[i] for i in eachindex(r)]
            end
        else
            v = [isnan(T.tau2_arg[i]) ? v[i] : T.tau2_arg[i] for i in eachindex(v)]
            r = [isnan(T.rho_arg[i]) ? r[i] : T.rho_arg[i] for i in eachindex(r)]
            v = [x < 0 ? 0.0 : x for x in v]
            if st == "CAR"
                r = clamp.(r, 0.0, 1.0)
            elseif sp
                r = [x < 0 ? 0.0 : x for x in r]
            elseif !vccov
                r = clamp.(r, -1.0, 1.0)
            end
        end
        v = [x <= tiny ? 0.0 : x for x in v]
    end
    n = T.nlev
    E = zeros(n, n)
    if st == "CS"
        E = fill(r[1] * v[1], n, n)
        for i in 1:n; E[i, i] = v[1]; end
    elseif st == "HCS"
        Rm = fill(r[1], n, n)
        for i in 1:n; Rm[i, i] = 1.0; end
        E = (Diagonal(sqrt.(v)) * Rm) * Diagonal(sqrt.(v))
        for i in 1:n; E[i, i] = v[i]; end
    elseif st in ("UN", "GEN")
        if cholesky
            E0 = _con_vcov_UN_chol(v, r)
            nn = length(v)
            v = [E0[i, i] for i in 1:nn]
            r = [E0[i, j] / sqrt(E0[i, i] * E0[j, j]) for (i, j) in _lowtri(nn)]   # cov2cor
            for i in eachindex(v); isnan(T.tau2_arg[i]) || (v[i] = T.tau2_arg[i]); end
            for i in eachindex(r); isnan(T.rho_arg[i]) || (r[i] = T.rho_arg[i]); end
        end
        E = Matrix(_con_vcov_UN(v, r; vccov=vccov))
    elseif st == "GDIAG"
        E = Matrix(Diagonal(v))
    elseif st in ("ID", "DIAG")
        E = Matrix(Diagonal(st == "ID" ? fill(v[1], n) : v))
    elseif st == "AR"
        E = [r[1]^abs(i - j) for i in 1:n, j in 1:n]
        sv = sqrt(v[1])
        E = (sv * sv) .* E
        for i in 1:n; E[i, i] = v[1]; end
    elseif st == "HAR"
        E = [sqrt(v[i]) * r[1]^abs(i - j) * sqrt(v[j]) for i in 1:n, j in 1:n]
        for i in 1:n; E[i, i] = v[i]; end
    elseif st == "CAR"
        if n > 1
            E = [r[1]^abs(T.values[i] - T.values[j]) for i in 1:n, j in 1:n]
        else
            E = ones(1, 1)
        end
        sv = sqrt(v[1])
        E = (sv * sv) .* E
        for i in 1:n; E[i, i] = v[1]; end
    elseif st == "SPEXP"
        E = v[1] .* exp.(-T.Dmat ./ r[1]) .* T.Z2Z2t
    elseif st == "SPGAU"
        E = v[1] .* exp.(-T.Dmat .^ 2 ./ r[1]^2) .* T.Z2Z2t
    elseif st == "SPLIN"
        E = v[1] .* ((1 .- T.Dmat ./ r[1]) .* (T.Dmat .< r[1])) .* T.Z2Z2t
    elseif st == "SPRAT"
        E = v[1] .* (1 .- (T.Dmat ./ r[1]) .^ 2 ./ (1 .+ (T.Dmat ./ r[1]) .^ 2)) .* T.Z2Z2t
    elseif st == "SPSPH"
        E = v[1] .* ((1 .- 3 / 2 .* T.Dmat ./ r[1] .+ 1 / 2 .* (T.Dmat ./ r[1]) .^ 3) .* (T.Dmat .< r[1])) .* T.Z2Z2t
    else
        error("unsupported struct")
    end
    if !(sp || _isGEN(st)) && any(T.levels_r)
        E[T.levels_r, :] .= 0.0; E[:, T.levels_r] .= 0.0
    end
    return v, r, Matrix{Float64}(E)
end

# ---------------------------------------------------------------- the (restricted) log-likelihood

struct _MvCtx
    Y::Vector{Float64}
    V::Matrix{Float64}
    A::Union{Nothing,Matrix{Float64}}
    X::Matrix{Float64}
    k::Int
    p::Int
    withS::Bool
    sigma2s::Int; tau2s::Int; rhos::Int; gamma2s::Int; phis::Int
    D_S::Vector{Matrix{Float64}}
    sigma2_arg::Vector{Float64}
    G::Union{Nothing,_Term}
    H::Union{Nothing,_Term}
    REMLf::Bool
    reml::Bool
end

# .ll.rma.mv() up to (and including) the construction of M; `par` is in R's layout
function _mv_build(par, c::_MvCtx; vctransf::Bool=true, vccov::Bool=false, chol=(c.G === nothing ? false : c.G.chol, c.H === nothing ? false : c.H.chol))
    M = copy(c.V)
    sigma2 = [0.0]; tau2 = [0.0]; rho = [0.0]; gamma2 = [0.0]; phi = [0.0]; G = nothing; H = nothing
    if c.withS
        vars = par[1:c.sigma2s]
        sigma2 = vctransf ? [isnan(c.sigma2_arg[j]) ? exp(vars[j]) : c.sigma2_arg[j] for j in 1:c.sigma2s] :
                 [isnan(c.sigma2_arg[j]) ? vars[j] : c.sigma2_arg[j] for j in 1:c.sigma2s]
        vctransf || (sigma2 = [x < 0 ? 0.0 : x for x in sigma2])
        sigma2 = [x <= eps(Float64) * 10 ? 0.0 : x for x in sigma2]
        for j in 1:c.sigma2s
            M .+= sigma2[j] .* c.D_S[j]
        end
    end
    pos = c.sigma2s
    if c.G !== nothing
        T = c.G
        vars = par[(pos + 1):(pos + c.tau2s)]
        cors = par[(pos + c.tau2s + 1):(pos + c.tau2s + c.rhos)]
        tau2, rho, G = _con_E(vars, cors, T; vctransf=vctransf, vccov=vccov, cholesky=chol[1])
        M .+= (T.Z1 * G * T.Z1') .* T.Z2Z2t
    end
    pos += c.tau2s + c.rhos
    if c.H !== nothing
        T = c.H
        vars = par[(pos + 1):(pos + c.gamma2s)]
        cors = par[(pos + c.gamma2s + 1):(pos + c.gamma2s + c.phis)]
        gamma2, phi, H = _con_E(vars, cors, T; vctransf=vctransf, vccov=vccov, cholesky=chol[2])
        M .+= (T.Z1 * H * T.Z1') .* T.Z2Z2t
    end
    return M, sigma2, tau2, rho, gamma2, phi, G, H
end

# returns (llML, llREML, beta, vb, M, ...) or `nothing` when M is not positive definite;
# dofit: the final fit (uses the weight matrix A when given)
function _mv_ll(par, c::_MvCtx; dofit::Bool=false, kw...)
    M, sigma2, tau2, rho, gamma2, phi, G, H = _mv_build(par, c; kw...)
    C = try
        cholesky(Symmetric(M))
    catch
        return nothing
    end
    W = inv(C)
    XtWX = c.X' * W * c.X
    CX = try
        cholesky(Symmetric(XtWX))
    catch
        return nothing
    end
    stXWX = inv(CX)
    if !dofit || c.A === nothing
        beta = stXWX * (c.X' * W * c.Y)
        vb = stXWX
    else
        CA = try
            cholesky(Symmetric(c.X' * c.A * c.X))
        catch
            return nothing
        end
        stXAX = inv(CA)
        beta = stXAX * (c.X' * c.A * c.Y)
        vb = stXAX * (c.X' * c.A * M * c.A * c.X) * stXAX
        vb = (vb .+ vb') ./ 2
    end
    res = c.Y .- c.X * beta
    RSS = dot(res, W * res)
    k, p = c.k, c.p
    ldM = logdet(C)
    llML = -k / 2 * log(2 * pi) - ldM / 2 - RSS / 2
    llREML = -(k - p) / 2 * log(2 * pi) + (c.REMLf ? logdet(cholesky(Symmetric(c.X' * c.X))) / 2 : 0.0) -
             ldM / 2 - logdet(CX) / 2 - RSS / 2
    return (llML=llML, llREML=llREML, beta=beta, vb=vb, M=M, sigma2=sigma2, tau2=tau2, rho=rho,
            gamma2=gamma2, phi=phi, G=G, H=H)
end

# ---------------------------------------------------------------- degrees of freedom (.ddf.calc)

# does the column x take a single distinct value within each level of `codes`?
function _const_within(x, codes)
    seen = Dict{Int,Float64}()
    for (xi, ci) in zip(x, codes)
        if haskey(seen, ci)
            seen[ci] == xi || return false
        else
            seen[ci] = xi
        end
    end
    return true
end

# gl: list of code vectors (for G: [codes of paste(all columns), outer codes]) or empty
function _mv_ddf(dfs, X, k, p, s_codes, g_codes, h_codes=Vector{Int}[])
    if dfs isa Number || dfs isa AbstractVector
        ddf = _mv_expand1(dfs, p)
        length(ddf) == p || throw(ArgumentError("Length of the 'dfs' argument ($(length(dfs))) does not match the number of model coefficient ($p)."))
    elseif dfs == "residual"
        ddf = fill(float(k - p), p)
    else  # contain
        nS = [length(unique(cd)) for cd in s_codes]
        gn = [length(unique(cd)) for cd in g_codes]
        hn = [length(unique(cd)) for cd in h_codes]
        ddf = zeros(p)
        for j in 1:p
            s_ddf = Float64(k); g_ddf = Float64(k); h_ddf = Float64(k)
            if !isempty(s_codes)
                lv = [_const_within(X[:, j], cd) for cd in s_codes]
                any(lv) && (s_ddf = Float64(minimum(nS[lv])))
            end
            if !isempty(g_codes)
                lv = [_const_within(X[:, j], cd) for cd in g_codes]
                any(lv) && (g_ddf = Float64(minimum(gn[lv])))
            end
            if !isempty(h_codes)
                lv = [_const_within(X[:, j], cd) for cd in h_codes]
                any(lv) && (h_ddf = Float64(minimum(hn[lv])))
            end
            ddf[j] = min(s_ddf, g_ddf, h_ddf) - p
        end
    end
    return [max(d, 1.0) for d in ddf]
end

# ---------------------------------------------------------------- argument R (known correlation matrices)

function _mv_Rscale(Rscale)
    if Rscale isa Bool
        return Rscale ? "cor" : "none"
    elseif Rscale isa Real
        r = Int(round(Rscale))
        (r > 3 || r < 0) && throw(ArgumentError("Unknown 'Rscale' value specified."))
        return ("none", "cor", "cor0", "cov0")[r + 1]
    end
    s = String(Rscale)
    exact = filter(==(s), ["none", "cor", "cor0", "cov0"])
    !isempty(exact) && return exact[1]
    hit = filter(m -> startswith(m, s), ["none", "cor", "cor0", "cov0"])
    length(hit) == 1 || throw(ArgumentError("'arg' should be one of 'none', 'cor', 'cor0', 'cov0'"))
    return hit[1]
end

# -> (Rlist (Matrix or nothing per sigma2 term), Rfix, withR)
function _mv_process_R(R, s_names, s_levels_lab, s_levels_f_lab, Rscale)
    n = length(s_names)
    R === nothing && return Vector{Union{Nothing,Matrix{Float64}}}(fill(nothing, n)), fill(false, n), false
    Rd = Dict{String,Any}()
    if R isa AbstractDict
        for (kk, v) in R; Rd[string(kk)] = v; end
    elseif R isa NamedTuple
        for kk in keys(R); Rd[string(kk)] = R[kk]; end
    else
        throw(ArgumentError("Argument 'R' must be a *named* list."))
    end
    Rl = Vector{Union{Nothing,Matrix{Float64}}}(fill(nothing, n))
    labs = Vector{Vector{String}}(fill(String[], n))
    for j in 1:n
        haskey(Rd, s_names[j]) || continue
        v = Rd[s_names[j]]
        if v isa Tuple && length(v) == 2
            labs[j] = string.(v[1]); M = Float64[ismissing(x) ? NaN : float(x) for x in v[2]]
        else
            M = Float64[ismissing(x) ? NaN : float(x) for x in v]
            size(M, 1) == length(s_levels_f_lab[j]) || throw(ArgumentError("Elements of 'R' must have dimension names."))
            labs[j] = s_levels_f_lab[j]
        end
        size(M, 1) == size(M, 2) || throw(ArgumentError("Elements of 'R' must be square matrices."))
        maximum(abs.(filter(!isnan, M .- M'))) <= 100 * eps() * max(1.0, maximum(abs.(filter(!isnan, M)))) ||
            throw(ArgumentError("Elements of 'R' must be symmetric matrices."))
        Rl[j] = (M .+ M') ./ 2
    end
    Rfix = Bool[Rl[j] !== nothing for j in 1:n]
    if !any(Rfix)
        @warn "Argument 'R' specified, but list name(s) not in 'random'."
        return Vector{Union{Nothing,Matrix{Float64}}}(fill(nothing, n)), fill(false, n), false
    end
    for j in 1:n
        Rfix[j] || continue
        any(isnan, Rl[j]) && throw(ArgumentError("No missing values allowed in matrices specified via 'R'."))
        all(l -> l in labs[j], s_levels_lab[j]) ||
            throw(ArgumentError("There are levels in '$(s_names[j])' for which there are no matching rows/columns in the corresponding 'R' matrix."))
        all(l -> l in s_levels_lab[j], labs[j]) ||
            @warn "There are rows/columns in the 'R' matrix for '$(s_names[j])' for which there are no data."
        idx = [findfirst(==(l), labs[j]) for l in s_levels_lab[j]]
        Rl[j] = Rl[j][idx, idx]
    end
    for j in 1:n
        Rfix[j] || continue
        x = Rl[j]
        if Rscale in ("cor", "cor0")
            any(diag(x) .<= 0) && throw(ArgumentError("Cannot use Rscale=\"cor\" or Rscale=\"cor0\" with non-positive values on the diagonal of an 'R' matrix."))
            d = sqrt.(diag(x))
            x = x ./ (d * d')
            any(abs.(x) .> 1) && @warn "Some values are larger than +-1 in an 'R' matrix after cov2cor() (see 'Rscale' argument)."
        end
        Rscale == "cor0" && (x = (x .- minimum(x)) ./ (1 - minimum(x)))
        Rscale == "cov0" && (x = x .- minimum(x))
        Rl[j] = x
    end
    return Rl, Rfix, true
end

# ---------------------------------------------------------------- rma_mv

"""
    rma_mv(yi, V; mods, data, slab, random, struct_="CS", intercept=true, method="REML", test="z",
           dfs="residual", level=95, btt, R, Rscale="cor", sigma2, tau2, rho, gamma2, phi, W,
           cvvc=false, sparse=false, dist, control) -> RmaMv

Port of R's `rma.mv()`. `V` is a `k x k` matrix (e.g. from [`vcalc`](@ref)), a vector of sampling
variances, or a scalar. `mods` is a numeric matrix/vector or a formula string (`"~ outcome - 1"`; variables
looked up in `data`, a `NamedTuple` or `Dict`). `random` is a formula string or a vector of strings:
`"~ 1 | a"`, `"~ 1 | a/b"`, and up to two `"~ inner | outer"` terms (`struct_` is a string or a vector of
two strings for the two terms; it replaces R's `struct`, a Julia keyword). Structures: CS, HCS, UN, AR, HAR,
CAR, ID, DIAG, SPEXP, SPGAU, SPLIN, SPRAT, SPSPH (inner formula `"~ px + py | g"`; `dist` is a method name
("euclidean", "maximum", "manhattan"), a distance matrix (rows/columns labelled `1:n` unless given as a
`(labels, matrix)` tuple), or a vector of one or two such entries), GEN and GDIAG (inner formula expanded
to a model matrix; `"~ x || id"` selects GDIAG). `R` is a `Dict` from a `~ 1 | factor` name to a matrix (or a
`(labels, matrix)` tuple). `sigma2`, `tau2`, `rho`, `gamma2`, `phi` fix variance components (`NaN`/`missing`
= estimate). `W` is a weight vector or matrix. `cvvc` (`true`/"varcor"/"varcov"/"transf") adds the
var-cov matrix of the variance components (`vvc`) from a numerical Hessian. `sparse` is accepted and
dense algebra is used. `method` is "FE"/"EE"/"CE"/"ML"/"REML".

The objective is R's, with R's parametrisation (log variances, atanh correlations, Cholesky factor for
UN/GEN) and R's starting values. `control` may set `optimizer` ("nlminb" default, "optim" with `optmethod`
"Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "nlm", "uobyqa", "newuoa", "bobyqa", "nloptr", "subplex", "ucminf").
Nelder-Mead, BFGS and CG are R's own `optim()` algorithms; every other optimizer, including the default
`nlminb`, is mapped to BFGS plus Newton polishing (see `PROVENANCE-W5-mv.md`).
Not ported (raise [`NotImplementedInPort`](@ref)): `optbeta`, `vccon`, `subset`, phylogenetic structures.
"""
function rma_mv(yi, V; mods=nothing, data=nothing, slab=nothing, random=nothing, struct_="CS", intercept::Bool=true,
                method="REML", test="z", dfs="residual", level=95, btt=nothing, sigma2=nothing, tau2=nothing,
                rho=nothing, gamma2=nothing, phi=nothing, W=nothing, R=nothing, Rscale="cor", cvvc=false,
                dist=nothing, control=nothing, verbose=false, sparse::Bool=false, subset=nothing, measure="GEN",
                optbeta::Bool=false)
    method = String(method)
    method in ("FE", "EE", "CE", "ML", "REML") || throw(ArgumentError("Unknown 'method' specified."))
    optbeta && throw(NotImplementedInPort("optbeta=true is not ported."))
    subset === nothing || throw(NotImplementedInPort("'subset' is not ported."))
    struct_ = struct_ isa AbstractString ? [String(struct_), String(struct_)] : String.(collect(struct_))
    allst = ("CS", "HCS", "UN", "AR", "HAR", "CAR", "ID", "DIAG", "SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH", "GEN", "GDIAG")
    any(s -> !(s in allst), struct_) && throw(ArgumentError("Unknown 'struct' specified."))
    length(struct_) == 1 && (struct_ = [struct_[1], struct_[1]])
    length(struct_) == 2 || throw(ArgumentError("'struct_' must be a string or a vector of two strings."))
    test = lowercase(String(test))
    test == "hksj" && (test = "knha")
    test in ("z", "t", "knha", "adhoc") || throw(ArgumentError("Unknown option specified for the 'test' argument."))
    dfs isa AbstractString && (dfs = lowercase(String(dfs)); dfs in ("residual", "contain") || throw(ArgumentError("Unknown 'dfs' specified.")))
    if test == "z" && (dfs isa Number || dfs isa AbstractVector || dfs == "contain")
        test = "t"
    end
    Rscale = _mv_Rscale(Rscale)
    cvvc_s = cvvc === true ? "varcor" : cvvc === false ? "" : String(cvvc)
    cvvc_s in ("", "varcor", "varcov", "transf") || throw(ArgumentError("Unknown 'cvvc' specified."))
    # dist: two entries
    dist_spec = if dist === nothing
        Any["euclidean", "euclidean"]
    elseif dist isa AbstractMatrix || dist isa AbstractString || (dist isa Tuple && length(dist) == 2 && dist[2] isa AbstractMatrix)
        Any[dist, dist]
    else
        dl = collect(Any, dist)
        length(dl) == 1 ? Any[dl[1], dl[1]] : dl
    end
    known_con = (:verbose, :optimizer, :optmethod, :parallel, :cl, :ncpus, :REMLf, :evtol, :nearpd, :hessianCtrl, :hesstol,
                 :hesspack, :check_k_gtr_1, :mfmaxit, :sigma2_init, :tau2_init, :rho_init, :gamma2_init, :phi_init, :cholesky)
    uc_all = _ctrl_dict(control)
    uc = Dict{Symbol,Any}(k => v for (k, v) in uc_all if k in known_con)
    optcontrol = Dict{Symbol,Any}(k => v for (k, v) in uc_all if !(k in known_con))
    REMLf = get(uc, :REMLf, true)
    evtol = get(uc, :evtol, 1e-7)
    hesstol = get(uc, :hesstol, sqrt(eps(Float64)))
    chk_k1 = get(uc, :check_k_gtr_1, true)
    get(uc, :nearpd, false) && throw(NotImplementedInPort("control nearpd=TRUE is not ported."))
    alpha = _level(level)

    # ----- yi, V
    if yi isa Escalc
        yi = yi.yi
    end
    yi = _tovec(yi)
    k_all = length(yi)
    V === nothing && throw(ArgumentError("Must specify the 'V' argument."))
    V0 = (V isa Number && V == 0) || (V isa AbstractVector && length(V) == k_all && all(x -> x == 0, filter(!ismissing, V)))
    Vm = if V isa Number
        Matrix(Diagonal(fill(float(V), k_all)))
    elseif V isa AbstractVector
        Matrix(Diagonal(_tovec(V)))
    else
        M0 = Float64[ismissing(x) ? NaN : float(x) for x in V]
        (size(M0, 1) == 1 || size(M0, 2) == 1) ? Matrix(Diagonal(vec(M0))) : M0
    end
    size(Vm, 1) == size(Vm, 2) || throw(ArgumentError("'V' must be a square matrix."))
    if !V0 && !all(isnan, Vm)
        tolsym = 100 * eps() * max(1.0, maximum(abs.(filter(!isnan, Vm))))
        maximum(abs.(filter(!isnan, Vm .- Vm'))) <= tolsym || throw(ArgumentError("'V' must be a symmetric matrix."))
    end
    size(Vm, 1) == k_all || throw(ArgumentError("Length of 'yi' ($k_all) and the length/dimensions of 'V' ($(size(Vm, 1))) are not the same."))

    # ----- W
    Am = nothing
    if W !== nothing
        if W isa Number || (W isa AbstractVector) || ((W isa AbstractMatrix) && (size(W, 1) == 1 || size(W, 2) == 1))
            wv = _mv_expand1(vec(collect(W)), k_all)
            Am = Matrix(Diagonal(wv))
        else
            Am = Float64[ismissing(x) ? NaN : float(x) for x in W]
        end
        size(Am, 1) == size(Am, 2) || throw(ArgumentError("'W' must be a square matrix."))
        maximum(abs.(filter(!isnan, Am .- Am'))) <= 100 * eps() * max(1.0, maximum(abs.(filter(!isnan, Am)))) ||
            throw(ArgumentError("'W' must be a symmetric matrix."))
        size(Am, 1) == k_all || throw(ArgumentError("Length of 'yi' ($k_all) and length/dimensions of 'W' ($(size(Am, 1))) are not the same."))
    end

    # ----- moderators
    modsM, modnames, mods_formula, _ = _design(mods, data, k_all)
    if modsM !== nothing && size(modsM, 1) != k_all
        throw(ArgumentError("Number of rows in the model matrix ($(size(modsM, 1))) does not match the length of the outcome vector ($k_all)."))
    end
    mods_formula && (intercept = false)
    slabv = slab === nothing ? string.(1:k_all) : string.(slab)
    ids = collect(1:k_all)

    # ----- random effects structure (before NA removal)
    terms = _parse_random(!(method in ("FE", "EE", "CE")) ? random : nothing)
    method in ("FE", "EE", "CE") && random !== nothing && @warn "The 'random' argument is disregaded when method=\"$method\"."
    s_terms = [t for t in terms if t.kind == :s]
    g_terms = [t for t in terms if t.kind == :g]
    withS = !isempty(s_terms); withG = !isempty(g_terms); withH = length(g_terms) > 1
    (!withG && struct_[1] != "CS") && @warn "Model does not contain an '~ inner | outer' term, so 'struct' argument is disregaded."

    # '~ 1 | a/b': one factor per prefix (R: interaction(..., drop=TRUE, lex.order=TRUE))
    s_names = String[]; s_full_codes = Vector{Vector{Int}}(); s_full_labels = Vector{Vector{String}}()
    for t in s_terms
        facs = [_mv_factor(_mv_getvar(data, v), v) for v in t.outer]
        length(first(facs)[2]) == k_all || throw(ArgumentError("Length of the variables specified via the 'random' argument does not match the length of the data."))
        for q in eachindex(t.outer)
            tup = [Tuple(facs[j][2][i] for j in 1:q) for i in 1:k_all]
            u = sort(unique(tup))
            push!(s_full_codes, [searchsortedfirst(u, x) for x in tup])
            push!(s_full_labels, [join((facs[j][1][x[j]] for j in 1:q), "/") for x in u])
            push!(s_names, join(t.outer[1:q], "/"))
        end
    end
    sigma2s = withS ? length(s_names) : 1
    s_nlevels_f = [length(unique(cd)) for cd in s_full_codes]

    # '~ inner | outer' terms, part 1 (.process.G.aftersub)
    AS = Any[nothing, nothing]
    gstruct = copy(struct_)
    for (ti, t) in enumerate(g_terms)
        gs = struct_[ti]
        if gs in _GENSTRUCTS && t.dbl
            gs = "GDIAG"
        end
        gstruct[ti] = gs
        outer = _mv_getvar(data, t.outer[1])
        length(outer) == k_all || throw(ArgumentError("Length of the variables specified via the 'random' argument does not match the length of the data."))
        tau2a = ti == 1 ? tau2 : gamma2
        rhoa = ti == 1 ? rho : phi
        if _isSP(gs)
            vars = [v for v in split(replace(t.lhs, r"-1$" => ""), "+") if !isempty(v)]
            for v in vars
                occursin(_IDENT, v) || throw(NotImplementedInPort("Term '$v' in the inner formula is not supported (only plain variable names)."))
            end
            cols = [_mv_getvar(data, v) for v in vars]
            all(c -> all(x -> x isa Real && !ismissing(x), c), cols) ||
                throw(NotImplementedInPort("Spatial structures need numeric inner variables."))
            innerM = reduce(hcat, [Float64.(c) for c in cols])
            AS[ti] = _proc_aftersub(ti == 1, gs, nothing, innerM, outer, vcat(String.(vars), t.outer[1]), tau2a, rhoa, k_all)
        elseif _isGEN(gs)
            Mi, nmi, _, _ = _design("~" * t.lhs, data, k_all)
            nmi = [all(x -> abs(x - 1) < 1e-8, Mi[:, j]) ? "intrcpt" : nmi[j] for j in 1:size(Mi, 2)]
            AS[ti] = _proc_aftersub(ti == 1, gs, nothing, Mi, outer, vcat(nmi, t.outer[1]), tau2a, rhoa, k_all)
        else
            occursin(_IDENT, t.lhs) || throw(NotImplementedInPort("Term '$(t.lhs)' in the 'random' formula is not supported (only plain variable names)."))
            inner = _mv_getvar(data, t.lhs)
            length(inner) == k_all || throw(ArgumentError("Length of the variables specified via the 'random' argument does not match the length of the data."))
            AS[ti] = _proc_aftersub(ti == 1, gs, inner, nothing, outer, [t.lhs, t.outer[1]], tau2a, rhoa, k_all)
        end
    end
    tau2s = withG ? AS[1].tau2s : 1; rhos = withG ? AS[1].rhos : 1
    gamma2s = withH ? AS[2].tau2s : 1; phis = withH ? AS[2].rhos : 1

    # ----- NAs
    has_na = [isnan(yi[i]) || (modsM !== nothing && any(isnan, modsM[i, :])) || (!V0 && any(isnan, Vm[i, :])) ||
              (Am !== nothing && any(isnan, Am[i, :])) for i in 1:k_all]
    not_na = .!has_na
    yi_f = copy(yi)
    k_f = k_all
    if any(has_na)
        @warn "$(sum(has_na)) row$(sum(has_na) > 1 ? "s" : "") with NAs omitted from model fitting."
    end
    yi = yi[not_na]; Vk = Vm[not_na, not_na]
    Ak = Am === nothing ? nothing : Am[not_na, not_na]
    modsK = modsM === nothing ? nothing : modsM[not_na, :]
    k = length(yi)
    k <= 1 && throw(ErrorException("Processing terminated since k <= 1."))
    vi = [Vk[i, i] for i in 1:k]
    allvipos = all(>(0), vi)
    if !allvipos
        V0 || @warn "There are outcomes with non-positive sampling variances."
        for i in findall(<(0), vi)
            Vk[i, :] .= 0; Vk[:, i] .= 0; vi[i] = 0
        end
        any(<(0), diag(Vm)) && @warn "Negative sampling variances constrained to 0."
    end
    (!V0 && !_chkpd(Vk)) && @warn "'V' appears to be not positive definite."
    vimaxmin = maximum(vi) / minimum(vi)
    (isfinite(vimaxmin) && vimaxmin >= 1e7) && @warn "Ratio of largest to smallest sampling variance extremely large. May not be able to obtain stable results."

    # ----- model matrix
    if modsK === nothing && !intercept
        @warn "Must either include an intercept and/or moderators in the model.\nCoerced an intercept into the model."
        intercept = true
    end
    if intercept
        X = modsK === nothing ? ones(k, 1) : hcat(ones(k), modsK)
        Xf = modsM === nothing ? ones(k_all, 1) : hcat(ones(k_all), modsM)
        xn = modsK === nothing ? ["intrcpt"] : vcat(["intrcpt"], modnames)
    else
        X = modsK; Xf = modsM; xn = collect(modnames)
    end
    coef_na = _redundant(X)
    if any(coef_na)
        @warn "Redundant predictors dropped from the model."
        X = X[:, .!coef_na]; Xf = Xf[:, .!coef_na]; xn = xn[.!coef_na]
    end
    is_int = [_is_intercept(X[:, j]) for j in 1:size(X, 2)]
    if any(is_int)
        int_incl = true
        X = hcat(ones(k), X[:, .!is_int]); Xf = hcat(ones(k_all), Xf[:, .!is_int]); xn = vcat(["intrcpt"], xn[.!is_int])
        intercept = true
    else
        int_incl = false
    end
    _chkpd(X' * X; tol=evtol) || throw(ErrorException("Model matrix not of full rank. Cannot fit model."))
    p = size(X, 2)
    xn = _make_unique(String.(xn))
    int_only = p == 1 && _is_intercept(X[:, 1])
    btt = _set_btt(btt, p, int_incl, xn)
    m = length(btt)

    # ----- random effects design after NA removal
    s_codes = Vector{Vector{Int}}(); s_levels = Vector{Vector{String}}(); D_S = Matrix{Float64}[]
    sigma2_arg = fill(NaN, sigma2s)
    s_levels_lab = Vector{Vector{String}}()
    withR = false
    Rfix = Bool[]
    if withS
        sigma2 === nothing || (sigma2_arg = _mv_expand1(sigma2, sigma2s))
        length(sigma2_arg) == sigma2s || throw(ArgumentError("Length of the 'sigma2' argument ($(length(sigma2_arg))) does not match the actual number of variance components ($sigma2s)."))
        any(x -> !isnan(x) && x < 0, sigma2_arg) && throw(ArgumentError("Specified value(s) of 'sigma2' must be non-negative."))
        for j in 1:sigma2s
            cd = s_full_codes[j][not_na]
            u = sort(unique(cd))
            push!(s_codes, [searchsortedfirst(u, c) for c in cd]); push!(s_levels, s_full_labels[j][u])
            push!(s_levels_lab, s_full_labels[j][u])
        end
        s_nlevels = [length(u) for u in s_levels]
        Rl, Rfix, withR = _mv_process_R(R, s_names, s_levels_lab, s_full_labels, Rscale)
        if chk_k1 && any(isnan.(sigma2_arg) .& (s_nlevels .== 1))
            sigma2_arg[isnan.(sigma2_arg) .& (s_nlevels .== 1)] .= 0.0
            @warn "Single-level factor(s) found in 'random' argument. Corresponding 'sigma2' value(s) fixed to 0."
        end
        for j in 1:sigma2s
            cdn = s_codes[j]; nl = s_nlevels[j]
            Z = nl == 1 ? ones(k, 1) : Float64[cdn[i] == l ? 1.0 : 0.0 for i in 1:k, l in 1:nl]
            push!(D_S, Rfix[j] ? Z * Rl[j] * Z' : Z * Z')
        end
    else
        s_nlevels = Int[]
        sigma2 === nothing || @warn "Argument 'sigma2' ignored (no '~ 1 | factor' term)."
    end

    # '~ inner | outer' terms, part 2 (.process.G.afterrmna)
    chol_ctl = haskey(uc, :cholesky) ? (uc[:cholesky] isa Bool ? [uc[:cholesky], uc[:cholesky]] : Bool.(collect(uc[:cholesky]))) :
               [gstruct[1] in ("UN", "GEN"), gstruct[2] in ("UN", "GEN")]
    length(chol_ctl) == 2 || (chol_ctl = [chol_ctl[1], chol_ctl[1]])
    withG || (chol_ctl[1] = false)
    withH || (chol_ctl[2] = false)
    (chol_ctl[1] && !(gstruct[1] in ("UN", "GEN"))) && (chol_ctl[1] = false)
    (chol_ctl[2] && !(gstruct[2] in ("UN", "GEN"))) && (chol_ctl[2] = false)
    T = Any[nothing, nothing]; INFO = Any[nothing, nothing]; rho_init_sp = Any[nothing, nothing]
    for ti in 1:length(g_terms)
        tp, info = _proc_afterna(AS[ti], not_na, AS[ti].tau2, AS[ti].rho, ti == 1, dist_spec[ti], chk_k1)
        T[ti] = _Term(gstruct[ti], ti == 1, tp.Z1, tp.Z2, tp.Z2 * tp.Z2', tp.Dmat, AS[ti].values, tp.levels_r, tp.nlev,
                      length(tp.tau2), length(tp.rho), tp.tau2, tp.rho, chol_ctl[ti])
        INFO[ti] = info; rho_init_sp[ti] = tp.rho_init
    end
    G_T = T[1]; H_T = T[2]
    g_names = withG ? String.(AS[1].names) : String[]
    h_names = withH ? String.(AS[2].names) : String[]

    # ----- starting values (R: sigma2.init etc.)
    Y = yi
    QE = missing
    total = 0.0
    U = nothing
    if !V0
        Cv = try
            cholesky(Symmetric(Vk))
        catch
            nothing
        end
        if Cv !== nothing
            Vinv = inv(Cv)
            Cu = try
                cholesky(Symmetric(Vinv))
            catch
                nothing
            end
            Cu !== nothing && (U = Matrix(Cu.U))
        end
    end
    sig_s = sigma2s; tau_s = tau2s; gam_s = gamma2s
    if U === nothing || any(isinf, U)
        if k > p
            bb = X \ Y
            total = sum(abs2, Y .- X * bb) / (k - p)
        else
            total = var(Y) / 100
        end
    else
        sX = U * X; sY = U * Y
        beta_FE = (sX' * sX) \ (sX' * sY)
        total = max(0.001 * (sig_s + tau_s + gam_s), var(Y .- X * beta_FE) - 1 / mean(1 ./ [Vk[i, i] for i in 1:k]))
        QE = sum(abs2, sY .- sX * beta_FE)
    end
    init_each = total / (sig_s + tau_s + gam_s)
    sigma2_init = fill(init_each, sig_s); tau2_init = fill(init_each, tau_s); gamma2_init = fill(init_each, gam_s)
    rho_init = fill(0.5, withG ? rhos : 1); phi_init = fill(0.5, withH ? phis : 1)
    withG && rho_init_sp[1] !== nothing && (rho_init = [rho_init_sp[1]])
    withH && rho_init_sp[2] !== nothing && (phi_init = [rho_init_sp[2]])
    haskey(uc, :sigma2_init) && (sigma2_init = _mv_expand1(uc[:sigma2_init], sig_s))
    haskey(uc, :tau2_init) && (tau2_init = _mv_expand1(uc[:tau2_init], tau_s))
    haskey(uc, :rho_init) && (rho_init = _mv_expand1(uc[:rho_init], length(rho_init)))
    haskey(uc, :gamma2_init) && (gamma2_init = _mv_expand1(uc[:gamma2_init], gam_s))
    haskey(uc, :phi_init) && (phi_init = _mv_expand1(uc[:phi_init], length(phi_init)))
    withS && any(<=(0), sigma2_init) && throw(ArgumentError("Value(s) of 'sigma2.init' must be > 0."))
    function _chk_init(w, st, vi_, ri_, vn, rn)
        w || return
        any(<=(0), vi_) && throw(ArgumentError("Value(s) of '$vn' must be > 0."))
        if st == "CAR"
            any(x -> x <= 0 || x >= 1, ri_) && throw(ArgumentError("Value(s) of '$rn' must be in (0,1)."))
        elseif _isSP(st)
            any(<=(0), ri_) && throw(ArgumentError("Value(s) of '$rn' must be > 0."))
        else
            any(x -> x <= -1 || x >= 1, ri_) && throw(ArgumentError("Value(s) of '$rn' must be in (-1,1)."))
        end
    end
    _chk_init(withG, gstruct[1], tau2_init, rho_init, "tau2.init", "rho.init")
    _chk_init(withH, gstruct[2], gamma2_init, phi_init, "gamma2.init", "phi.init")

    function _init_block(w, st, chol, vi_, ri_, ntau, lab)
        w || return [0.0], [0.0]
        if chol
            G0 = _con_vcov_UN(vi_, ri_)
            Ucho = try
                cholesky(Symmetric(G0)).U
            catch
                throw(ErrorException("Cannot take Choleski decomposition of initial '$lab' matrix."))
            end
            covs = [Ucho[j, i] for (i, j) in _lowtri(ntau)]
            return [Ucho[i, i] for i in 1:ntau], isempty(covs) ? [0.0] : covs
        end
        rr = st == "CAR" ? log.(ri_ ./ (1 .- ri_)) : _isSP(st) ? log.(ri_) : atanh.(ri_)
        return log.(vi_), rr
    end
    tau_blk, rho_blk = _init_block(withG, gstruct[1], chol_ctl[1], tau2_init, rho_init, tau2s, "G")
    gam_blk, phi_blk = _init_block(withH, gstruct[2], chol_ctl[2], gamma2_init, phi_init, gamma2s, "H")
    sig_blk = withS ? log.(sigma2_init) : [0.0]
    par0 = vcat(sig_blk, tau_blk, rho_blk, gam_blk, phi_blk)
    length(par0) == sigma2s + tau2s + rhos + gamma2s + phis || throw(ArgumentError("Length of the initial values does not match the number of variance components."))
    # which parameters influence the objective
    free = Bool[]
    append!(free, withS ? isnan.(sigma2_arg) : [false])
    function _free_block(w, T_)
        w || return [false], [false]
        anyna = any(isnan, T_.tau2_arg) || any(isnan, T_.rho_arg)
        T_.chol ? (fill(anyna, length(T_.tau2_arg)), fill(anyna, length(T_.rho_arg))) : (isnan.(T_.tau2_arg), isnan.(T_.rho_arg))
    end
    ft, fr = _free_block(withG, G_T); append!(free, ft); append!(free, fr)
    ft, fr = _free_block(withH, H_T); append!(free, ft); append!(free, fr)

    ctx = _MvCtx(Y, Vk, Ak, X, k, p, withS, sigma2s, tau2s, rhos, gamma2s, phis, D_S, sigma2_arg, G_T, H_T, REMLf, method == "REML")
    reml = method == "REML"

    # ----- optimisation
    optimizer = String(get(uc, :optimizer, "nlminb"))
    optmethod = String(get(uc, :optmethod, "BFGS"))
    if optimizer in ("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent")
        optmethod = optimizer; optimizer = "optim"
    end
    par = copy(par0)
    opt_res = (par=par0, converged=true, value=NaN, optimizer=optimizer, optmethod=optmethod, mapped=false, algorithm="none")
    if !(method in ("FE", "EE", "CE")) && (withS || withG) && any(free)
        fidx = findall(free)
        function negll_full(pr)
            r = _mv_ll(pr, ctx)
            r === nothing && return Inf
            v = reml ? -r.llREML : -r.llML
            return isnan(v) ? Inf : v
        end
        negll(z) = (pr = copy(par0); pr[fidx] = z; negll_full(pr))
        res = _mv_optimize(optimizer, optmethod, negll_full, negll, par0, fidx, optcontrol)
        # spatial range parameters make the likelihood multimodal: also start from other ranges, keep the best
        if res.mapped && ((withG && _isSP(gstruct[1])) || (withH && _isSP(gstruct[2])))
            rpos = Int[]
            withG && _isSP(gstruct[1]) && push!(rpos, sigma2s + tau2s + 1)
            withH && _isSP(gstruct[2]) && push!(rpos, sigma2s + tau2s + rhos + gamma2s + 1)
            # Restart from other ranges only when the single-start fit sits on the flat plateau (the objective does not change
            # when the range is shrunk towards 0): there nlminb moves away, our line search does not.  A fit that is already a
            # genuine local optimum is kept, because R stops at such optima too (e.g. sp-SPGAU, where a higher mode exists).
            pflat = copy(res.par); pflat[rpos] .-= 5.0
            fflat = negll_full(pflat)
            on_plateau = isfinite(fflat) && abs(fflat - res.value) < 1e-7 * max(1.0, abs(res.value))
        else
            on_plateau = false
        end
        if on_plateau
            for mult in (0.1, 0.3, 3.0, 10.0)
                p0 = copy(par0); p0[rpos] .+= log(mult)
                r2 = try
                    z2, f2, g2 = _optimize_mv(z -> (pr = copy(p0); pr[fidx] = z; negll_full(pr)), p0[fidx])
                    pp = copy(p0); pp[fidx] = z2
                    (par=pp, value=f2, converged=isfinite(f2) && g2 < 1e-5)
                catch
                    nothing
                end
                if r2 !== nothing && r2.converged && r2.value < res.value - 1e-9
                    res = merge(res, (par=r2.par, value=r2.value))
                end
            end
        end
        par = res.par
        if p == k   # saturated model: variance components stuck at initial values are set to 0
            @warn "Saturated model: estimated variance components set to 0 as in R."
        end
        opt_res = res
        isfinite(res.value) || throw(ErrorException("Optimizer failed to find a finite objective value."))
        res.converged || throw(ErrorException("Optimizer ($optimizer) did not achieve convergence."))
    end

    fit = _mv_ll(par, ctx; dofit=true)
    fit === nothing && throw(ErrorException("Final variance-covariance matrix is not positive definite."))
    beta = fit.beta; vb = fit.vb; M = fit.M
    sigma2_hat = withS ? fit.sigma2 : [0.0]
    tau2_hat = withG ? fit.tau2 : [0.0]
    rho_hat = withG ? fit.rho : [0.0]
    gamma2_hat = withH ? fit.gamma2 : [0.0]
    phi_hat = withH ? fit.phi : [0.0]
    G = withG ? fit.G : nothing
    H = withH ? fit.H : nothing

    # ----- tests of the fixed effects
    function _codes_of(ti)
        AS_ = AS[ti]
        outer_k = AS_.outer_codes[not_na]
        inner_ids = (AS_.sp || AS_.gen) ? AS_.keys[not_na] : AS_.inner_codes[not_na]
        prs = collect(zip(inner_ids, outer_k))
        up = sort(unique(prs)); uo = sort(unique(outer_k))
        return [[searchsortedfirst(up, x) for x in prs], [searchsortedfirst(uo, o) for o in outer_k]]
    end
    g_codes = withG ? _codes_of(1) : Vector{Int}[]
    h_codes = withH ? _codes_of(2) : Vector{Int}[]
    ddf = test in ("knha", "adhoc", "t") ? _mv_ddf(dfs, X, k, p, s_codes, g_codes, h_codes) : fill(NaN, p)
    s2w = 1.0
    if test in ("knha", "adhoc")
        @warn "Use of the Knapp and Hartung method for 'rma.mv()' models is experimental."
        res = Y .- X * beta
        RSS = dot(res, inv(cholesky(Symmetric(M))) * res)
        s2w = RSS <= eps(Float64) ? 0.0 : RSS / (k - p)
    end
    test == "adhoc" && (s2w < 1) && (s2w = 1.0)
    vb = s2w .* vb
    QM = try
        bb = beta[btt]
        dot(bb, cholesky(Symmetric(vb[btt, btt])) \ bb)
    catch
        NaN
    end
    se = sqrt.([vb[i, i] for i in 1:p])
    zval = beta ./ se
    if test in ("knha", "adhoc", "t")
        QM = QM / m
        dfmin = minimum(ddf[btt])
        QMdf = (m, dfmin)
        QMp = dfmin > 0 ? _pf_upper(QM, m, dfmin) : missing
        pval = [ddf[j] > 0 ? _pt_two_sided(zval[j], ddf[j]) : NaN for j in 1:p]
        crit = [ddf[j] > 0 ? _qt_upper(alpha / 2, ddf[j]) : NaN for j in 1:p]
    else
        QMdf = (m, missing)
        QMp = _pchisq_upper(QM, m)
        pval = [_pnorm_two_sided(z) for z in zval]
        crit = fill(_qnorm_upper(alpha / 2), p)
    end
    ci_lb = beta .- crit .* se; ci_ub = beta .+ crit .* se

    # ----- heterogeneity test
    QEdf = k - p
    if QEdf > 0
        QEp = ismissing(QE) ? missing : _pchisq_upper(QE, QEdf)
    else
        QE = 0.0; QEp = 1.0
    end
    ll_QE = -k / 2 * log(2 * pi) - logabsdet(Vk)[1] / 2

    # ----- Hessian of the variance components (cvvc)
    vvc = nothing
    if !isempty(cvvc_s) && !(method in ("FE", "EE", "CE")) && (withS || withG || withH)
        cv = cvvc_s
        anyfixed = any(!isnan, sigma2_arg) || (withG && (any(!isnan, G_T.tau2_arg) || any(!isnan, G_T.rho_arg))) ||
                   (withH && (any(!isnan, H_T.tau2_arg) || any(!isnan, H_T.rho_arg)))
        if cv == "varcov" && anyfixed
            @warn "Cannot use cvvc='varcov' when one or more components are fixed. Setting cvvc='varcor'."
            cv = "varcor"
        end
        if cv == "varcov" && any(s -> !(s in ("UN", "GEN")), gstruct)
            @warn "Cannot use cvvc='varcov' for the specified structure(s). Setting cvvc='varcor'."
            cv = "varcor"
        end
        hfun(x, vct, vcc, ch) = begin
            r = _mv_ll(x, ctx; vctransf=vct, vccov=vcc, chol=ch)
            r === nothing && return Inf
            v = reml ? -r.llREML : -r.llML
            isnan(v) ? Inf : v
        end
        cov1 = withG ? [G[i, j] for (i, j) in _lowtri(size(G, 1))] : [0.0]
        cov2 = withH ? [H[i, j] for (i, j) in _lowtri(size(H, 1))] : [0.0]
        hess = try
            if cv == "varcov"
                x0 = vcat(sigma2_hat, tau2_hat, cov1, gamma2_hat, cov2)
                _numderiv_hessian(x -> hfun(x, false, true, (false, false)), x0; r=8)
            else
                x0 = cv == "transf" ? par : vcat(sigma2_hat, tau2_hat, rho_hat, gamma2_hat, phi_hat)
                ch = cv == "transf" ? (chol_ctl[1], chol_ctl[2]) : (false, false)
                _numderiv_hessian(x -> hfun(x, cv == "transf", false, ch), x0; r=8)
            end
        catch
            @warn "Error when trying to compute the Hessian."
            nothing
        end
        if hess !== nothing
            n0 = size(hess, 1)
            if withS && withG && !withH
                sel = 1:(n0 - 2)
            elseif withS && !withG && !withH
                sel = 1:(n0 - 4)
            elseif !withS && withG && withH
                sel = 2:n0
            elseif !withS && withG && !withH
                sel = 2:(n0 - 2)
            else
                sel = 1:n0
            end
            hess = hess[sel, sel]
            if cv == "varcov" && withG
                function _posmat(nn)
                    Pm = zeros(Int, nn, nn)
                    for i in 1:nn; Pm[i, i] = i; end
                    for (q, (i, j)) in enumerate(_lowtri(nn)); Pm[i, j] = nn + q; end
                    return [Pm[i, j] for j in 1:nn for i in j:nn]
                end
                posG = _posmat(tau2s)
                pos = withS ? vcat(1:sigma2s, sigma2s .+ posG) : posG
                if withH
                    pos = vcat(pos, maximum(pos) .+ _posmat(gamma2s))
                end
                hess = hess[pos, pos]
            end
            hest = [!all(abs.(hess[i, :]) .<= hesstol) for i in 1:size(hess, 1)]
            hess = hess[hest, hest]
            vv = _chol2inv(hess)
            if vv === nothing || any(isnan, vv) || any(isinf, vv)
                @warn "Error when trying to invert the Hessian."
            else
                vvc = Matrix{Float64}(vv)
            end
        end
    end

    # ----- fit statistics
    n_free_s = withS ? count(isnan, sigma2_arg) : 0
    n_free_t = withG ? count(isnan, G_T.tau2_arg) : 0
    n_free_r = withG ? count(isnan, G_T.rho_arg) : 0
    n_free_g = withH ? count(isnan, H_T.tau2_arg) : 0
    n_free_p = withH ? count(isnan, H_T.rho_arg) : 0
    parms = p + n_free_s + n_free_t + n_free_r + n_free_g + n_free_p
    llML = fit.llML; llREML = fit.llREML
    devML = allvipos ? -2 * (llML - ll_QE) : -2 * llML
    AICML = -2 * llML + 2 * parms
    BICML = -2 * llML + parms * log(k)
    AICcML = -2 * llML + 2 * parms * max(k, parms + 2) / (max(k, parms + 2) - parms - 1)
    devREML = -2 * (llREML - 0)
    AICREML = -2 * llREML + 2 * parms
    BICREML = -2 * llREML + parms * log(k - p)
    AICcREML = -2 * llREML + 2 * parms * max(k - p, parms + 2) / (max(k - p, parms + 2) - parms - 1)
    fit_stats = (ML=[llML, devML, AICML, BICML, AICcML], REML=[llREML, devREML, AICREML, BICREML, AICcREML])

    vc_fix = (sigma2=withS ? .!isnan.(sigma2_arg) : Bool[], tau2=withG ? .!isnan.(G_T.tau2_arg) : Bool[],
              rho=withG ? .!isnan.(G_T.rho_arg) : Bool[], gamma2=withH ? .!isnan.(H_T.tau2_arg) : Bool[],
              phi=withH ? .!isnan.(H_T.rho_arg) : Bool[])

    dfs_out = dfs isa AbstractString ? String(dfs) : (dfs isa Number ? float(dfs) : Float64.(dfs))
    gI = withG ? INFO[1] : nothing; hI = withH ? INFO[2] : nothing
    g_inner_f = String[]
    if withG
        a = AS[1]
        g_inner_f = (a.sp || a.gen) ? a.keys : [a.inner_lv[c] for c in a.inner_codes]
    end
    return RmaMv(; beta=beta, se=se, zval=zval, pval=pval, ci_lb=ci_lb, ci_ub=ci_ub, vb=vb,
        sigma2=sigma2_hat, tau2=tau2_hat, rho=rho_hat, gamma2=gamma2_hat, phi=phi_hat,
        QE=QE, QEdf=QEdf, QEp=QEp, QM=QM, QMdf=QMdf, QMp=QMp,
        k=k, k_f=k_f, k_all=k_all, p=p, parms=parms, int_only=int_only, int_incl=int_incl, intercept=intercept,
        allvipos=allvipos, coef_na=collect(coef_na), yi=yi, vi=vi, V=Vk, X=X, yi_f=yi_f, X_f=Xf, M=M,
        G=G, H=H, not_na=collect(not_na), ids=ids, slab=slabv, measure=String(measure), method=method,
        weighted=true, test=test, dfs=dfs_out, ddf=ddf, s2w=s2w, btt=btt, m=m, level=alpha, fit_stats=fit_stats,
        vc_fix=vc_fix, withS=withS, withG=withG, withH=withH, sigma2s=sigma2s, tau2s=tau2s,
        rhos=rhos, gamma2s=gamma2s, phis=phis, s_names=s_names, g_names=g_names, h_names=h_names,
        s_levels=s_levels, s_nlevels=s_nlevels, s_nlevels_f=s_nlevels_f,
        g_nlevels=withG ? [gI.nlev_k, gI.nout_k] : Int[], g_nlevels_f=withG ? [gI.nlev_f, gI.nout_f] : Int[],
        g_levels_f=withG ? String.(gI.inner_lv) : String[], g_levels_k=withG ? gI.levels_k : Int[],
        g_levels_comb_k=withG ? gI.comb : Int[], g_inner_f=g_inner_f,
        s_codes=s_codes, g_codes=g_codes, struct_=gstruct, coefnames=xn, opt_res=opt_res,
        h_nlevels=withH ? [hI.nlev_k, hI.nout_k] : Int[], h_nlevels_f=withH ? [hI.nlev_f, hI.nout_f] : Int[],
        h_levels_f=withH ? String.(hI.inner_lv) : String[], h_levels_k=withH ? hI.levels_k : Int[],
        h_levels_comb_k=withH ? hI.comb : Int[], vvc=vvc, W=Ak, withR=withR, Rscale=Rscale, sparse=sparse,
        h_codes=h_codes)
end

# ---------------------------------------------------------------- predict

"""
    predict(x::RmaMv; newmods=nothing, intercept=nothing, tau2_levels=nothing, level=nothing,
            adjust=false, pi_type="default") -> NamedTuple

Port of `predict.rma()` for `rma.mv` objects: `pred`, `se`, `ci_lb`, `ci_ub`, `pi_lb`, `pi_ub` (the
prediction interval adds `sum(sigma2)` and, for a single `tau2`, `tau2`; with several `tau2` values it
needs `tau2_levels`, else the bounds are `NaN`). Without `newmods`, intercept-only models give one
prediction per `tau2` (one without a G term) and models with moderators give fitted values for all `k_f`
rows. Not ported: `hetvar`, `prob`, `transf`, `gamma2_levels`, `pi_type = "riley"/"t"`.
"""
function predict(x::RmaMv; newmods=nothing, intercept=nothing, tau2_levels=nothing, level=nothing,
                 adjust::Bool=false, pi_type::AbstractString="default")
    pi_type in ("default", "simple") || throw(NotImplementedInPort("pi_type='$pi_type' is not ported."))
    alpha = level === nothing ? x.level : _level(level)
    x.int_only && newmods !== nothing && throw(ArgumentError("Cannot specify new moderator values for models without moderators."))
    int_spec = intercept !== nothing
    intercept === nothing && (intercept = x.intercept)
    tl = nothing   # indices (into tau2) of the tau2 value used for each prediction
    if newmods === nothing
        if x.int_only
            if !x.withG
                X_new = ones(1, 1)
            else
                if tau2_levels === nothing
                    kn = x.tau2s
                    X_new = ones(kn, 1)
                    tl = x.tau2s == 1 ? fill(1, kn) : collect(1:kn)
                else
                    tl = _tau2_index(x, tau2_levels)
                    X_new = ones(length(tl), 1)
                end
            end
        else
            X_new = x.X_f
            if x.withG && x.tau2s > 1
                tl = [findfirst(==(l), x.g_levels_f) for l in x.g_inner_f]
            elseif x.withG
                tl = fill(1, size(X_new, 1))
            end
        end
    else
        nm = newmods
        singlemod = (nm isa AbstractVector || (nm isa AbstractMatrix && size(nm, 2) == 1)) &&
                    ((!x.int_incl && x.p == 1) || (x.int_incl && x.p == 2))
        if singlemod
            X_new = reshape(Float64.(vec(nm)), :, 1)
        elseif nm isa AbstractVector
            X_new = reshape(Float64.(nm), 1, :)
        else
            X_new = Float64.(nm)
        end
        if !(!singlemod && size(X_new, 2) == x.p)
            if x.int_incl
                X_new = hcat(fill(intercept ? 1.0 : 0.0, size(X_new, 1)), X_new)
            end
        elseif int_spec
            @warn "Arguments 'intercept' ignored when 'newmods' includes 'p' columns."
        end
        size(X_new, 2) == x.p || throw(ArgumentError("Dimensions of 'newmods' ($(size(X_new, 2))) do not the match dimensions of the model ($(x.p))."))
        if x.withG
            tl = x.tau2s == 1 ? fill(1, size(X_new, 1)) : (tau2_levels === nothing ? nothing : _tau2_index(x, tau2_levels, size(X_new, 1)))
        end
    end
    k_new = size(X_new, 1)
    # degrees of freedom
    if length(x.ddf) == 1
        ddf = fill(x.ddf[1], k_new)
    else
        ddf = fill(NaN, k_new)
        for j in 1:k_new
            bn0 = X_new[j, :] .!= 0
            ddf[j] = minimum(x.ddf[bn0])
        end
    end
    ddf = [isnan(d) ? float(x.k - x.p) : d for d in ddf]
    pred = X_new * x.beta
    vpred = [X_new[i, :]' * x.vb * X_new[i, :] for i in 1:k_new]
    ca = alpha / (adjust ? 2 * k_new : 2)
    if x.test in ("knha", "adhoc", "t")
        crit = [d > 0 ? _qt_upper(ca, d) : NaN for d in ddf]
    else
        crit = fill(_qnorm_upper(ca), k_new)
    end
    vpred = [v < 0 ? NaN : v for v in vpred]
    se = sqrt.(vpred)
    ci_lb = pred .- crit .* se; ci_ub = pred .+ crit .* se
    vp = vpred
    if pi_type == "simple"
        crit = fill(_qnorm_upper(ca), k_new); vp = zeros(k_new)
    end
    s2 = sum(x.sigma2)
    if !x.withG
        pi_se = sqrt.(vp .+ s2)
    elseif x.tau2s == 1
        pi_se = sqrt.(vp .+ s2 .+ x.tau2[1])
    elseif tl === nothing
        pi_se = fill(NaN, k_new)
    else
        pi_se = sqrt.(vp .+ s2 .+ x.tau2[tl])
    end
    pi_lb = pred .- crit .* pi_se; pi_ub = pred .+ crit .* pi_se
    if x.method in ("FE", "EE", "CE")
        pi_lb = fill(NaN, k_new); pi_ub = fill(NaN, k_new); pi_se = fill(NaN, k_new)
    end
    ci_lb, ci_ub = _sortpairs(ci_lb, ci_ub)
    pi_lb, pi_ub = _sortpairs(pi_lb, pi_ub)
    out = (pred=pred, se=se, ci_lb=ci_lb, ci_ub=ci_ub, pi_lb=pi_lb, pi_ub=pi_ub, pi_se=pi_se)
    return x.test != "z" ? merge(out, (ddf=ddf,)) : out
end

function _tau2_index(x::RmaMv, lv, kn=nothing)
    lv = lv isa AbstractVector || lv isa Tuple ? collect(lv) : [lv]
    idx = [l isa Integer ? Int(l) : findfirst(==(string(l)), x.g_levels_f) for l in lv]
    any(isnothing, idx) && throw(ArgumentError("Non-existing levels specified via 'tau2_levels' argument."))
    any(i -> i < 1 || i > x.g_nlevels_f[1], idx) && throw(ArgumentError("Non-existing tau^2 values specified via 'tau2_levels' argument."))
    kn !== nothing && length(idx) == 1 && (idx = fill(idx[1], kn))
    kn !== nothing && length(idx) != kn && throw(ArgumentError("Length of the 'tau2_levels' argument does not match the number of predicted values ($kn)."))
    return idx
end
