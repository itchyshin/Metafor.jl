# SPDX-License-Identifier: GPL-2.0-only
#
# rma_mv(), the multivariate / multilevel meta-analytic model, with logLik/predict.
# Translated from metafor R/rma.mv.r, R/misc.func.hidden.rma.mv.r (.process.G.aftersub, .process.G.afterrmna,
# .con.vcov.UN*, .con.E, .ll.rma.mv, .ddf.calc) and R/predict.rma.r (5.3-4), Copyright (C) Wolfgang Viechtbauer.
# NA is carried as NaN in vectors/matrices; scalar summary statistics use `missing` for NA.
#
# Slice S3 (pilot) translated: random = ~ 1 | a, ~ 1 | a/b, one '~ inner | outer' term with CS, HCS, UN, ID, DIAG.
# Added later: AR, HAR, CAR, SPEXP/SPGAU/SPLIN/SPRAT/SPSPH (with `dist`), GEN, GDIAG, a second
# '~ inner | outer' term (gamma2, phi), argument R with Rscale, W, sparse (accepted, dense algebra),
# cvvc, removal of inner-factor levels by NAs, R's optim() Nelder-Mead / BFGS / CG routines, dist="gcd"
# (great-circle distances), factor(v) / as.factor(v) around the variables of a 'random' formula, and subset.
# Added in JLFIX12: optbeta (with lambda1/lambda2 and fixed 'beta' values), vccon, control nearpd (Matrix::nearPD),
# restart.
# Not translated (raise NotImplementedInPort): phylogenetic structures, interaction() and other calls in a 'random'
# formula.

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
    slab_null::Bool = true       # R: slab.null (no study labels were given; predict() then returns whole numbers as labels)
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
    # ---- added later (defaults keep older constructors, e.g. robust(), working)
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
    # R: x$formulas, the '~ inner | outer' formulas of 'random' (G term, then H term) as written; print needs them for
    # the GEN / GDIAG / spatial structures (JLFIX14)
    formulas::Union{Nothing,Vector{String}} = nothing
    # R: x$s.levels.f, the level labels of each '~ 1 | id' term before the rows with missing values were removed
    s_levels_f::Vector{Vector{String}} = Vector{String}[]
end

# R: vc.fix holds NA (length one) for a component the model does not have; the field keeps an empty vector, which the
# internal code reads through getfield (_vcfix)
_vcfix(x) = x isa RmaMv ? getfield(x, :vc_fix) : x.vc_fix
function Base.getproperty(x::RmaMv, s::Symbol)
    s === :vc_fix && return map(v -> isempty(v) ? [NaN] : v, getfield(x, :vc_fix))
    s === :g_nlevels_k && return getfield(x, :g_levels_k)   # name used by the task description; R's field is g.levels.k
    s === :k_eff && return getfield(x, :k)   # rma.mv sets k.eff <- k and p.eff <- p
    s === :p_eff && return getfield(x, :p)
    # R: robust() stores the number of clusters in x$n
    s === :n && return (x.robust === nothing ? throw(ErrorException("type RmaMv has no field n (only fits made with robust() have the number of clusters)")) : x.robust.n)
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
    decl = _f_levels(v)
    vals = collect(v)
    any(x -> ismissing(x) || (x isa Real && isnan(x)), vals) &&
        throw(ArgumentError("No NAs allowed in variables specified in the 'random' argument."))
    if all(x -> x isa Real, vals)
        u = sort(unique(Float64.(vals)))
        return [_lbl(x) for x in u], [searchsortedfirst(u, Float64(x)) for x in vals]
    end
    s = string.(vals)
    # a factor keeps its level order (unused levels dropped); else R's factor(): levels in the locale order
    u = decl === nothing ? sort(unique(s); lt=_rcoll_lt) : filter(in(Set(s)), decl[1])
    pos = Dict(x => i for (i, x) in enumerate(u))
    return u, [pos[x] for x in s]
end

function _mv_getvar(data, name)
    data === nothing && throw(ArgumentError("A 'random' formula was specified but no 'data' were supplied."))
    fm = match(_FACTORCALL, String(name))      # factor(v) and as.factor(v): the grouping is that of v
    fm === nothing || (name = fm.captures[1])
    try
        return _fcollect(data[Symbol(name)])
    catch
        throw(ArgumentError("Variable '$name' not found in 'data'."))
    end
end

const _IDENT = r"^[A-Za-z_.][A-Za-z0-9_.]*$"
const _FACTORCALL = r"^(?:as\.)?factor\(([A-Za-z_.][A-Za-z0-9_.]*)\)$"
_mv_isvar(v) = occursin(_IDENT, v) || occursin(_FACTORCALL, v)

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
            _mv_isvar(v) || throw(NotImplementedInPort("Term '$v' in the 'random' formula is not supported (only variable names and factor(variable))."))
        end
        if lhs == "1"
            push!(terms, (kind=:s, lhs=lhs, outer=rv, dbl=dbl, src=String(f)))
        else
            length(rv) > 1 && throw(ArgumentError("Cannot use '~ inner | outer1/outer2' type terms in the 'random' argument."))
            push!(terms, (kind=:g, lhs=lhs, outer=rv, dbl=dbl, src=String(f)))
        end
    end
    count(t -> t.kind == :g, terms) > 2 && throw(ArgumentError("Only up to two '~ inner | outer' formulas allowed in the 'random' argument."))
    return terms
end

# R's NA ('estimate this component') is `missing` or NaN here; `nothing` (also inside a vector) means the same.
_mv_na2nan(v) = (v === missing || v === nothing) ? NaN : float(v)
_mv_expand1(x, n) = (x === missing || x === nothing) ? fill(NaN, n) :
                    length(x) == 1 ? fill(_mv_na2nan(first(x)), n) : Float64[_mv_na2nan(v) for v in x]

# lower-triangle (column-major) positions of an n x n matrix
_lowtri(n) = [(i, j) for j in 1:n for i in (j + 1):n]

# base::all.equal.numeric(target, current, tolerance = tol) as TRUE / FALSE: only the elements that differ are counted,
# the mean difference is relative to their mean absolute value (absolute where that mean is not above the tolerance)
function _mv_all_equal(t::AbstractVector{Float64}, c::AbstractVector{Float64}, tol::Float64)
    out = isnan.(t)
    out == isnan.(c) || return false
    out = out .| (t .== c)
    all(out) && return true
    tt = t[.!out]; cc = c[.!out]
    N = length(tt)
    scale = 0.0; xy = 0.0                    # R: sum(abs(target)/N), sum(abs(target - current)/N), added in order
    for i in 1:N
        scale += abs(tt[i]) / N
        xy += abs(tt[i] - cc[i]) / N
    end
    (isfinite(scale) && scale > tol) && (xy = xy / scale)
    return !(isnan(xy) || xy > tol)
end

# base::isSymmetric.matrix(M): rows 1, 2, n - 1 and n against their columns at 8 * tol, then the whole matrix at
# tol = 100 * .Machine$double.eps
function _mv_issymmetric(M::AbstractMatrix{Float64})
    n = size(M, 1)
    tol = 100 * eps()
    if n > 1
        for i in unique((1, 2, n - 1, n))
            _mv_all_equal(M[i, :], M[:, i], 8 * tol) || return false
        end
    end
    return _mv_all_equal(vec(M), vec(permutedims(M)), tol)
end

# an error of R inside the objective function (.ll.rma.mv): the optimizer call is wrapped in try(), so rma.mv() stops with
# "Error during the optimization."
struct _MvObjectiveError <: Exception
    msg::String
end
Base.showerror(io::IO, e::_MvObjectiveError) = print(io, e.msg)
const _MV_FILTER_NA = "error in evaluating the argument 'x' in selecting a method for function 'toeplitz': missing values in 'filter'"

# R: solve.default(a, b) stops ("system is computationally singular") when the reciprocal condition number of a (LAPACK
# dgecon, 1-norm, on the factors of dgesv) is below .Machine$double.eps, and when a pivot is exactly zero
function _mv_solve_singular(A::AbstractMatrix{Float64})
    F = lu(Matrix{Float64}(A); check=false)
    issuccess(F) || return true
    return LinearAlgebra.LAPACK.gecon!('1', copy(F.factors), opnorm(A, 1)) < eps(Float64)
end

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
    return MvROrder.ON[] ? MvROrder.tcrossprod(L) : L * L'     # R: tcrossprod(G) = DSYRK
end

# stats::cov2cor()'s arithmetic (R: Is = sqrt(1/diag(V)); r = Is * V * rep(Is, each = p)), lower triangle in _lowtri order
_mv_cov2cor_lower(E0, nn) = MvROrder.ON[] ?
    [(sqrt(1 / E0[i, i]) * E0[i, j]) * sqrt(1 / E0[j, j]) for (i, j) in _lowtri(nn)] :
    [E0[i, j] / sqrt(E0[i, i] * E0[j, j]) for (i, j) in _lowtri(nn)]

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
function _proc_aftersub(isG::Bool, st::String, inner, innerM, outer, names, tau2, rho, k; raw=nothing)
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
        # R pastes the values of the inner variables; 'raw' holds them when one is not numeric (innerM is then their design matrix)
        keys = raw === nothing ? [_rowkey(innerM, i) for i in 1:k] : [join((c[i] for c in raw), " + ") for i in 1:k]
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
            values, tau2s, rhos, tau2=tau2v, rho=rhov, Z1, Z2, nin,
            labels = !sp ? String[] : raw === nothing ? [_lbl(x) for x in innerM[:, 1]] : raw[1])
end

# Great-circle distance in km between two points given in decimal degrees, on the WGS-84 ellipsoid (the formula of
# sp_gcdist() in the R package sp, which spDists(longlat=TRUE) calls).
function _gcdist(lon1, lon2, lat1, lat2)
    if abs(lat1 - lat2) < eps()
        abs(lon1 - lon2) < eps() && return 0.0
        abs((abs(lon1) + abs(lon2)) - 360.0) < eps() && return 0.0
    end
    a = 6378.137; f = 1.0 / 298.257223563; d2r = pi / 180
    F = (lat1 + lat2) * d2r / 2; G = (lat1 - lat2) * d2r / 2; L = (lon1 - lon2) * d2r / 2
    sinG2 = sin(G)^2; cosG2 = cos(G)^2; sinF2 = sin(F)^2; cosF2 = cos(F)^2; sinL2 = sin(L)^2; cosL2 = cos(L)^2
    S = sinG2 * cosL2 + cosF2 * sinL2
    C = cosG2 * cosL2 + sinF2 * sinL2
    w = atan(sqrt(S / C))
    R = sqrt(S * C) / w
    H1 = (3 * R - 1) / (2 * C); H2 = (3 * R + 1) / (2 * S)
    return 2 * w * a * (1 + f * H1 * sinF2 * cosG2 - f * H2 * cosF2 * sinG2)
end

# distance matrix of the (non-NA) inner variables for the spatial structures
function _dist_matrix(spec, innerM_k, first_labels, st, first_name)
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
        n = size(innerM_k, 1)
        D = zeros(n, n)
        if meth == "gcd"   # R: sp::spDists(Cmat, longlat=TRUE), great-circle distances in km (columns: longitude, latitude)
            size(innerM_k, 2) == 2 || throw(ArgumentError("dist='gcd' needs exactly two inner variables (longitude and latitude)."))
            for i in 1:n, j in 1:n
                D[i, j] = _gcdist(innerM_k[i, 1], innerM_k[j, 1], innerM_k[i, 2], innerM_k[j, 2])
            end
            return D
        end
        for i in 1:n, j in 1:n
            d = abs.(innerM_k[i, :] .- innerM_k[j, :])
            D[i, j] = meth == "euclidean" ? (MvROrder.ON[] ? sqrt(foldl((acc, z) -> fma(z, z, acc), d; init=0.0)) : sqrt(sum(abs2, d))) :   # R's dist() accumulates dev*dev with a fused multiply-add on arm64
                      meth == "maximum" ? maximum(d) : sum(d)
        end
        return D
    end
    any(isnan, M) && throw(ArgumentError("No missing values allowed in matrices specified via 'dist'."))
    size(M, 1) == size(M, 2) || throw(ArgumentError("Distance matrices specified via 'dist' must be square matrices."))
    _mv_issymmetric(M) || throw(ArgumentError("Distance matrices specified via 'dist' must be symmetric matrices."))
    length(unique(labs)) == length(labs) || throw(ArgumentError("Distance matrices specified via 'dist' must have unique dimension names."))
    all(l -> l in labs, first_labels) || throw(ArgumentError("There are levels in '$first_name' for which there are no matching rows/columns in the corresponding 'dist' matrix."))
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
        Dmat = _dist_matrix(distspec, innerM_k, AS.labels[keep], st, AS.names[1])
        lt = [Dmat[i, j] for (i, j) in _lowtri(size(Dmat, 1))]
        rho_init = _plot_quantile7(lt, 0.25)   # R quantile type 7, exact (Statistics.quantile differs in the last bits)
    end
    nlev_E = size(Z1, 2)
    chol = false   # set by the caller (control$cholesky)
    term_parts = (; st, Z1, Z2, Dmat, levels_r=Vector{Bool}(levels_r), nlev=nlev_E, tau2, rho, rho_init)
    info = (; nlev_k, nlev_f, nout_k, nout_f=AS.nout_f, levels_k, comb, inner_lv=AS.inner_lv, levels_r=Vector{Bool}(levels_r), nlev_k_pair=nlev_k)
    return term_parts, info
end

# tcrossprod(Z2) of a term: the stored product, or R's DSYRK result in the R-order path
_z2z2t(T) = MvROrder.ON[] ? MvROrder.tcrossprod(T.Z2) : T.Z2Z2t

# ---------------------------------------------------------------- .con.E(): G or H matrix from (transformed) parameters

function _con_E(v, r, T::_Term; vctransf::Bool=true, vccov::Bool=false, cholesky::Bool=T.chol, nearpd::Bool=false)
    st = T.struct_
    v = Float64.(v); r = Float64.(r)
    sp = _isSP(st)
    tiny = eps(Float64) * 10
    if !cholesky
        if vctransf
            v = [isnan(T.tau2_arg[i]) ? MvROrder.mexp(v[i]) : T.tau2_arg[i] for i in eachindex(v)]
            if st == "CAR"
                r = [isnan(T.rho_arg[i]) ? 1 / (1 + MvROrder.mexp(-r[i])) : T.rho_arg[i] for i in eachindex(r)]
            elseif sp
                r = [isnan(T.rho_arg[i]) ? MvROrder.mexp(r[i]) : T.rho_arg[i] for i in eachindex(r)]
            else
                r = [isnan(T.rho_arg[i]) ? MvROrder.mtanh(r[i]) : T.rho_arg[i] for i in eachindex(r)]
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
            r = _mv_cov2cor_lower(E0, nn)   # cov2cor
            for i in eachindex(v); isnan(T.tau2_arg[i]) || (v[i] = T.tau2_arg[i]); end
            # R: r[!is.na(r.arg)] <- r.arg[!is.na(r.arg)] extends an empty r (one inner level, rho fixed)
            (isempty(r) && length(T.rho_arg) == 1 && !isnan(T.rho_arg[1])) && (r = [NaN])
            for i in eachindex(r); isnan(T.rho_arg[i]) || (r[i] = T.rho_arg[i]); end
        end
        E = Matrix(_con_vcov_UN(v, r; vccov=vccov))
        if nearpd                     # R: E <- as.matrix(nearPD(E)$mat); v <- diag(E); r <- cov2cor(E)[lower.tri(E)]
            E = _nearpd(E)
            nn = size(E, 1)
            v = [E[i, i] for i in 1:nn]
            r = _mv_cov2cor_lower(E, nn)
        end
    elseif st == "GDIAG"
        E = Matrix(Diagonal(v))
    elseif st in ("ID", "DIAG")
        E = Matrix(Diagonal(st == "ID" ? fill(v[1], n) : v))
    elseif st == "AR"
        # R: ARMAacf(ar = r, lag.max = n - 1) calls filter(, r, "recursive") for n > 2, which stops on a missing coefficient
        (n > 2 && isnan(r[1])) && throw(_MvObjectiveError(_MV_FILTER_NA))
        if MvROrder.ON[]
            # R: toeplitz(ARMAacf(ar = r, lag.max = n - 1)), then diag(sqrt(v)) %*% E %*% diag(sqrt(v)) (a diagonal factor adds only zeros)
            ac = MvROrder.armaacf1(r[1], n)
            sv = sqrt(v[1])
            E = [(sv * ac[abs(i - j) + 1]) * sv for i in 1:n, j in 1:n]
        else
            E = [r[1]^abs(i - j) for i in 1:n, j in 1:n]
            sv = sqrt(v[1])
            E = (sv * sv) .* E
        end
        for i in 1:n; E[i, i] = v[1]; end
    elseif st == "HAR"
        (n > 2 && isnan(r[1])) && throw(_MvObjectiveError(_MV_FILTER_NA))
        if MvROrder.ON[]
            ac = MvROrder.armaacf1(r[1], n)
            E = [(sqrt(v[i]) * ac[abs(i - j) + 1]) * sqrt(v[j]) for i in 1:n, j in 1:n]
        else
            E = [sqrt(v[i]) * r[1]^abs(i - j) * sqrt(v[j]) for i in 1:n, j in 1:n]
        end
        for i in 1:n; E[i, i] = v[i]; end
    elseif st == "CAR"
        if n > 1
            E = MvROrder.ON[] ? [MvROrder.rpow(r[1], abs(T.values[i] - T.values[j])) for i in 1:n, j in 1:n] :
                                [r[1]^abs(T.values[i] - T.values[j]) for i in 1:n, j in 1:n]
        else
            E = ones(1, 1)
        end
        sv = sqrt(v[1])
        E = MvROrder.ON[] ? (sv .* E) .* sv : (sv * sv) .* E
        for i in 1:n; E[i, i] = v[1]; end
    elseif st == "SPEXP"
        E = v[1] .* MvROrder.mexp.(-T.Dmat ./ r[1]) .* _z2z2t(T)
    elseif st == "SPGAU"
        E = v[1] .* MvROrder.mexp.(-T.Dmat .^ 2 ./ r[1]^2) .* _z2z2t(T)
    elseif st == "SPLIN"
        E = v[1] .* ((1 .- T.Dmat ./ r[1]) .* Float64.(T.Dmat .< r[1])) .* _z2z2t(T)
    elseif st == "SPRAT"
        E = v[1] .* (1 .- (T.Dmat ./ r[1]) .^ 2 ./ (1 .+ (T.Dmat ./ r[1]) .^ 2)) .* _z2z2t(T)
    elseif st == "SPSPH"
        E = v[1] .* ((1 .- 3 / 2 .* T.Dmat ./ r[1] .+ 1 / 2 .* (MvROrder.ON[] ? MvROrder.mpow.(T.Dmat ./ r[1], 3.0) : (T.Dmat ./ r[1]) .^ 3)) .* Float64.(T.Dmat .< r[1])) .* _z2z2t(T)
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
    optbeta::Bool                     # R: optbeta (beta in the parameter vector, before the variance components)
    beta_arg::Vector{Float64}         # R: beta.arg (NaN = estimate)
    vccon::Dict{Symbol,Vector{Float64}}   # R: vccon (empty = none)
    nearpd::Bool                      # R: control nearpd
    lambda1::Float64
    lambda2::Float64
    intercept::Bool
end

# R (rma.mv, p == k): sigma2[is.na(sigma2)] <- 0, and the same for tau2, rho, gamma2 and phi, before the final fit
_mv_na0(v) = [isnan(x) ? 0.0 : x for x in v]
_mv_term_na0(::Nothing) = nothing
_mv_term_na0(T::_Term) = _Term(T.struct_, T.isG, T.Z1, T.Z2, T.Z2Z2t, T.Dmat, T.values, T.levels_r, T.nlev, T.tau2s, T.rhos,
                               _mv_na0(T.tau2_arg), _mv_na0(T.rho_arg), T.chol)
_mv_ctx_saturated(c::_MvCtx) = _MvCtx(c.Y, c.V, c.A, c.X, c.k, c.p, c.withS, c.sigma2s, c.tau2s, c.rhos, c.gamma2s, c.phis, c.D_S,
                                      _mv_na0(c.sigma2_arg), _mv_term_na0(c.G), _mv_term_na0(c.H), c.REMLf, c.reml, c.optbeta,
                                      c.beta_arg, c.vccon, c.nearpd, c.lambda1, c.lambda2, c.intercept)

# .ll.rma.mv() up to (and including) the construction of M; `par` is in R's layout
function _mv_build(par, c::_MvCtx; vctransf::Bool=true, vccov::Bool=false, chol=(c.G === nothing ? false : c.G.chol, c.H === nothing ? false : c.H.chol))
    M = copy(c.V)
    sigma2 = [0.0]; tau2 = [0.0]; rho = [0.0]; gamma2 = [0.0]; phi = [0.0]; G = nothing; H = nothing
    if c.withS
        vars = par[1:c.sigma2s]
        sigma2 = vctransf ? [isnan(c.sigma2_arg[j]) ? MvROrder.mexp(vars[j]) : c.sigma2_arg[j] for j in 1:c.sigma2s] :
                 [isnan(c.sigma2_arg[j]) ? vars[j] : c.sigma2_arg[j] for j in 1:c.sigma2s]
        vctransf || (sigma2 = [x < 0 ? 0.0 : x for x in sigma2])
        sigma2 = [x <= eps(Float64) * 10 ? 0.0 : x for x in sigma2]
        haskey(c.vccon, :sigma2) && (sigma2 = _mv_vccon_avg(sigma2, c.vccon[:sigma2]))
        for j in 1:c.sigma2s
            M .+= sigma2[j] .* c.D_S[j]
        end
    end
    pos = c.sigma2s
    if c.G !== nothing
        T = c.G
        vars = par[(pos + 1):(pos + c.tau2s)]
        cors = par[(pos + c.tau2s + 1):(pos + c.tau2s + c.rhos)]
        tau2, rho, G = _con_E(vars, cors, T; vctransf=vctransf, vccov=vccov, cholesky=chol[1], nearpd=c.nearpd)
        if haskey(c.vccon, :tau2) || haskey(c.vccon, :rho)
            haskey(c.vccon, :tau2) && (tau2 = _mv_vccon_avg(tau2, c.vccon[:tau2]))
            haskey(c.vccon, :rho) && (rho = _mv_vccon_avg(rho, c.vccon[:rho]))
            tau2, rho, G = _con_E(tau2, rho, T; vctransf=false, vccov=vccov, cholesky=false, nearpd=c.nearpd)
        end
        M .+= MvROrder.ON[] ? MvROrder.mm(MvROrder.mm(T.Z1, G), Matrix(T.Z1')) .* MvROrder.tcrossprod(T.Z2) : (T.Z1 * G * T.Z1') .* T.Z2Z2t
    end
    pos += c.tau2s + c.rhos
    if c.H !== nothing
        T = c.H
        vars = par[(pos + 1):(pos + c.gamma2s)]
        cors = par[(pos + c.gamma2s + 1):(pos + c.gamma2s + c.phis)]
        gamma2, phi, H = _con_E(vars, cors, T; vctransf=vctransf, vccov=vccov, cholesky=chol[2], nearpd=c.nearpd)
        if haskey(c.vccon, :gamma2) || haskey(c.vccon, :phi)
            haskey(c.vccon, :gamma2) && (gamma2 = _mv_vccon_avg(gamma2, c.vccon[:gamma2]))
            haskey(c.vccon, :phi) && (phi = _mv_vccon_avg(phi, c.vccon[:phi]))
            gamma2, phi, H = _con_E(gamma2, phi, T; vctransf=false, vccov=vccov, cholesky=false, nearpd=c.nearpd)
        end
        M .+= MvROrder.ON[] ? MvROrder.mm(MvROrder.mm(T.Z1, H), Matrix(T.Z1')) .* MvROrder.tcrossprod(T.Z2) : (T.Z1 * H * T.Z1') .* T.Z2Z2t
    end
    # R: if (nearpd) M <- as.matrix(nearPD(M)$mat)
    c.nearpd && (M = _nearpd(M))
    return M, sigma2, tau2, rho, gamma2, phi, G, H
end

# returns (llML, llREML, beta, vb, M, ...) or `nothing` when M is not positive definite;
# dofit: the final fit (uses the weight matrix A when given)
# R-order path (METAFOR_MV_VECLIB): .ll.rma.mv in R's call order, through R's LAPACK and vecLib (see mv_rorder.jl)
function _mv_ll_r(par, c::_MvCtx; dofit::Bool=false, kw...)
    R = MvROrder
    pbeta = Float64[]
    if c.optbeta
        pbeta = par[1:c.p]
        par = par[(c.p + 1):end]
    end
    M, sigma2, tau2, rho, gamma2, phi, G, H = _mv_build(par, c; kw...)
    all(isfinite, M) || return nothing
    X = c.X; Y = reshape(Float64.(c.Y), :, 1); k, p = c.k, c.p
    local W, stXWX, stXAX
    useA = dofit && c.A !== nothing
    try
        W = R.chol2inv(R.chol(M))
        if useA
            stXAX = R.chol2inv(R.chol(R.mm(R.mm(Matrix(X'), c.A), X)))
        else
            XWX = R.mm(R.mm(Matrix(X'), W), X)
            stXWX = R.chol2inv(R.chol(XWX))
        end
    catch e
        e isa R.RLinAlgError && return nothing
        rethrow()
    end
    cXW = R.crossprod(X, W)
    beta = c.optbeta ? copy(pbeta) : useA ? vec(R.mm(R.mm(stXAX, R.crossprod(X, c.A)), Y)) : vec(R.mm(R.mm(stXWX, cXW), Y))
    beta = [isnan(c.beta_arg[j]) ? beta[j] : c.beta_arg[j] for j in 1:p]
    bcol = reshape(beta, :, 1)
    res = Y .- R.mm(X, bcol)
    RSS = R.mm(R.mm(Matrix(res'), W), res)[1, 1]
    if c.optbeta && (c.lambda1 > 0 || c.lambda2 > 0)
        bpen = c.intercept ? beta[2:end] : beta
        RSS += c.lambda1 * sum(abs.(bpen)) + c.lambda2 * dot(bpen, bpen)
    end
    ldM = R.detmod(M)
    l2pi = MvROrder.llog(2 * pi)
    llML = -1 / 2 * k * l2pi - 1 / 2 * ldM - 1 / 2 * RSS
    ll = -1 / 2 * (k - p) * l2pi
    ll = ll + (c.REMLf ? 1 / 2 * R.detmod(R.crossprod(X)) : 0.0)
    ll = ll + -1 / 2 * ldM
    ll = ll - 1 / 2 * R.detmod(R.mm(cXW, X))
    llREML = ll - 1 / 2 * RSS
    if useA
        Xt = Matrix(X')
        vb = R.mm(R.mm(R.mm(R.mm(R.mm(R.mm(stXAX, Xt), c.A), M), c.A), X), stXAX)
    else
        vb = stXWX
    end
    return (llML=llML, llREML=llREML, beta=beta, vb=vb, M=M, sigma2=sigma2, tau2=tau2, rho=rho,
            gamma2=gamma2, phi=phi, G=G, H=H)
end

function _mv_ll(par, c::_MvCtx; dofit::Bool=false, kw...)
    MvROrder.ON[] && return _mv_ll_r(par, c; dofit=dofit, kw...)
    pbeta = Float64[]
    if c.optbeta                       # R: beta <- par[1:pX]; par <- par[-c(1:pX)]
        pbeta = par[1:c.p]
        par = par[(c.p + 1):end]
    end
    M, sigma2, tau2, rho, gamma2, phi, G, H = _mv_build(par, c; kw...)
    any(isnan, M) && return nothing        # R: chol() of a matrix with NaN fails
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
        beta = c.optbeta ? copy(pbeta) : stXWX * (c.X' * W * c.Y)
        beta = [isnan(c.beta_arg[j]) ? beta[j] : c.beta_arg[j] for j in 1:c.p]
        vb = stXWX
    else
        CA = try
            cholesky(Symmetric(c.X' * c.A * c.X))
        catch
            return nothing
        end
        stXAX = inv(CA)
        beta = stXAX * (c.X' * c.A * c.Y)
        beta = [isnan(c.beta_arg[j]) ? beta[j] : c.beta_arg[j] for j in 1:c.p]
        vb = stXAX * (c.X' * c.A * M * c.A * c.X) * stXAX
        vb = (vb .+ vb') ./ 2
    end
    res = c.Y .- c.X * beta
    RSS = dot(res, W * res)
    if c.optbeta && (c.lambda1 > 0 || c.lambda2 > 0)   # R: penalty on the coefficients (not the intercept)
        bpen = c.intercept ? beta[2:end] : beta
        RSS += c.lambda1 * sum(abs.(bpen)) + c.lambda2 * dot(bpen, bpen)
    end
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
    length(hit) == 1 || throw(ArgumentError("'arg' should be one of “none”, “cor”, “cor0”, “cov0”"))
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
        _mv_issymmetric(M) || throw(ArgumentError("Elements of 'R' must be symmetric matrices."))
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

# R: .anyNAv() (misc.func.hidden.rma.mv.r): rows of V with an NA, looking only at the columns with a non-NA diagonal
function _mv_anyNAv(V::AbstractMatrix)
    k = size(V, 1)
    ok = [!isnan(V[i, i]) for i in 1:k]
    idx = findall(ok)
    out = .!ok
    for i in idx
        out[i] = any(isnan, V[i, idx])
    end
    out
end

# ---------------------------------------------------------------- rma_mv

"""
    rma_mv(yi, V; mods, data, slab, random, struct_="CS", intercept=true, method="REML", test="z",
           dfs="residual", level=95, btt, R, Rscale="cor", sigma2, tau2, rho, gamma2, phi, W,
           cvvc=false, sparse=false, dist, control) -> RmaMv

Translation of R's `rma.mv()`. `V` is a `k x k` matrix (e.g. from [`vcalc`](@ref)), a vector of sampling
variances, or a scalar. `mods` is a numeric matrix/vector or a formula string (`"~ outcome - 1"`; variables
looked up in `data`, a `NamedTuple` or `Dict`). `random` is a formula string or a vector of strings:
`"~ 1 | a"`, `"~ 1 | a/b"`, and up to two `"~ inner | outer"` terms (`struct_` is a string or a vector of
two strings for the two terms; it replaces R's `struct`, a Julia keyword); a variable may be written as
`factor(a)`. Structures: CS, HCS, UN, AR, HAR,
CAR, ID, DIAG, SPEXP, SPGAU, SPLIN, SPRAT, SPSPH (inner formula `"~ px + py | g"`; `dist` is a method name
("euclidean", "maximum", "manhattan", or "gcd" for great-circle distances in km between points given as
longitude and latitude in decimal degrees), a distance matrix (rows/columns labelled `1:n` unless given as a
`(labels, matrix)` tuple), or a vector of one or two such entries), GEN and GDIAG (inner formula expanded
to a model matrix; `"~ x || id"` selects GDIAG). `R` is a `Dict` from a `~ 1 | factor` name to a matrix (or a
`(labels, matrix)` tuple). `sigma2`, `tau2`, `rho`, `gamma2`, `phi` fix variance components (`NaN`/`missing`
= estimate). `W` is a weight vector or matrix. `cvvc` (`true`/"varcor"/"varcov"/"transf") adds the
var-cov matrix of the variance components (`vvc`) from a numerical Hessian. `sparse` is accepted and
dense algebra is used. `method` is "FE"/"EE"/"CE"/"ML"/"REML".

The objective is R's, with R's parametrisation (log variances, atanh correlations, Cholesky factor for
UN/GEN) and R's starting values. `control` may set `optimizer` ("nlminb" default, "optim" with `optmethod`
"Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "nlm", "uobyqa", "newuoa", "bobyqa", "nloptr", "subplex", "ucminf").
The default `nlminb` is R's own algorithm (the PORT library's routine DRMNF, with the optimizer controls such as `rel_tol`,
`iter_max`, `eval_max`), and Nelder-Mead, BFGS, CG and L-BFGS-B are translated from R's `optim()` algorithms.
The `nloptr` route translates NLopt 2.10.1 BOBYQA and accepts NLopt statuses 1 through 4. The options
`xtol_rel`, `xtol_abs`, `ftol_rel`, `ftol_abs`, `maxeval`, `maxtime`, and `stopval` control the solver.
The optimizers hjk, nmk, mads, lbfgsb3c, BBoptim, Rcgmin and Rvmmin report R's missing-package error.
The remaining stand-ins use BFGS plus Newton polishing (see `PROVENANCE-rma-mv.md`). When `nlminb` reports singular or false
convergence (code 7 or 8), R may stop with an error; here the fit is retried with the BFGS plus Newton optimizer and
a warning is given. The fits where R stops and the fits where the warning appears are close but not identical
(see `COMPATIBILITY.md`).
`yi`, `V`, `W`, `slab` and `subset` may be column names (`Symbol`) of `data` (a `NamedTuple`, `Dict`, an
[`Escalc`](@ref) or a table); `yi` may also be a two-sided formula string (`"yi ~ x"`). `subset` is a logical or
(1-based) index vector, applied after the model matrix is built from all rows, as in R. `tdist = true` is
`test = "t"`. `na_action` ("na.omit", "na.exclude", "na.pass", "na.fail") is R's `options(na.action)`.
`optbeta = true` puts the coefficients into the optimised parameter vector; `lambda1` / `lambda2` (penalties on the
coefficients other than the intercept) imply `optbeta`; `beta` fixes coefficients (`NaN` = estimate); `vccon` makes
variance components equal; `control` may set `nearpd` (Matrix::nearPD); `restart = true` starts at the estimates of
the previous fit. All as in R.
Not implemented (an error is raised): phylogenetic structures, `interaction()` and other calls in a `random` formula.
"""
function rma_mv(yi=nothing, V=nothing; kwargs...)
    # control nearpd needs R's eigen routine (DSYEVR), which has no Julia translation: without R's library such a fit
    # runs on the arithmetic used before the R-order paths (the DSYEVR of Julia's LAPACK would be farther from R's bits)
    ctl = get(kwargs, :control, nothing)
    if MvROrder.ON[] && MvROrder.PURE[] && ctl !== nothing && get(_ctrl_dict(ctl), :nearpd, false) == true
        return MvROrder.with_switch(() -> _rma_mv_outer(yi, V; kwargs...), MvROrder.ON, false)
    end
    return _rma_mv_outer(yi, V; kwargs...)
end

function _rma_mv_outer(yi=nothing, V=nothing; data=nothing, W=nothing, test=nothing, tdist=nothing, digits=nothing, kwargs...)
    yi0, V0, W0, test0 = yi, V, W, test
    test === nothing && (test = "z")
    yi, V, kw, cols = _fit_resolve(yi, V, data, kwargs; colargs=(:slab, :subset), modargs=(:mods,))
    W = _fit_getx(W, cols, "W")
    # R: tdist = TRUE / FALSE (older spelling of test = "t" / "z")
    tdist === true && (test = "t")
    tdist === false && (test = "z")
    res = _rma_mv_fit(yi, V; data=cols, W=W, test=test, kw...)
    _set_fit_digits!(res, digits)                       # R: x$digits
    # R: x$call, for update() and formula()
    _record_fit_call!(res, rma_mv, (yi0, V0),
                      (; (k => v for (k, v) in ((:data, data), (:W, W0), (:test, test0),
                                                 (:tdist, tdist), (:digits, digits)) if v !== nothing)..., kwargs...))
    return res
end

function _rma_mv_fit(yi, V; mods=nothing, data=nothing, slab=nothing, random=nothing, struct_="CS", intercept::Bool=true,
                method="REML", test="z", dfs="residual", level=95, btt=nothing, sigma2=nothing, tau2=nothing,
                rho=nothing, gamma2=nothing, phi=nothing, W=nothing, R=nothing, Rscale="cor", cvvc=false,
                dist=nothing, control=nothing, verbose=false, sparse::Bool=false, subset=nothing, measure="GEN",
                optbeta::Bool=false, na_action="na.omit", vccon=nothing, restart::Bool=false, beta=nothing,
                lambda1=0.0, lambda2=0.0)
    na_action = String(na_action)
    na_action in ("na.omit", "na.exclude", "na.fail", "na.pass") ||
        throw(ArgumentError("Unknown 'na.action' specified under options()."))
    yi === nothing && throw(ArgumentError("Must specify the 'yi' argument."))
    method = String(method)
    method in ("FE", "EE", "CE", "ML", "REML") || throw(ArgumentError("Unknown 'method' specified."))
    # R: .chkvccon() on the user's values of the variance components (before they are expanded)
    vcc = Dict{Symbol,Vector{Float64}}()
    if vccon !== nothing
        for (kk, vv) in pairs(vccon)
            vcc[Symbol(kk)] = Float64.(collect(vv isa AbstractVector ? vv : [vv]))
        end
        sigma2 = _mv_chkvccon(get(vcc, :sigma2, nothing), sigma2, "sigma2")
        tau2 = _mv_chkvccon(get(vcc, :tau2, nothing), tau2, "tau2")
        rho = _mv_chkvccon(get(vcc, :rho, nothing), rho, "rho")
        gamma2 = _mv_chkvccon(get(vcc, :gamma2, nothing), gamma2, "gamma2")
        phi = _mv_chkvccon(get(vcc, :phi, nothing), phi, "phi")
    end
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
    # R: con.pos <- pmatch(names(control), names(con)); unmatched names are passed to the optimizer
    uc, optcontrol = _match_control(uc_all, known_con)
    REMLf = get(uc, :REMLf, true)
    evtol = get(uc, :evtol, 1e-7)
    hesstol = get(uc, :hesstol, sqrt(eps(Float64)))
    chk_k1 = get(uc, :check_k_gtr_1, true)
    nearpd = get(uc, :nearpd, false) == true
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
    (V0 || _mv_issymmetric(Vm)) || throw(ArgumentError("'V' must be a symmetric matrix."))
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
        _mv_issymmetric(Am) || throw(ArgumentError("'W' must be a symmetric matrix."))
        size(Am, 1) == k_all || throw(ArgumentError("Length of 'yi' ($k_all) and length/dimensions of 'W' ($(size(Am, 1))) are not the same."))
    end

    # ----- moderators
    modsM, modnames, mods_formula, _ = try
        _design(mods, data, k_all)
    catch e
        # R: a formula without any term (mods = ~ 0) gives a k x 0 model matrix; an intercept is then coerced in (below)
        (e isa ArgumentError && e.msg == "Empty model matrix.") || rethrow()
        (zeros(k_all, 0), String[], true, nothing)
    end
    if modsM !== nothing && size(modsM, 1) != k_all
        throw(ArgumentError("Number of rows in the model matrix ($(size(modsM, 1))) does not match the length of the outcome vector ($k_all)."))
    end
    mods_formula && (intercept = false)
    if slab !== nothing
        any(ismissing, slab) && throw(ArgumentError("NAs in study labels."))
        length(slab) == k_all || throw(ArgumentError("Length of the 'slab' argument ($(length(slab))) does not correspond to the size of the dataset ($k_all)."))
    end
    slab_was_null = slab === nothing
    slabv = slab === nothing ? string.(1:k_all) : _slabtext.(slab)
    ids = collect(1:k_all)

    # ----- subset (R: after the model matrix is built from the full data, before the random-effects structures)
    k_all_orig = k_all                         # R: x$k.all counts the rows before 'subset'
    if subset !== nothing
        ix = _subset_idx(_fit_chk_subset(subset), k_all)
        yi = yi[ix]; Vm = Vm[ix, ix]
        Am === nothing || (Am = Am[ix, ix])
        modsM === nothing || (modsM = modsM[ix, :])
        slabv = slabv[ix]; ids = ids[ix]
        data isa NamedTuple && (data = map(c -> (c isa AbstractVector && length(c) == k_all) ? c[ix] : c, data))
        k_all = length(yi)
    end
    allunique(slabv) || (slabv = _make_unique(slabv))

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
        if !(_isSP(gs) || _isGEN(gs)) && occursin(r"[+*]", t.lhs)
            # R: 'a+b' and 'a*b' name two inner variables; a plain structure takes one
            both = unique(String(v) for v in split(t.lhs, r"[+*]") if !(v in ("0", "1")))
            if length(both) > 1 && all(_mv_isvar, both)
                foreach(v -> _mv_getvar(data, v), vcat(both, t.outer[1]))
                throw(ArgumentError("Only a single inner variable allowed for an '~ inner | outer' term when 'struct=\"$gs\"'."))
            end
        end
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
            all(c -> length(c) == k_all, cols) || throw(ArgumentError("Length of the variables specified via the 'random' argument does not match the length of the data."))
            any(c -> any(ismissing, c), cols) && throw(ArgumentError("No NAs allowed in variables specified via the 'random' argument."))
            raw = nothing
            if all(c -> all(x -> x isa Real, c), cols)
                innerM = reduce(hcat, [Float64.(c) for c in cols])
            else
                # R: station names and other factors: the levels are the values as they are, a distance matrix is matched to
                # them by its names, and a metric ('dist') is applied to the columns of model.matrix(~ vars - 1)
                raw = [String[_lbl(x) for x in c] for c in cols]
                innerM = Matrix{Float64}(_design("~" * join(vars, "+") * "-1", data, k_all)[1])
            end
            AS[ti] = _proc_aftersub(ti == 1, gs, nothing, innerM, outer, vcat(String.(vars), t.outer[1]), tau2a, rhoa, k_all; raw=raw)
        elseif _isGEN(gs)
            Mi, nmi, _, _ = _design("~" * t.lhs, data, k_all)
            nmi = [all(x -> abs(x - 1) < 1e-8, Mi[:, j]) ? "intrcpt" : nmi[j] for j in 1:size(Mi, 2)]
            AS[ti] = _proc_aftersub(ti == 1, gs, nothing, Mi, outer, vcat(nmi, t.outer[1]), tau2a, rhoa, k_all)
        else
            _mv_isvar(t.lhs) || throw(NotImplementedInPort("Term '$(t.lhs)' in the 'random' formula is not supported (only variable names and factor(variable))."))
            inner = _mv_getvar(data, t.lhs)
            length(inner) == k_all || throw(ArgumentError("Length of the variables specified via the 'random' argument does not match the length of the data."))
            AS[ti] = _proc_aftersub(ti == 1, gs, inner, nothing, outer, [t.lhs, t.outer[1]], tau2a, rhoa, k_all)
        end
    end
    tau2s = withG ? AS[1].tau2s : 1; rhos = withG ? AS[1].rhos : 1
    gamma2s = withH ? AS[2].tau2s : 1; phis = withH ? AS[2].rhos : 1

    # ----- NAs
    # R: .anyNAv(V) checks row i of V only over the columns whose diagonal is not NA (a row with an NA variance is
    # dropped, but its NA covariances do not drop the rows it is correlated with)
    Vna = V0 ? falses(k_all) : _mv_anyNAv(Vm)
    has_na = [isnan(yi[i]) || (modsM !== nothing && any(isnan, modsM[i, :])) || Vna[i] ||
              (Am !== nothing && any(isnan, Am[i, :])) for i in 1:k_all]
    not_na = .!has_na
    yi_f = copy(yi)
    k_f = k_all
    if any(has_na)
        na_action == "na.fail" && throw(ArgumentError("Missing values in data."))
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
    if modsK !== nothing && size(modsK, 2) == 0      # R: !is.null(mods) && ncol(mods) == 0
        @warn "Cannot fit model with an empty model matrix. Coerced an intercept into the model."
        intercept = true
    end
    if intercept
        X = modsK === nothing ? ones(k, 1) : hcat(ones(k), modsK)
        Xf = modsM === nothing ? ones(k_all, 1) : hcat(ones(k_all), modsM)
        xn = modsK === nothing ? ["intrcpt"] : vcat(["intrcpt"], modnames)
    else
        X = modsK; Xf = modsM; xn = collect(modnames)
    end
    # R: tmp <- try(lm(yi ~ 0 + X)); lm() stops on an infinite value in the outcomes or in the model matrix
    (any(isinf, yi) || any(isinf, X)) && throw(ErrorException("Error in check for redundant predictors."))
    coef_na = _redundant(X)
    if any(coef_na)
        @warn "Redundant predictors dropped from the model."
        X = X[:, .!coef_na]; Xf = Xf[:, .!coef_na]; xn = xn[.!coef_na]
    end
    # R: eigen(crossprod(X)) of a model matrix without columns stops with "0 x 0 matrix"
    # (the products of an empty matrix must not reach the BLAS: vecLib's dsyrk ends the process for a 0 x 0 result)
    size(X, 2) == 0 && throw(ErrorException("0 x 0 matrix"))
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
    xn = String.(xn); all(isempty, xn) || (xn = _make_unique(xn))   # R: a model matrix without column names (no intercept) is left unnamed
    int_only = p == 1 && _is_intercept(X[:, 1])
    btt = _set_btt(btt, p, int_incl, xn)
    m = length(btt)
    # R: fixed fixed-effects ('beta'; NA = estimate), optbeta, lambda1 / lambda2 (imply optbeta)
    beta_arg = fill(NaN, p)
    if beta !== nothing
        bv = Float64[ismissing(z) ? NaN : float(z) for z in (beta isa AbstractVector ? beta : [beta])]
        length(bv) == p || throw(ArgumentError("Length of the 'beta' argument ($(length(bv))) does not match the actual number of fixed effects ($p)."))
        beta_arg = bv
    end
    beta_est = isnan.(beta_arg)
    optbeta && W !== nothing && throw(ArgumentError("Cannot use custom weights when 'optbeta=TRUE'."))
    (lambda1 > 0 || lambda2 > 0) && (optbeta = true)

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
    sig_s = sigma2s; tau_s = tau2s; gam_s = gamma2s
    if !V0 && MvROrder.ON[]
        # R-order path: R's chol(chol2inv(chol(V))) and the products of rma.mv's start-value block, through R's libraries
        R = MvROrder
        U = try
            R.chol(R.chol2inv(R.chol(Vk)))
        catch e
            e isa R.RLinAlgError ? nothing : rethrow()
        end
        Ycol = reshape(Float64.(Y), :, 1)
        bFE = nothing
        if U !== nothing && !any(isinf, U)
            sX = R.mm(U, X); sY = R.mm(U, Ycol)
            bFE = try
                R.solve(R.crossprod(sX), R.crossprod(sX, sY))
            catch e
                e isa R.RLinAlgError ? nothing : rethrow()
            end
            # R: solve() also stops when crossprod(sX) is computationally singular; QE then stays NA
            (bFE !== nothing && _mv_solve_singular(R.crossprod(sX))) && (bFE = nothing)
            if bFE !== nothing
                total = max(0.001 * (sig_s + tau_s + gam_s),
                            _r_var(vec(Ycol) .- vec(R.mm(X, bFE))) - 1 / _r_mean(Float64[1 / Vk[i, i] for i in 1:k]))
                rr = vec(sY .- R.mm(sX, bFE)); QE = 0.0
                for z in rr; QE += z^2; end
            else
                total = _r_var(vec(Ycol))
            end
        end
        if U === nothing || any(isinf, U)
            U = nothing
            if k > p
                bb = X \ Y
                total = sum(abs2, Y .- X * bb) / (k - p)
            else
                total = _r_var(Float64.(vec(Y))) / 100
            end
        end
    elseif !V0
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
    if MvROrder.ON[] && !V0
        # start values already set by the R-order block above
    elseif U === nothing || any(isinf, U)
        if k > p
            bb = X \ Y
            total = sum(abs2, Y .- X * bb) / (k - p)
        else
            total = _r_var(Float64.(vec(Y))) / 100
        end
    else
        sX = U * X; sY = U * Y
        if _mv_solve_singular(Matrix{Float64}(sX' * sX))
            # R: beta.FE <- try(solve(crossprod(sX), crossprod(sX, sY))) fails ("computationally singular"): QE stays NA
            total = _r_var(Float64.(vec(Y)))
        else
            beta_FE = (sX' * sX) \ (sX' * sY)
            total = max(0.001 * (sig_s + tau_s + gam_s), _r_var(Float64.(vec(Y .- X * beta_FE))) - 1 / _r_mean(Float64[1 / Vk[i, i] for i in 1:k]))
            QE = sum(abs2, sY .- sX * beta_FE)
        end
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
    if restart     # R: restart at the estimates of the last rma.mv() fit (same type/number of components only)
        lp = _MV_LAST_PARS[]
        bad(v, n) = v === nothing || length(v) != n
        okr = !(withS && (lp === nothing || bad(lp.sigma2, sigma2s))) && !(withG && (lp === nothing || bad(lp.tau2, tau2s))) &&
              !(withG && (lp === nothing || bad(lp.rho, rhos))) && !(withH && (lp === nothing || bad(lp.gamma2, gamma2s))) &&
              !(withH && (lp === nothing || bad(lp.phi, phis)))
        okr || throw(ArgumentError("Restarting for a different model than the initial one."))
        if lp !== nothing
            lp.sigma2 === nothing || (sigma2_init = _mv_expand1(copy(lp.sigma2), sig_s))
            lp.tau2 === nothing || (tau2_init = _mv_expand1(copy(lp.tau2), tau_s))
            lp.rho === nothing || (rho_init = _mv_expand1(copy(lp.rho), length(rho_init)))
            lp.gamma2 === nothing || (gamma2_init = _mv_expand1(copy(lp.gamma2), gam_s))
            lp.phi === nothing || (phi_init = _mv_expand1(copy(lp.phi), length(phi_init)))
        end
    end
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
                # Keep the optimizer's Cholesky starting vector on the R-order backend.
                MvROrder.ON[] ? MvROrder.chol(G0) : cholesky(Symmetric(G0)).U
            catch
                throw(ErrorException("Cannot take Choleski decomposition of initial '$lab' matrix."))
            end
            covs = [Ucho[j, i] for (i, j) in _lowtri(ntau)]
            return [Ucho[i, i] for i in 1:ntau], isempty(covs) ? [0.0] : covs
        end
        rr = st == "CAR" ? MvROrder.mlog.(ri_ ./ (1 .- ri_)) : _isSP(st) ? MvROrder.mlog.(ri_) : MvROrder.matanh.(ri_)
        return MvROrder.mlog.(vi_), rr
    end
    tau_blk, rho_blk = _init_block(withG, gstruct[1], chol_ctl[1], tau2_init, rho_init, tau2s, "G")
    gam_blk, phi_blk = _init_block(withH, gstruct[2], chol_ctl[2], gamma2_init, phi_init, gamma2s, "H")
    sig_blk = withS ? MvROrder.mlog.(sigma2_init) : [0.0]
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

    ctx = _MvCtx(Y, Vk, Ak, X, k, p, withS, sigma2s, tau2s, rhos, gamma2s, phis, D_S, sigma2_arg, G_T, H_T, REMLf, method == "REML",
                 optbeta, beta_arg, vcc, nearpd, Float64(lambda1), Float64(lambda2), intercept)
    # R: every objective evaluation outside a Hessian puts the current variance components into .metafor (restart=TRUE)
    _store_pars(r) = (_MV_LAST_PARS[] = (sigma2=withS ? copy(r.sigma2) : nothing, tau2=withG ? copy(r.tau2) : nothing,
                                         rho=withG ? copy(r.rho) : nothing, gamma2=withH ? copy(r.gamma2) : nothing,
                                         phi=withH ? copy(r.phi) : nothing))
    if optbeta                         # R: par = c(rep(0, p), variance components); beta values always in the vector
        par0 = vcat(zeros(p), par0)
        free = vcat(fill(true, p), free)
    end
    reml = method == "REML"

    # ----- optimisation
    optimizer = String(get(uc, :optimizer, "nlminb"))
    optmethod = String(get(uc, :optmethod, "BFGS"))
    if optimizer in ("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent")
        optmethod = optimizer; optimizer = "optim"
    end
    par = copy(par0)
    ctx_fit = ctx                      # the context of the final fit (differs from ctx only for a saturated model)
    opt_res = (par=par0, converged=true, value=NaN, optimizer=optimizer, optmethod=optmethod, mapped=false, algorithm="none")
    if optbeta || (!(method in ("FE", "EE", "CE")) && (withS || withG) && any(free))
        fidx = findall(free)
        function negll_full(pr)
            r = _mv_ll(pr, ctx)
            r === nothing && return Inf
            _store_pars(r)
            v = reml ? -r.llREML : -r.llML
            return isnan(v) ? Inf : v
        end
        # the objective on the free subset is used by the stand-in optimizer only. After nlminb it is this package's own
        # retry (R has none), so an error of R's objective function counts there as a point without a value
        function negll(z)
            pr = copy(par0); pr[fidx] = z
            try
                return negll_full(pr)
            catch e
                (e isa _MvObjectiveError && optimizer == "nlminb") || rethrow()
                return Inf
            end
        end
        res = try
            _mv_optimize(optimizer, optmethod, negll_full, negll, par0, fidx, optcontrol;
                         explicit=haskey(uc, :optimizer), verbose=_verbose_level(get(uc, :verbose, verbose)) > 0)
        catch e
            e isa _MvObjectiveError || rethrow()
            throw(ErrorException("Error during the optimization. Use verbose=TRUE and see\n       help(rma.mv) for more details on the optimization routines."))
        end
        # spatial range parameters make the likelihood multimodal: also start from other ranges, keep the best
        if res.mapped && ((withG && _isSP(gstruct[1])) || (withH && _isSP(gstruct[2])))
            rpos = Int[]
            withG && _isSP(gstruct[1]) && push!(rpos, (optbeta ? p : 0) + sigma2s + tau2s + 1)
            withH && _isSP(gstruct[2]) && push!(rpos, (optbeta ? p : 0) + sigma2s + tau2s + rhos + gamma2s + 1)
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
        # R: if (p == k) the components that were to be estimated are set to 0 after the optimisation, so the final fit
        # (and everything computed from it) uses 0 for them, not the optimiser's values
        p == k && (ctx_fit = _mv_ctx_saturated(ctx))
        opt_res = res
        # R: with an objective that is never finite (M not positive definite everywhere), nlminb() returns and the final
        # fit stops with "Final variance-covariance matrix is not positive definite."
        isfinite(res.value) || (_mv_ll(par, ctx; dofit=true) === nothing &&
                                throw(ErrorException("Final variance-covariance matrix is not positive definite.")))
        isfinite(res.value) || throw(ErrorException("Optimizer failed to find a finite objective value."))
        # R's message carries the optimizer's code; for nlminb every case that gets here (PORT codes 7 and 8, retried by
        # the stand-in above) is convergence = 1 there
        res.converged || throw(ErrorException("Optimizer ($optimizer) did not achieve convergence" *
                                              (optimizer == "nlminb" ? " (convergence = 1)." :
                                               hasproperty(res, :convergence) ? " (convergence = $(res.convergence))." : ".")))
    end

    fit = _mv_ll(par, ctx_fit; dofit=true)
    fit === nothing && throw(ErrorException("Final variance-covariance matrix is not positive definite."))
    _store_pars(fit)
    beta = fit.beta; vb = fit.vb; M = fit.M
    if optbeta
        # R: vb from the inverse Hessian (numDeriv, at the optimum, transformed scale) of all parameters; rows and
        # columns that are (essentially) all zero (fixed elements) are dropped first
        vb = fill(NaN, p, p)
        hfb(x) = (r = _mv_ll(x, ctx); r === nothing ? Inf : (v = reml ? -r.llREML : -r.llML; isnan(v) ? Inf : v))
        hc = get(uc, :hessianCtrl, nothing)
        hb = try
            # R: method.args = con$hessianCtrl (r = 8 unless given), numderiv.jl
            numderiv_hessian(hfb, par; method_args=numderiv_ctrl(hc, 8))
        catch
            nothing
        end
        if hb === nothing
            @warn "Error when trying to compute the Hessian."
        else
            hest = [!all(abs.(hb[i, :]) .<= hesstol) for i in 1:size(hb, 1)]
            if any(hest)
                hs = hb[hest, hest]
                vv = _chol2inv(hs)
                if vv === nothing || any(isnan, vv) || any(isinf, vv)
                    @warn "Error when trying to invert the Hessian."
                else
                    sel = findall(hest[1:p])           # beta columns among the kept ones come first
                    vb[sel, sel] = Matrix(vv)[1:length(sel), 1:length(sel)]
                end
            end
        end
    else
        vb = copy(vb)
        vb[.!beta_est, :] .= NaN; vb[:, .!beta_est] .= NaN
    end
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
        any(isnan, vb[btt, btt]) ? NaN : dot(bb, cholesky(Symmetric(vb[btt, btt])) \ bb)
    catch
        NaN
    end
    dvb = [vb[i, i] for i in 1:p]
    any(<(0), dvb) && @warn "NaNs produced"          # R: se <- sqrt(diag(vb))
    se = [d < 0 ? NaN : sqrt(d) for d in dvb]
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
                numderiv_hessian(x -> hfun(x, false, true, (false, false)), x0; method_args=numderiv_ctrl(get(uc, :hessianCtrl, nothing), 8))
            else
                x0 = cv == "transf" ? par : vcat(sigma2_hat, tau2_hat, rho_hat, gamma2_hat, phi_hat)
                ch = cv == "transf" ? (chol_ctl[1], chol_ctl[2]) : (false, false)
                # R: numDeriv::hessian(..., method.args = con$hessianCtrl), r = 8 unless given (numderiv.jl)
                numderiv_hessian(x -> hfun(x, cv == "transf", false, ch), x0; method_args=numderiv_ctrl(get(uc, :hessianCtrl, nothing), 8))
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
            vv = isempty(hess) ? nothing : _chol2inv(hess)      # all components fixed: R's chol() of a 0 x 0 matrix stops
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
    if !isempty(vcc)
        # with vccon, a group of constrained components is one parameter. R 5.3-4 counts
        # length(unique(vccon$x)) - sum(x.fix) for each component named in vccon and 0 for the others (so an estimated
        # rho is not counted and fixed values can make the count negative; POSSIBLE-R-ISSUES.md, JLFIX12); here each
        # component counts its estimated groups
        ngrp(argv, key) = (haskey(vcc, key) && length(vcc[key]) == length(argv)) ? length(unique(vcc[key][isnan.(argv)])) : count(isnan, argv)
        n_free_s = withS ? ngrp(sigma2_arg, :sigma2) : 0
        n_free_t = withG ? ngrp(G_T.tau2_arg, :tau2) : 0
        n_free_r = withG ? ngrp(G_T.rho_arg, :rho) : 0
        n_free_g = withH ? ngrp(H_T.tau2_arg, :gamma2) : 0
        n_free_p = withH ? ngrp(H_T.rho_arg, :phi) : 0
    end
    parms = count(beta_est) + n_free_s + n_free_t + n_free_r + n_free_g + n_free_p
    llML = fit.llML; llREML = fit.llREML
    devML = allvipos ? -2 * (llML - ll_QE) : -2 * llML
    AICML = -2 * llML + 2 * parms
    BICML = -2 * llML + parms * log(k)
    AICcML = -2 * llML + 2 * parms * max(k, parms + 2) / (max(k, parms + 2) - parms - 1)
    devREML = -2 * (llREML - 0)
    AICREML = -2 * llREML + 2 * parms
    # R: p <- sum(beta.est) before the fit statistics (rma.mv.r), so coefficients fixed with 'beta' are not counted; this
    # reduced p is also the stored x$p / x$p.eff that methods read (df.residual, ranef's ddf, predict, anova, robust, ...)
    p_est = count(beta_est)
    BICREML = -2 * llREML + parms * log(k - p_est)
    AICcREML = -2 * llREML + 2 * parms * max(k - p_est, parms + 2) / (max(k - p_est, parms + 2) - parms - 1)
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
    # p = p_est: R stores the reduced p <- sum(beta.est) (and p.eff <- p) when 'beta' fixes coefficients (JLFIX14)
    return RmaMv(; beta=beta, se=se, zval=zval, pval=pval, ci_lb=ci_lb, ci_ub=ci_ub, vb=vb,
        sigma2=sigma2_hat, tau2=tau2_hat, rho=rho_hat, gamma2=gamma2_hat, phi=phi_hat,
        QE=QE, QEdf=QEdf, QEp=QEp, QM=QM, QMdf=QMdf, QMp=QMp,
        k=k, k_f=k_f, k_all=k_all_orig, p=p_est, parms=parms, int_only=int_only, int_incl=int_incl, intercept=intercept,
        allvipos=allvipos, coef_na=collect(coef_na), yi=yi, vi=vi, V=Vk, X=X, yi_f=yi_f, X_f=Xf, M=M,
        G=G, H=H, not_na=collect(not_na), ids=ids, slab=slabv, slab_null=slab_was_null, measure=String(measure), method=method,
        weighted=true, test=test, dfs=dfs_out, ddf=ddf, s2w=s2w, btt=btt, m=m, level=alpha, fit_stats=fit_stats,
        vc_fix=vc_fix, withS=withS, withG=withG, withH=withH, sigma2s=sigma2s, tau2s=tau2s,
        rhos=rhos, gamma2s=gamma2s, phis=phis, s_names=s_names, g_names=g_names, h_names=h_names,
        s_levels=s_levels, s_nlevels=s_nlevels, s_nlevels_f=s_nlevels_f, s_levels_f=s_full_labels,
        g_nlevels=withG ? [gI.nlev_k, gI.nout_k] : Int[], g_nlevels_f=withG ? [gI.nlev_f, gI.nout_f] : Int[],
        g_levels_f=withG ? String.(gI.inner_lv) : String[], g_levels_k=withG ? gI.levels_k : Int[],
        g_levels_comb_k=withG ? gI.comb : Int[], g_inner_f=g_inner_f,
        s_codes=s_codes, g_codes=g_codes, struct_=gstruct, coefnames=xn, opt_res=opt_res,
        h_nlevels=withH ? [hI.nlev_k, hI.nout_k] : Int[], h_nlevels_f=withH ? [hI.nlev_f, hI.nout_f] : Int[],
        h_levels_f=withH ? String.(hI.inner_lv) : String[], h_levels_k=withH ? hI.levels_k : Int[],
        h_levels_comb_k=withH ? hI.comb : Int[], vvc=vvc, W=Ak, withR=withR, Rscale=Rscale, sparse=sparse,
        h_codes=h_codes, formulas=withG ? String[t.src for t in g_terms] : nothing)
end

# ---------------------------------------------------------------- predict

"""
    _predict_rma_mv_core(x::RmaMv; newmods=nothing, intercept=nothing, tau2_levels=nothing, level=nothing,
            adjust=false, pi_type="default") -> NamedTuple

Translation of `predict.rma()` for `rma.mv` objects: `pred`, `se`, `ci_lb`, `ci_ub`, `pi_lb`, `pi_ub` (the
prediction interval adds `sum(sigma2)` and, for a single `tau2`, `tau2`; with several `tau2` values it
needs `tau2_levels`, else the bounds are `NaN`). Without `newmods`, intercept-only models give one
prediction per `tau2` (one without a G term) and models with moderators give fitted values for all `k_f`
rows. Not translated: `hetvar`, `prob`, `transf`, `gamma2_levels`, `pi_type = "riley"/"t"`.
"""
function _predict_rma_mv_core(x::RmaMv; newmods=nothing, intercept=nothing, tau2_levels=nothing, level=nothing,
                 adjust::Bool=false, pi_type::AbstractString="default")
    pi_type in ("default", "simple") || throw(NotImplementedInPort("pi_type='$pi_type' is not implemented here; use predict()."))
    alpha = _level(level === nothing ? x.level : level)     # R (predict.rma): .level() on the stored value as well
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
            ddf[j] = any(bn0) ? minimum(x.ddf[bn0]) : (@warn("no non-missing arguments to min; returning Inf"); Inf)   # R: min() of nothing
        end
    end
    ddf = [isnan(d) ? float(x.k - x.p) : d for d in ddf]
    pred = X_new * x.beta
    vpred = [X_new[i, :]' * x.vb * X_new[i, :] for i in 1:k_new]
    ca = alpha / (adjust ? 2 * k_new : 2)
    if x.test in ("knha", "adhoc", "t")
        crit = [d > 0 ? (isinf(d) ? _qnorm_upper(ca) : _qt_upper(ca, d)) : NaN for d in ddf]   # qt(, df = Inf) is qnorm()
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
    any(isnothing, idx) && throw(ArgumentError("Non-existing levels specified via 'tau2.levels' argument."))
    any(i -> i < 1 || i > x.g_nlevels_f[1], idx) && throw(ArgumentError("Non-existing tau^2 values specified via 'tau2.levels' argument."))
    kn !== nothing && length(idx) == 1 && (idx = fill(idx[1], kn))
    kn !== nothing && length(idx) != kn && throw(ArgumentError("Length of the 'tau2.levels' argument ($(length(idx))) does not match the number of predicted values ($kn)."))
    return idx
end
