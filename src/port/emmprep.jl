# SPDX-License-Identifier: GPL-2.0-only
#
# emmprep(): the reference grid that R's emmprep() obtains from emmeans::qdrg(), and emmeans() on it.
# Translated from metafor R/emmprep.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer,
# GPL-2.0-or-later, and from the Python port (metafor-py, mf_options.py: EmmGrid, emmprep). The reference grid and the
# summary of estimated marginal means follow the documented behaviour of the R package emmeans 2.0.3 (ref_grid(),
# emmeans(), summary.emmGrid(); Russell V. Lenth), checked against R: predictors in the order of the formula,
# character and logical predictors and numeric predictors with at most `cov_keep` (2) distinct values keep their
# levels, other numeric predictors are reduced to their mean (`cov_reduce`), `at` replaces the levels of a predictor,
# the grid is expand.grid() of the levels (first predictor fastest), and a marginal mean is the equally weighted
# average of the rows of the linear function matrix.
# Included INSIDE the Metafor module, after options_util.jl (emmprep_args, _util_emm_ddf, _util_cat, _util_space),
# glmm_methods.jl and tr_rma_model_object_utilities.jl (formula_rma, rcall).
# NOT translated: pairs(), contrast(), joint_tests(), test(), regrid(), emtrends(), bias adjustment, P-value
# adjustment, the annotations of a summary, formulas with poly().

using Distributions: TDist

export EmmGrid, EmmSummary, emmeans

"""
    EmmGrid

Reference grid returned by [`emmprep`](@ref) (R: an `emmGrid` of the emmeans package). Fields: `formula` (text),
`bhat` and `V` (coefficients and their var-cov matrix, `intrcpt` renamed `(Intercept)`), `names` (coefficient
names), `df`, `sigma`, `tran` (name of the transformation or `nothing`), `levels` (ordered `name => values` pairs: the
levels of each predictor in the grid), `grid` (ordered `name => column` pairs, one row per grid point) and `linfct`
(the model matrix of the grid), and `call`: the arguments that R's `emmprep()` hands to `emmeans::qdrg()`, which R
keeps in the grid as `g@model.info\$call` (a NamedTuple `formula` (as extracted from the fit, not expanded), `data` (the
data of the fit after `subset` and the removal of missing values, or the `data` argument), `coef`, `vcov`, `df`,
`sigma`, then `tran`, `at`, `cov_reduce`, `cov_keep` when given; R's `contrasts`, which qdrg adds itself, is not
kept). Estimated marginal means: [`emmeans`](@ref).
"""
struct EmmGrid
    formula::String
    bhat::Vector{Float64}
    V::Matrix{Float64}
    names::Vector{String}
    df::Float64
    sigma::Float64
    tran::Union{Nothing,String}
    tran_r2::Bool                                   # measure ZR2 / ZR2F: R names the transformation "r-to-z" too
    levels::Vector{Pair{String,Vector{Any}}}
    grid::Vector{Pair{String,Vector{Any}}}
    linfct::Matrix{Float64}
    call::NamedTuple                                # R: g@model.info$call (the arguments handed to qdrg)
end

function Base.show(io::IO, g::EmmGrid)
    println(io, "EmmGrid (R: 'emmGrid' object with variables):")
    for (k, v) in g.levels
        println(io, "    ", k, " = ", join((_emm_lab(z) for z in v), ", "))
    end
    g.tran === nothing || print(io, "Transformation: ", g.tran)
end

"""
    EmmSummary

Result of [`emmeans`](@ref): `names` (column names as in R's `summary()` of the emmeans result) and `columns`.
`s["emmean"]` (or `s.columns[i]`) gives a column; `keys(s)` the names.
"""
struct EmmSummary
    names::Vector{String}
    columns::Vector{Vector}
end
function Base.getindex(s::EmmSummary, k::AbstractString)
    i = findfirst(==(String(k)), s.names)
    i === nothing && throw(KeyError(k))
    return s.columns[i]
end
Base.getindex(s::EmmSummary, k::Symbol) = s[String(k)]
Base.haskey(s::EmmSummary, k) = String(k) in s.names
Base.keys(s::EmmSummary) = s.names
function Base.show(io::IO, s::EmmSummary)
    n = isempty(s.columns) ? 0 : length(s.columns[1])
    cells = [vcat(s.names[j], [(v = s.columns[j][i]; v isa AbstractFloat ? (isinf(v) ? (v > 0 ? "Inf" : "-Inf") : Printf.@sprintf("%.6g", v)) : _emm_lab(v)) for i in 1:n])
             for j in eachindex(s.names)]
    w = [maximum(length.(c)) for c in cells]
    for i in 1:n+1
        println(io, " ", join((lpad(cells[j][i], w[j]) for j in eachindex(cells)), " "))
    end
end

_emm_lab(z) = z isa Bool ? (z ? "TRUE" : "FALSE") : z isa AbstractFloat ? (isinteger(z) && abs(z) < 1e15 ? string(Int(z)) : string(z)) : string(z)

# ---------------------------------------------------------------- the data of the grid

_emm_isna(v) = ismissing(v) || v === nothing || (v isa AbstractFloat && isnan(v))

# a column as R sees it: logical, numeric or character (a factor)
function _emm_col(v)
    x = collect(v)
    nm = [z for z in x if !_emm_isna(z)]
    if !isempty(nm) && all(z -> z isa Bool, nm)
        return Any[_emm_isna(z) ? missing : z for z in x]
    elseif all(z -> z isa Real, nm)
        return Any[_emm_isna(z) ? missing : Float64(z) for z in x]
    end
    return Any[_emm_isna(z) ? missing : string(z) for z in x]
end

# R: all.vars() of the formula, in order of appearance (names followed by "(" are function calls)
function _emm_vars(f::AbstractString, cols)
    out = String[]
    s = String(f)
    for m in eachmatch(r"[A-Za-z.][A-Za-z0-9._]*", s)
        nm = m.match
        e = m.offset + ncodeunits(nm)
        rest = lstrip(SubString(s, e))
        startswith(rest, "(") && continue
        (m.offset > 1 && occursin(r"[0-9]", string(s[prevind(s, m.offset)]))) && continue     # the exponent of 1e5
        nm in out && continue
        haskey(cols, Symbol(nm)) || throw(ErrorException("object '$nm' not found"))
        push!(out, String(nm))
    end
    return out
end

# R (emmprep): dat <- x$data; dat[x$subset, ]; dat[x$not.na, ]
function _emm_fit_data(x)
    # R: a selection model is built as `res <- x` from the input model, so data, subset and not.na are the input model's
    (x isa RmaUniSelmodel && getfield(x, :uni) !== nothing) && (x = getfield(x, :uni))
    c = rcall(x)
    d = c === nothing ? nothing : c[:data]
    d === nothing && throw(ErrorException("Cannot use function when the model object does not contain the original data."))
    cols = _fit_data(d)
    out = Dict{Symbol,Any}(k => _fcollect(v) for (k, v) in pairs(cols))
    kall = isempty(out) ? 0 : length(first(values(out)))
    sub = c[:subset]
    if sub !== nothing
        sub = _fit_getx(_fit_chk_subset(sub), cols, "subset")
        ix = _subset_idx(sub, kall)
        for k in collect(keys(out))
            length(out[k]) == kall && (out[k] = out[k][ix])
        end
    end
    nn = hasproperty(x, :not_na) ? x.not_na : nothing
    if nn !== nothing
        n1 = isempty(out) ? 0 : length(first(values(out)))
        if length(nn) == n1
            for k in collect(keys(out))
                length(out[k]) == n1 && (out[k] = out[k][nn])
            end
        end
    end
    return out
end

_emm_user_data(d) = Dict{Symbol,Any}(k => _fcollect(v) for (k, v) in pairs(_fit_data(d)))

_emm_at_get(at, nm) = at === nothing ? nothing :
    at isa NamedTuple ? (haskey(at, Symbol(nm)) ? at[Symbol(nm)] : nothing) :
    at isa AbstractDict ? (haskey(at, nm) ? at[nm] : haskey(at, Symbol(nm)) ? at[Symbol(nm)] : nothing) :
    (i = findfirst(p -> String(p.first) == nm, collect(at)); i === nothing ? nothing : collect(at)[i].second)

function _emm_reduce(cov_reduce, nm, vals)
    f = cov_reduce
    if f isa NamedTuple || f isa AbstractDict
        f = _emm_at_get(f, nm)
        f === nothing && (f = true)
    end
    f === true && return Any[sum(vals) / length(vals)]
    f === false && return Any[z for z in sort(unique(vals))]
    r = f(vals)
    return r isa Union{AbstractVector,Tuple} ? Any[Float64(z) for z in r] : Any[Float64(r)]
end

function _emm_refgrid(formula::String, cols, coefnames; at=nothing, cov_reduce=true, cov_keep=2)
    occursin(r"(^|[^\w.])poly\s*\(", formula) && throw(NotImplementedInPort("emmprep(): formulas with poly() are not supported."))
    occursin(r"(^|[^\w.])(as\.)?factor\s*\([^()]*,", formula) &&
        throw(NotImplementedInPort("emmprep(): factor() with further arguments (levels, labels, exclude, ordered) in the model formula is not supported."))
    vars = _emm_vars(formula, cols)
    dat = Pair{String,Vector{Any}}[v => _emm_col(cols[Symbol(v)]) for v in vars]
    # the model frame: rows with a missing value in a variable of the formula are dropped (R: na.omit)
    if !isempty(dat)
        keep = [!any(ismissing(p.second[i]) for p in dat) for i in eachindex(dat[1].second)]
        dat = Pair{String,Vector{Any}}[p.first => p.second[keep] for p in dat]
    end
    coerced = Set(String(m.captures[1]) for m in eachmatch(r"(?:as\.)?factor\(\s*([A-Za-z.][A-Za-z0-9._]*)\s*\)", formula))
    decl = Dict(v => _f_levels(cols[Symbol(v)]) for v in vars)    # declared factor levels
    levels = Pair{String,Vector{Any}}[]
    for (nm, v) in dat
        a = _emm_at_get(at, nm)
        if a !== nothing
            lv = a isa Union{AbstractVector,Tuple} ? collect(a) : [a]
            num = !isempty(v) && v[1] isa Float64
            push!(levels, nm => Any[num ? Float64(z) : (v[1] isa Bool ? z : string(z)) for z in lv])
        elseif isempty(v)
            push!(levels, nm => Any[])
        elseif v[1] isa Bool
            push!(levels, nm => Any[z for z in sort(unique(v))])
        elseif v[1] isa Float64
            u = sort(unique(Float64.(v)))
            if nm in coerced || length(u) <= cov_keep
                push!(levels, nm => Any[z for z in u])
            else
                push!(levels, nm => _emm_reduce(cov_reduce, nm, Float64.(v)))
            end
        elseif decl[nm] !== nothing
            push!(levels, nm => Any[z for z in decl[nm][1] if z in v])
        else
            push!(levels, nm => Any[z for z in sort(unique(String.(v)); lt=_rcoll_lt)])
        end
    end
    # expand.grid(): the first predictor varies fastest
    n = prod(Int[length(p.second) for p in levels]; init=1)
    grid = Pair{String,Vector{Any}}[]
    rep = 1
    for (nm, lv) in levels
        L = length(lv)
        push!(grid, nm => Any[lv[(div(i - 1, rep) % L) + 1] for i in 1:n])
        rep *= L
    end
    # model matrix of the grid: the grid rows are placed in front of the data rows, so that every factor is coded with
    # the levels of the data (as R does through the contrasts and xlev kept by qdrg)
    if isempty(levels)
        X = ones(n, 1); nms = ["intrcpt"]
    else
        aug = Dict{Symbol,Any}()
        for (j, (nm, v)) in enumerate(dat)
            g = grid[j].second
            aug[Symbol(nm)] = decl[nm] !== nothing ? _LevelCol(vcat(g, v), decl[nm]...) : v[1] isa Bool ? Bool[vcat(g, v)...] : v[1] isa Float64 ? Float64[vcat(g, v)...] : String[vcat(g, v)...]
        end
        M, nms, _ = _formula_matrix(formula, aug)
        X = M[1:n, :]
    end
    size(X, 2) == length(coefnames) ||
        throw(ErrorException("Non-conformable elements in reference grid: the model matrix of the grid has $(size(X, 2)) columns ($(join(nms, ", "))), the model has $(length(coefnames)) coefficients."))
    if isempty(levels)                              # R (ref_grid): a model without predictors gets a dummy variable "1"
        levels = Pair{String,Vector{Any}}["1" => Any[1.0]]
        grid = Pair{String,Vector{Any}}["1" => Any[1.0]]
    end
    return levels, grid, Matrix{Float64}(X)
end

# ---------------------------------------------------------------- emmprep

"""
    emmprep(x; verbose=false, data, df, sigma, tran, at, cov_reduce=true, cov_keep=2) -> EmmGrid

R's `emmprep()` for `rma.uni`, `rma.ls`, `rma.mv`, `rma.glmm`, `rma.mh`, `rma.peto` and `selmodel` fits: the reference grid that R builds with
`emmeans::qdrg()` from the model formula, the data of the fit (rows of `subset` and without missing values; `data`
replaces them), the coefficients and their var-cov matrix, the degrees of freedom (`Inf` for `test = "z"`, else the
smallest `ddf`), `sigma = sqrt(tau2)` and the transformation implied by the measure. `at` (a NamedTuple, Dict or
pairs), `cov_reduce` (`true`: the mean; `false`: all distinct values; a function; or a NamedTuple / Dict of
functions by name) and `cov_keep` are the arguments of emmeans' `ref_grid()` that R passes on through `...`.
`verbose=true` prints R's messages. Use [`emmeans`](@ref) on the result.

```julia
res = rma(dat.yi, dat.vi; mods="~ alloc", data=dat, measure="RR")
emmeans(emmprep(res), "~ alloc"; type="response")
```
"""
function emmprep(x::Union{RmaUni,RmaLs,RmaMv,RmaGlmm,RmaUniSelmodel,RmaMh,RmaPeto}; verbose::Bool=false, data=nothing, df=nothing, sigma=nothing, tran=nothing, at=nothing,
                 cov_reduce=true, cov_keep::Integer=2)
    hasproperty(x, :coef_na) && any(x.coef_na) &&
        throw(ErrorException("Cannot use function when some redundant predictors were dropped from the model."))
    f = try
        formula_rma(x)
    catch e
        e isa NotImplementedInPort || rethrow()
        nothing
    end
    (f === nothing && x.int_only) && (f = "~1")
    f === nothing && throw(ErrorException("Cannot use function when model was fitted without a formula specification."))
    f = String(f)
    rhs = String(strip(split(deparse_formula(f), '~'; limit=2)[2]))
    sp = _util_space()
    if verbose
        sp && println()
        println("Extracted formula:  ~ ", rhs, " ")
    end
    cols = data === nothing ? _emm_fit_data(x) : _emm_user_data(data)
    a = emmprep_args(x; df=df, sigma=sigma, tran=nothing)
    a.bhat isa Number && (a = merge(a, (bhat=[Float64(a.bhat)],)))        # rma.mh, rma.peto: R's coef is a vector of length 1
    if verbose
        isfinite(a.df) && println("Degrees of freedom: ", _util_cat(round(a.df; digits=2)), " ")
        s0 = sigma !== nothing ? Float64(sigma) : (x isa RmaLs || x isa RmaMv) ? NaN : sqrt(x.tau2)
        (!isnan(s0) && !(x.method in ("FE", "EE", "CE"))) && println("Value of tau^2:     ", _util_cat(round(s0^2; digits=4)), " ")
    end
    levels, grid, X = _emm_refgrid("~" * rhs, cols, a.names; at=at, cov_reduce=cov_reduce, cov_keep=Int(cov_keep))
    tr = tran === nothing ? a.tran : String(tran)
    if verbose
        if tran === nothing
            tr === nothing || println("Transformation:     ", tr)      # R: cat("Transformation:     log\n")
        else
            println("Transformation:     ", tr, " ")                    # R: cat("Transformation:    ", ddd$tran, "\n")
        end
        sp && println()
    end
    r2 = tran === nothing && x.measure in ("ZR2", "ZR2F")
    # R: do.call(emmeans::qdrg, c(list(formula = formula, data = dat, coef = b, vcov = vb, df = ddf, sigma = sigma), ddd))
    extra = Pair{Symbol,Any}[]
    tran === nothing || push!(extra, :tran => tran)
    at === nothing || push!(extra, :at => at)
    cov_reduce === true || push!(extra, :cov_reduce => cov_reduce)
    cov_keep == 2 || push!(extra, :cov_keep => cov_keep)
    call = (; formula=f, data=cols, coef=a.bhat, vcov=a.V, df=a.df, sigma=a.sigma, extra...)
    # R (qdrg): update.formula(formula, response ~ .) stores the expanded form, e.g. "~a * b" -> "~a + b + a:b"
    bh, Vg = a.bhat, a.V
    if x isa Union{RmaMh,RmaPeto}
        # R: rma.mh and rma.peto have no coefficient names, so the name handed to qdrg is NA and no coefficient matches the
        # "(Intercept)" column of the grid: the grid has bhat NA and a 0 x 0 var-cov matrix (emmeans() then gives 0 and SE 0).
        # `names` keeps "(Intercept)": R's NA name is an R fault that the port does not copy.
        bh = [NaN]; Vg = zeros(0, 0)
    end
    return EmmGrid(update_formula(f, "~ ."), bh, Vg, a.names, a.df, a.sigma, tr, r2, levels, grid, X, call)
end

# R: .chkclass(class(x), must = "rma")
emmprep(x; kwargs...) = throw(ArgumentError("Argument 'x' must be an object of class \"rma\"."))

# ---------------------------------------------------------------- emmeans

# (linkinv, mu.eta) of the transformation, or nothing when summary(type = "response") does not back-transform
function _emm_link(g::EmmGrid)
    t = g.tran
    t === nothing && return nothing
    if t == "identity"; return (identity, e -> 1.0)
    elseif t == "log"; return (exp, exp)
    elseif t == "logit"; return (e -> 1 / (1 + exp(-e)), e -> (p = 1 / (1 + exp(-e)); p * (1 - p)))
    elseif t == "probit"; return (e -> cdf(Normal(), e), e -> pdf(Normal(), e))
    elseif t == "sqrt"; return (e -> e^2, e -> 2 * e)
    elseif t == "r-to-z"                                        # R (emmprep): transf.ztor / transf.ztor2 and their derivatives
        return g.tran_r2 ? (e -> tanh(e)^2, e -> 2 * sinh(e) / cosh(e)^3) : (tanh, e -> 1 / cosh(e)^2)
    elseif t == "ahw"; return (e -> 1 - (1 - e)^3, e -> 3 * (1 - e)^2)
    elseif t == "abt"; return (e -> 1 - exp(-e), e -> 1 / (1 - e))  # R's own mu.eta for "abt" (emmprep.r)
    elseif t == "asin.sqrt"; return nothing                     # R: summary(type = "response") leaves these results as they are
    end
    throw(NotImplementedInPort("emmeans(): the transformation '$t' is not supported with type = \"response\" (supported: identity, log, logit, probit, sqrt and those set by emmprep())."))
end

function _emm_specs(specs)
    specs isa Symbol && return [String(specs)], String[]
    if specs isa Union{AbstractVector,Tuple}
        return String[String(s) for s in specs], String[]
    end
    s = String(strip(String(specs)))
    startswith(s, "~") && (s = String(strip(s[2:end])))
    parts = split(s, '|'; limit=2)
    ids(t) = String[m.match for m in eachmatch(r"[A-Za-z.][A-Za-z0-9._]*", String(t))]
    return ids(parts[1]), (length(parts) == 2 ? ids(parts[2]) : String[])
end

# R: the arguments that emmeans() / summary() act on: formals before `...` (matched partially), then emmeans' option names
const _EMM_FORMALS = ("object", "specs", "by", "fac.reduce", "contr", "options", "weights", "offset")
const _EMM_OPTIONS = ("adjust", "alpha", "avgd.over", "bias.adjust", "by.vars", "calc", "cross.adjust", "delta", "df",
    "initMesg", "estName", "estType", "famSize", "frequentist", "infer", "inv.lbl", "level", "methDesc", "nesting", "null",
    "predict.type", "pri.vars", "side", "sigma", "tran", "tran.mult", "tran.offset", "tran2", "type", "is.new.rg", "submodel")
const _EMM_NOEFFECT = ("alpha", "famSize", "methDesc", "is.new.rg", "submodel")    # option names that leave R's result as it is

_emm_pmatch(nm, tab) = nm in tab ? nm : (h = filter(t -> startswith(t, nm), collect(tab)); length(h) == 1 ? h[1] : nothing)

# R's full name for a keyword, or nothing
function _emm_name(k::Symbol)
    nm = replace(String(k), "_" => ".")             # bias_adjust stands for R's bias.adjust
    return something(_emm_pmatch(nm, _EMM_FORMALS), _emm_pmatch(nm, _EMM_OPTIONS), Some(nothing))
end

# an extra keyword of emmeans(): warn where R ignores it, stop where R would use it
function _emm_extra(k::Symbol, v)
    full = _emm_name(k)
    if full === nothing || full in _EMM_NOEFFECT
        @warn "emmeans(): argument '$k' ignored (R's emmeans() on a finished reference grid ignores it too)."
        return nothing
    end
    v === nothing && full != "contr" && return nothing                                   # R: NULL is the default
    full == "weights" && v isa AbstractString && !isempty(v) && startswith("equal", v) && return nothing
    throw(NotImplementedInPort("emmeans(): the argument '$k'" * (full == String(k) ? "" : " (R: '$full')") * " is not implemented in this port."))
end

"""
    emmeans(g::EmmGrid, specs="~1"; by=nothing, type="link", level=0.95) -> EmmSummary

Estimated marginal means of the reference grid `g` (R: `summary(emmeans(g, specs), type=, level=)`). `specs` is a
formula text (`"~ alloc"`, `"~ alloc | ablat"`, `"~ a * b"`, `"~1"`), a name, or a vector of names; variables after
`|` (or in `by`) come after the others. The mean of a cell is the equally weighted average over the levels of the
predictors not named. Columns: the variables, `emmean` (or `response` with `type="response"` and a transformation),
`SE`, `df`, and `lower.CL`/`upper.CL` (finite df) or `asymp.LCL`/`asymp.UCL`. With `type="response"` the estimate and
the bounds are back-transformed and SE is multiplied by the derivative of the inverse transformation. Keywords that
R ignores (such as `at`: the grid is fixed by `emmprep(x; at=...)`) are ignored with a warning; R arguments that this
port does not implement (such as `weights` other than `"equal"`, `adjust`, `df`) raise `NotImplementedInPort`.
"""
function emmeans(g::EmmGrid, specs="~1"; by=nothing, type::AbstractString="link", level::Real=0.95, kwargs...)
    for (i, (k, v)) in enumerate(kwargs)
        full = _emm_name(k)
        nm = String(k)
        # R: o= abbreviates both 'options' and 'offset'
        full === nothing && count(startswith(nm), _EMM_FORMALS[3:end]) > 1 &&
            throw(ErrorException("argument $(i + 2) matches multiple formal arguments"))
        if full in ("by", "type", "level")          # abbreviations (b=, typ=, lev=), as R accepts them
            v === nothing && continue
            full == "by" ? (by = v) : full == "type" ? (type = v) : (level = v)
        else
            _emm_extra(k, v)
        end
    end
    facs, byv = _emm_specs(specs)
    by === nothing || append!(byv, by isa Union{AbstractVector,Tuple} ? String.(collect(by)) : [String(by)])
    vars = unique(vcat(facs, byv))                  # R: a variable named twice (~ g:alloc + alloc) is used once, in order of first appearance
    vars == ["1"] && empty!(vars)                   # R: specs "1" is the overall mean
    gn = String[p.first for p in g.levels]
    for v in vars
        v in gn || throw(ArgumentError("No variable named $v in the reference grid"))
    end
    lv = [g.levels[findfirst(==(v), gn)].second for v in vars]
    gc = [g.grid[findfirst(==(v), gn)].second for v in vars]
    n = prod(Int[length(l) for l in lv]; init=1)
    ng = size(g.linfct, 1)
    L = Matrix{Float64}(undef, n, size(g.linfct, 2))
    cols = [Vector{Any}(undef, n) for _ in vars]
    for i in 1:n
        rep = 1; keep = trues(ng)
        for j in eachindex(vars)
            z = lv[j][(div(i - 1, rep) % length(lv[j])) + 1]
            rep *= length(lv[j])
            cols[j][i] = z
            keep .&= [isequal(gc[j][r], z) for r in 1:ng]
        end
        L[i, :] = vec(sum(g.linfct[keep, :]; dims=1)) ./ count(keep)
    end
    # R (emmeans): only the coefficients that are not NA are used; g.V is then the var-cov matrix of those (R: 0 x 0 when none is left)
    act = findall(!isnan, g.bhat)
    Lw = L[:, act]
    Vw = size(g.V, 1) == length(g.bhat) ? g.V[act, act] : g.V
    est = Lw * g.bhat[act]
    se = Float64[sqrt(max(0.0, dot(Lw[i, :], Vw * Lw[i, :]))) for i in 1:n]
    q = isfinite(g.df) ? quantile(TDist(g.df), 1 - (1 - level) / 2) : quantile(Normal(), 1 - (1 - level) / 2)
    lo = est .- q .* se; hi = est .+ q .* se
    label = "emmean"
    typ = [t for t in ("link", "response", "lp", "linear.predictor", "mu", "unlink") if startswith(t, type)]
    isempty(typ) && throw(ArgumentError("'arg' should be one of “link”, “response”, “mu”, “unlink”, “lp”, “linear.predictor”"))
    if typ[1] in ("response", "mu", "unlink")
        lk = _emm_link(g)
        if lk !== nothing
            inv, mu = lk
            se = Float64[abs(mu(est[i])) * se[i] for i in 1:n]
            lo = Float64[inv(z) for z in lo]; hi = Float64[inv(z) for z in hi]; est = Float64[inv(z) for z in est]
            label = "response"
        end
    end
    names = String[]; out = Vector[]
    if isempty(vars)
        push!(names, "1"); push!(out, fill("overall", n))
    else
        for j in eachindex(vars)
            push!(names, vars[j]); push!(out, [z for z in cols[j]])
        end
    end
    cl = isfinite(g.df) ? ("lower.CL", "upper.CL") : ("asymp.LCL", "asymp.UCL")
    append!(names, [label, "SE", "df", cl[1], cl[2]])
    append!(out, Vector[est, se, fill(g.df, n), lo, hi])
    return EmmSummary(names, out)
end
