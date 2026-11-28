# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W6: utilities. getmfopt() / setmfopt() (the "metafor" option list), the argument checks of reporter(), and the
# deterministic inputs that emmprep() hands to emmeans::qdrg(). Ported from metafor R/mfopt.r, R/reporter.rma.uni.r and
# R/emmprep.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# Included INSIDE the Metafor module. Not ported: see PROVENANCE-W6-julia.md (rendering of the report, the
# emmeans reference grid, metafor.news(), deltamethod()).

# ---------------------------------------------------------------- options: R's options("metafor")

# the option list as an ordered vector of name => value; `nothing` = option not set (R: NULL); any other value
# (R: options(metafor = 5)) is a non-list option state
const _MFOPT = Ref{Any}(nothing)

"""
    getmfopt(name=nothing; default=nothing)

Value of the option `name` of the metafor option list (R: `getmfopt(name, default)`); without `name` the whole list
(a `Vector{Pair{String,Any}}`). Returns `default` when the option (or the list) is not set.
"""
function getmfopt(name=nothing; default=nothing)
    opt = _MFOPT[]
    if name !== nothing
        if opt isa AbstractVector
            i = findlast(p -> p.first == String(name), opt)
            opt = i === nothing ? nothing : opt[i].second
        else
            opt = nothing
        end
    end
    return opt === nothing ? default : opt
end

_w6_isnumvec(x) = x isa Real && !(x isa Bool) || (x isa AbstractVector && all(v -> v isa Real && !(v isa Bool), x)) ||
                  (x isa NamedTuple && all(v -> v isa Real && !(v isa Bool), values(x))) ||
                  (x isa AbstractDict && all(v -> v isa Real && !(v isa Bool), values(x)))

"""
    setmfopt(; space, digits, style, theme, fg, bg, kwargs...)

Set options of the metafor option list (R: `setmfopt()`); `nothing` removes an option. The checks and their error messages
are R's; as in R the list is only changed when all new options are valid. `reset_mfopt()` removes the whole list.
"""
function setmfopt(; kwargs...)
    opts = _MFOPT[]
    if opts === nothing
        _MFOPT[] = Pair{String,Any}["space" => true]
        opts = _MFOPT[]
    end
    isempty(kwargs) && return nothing
    # R: with a non-list option state `mfopts[[opt]] <- ...` fails (reproduced; the state is left as R leaves it)
    opts isa AbstractVector || throw(ErrorException("subscript out of bounds"))
    new = Pair{String,Any}[p.first => p.second for p in opts]
    _MFOPT[] === opts || nothing
    for (k, v) in kwargs
        opt = String(k)
        if opt == "space" && v !== nothing && !(v isa Bool || ismissing(v))
            throw(ErrorException("'space' must be a logical."))
        end
        if opt == "digits" && v !== nothing && !_w6_isnumvec(v)
            throw(ErrorException("'digits' must be a numeric vector."))
        end
        if opt == "style" && v !== nothing && !(v isa Bool) && !(v isa NamedTuple || v isa AbstractDict || v isa AbstractVector{<:Pair})
            throw(ErrorException("'style' must be a list."))
        end
        if opt == "theme" && v !== nothing
            v isa AbstractVector && length(v) > 1 && throw(ErrorException("'length = $(length(v))' in coercion to 'logical(1)'"))
            ok = v isa AbstractString && String(v) in ("default", "light", "dark", "auto", "custom", "default2", "light2", "dark2", "auto2", "custom2")
            ok || throw(ErrorException("'theme' must be either 'default(2)', 'light(2)', 'dark(2)', 'auto(2)', or 'custom(2)'."))
        end
        if opt in ("fg", "bg") && v !== nothing && !(v isa AbstractString)
            throw(ErrorException("'$opt' must be a character string."))
        end
        i = findfirst(p -> p.first == opt, new)
        if v === nothing
            i === nothing || deleteat!(new, i)
        elseif i === nothing
            push!(new, opt => v)
        else
            new[i] = opt => v
        end
    end
    _MFOPT[] = new
    return nothing
end

"R: `options(metafor = NULL)`; `set_mfopt_raw(x)` sets a non-list option state (R: `options(metafor = 5)`)."
reset_mfopt() = (_MFOPT[] = nothing; nothing)
"""
    set_mfopt_raw(x)

Set the stored metafor option state to `x` exactly as given, even when it is not a list of named options
(R: `options(metafor = 5)`). Used to test how `getmfopt` and `setmfopt` cope with a damaged option value. Returns `nothing`.
To clear the options use `reset_mfopt()`.

# Arguments
- `x`: any value; it replaces the whole option state.

# Example
```julia
set_mfopt_raw(5)     # the option state is now the number 5, not a list
reset_mfopt()        # back to no options set
```
"""
set_mfopt_raw(x) = (_MFOPT[] = x; nothing)

# R: .space(): a blank line before and after the printed output unless getmfopt("space") is FALSE
_w6_space() = isequal(getmfopt("space"; default=true), false) ? false : true

# R: .get.digits(digits, xdigits, dmiss): the digits used by print/summary: the object's digits, overridden by the
# metafor option `digits`, overridden by the `digits` argument (when supplied)
function _w6_getdigits(xdigits, digits=nothing)
    names_ = (:est, :se, :test, :pval, :ci, :var, :sevar, :fit, :het)
    res = Dict{Symbol,Float64}()
    if xdigits isa Real
        foreach(n -> res[n] = Float64(xdigits), names_)
    else
        for n in names_
            res[n] = haskey(xdigits, n) ? Float64(xdigits[n]) : 4.0
        end
    end
    function merge_named!(d)
        nms = String.(collect(names_))
        for (k, v) in pairs(d)
            pos = _w6_pmatch([String(k)], nms)
            pos[1] > 0 && (res[names_[pos[1]]] = Float64(v))
        end
    end
    od = getmfopt("digits")
    if od !== nothing
        if od isa Real || (od isa AbstractVector && length(od) == 1)
            v = od isa Real ? Float64(od) : Float64(od[1])
            foreach(n -> res[n] = v, names_)
        elseif od isa NamedTuple || od isa AbstractDict
            merge_named!(od)
        end
    end
    if digits !== nothing
        if digits isa Real
            foreach(n -> res[n] = Float64(digits), names_)
        else
            merge_named!(digits)
        end
    end
    res[:pval] <= 1 && (res[:pval] = 2.0)
    return NamedTuple{names_}(Tuple(Int(res[n]) for n in names_))
end

# ---------------------------------------------------------------- reporter(): the checks (not the rendering)

"""
    reporter(x::RmaUni; dir, filename, format="html_document", open=true, digits, forest, funnel, footnotes=false, verbose=true)

Runs the argument and model checks of R's `reporter.rma.uni()` with R's error messages (model class, `test`, `weighted`,
custom weights, moderators, `k = 1`, `format`, `dir`, `filename`, `forest`, `funnel`). The report itself (a generated R
Markdown file rendered with rmarkdown/pandoc, with plots from forest()/funnel()) is not ported: after the checks a
`NotImplementedInPort` is raised. `reporter(x)` for an `rma.glmm` object, or for anything that is not an `rma.uni`
object, raises R's "no applicable method" error.
"""
function reporter(x; dir=nothing, filename=nothing, format="html_document", open::Bool=true, digits=nothing, forest=nothing,
                  funnel=nothing, footnotes::Bool=false, verbose::Bool=true, kwargs...)
    if x isa RmaGlmm
        _w6_noapplicable("reporter")
    elseif !(x isa RmaUni)
        cls = x isa Rma ? "c('$(x isa RmaLs ? "rma.ls" : "rma")', 'rma')" : (x isa AbstractVector{<:Integer} ? "c('integer', 'numeric')" : string(typeof(x)))
        throw(ArgumentError("no applicable method for 'reporter' applied to an object of class \"$cls\""))
    end
    x.test in ("z", "knha") || throw(ErrorException("Cannot only use reporter function when test='z' or test='knha'."))
    x.weighted || throw(ErrorException("Cannot use reporter function when 'weighted=FALSE'."))
    x.weights === nothing || throw(ErrorException("Cannot use reporter function for models with custom weights."))
    # R tests is.null(x$tau2.fix), which is never TRUE, so a model with a fixed tau^2 is NOT rejected (reproduced)
    x.int_only || throw(ErrorException("Cannot currently use reporter function for models with moderators. This will be implemented eventually."))
    x.k == 1 && throw(ErrorException("Cannot use reporter function when k = 1."))
    fmt = _w6_match_arg(format, ["html_document", "pdf_document", "word_document"])
    if dir !== nothing
        dir isa AbstractString || throw(ErrorException("Argument 'dir' must be a character string."))
        isdir(dir) || isfile(dir) || throw(ErrorException("Specified directory does not exist."))
    end
    if filename !== nothing
        filename isa AbstractString || throw(ErrorException("Argument 'filename' must be a character string."))
    end
    for (nm, v) in (("forest", forest), ("funnel", funnel))
        v === nothing && continue
        (v isa Bool || v isa AbstractString) || throw(ErrorException("Argument '$nm' must be a character string."))
    end
    throw(NotImplementedInPort("reporter(): the checks passed, but generating and rendering the R Markdown report (rmarkdown, pandoc, forest/funnel plots) is not ported."))
end

# ---------------------------------------------------------------- emmprep(): inputs of emmeans::qdrg()

const _W6_LOG_MEASURES = ("RR", "OR", "MPORM", "PETO", "MPRR", "MPOR", "MPORC", "MPPETO", "IRR", "ROM", "D2OR", "D2ORL", "D2ORN", "VR", "CVR",
                          "PLN", "IRLN", "MNLN", "SDLN", "CVLN", "ROMC", "VRC", "CVRC", "REH", "HR")

"""
    emmprep_args(x::Rma; df, sigma, tran) -> NamedTuple (bhat, V, names, df, sigma, tran)

The deterministic inputs that R's `emmprep()` passes to `emmeans::qdrg()`: coefficients and their var-cov matrix with
`intrcpt` renamed to `(Intercept)`, the degrees of freedom (`Inf` for `test = "z"`, else the smallest `ddf`), `sigma = sqrt(tau2)`
(0 when NA) and the back-transformation implied by the measure (`"log"`, `"logit"`, `"probit"`, `"sqrt"`, or `nothing`).
Same errors as R (`coef.na`). The emmeans reference grid itself (emmeans(), contrast(), pairs(), joint_tests()) is not ported.
"""
function emmprep_args(x::Rma; df=nothing, sigma=nothing, tran=nothing)
    hasproperty(x, :coef_na) && any(x.coef_na) && throw(ErrorException("Cannot use function when some redundant predictors were dropped from the model."))
    nms = [replace(n, "intrcpt" => "(Intercept)") for n in x.coefnames]
    ddf = df !== nothing ? Float64(df) : (x.dfs isa Missing ? Inf : Float64(x.dfs))
    sg = sigma !== nothing ? Float64(sigma) : sqrt(x.tau2)
    isnan(sg) && (sg = 0.0)
    tr = tran
    if tr === nothing
        m = x.measure
        tr = m in _W6_LOG_MEASURES ? "log" : m == "PLO" ? "logit" : m == "PRZ" ? "probit" : m == "IRS" ? "sqrt" : nothing
    end
    return (bhat=copy(x.beta), V=copy(x.vb), names=nms, df=ddf, sigma=sg, tran=tr)
end
