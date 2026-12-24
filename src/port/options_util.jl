# SPDX-License-Identifier: GPL-2.0-only
#
# Utilities. getmfopt() / setmfopt() (the "metafor" option list), the argument checks of reporter(), and the
# deterministic inputs that emmprep() hands to emmeans::qdrg(). Translated from metafor R/mfopt.r, R/reporter.rma.uni.r and
# R/emmprep.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer, GPL-2.0-or-later.
# Included INSIDE the Metafor module. Not translated: see PROVENANCE-glmm-datasets-util.md (rendering of the report, the
# emmeans reference grid, metafor.news(), deltamethod()).

# ---------------------------------------------------------------- options: R's options("metafor")

# the option list as an ordered vector of name => value; `nothing` = option not set (R: NULL); any other value
# (R: options(metafor = 5)) is a non-list option state
# The state at load is the one R sets when the package is attached (.onAttach(): check=TRUE, silent=FALSE, space=TRUE,
# theme="default"); reset_mfopt() gives R's options(metafor = NULL).
_mfopt_defaults() = Pair{String,Any}["check" => true, "silent" => false, "space" => true, "theme" => "default"]
const _MFOPT = Ref{Any}(_mfopt_defaults())

"""
    getmfopt(name=nothing; default=nothing)

Value of the option `name` of the metafor option list (R: `getmfopt(name, default)`); without `name` the whole list
(a `Vector{Pair{String,Any}}`). Returns `default` when the option (or the list) is not set. In a new session the list
holds R's defaults: `check = true`, `silent = false`, `space = true`, `theme = "default"`.
"""
function getmfopt(name=nothing; default=nothing)
    opt = _MFOPT[]
    if name !== nothing
        if opt isa AbstractVector
            i = findlast(p -> p.first == String(name), opt)
            opt = i === nothing ? nothing : opt[i].second
        elseif opt !== nothing
            throw(ErrorException("subscript out of bounds"))   # R: opt[[x]] on a non-list option value
        end
    end
    return opt === nothing ? default : opt
end

_util_isnumvec(x) = x isa Real && !(x isa Bool) || (x isa AbstractVector && all(v -> v isa Real && !(v isa Bool), x)) ||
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
    # R: with a non-list option state setmfopt() fails, with or without arguments (the state is left as it is)
    opts isa AbstractVector || throw(ErrorException("subscript out of bounds"))
    isempty(kwargs) && return nothing
    new = Pair{String,Any}[p.first => p.second for p in opts]
    _MFOPT[] === opts || nothing
    for (k, v) in kwargs
        opt = String(k)
        if opt == "space" && v !== nothing && !(v isa Bool || ismissing(v))
            throw(ErrorException("'space' must be a logical."))
        end
        if opt == "digits" && v !== nothing && !_util_isnumvec(v)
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
_util_space() = isequal(getmfopt("space"; default=true), false) ? false : true

# R: .get.digits(digits, xdigits, dmiss): the digits used by print/summary: the object's digits, overridden by the
# metafor option `digits`, overridden by the `digits` argument (when supplied)
function _util_getdigits(xdigits, digits=nothing)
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
            pos = _glmm_pmatch([String(k)], nms)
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
    reporter(x::RmaUni; dir, filename, format="html_document", digits, forest, funnel, footnotes=false, verbose=true,
             name, call, refdir, render=false) -> path of the .rmd file

Runs the argument and model checks of R's `reporter.rma.uni()` with R's error messages (model class, `test`, `weighted`,
custom weights, moderators, `k = 1`, `format`, `dir`, `filename`, `forest`, `funnel`) and writes the R Markdown file of
the report (Methods, Results with the plot chunks, Notes, References) for an intercept-only model. The text is the same as
the file R writes, including the numbers, the Q-test, prediction interval, outlier, influence and funnel plot asymmetry
sentences. Differences: the sentence on the software used names Julia and this package; `name` is the name of the model
object for the Notes (default: none, as in `reporter(rma(yi, vi))`); `call` is the call shown in the Notes (default: the
recorded call of the fit); `refdir` is a folder with `references.bib` and `apa.csl` (from R's metafor package) to copy next
to the file. The chunks of the file are R code and load an R model object, so rendering to html, pdf or Word needs R with
the rmarkdown package and pandoc and is not done here: `render=true` raises `NotImplementedInPort`, and `open` is ignored.
`reporter(x)` for an `rma.glmm` object, or for anything that is not an `rma.uni` object, raises R's "no applicable method"
error.

- `refdir`: optional folder that holds `references.bib` and `apa.csl` (from R's metafor package); both files are copied next to the report.
- `render`: if `true`, an error is raised, because rendering needs R with the rmarkdown package and pandoc; the default `false` only writes the `.rmd` file.
"""
function reporter(x; dir=nothing, filename=nothing, format="html_document", open::Bool=true, digits=nothing, forest=nothing,
                  funnel=nothing, footnotes::Bool=false, verbose::Bool=true, name=nothing, call=nothing, refdir=nothing,
                  render::Bool=false, kwargs...)
    if x isa RmaGlmm
        _glmm_noapplicable("reporter")
    elseif !(x isa RmaUni)
        cls = _is_robust_mv(x) ? "c('robust.rma', 'rma', 'rma.mv')" : x isa RmaMv ? "c('rma.mv', 'rma')" : x isa Rma ? "c('$(x isa RmaLs ? "rma.ls" : "rma")', 'rma')" : (x isa AbstractVector{<:Integer} ? "c('integer', 'numeric')" : string(typeof(x)))
        throw(ArgumentError("no applicable method for 'reporter' applied to an object of class \"$cls\""))
    end
    x.test in ("z", "knha") || throw(ErrorException("Cannot only use reporter function when test='z' or test='knha'."))
    x.weighted || throw(ErrorException("Cannot use reporter function when 'weighted=FALSE'."))
    x.weights === nothing || throw(ErrorException("Cannot use reporter function for models with custom weights."))
    # R tests is.null(x$tau2.fix), which is never TRUE, so a model with a fixed tau^2 is NOT rejected (reproduced)
    x.int_only || throw(ErrorException("Cannot currently use reporter function for models with moderators. This will be implemented eventually."))
    x.k == 1 && throw(ErrorException("Cannot use reporter function when k = 1."))
    fmt = _glmm_match_arg(format, ["html_document", "pdf_document", "word_document"])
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
    render && throw(NotImplementedInPort("reporter(): rendering the R Markdown file needs R with the rmarkdown package, pandoc and an R model object (the file loads one), so it is not done here. Use render=false to write the .rmd file."))
    # R: .get.digits(digits, xdigits = x$digits, dmiss): one number for all, or a named list; pval <= 1 becomes 2
    dgt0 = (est=4, se=4, test=4, pval=4, ci=4, var=4, sevar=4, fit=4, het=4)
    dgt = digits === nothing ? dgt0 : digits isa Integer ? map(_ -> Int(digits), dgt0) : merge(dgt0, NamedTuple(digits))
    dgt.pval <= 1 && (dgt = merge(dgt, (pval=2,)))
    verbose && @info "\nDirectory for generating the report is: $(dir === nothing ? tempdir() : dir)\n"
    repdir = dir === nothing ? tempdir() : String(dir)
    objname = name === nothing ? "res" : String(name)
    has_name = name !== nothing
    file_rmd = filename === nothing ? "report_$(objname).rmd" : "$(filename).rmd"
    file_obj = filename === nothing ? "report_$(objname).rdata" : "$(filename).rdata"
    callstr = call !== nothing ? String(call) : (rc = rcall(x); rc === nothing ? "rma_uni()" : string(rc))
    txt = _reporter_rmd(x, joinpath(repdir, file_obj), fmt, dgt, forest, funnel, footnotes, has_name, objname, callstr)
    if refdir !== nothing
        for f in ("references.bib", "apa.csl")
            src = joinpath(String(refdir), f)
            isfile(src) || throw(ErrorException("Could not copy '$f' file to report directory."))
            cp(src, joinpath(repdir, f); force=true)
        end
    end
    verbose && @info "Creating $file_rmd file ..."
    path = joinpath(repdir, file_rmd)
    write(path, txt)
    path
end

# R: format() of a double through paste0() (15 significant digits, no trailing zeros), here for level and counts
function _rep_num(v)
    v isa Integer && return string(v)
    r = round(v; sigdigits=15)
    isinteger(r) && abs(r) < 1e15 ? string(Int(r)) : string(r)
end

# R: stats::median / IQR (type 7 quantiles) on a vector without NaN
function _rep_quantile7(v::Vector{Float64}, p::Float64)
    s = sort(v); n = length(s); h = (n - 1) * p + 1; lo = floor(Int, h); hi = ceil(Int, h)
    s[lo] + (h - lo) * (s[hi] - s[lo])
end

# R's .setlab() label (gentype 1, untransformed) for measures that the shared _setlab() does not name (it returns the
# generic 'observed outcome'); lowercase, as used by reporter().
const _REPORTER_MEASURE_LABELS = Dict{String,String}(
    "PHI" => "phi coefficient", "YUQ" => "yule's q", "YUY" => "yule's y", "RTET" => "correlation coefficient",
    "PBIT" => "standardized mean difference", "OR2D" => "standardized mean difference",
    "OR2DN" => "standardized mean difference", "OR2DL" => "standardized mean difference", "MPOR" => "log odds ratio",
    "MPRD" => "risk difference", "MPORC" => "log odds ratio", "MPPETO" => "log odds ratio",
    "IRSD" => "square root transformed incidence rate difference", "SMD1" => "standardized mean difference",
    "SMD1H" => "standardized mean difference", "RPB" => "point-biserial correlation coefficient",
    "RBIS" => "correlation coefficient", "D2OR" => "log odds ratio", "D2ORN" => "log odds ratio",
    "D2ORL" => "log odds ratio", "UCOR" => "correlation coefficient", "PCOR" => "partial correlation coefficient",
    "ZPCOR" => "fisher's z transformed partial correlation coefficient",
    "SPCOR" => "semi-partial correlation coefficient",
    "ZSPCOR" => "fisher's z transformed semi-partial correlation coefficient", "R2" => "coefficient of determination",
    "ZR2" => "z transformed coefficient of determination", "CVR" => "log coefficient of variation ratio",
    "VR" => "log variability ratio", "CVRC" => "log coefficient of variation ratio", "VRC" => "log variability ratio",
    "PR" => "proportion", "PLN" => "log proportion", "PLO" => "log odds", "PAS" => "arcsine transformed proportion",
    "PFT" => "double arcsine transformed proportion", "IR" => "incidence rate", "IRLN" => "log incidence rate",
    "IRS" => "square root transformed incidence rate", "IRFT" => "freeman-tukey transformed incidence rate",
    "MN" => "mean", "MNLN" => "log mean", "CVLN" => "log coefficient of variation", "SDLN" => "log standard deviation",
    "SMN" => "standardized mean", "ARAW" => "cronbach's alpha", "AHW" => "transformed cronbach's alpha",
    "ABT" => "transformed cronbach's alpha", "REH" => "log relative excess heterozygosity", "HR" => "log hazard ratio")

# The text of the R Markdown file written by R's reporter.rma.uni() for an intercept-only model (reporter.rma.uni.r,
# metafor 5.3-4). Differences from R: the sentence on the software used names this port, and the call is the string
# `call` (R's x$call is not recorded).
function _reporter_rmd(x::RmaUni, objpath::String, format::String, digits, forest, funnel, footnotes::Bool,
                       has_name::Bool, objname::String, callstr)
    fx(v, d) = String(fmtx(v; digits=d).values[1])
    plot_forest = true; args_forest = ""
    if forest !== nothing
        forest isa Bool ? (forest || (plot_forest = false)) : (args_forest = ", " * String(forest))
    end
    plot_funnel = true; args_funnel = ""
    if funnel !== nothing
        funnel isa Bool ? (funnel || (plot_funnel = false)) : (args_funnel = ", " * String(funnel))
    end
    num_forest = plot_forest ? 1 : nothing
    num_funnel = plot_forest ? 2 : 1
    measure = lowercase(_setlab(x.measure, nothing, nothing, 1))
    measure == "observed outcome" && haskey(_REPORTER_MEASURE_LABELS, x.measure) && (measure = _REPORTER_MEASURE_LABELS[x.measure])
    for (a, b) in ("observed outcome" => "outcome", "fisher's z" => "Fisher r-to-z", "yule" => "Yule",
                   "freeman" => "Freeman", "tukey" => "Tukey", "log ratio of means" => "response ratio")
        measure = replace(measure, a => b; count=1)       # R: sub()
    end
    meth = x.method
    model = meth in ("FE", "EE", "CE") ? meth : "RE"
    model_name = Dict("FE" => "fixed-effects", "EE" => "equal-effects", "CE" => "common-effects", "RE" => "random-effects")[model]
    tau2_methods = Dict("FE" => "", "HS" => "Hunter-Schmidt", "HSk" => "k-corrected Hunter-Schmidt", "HE" => "Hedges'",
                        "DL" => "DerSimonian-Laird", "GENQ" => "generalized Q-statistic",
                        "GENQM" => "(median-unbiased) generalized Q-statistic", "SJ" => "Sidik-Jonkman",
                        "ML" => "maximum-likelihood", "REML" => "restricted maximum-likelihood", "EB" => "empirical Bayes",
                        "PM" => "Paule-Mandel", "PMM" => "(median-unbiased) Paule-Mandel")
    tau2_method = get(tau2_methods, meth, "NA")
    refs = Dict("HS" => "[@hunter1990; @viechtbauer2005]", "HSk" => "[@brannick2019; @hunter1990; @viechtbauer2005]",
                "HE" => "[@hedges1985]", "CO" => "[@hedges1985]", "VC" => "[@hedges1985]", "DL" => "[@dersimonian1986]",
                "GENQ" => "[@dersimonian2007]", "GENQM" => "[@viechtbauer2021]", "SJ" => "[@sidik2005]", "ML" => "[@hardy1996]",
                "REML" => "[@viechtbauer2005]", "EB" => "[@morris1983]", "PM" => "[@paule1982]", "MP" => "[@paule1982]",
                "PMM" => "[@viechtbauer2021]")
    tau2_ref = get(refs, meth, nothing)
    qtest_ref = "[@cochran1954]"
    level = 100 * (1 - x.level)
    crit = -quantile(Normal(), x.level / (2 * x.k))
    infres = influence(x)
    rstud = Float64.(infres.inf.rstudent); cookd = Float64.(infres.inf.cook_d); islab = string.(_slabs(infres.inf))
    fpval(p, pd=digits.pval) = "\$p " * (p < inv(10.0^pd) ? "< " * fx(inv(10.0^pd), pd) : "= " * fx(p, pd)) * "\$"
    lv = _rep_num(x.level)

    header = "---\noutput:\n"
    format == "html_document" && (header *= "  html_document:\n    toc: true\n    toc_float:\n      collapsed: false\n")
    format == "pdf_document" && (header *= "  pdf_document:\n    toc: true\n")
    format == "word_document" && (header *= "  word_document\n")
    header *= "title: Analysis Report\ntoc-title: Table of Contents\nauthor: Generated with the reporter() Function of the metafor Package\n"
    header *= "bibliography: references.bib\ncsl: apa.csl\ndate: \"`r format(Sys.time(), '%d %B, %Y')`\"\n---\n"
    rsetup = "```{r, setup, include=FALSE}\nlibrary(metafor)\nload('" * objpath * "')\n```"

    methods = "\n## Methods\n\n"
    x.measure != "GEN" && (methods *= "The analysis was carried out using the $measure as the outcome measure. ")
    methods *= "A" * (model_name == "equal-effects" ? "n " : " ") * model_name * " model was fitted to the data. "
    if model == "RE"
        tau2_ref === nothing && throw(ErrorException("object 'tau2.ref' not found"))
        methods *= "The amount of heterogeneity (i.e., \$\\tau^2\$), was estimated using the $tau2_method estimator $tau2_ref. "
    else
        methods *= "The \$Q\$-test for heterogeneity $qtest_ref and the \$I^2\$ statistic [@higgins2002] are reported. "
    end
    if model == "RE"
        methods *= "In addition to the estimate of \$\\tau^2\$, the \$Q\$-test for heterogeneity $qtest_ref and the \$I^2\$ statistic [@higgins2002] are reported. "
        methods *= "In case any amount of heterogeneity is detected (i.e., \$\\hat{\\tau}^2 > 0\$, regardless of the results of the \$Q\$-test), a prediction interval for the true outcomes is also provided [@riley2011]. "
    end
    x.test == "knha" && (methods *= "Tests and confidence intervals were computed using the Knapp and Hartung method [@knapp2003]. ")
    methods *= "Studentized residuals and Cook's distances are used to examine whether studies may be outliers and/or influential in the context of the model [@viechtbauer2010b]. "
    methods *= "Studies with a studentized residual larger than the \$100 \\times (1 - $lv/(2 \\times k))\$th percentile of a standard normal distribution are considered potential outliers (i.e., using a Bonferroni correction with two-sided \$\\alpha = $lv\$ for \$k\$ studies included in the meta-analysis). "
    methods *= "Studies with a Cook's distance larger than the median plus six times the interquartile range of the Cook's distances are considered to be influential."
    methods *= footnotes ? "[^cook] " : " "
    methods *= "The rank correlation test [@begg1994] and the regression test [@sterne2005], using the standard error of the observed outcomes as predictor, are used to check for funnel plot asymmetry. "
    methods *= "The analysis was carried out using Julia (version $(VERSION)) and the Julia port of the **metafor** package (compatible with metafor version 5.3.4) [@viechtbauer2010a]. "

    results = "\n## Results\n\n"
    results *= "A total of \$k=$(x.k)\$ studies were included in the analysis. "
    yi = x.yi
    results *= "The observed $(measure)$(endswith(measure, "s") ? "" : "s") ranged from \$$(fx(minimum(yi), digits.est))\$ to \$$(fx(maximum(yi), digits.est))\$, "
    pospart = sum(yi .> 0) / length(yi)
    results *= "with the majority of estimates being " * (pospart > 0.50 ? "positive" : "negative") * " (" *
               string(Int(round(100 * (pospart > 0.50 ? pospart : sum(yi .< 0) / length(yi))))) * "%). "
    beta1 = x.beta[1]
    results *= "The estimated average $measure based on the $model_name model was " *
               (model in ("FE", "EE", "CE") ? "\$\\hat{\\theta} = " : "\$\\hat{\\mu} = ") * fx(beta1, digits.est) * "\$ "
    results *= "($(_rep_num(level))% CI: \$$(fx(x.ci_lb[1], digits.ci))\$ to \$$(fx(x.ci_ub[1], digits.ci))\$). "
    results *= "Therefore, the average outcome " * (x.pval[1] > 0.05 ? "did not differ" : "differed") * " significantly from zero (\$" *
               (x.test == "z" ? "z" : "t($(x.k - 1))") * " = " * fx(x.zval[1], digits.test) * "\$, " * fpval(x.pval[1]) * "). "
    if plot_forest
        results *= "A forest plot showing the observed outcomes and the estimate based on the $model_name model is shown in Figure $num_forest.\n\n"
        cap = "Forest plot showing the observed outcomes and the estimate of the $model_name model"
        if format == "pdf_document"
            results *= "```{r, forestplot, echo=FALSE, fig.align=\"center\", fig.cap=\"$cap\""
        elseif format == "html_document"
            results *= "```{r, forestplot, echo=FALSE, fig.align=\"center\", fig.cap=\"Figure $num_forest: $cap\""
        else
            results *= "```{r, forestplot, echo=FALSE, fig.cap=\"Figure $num_forest: $cap\""
        end
        results *= ", dev.args=list(pointsize=9)}\npar(family=\"mono\")\npar(mar=c(5,4,1,2))\ntmp <- metafor::forest(x, addpred=TRUE, header=TRUE$args_forest)\n```"
    end
    results *= "\n\n"
    QEp = x.QEp
    QEp > 0.10 && (results *= "According to the \$Q\$-test, there was no significant amount of heterogeneity in the true outcomes ")
    (QEp > 0.05 && QEp <= 0.10) && (results *= "The \$Q\$-test for heterogeneity was not significant, but some heterogeneity may still be present in the true outcomes ")
    QEp <= 0.05 && (results *= "According to the \$Q\$-test, the true outcomes appear to be heterogeneous ")
    results *= "(\$Q($(x.k - 1)) = $(fx(x.QE, digits.test))\$, " * fpval(QEp)
    model == "RE" && (results *= ", \$\\hat{\\tau}^2 = $(fx(x.tau2, digits.var))\$")
    results *= ", \$I^2 = $(fx(x.I2, digits.het))\$%). "
    if model == "RE" && x.tau2 > 0
        pr = predict(x)
        pilb = _pi_lb(pr)[1]; piub = _pi_ub(pr)[1]
        results *= "A $(_rep_num(level))% prediction interval for the true outcomes is given by \$$(fx(pilb, digits.ci))\$ to \$$(fx(piub, digits.ci))\$. "
        beta1 > 0 && pilb < 0 && (results *= "Hence, although the average outcome is estimated to be positive, in some studies the true outcome may in fact be negative.")
        beta1 < 0 && piub > 0 && (results *= "Hence, although the average outcome is estimated to be negative, in some studies the true outcome may in fact be positive.")
        ((beta1 > 0 && pilb > 0) || (beta1 < 0 && piub < 0)) &&
            (results *= "Hence, even though there may be some heterogeneity, the true outcomes of the studies are generally in the same direction as the estimated average outcome.")
    end
    results *= "\n\n"
    wts = weights(x)
    largeweight = wts ./ 100 .>= 3 / x.k
    slabs = string.(_slabs(x))
    if any(largeweight)
        nl = sum(largeweight)
        nl == 1 && (results *= "One study ($(slabs[largeweight][1])) had a relatively large weight ")
        nl == 2 && (results *= "Two studies ($(join(slabs[largeweight], "; "))) had relatively large weights ")
        nl >= 3 && (results *= "Several studies ($(join(slabs[largeweight], "; "))) had relatively large weights ")
        results *= "compared to the rest of the studies (i.e., \$\\mbox{weight} \\ge 3/k\$, so a weight at least 3 times as large as having equal weights across studies). "
    end
    abszi = abs.(rstud)
    results *= "An examination of the studentized residuals revealed that "
    out = [!isnan(a) && a >= crit for a in abszi]
    nout = sum(out)
    crits = fx(crit, digits.test)
    if all(a -> isnan(a) || a < crit, abszi)
        results *= "none of the studies had a value larger than \$\\pm $crits\$ and hence there was no indication of outliers "
    end
    nout == 1 && (results *= "one study ($(islab[out][1])) had a value larger than \$\\pm $crits\$ and may be a potential outlier ")
    nout == 2 && (results *= "two studies ($(join(islab[out], "; "))) had values larger than \$\\pm $crits\$ and may be potential outliers ")
    nout >= 3 && (results *= "several studies ($(join(islab[out], "; "))) had values larger than \$\\pm $crits\$ and may be potential outliers ")
    results *= "in the context of this model. "
    cc = filter(!isnan, cookd)
    thr = _rep_quantile7(cc, 0.5) + 6 * (_rep_quantile7(cc, 0.75) - _rep_quantile7(cc, 0.25))
    infl = [!isnan(c) && c > thr for c in cookd]
    ninfl = sum(infl)
    results *= "According to the Cook's distances, "
    all(c -> isnan(c) || !(c > thr), cookd) && (results *= "none of the studies ")
    inflsl = islab[infl .& .!isnan.(abszi)]
    ninfl == 1 && (results *= "one study ($(inflsl[1])) ")
    ninfl == 2 && (results *= "two studies ($(join(inflsl, "; "))) ")
    ninfl >= 3 && (results *= "several studies ($(join(inflsl, "; "))) ")
    results *= "could be considered to be overly influential."
    results *= "\n\n"
    rk = with_logger(NullLogger()) do; ranktest(x); end
    rg = regtest(x)
    pr_ = rk.pval; pg_ = rg.pval
    plot_funnel && (results *= "A funnel plot of the estimates is shown in Figure $num_funnel. ")
    if pr_ > 0.05 && pg_ > 0.05
        results *= "Neither the rank correlation nor the regression test indicated any funnel plot asymmetry "
        results *= "(" * fpval(pr_) * " and " * fpval(pg_) * ", respectively). "
    end
    if pr_ <= 0.05 && pg_ <= 0.05
        results *= "Both the rank correlation and the regression test indicated potential funnel plot asymmetry "
        results *= "(" * fpval(pr_) * " and " * fpval(pg_) * ", respectively). "
    end
    (pr_ > 0.05 && pg_ <= 0.05) && (results *= "The regression test indicated funnel plot asymmetry (" * fpval(pg_) * ") but not the rank correlation test (" * fpval(pr_) * "). ")
    (pr_ <= 0.05 && pg_ > 0.05) && (results *= "The rank correlation test indicated funnel plot asymmetry (\$" * fpval(pr_) * ") but not the regression test (" * fpval(pg_) * "). ")
    if plot_funnel
        fcap = "Funnel plot"
        if format == "pdf_document"
            results *= "\n\n```{r, funnelplot, echo=FALSE, fig.align=\"center\", fig.cap=\"Funnel plot\", dev.args=list(pointsize=9)}\npar(mar=c(5,4,2,2))\nmetafor::funnel(x$args_funnel)\n```"
        elseif format == "html_document"
            results *= "\n\n```{r, funnelplot, echo=FALSE, fig.align=\"center\", fig.cap=\"Figure $num_funnel: Funnel plot\", dev.args=list(pointsize=9)}\npar(mar=c(5,4,2,2))\nmetafor::funnel(x$args_funnel)\n```"
        else
            results *= "\n\n```{r, funnelplot, echo=FALSE, fig.cap=\"Figure $num_funnel: Funnel plot\", dev.args=list(pointsize=9)}\npar(mar=c(5,4,2,2))\nmetafor::funnel(x$args_funnel)\n```"
        end
    end

    notes = "\n## Notes\n\n"
    notes *= "This analysis report was dynamically generated " * (has_name ? "for model object '`$objname`'" : "") * " with the `reporter()` function of the **metafor** package. "
    notes *= "The model call that was used to fit the model was '`$(callstr)`'. "
    notes *= "This report provides an illustration of how the results of the model can be reported, but is not a substitute for a careful examination of the results."
    references = "\n## References\n"
    out_ = header * "\n" * rsetup * "\n" * methods * "\n" * results * "\n" * notes * "\n" * references * "\n"
    footnotes && (out_ *= "[^cook]: This is a somewhat arbitrary rule, but tends to detect 'spikes' in a plot of the Cook's distances fairly accurately. A better rule may be implemented in the future.\n")
    out_
end

# ---------------------------------------------------------------- emmprep(): inputs of emmeans::qdrg()

const _UTIL_LOG_MEASURES = ("RR", "OR", "MPORM", "PETO", "MPRR", "MPOR", "MPORC", "MPPETO", "IRR", "ROM", "D2OR", "D2ORL", "D2ORN", "VR", "CVR",
                          "PLN", "IRLN", "MNLN", "SDLN", "CVLN", "ROMC", "VRC", "CVRC", "REH", "HR")

"""
    emmprep_args(x::Rma; df, sigma, tran) -> NamedTuple (bhat, V, names, df, sigma, tran)

The deterministic inputs that R's `emmprep()` passes to `emmeans::qdrg()`: coefficients and their var-cov matrix with
`intrcpt` renamed to `(Intercept)`, the degrees of freedom (`Inf` for `test = "z"`, else the smallest `ddf`), `sigma = sqrt(tau2)`
(0 when NA) and the back-transformation implied by the measure (`"log"`, `"logit"`, `"probit"`, `"sqrt"`, or `nothing`).
Same errors as R (`coef.na`). The estimated marginal means are given by `emmeans(emmprep(x), spec)`; contrast(), pairs() and
joint_tests() of the emmeans package are not translated.
"""
function emmprep_args(x::Rma; df=nothing, sigma=nothing, tran=nothing)
    hasproperty(x, :coef_na) && any(x.coef_na) && throw(ErrorException("Cannot use function when some redundant predictors were dropped from the model."))
    # R: emmprep() stops for a fit without a model formula (e.g. mods given as a matrix), unless the model is intercept-only
    f = try
        formula_rma(x)
    catch e
        e isa NotImplementedInPort || rethrow()
        nothing
    end
    (f === nothing && x.int_only) && (f = "~1")
    f === nothing && throw(ErrorException("Cannot use function when model was fitted without a formula specification."))
    nms = [replace(n, "intrcpt" => "(Intercept)") for n in x.coefnames]
    ddf = df !== nothing ? Float64(df) : _util_emm_ddf(x)
    # R: sigma = sqrt(tau2), except for rma.ls and rma.mv models (NA, then 0)
    sg = sigma !== nothing ? Float64(sigma) : (x isa RmaLs || x isa RmaMv) ? NaN : sqrt(x.tau2)
    isnan(sg) && (sg = 0.0)
    tr = tran
    if tr === nothing
        m = x.measure
        tr = m in _UTIL_LOG_MEASURES ? "log" : m == "PLO" ? "logit" : m == "PRZ" ? "probit" : m == "PAS" ? "asin.sqrt" :
             m == "IRS" ? "sqrt" : m in ("ZPHI", "ZTET", "ZPB", "ZBIS", "ZCOR", "ZPCOR", "ZSPCOR", "ZR2", "ZR2F") ? "r-to-z" :
             m == "AHW" ? "ahw" : m == "ABT" ? "abt" : nothing
    end
    return (bhat=copy(x.beta), V=copy(x.vb), names=nms, df=ddf, sigma=sg, tran=tr)
end

# R: if (is.na(x$ddf[1])) Inf else min(x$ddf)
function _util_emm_ddf(x)
    d = x isa RmaMv ? x.ddf : x.dfs
    v = d isa Missing ? [NaN] : d isa Number ? [Float64(d)] : d isa AbstractVector ? Float64[ismissing(z) ? NaN : z for z in d] : [NaN]
    return (isempty(v) || isnan(v[1])) ? Inf : minimum(v)
end

# R: cat() of a number (up to 7 significant digits)
_util_cat(v::Real) = isinf(v) ? (v > 0 ? "Inf" : "-Inf") : isinteger(v) && abs(v) < 1e15 ? string(Int(v)) : Printf.@sprintf("%.7g", v)

"""
    emmprep(x; verbose=false, df, sigma, tran) -> NamedTuple (formula, bhat, V, names, df, sigma, tran)

R's `emmprep()` for `rma.uni`, `rma.ls` and `rma.mv` fits: checks the model as R does (no redundant predictors, a
model formula, which the fit records from its call; `~1` for intercept-only models) and collects what R passes to
`emmeans::qdrg()`: the formula, the coefficients and their var-cov matrix with `intrcpt` renamed to `(Intercept)`, the
degrees of freedom, `sigma` and the back-transformation implied by the measure. `verbose=true` prints R's messages.
The `emmGrid` object itself belongs to the emmeans package and is not built.
"""
function emmprep(x::Rma; verbose::Bool=false, data=nothing, df=nothing, sigma=nothing, tran=nothing, kwargs...)
    hasproperty(x, :coef_na) && any(x.coef_na) && throw(ErrorException("Cannot use function when some redundant predictors were dropped from the model."))
    f = try
        formula_rma(x)
    catch e
        e isa NotImplementedInPort || rethrow()
        nothing
    end
    (f === nothing && x.int_only) && (f = "~1")
    f === nothing && throw(ErrorException("Cannot use function when model was fitted without a formula specification."))
    a = emmprep_args(x; df=df, sigma=sigma, tran=tran)
    if verbose
        println()
        println("Extracted formula:  ~ ", strip(split(deparse_formula(f), '~'; limit=2)[2]), " ")
        isfinite(a.df) && println("Degrees of freedom: ", _util_cat(round(a.df; digits=2)), " ")
        s0 = sigma !== nothing ? Float64(sigma) : (x isa RmaLs || x isa RmaMv) ? NaN : sqrt(x.tau2)
        (!isnan(s0) && !(x.method in ("FE", "EE", "CE"))) && println("Value of tau^2:     ", _util_cat(round(s0^2; digits=4)), " ")
        a.tran === nothing || println("Transformation:     ", a.tran)
        println()
    end
    return merge((formula=f,), a)
end
