# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S5: text output ("print"/"summary") that reproduces R's console output character for character.
# Translated from metafor R/print.rma.uni.r, print.summary.rma.r, print.escalc.r, print.list.rma.r,
# print.confint.rma.r, print.anova.rma.r, formatters.r (fmtx, fmtp, fmtt), misc.func.hidden.r
# (.print.vector, .print.table, .format.btt, .space) (5.3-4), Copyright (C) Wolfgang Viechtbauer.
# See PROVENANCE-S5.md for what is translated and the deviations.
#
# R's console width is fixed at 80 columns (R's default `width` option); styling (crayon) is not applied.
# `show(io, MIME"text/plain"(), x)` writes what R's print(x) writes to the console (including the blank
# line that metafor's `.space()` adds before and after the output).

import Printf

export SummaryRma, ListRma, PredictRma, Leave1outRma, head

# ---------------------------------------------------------------- formatters (R: formatters.r)

# R's options(width = 80): the line width at which wide tables wrap (read when a print starts)
const _RWIDTH = Ref(80)
"""
    rwidth()
    rwidth(w)

R's `getOption("width")` / `options(width = w)` for the text output of this package (default 80). `rwidth(w)`
sets the width and returns the previous one.
"""
rwidth() = _RWIDTH[]
function rwidth(w::Integer)
    10 <= w <= 10000 || throw(ArgumentError("invalid 'width' parameter, allowed 10...10000"))
    old = _RWIDTH[]; _RWIDTH[] = Int(w); old
end

const _RDIGITS = (est=4, se=4, test=4, pval=4, ci=4, var=4, sevar=4, fit=4, het=4)

function _rdigits(d)
    d === nothing && return _RDIGITS
    r = d isa Real ? map(_ -> Int(d), _RDIGITS) :
        d isa AbstractVector{<:Real} && length(d) == 9 ? NamedTuple{keys(_RDIGITS)}(Tuple(Int.(d))) :   # stored 9-vector
        merge(_RDIGITS, NamedTuple(d))
    r.pval <= 1 ? merge(r, (pval=2,)) : r          # p-values are always given to at least 2 digits
end

_isna(x::Missing) = true
_isna(x::Real) = isnan(x)

# R: fmtx(x, digits) for a scalar: formatC(x, format = "f", digits = digits); NA -> "NA"
function _rfmtx(x, digits::Integer; postfix::AbstractString="", thresh=nothing)
    _isna(x) && return "NA" * postfix
    (thresh !== nothing && abs(x) <= thresh) && (digits = 0)
    # R: formatC() pads Inf / -Inf to the width digits + 1 ("  Inf" at 4 digits)
    isinf(x) && return _formatC_f(Float64(x), digits) * postfix
    s = _fixed(Float64(x), digits)
    s * postfix
end

# R: fmtp(p, digits, equal, sep)
function _rfmtp(p, digits::Integer; equal::Bool=false, sep::Bool=false)
    digits = max(digits, 1)
    cutoff = "." * repeat("0", digits - 1) * "1"
    ncutoff = inv(10.0^digits)     # R: as.numeric(".01"); 10.0^-2 is one unit above 0.01
    eq = equal ? "=" : ""
    sp = sep ? " " : ""
    _isna(p) && return eq * sp * "NA"
    p = clamp(Float64(p), 0.0, 1.0)
    p >= ncutoff ? eq * sp * _fixed(p, digits) : "<" * sp * cutoff
end

# R: as.character(<number>) / paste() of a number

# R: fmtt(val, tname, df=, df1=, df2=, pval=, digits=): "QM(df = 2) = 12.2043, p-val = 0.0022"
function _rfmtt(val, tname::AbstractString; pval, digits, df=nothing, df1=nothing, df2=nothing)
    ps = _rfmtp(pval, digits.pval; equal=true, sep=true)
    vs = _rfmtx(val, digits.test)
    if df !== nothing
        string(tname, "(df = ", _rnum(df), ") = ", vs, ", p-val ", ps)
    else
        string(tname, "(df1 = ", _rnum(df1), ", df2 = ", _rnum(round(df2; digits=2)), ") = ", vs, ", p-val ", ps)
    end
end

# R: symnum(p, corr = FALSE, na = FALSE, cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1), symbols = c("***", "**", "*", ".", " "))
function _rsignif(p)
    _isna(p) && return ""
    p <= 0.001 ? "***" : p <= 0.01 ? "**" : p <= 0.05 ? "*" : p <= 0.1 ? "." : " "
end
const _SIGNIF_LEGEND = "0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1"

# R: .format.btt()

# ---------------------------------------------------------------- printing machinery

_rline(io, s) = (print(io, s, " \n"))     # R: .print.table() does cat(line, "\n")

# R: format() of a numeric column of a data frame (7 significant digits, one common notation). As R's formatReal(), the
# column is written in fixed notation unless the scientific form (a common number of mantissa digits, e.g. 5.821007e-08)
# is strictly narrower.
function _rformat_num(v)
    out = fill("NA", length(v))
    fin = [i for i in eachindex(v) if !_isna(v[i]) && isfinite(v[i])]
    if !isempty(fin)
        neg = false; rgt = 0; mxsl = typemin(Int); mxl = typemin(Int); mxns = 1; mxe = typemin(Int); mne = typemax(Int)
        for i in fin
            x = float(v[i])
            if x == 0
                kp = 0; nsig = 1
            else
                m, e = split(Printf.format(Printf.Format("%.6e"), abs(x)), 'e')
                kp = parse(Int, e)
                nsig = max(1, length(rstrip(replace(m, "." => ""), '0')))
            end
            negi = x < 0
            negi && (neg = true)
            left = kp + 1
            sleft = (negi ? 1 : 0) + (left <= 0 ? 1 : left)
            rgt = max(rgt, nsig - kp - 1)
            mxl = max(mxl, left); mxsl = max(mxsl, sleft); mxns = max(mxns, nsig)
            mxe = max(mxe, kp); mne = min(mne, kp)
        end
        mxl < 0 && (mxsl = 1 + (neg ? 1 : 0))
        rgt = max(rgt, 0)
        wF = mxsl + rgt + (rgt != 0 ? 1 : 0)
        ee = (mxe >= 100 || mne <= -100) ? 2 : 1
        d = mxns - 1
        wE = (neg ? 1 : 0) + (d > 0 ? 1 : 0) + d + 4 + ee
        if wF <= wE
            for i in fin
                out[i] = _fixed(float(v[i]) + 0.0, rgt)    # + 0.0: R prints a negative zero without the sign
            end
        else
            fmt = Printf.Format("%." * string(d) * "e")
            for i in fin
                out[i] = Printf.format(fmt, float(v[i]) + 0.0)
            end
        end
    end
    for i in eachindex(v)
        (!_isna(v[i]) && isinf(v[i])) && (out[i] = v[i] > 0 ? "Inf" : "-Inf")
    end
    out
end
_rformat_col(v::AbstractVector{<:Integer}) = string.(v)
_rformat_col(v::AbstractVector{<:AbstractString}) = String.(v)
_rformat_col(v::AbstractVector{<:Real}) = _rformat_num(v)
function _rformat_col(v::AbstractVector)
    all(x -> ismissing(x) || x isa Integer, v) ? [ismissing(x) ? "NA" : string(x) for x in v] :
    all(x -> ismissing(x) || x isa Real, v) ? _rformat_num(v) :
    [ismissing(x) ? "<NA>" : string(x) for x in v]
end

# R: print(<data frame or character matrix>, quote = FALSE, right = TRUE, print.gap = gap): right-justified columns,
# left-justified row names, wrapped into blocks that fit in 80 columns (R's printMatrix logic).
function _print_matrix(io::IO, rn::Vector{String}, cn::Vector{String}, cols::Vector{Vector{String}}; gap::Int=1, width::Int=_RWIDTH[], trail::Bool=true)
    nc = length(cn)
    emit(io, l) = trail ? _rline(io, l) : println(io, l)   # R's print() of a data frame or matrix has no trailing blank
    rlabw = maximum(length, rn; init=0)
    w = [max(length(cn[j]), maximum(length, cols[j]; init=0)) for j in 1:nc]
    jmin = 1
    while jmin <= nc
        wd = rlabw; jmax = jmin
        while true
            wd += w[jmax] + gap; jmax += 1
            (jmax <= nc && wd + w[jmax] + gap < width) || break
        end
        js = jmin:jmax-1
        emit(io, repeat(" ", rlabw) * join(repeat(" ", gap) * lpad(cn[j], w[j]) for j in js))
        for i in eachindex(rn)
            emit(io, rpad(rn[i], rlabw) * join(repeat(" ", gap) * lpad(cols[j][i], w[j]) for j in js))
        end
        jmin = jmax
    end
end

# R: .print.vector(): a one-row table printed as two lines, columns of width max(name, value), gap 2
function _print_vector(io::IO, cn::Vector{String}, vals::Vector{String}; gap::Int=2)
    w = [max(length(cn[j]), length(vals[j])) for j in eachindex(cn)]
    g = repeat(" ", gap)
    _rline(io, join((lpad(cn[j], w[j]) for j in eachindex(cn)), g))
    _rline(io, join((lpad(vals[j], w[j]) for j in eachindex(cn)), g))
end

# named character vector printed with quote = FALSE, print.gap = 2 (all cells share one width)
function _print_named(io::IO, nm::Vector{String}, vals::Vector{String}; gap::Int=2)
    w = maximum(length, [nm; vals])
    g = repeat(" ", gap)
    # R: a named vector wraps after floor(width / (w + gap)) cells
    per = max(1, fld(_RWIDTH[], w + gap))
    for st in 1:per:length(nm)
        r = st:min(st + per - 1, length(nm))
        _rline(io, join((lpad(nm[j], w) * g for j in r)))
        _rline(io, join((lpad(vals[j], w) * g for j in r)))
    end
end

# ---------------------------------------------------------------- rma.uni

_istest(x) = x.test in ("knha", "adhoc", "t")

function _coef_table(x::RmaUni, d; signif::Bool=true)
    t = _istest(x)
    ddf = x.dfs isa Missing ? fill(NaN, x.p) : x.dfs isa AbstractVector ? _recycle_r(x.dfs, x.p) : fill(float(x.dfs), x.p)
    cn = ["estimate", "se", t ? "tval" : "zval"]
    cols = [[_rfmtx(v, d.est) for v in x.beta], [_rfmtx(v, d.se) for v in x.se], [_rfmtx(v, d.test) for v in x.zval]]
    t && (push!(cn, "df"); push!(cols, [_rnum(round(v; digits=2)) for v in ddf]))
    push!(cn, "pval"); push!(cols, [_rfmtp(v, d.pval) for v in x.pval])
    push!(cn, "ci.lb"); push!(cols, [_rfmtx(v, d.ci) for v in x.ci_lb])
    push!(cn, "ci.ub"); push!(cols, [_rfmtx(v, d.ci) for v in x.ci_ub])
    if signif
        push!(cn, ""); push!(cols, [_rsignif(v) for v in x.pval])
    end
    cn, cols
end

function _print_rma(io::IO, x::RmaUni; digits=nothing, showfit::Bool=false)
    d = _rdigits(digits)
    fe = _isFE(x.method)
    println(io)                                                           # .space()
    if fe
        print(io, x.int_only ? (x.method == "FE" ? "Fixed-Effects Model" : x.method == "EE" ? "Equal-Effects Model" : "Common-Effects Model") :
                  "Fixed-Effects with Moderators Model")
        print(io, " (k = ", x.k, ")")
    else
        print(io, x.int_only ? "Random-Effects Model" : "Mixed-Effects Model")
        print(io, " (k = ", x.k, "; ")
        print(io, x.tau2_fix ? "user-specified tau^2 value)" : string("tau^2 estimator: ", x.method, ")"))
    end
    println(io)
    if showfit
        fs = x.method == "REML" ? x.fit_stats.REML : x.fit_stats.ML
        println(io)
        _print_named(io, ["logLik", "deviance", "AIC", "BIC", "AICc"], [_rfmtx(v, d.fit) for v in fs])
    end
    println(io)
    I2na = _isna(x.I2); H2na = _isna(x.H2)
    spec = x.tau2_fix ? "specified" : "estimated"
    thr = eps(Float64) * 10
    if !fe
        tau2s = _rfmtx(x.tau2, d.var; thresh=thr) * (_isna(x.se_tau2) ? "" : string(" (SE = ", _rfmtx(x.se_tau2, d.sevar), ")"))
        tau = _rfmtx(x.tau2 < 0 ? NaN : sqrt(x.tau2), d.var; thresh=thr)
        if x.int_only
            println(io, "tau^2 (", spec, " amount of total heterogeneity): ", tau2s)
            println(io, "tau (square root of ", spec, " tau^2 value):      ", tau)
        else
            het = !I2na || !H2na
            println(io, "tau^2 (", spec, " amount of residual heterogeneity):", het ? "     " : " ", tau2s)
            println(io, "tau (square root of ", spec, " tau^2 value):", het ? "             " : "         ", tau)
        end
    end
    if x.int_only
        I2na || println(io, "I^2 (total heterogeneity / total variability):   ", _rfmtx(x.I2, 2; postfix="%"))
        (!H2na && !isinf(x.H2)) && println(io, "H^2 (total variability / sampling variability):  ", _rfmtx(x.H2, 2))
    else
        I2na || println(io, "I^2 (residual heterogeneity / unaccounted variability): ", _rfmtx(x.I2, 2; postfix="%"))
        (!H2na && !isinf(x.H2)) && println(io, "H^2 (unaccounted variability / sampling variability):   ", _rfmtx(x.H2, 2))
    end
    if !x.int_only && x.R2 !== nothing
        println(io, "R^2 (amount of heterogeneity accounted for):", (!I2na || !H2na) ? "            " : "        ",
                _rfmtx(x.R2, 2; postfix="%"))
    end
    (!fe || !I2na || !H2na || x.R2 !== nothing) && println(io)
    if !_isna(x.QE)
        println(io, x.int_only ? "Test for Heterogeneity:" : "Test for Residual Heterogeneity:")
        println(io, _rfmtt(x.QE, x.int_only ? "Q" : "QE"; df=x.k - x.p, pval=x.QEp, digits=d))
        println(io)
    end
    if x.p > 1 && !_isna(x.QM)
        println(io, "Test of Moderators (coefficient", x.m == 1 ? " " : "s ", _format_btt(x.btt), "):")
        println(io, _istest(x) ? _rfmtt(x.QM, "F"; df1=x.QMdf[1], df2=x.QMdf[2], pval=x.QMp, digits=d) :
                                 _rfmtt(x.QM, "QM"; df=x.QMdf[1], pval=x.QMp, digits=d))
        println(io)
    end
    cn, cols = _coef_table(x, d)
    println(io, "Model Results:")
    println(io)
    if x.int_only
        _print_vector(io, cn, [c[1] for c in cols])
    else
        _print_matrix(io, _rowdisp(x.coefnames), cn, cols; gap=2)
    end
    println(io)
    println(io, "---")
    println(io, "Signif. codes: ", " ", _SIGNIF_LEGEND)
    println(io)                                                           # .space()
    nothing
end

# digits: the fit's own, then setmfopt(digits = ...), then an IOContext's :digits (show_r.jl)
Base.show(io::IO, ::MIME"text/plain", x::RmaUni) = _print_rma(io, x; digits=_show_digits(io, x))

"""
    SummaryRma

Result of `summary(x::RmaUni)` (R's `summary.rma`): the model with its fit statistics. Printing it
(`show(io, MIME"text/plain"(), s)`) gives R's `print(summary(x))`. Fields of the model are forwarded.
"""
struct SummaryRma
    x::RmaUni
    digits::Any    # R: summary(x, digits=); nothing: the digits of the fit
end
SummaryRma(x::RmaUni) = SummaryRma(x, nothing)
Base.summary(x::RmaUni; digits=nothing) = SummaryRma(x, digits)
# the object R's summary.rma() was given: the fit, or the trimfill() result it stands for (uni_classes.jl)
_summary_obj(s::SummaryRma) = (x = getfield(s, :x); something(getfield(x, :rx), x))
Base.getproperty(s::SummaryRma, n::Symbol) = getproperty(_summary_obj(s), n)
Base.propertynames(s::SummaryRma, private::Bool=false) = propertynames(_summary_obj(s), private)
function Base.show(io::IO, ::MIME"text/plain", s::SummaryRma)
    x = getfield(s, :x); d = _summary_digits(io, x, getfield(s, :digits))
    getfield(x, :rx) isa TrimfillRma ? _print_trimfill(io, getfield(x, :rx), d; showfit=true) : _print_rma(io, x; showfit=true, digits=d)
end
Base.show(io::IO, s::SummaryRma) = show(io, _summary_obj(s))

# ---------------------------------------------------------------- escalc

# `head(::Escalc)` and `show(::Escalc)` are defined in escalc_methods.jl (they go through the R data frame).
"""
    head(x, n=6)

First `n` rows of an `escalc` result or `EscalcFrame` (R: `head()`), keeping the `escalc` attributes. A
negative `n` drops the last `-n` rows instead. Returns an object of the same kind as `x`. Adapted from
the R package metafor (Viechtbauer), GPL-2.0-or-later.
"""
function head end

# ---------------------------------------------------------------- list.rma (predict, leave1out)

"""
    ListRma

Abstract supertype of `PredictRma` (result of `predict(::RmaUni)`) and `Leave1outRma` (result of
`leave1out(::RmaUni)`). They are plain structs with R's element names as fields (`.` replaced by `_`),
e.g. `p.pred`, `p.ci_lb`, and print like R's `print.list.rma` (`show(io, MIME"text/plain"(), p)`).
`keys(p)` and `p[:pred]` work as for a `NamedTuple`.
"""
abstract type ListRma end

"""
    PredictRma

Result of `predict` on a fitted `rma_uni` model: predicted effects with their uncertainty. Fields use
R's element names with `.` written as `_`.

# Fields
- `pred`: predicted values.
- `se`: their standard errors.
- `ci_lb`, `ci_ub`: lower and upper bounds of the confidence intervals.
- `pi_lb`, `pi_ub`: lower and upper bounds of the prediction intervals (the range expected for the true effect of a new study).
- `slab`: labels for the predictions.
- `method`, `test`: the estimation method and test type of the model; `transf` tells whether a transformation was applied.

Extra elements (for example `X`, when requested) can be read as properties. `keys(p)` and `p[:pred]` work as for a `NamedTuple`;
printing follows R's `print.list.rma`.

# Example
```julia
yi = [0.12, -0.30, 0.25, 0.41, 0.05]; vi = [0.04, 0.05, 0.03, 0.06, 0.04]   # made-up data
res = rma_uni(yi, vi)
p = predict(res)
p.pred; p.ci_lb; p.pi_ub
```
"""
struct PredictRma <: ListRma
    pred::Vector{Float64}
    se::Vector{Float64}
    ci_lb::Vector{Float64}
    ci_ub::Vector{Float64}
    pi_lb::Vector{Float64}
    pi_ub::Vector{Float64}
    slab::Vector{String}
    method::String
    test::String
    transf::Bool
end

"""
    Leave1outRma

Result of `leave1out` on a fitted `rma_uni` model: the model re-estimated once for each study with
that study left out. Each field is a vector with one entry per left-out study.

# Fields
- `estimate`, `se`, `zval`, `pval`: pooled estimate, its standard error, test statistic and p-value.
- `ci_lb`, `ci_ub`: confidence interval bounds.
- `Q`, `Qp`: heterogeneity test statistic and its p-value.
- `tau2`: estimated between-study variance; `nothing` for fixed-effect models.
- `I2`, `H2`: heterogeneity measures I^2 and H^2.
- `slab`: study labels; `method`, `test`: estimation method and test type.

Printing follows R's `print.list.rma`. Note: in the current build `leave1out(res)` returns a property-style dictionary with the same element names, not this struct.

# Example
```julia
yi = [0.12, -0.30, 0.25, 0.41, 0.05]; vi = [0.04, 0.05, 0.03, 0.06, 0.04]   # made-up data
res = rma_uni(yi, vi)
l = leave1out(res)
l.estimate   # pooled estimate with each study left out in turn
```
"""
struct Leave1outRma <: ListRma
    estimate::Vector{Float64}
    se::Vector{Float64}
    zval::Vector{Float64}
    pval::Vector{Float64}
    ci_lb::Vector{Float64}
    ci_ub::Vector{Float64}
    Q::Vector{Float64}
    Qp::Vector{Float64}
    tau2::Union{Nothing,Vector{Float64}}      # `nothing` for FE/EE/CE models (as in R)
    I2::Vector{Float64}
    H2::Vector{Float64}
    slab::Vector{String}
    method::String
    test::String
end

const _LIST_PUBLIC = (PredictRma=(:pred, :se, :ci_lb, :ci_ub, :pi_lb, :pi_ub, :slab),
                      Leave1outRma=(:estimate, :se, :zval, :pval, :ci_lb, :ci_ub, :Q, :Qp, :tau2, :I2, :H2, :slab))
# R drops pi.lb / pi.ub (and cr.lb, cr.ub, pi.se, the level elements) from the predict() result of an rma.mv fit with
# struct GEN or GDIAG; the struct keeps the vectors, the flag `nopi` in the side table hides them
# the stored bounds, for the package's own functions (plots, reporter): FE / EE / CE fits hide them from the user, as R does
# R's pi.lb / pi.ub of those fits are NULL: the readers get NaN (no interval), not the stored confidence bounds
_pi_lb(p::PredictRma) = _pred_nopi(p) ? fill(NaN, length(getfield(p, :pi_lb))) : getfield(p, :pi_lb)
_pi_ub(p::PredictRma) = _pred_nopi(p) ? fill(NaN, length(getfield(p, :pi_ub))) : getfield(p, :pi_ub)
_pi_lb(p) = p.pi_lb
_pi_ub(p) = p.pi_ub
_pred_nopi(x::PredictRma) = get(get(_PRED_EXTRA, getfield(x, :pred), (;)), :nopi, false) === true
function _nt(x::ListRma)
    ks = [k for k in getproperty(_LIST_PUBLIC, nameof(typeof(x))) if getfield(x, k) !== nothing &&
          !(x isa PredictRma && k in (:pi_lb, :pi_ub) && _pred_nopi(x))]
    NamedTuple{Tuple(ks)}(Tuple(getfield(x, k) for k in ks))
end
Base.keys(x::ListRma) = keys(_nt(x))
# R: x$pi.lb of an FE / EE / CE fit is NULL (no pi.lb in names()), as x.pi_lb gives; the package's own readers use _pi_lb()
Base.getindex(x::ListRma, s::Symbol) = (x isa PredictRma && s in (:pi_lb, :pi_ub) && _pred_nopi(x)) ? nothing : getfield(x, s)
Base.haskey(x::ListRma, s::Symbol) = s in keys(x)

_rname(s::Symbol) = replace(String(s), "_" => ".")

function Base.show(io::IO, ::MIME"text/plain", x::ListRma; digits=nothing)
    d = _rdigits(digits)
    nt = _nt(x)
    names = [s for s in keys(nt) if s != :slab]
    if x isa PredictRma
        fe = _isFE(x.method)
        names = [s for s in names if !(fe && s in (:pi_lb, :pi_ub))]
        x.transf && (names = [s for s in names if s != :se])
    end
    nr = length(getproperty(nt, names[1]))
    slab = _slabs(nt)
    rn = isempty(slab) ? (nr == 1 ? [""] : string.(1:nr)) : string.(slab)
    cn = String[]; cols = Vector{String}[]
    for s in names
        v = getproperty(nt, s)
        n = _rname(s)
        if s == :zval && x.test in ("knha", "adhoc", "t")
            n = "tval"
        end
        f = if s in (:pred,)
            [_rfmtx(a, d.est) for a in v]
        elseif s == :se
            [_rfmtx(a, d.se) for a in v]
        elseif s in (:ci_lb, :ci_ub, :pi_lb, :pi_ub)
            [_rfmtx(a, d.ci) for a in v]
        elseif s in (:zval, :tval, :Q)
            [_rfmtx(a, d.test) for a in v]
        elseif s in (:pval, :Qp)
            [_rfmtx(a, d.pval) for a in v]
        elseif s in (:I2, :H2)
            [_rfmtx(a, d.het) for a in v]
        elseif s == :tau2
            [_rfmtx(a, d.var) for a in v]
        else
            [_rfmtx(a, d.est) for a in v]
        end
        push!(cn, n); push!(cols, f)
    end
    println(io)
    _print_matrix(io, rn, cn, cols; gap=1)
    println(io)
end

# ---------------------------------------------------------------- confint, anova

# R: print.confint.rma(x, digits = x$digits); the row names of the variance components are the fit's (tau^2, tau,
# I^2(%), H^2 for rma.uni; sigma^2.1, sigma.1, ... for rma.mv), and the digits follow x$digits, setmfopt() and an
# IOContext (show_r.jl)
Base.show(io::IO, ::MIME"text/plain", x::Confint; digits=nothing) =
    _print_confint2(io, x; digits=digits === nothing ? _show_digits(io, x.digits) : digits)

# R: print.anova.rma(x, digits = x$digits) for every type of test (Wald.btt, Wald.att, Wald.Xb, Wald.Za and LRT); the
# printing itself is `_print_anova2` (print_rma.jl)
function Base.show(io::IO, ::MIME"text/plain", x::AnovaWald; digits=nothing)
    _print_anova2(io, x; digits=digits === nothing ? _show_digits(io, get(getfield(x, :extra), :digits, nothing)) : digits)
end

# ---------------------------------------------------------------- additions (appended)

# further R list elements of predict() / leave1out() results live in side tables keyed by the first result vector
# (defined in uni_methods.jl), so the structs above stay unchanged.  `x.pi_se`, `x.cr_lb`, `x.tval`, ... read them.
function Base.getproperty(x::PredictRma, s::Symbol)
    s in (:pi_lb, :pi_ub) && _pred_nopi(x) && return nothing   # R: NULL
    ex = get(_PRED_EXTRA, getfield(x, :pred), (;))
    # R: the default labels are whole numbers (x$slab of a fit without labels, or seq_len(k.new)); the struct holds them as text
    s === :slab && get(ex, :slab_int, false) === true && return _rslab(true, getfield(x, :slab))
    hasfield(PredictRma, s) && return getfield(x, s)
    haskey(ex, s) && return ex[s]
    throw(ErrorException("type PredictRma has no field $s"))
end
# R's names() of the predict.rma list: no 'test' (a field of the struct), pi.lb / pi.ub only where R keeps cr.lb / cr.ub (R removes
# the four together: FE/EE/CE fits, scale predictions, GEN/GDIAG structures, the *.int / *.mode transformations).
# private = true lists every field and side-table entry (except the internal flags).
function Base.propertynames(x::PredictRma, private::Bool=false)
    ex = get(_PRED_EXTRA, getfield(x, :pred), (;))
    exk = filter(k -> !(k in (:nopi, :slab_int)), collect(keys(ex)))
    private && return (filter(f -> !(_pred_nopi(x) && f in (:pi_lb, :pi_ub)), collect(fieldnames(PredictRma)))..., exk...)
    flds = filter(f -> f !== :test && !(f in (:pi_lb, :pi_ub) && (_pred_nopi(x) || !haskey(ex, :cr_lb))), collect(fieldnames(PredictRma)))
    return (flds..., filter(k -> !(k in (:Xnames, :Znames)), exk)...)
end
# hasproperty(x, s) is `s in propertynames(x)`, the public list above; :test, :Xnames, :Znames (and :pi_lb / :pi_ub where R has no cr.lb) are
# readable (x.test), so hasproperty must see them as it did before the public list was cut to R's names().
Base.hasproperty(x::PredictRma, s::Symbol) = s in propertynames(x, true)
function Base.getproperty(x::Leave1outRma, s::Symbol)
    hasfield(Leave1outRma, s) && return getfield(x, s)
    ex = get(_L1O_EXTRA, getfield(x, :estimate), (;))
    haskey(ex, s) && return ex[s]
    s === :tval && return getfield(x, :zval)
    throw(ErrorException("type Leave1outRma has no field $s"))
end
# R's list has no `method` or `test` element: the two fields are readable but not listed
Base.propertynames(x::Leave1outRma, private::Bool=false) = (filter(f -> private || !(f in (:method, :test)), fieldnames(Leave1outRma))..., keys(get(_L1O_EXTRA, getfield(x, :estimate), (;)))...)
