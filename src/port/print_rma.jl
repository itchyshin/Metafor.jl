# SPDX-License-Identifier: GPL-2.0-only
# complete translations of print.rma.uni (incl. rma.ls), print.rma.mh, print.rma.peto, summary.rma, print.list.rma (predict, leave1out,
# blup, ranef), print.confint.rma and print.anova.rma from metafor 5.3-4 (Copyright (C) Wolfgang Viechtbauer).
# Entry point: `rtext(x; digits, showfit, signif_stars, signif_legend, num)` -> the text R prints, as a String.
# Included at the end of rma_mh_peto.jl (after print_s5.jl is NOT yet loaded: only run-time lookups of its helpers here).

# fmtp with add0 (R: fmtp(p, digits, equal, sep, add0)): add0=TRUE gives the cutoff as "< 0.0001" instead of "< .0001"
function _rfmtp2(p, digits::Integer; equal::Bool=false, sep::Bool=false, add0::Bool=false)
    digits = max(digits, 1)
    cutoff = (add0 ? "0." : ".") * repeat("0", digits - 1) * "1"
    ncutoff = inv(10.0^digits)     # R: as.numeric(".01"); 10.0^-2 is one unit above 0.01
    eq = equal ? "=" : ""
    sp = sep ? " " : ""
    _isna(p) && return eq * sp * "NA"
    p = clamp(Float64(p), 0.0, 1.0)
    p >= ncutoff ? eq * sp * _fixed(p, digits) : "<" * sp * cutoff
end

# digits for a result as the text R prints (R: .get.digits)
_pdig(d) = _rdigits(d)

function _sym(pvals)
    [_rsignif(v) for v in pvals]
end

# a data.frame-like table: rows `rn`, columns cn/cols; printed as R does (one row (int-only) as a two-line vector)
function _print_table(io, rn, cn, cols; onerow_vector::Bool=false)
    if onerow_vector && length(rn) == 1
        _print_vector(io, cn, [c[1] for c in cols])
    else
        _print_matrix(io, rn, cn, cols; gap=2)
    end
end

function _print_uni2(io::IO, x; digits=nothing, showfit::Bool=false, signif_stars::Bool=true, signif_legend::Bool=signif_stars,
                     num::Bool=false, legend::Bool=false)
    d = _rdigits(digits)
    ls = x isa RmaLs
    fe = _isFE(x.method)
    tt = _istest(x)
    println(io)
    if ls
        print(io, "Location-Scale Model", " (k = ", x.k, "; ")
        print(io, x.tau2_fix ? "user-specified tau^2 value)" : string("tau^2 estimator: ", x.method, ")"))
    elseif fe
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
    I2na = ls ? true : _isna(x.I2); H2na = ls ? true : _isna(x.H2)
    if !ls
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
    end
    if !_isna(x.QE)
        println(io, x.int_only ? "Test for Heterogeneity:" : "Test for Residual Heterogeneity:")
        println(io, _rfmtt(x.QE, x.int_only ? "Q" : "QE"; df=x.k - x.p, pval=x.QEp, digits=d))
        println(io)
    end
    if x.p > 1 && !_isna(x.QM)
        println(io, ls ? "Test of Location Coefficients (coefficient" : "Test of Moderators (coefficient", x.m == 1 ? " " : "s ", _format_btt(x.btt), "):")
        println(io, tt ? _rfmtt(x.QM, "F"; df1=x.QMdf[1], df2=x.QMdf[2], pval=x.QMp, digits=d) :
                         _rfmtt(x.QM, "QM"; df=x.QMdf[1], pval=x.QMp, digits=d))
        println(io)
    end
    # coefficient table
    rn = copy(_rowdisp(x.coefnames))
    cn = ["estimate", "se", tt ? "tval" : "zval"]
    cols = [[_rfmtx(v, d.est) for v in _betav(x)], [_rfmtx(v, d.se) for v in x.se], [_rfmtx(v, d.test) for v in x.zval]]
    if tt
        ddf = x.ddf
        push!(cn, "df"); push!(cols, [ddf isa Missing ? "NA" : _rnum(round(Float64(ddf); digits=2)) for _ in 1:x.p])
    end
    push!(cn, "pval"); push!(cols, [_rfmtp(v, d.pval) for v in x.pval])
    push!(cn, "ci.lb"); push!(cols, [_rfmtx(v, d.ci) for v in x.ci_lb])
    push!(cn, "ci.ub"); push!(cols, [_rfmtx(v, d.ci) for v in x.ci_ub])
    if signif_stars
        push!(cn, ""); push!(cols, _sym(x.pval))
    end
    if num
        w = length(string(length(rn)))
        rn = [lpad(string(i), w) * ") " * rn[i] for i in eachindex(rn)]
    end
    println(io, ls ? "Model Results (Location):" : "Model Results:")
    println(io)
    _print_table(io, rn, cn, cols; onerow_vector=x.int_only)
    sym_last = signif_stars ? x.pval : nothing
    if ls
        if x.q > 1 && !_isna(x.QS)
            println(io)
            println(io, "Test of Scale Coefficients (coefficient", x.m_alpha == 1 ? " " : "s ", _format_btt(x.att), "):")
            println(io, tt ? _rfmtt(x.QS, "F"; df1=x.QSdf[1], df2=x.QSdf[2], pval=x.QSp, digits=d) :
                             _rfmtt(x.QS, "QM"; df=x.QSdf[1], pval=x.QSp, digits=d))
        end
        arn = copy(x.alphanames)
        acn = ["estimate", "se", tt ? "tval" : "zval"]
        acols = [[_rfmtx(v, d.est) for v in x.alpha], [_rfmtx(v, d.se) for v in x.se_alpha], [_rfmtx(v, d.test) for v in x.zval_alpha]]
        if tt
            dfa = x.ddf_alpha
            push!(acn, "df"); push!(acols, [dfa isa Missing ? "NA" : _rnum(round(Float64(dfa); digits=2)) for _ in 1:x.q])
        end
        push!(acn, "pval"); push!(acols, [_rfmtp(v, d.pval) for v in x.pval_alpha])
        push!(acn, "ci.lb"); push!(acols, [_rfmtx(v, d.ci) for v in x.ci_lb_alpha])
        push!(acn, "ci.ub"); push!(acols, [_rfmtx(v, d.ci) for v in x.ci_ub_alpha])
        if signif_stars
            push!(acn, ""); push!(acols, _sym(x.pval_alpha))
        end
        afix = hasproperty(x, :alpha_fix) ? x.alpha_fix : fill(false, x.q)
        for j in 1:x.q, c in eachindex(acols)
            if acols[c][j] == "NA"
                acols[c][j] = afix[j] ? "---" : "NA"
            end
        end
        if num
            w = length(string(length(arn)))
            arn = [lpad(string(i), w) * ") " * arn[i] for i in eachindex(arn)]
        end
        if hasproperty(x, :randhet) && x.randhet
            om = [_rfmtx(x.omega2, d.var), _rfmtx(x.se_omega2, d.se), "---", "---", _rfmtx(x.ci_lb_omega2, d.ci), _rfmtx(x.ci_ub_omega2, d.ci)]
            tt && (om = [om[1], om[2], "---", om[3:end]...])
            signif_stars && push!(om, "")
            push!(arn, "omega^2")
            for c in eachindex(acols); push!(acols[c], om[c]); end
        end
        println(io)
        println(io, "Model Results (Scale):")
        println(io)
        _print_table(io, arn, acn, acols; onerow_vector=true)
    end
    if signif_legend || legend
        println(io)
        println(io, "---")
    end
    if signif_legend
        println(io, "Signif. codes: ", " ", _SIGNIF_LEGEND)
    end
    println(io)
    nothing
end

function _print_mhp(io::IO, x; digits=nothing, showfit::Bool=false)
    d = _rdigits(digits)
    ismh = x isa RmaMh
    println(io)
    print(io, "Equal-Effects Model", " (k = ", x.k, ")")
    println(io)
    if showfit
        fs = x.fit_stats.ML
        println(io)
        _print_named(io, ["logLik", "deviance", "AIC", "BIC", "AICc"], [_rfmtx(v, d.fit) for v in fs])
    end
    println(io)
    !_isna(x.I2) && println(io, "I^2 (total heterogeneity / total variability):  ", _rfmtx(x.I2, 2), "%")
    !_isna(x.H2) && println(io, "H^2 (total variability / sampling variability): ", _rfmtx(x.H2, 2))
    if !_isna(x.QE)
        println(io)
        println(io, "Test for Heterogeneity: ")
        print(io, _rfmtt(x.QE, "Q"; df=ismh ? (x.k_yi - 1 >= 0 ? x.k_yi - 1 : 0) : x.k_pos - 1, pval=x.QEp, digits=d))
    end
    any(!_isna(v) for v in (x.I2, x.H2, x.QE)) && print(io, "\n\n")
    beta = _betav(x)[1]
    tab_cn = ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"]
    tab = [_rfmtx(beta, d.est), _rfmtx(x.se, d.se), _rfmtx(x.zval, d.test), _rfmtp(x.pval, d.pval), _rfmtx(x.ci_lb, d.ci), _rfmtx(x.ci_ub, d.ci)]
    if !ismh || x.measure in ("OR", "RR", "IRR")
        println(io, "Model Results (log scale):")
        println(io)
        _print_vector(io, tab_cn, tab)
        println(io)
        println(io, "Model Results (", ismh ? x.measure : "OR", " scale):")
        println(io)
        _print_vector(io, ["estimate", "ci.lb", "ci.ub"], [_rfmtx(exp(beta), d.est), _rfmtx(exp(x.ci_lb), d.ci), _rfmtx(exp(x.ci_ub), d.ci)])
        if ismh && x.measure == "OR"
            println(io)
            # R 5.3-4 (print.rma.mh) tests is.na() on the formatted strings, which are never NA, so its "test value not
            # computable for these data" branch is not reached here: a missing value is printed as NA
            MH = _isna(x.MH) ? "NA" : _rfmtx(x.MH, d.test)
            TA = _isna(x.TA) ? "NA" : _rfmtx(x.TA, d.test)
            width = max(length(MH), length(TA))
            print(io, "Cochran-Mantel-Haenszel Test:    ")
            println(io, "CMH = ", lpad(MH, width), ", df = 1,", repeat(" ", length(string(x.k_pos)) - 1), " p-val ",
                    _rfmtp2(x.MHp, d.pval; equal=true, sep=true, add0=true))
            print(io, "Tarone's Test for Heterogeneity: ")
            print(io, "X^2 = ", lpad(TA, width), ", df = ", x.k_pos - 1, ", p-val ", _rfmtp2(x.TAp, d.pval; equal=true, sep=true, add0=true))
            println(io)
        end
        if ismh && x.measure == "IRR"
            println(io)
            print(io, "Mantel-Haenszel Test: ")
            if _isna(x.MH)
                print(io, "test value not computable for these data")
            else
                print(io, "MH = ", _rfmtx(x.MH, d.test), ", df = 1, p-val ", _rfmtp2(x.MHp, d.pval; equal=true, sep=true))
            end
            println(io)
        end
    else
        println(io, "Model Results:")
        println(io)
        _print_vector(io, tab_cn, tab)
    end
    println(io)
    nothing
end

"""
    SummaryRmaX

Result of `summary(x)` for `rma_ls`, `rma_mh` and `rma_peto` objects (R: `summary.rma`; for `rma_uni` it is `SummaryRma`).
"""
struct SummaryRmaX
    x::Any
    digits::Any    # R: summary(x, digits=); nothing: the digits of the fit
end
SummaryRmaX(x) = SummaryRmaX(x, nothing)
Base.summary(x::RmaLs; digits=nothing) = SummaryRmaX(x, digits)
Base.summary(x::RmaMh; digits=nothing) = SummaryRmaX(x, digits)
Base.summary(x::RmaPeto; digits=nothing) = SummaryRmaX(x, digits)
Base.getproperty(s::SummaryRmaX, n::Symbol) = n === :x ? getfield(s, :x) : getproperty(getfield(s, :x), n)
Base.propertynames(s::SummaryRmaX, private::Bool=false) = propertynames(getfield(s, :x), private)
Base.show(io::IO, ::MIME"text/plain", s::SummaryRmaX) = _print_any(io, getfield(s, :x);
    digits=_summary_digits(io, getfield(s, :x), getfield(s, :digits)), showfit=true, signif_stars=true, signif_legend=true, num=false)
Base.show(io::IO, s::SummaryRmaX) = show(io, getfield(s, :x))

"""
    rtext(x; digits, showfit, signif_stars, signif_legend, num) -> String

The text R prints for `x`: a fitted model (`rma_uni`, `rma_ls`, `rma_mh`, `rma_peto`), its `summary`, or a result of `predict`,
`confint`, `anova`, `leave1out`, `blup`, `ranef`.
"""
function rtext(x; digits=nothing, showfit::Union{Bool,Nothing}=nothing, signif_stars::Bool=true, signif_legend=nothing, num::Bool=false)
    x isa Union{Number,AbstractString,Nothing,Missing} && throw(ArgumentError("Argument 'x' must be an object of class \"rma.uni\"."))
    io = IOBuffer()
    sl = signif_legend === nothing ? signif_stars : signif_legend
    if x isa SummaryRmaX || x isa SummaryRma
        dg = digits === nothing ? getfield(x, :digits) : digits    # R: print(summary(x, digits = d)) uses d
        _print_any(io, getfield(x, :x); digits=dg, showfit=something(showfit, true), signif_stars=signif_stars, signif_legend=sl, num=num)
    elseif x isa RmaUni || x isa RmaLs || _ismhp(x)
        _print_any(io, x; digits=digits, showfit=something(showfit, false), signif_stars=signif_stars, signif_legend=sl, num=num)
    else
        _print_result(io, x; digits=digits)
    end
    String(take!(io))
end

function _print_any(io, x; digits, showfit, signif_stars, signif_legend, num)
    if _ismhp(x)
        _print_mhp(io, x; digits=digits, showfit=showfit)
    else
        _print_uni2(io, x; digits=digits, showfit=showfit, signif_stars=signif_stars, signif_legend=signif_legend, num=num)
    end
end


# ---------------------------------------------------------------- print.list.rma, print.vcovmat, print.confint.rma, print.anova.rma

# R: print(<character matrix / data frame>) of a table whose cells are already strings
function _print_frame(io, rn, cn, cols; gap=1)
    _print_matrix(io, rn, cn, cols; gap=gap)
end

function _list_columns(x, d)
    # (names, raw columns, slab) of the data frame that print.list.rma builds, in R's order
    if x isa RmaList
        nt = getfield(x, :nt)
        names = Symbol[]; cols = Any[]
        for k in keys(nt)
            k === :slab && break
            k in (:cr_lb, :cr_ub) && continue          # R: print.list.rma() removes cr.lb and cr.ub
            push!(names, k); push!(cols, nt[k])
        end
        slab = _slabs(nt); tf = get(nt, :transf, false) === true
        return names, cols, string.(slab), tf, 0
    elseif x isa PredictRma
        ex = get(_PRED_EXTRA, getfield(x, :pred), (;))
        names = Symbol[:pred, :se, :ci_lb, :ci_ub]; cols = Any[x.pred, x.se, x.ci_lb, x.ci_ub]
        if haskey(ex, :cr_lb)
            push!(names, :pi_lb, :pi_ub); push!(cols, x.pi_lb, x.pi_ub)
        end
        haskey(ex, :prob) && (push!(names, :prob); push!(cols, ex.prob))
        # R: rma.mv predict(tau2.levels / gamma2.levels) adds these columns ahead of X (they are formatted as text, not numbers)
        for k in (:tau2_level, :gamma2_level)
            haskey(ex, k) && (push!(names, k); push!(cols, [ismissing(v) ? "NA" : string(v) for v in ex[k]]))   # R: NA_character_ prints as NA
        end
        nx = 0
        if haskey(ex, :X)
            # R: data.frame() names a one-column matrix by its column name ("intrcpt"); two or more columns get the "X." prefix
            xn = size(ex.X, 2) == 1 ? _r_df_names(ex.Xnames, "") : _r_df_names(ex.Xnames, "X.")      # R: data.frame() makes the names syntactic (an empty name is V<j>)
            for j in axes(ex.X, 2)
                push!(names, Symbol(xn[j])); push!(cols, ex.X[:, j]); nx += 1
            end
        end
        if haskey(ex, :Z)
            zn = _r_df_names(ex.Znames, "Z.")
            for j in axes(ex.Z, 2)
                push!(names, Symbol(zn[j])); push!(cols, ex.Z[:, j]); nx += 1
            end
        end
        return names, cols, string.(_slabs(x)), x.transf, nx
    else  # Leave1outRma
        names = Symbol[:estimate, :se, x.test in ("knha", "adhoc", "t") ? :tval : :zval, :pval, :ci_lb, :ci_ub, :Q, :Qp]
        cols = Any[x.estimate, x.se, x.zval, x.pval, x.ci_lb, x.ci_ub, x.Q, x.Qp]
        if x.tau2 !== nothing
            push!(names, :tau2); push!(cols, x.tau2)
        end
        push!(names, :I2, :H2); push!(cols, x.I2, x.H2)
        ex = get(_L1O_EXTRA, getfield(x, :estimate), (;))
        return names, cols, string.(_slabs(x)), get(ex, :transf, false) === true, 0
    end
end

function _print_listrma(io, x; digits=nothing)
    d = _rdigits(digits)
    names, cols, slab, tf, nx = _list_columns(x, d)
    isempty(cols) || isempty(cols[1]) && throw(ErrorException("All values are NA."))
    if tf
        keep = [i for i in eachindex(names) if names[i] !== :se]
        names = names[keep]; cols = cols[keep]
    end
    nfmt = length(names) - nx        # columns before 'min.pos' are formatted
    out = Vector{Vector{String}}()
    for i in eachindex(names)
        v = cols[i]; nm = String(names[i])
        if i > nfmt
            push!(out, _rformat_col(v isa AbstractVector ? v : collect(v))); continue
        end
        f = if nm in ("pred", "resid"); d.est
        elseif nm == "se"; d.se
        elseif nm in ("ci_lb", "ci_ub", "cr_lb", "cr_ub", "pi_lb", "pi_ub"); d.ci
        elseif nm in ("zval", "tval", "Q", "z", "X2"); d.test
        elseif nm in ("pval", "Qp"); d.pval
        elseif nm in ("I2", "H2"); d.het
        elseif nm == "tau2"; d.var
        else d.est end
        isstring = eltype(v) <: AbstractString
        push!(out, isstring ? String.(v) : [nm == "k" ? _rfmtx(a, 0) : _rfmtx(a, f) for a in v])
    end
    n = length(out[1])
    rn = isempty(slab) ? (n == 1 ? [""] : string.(1:n)) : slab
    println(io)
    nn = length(names)
    _print_frame(io, rn, [i > nn - nx ? String(s) : replace(String(s), "_" => ".") for (i, s) in enumerate(names)], out)   # the X./Z. names are already R's
    println(io)
end

# R: print.vcovmat
function _print_vcovmat(io, V, rn, cn)
    tol = 10 * eps(Float64)
    fmtc(v, dg, flag) = begin
        _isna(v) && return "NA"
        s = _fixed(Float64(v), dg)
        flag && v >= 0 && (s = " " * s)
        s
    end
    # drop0trailing
    drop0(s) = occursin('.', s) ? replace(replace(s, r"0+$" => ""), r"\.$" => "") : s
    xx = [drop0(fmtc(v, 4, true)) for v in V]
    dg = max(0, min(4, maximum(length, vec(xx)) - 3))
    anyneg = any(v -> !_isna(v) && v < 0, V)
    xx = [fmtc(v, dg, anyneg) for v in V]
    for i in eachindex(V)
        !_isna(V[i]) && abs(V[i]) <= tol && (xx[i] = ".")
    end
    println(io)
    cols = [xx[:, j] for j in axes(xx, 2)]
    _print_matrix(io, rn, cn, cols; gap=1)
    println(io)
end

function _print_anova2(io, x; digits=nothing)
    d = _rdigits(digits)
    tt = x isa AnovaWald && get(getfield(x, :extra), :test, "z") in ("knha", "adhoc", "t")
    println(io)
    tp = x.type
    if x.type == "Wald.btt"
        ls = "rma.ls" in x.class_f
        println(io, ls ? "Test of Location Coefficients (coefficient" : "Test of Moderators (coefficient", x.m == 1 ? " " : "s ", _format_btt(x.btt), "):")
        println(io, tt ? _rfmtt(x.QM, "F"; df1=x.QMdf[1], df2=x.QMdf[2], pval=x.QMp, digits=d) : _rfmtt(x.QM, "QM"; df=x.QMdf[1], pval=x.QMp, digits=d))
    elseif x.type == "Wald.att"
        println(io, "Test of Scale Coefficients (coefficient", x.m == 1 ? " " : "s ", _format_btt(x.att), "):")
        println(io, tt ? _rfmtt(x.QS, "F"; df1=x.QSdf[1], df2=x.QSdf[2], pval=x.QSp, digits=d) : _rfmtt(x.QS, "QS"; df=x.QSdf[1], pval=x.QSp, digits=d))
    elseif x.type in ("Wald.Xb", "Wald.Za")
        za = x.type == "Wald.Za"
        print(io, x.m == 1 ? "Hypothesis:" : "Hypotheses:")
        hyp = x.hyp[Symbol("1")]; hyp = hyp isa AbstractString ? [hyp] : hyp
        w = maximum(length, hyp)
        rn = [string(i, ":") for i in 1:x.m]
        rw = maximum(length, rn)
        print(io, repeat(" ", rw), " ", repeat(" ", w), " \n")
        for i in 1:x.m
            print(io, rpad(rn[i], rw), " ", lpad(hyp[i], w), " \n")
        end
        println(io)
        println(io, "Results:")
        est = x.Xb
        cn = ["estimate", "se", tt ? "tval" : "zval"]
        cols = [[_rfmtx(v, d.est) for v in est], [_rfmtx(v, d.se) for v in x.se], [_rfmtx(v, d.test) for v in x.zval]]
        if tt
            ddf = x.ddf
            dfv = [(a isa Missing || _isna(a)) ? NaN : round(Float64(a); digits=2) for a in (ddf isa AbstractVector ? ddf : fill(ddf, x.m))]
            # R prints the column with one common number of decimals (numeric 'dfs' need not be whole)
            nd = maximum([isnan(a) || a == round(a) ? 0 : (10a == round(10a) ? 1 : 2) for a in dfv]; init=0)
            csn = get(getfield(x, :extra), :cs, false) === true   # R: the df of a cluster-robust contrast can be NaN (printed as NaN)
            push!(cn, "df"); push!(cols, [isnan(a) ? (csn ? "NaN" : "NA") : (nd == 0 ? _rnum(a) : Printf.format(Printf.Format("%.$(nd)f"), a)) for a in dfv])
        end
        push!(cn, "pval"); push!(cols, [_rfmtp(v, d.pval) for v in x.pval])
        push!(cn, ""); push!(cols, _sym(x.pval))
        _print_matrix(io, rn, cn, cols; gap=1)
        qv = za ? x.QS : x.QM; qdf = za ? x.QSdf : x.QMdf; qp = za ? x.QSp : x.QMp
        if !(qv isa Missing) && !_isna(qv)
            println(io)
            println(io, x.m == 1 ? "Test of Hypothesis:" : "Omnibus Test of Hypotheses:")
            println(io, tt ? _rfmtt(qv, "F"; df1=qdf[1], df2=qdf[2], pval=qp, digits=d) : _rfmtt(qv, za ? "QS" : "QM"; df=qdf[1], pval=qp, digits=d))
        end
    else  # LRT
        f = d.fit
        cn = ["df", "AIC", "BIC", "AICc", "logLik", "LRT", "pval", "QE", "tau^2", "R^2"]
        ff, fr = x.fit_stats_f, x.fit_stats_r   # ll, dev, AIC, BIC, AICc
        cols = [[string(x.parms_f), string(x.parms_r)],
                [_rfmtx(ff[3], f), _rfmtx(fr[3], f)], [_rfmtx(ff[4], f), _rfmtx(fr[4], f)], [_rfmtx(ff[5], f), _rfmtx(fr[5], f)],
                [_rfmtx(ff[1], f), _rfmtx(fr[1], f)], ["", _rfmtx(x.LRT, d.test)], ["", _rfmtp(x.pval, d.pval)],
                [_rfmtx(x.QE_f, d.test), _rfmtx(x.QE_r, d.test)], [_rfmtx(x.tau2_f, d.var), _rfmtx(x.tau2_r, d.var)],
                ["", _rfmtx(x.R2, d.het; postfix="%")]]
        if _isFE(x.method) || _isna(x.tau2_f) || _isna(x.tau2_r)
            deleteat!(cn, 9); deleteat!(cols, 9)
        end
        # R: the R^2 column is removed for rma.mv and rma.ls models
        if any(c -> c in ("rma.mv", "rma.ls"), x.class_f)
            i = findfirst(==("R^2"), cn); i === nothing || (deleteat!(cn, i); deleteat!(cols, i))
        end
        _print_matrix(io, ["Full", "Reduced"], cn, cols; gap=1)
    end
    println(io)
end

function _print_confint2(io, x; digits=nothing)
    d = _rdigits(digits)
    println(io)
    if x.fixed !== nothing
        rn = isempty(x.fixed_names) ? string.(1:size(x.fixed, 1)) : x.fixed_names
        cols = [[_rfmtx(v, d.est) for v in x.fixed[:, 1]], [_rfmtx(v, d.ci) for v in x.fixed[:, 2]], [_rfmtx(v, d.ci) for v in x.fixed[:, 3]]]
        _print_matrix(io, rn, ["estimate", "ci.lb", "ci.ub"], cols; gap=1)
    end
    if x.random !== nothing
        x.fixed !== nothing && println(io)
        r = x.random
        cols = [[_rfmtx(v, d.var) for v in r[:, 1]], x.lb_sign .* [_rfmtx(v, d.var) for v in r[:, 2]],
                x.ub_sign .* [_rfmtx(v, d.var) for v in r[:, 3]]]
        _print_matrix(io, x.random_names, ["estimate", "ci.lb", "ci.ub"], cols; gap=1)
        # R: message() (so on stderr, as an information here) when both bounds of the interval for tau^2 fall below tau2.min
        if hasproperty(x, :tau2_min) && x.ci_null === true && !isnan(x.tau2_min)
            @info "\nThe upper and lower CI bounds for tau^2 both fall below " * _r_as_character(round(x.tau2_min; digits=4)) *
                  ".\nThe CIs are therefore equal to the null/empty set."
        end
    end
    println(io)
end

# R's print of a plain (unclassed) list whose elements are data frames, matrices or lists: the header of an element is
# "$name" (backticked when the name is not syntactic, e.g. `district/school`), nested names are joined ("$pred$district"),
# each element is followed by a blank line. A data frame is a NamedTuple with a `rownames` field (ranef.rma.mv);
# a matrix without dimnames has "[i,]" row labels (right-justified) and "[,j]" column labels.
_rlist_name(k) = (s = String(k); occursin(r"^[A-Za-z.][A-Za-z0-9._]*$", s) ? s : "`" * s * "`")
_is_frame_nt(v) = v isa NamedTuple && haskey(v, :rownames)
function _is_rlist_of_frames(x::RmaList)
    nt = getfield(x, :nt)
    isempty(nt) && return false
    return all(v -> _is_frame_nt(v) || v isa AbstractMatrix || v === nothing ||
                    (v isa RmaList && getfield(v, :cls) == "list" && _is_rlist_of_frames(v)), values(nt))
end
function _print_rlist(io, x::RmaList, prefix)
    nt = getfield(x, :nt)
    for k in keys(nt)
        hdr = prefix * "\$" * _rlist_name(k)
        println(io, hdr)
        v = nt[k]
        if v isa RmaList
            _print_rlist(io, v, hdr)
            println(io)
        elseif v === nothing
            println(io, "NULL")
            println(io)
        elseif _is_frame_nt(v)
            cn = [replace(String(n), "_" => ".") for n in keys(v) if n !== :rownames]
            cols = [_rformat_num(collect(Float64, v[n])) for n in keys(v) if n !== :rownames]
            _print_matrix(io, String.(v.rownames), cn, cols; gap=1, trail=false)
            println(io)
        else
            nr = size(v, 1)
            rn = ["[" * string(i) * ",]" for i in 1:nr]
            w = maximum(length, rn)
            rn = lpad.(rn, w)
            cols = [_rformat_num(collect(Float64, v[:, j])) for j in axes(v, 2)]
            _print_matrix(io, rn, ["[," * string(j) * "]" for j in axes(v, 2)], cols; gap=1, trail=false)
            println(io)
        end
    end
end

function _print_result(io, x; digits=nothing)
    if digits === nothing
        if x isa Confint; digits = x.digits
        elseif x isa AnovaWald || x isa AnovaLRT; digits = get(getfield(x, :extra), :digits, nothing)
        elseif x isa RmaList; digits = get(getfield(x, :nt), :digits, nothing)
        elseif x isa PredictRma; digits = get(get(_PRED_EXTRA, getfield(x, :pred), (;)), :digits, nothing)
        end
    end
    if x isa AnovaWald || x isa AnovaLRT
        _print_anova2(io, x; digits=digits)
    elseif x isa Confint
        _print_confint2(io, x; digits=digits)
    elseif x isa PredictRma || x isa Leave1outRma || (x isa RmaList && getfield(x, :cls) == "list.rma")
        _print_listrma(io, x; digits=digits)
    elseif x isa RmaList && getfield(x, :cls) == "list.confint.rma"
        nt = getfield(x, :nt)
        println(io)
        ks = [k for k in keys(nt) if k !== :digits]
        for (j, k) in enumerate(ks)
            c = nt[k]; d = _rdigits(digits === nothing ? get(nt, :digits, nothing) : digits)
            r = c.random
            cols = [[_rfmtx(v, d.var) for v in r[:, 1]], c.lb_sign .* [_rfmtx(v, d.var) for v in r[:, 2]], c.ub_sign .* [_rfmtx(v, d.var) for v in r[:, 3]]]
            _print_matrix(io, c.random_names, ["estimate", "ci.lb", "ci.ub"], cols; gap=1)
            j != length(ks) && println(io)
        end
        println(io)
    elseif x isa RmaList && getfield(x, :cls) == "list" && _is_rlist_of_frames(x)
        # ranef.rma.mv: a list of data frames, or list(pred = <that list>, vcov = <list of matrices>)
        _print_rlist(io, x, "")
    elseif x isa RmaList && getfield(x, :cls) == "list"
        # list(pred=..., vcov=...)
        nt = getfield(x, :nt)
        for k in keys(nt)
            println(io, "\$", k)
            v = nt[k]
            if v isa AbstractMatrix
                rn = isempty(nt.pred.slab) ? string.(1:size(v, 1)) : [s == "" ? "1" : string(s) for s in nt.pred.slab]   # slab may hold R's whole-number labels
                _print_vcovmat(io, v, rn, rn)
            else
                _print_result(io, v; digits=digits)
            end
            println(io)
        end
    else
        show(io, MIME"text/plain"(), x)
    end
end
