# SPDX-License-Identifier: GPL-2.0-only
# Julia version of print.fsn(), print.regtest(), print.ranktest(), print.tes(), print.hc.rma.uni(), print.hettest(),
# print.vif.rma() and print.infl.rma.uni() (with the parts of print.list.rma(), .print.vector(), .print.table() and
# .space() they use) from the R package 'metafor' 5.3-4.  Original R code Copyright (C) Wolfgang Viechtbauer.
# The original is GPL (>= 2); this file is distributed with the package under GPL-2.0-only.
#
# Each `rtext_*` function returns the text R's print() writes to the console (no colour styling), including the blank
# lines of R's .space().  The bias and influence functions return plain dictionaries without a class or digits, so the printer is
# chosen by name and `digits` defaults to R's 4.  Differences from R:
#   * rtext_regtest(ret_fit=true) prints the fitted model that regtest() keeps (the rma fit, or the summary of the weighted lm
#     with its coefficient table; a lm with no residual degrees of freedom is not supported).
#   * rtext_vif with a coefficient table needs the full table ("estimate", "se", "zval"/"tval", "df", "pval", "ci.lb",
#     "ci.ub", "rownames"); vif(table=true) stores only estimate and se, so pass a completed table.
#   * R's message("No values to print.") (infonly with no influential study) becomes a @warn and "" is returned.
# Not included by Metafor.jl yet (the integrator adds it); load with Base.include(Metafor, <this file>).

const _TRP_DN = ("est", "se", "test", "pval", "ci", "var", "sevar", "fit", "het")

# R: .get.digits(digits, xdigits, dmiss = FALSE) without the options() overrides
function _trp_digits(xdigits=nothing, digits=nothing)
    res = Dict{String,Float64}(n => 4.0 for n in _TRP_DN)
    for d in (xdigits, digits)
        d === nothing && continue
        if d isa AbstractDict || d isa NamedTuple
            for (k, v) in pairs(d)
                hit = findfirst(n -> startswith(n, String(k)), collect(_TRP_DN))
                hit === nothing || (res[_TRP_DN[hit]] = float(v))
            end
        elseif d isa AbstractVector && length(d) == length(_TRP_DN)
            for (n, v) in zip(_TRP_DN, d)
                res[n] = float(v)
            end
        else
            v = float(d isa AbstractVector ? d[1] : d)
            for n in _TRP_DN
                res[n] = v
            end
        end
    end
    res["pval"] <= 1 && (res["pval"] = 2.0)
    return res
end

_trp_get(x, k, default=nothing) = haskey(x, k) ? x[k] : default
# R: .chkclass(class(x), must = cls) of the print methods; a result is told by the elements that its print method reads
_trp_chk(x, cls, ks...) = (applicable(haskey, x, "digits") && all(k -> haskey(x, k), ks)) ||
    throw(ArgumentError("Argument 'x' must be an object of class \"$cls\"."))
_trp_na(v) = v === nothing || ismissing(v) || (v isa AbstractFloat && isnan(v))
_trp_fx(v, d; flag="") = fmtx(_trp_na(v) ? NaN : float(v); digits=d, flag=flag).values[1]
_trp_fxv(v, d) = String[_trp_fx(z, d) for z in v]
_trp_fp(p, d; equal=false, sep=false) = fmtp(_trp_na(p) ? NaN : float(p); digits=d, equal=equal, sep=sep).values[1]
_trp_paste(v) = v isa Integer ? string(v) : _hrnum(float(v))                 # paste(): 15 significant digits
_trp_sign(v) = v == 0 ? 0.0 : sign(float(v))
_trp_line(io, s) = print(io, s, " \n")                                       # .print.table(): cat(line, "\n")

# cat(<double>): up to 7 significant digits
function _trp_cat(v)
    v = float(v)
    isnan(v) && return "NA"
    isinf(v) && return v > 0 ? "Inf" : "-Inf"
    (isinteger(v) && abs(v) < 1e15) && return string(Int(v))
    return _hrnum(round(v; sigdigits=7))
end

# print(<data frame of strings>, quote = FALSE, right = TRUE, print.gap = gap), blocks of width 80
function _trp_frame(io, rn::Vector{String}, cn::Vector{String}, cols::Vector{Vector{String}}; gap::Int=1)
    nc = length(cn)
    rlabw = maximum(length, rn; init=0)
    w = [max(length(cn[j]), maximum(length, cols[j]; init=0)) for j in 1:nc]
    jmin = 1
    while jmin <= nc
        wd = rlabw; jmax = jmin
        while true
            wd += w[jmax] + gap; jmax += 1
            (jmax <= nc && wd + w[jmax] + gap < _RWIDTH[]) || break
        end
        js = jmin:jmax-1
        _trp_line(io, repeat(" ", rlabw) * join(repeat(" ", gap) * lpad(cn[j], w[j]) for j in js))
        for i in eachindex(rn)
            _trp_line(io, rpad(rn[i], rlabw) * join(repeat(" ", gap) * lpad(cols[j][i], w[j]) for j in js))
        end
        jmin = jmax
    end
end

# .print.vector() followed by .print.table()
function _trp_vector(io, nm::Vector{String}, vals::Vector{String}; gap::Int=2)
    w = [max(length(nm[j]), length(vals[j])) for j in eachindex(nm)]
    g = repeat(" ", gap)
    _trp_line(io, join((lpad(nm[j], w[j]) for j in eachindex(nm)), g))
    _trp_line(io, join((lpad(vals[j], w[j]) for j in eachindex(nm)), g))
end

# format() of a numeric data-frame column: common decimals, 7 significant digits
function _trp_format_num(v)
    dec = 0
    for x in v
        (_trp_na(x) || !isfinite(x) || x == 0) && continue
        s = _hrnum(round(float(x); sigdigits=7))
        occursin('e', s) && continue
        occursin('.', s) && (dec = max(dec, length(split(s, '.')[2])))
    end
    return [_trp_na(x) ? "NA" : isinf(x) ? (x > 0 ? "Inf" : "-Inf") : fmtx(float(x); digits=dec).values[1] for x in v]
end

# make.names(unique = TRUE), as data.frame(check.names = TRUE) applies it
function _trp_make_names(nms)
    out = String[]
    for n in nms
        s = replace(String(n), r"[^A-Za-z0-9._]" => ".")
        (isempty(s) || !occursin(r"^([A-Za-z]|\.(?![0-9]))", s)) && (s = "X" * s)
        push!(out, s)
    end
    seen = Dict{String,Int}()
    for i in eachindex(out)
        s = out[i]
        if haskey(seen, s)
            seen[s] += 1; out[i] = string(s, ".", seen[s])
        else
            seen[s] = 0
        end
    end
    return out
end

# ------------------------------------------------------------------------------------------------- print.fsn
"""
    rtext_fsn(x; digits=nothing) -> String

The text R's `print.fsn()` writes for a result of [`fsn`](@ref).
"""
function rtext_fsn(x; digits=nothing)
    _trp_chk(x, "fsn", "type", "pval", "alpha")
    d = _trp_digits(_trp_get(x, "digits"), digits)
    io = IOBuffer()
    typ = x["type"]; est = _trp_get(x, "est"); pval = x["pval"]; alpha = x["alpha"]; target = _trp_get(x, "target")
    print(io, "\n", "Fail-safe N Calculation Using the ", typ, " Approach", "\n\n")
    if typ in ("Rosenthal", "Binomial")
        print(io, "Observed Significance Level: ", _trp_fp(pval, d["pval"]), "\n")
        print(io, "Target Significance Level:   ", _trp_cat(_rround(alpha, d["pval"])))
    end
    if typ == "Orwin"
        print(io, "Average Effect Size: ", _trp_fx(est, d["est"]), "\n")
        print(io, "Target Effect Size:  ", _trp_fx(target, d["est"]))
    end
    if typ == "Rosenberg"
        fl = (!_trp_na(est) && est < 0) ? " " : ""
        print(io, "Average Effect Size:         ", _trp_fx(est, d["est"]; flag=fl), "\n")
        print(io, "Observed Significance Level: ", fl, _trp_fp(pval, d["pval"]), "\n")
        print(io, "Target Significance Level:   ", fl, _trp_cat(_rround(alpha, d["pval"])))
    end
    if typ == "General"
        efs = _trp_get(x, "est.fsn"); fsnum = x["fsnum"]
        fl = (!_trp_na(est) && est < 0) ? " " : ""
        fr = (!_trp_na(efs) && efs < 0) ? " " : ""
        print(io, "Average Effect Size:         ", _trp_fx(est, d["est"]; flag=fl))
        fsnum > 0 && print(io, " (with file drawer: ", _trp_fx(efs, d["est"]; flag=fr), ")")
        print(io, "\n")
        if !(_trp_get(x, "method") in ("FE", "EE", "CE"))
            print(io, "Amount of Heterogeneity:     ", _trp_fx(x["tau2"], d["var"]; flag=fl))
            fsnum > 0 && print(io, " (with file drawer: ", _trp_fx(x["tau2.fsn"], d["var"]; flag=fr), ")")
            print(io, "\n")
        end
        print(io, "Observed Significance Level: ", fl, _trp_fp(pval, d["pval"]))
        fsnum > 0 && print(io, " (with file drawer: ", fr, _trp_fp(x["pval.fsn"], d["pval"]), ")")
        print(io, "\n")
        if _trp_na(target)
            print(io, "Target Significance Level:   ", fl, _trp_cat(_rround(alpha, d["pval"])))
        else
            print(io, "Target Effect Size:          ", _trp_fx(target, d["est"]; flag=fl))
        end
    end
    ub = something(_trp_get(x, "ub.sign"), "")
    print(io, "\n\n", "Fail-safe N: ", ub, _trp_paste(x["fsnum"]), "\n", "\n")
    return String(take!(io))
end

# ------------------------------------------------------------------------------------------------- print.summary.lm
# R: format(v, digits = digits) of a numeric vector: one common notation, the fewest decimals that show every element to
# `digits` significant digits (fixed unless the scientific form is strictly narrower), as R's formatReal().
function _trp_fmtd(v, digits::Integer)
    out = fill("NA", length(v))
    fin = [i for i in eachindex(v) if !_trp_na(v[i]) && isfinite(v[i])]
    if !isempty(fin)
        neg = false; rgt = 0; mxsl = typemin(Int); mxl = typemin(Int); mxns = 1; mxe = typemin(Int); mne = typemax(Int)
        for i in fin
            x = float(v[i])
            if x == 0
                kp = 0; nsig = 1
            else
                m, e = split(Printf.format(Printf.Format("%." * string(digits - 1) * "e"), abs(x)), 'e')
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
        for i in fin
            out[i] = wF <= wE ? Printf.format(Printf.Format("%." * string(rgt) * "f"), float(v[i])) :
                     Printf.format(Printf.Format("%." * string(d) * "e"), float(v[i]))
        end
    end
    for i in eachindex(v)
        (!_trp_na(v[i]) && isinf(v[i])) && (out[i] = v[i] > 0 ? "Inf" : "-Inf")
    end
    w = maximum(length, out; init=0)
    return [lpad(o, w) for o in out]       # format() pads a vector to a common width
end

# R: format.pval(pv, digits, eps = .Machine$double.eps)
function _trp_formatpval(pv, digits::Integer)
    eps_ = Base.eps(Float64)
    r = fill("", length(pv))
    is0 = [!_trp_na(p) && p < eps_ for p in pv]
    nn = [i for i in eachindex(pv) if !is0[i] && !_trp_na(pv[i])]
    rr = String[]
    if !isempty(nn)
        expo = [floor(log10(pv[i] > 0 ? pv[i] : 1e-50)) for i in nn]
        fixp = [e >= -3 || (e == -4 && digits > 1) for e in expo]
        rr = fill("", length(nn))
        any(fixp) && (rr[fixp] = _trp_fmtd(float.(pv[nn][fixp]), digits))
        any(!, fixp) && (rr[.!fixp] = _trp_fmtd(float.(pv[nn][.!fixp]), digits))
        r[nn] = rr
    end
    if any(is0)
        dg = max(1, digits - 2)
        if !isempty(nn)
            nc = maximum(length, rr)
            (dg > 1 && dg + 6 > nc) && (dg = max(1, nc - 7))
            sep = (dg == 1 && nc <= 6) ? "" : " "
        else
            sep = dg == 1 ? "" : " "
        end
        r[is0] .= string("<", sep, strip(_trp_fmtd([eps_], dg)[1]))
    end
    for i in eachindex(pv)
        _trp_na(pv[i]) && (r[i] = "NA")
    end
    return r
end

# R: print(<named numeric vector>, digits = digits): common width, `cell + " "`, wrapped at 80 columns
function _trp_named_numeric(io, nm::Vector{String}, vals::Vector{String})
    w = maximum(length, vcat(nm, vals); init=0)
    per = max(1, div(80, w + 1))
    for st in 1:per:length(nm)
        js = st:min(st + per - 1, length(nm))
        print(io, join((lpad(nm[j], w) * " " for j in js)), "\n")
        print(io, join((lpad(vals[j], w) * " " for j in js)), "\n")
    end
end

# R: print(summary(lm(yi ~ 0 + X, weights = 1/vi))) with digits = max(3, getOption("digits") - 3) = 4
function _trp_print_summary_lm(io, fit; digits::Integer=4)
    X = fit.model["X"]; yi = fit.model["yi"]; w = fit.weights          # regtest()'s lm object (_diag_lm_wfit in bias.jl)
    n, p = size(X)
    rdf = n - p
    rdf < 1 && throw(ArgumentError("print of a weighted lm with no residual degrees of freedom is not supported."))
    inv = Symmetric(X' * (w .* X)) \ Matrix(1.0 * LinearAlgebra.I, p, p)
    b = inv * (X' * (w .* yi))
    fitted = X * b
    res = yi .- fitted
    rss = sum(w .* res .^ 2); resvar = rss / rdf
    se = sqrt.(resvar .* diag(inv)); tv = b ./ se
    pv = 2 .* ccdf.(TDist(rdf), abs.(tv))
    cn = [string("X", nm) for nm in fit.names]
    wres = sqrt.(w) .* res
    print(io, "\nCall:\nlm(formula = yi ~ 0 + X, weights = 1/vi)\n\n")
    print(io, (maximum(w) - minimum(w)) != 0 ? "Weighted " : "", "Residuals:\n")
    if rdf > 5
        q = [_plot_quantile7(sort(wres), pr) for pr in (0, 0.25, 0.5, 0.75, 1)]
        mx = maximum(abs, q)
        dz = mx > 0 ? max(0.0, (digits + 1) - log10(mx)) : digits + 1.0            # R 4.6: zapsmall(q, digits + 1)
        q = [_rround(z, dz) for z in q]
        _trp_named_numeric(io, ["Min", "1Q", "Median", "3Q", "Max"], _trp_fmtd(q, digits))
    else
        _trp_named_numeric(io, string.(1:n), _trp_fmtd(wres, digits))
    end
    print(io, "\nCoefficients:\n")
    # printCoefmat(): Estimate / Std. Error formatted together, t value to dig.tst decimals, p-values by format.pval()
    dig_tst = max(1, min(5, digits - 1))
    cs = vcat(b, se); acs = filter(z -> isfinite(z) && z != 0, abs.(cs))
    digmin = isempty(acs) ? [1, 1] : [1 + floor(log10(minimum(acs))), 1 + floor(log10(maximum(acs)))]
    rd = max(1, maximum(digits .- digmin))
    csf = _trp_fmtd([_rround(z, rd) for z in cs], digits)
    tf = _trp_fmtd([_rround(z, dig_tst) for z in tv], digits)
    pf_ = _trp_formatpval(pv, dig_tst)
    cols = [csf[1:p], csf[p+1:end], tf, pf_]
    cnm = ["Estimate", "Std. Error", "t value", "Pr(>|t|)"]
    stars = any(<(0.1), pv)
    if stars
        sym = [z <= 0.001 ? "***" : z <= 0.01 ? "**" : z <= 0.05 ? "*" : z <= 0.1 ? "." : " " for z in pv]
        sw = maximum(length, sym)
        push!(cols, [rpad(z, sw) for z in sym]); push!(cnm, "")
    end
    _print_matrix(io, cn, cnm, cols; gap=1, trail=false)
    stars && print(io, "---\nSignif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1\n")
    print(io, "\nResidual standard error: ", strip(_trp_fmtd([round(sqrt(resvar); sigdigits=digits)], 7)[1]), " on ", rdf, " degrees of freedom\n")
    mss = sum(w .* fitted .^ 2)
    r2 = mss / (mss + rss); adj = 1 - (1 - r2) * (n / rdf)
    fstat = (mss / p) / resvar
    pF = ccdf(FDist(p, rdf), fstat)
    g(v) = Printf.format(Printf.Format("%" * string(digits + 1) * "." * string(digits) * "g"), v)     # R: formatC(v, digits=), width digits + 1
    print(io, "Multiple R-squared:  ", g(r2), ",\tAdjusted R-squared:  ", g(adj), " \nF-statistic: ", g(fstat), " on ", p, " and ", rdf,
          " DF,  p-value: ", strip(_trp_formatpval([pF], digits)[1]), "\n\n")
end

# ------------------------------------------------------------------------------------------------- print.regtest
const _TRP_PRED = Dict("sei" => "Predictor: standard error", "vi" => "Predictor: sampling variance",
                       "ni" => "Predictor: sample size", "ninv" => "Predictor: inverse of the sample size",
                       "sqrtni" => "Predictor: square root sample size",
                       "sqrtninv" => "Predictor: inverse of the square root sample size")
const _TRP_LIMIT = Dict("sei" => "Limit Estimate (as sei -> 0):   ", "vi" => "Limit Estimate (as vi -> 0):    ",
                        "ninv" => "Limit Estimate (as ni -> inf):  ", "sqrtninv" => "Limit Estimate (as ni -> inf):  ")

"""
    rtext_regtest(x; digits=nothing, ret_fit=false) -> String

The text R's `print.regtest()` writes for a result of [`regtest`](@ref).
"""
function rtext_regtest(x; digits=nothing, ret_fit=nothing)
    _trp_chk(x, "regtest", "model", "predictor", "zval")
    d = _trp_digits(_trp_get(x, "digits"), digits)
    ret_fit = ret_fit === nothing ? _trp_get(x, "ret.fit") === true : ret_fit      # R: print(x, ret.fit = x$ret.fit)
    io = IOBuffer()
    model = x["model"]; pred = x["predictor"]; zval = x["zval"]; pval = x["pval"]
    ddf = _trp_get(x, "ddf"); est = _trp_get(x, "est")
    print(io, "\n", "Regression Test for Funnel Plot Asymmetry", "\n\n")
    if model == "lm"
        print(io, "Model:     weighted regression with multiplicative dispersion")
    else
        print(io, "Model:     ", _trp_get(x, "method") in ("FE", "EE", "CE") ? "fixed-effects" : "mixed-effects",
              " meta-regression model")
    end
    print(io, "\n", get(_TRP_PRED, pred, ""), "\n")
    if ret_fit
        fit = _trp_get(x, "fit")
        fit === nothing && throw(ArgumentError("This regtest result does not hold the fitted model."))
        print(io, fit isa NamedTuple ? sprint(_trp_print_summary_lm, fit) : rtext(fit))
    else
        print(io, "\n")
    end
    print(io, "Test for Funnel Plot Asymmetry: ")
    flag = (est !== nothing && _trp_sign(zval) != _trp_sign(est)) ? " " : ""
    dg = [d["test"], d["pval"]]
    if _trp_na(ddf)
        print(io, fmtt(zval, "z"; pval=pval, pname="p", format=2, digits=dg, flag=flag).values[1])
    else
        print(io, fmtt(zval, "t"; df=ddf, pval=pval, pname="p", format=2, digits=dg, flag=flag).values[1])
    end
    print(io, "\n")
    if est !== nothing
        print(io, get(_TRP_LIMIT, pred, ""))
        print(io, "b = ", _trp_fx(est, d["est"]; flag=_trp_sign(zval) != _trp_sign(est) ? " " : ""),
              " (CI: ", _trp_fx(x["ci.lb"], d["est"]), ", ", _trp_fx(x["ci.ub"], d["est"]), ")", "\n")
    end
    print(io, "\n")
    return String(take!(io))
end

# ------------------------------------------------------------------------------------------------- print.ranktest
"""
    rtext_ranktest(x; digits=nothing) -> String

The text R's `print.ranktest()` writes for a result of [`ranktest`](@ref).
"""
function rtext_ranktest(x; digits=nothing)
    _trp_chk(x, "ranktest", "tau", "pval")
    d = _trp_digits(_trp_get(x, "digits"), digits)
    return string("\n", "Rank Correlation Test for Funnel Plot Asymmetry", "\n\n", "Kendall's tau = ",
                  _trp_fx(x["tau"], d["est"]), ", p ", _trp_fp(x["pval"], d["pval"]; equal=true, sep=true), "\n", "\n")
end

# ------------------------------------------------------------------------------------------------- print.tes
# R: quantile(x, type = 7), with R's exact interpolation (_plot_quantile7 in plot_r_helpers.jl)
_trp_quantile7(v, p) = _plot_quantile7(float.(collect(v)), p)

"""
    rtext_tes(x; digits=nothing) -> String

The text R's `print.tes()` writes for a result of [`tes`](@ref).
"""
function rtext_tes(x; digits=nothing)
    _trp_chk(x, "tes", "O", "E", "theta")
    d = _trp_digits(_trp_get(x, "digits"), digits)
    io = IOBuffer()
    k = Int(x["k"]); theta = x["theta"]; theta = theta isa AbstractVector ? theta : [theta]
    print(io, "\n", "Test of Excess Significance", "\n\n")
    print(io, "Observed Number of Significant Findings: ", _trp_cat(x["O"]), " (out of ", k, ")", "\n")
    print(io, "Expected Number of Significant Findings: ", _trp_fx(x["E"], d["est"]), "\n")
    print(io, "Observed Number / Expected Number:       ", _trp_fx(x["OEratio"], d["est"]), "\n\n")
    if length(theta) == 1
        print(io, "Estimated Power of Tests (based on theta = ", _trp_fx(theta[1], d["est"]), ")")
    else
        print(io, "Estimated Power of Tests: ")
    end
    print(io, "\n\n")
    pw = float.(collect(x["power"]))
    if k > 5
        vals = [_trp_quantile7(pw, p) for p in (0, 0.25, 0.5, 0.75, 1)]
        nm = ["min", "q1", "median", "q3", "max"]
    else
        vals = pw; nm = [string(i) for i in 1:k]
    end
    _trp_vector(io, nm, _trp_fxv(vals, d["pval"]))
    print(io, "\n")
    print(io, "Test of Excess Significance: ", "p ", _trp_fp(x["pval"], d["pval"]; equal=true, sep=true))
    t = x["test"]
    t == "chi2" && print(io, " (X^2 = ", _trp_fx(x["X2"], d["test"]), ", df = 1)")
    t == "binom" && print(io, " (binomial test)")
    t == "exact" && print(io, " (exact test)")
    print(io, "\n")
    lim = _trp_get(x, "theta.lim")
    if lim !== nothing
        lim = [_trp_na(v) ? NaN : float(v) for v in (lim isa AbstractVector ? lim : [lim])]
        print(io, "Limit Estimate (theta_lim):  ")
        print(io, isnan(lim[1]) ? "not estimable" : _trp_fx(lim[1], d["est"]))
        if length(lim) == 2
            print(io, ", ", isnan(lim[2]) ? "not estimable" : _trp_fx(lim[2], d["est"]))
        end
        if any(!isnan, lim)
            a = float(x["tes.alpha"])
            print(io, " (where p = ", _trp_paste(x["tes.alternative"] == "two.sided" ? a / 2 : a), ")")
        end
        print(io, "\n")
    end
    print(io, "\n")
    return String(take!(io))
end

# ------------------------------------------------------------------------------------------------- print.hc.rma.uni
"""
    rtext_hc(x; digits=nothing) -> String

The text R's `print.hc.rma.uni()` writes for a result of [`hc`](@ref).
"""
function rtext_hc(x; digits=nothing)
    _trp_chk(x, "hc.rma.uni", "tau2.rma", "method.rma")
    d = _trp_digits(_trp_get(x, "digits"), digits)
    sc(v) = v isa AbstractVector ? v[1] : v
    two(a, b, dg) = [_trp_fx(sc(x[a]), dg), _trp_fx(sc(x[b]), dg)]
    cn = ["method", "tau2", "estimate", "se", "ci.lb", "ci.ub"]
    cols = [[string(x["method.rma"]), string(x["method"])], two("tau2.rma", "tau2", d["var"]), two("beta.rma", "beta", d["est"]),
            two("se.rma", "se", d["se"]), two("ci.lb.rma", "ci.lb", d["ci"]), two("ci.ub.rma", "ci.ub", d["ci"])]
    if _trp_na(sc(x["se"]))
        deleteat!(cn, 4); deleteat!(cols, 4)
    end
    io = IOBuffer()
    print(io, "\n")
    _trp_frame(io, ["rma", "hc"], cn, cols; gap=1)
    print(io, "\n")
    return String(take!(io))
end

# ------------------------------------------------------------------------------------------------- print.hettest
const _TRP_HET = Dict("lrt" => "Likelihood ratio test", "wald" => "Wald-type test", "score" => "Score test",
                      "ksn" => "Kolmogorov-Smirnov test (normal)", "ksx2" => "Kolmogorov-Smirnov test (chi-squared)",
                      "adn" => "Anderson-Darling test (normal)", "adx2" => "Anderson-Darling test (chi-squared)")

"""
    rtext_hettest(x; digits=nothing) -> String

The text R's `print.hettest()` writes for a result of [`hettest`](@ref).
"""
function rtext_hettest(x; digits=nothing)
    _trp_chk(x, "hettest", "test", "statistic", "boot")
    d = _trp_digits(_trp_get(x, "digits"), digits)
    io = IOBuffer()
    tests = x["test"] isa AbstractString ? [x["test"]] : x["test"]
    vv(v) = v isa AbstractVector ? v : [v]
    boot = vv(x["boot"]); stat = vv(x["statistic"]); df = vv(x["df"]); pval = vv(x["pval"])
    sboot = _trp_get(x, "statistic.boot")
    for (j, t) in enumerate(tests)
        print(io, "\n", "Test for Heteroscedastic Heterogeneity", "\n\n")
        print(io, "Estimation method: ", x["method"] == "ML" ? "Maximum likelihood" : "Restricted maximum likelihood", "\n")
        print(io, "Test type:         ", _TRP_HET[t], "\n")
        if boot[j]
            col = sboot isa AbstractMatrix ? sboot[:, j] : sboot[j]
            print(io, "Bootstrapping:     Yes (", count(!isnan, col), "/", _trp_paste(x["iter"]), " iterations)")
        else
            print(io, "Bootstrapping:     No")
        end
        print(io, "\n\n")
        p = _trp_fp(pval[j], d["pval"]; equal=true, sep=true)
        if t in ("lrt", "wald", "score")
            print(io, "X^2(df = ", _trp_paste(df[j]), ") = ", _trp_fx(stat[j], d["test"]), ", p ", p)
        else
            print(io, "statistic = ", _trp_fx(stat[j], d["test"]), ", p ", p)
        end
        print(io, "\n", "\n")
    end
    return String(take!(io))
end

# ------------------------------------------------------------------------------------------------- print.vif.rma
"""
    rtext_vif(x; digits=nothing, num=false) -> String

The text R's `print.vif.rma()` writes for a result of [`vif`](@ref).
"""
function rtext_vif(x; digits=nothing, num::Bool=false)
    _trp_chk(x, "vif.rma")
    d = _trp_digits(_trp_get(x, "digits"), digits)
    if haskey(x, "alpha") && x["alpha"] isa AbstractDict
        return string("\n", "Location Coefficients:\n", rtext_vif(x["beta"]; digits=d, num=num),
                      "Scale Coefficients:\n", rtext_vif(x["alpha"]; digits=d, num=num))
    end
    io = IOBuffer()
    items = x["vif"]
    prop = _trp_get(x, "prop"); hassim = _trp_get(x, "sim") !== nothing
    print(io, "\n")
    if _trp_get(x, "bttspec") === true || _trp_get(x, "attspec") === true
        if length(items) == 1
            it = items[1]
            if it["m"] == 1
                print(io, "Collinearity Diagnostics (coefficient ", it["coefs"], "):\n")
                print(io, "VIF = ", _trp_fx(it["vif"], d["est"]), ", SIF = ", _trp_fx(it["sif"], d["est"]))
            else
                print(io, "Collinearity Diagnostics (coefficients ", it["coefs"], "):\n")
                print(io, "GVIF = ", _trp_fx(it["vif"], d["est"]), ", GSIF = ", _trp_fx(it["sif"], d["est"]))
            end
            hassim && print(io, ", prop = ", _trp_fx(prop[1], 2))
            print(io, "\n")
        else
            cn = ["spec", "coefs", "m", "vif", "sif"]
            cols = [String[string(it["spec"]) for it in items], String[string(it["coefs"]) for it in items],
                    String[_trp_paste(it["m"]) for it in items], _trp_fxv([it["vif"] for it in items], d["est"]),
                    _trp_fxv([it["sif"] for it in items], d["est"])]
            if hassim
                push!(cn, "prop"); push!(cols, _trp_fxv(prop, 2))
            end
            if all(s -> !isempty(s) && s[1] in "123456789", cols[1])
                deleteat!(cn, 1); deleteat!(cols, 1)
            end
            _trp_frame(io, [string(i) for i in eachindex(items)], cn, cols; gap=1)
        end
    else
        vifs = Float64[it["vif"] for it in items]; sifs = Float64[it["sif"] for it in items]
        vn = String[string(n) for n in something(_trp_get(x, "names"), [it["coefname"] for it in items])]
        tab = _trp_get(x, "table")
        if tab === nothing
            if !hassim
                _trp_vector(io, vn, _trp_fxv(vifs, d["est"]))
            else
                _trp_frame(io, vn, ["vif", "prop"], [_trp_fxv(vifs, d["est"]), _trp_fxv(prop, 2)]; gap=2)
            end
        else
            miss = [k for k in ("estimate", "se", "pval", "ci.lb", "ci.ub", "rownames") if !haskey(tab, k)]
            isempty(miss) || throw(ArgumentError("print.vif.rma needs the full coefficient table; missing: " * join(miss, ", ")))
            est = float.(collect(tab["estimate"]))
            pv = prop === nothing ? nothing : collect(prop)
            if length(vifs) != length(est)
                vifs = [NaN; vifs]; sifs = [NaN; sifs]
                pv === nothing || (pv = [NaN; pv])
            end
            fpv = String[_trp_fp(p, d["pval"]) for p in tab["pval"]]
            if _trp_get(x, "test") in ("knha", "adhoc", "t")
                cn = ["estimate", "se", "tval", "df", "pval", "ci.lb", "ci.ub", "vif", "sif"]
                cols = [_trp_fxv(est, d["est"]), _trp_fxv(tab["se"], d["se"]), _trp_fxv(tab["tval"], d["test"]),
                        _trp_format_num([_rround(v, 2) for v in tab["df"]]), fpv, _trp_fxv(tab["ci.lb"], d["ci"]),
                        _trp_fxv(tab["ci.ub"], d["ci"]), _trp_fxv(vifs, d["est"]), _trp_fxv(sifs, d["est"])]
            else
                cn = ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub", "vif", "sif"]
                cols = [_trp_fxv(est, d["est"]), _trp_fxv(tab["se"], d["se"]), _trp_fxv(tab["zval"], d["test"]), fpv,
                        _trp_fxv(tab["ci.lb"], d["ci"]), _trp_fxv(tab["ci.ub"], d["ci"]), _trp_fxv(vifs, d["est"]),
                        _trp_fxv(sifs, d["est"])]
            end
            rn = String[string(r) for r in tab["rownames"]]
            if hassim
                push!(cn, "prop"); push!(cols, _trp_fxv(pv, 2))
            end
            if num
                w = length(string(length(rn)))
                rn = [string(lpad(string(i), w), ") ", r) for (i, r) in enumerate(rn)]
            end
            _trp_frame(io, rn, cn, cols; gap=1)
        end
    end
    print(io, "\n")
    return String(take!(io))
end

# ------------------------------------------------------------------------------------------------- print.infl.rma.uni
const _TRP_LISTDIG = Dict("pred" => "est", "resid" => "est", "se" => "se", "ci.lb" => "ci", "ci.ub" => "ci", "cr.lb" => "ci",
                          "cr.ub" => "ci", "pi.lb" => "ci", "pi.ub" => "ci", "zval" => "test", "tval" => "test", "Q" => "test",
                          "z" => "test", "X2" => "test", "pval" => "pval", "Qp" => "pval", "I2" => "het", "H2" => "het",
                          "tau2" => "var")

# R: print.list.rma() for a list without 'method' / 'transf' elements; nothing when no row is selected
function _trp_listrma(io, names, cols, slab, d; select=nothing, rmspace::Bool=false)
    names = _trp_make_names(names)
    out = Vector{String}[]
    for (nm, v) in zip(names, cols)
        if eltype(v) <: AbstractString || eltype(v) <: Bool || eltype(v) <: Integer
            push!(out, String[v_ isa Bool ? (v_ ? "TRUE" : "FALSE") : string(v_) for v_ in v])
        elseif haskey(_TRP_LISTDIG, nm)
            push!(out, _trp_fxv(v, d[_TRP_LISTDIG[nm]]))
        elseif nm == "k"
            push!(out, _trp_fxv(v, 0))
        else
            push!(out, _trp_fxv(v, d["est"]))
        end
    end
    rn = String[string(s) for s in slab]
    isempty(rn) && throw(ArgumentError("All values are NA."))
    if select !== nothing
        idx = findall(select)
        out = [c[idx] for c in out]; rn = rn[idx]
        if isempty(rn)
            @warn "No values to print."
            return false
        end
    end
    print(io, "\n")
    _trp_frame(io, rn, names, out; gap=1)
    rmspace || print(io, "\n")
    return true
end

"""
    rtext_listrma_pd(p; digits=nothing, rmspace=false) -> String

The text R's `print.list.rma()` writes for a list.rma result that is held as an ordered dictionary (the elements before
`slab` are the columns, `slab` the row names), such as `dfbetas()` of an `rma_uni` fit.
"""
function rtext_listrma_pd(p; digits=nothing, rmspace::Bool=false)
    (applicable(haskey, p, "slab") && haskey(p, "slab")) || throw(ArgumentError("Argument 'x' must be an object of class \"list.rma\"."))
    ks = String[k for (k, _) in p]
    nm = ks[1:findfirst(==("slab"), ks)-1]
    io = IOBuffer()
    _trp_listrma(io, nm, Any[p[k] for k in nm], p["slab"], _trp_digits(_trp_get(p, "digits"), digits); rmspace=rmspace)
    return String(take!(io))
end

"""
    rtext_infl(x; digits=nothing, infonly=false) -> String

The text R's `print.infl.rma.uni()` writes for a result of [`influence`](@ref).
"""
function rtext_infl(x; digits=nothing, infonly::Bool=false)
    _trp_chk(x, "infl.rma.uni", "inf", "dfbs", "is.infl")
    d = _trp_digits(_trp_get(x, "digits"), digits)
    inf = x["inf"]; dfbs = x["dfbs"]
    skip = ("slab", "digits", "select")
    okeys(p) = String[k for (k, _) in p]           # iteration keeps R's element order (PropDict)
    dnames = [k for k in okeys(dfbs) if !(k in skip)]
    sel = infonly ? [!ismissing(v) && v == 1 for v in x["is.infl"]] : nothing      # R: NA is not selected
    io = IOBuffer()
    keys_ = ["rstudent", "dffits", "cook.d", "cov.r", "tau2.del", "QE.del", "hat", "weight"]
    if Int(x["p"]) == 1
        nm = [keys_; "dfbs"; "inf"]
        cols = Any[[inf[k] for k in keys_]; [dfbs[dnames[1]]]; [inf["inf"]]]
        _trp_listrma(io, nm, cols, inf["slab"], d; select=sel)
    else
        inames = [k for k in okeys(inf) if !(k in skip)]
        print(io, "\$inf\n")
        _trp_listrma(io, inames, Any[inf[k] for k in inames], inf["slab"], d; select=sel, rmspace=true)
        print(io, "\n", "\$dfbs\n")
        _trp_listrma(io, dnames, Any[dfbs[k] for k in dnames], dfbs["slab"], d; select=sel, rmspace=true)
        print(io, "\n")
    end
    return String(take!(io))
end
