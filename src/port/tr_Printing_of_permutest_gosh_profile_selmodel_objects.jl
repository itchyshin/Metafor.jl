# SPDX-License-Identifier: GPL-2.0-only
#
# Julia version of print.permutest.rma.uni() (print.permutest.rma.uni.r, incl. its permutest.rma.ls branches),
# print.gosh.rma() (print.gosh.rma.r), print.profile.rma() (print.profile.rma.r) and the "rma.uni.selmodel" branch of
# print.rma.uni() (print.rma.uni.r) from the R package 'metafor' 5.3-4, with the helpers .get.footsym(), .addfootsym(),
# .print.vector() (misc.func.hidden.r) and R's format() of numbers (formatReal, digits = 7).
# Original R code Copyright (C) Wolfgang Viechtbauer; the original is GPL (>= 2); this file is distributed with the package under GPL-2.0-only.
#
# Entry points return the console text R prints (no colour styling); R's paste(capture.output(print(x)), collapse="\n")
# is the returned string without its final newline:
#   rtext_permutest(x; digits, signif_stars, signif_legend, num, legend, beta_names, alpha_names)
#   rtext_gosh(g; digits)            g: the NamedTuple of gosh_data (res, fit, method, digits?)
#   rtext_profile(p)                 p: a profile Dict (single component, or Dict("parts" => [...], "comps" => n))
#   rtext_selmodel(x; digits, showfit, signif_stars, signif_legend, num, legend)
#   format_real(v; digits=7)         R's format() of a numeric vector
# Objects are read by property (R names with '.' -> '_'), so NamedTuples with those fields work as well as the
# package's structs. Julia's profile Dicts are unordered: the profiled column is the first key present among
# ("tau2", "tau", "sigma2", "rho", "gamma2", "phi", "alpha", "delta") (R: x[1]), the second is "ll" (R: x[2]).
# Include inside Metafor after print_s5.jl, print_rma.jl and plot_utils.jl (uses _rfmtx, _rfmtp, _rfmtt, _rsignif,
# _rline, _print_matrix, _print_vector, _print_named, _rformat_num, _format_btt, _rnum, _fixed, _isFE,
# _SIGNIF_LEGEND, _RDIGITS). Export names (for the integrator): rtext_permutest, rtext_gosh, rtext_profile,
# rtext_selmodel, format_real.

using Printf: @sprintf

const _TR_FOOTSYM = ("¹", "1)", "²", "2)", "³", "3)")    # R: .get.footsym() default
const _TR_PROFCOLS = ("tau2", "tau", "sigma2", "rho", "gamma2", "phi", "alpha", "delta")

_trget(x, s::Symbol, default=nothing) = hasproperty(x, s) ? getproperty(x, s) : default
_trf(v) = (v === nothing || v isa Missing) ? NaN : Float64(v)
_trvec(v) = v === nothing ? Float64[] : [_trf(z) for z in (v isa AbstractArray ? vec(v) : [v])]

# R: .get.digits(digits = digits, xdigits = x$digits): the object's digits, then the requested ones
function _trdigits(xd, d)
    nt(z) = z === nothing ? nothing : z isa Integer ? z : z isa AbstractDict ?
        NamedTuple{Tuple(Symbol.(collect(keys(z))))}(Tuple(Int.(values(z)))) : z isa NamedTuple ? z :
        z isa AbstractVector ? Int(first(z)) : Int(z)
    r = _RDIGITS
    for z in (nt(xd), nt(d))
        z === nothing && continue
        r = z isa Integer ? map(_ -> Int(z), _RDIGITS) : merge(r, NamedTuple{Tuple(k for k in keys(z) if k in keys(_RDIGITS))}(
            Tuple(z[k] for k in keys(z) if k in keys(_RDIGITS))))
    end
    r.pval <= 1 ? merge(r, (pval=2,)) : r
end

# R: ddd$legend -- nothing gives the default, NaN / missing gives FALSE, else isTRUE()
_trlegend(l, default::Bool) = l === nothing ? default : (l isa Missing || (l isa AbstractFloat && isnan(l))) ? false : l === true

# R: .addfootsym(x, cols, footsym): the symbol is appended to the column names and a space to the cells
function _traddfoot!(cn, cols, idx, sym)
    for j in idx
        cn[j] = cn[j] * sym
        cols[j] = [s * " " for s in cols[j]]
    end
end

function _trnumrn(rn, num::Bool)
    num || return rn
    w = length(string(length(rn)))
    [string(lpad(string(i), w), ") ", r) for (i, r) in enumerate(rn)]
end

function _trtable(io, cn, cols, rn, onerow::Bool)
    onerow ? _print_vector(io, cn, [c[1] for c in cols]) : _print_matrix(io, rn, cn, cols; gap=2)
end

function _trdfcol(ddf, n)
    v = round.(_trvec(ddf); digits=2)
    _rformat_num(length(v) == 1 ? fill(v[1], n) : v)
end

function _trcoefcols(est, se, zval, ddf, pval, cil, ciu, d, tt::Bool)
    cn = ["estimate", "se", tt ? "tval" : "zval"]
    cols = [[_rfmtx(v, d.est) for v in est], [_rfmtx(v, d.se) for v in se], [_rfmtx(v, d.test) for v in zval]]
    tt && (push!(cn, "df"); push!(cols, _trdfcol(ddf, length(est))))
    append!(cn, ["pval", "ci.lb", "ci.ub"])
    append!(cols, [[_rfmtp(v, d.pval) for v in pval], [_rfmtx(v, d.ci) for v in cil], [_rfmtx(v, d.ci) for v in ciu]])
    cn, cols
end

function _trnames(x, s::Symbol, n::Int)
    nm = _trget(x, s)
    # `coefnames` is an internal field of the permutest result (not in propertynames), so it is read directly
    nm === nothing && s === :beta_names && (nm = try getproperty(x, :coefnames) catch; nothing end)
    nm isa AbstractString && (nm = [nm])
    nm === nothing ? (n == 1 ? ["intrcpt"] : ["X$j" for j in 1:n]) : String[string(z) for z in nm]
end

_trlegendtext(io, signif_legend::Bool) = (signif_legend && print(io, "\nSignif. codes:  ", _SIGNIF_LEGEND, "\n"))

# ---------------------------------------------------------------- formatReal

# R: scientific() in format.c -- (kpower, nsig) of |x| rounded to `digits` significant digits
function _trscientific(x::Float64, digits::Int)
    x == 0 && return 0, 1
    s = @sprintf("%.*e", digits - 1, abs(x))
    mant, ex = split(s, "e")
    sig = rstrip(replace(mant, "." => ""), '0')
    parse(Int, ex), max(1, length(sig))
end

# the profile stores R's NA as NaN
_na_of_nan(v) = [z isa Real && isnan(z) ? missing : z for z in (v isa AbstractArray ? vec(v) : [v])]

"""
    format_real(v; digits=7) -> Vector{String}

R's `format()` of a numeric vector (formatReal with `digits` significant digits, scipen 0): fixed notation with a common
number of decimals unless scientific notation is narrower; `missing` (R: NA) as "NA", NaN as "NaN"; all strings padded to a
common width.
"""
function format_real(vals; digits::Int=7)
    v = _trvec(vals)
    isna = Bool[z === missing || z === nothing for z in (vals isa AbstractArray ? vec(vals) : [vals])]
    fin = filter(isfinite, v)
    naflag = any(isnan, v)
    nanw = any(i -> isnan(v[i]) && !isna[i], eachindex(v)) ? 3 : 2     # width of "NaN" or "NA"
    fixed, rgt, dsci = true, 0, 0
    if !isempty(fin)
        neg = any(<(0), fin)
        mxsl, mxe, mne, mxns = typemin(Int), typemin(Int), typemax(Int), 1
        for z in fin
            kp, nsig = _trscientific(z, digits)
            left = kp + 1
            sleft = (z < 0) + (left > 0 ? left : 1)
            mxsl = max(mxsl, sleft); rgt = max(rgt, max(0, nsig - kp - 1))
            mxe = max(mxe, kp); mne = min(mne, kp); mxns = max(mxns, nsig)
        end
        wF = mxsl + rgt + (rgt != 0)
        e = (mxe >= 100 || mne <= -100) ? 2 : 1
        dsci = mxns - 1
        wE = neg + (dsci > 0) + dsci + 4 + e
        fixed = wF <= wE
    end
    out = [isnan(z) ? (isna[i] ? "NA" : "NaN") : isinf(z) ? (z > 0 ? "Inf" : "-Inf") : fixed ? _fixed(z, rgt) : @sprintf("%.*e", dsci, z)
           for (i, z) in enumerate(v)]
    w = maximum(length, out; init=naflag ? nanw : 0)
    [lpad(s, w) for s in out]
end

# ---------------------------------------------------------------- print.permutest.rma.uni

"""
    rtext_permutest(x; digits=nothing, signif_stars=true, signif_legend=signif_stars, num=false, legend=nothing,
                    beta_names=nothing, alpha_names=nothing) -> String

Translation of R's `print.permutest.rma.uni()` for `permutest` results of rma.uni and rma.ls fits. `legend` is R's `...`
argument (`nothing` = default TRUE, `NaN` = FALSE). `beta_names` / `alpha_names` give the coefficient names when the
object does not carry them (R: `rownames(x\$beta)`).
"""
function rtext_permutest(x; digits=nothing, signif_stars::Bool=true, signif_legend=nothing, num::Bool=false, legend=nothing,
                         beta_names=nothing, alpha_names=nothing)
    (x isa PermutestRmaUni || x isa AbstractDict || x isa NamedTuple) ||
        throw(ArgumentError("Argument 'x' must be an object of class \"permutest.rma.uni\"."))
    sl = signif_legend === nothing ? signif_stars : Bool(signif_legend)
    d = _trdigits(_trget(x, :digits), digits)
    isls = _trget(x, :alpha) !== nothing
    leg = _trlegend(legend, true)
    fs = _TR_FOOTSYM                  # R re-reads .get.footsym() after the legend = NA branch, so NA keeps the symbols
    tt = x.test in ("knha", "adhoc", "t")
    io = IOBuffer()
    println(io)
    skipb = _trget(x, :skip_beta, false)
    if !x.int_only
        print(io, "Test of ", isls ? "Location Coefficients" : "Moderators", " (coefficient", x.m == 1 ? " " : "s ",
              _format_btt(collect(x.btt)), "):", skipb ? "" : fs[1], "\n")
        qmdf = collect(x.QMdf)
        print(io, tt ? _rfmtt(x.QM, "F"; pval=x.QMp, digits=d, df1=qmdf[1], df2=qmdf[2]) :
                       _rfmtt(x.QM, "QM"; pval=x.QMp, digits=d, df=qmdf[1]), "\n\n")
    end
    beta = _trvec(x.beta)
    cn, cols = _trcoefcols(beta, _trvec(x.se), _trvec(x.zval), _trget(x, :ddf, NaN), _trvec(x.pval), _trvec(x.ci_lb),
                           _trvec(x.ci_ub), d, tt)
    pc = tt ? 5 : 4
    (!skipb && fs[1] != "") && _traddfoot!(cn, cols, [pc], fs[1])
    (_trget(x, :permci, false) && fs[1] != "") && _traddfoot!(cn, cols, [pc + 1, pc + 2], fs[1])
    rn = beta_names === nothing ? _trnames(x, :beta_names, length(beta)) : String.(beta_names)
    signif_stars && (push!(cn, ""); push!(cols, [_rsignif(v) for v in _trvec(x.pval)]))
    print(io, isls ? "Model Results (Location):" : "Model Results:", "\n\n")
    _trtable(io, cn, cols, _trnumrn(rn, num), x.int_only)
    if isls
        println(io)
        zio = x.Z_int_only
        skipa = _trget(x, :skip_alpha, false)
        if !zio
            att = collect(x.att)
            ma = _trget(x, :m_alpha, length(att))
            print(io, "Test of Scale Coefficients (coefficient", ma == 1 ? " " : "s ", _format_btt(att), "):",
                  skipa ? "" : fs[1], "\n")
            qsdf = collect(x.QSdf)
            print(io, tt ? _rfmtt(x.QS, "F"; pval=x.QSp, digits=d, df1=qsdf[1], df2=qsdf[2]) :
                           _rfmtt(x.QS, "QS"; pval=x.QSp, digits=d, df=qsdf[1]), "\n\n")
        end
        alpha = _trvec(x.alpha)
        cn, cols = _trcoefcols(alpha, _trvec(x.se_alpha), _trvec(x.zval_alpha), _trget(x, :ddf_alpha, NaN),
                               _trvec(x.pval_alpha), _trvec(x.ci_lb_alpha), _trvec(x.ci_ub_alpha), d, tt)
        (!skipa && fs[1] != "") && _traddfoot!(cn, cols, [pc], fs[1])
        rn = alpha_names === nothing ? _trnames(x, :alpha_names, length(alpha)) : String.(alpha_names)
        signif_stars && (push!(cn, ""); push!(cols, [_rsignif(v) for v in _trvec(x.pval_alpha)]))
        print(io, "Model Results (Scale):\n\n")
        _trtable(io, cn, cols, _trnumrn(rn, num), zio)
    end
    (sl || leg) && print(io, "\n---")
    _trlegendtext(io, sl)
    if leg
        println(io)
        if isls
            print(io, fs[2], " p-values based on permutation testing")
        else
            print(io, fs[2], " p-value", x.int_only ? "" : "s", _trget(x, :permci, false) ? " and CI bounds" : "",
                  " based on permutation testing")
        end
        println(io)
    end
    println(io)
    String(take!(io))
end

# ---------------------------------------------------------------- print.gosh.rma

# R: quantile(v, p, na.rm = TRUE), type 7, with R's exact interpolation (_plot_quantile7 in plot_r_helpers.jl)
function _trq7(v, p)
    s = filter(!isnan, v)
    isempty(s) && return NaN
    return _plot_quantile7(s, p)
end

"""
    rtext_gosh(g; digits=nothing) -> String

Translation of R's `print.gosh.rma()`; `g` has `res` (NamedTuple or ordered collection of columns), `fit`, `method` and
optionally `digits`.
"""
function rtext_gosh(g; digits=nothing)
    (hasproperty(g, :res) && hasproperty(g, :fit) && hasproperty(g, :method)) ||
        throw(ArgumentError("Argument 'x' must be an object of class \"gosh.rma\"."))
    d = _trdigits(_trget(g, :digits), digits)
    res = g.res
    cn = String[string(k) for k in keys(res)]
    fit = collect(Bool, g.fit)
    io = IOBuffer()
    print(io, "\n", "Model fits attempted: ", length(fit), "\n", "Model fits succeeded: ", count(fit), "\n\n")
    rows = Vector{Vector{String}}()
    for k in keys(res)
        v = _trvec(res[k]); nn = filter(!isnan, v)
        st = isempty(nn) ? fill(NaN, 6) : [sum(nn) / length(nn), minimum(nn), _trq7(v, 0.25), _trq7(v, 0.5), _trq7(v, 0.75),
                                           maximum(nn)]
        push!(rows, [_rfmtx(s, d.est) for s in st])
    end
    rn = copy(cn)
    length(cn) == 6 && (rn[2] = "Q")
    if length(cn) > 6
        rows = [rows[1:5]; [fill("", 6)]; rows[6:end]]
        rn = [rn[1:5]; ""; rn[6:end]]
    end
    if _isFE(g.method)
        deleteat!(rows, 5); deleteat!(rn, 5)
    end
    _print_matrix(io, rn, ["mean", "min", "q1", "median", "q3", "max"], [[r[j] for r in rows] for j in 1:6]; gap=1)
    println(io)
    String(take!(io))
end

# ---------------------------------------------------------------- print.profile.rma

function _trframe2(io, p)
    k1 = if hasproperty(p, :names) && !(p isa AbstractDict)
        p.names[1]
    else
        ks = p isa AbstractDict ? collect(keys(p)) : String.(string.(collect(keys(p))))
        i = findfirst(in(ks), _TR_PROFCOLS)
        i === nothing && throw(ArgumentError("rtext_profile: no profiled component found"))
        _TR_PROFCOLS[i]
    end
    get_(k) = p isa AbstractDict ? p[k] : getproperty(p, Symbol(k))
    c1, c2 = format_real(_na_of_nan(get_(k1))), format_real(_na_of_nan(get_("ll")))     # the profile stores R's NA as NaN
    rn = [string(i) for i in eachindex(c1)]
    w = maximum(length, rn; init=0)
    cols = [c1, c2]; cn = [k1, "ll"]
    wc = [max(length(cn[j]), maximum(length, cols[j]; init=0)) for j in 1:2]
    println(io, repeat(" ", w), join(" " * lpad(cn[j], wc[j]) for j in 1:2))
    for i in eachindex(rn)
        println(io, rpad(rn[i], w), join(" " * lpad(cols[j][i], wc[j]) for j in 1:2))
    end
end

"""
    rtext_profile(p) -> String

Translation of R's `print.profile.rma()`: `data.frame(x[1], x[2])` (the profiled component and `ll`) for one component, the
list of such data frames (`[[1]]`, `[[2]]`, ...) for several.
"""
function rtext_profile(p)
    (p isa AbstractDict || p isa ProfileRma) || throw(ArgumentError("Argument 'x' must be an object of class \"profile.rma\"."))
    io = IOBuffer()
    comps = p["comps"]
    if comps == 1
        _trframe2(io, haskey(p, "parts") ? p["parts"][1] : p)
    else
        nms = get(p, "part_names", nothing)
        for (i, q) in enumerate(p["parts"])
            nm = nms === nothing || i > length(nms) ? nothing : nms[i]
            println(io, nm === nothing || nm == "" ? "[[$i]]" : "\$" * nm)
            _trframe2(io, q)
            println(io)
        end
    end
    String(take!(io))
end

# ---------------------------------------------------------------- print.rma.uni, model "rma.uni.selmodel"

function _trptable(pt)
    pt isa AbstractDict && haskey(pt, "names") && return String.(pt["names"]), Int.(pt["k"])
    pt isa AbstractDict && return String.(collect(keys(pt))), Int.(collect(values(pt)))
    String[string(first(q)) for q in pt], Int[last(q) for q in pt]
end

"""
    rtext_selmodel(x; digits=nothing, showfit=false, signif_stars=true, signif_legend=signif_stars, num=false,
                   legend=nothing) -> String

Translation of R's `print.rma.uni()` for a selection model (`model == "rma.uni.selmodel"`), i.e. the rma.uni output plus the
LRT for tau^2, the test of the selection model parameters and the table of the delta estimates.
"""
function rtext_selmodel(x; digits=nothing, showfit::Bool=false, signif_stars::Bool=true, signif_legend=nothing,
                        num::Bool=false, legend=nothing)
    # R: print.rma.uni() prints an ordinary rma.uni (or location-scale) fit too; legend applies to selection models only
    (x isa RmaUni || x isa RmaLs) &&
        return rtext(x; digits=digits, showfit=showfit, signif_stars=signif_stars, signif_legend=signif_legend, num=num)
    (x isa RmaUniSelmodel || x isa NamedTuple || x isa AbstractDict) || throw(ArgumentError("Argument 'x' must be an object of class \"rma.uni\"."))
    sl = signif_legend === nothing ? signif_stars : Bool(signif_legend)
    d = _trdigits(_trget(x, :digits), digits)
    leg = _trlegend(legend, false)
    fe = _isFE(x.method)
    io_ = x.int_only
    t2fix = _trget(x, :tau2_fix, false) === true
    io = IOBuffer()
    println(io)
    if fe
        print(io, io_ ? (x.method == "FE" ? "Fixed-Effects Model" : x.method == "EE" ? "Equal-Effects Model" : "Common-Effects Model") :
                  "Fixed-Effects with Moderators Model", " (k = ", x.k, ")")
    else
        print(io, io_ ? "Random-Effects Model" : "Mixed-Effects Model", " (k = ", x.k, "; ",
              t2fix ? "user-specified tau^2 value)" : string("tau^2 estimator: ", x.method, ")"))
    end
    println(io)
    if showfit
        fsx = x.fit_stats
        fs = x.method == "REML" ? (fsx isa AbstractDict ? fsx["REML"] : fsx.REML) : (fsx isa AbstractDict ? fsx["ML"] : fsx.ML)
        println(io)
        _print_named(io, ["logLik", "deviance", "AIC", "BIC", "AICc"], [_rfmtx(_trf(v), d.fit) for v in fs])
    end
    println(io)
    I2 = _trf(_trget(x, :I2, NaN)); H2 = _trf(_trget(x, :H2, NaN)); R2 = _trget(x, :R2)
    R2 isa Missing && (R2 = nothing)
    eps10 = eps(Float64) * 10
    if !fe
        tau2 = _trf(x.tau2); se2 = _trf(_trget(x, :se_tau2, NaN))
        spec = t2fix ? "specified" : "estimated"
        sev = isnan(se2) ? "" : string(" (SE = ", _rfmtx(se2, d.sevar), ")")
        have = !isnan(I2) || !isnan(H2)
        if io_
            print(io, "tau^2 (", spec, " amount of total heterogeneity): ", _rfmtx(tau2, d.var; thresh=eps10), sev, "\n")
            print(io, "tau (square root of ", spec, " tau^2 value):      ", _rfmtx(sqrt(max(tau2, 0.0)), d.var; thresh=eps10), "\n")
        else
            print(io, "tau^2 (", spec, " amount of residual heterogeneity):", have ? "     " : " ",
                  _rfmtx(tau2, d.var; thresh=eps10), sev, "\n")
            print(io, "tau (square root of ", spec, " tau^2 value):", have ? "             " : "         ",
                  _rfmtx(sqrt(max(tau2, 0.0)), d.var; thresh=eps10), "\n")
        end
    end
    if io_
        isnan(I2) || print(io, "I^2 (total heterogeneity / total variability):   ", _rfmtx(I2, 2; postfix="%"), "\n")
        (isnan(H2) || isinf(H2)) || print(io, "H^2 (total variability / sampling variability):  ", _rfmtx(H2, 2), "\n")
    else
        isnan(I2) || print(io, "I^2 (residual heterogeneity / unaccounted variability): ", _rfmtx(I2, 2; postfix="%"), "\n")
        (isnan(H2) || isinf(H2)) || print(io, "H^2 (unaccounted variability / sampling variability):   ", _rfmtx(H2, 2), "\n")
    end
    if !io_ && R2 !== nothing
        print(io, "R^2 (amount of heterogeneity accounted for):", (!isnan(I2) || !isnan(H2)) ? "            " : "        ",
              _rfmtx(_trf(R2), 2; postfix="%"), "\n")
    end
    (!fe || !isnan(I2) || !isnan(H2) || R2 !== nothing) && println(io)
    QE = _trf(_trget(x, :QE, NaN))
    if !isnan(QE)
        print(io, io_ ? "Test for Heterogeneity:\n" : "Test for Residual Heterogeneity:\n",
              _rfmtt(QE, io_ ? "Q" : "QE"; pval=_trf(x.QEp), digits=d, df=x.k - x.p), "\n\n")
    end
    lrt2 = _trf(_trget(x, :LRT_tau2, NaN))
    if !isnan(lrt2)
        print(io, io_ ? "Test for Heterogeneity:\n" : "Test for Residual Heterogeneity:\n",
              _rfmtt(lrt2, "LRT"; pval=_trf(x.LRTp_tau2), digits=d, df=1), "\n\n")
    end
    test = _trget(x, :test, nothing)
    test === nothing && (u = _trget(x, :uni); test = u === nothing ? "z" : _trget(u, :test, "z"))
    tt = test in ("knha", "adhoc", "t")
    QM = _trf(_trget(x, :QM, NaN))
    if x.p > 1 && !isnan(QM)
        print(io, "Test of Moderators (coefficient", x.m == 1 ? " " : "s ", _format_btt(collect(x.btt)), "):\n")
        qmdf = collect(_trget(x, :QMdf, (x.m, missing)))
        print(io, tt ? _rfmtt(QM, "F"; pval=_trf(x.QMp), digits=d, df1=qmdf[1], df2=qmdf[2]) :
                       _rfmtt(QM, "QM"; pval=_trf(x.QMp), digits=d, df=qmdf[1]), "\n\n")
    end
    beta = _trvec(x.beta)
    cn, cols = _trcoefcols(beta, _trvec(x.se), _trvec(x.zval), _trget(x, :ddf, NaN), _trvec(x.pval), _trvec(x.ci_lb),
                           _trvec(x.ci_ub), d, tt)
    signif_stars && (push!(cn, ""); push!(cols, [_rsignif(v) for v in _trvec(x.pval)]))
    print(io, "Model Results:\n\n")
    _trtable(io, cn, cols, _trnumrn(_trnames(x, :beta_names, length(beta)), num), io_)
    # ---- the selmodel branch
    LRT = _trf(_trget(x, :LRT, NaN))
    if !isnan(LRT)
        print(io, "\nTest for Selection Model Parameters:\n", _rfmtt(LRT, "LRT"; pval=_trf(x.LRTp), digits=d, df=x.LRTdf), "\n")
    end
    delta = _trvec(x.delta)
    cn = ["estimate", "se", "zval", "pval", "ci.lb", "ci.ub"]
    cols = [[_rfmtx(v, d.est) for v in delta], [_rfmtx(v, d.se) for v in _trvec(x.se_delta)],
            [_rfmtx(v, d.test) for v in _trvec(x.zval_delta)], [_rfmtp(v, d.pval) for v in _trvec(x.pval_delta)],
            [_rfmtx(v, d.ci) for v in _trvec(x.ci_lb_delta)], [_rfmtx(v, d.ci) for v in _trvec(x.ci_ub_delta)]]
    if x.type in ("stepfun", "stepcon")
        rn, kk = _trptable(x.ptable)
        pushfirst!(cn, "k"); pushfirst!(cols, [string(v) for v in kk])
    else
        rn = ["delta.$j" for j in eachindex(delta)]
    end
    signif_stars && (push!(cn, ""); push!(cols, [_rsignif(v) for v in _trvec(x.pval_delta)]))
    fix = collect(Bool, x.delta_fix)
    for j in eachindex(delta), c in cols
        c[j] == "NA" && (c[j] = fix[j] ? "---" : "NA")
    end
    k1 = _trget(x, :k1, x.k)
    print(io, "\n", x.k == k1 ? "Selection Model Results:" : string("Selection Model Results (k_subset = ", k1, "):"), "\n\n")
    _trtable(io, cn, cols, rn, length(delta) == 1)
    (sl || leg) && print(io, "\n---")
    _trlegendtext(io, sl)
    println(io)
    String(take!(io))
end
