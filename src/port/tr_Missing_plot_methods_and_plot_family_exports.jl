# SPDX-License-Identifier: GPL-2.0-only
#
# Translation group "Missing plot methods and plot-family exports": Julia translations of metafor 5.3-4's
# plot.permutest.rma.uni(), plot.vif.rma(), points.regplot(), the "method not available" stubs plot.rma.mv(),
# plot.rma.glmm(), qqnorm.rma.mv(), qqnorm.rma.glmm(), the gosh() generic with gosh.rma() (rma.uni via `gosh_data`,
# rma.mh / rma.peto refits as in .profile.rma.mh / .profile.rma.peto) and the addpoly() generic.
# Every graphics primitive is recorded in R's order with R's argument names (plot_trace.jl `Recorder`); hist() calls
# that draw also store par("usr") as plot.histogram() sets it. Helper .coltail() from misc.func.hidden.r.
# Original R code Copyright (C) Wolfgang Viechtbauer (GPL (>= 2)); this file is distributed with the package under GPL-2.0-only.
# Needs plot_trace.jl, plot_r_helpers.jl, plot_utils.jl (_r_pretty, _axticks), plot_rma.jl (gosh_data) and
# forest_trace.jl (addpoly_*) to be loaded first. Not yet included in Metafor.jl (the integrator adds it).

import Distributions
using Statistics: var, mean

# ------------------------------------------------------------------------------------------------ small R helpers

const _TR_COL_OUT = "#FF000080"     # rgb(1, 0, 0, 0.5)
const _TR_COL_DENS = "blue"

_tr_isna(v) = v === nothing || v === missing || (v isa AbstractString && v in ("NA", "NaN")) ||
              (v isa Real && !(v isa Bool) && isnan(v))
_tr_allna(v) = v isa AbstractVector ? all(_tr_isna, v) : _tr_isna(v)
_tr_num(v) = v isa AbstractDict && haskey(v, "data") ? _tr_num(v["data"]) :
             v isa AbstractVector ? Float64[_tr_isna(z) ? NaN : float(z) for z in v] :
             Float64[_tr_isna(v) ? NaN : float(v)]
_tr_scalar(v) = (a = v === nothing ? Float64[] : _tr_num(v); isempty(a) ? NaN : a[1])

# x$name for dicts keyed by R's names and for this version's structs (fields use '_' for '.')
function _tr_get(x, name::AbstractString, default=nothing)
    if x isa AbstractDict
        haskey(x, name) && return x[name]
        k2 = replace(name, "." => "_")
        return haskey(x, k2) ? x[k2] : default
    end
    s = Symbol(replace(name, "." => "_"))
    hasproperty(x, s) ? getproperty(x, s) : default
end

# R's class(x) for the objects handled here
function _tr_rclass(x)
    if x isa AbstractDict
        c = get(x, "class", nothing)
        c === nothing && return String["list"]
        return c isa AbstractString ? [String(c)] : String.(collect(c))
    end
    x isa PermutestRmaUni && return ["permutest.rma.uni"]
    x isa RmaLs && return ["rma.ls", "rma.uni", "rma"]
    x isa RmaMv && return _is_robust_mv(x) ? ["robust.rma", "rma", "rma.mv"] : ["rma.mv", "rma"]
    x isa RmaGlmm && return ["rma.glmm", "rma"]
    x isa RmaPeto && return ["rma.peto", "rma"]
    x isa RmaMh && return ["rma.mh", "rma"]
    if x isa RmaUni
        getfield(x, :rx) === nothing || return _uni_rclass(x)
        m = x.model
        return m == "rma.uni" ? ["rma.uni", "rma"] : [m, "rma.uni", "rma"]
    end
    x isa NamedTuple && haskey(x, :xi) && haskey(x, :order) && return ["regplot"]
    [string(nameof(typeof(x)))]
end

function _tr_chkclass(x; must=nothing, notav=String[], argname="x")
    cl = _tr_rclass(x)
    must !== nothing && !(must in cl) &&
        throw(ArgumentError("Argument '$argname' must be an object of class \"$must\"."))
    any(c -> c in cl, notav) && throw(ArgumentError("Method not available for objects of class \"$(cl[1])\"."))
    nothing
end

function _tr_match_arg(v, choices)
    v === nothing && return nothing
    v = String(v)
    v in choices && return v
    hits = filter(c -> startswith(c, v), choices)
    length(hits) == 1 || throw(ArgumentError("'arg' should be one of " * join(("“$(c)”" for c in choices), ", ")))
    hits[1]
end

_tr_grey(g) = (g = clamp(round(Int, g), 0, 255); "#" * uppercase(string(g, base=16, pad=2))^3)
_tr_coladj_bg(light) = _tr_grey(255 + round(light * 255))     # .coladj(par("bg")) on the default white background
_tr_coladj_fg(light) = _tr_grey(round(light * 255))          # .coladj(par("fg")) on the default black foreground

# R: quantile(x, probs, na.rm = TRUE), type 7
function _tr_quantile7(x::AbstractVector, ps)
    s = filter(!isnan, collect(Float64, x))
    map(q -> _plot_quantile7(s, q), ps)   # R-exact type 7 (plot_r_helpers.jl); R 4.6 uses no fuzz for type 7
end

_tr_median(x) = (s = sort(filter(!isnan, x)); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)

# R: x[cond] for a logical index that may be NA (an NA index keeps an NA element)
_tr_rsubset(x, cond) = x[cond .| isnan.(x)]

# R: nclass.scott(x)
function _tr_nclass_scott(x)
    h = 3.5 * sqrt(var(x)) * length(x)^(-1 / 3)
    h > 0 ? max(1, ceil(Int, (maximum(x) - minimum(x)) / h)) : 1
end

function _tr_breaks_value(x, breaks)
    if breaks isa AbstractString
        k = lowercase(breaks)
        k == "scott" && return _tr_nclass_scott(filter(isfinite, x))
        k == "sturges" && return "Sturges"
        throw(NotImplementedInPort("hist(breaks=\"$breaks\") is not available (use 'Scott', 'Sturges', a number or breakpoints)."))
    end
    breaks
end

# R: n2mfrow(n)
_tr_n2mfrow(n) = n <= 3 ? (n, 1) : n <= 6 ? ((n + 1) ÷ 2, 2) : n <= 12 ? ((n + 2) ÷ 3, 3) :
                 (nc = ceil(Int, sqrt(n)); (ceil(Int, n / nc), nc))

# R: hist(x, breaks=, plot=, ...): records the call and its histogram; a drawn histogram sets usr
function _tr_hist!(r::Recorder, x::Vector{Float64}, breaks; plot::Bool=true, xname="x", kw...)
    h = r_hist(x; breaks=_tr_breaks_value(x, breaks))
    use_br = breaks isa AbstractVector && length(breaks) > 1
    d = diff(h.breaks)
    hh = Dict{String,Any}("breaks" => h.breaks, "counts" => float.(h.counts), "density" => h.density, "mids" => h.mids,
                          "xname" => xname, "equidist" => (!use_br) || (maximum(d) - minimum(d) < 1e-7 * mean(d)))
    args = Dict{String,Any}("x" => copy(x), "breaks" => breaks isa AbstractVector ? float.(breaks) : breaks)
    plot || (args["plot"] = false)
    for (k, v) in kw
        args[replace(string(k), "_" => ".")] = _plot_val(v)
    end
    usr = nothing
    if plot
        freq = Bool(get(args, "freq", false))
        ylim = get(args, "ylim", nothing)
        if ylim === nothing
            y = freq ? hh["counts"] : hh["density"]
            ylim = [min(0.0, minimum(y)), max(0.0, maximum(y))]
        end
        all(isfinite, float.(ylim)) || throw(ErrorException("need finite 'ylim' values"))
        usr = plot_usr([h.breaks[1], h.breaks[end]], ylim)
        r.usr = usr
    end
    push!(r.calls, TraceCall("hist", args, usr))
    hh
end

# R: density(x, adjust=, [na.rm=TRUE], [n=]): records the call; returns R's density object fields
function _tr_density!(r::Recorder, x::Vector{Float64}, adjust; n=nothing, na_rm::Bool=true)
    args = Dict{String,Any}("x" => copy(x), "adjust" => float(adjust))
    na_rm && (args["na.rm"] = true)
    n === nothing || (args["n"] = float(n))
    d = r_density(x; adjust=float(adjust), na_rm=na_rm, n_user=n === nothing ? 512 : n)
    push!(r.calls, TraceCall("density", args, nothing))
    Dict{String,Any}("x" => d.x, "y" => d.y, "bw" => d.bw, "n" => float(count(!isnan, x)))
end

# R: .coltail(h, val, tail, mult, col, border, freq, ...)
function _tr_coltail!(r::Recorder, h, val; tail="upper", mult=1, col=nothing, border=nothing, freq=false, ddd...)
    isnan(val) && throw(ErrorException("missing value where TRUE/FALSE needed"))
    br = copy(h["breaks"]); counts = h["counts"] .* mult; dens = h["density"] .* mult; mids = h["mids"]
    if tail == "lower"
        above = findall(>(val), br)
        isempty(above) || (br[above[1]] = val)
        sel = br .<= val
        count(sel) >= 2 || return nothing
        keep = sel[2:end]
    else
        below = findall(<(val), br)
        isempty(below) || (br[below[end]] = val)
        sel = br .>= val
        count(sel) >= 2 || return nothing
        ln = length(below)
        keep = ln >= 1 ? deleteat!(copy(sel), ln) : falses(0)     # R: sel[-len] (sel[-0] is empty)
    end
    keep = length(keep) == length(counts) ? keep : falses(length(counts))
    hh = Dict{String,Any}("breaks" => br[sel], "counts" => counts[keep], "density" => dens[keep], "mids" => mids[keep],
                          "xname" => get(h, "xname", "x"), "equidist" => get(h, "equidist", true))
    lines!(r, hh; col=col, border=border, freq=freq, ddd...)
end

_tr_lims(lwd, ys, deny, hdens) = [0.0, max(lwd[2] == 0 ? 0.0 : maximum(ys), lwd[3] == 0 ? 0.0 : maximum(deny), maximum(hdens))]

# rows: permutation draws, columns: coefficients (R data frame as a dict of columns, or a matrix)
function _tr_permmat(m)
    m === nothing && return zeros(0, 0)
    if m isa AbstractDict
        isempty(m) && return zeros(0, 0)
        return reduce(hcat, [_tr_num(v) for v in values(m)])
    end
    m isa AbstractMatrix && return Float64.(m)
    m isa AbstractVector && return reshape(_tr_num(m), :, 1)
    zeros(0, 0)
end

function _tr_coefnames(x, which, n)
    nm = _tr_get(x, which == "beta" ? "names" : "alpha.names")
    nm === nothing && which == "beta" && (nm = x isa PermutestRmaUni ? getfield(x, :coefnames) : _tr_get(x, "coefnames"))
    nm === nothing && return ["X$j" for j in 1:n]
    nm isa AbstractString ? [String(nm)] : String.(collect(nm))
end

# R: .set.btt(btt, p, int.incl, Xnames)
function _tr_setbtt(btt, p, int_incl, Xnames)
    if btt isa AbstractString
        rx = _rregex(btt); out = findall(n -> occursin(rx, n), Xnames)
        isempty(out) && throw(ArgumentError("Cannot identify coefficient(s) corresponding to the specified 'btt' string."))
        return out
    end
    b = sort(unique(round.(Int, btt isa AbstractVector ? btt : [btt])))
    (any(<(0), b) && any(>(0), b)) && throw(ArgumentError("Cannot mix positive and negative 'btt' values."))
    out = any(<(0), b) ? [v for v in 1:p if !(-v in b)] : [v for v in b if 1 <= v <= p]
    isempty(out) && throw(ArgumentError("Non-existent coefficient(s) specified via 'btt'."))
    out
end

# R: pmatch(names, table)
function _tr_pmatch(nms, table)
    used = Set{String}()
    map(nms) do n
        if n in table && !(n in used)
            push!(used, n); return n
        end
        hits = isempty(n) ? String[] : [t for t in table if startswith(t, n) && !(t in used)]
        length(hits) == 1 ? (push!(used, hits[1]); hits[1]) : nothing
    end
end

# ddf of a permutest object (the struct stores the t-test df as `dfs`)
function _tr_ddf(x)
    d = _tr_get(x, "ddf")
    d !== nothing && return _tr_scalar(d)
    t = _tr_get(x, "test", "z")
    t == "z" ? NaN : _tr_scalar(_tr_get(x, "dfs"))
end

# ------------------------------------------------------------------------------------------------ plot.permutest

"""
    plot_permutest(x; beta, alpha, QM=false, QS=false, breaks="Scott", freq=false, col, border, col_out, col_ref,
                   col_density, trim=0, adjust=1, lwd=[2, 0, 0, 4], legend=false, alternative, p2defn, stat,
                   draw=false, file=nothing, ddd...) -> (trace, rec, fig)

Translation of R's `plot.permutest.rma.uni()`: histograms of the permutation distributions of the test statistics (or
coefficients, `stat = "coef"`) from [`permutest`](@ref) / [`permutest_ls`](@ref), with the tail(s) beyond the
observed value shaded, the observed value marked (`lwd[1]`), and optionally the theoretical null density (`lwd[2]`),
a kernel density estimate (`lwd[3]`) and a line at zero (`lwd[4]`). `beta` / `alpha`: coefficients to show
(`nothing` = R's missing argument, `NaN` = R's NA, which shows none); `QM` / `QS`: also the omnibus tests.
`x` may be a `PermutestRmaUni` or a `Dict` keyed by R's element names (as returned by `permutest_ls`, with
`"class"`). Returns the recorded calls (`trace`).
"""
function plot_permutest(x; beta=nothing, alpha=nothing, QM::Bool=false, QS::Bool=false, breaks="Scott", freq::Bool=false,
                        col=nothing, border=nothing, col_out=nothing, col_ref=nothing, col_density=nothing, trim=0,
                        adjust=1, lwd=[2, 0, 0, 4], legend=false, alternative=nothing, p2defn=nothing, stat=nothing,
                        layout=nothing, draw::Bool=false, file=nothing, ddd...)
    _tr_chkclass(x; must="permutest.rma.uni")
    is_ls = "permutest.rma.ls" in _tr_rclass(x)
    col = col === nothing ? _tr_coladj_bg(-0.3) : col
    border = border === nothing ? _tr_coladj_bg(-0.1) : border
    col_out = col_out === nothing ? _TR_COL_OUT : col_out
    col_ref = col_ref === nothing ? _tr_coladj_fg(0.3) : col_ref
    col_density = col_density === nothing ? _TR_COL_DENS : col_density
    alternative = something(_tr_match_arg(alternative, ["two.sided", "less", "greater"]), _tr_get(x, "alternative"))
    p2defn = something(_tr_match_arg(p2defn, ["abs", "px2"]), _tr_get(x, "p2defn"))
    stat = something(_tr_match_arg(stat, ["test", "coef"]), _tr_get(x, "stat"))
    layout === nothing || @warn "Argument 'layout' has been deprecated."
    trim >= 0.5 && throw(ArgumentError("The value of 'trim' must be < 0.5."))
    lw = float.(lwd isa AbstractVector ? lwd : [lwd])
    lw = length(lw) == 1 ? [lw[1], lw[1], lw[1], 4.0] : length(lw) == 2 ? [lw[1], lw[2], lw[2], 4.0] :
         length(lw) == 3 ? [lw[1], lw[2], lw[2], lw[3]] : lw
    freq && (lw[2] = 0.0; lw[3] = 0.0)
    # R's `...` reach lines(h, ...) of .coltail() with alternative/p2defn/stat; hist/abline/lines drop those
    tdd = ddd            # R's `...` also reach lines(h, ...) inside .coltail()
    p = Int(_tr_get(x, "p")); int_only = Bool(_tr_get(x, "int.only")); int_incl = Bool(_tr_get(x, "int.incl"))
    ddf = _tr_ddf(x)
    skipb = Bool(something(_tr_get(x, "skip.beta"), false))
    bsel = skipb ? Int[] : beta === nothing ? (int_only ? [1] : int_incl ? collect(2:p) : collect(1:p)) :
           _tr_allna(beta) ? Int[] : _tr_setbtt(beta, p, int_incl, _tr_coefnames(x, "beta", p))
    P1 = _tr_permmat(_tr_get(x, stat == "coef" ? "beta.perm" : "zval.perm"))
    perm1 = [P1[:, j] for j in bsel]
    oall = _tr_num(_tr_get(x, stat == "coef" ? "beta" : "zval"))
    obs1 = [oall[j] for j in bsel]
    nm1 = _tr_coefnames(x, "beta", p)[bsel]
    QMp = (int_only || skipb || !QM) ? nothing : _tr_num(_tr_get(x, "QM.perm"))
    asel = Int[]; QSp = nothing; perm2 = nothing; obs2 = Float64[]; nm2 = String[]
    if is_ls && !Bool(something(_tr_get(x, "skip.alpha"), false))
        q = Int(_tr_get(x, "q")); zio = Bool(_tr_get(x, "Z.int.only")); zii = Bool(_tr_get(x, "Z.int.incl"))
        asel = alpha === nothing ? (zio ? [1] : zii ? collect(2:q) : collect(1:q)) :
               _tr_allna(alpha) ? Int[] : _tr_setbtt(alpha, q, zii, String[])   # R passes NULL names
        P2 = _tr_permmat(_tr_get(x, stat == "coef" ? "alpha.perm" : "zval.alpha.perm"))
        perm2 = [P2[:, j] for j in asel]
        oa = _tr_num(_tr_get(x, stat == "coef" ? "alpha" : "zval.alpha"))
        obs2 = [oa[j] for j in asel]
        nm2 = _tr_coefnames(x, "alpha", q)[asel]
        QSp = QS ? _tr_num(_tr_get(x, "QS.perm")) : nothing
    end
    np_ = length(bsel) + length(asel) + (QMp === nothing ? 0 : 1) + (QSp === nothing ? 0 : 1)
    np_ == 0 && throw(ArgumentError("Must select at least one elements to plot."))
    r = Recorder()
    lgd = Ref{Any}(legend)
    function addlegend!()
        lg = lgd[]
        lo = Dict{String,Any}("x" => "topright", "y" => nothing, "inset" => 0.01, "cex" => 1.0)
        if lg isa AbstractDict || lg isa NamedTuple
            ks = [string(k) for k in keys(lg)]; vs = collect(values(lg))
            for (m, v) in zip(_tr_pmatch(ks, ["x", "y", "inset", "cex"]), vs)
                m === nothing || (lo[m] = v)
            end
            lg = true
        elseif lg isa AbstractString
            lo["x"] = lg; lg = true
        elseif !(lg isa Bool)
            throw(ArgumentError("Argument 'legend' must either be logical, a string, or a list."))
        end
        if lg && any(>(0), lw[2:3])
            ltxt = ["Kernel Density Estimate of\nthe Permutation Distribution", "Theoretical Null Distribution"]
            lwds = [lw[3], lw[2]]; lcols = [col_density, col_ref]; keep = lwds .> 0
            legend!(r; x=lo["x"], y=lo["y"], inset=lo["inset"], bg="#FFFFFF", lwd=lwds[keep], col=lcols[keep],
                    lty=["solid", "solid"][keep], legend=ltxt[keep], cex=lo["cex"])
        end
        lgd[] = false
    end
    function omnibus!(pd, df1, df2, obs, main)
        mx = maximum(filter(!isnan, pd))
        if isnan(df2)
            xs = _plot_seq(0.0, max(quantile(Distributions.Chisq(df1), 0.995), mx), 1000); ys = pdf.(Distributions.Chisq(df1), xs)
        else
            xs = _plot_seq(0.0, max(quantile(Distributions.FDist(df1, df2), 0.995), mx), 1000); ys = pdf.(Distributions.FDist(df1, df2), xs)
        end
        den = _tr_density!(r, pd, adjust; n=8192)
        trim > 0 && (pd = _tr_rsubset(pd, pd .<= _tr_quantile7(pd, [1 - trim])[1]))
        if lw[2] == 0 && lw[3] == 0
            tmp = _tr_hist!(r, pd, breaks; xname="pdist", col=col, border=border, main=main, xlab="Value of Test Statistic", freq=freq, ddd...)
        else
            t0 = _tr_hist!(r, pd, breaks; plot=false, xname="pdist")
            tmp = _tr_hist!(r, pd, breaks; xname="pdist", col=col, border=border, main=main, xlab="Value of Test Statistic",
                            freq=freq, ylim=_tr_lims(lw, ys, den["y"], t0["density"]), ddd...)
        end
        _tr_coltail!(r, tmp, obs; tail="upper", col=col_out, border=border, freq=freq, tdd...)
        lw[1] > 0 && abline!(r; v=obs, lwd=lw[1], lty="dashed", ddd...)
        lw[2] > 0 && lines!(r, xs, ys; lwd=lw[2], col=col_ref, ddd...)
        lw[3] > 0 && lines!(r, den; lwd=lw[3], col=col_density, ddd...)
        addlegend!()
    end
    function coefs!(perm, obs, nms, df, prefix)
        for i in eachindex(perm)
            pd = perm[i]
            lo, hi = extrema(filter(!isnan, pd))
            if isnan(df)
                q = quantile(Normal(), 0.995)
                xs = _plot_seq(min(-q, lo), max(q, hi), 1000); ys = pdf.(Normal(), xs)
            else
                q = quantile(Distributions.TDist(df), 0.995)
                xs = _plot_seq(min(-q, lo), max(q, hi), 1000); ys = pdf.(Distributions.TDist(df), xs)
            end
            den = _tr_density!(r, pd, adjust; n=8192)
            if trim > 0
                b = _tr_quantile7(pd, [trim / 2, 1 - trim / 2])
                pd = _tr_rsubset(pd, (pd .>= b[1]) .& (pd .<= b[2]))
            end
            main = np_ == 1 ? "" : prefix * nms[i]
            xlab = stat == "test" ? "Value of Test Statistic" : "Value of Coefficient"
            if lw[2] == 0 && lw[3] == 0
                tmp = _tr_hist!(r, pd, breaks; xname="pdist", col=col, border=border, main=main, xlab=xlab, freq=freq, ddd...)
            else
                t0 = _tr_hist!(r, pd, breaks; plot=false, xname="pdist")
                tmp = _tr_hist!(r, pd, breaks; xname="pdist", col=col, border=border, main=main, xlab=xlab, freq=freq,
                                ylim=_tr_lims(lw, ys, den["y"], t0["density"]), ddd...)
            end
            o = obs[i]
            tk = (col=col_out, border=border, freq=freq)
            if alternative == "two.sided"
                if p2defn == "abs"
                    _tr_coltail!(r, tmp, -abs(o); tail="lower", tk..., tdd...)
                    _tr_coltail!(r, tmp, abs(o); tail="upper", tk..., tdd...)
                    lw[1] > 0 && abline!(r; v=[-o, o], lwd=lw[1], lty="dashed", ddd...)
                else
                    isnan(o) && throw(ErrorException("missing value where TRUE/FALSE needed"))
                    if o > _tr_median(pd)
                        _tr_coltail!(r, tmp, abs(o); tail="upper", mult=2, tk..., tdd...)
                        lw[1] > 0 && abline!(r; v=o, lwd=lw[1], lty="dashed", ddd...)
                    else
                        _tr_coltail!(r, tmp, -abs(o); tail="lower", mult=2, tk..., tdd...)
                        lw[1] > 0 && abline!(r; v=-abs(o), lwd=lw[1], lty="dashed", ddd...)
                    end
                end
            end
            if alternative == "less"
                _tr_coltail!(r, tmp, o; tail="lower", tk..., tdd...)
                lw[1] > 0 && abline!(r; v=o, lwd=lw[1], lty="dashed", ddd...)
            end
            if alternative == "greater"
                _tr_coltail!(r, tmp, o; tail="upper", tk..., tdd...)
                lw[1] > 0 && abline!(r; v=o, lwd=lw[1], lty="dashed", ddd...)
            end
            lw[2] > 0 && lines!(r, xs, ys; lwd=lw[2], col=col_ref, ddd...)
            lw[3] > 0 && lines!(r, den; lwd=lw[3], col=col_density, ddd...)
            lw[4] > 0 && abline!(r; v=0.0, lwd=lw[4], ddd...)
            addlegend!()
        end
    end
    QMp === nothing || omnibus!(QMp, length(_tr_num(_tr_get(x, "btt"))), ddf, _tr_scalar(_tr_get(x, "QM")),
                                is_ls ? "Omnibus Test of Location Coefficients" : "Omnibus Test of Coefficients")
    coefs!(perm1, obs1, nm1, ddf, is_ls ? "Location Coefficient: " : "Coefficient: ")
    if is_ls
        perm2 === nothing && throw(ErrorException("object 'perm2' not found"))
        dfa = _tr_scalar(_tr_get(x, "ddf.alpha"))
        QSp === nothing || omnibus!(QSp, length(_tr_num(_tr_get(x, "att"))), dfa, _tr_scalar(_tr_get(x, "QS")),
                                    "Omnibus Test of Scale Coefficients")
        coefs!(perm2, obs2, nm2, dfa, "Scale Coefficient: ")
    end
    fig = draw ? render_trace(_tr_render_calls(r.calls); file=file) : nothing
    (trace=r.calls, rec=r, fig=fig, mfrow=np_ > 1 ? _tr_n2mfrow(np_) : (1, 1))
end

# ------------------------------------------------------------------------------------------------ plot.vif.rma

"""
    plot_vif(x; breaks="Scott", freq=false, col, border, col_out, col_density, trim=0, adjust=1, lwd=[2, 0],
             mainadd="", setmfrow=true, draw=false, file=nothing, ddd...) -> (trace, rec, fig)

Translation of R's `plot.vif.rma()`: one histogram per (G)VIF of the values from `vif(..., sim = TRUE)` (moderators
randomly permuted), the bars at or beyond the observed (G)VIF shaded, the observed value marked by a dashed line
(`lwd[1]`; an arrow when it lies beyond the x-axis), and with `lwd[2] > 0` a kernel density estimate. `x` is the
result of [`vif`](@ref) with `sim` (also reached as `plot(vif(fit; sim = 100))`), or a `Dict` keyed by R's names
(`class` "vif.rma", `vifs`, `names`, `m`, `sim`), or with `beta` / `alpha` parts for location-scale models.
"""
function plot_vif(x; breaks="Scott", freq::Bool=false, col=nothing, border=nothing, col_out=nothing, col_density=nothing,
                  trim=0, adjust=1, lwd=[2, 0], mainadd::AbstractString="", setmfrow::Bool=true, tail=nothing, layout=nothing,
                  draw::Bool=false, file=nothing, rec=nothing, ddd...)
    _tr_chkclass(x; must="vif.rma")
    col = col === nothing ? _tr_coladj_bg(-0.3) : col
    border = border === nothing ? _tr_coladj_bg(-0.1) : border
    col_out = col_out === nothing ? _TR_COL_OUT : col_out
    col_density = col_density === nothing ? _TR_COL_DENS : col_density
    own = rec === nothing
    r = own ? Recorder() : rec
    kw = (breaks=breaks, freq=freq, col=col, border=border, trim=trim, col_out=col_out, col_density=col_density,
          adjust=adjust, lwd=lwd, rec=r)
    if _tr_get(x, "alpha") !== nothing
        xb = _tr_get(x, "beta"); xa = _tr_get(x, "alpha")
        if _tr_get(xa, "sim") === nothing
            plot_vif(xb; mainadd="Location ", kw..., ddd...)
        elseif _tr_get(xb, "sim") === nothing
            plot_vif(xa; mainadd="Scale ", kw..., ddd...)
        else
            plot_vif(xb; mainadd="Location ", setmfrow=false, kw..., ddd...)
            plot_vif(xa; mainadd="Scale ", setmfrow=false, kw..., ddd...)
        end
        fig = draw ? render_trace(_tr_render_calls(r.calls); file=file) : nothing
        return (trace=r.calls, rec=r, fig=fig)
    end
    _tr_match_arg(tail, ["lower", "upper"])
    layout === nothing || @warn "Argument 'layout' has been deprecated."
    sim = _tr_get(x, "sim")
    sim === nothing && throw(ArgumentError("Can only plot 'vif.rma' objects when 'sim=TRUE' was used."))
    vifs = copy(_tr_num(_tr_get(x, "vifs")))
    np_ = length(vifs)
    nrow = setmfrow && np_ > 1 ? _tr_n2mfrow(np_)[1] : 1
    lw = float.(lwd isa AbstractVector ? lwd : [lwd])
    length(lw) == 1 && (lw = [lw[1], lw[1]])
    freq && (lw[2] = 0.0)
    trim >= 0.5 && throw(ArgumentError("The value of 'trim' must be < 0.5."))
    S = sim isa AbstractDict ? reshape(_tr_num(sim["data"]), Int.(sim["dim"])...) : Float64.(sim)
    S isa AbstractVector && (S = reshape(S, :, 1))
    nms = _tr_get(x, "names"); nms = nms === nothing ? ["X$j" for j in 1:np_] : nms isa AbstractString ? [nms] : String.(nms)
    ms = _tr_num(something(_tr_get(x, "m"), ones(np_)))
    for i in 1:np_
        pv = filter(isfinite, S[:, i])
        den = _tr_density!(r, pv, adjust; na_rm=false)
        trim > 0 && (pv = pv[pv .<= _tr_quantile7(pv, [1 - trim])[1]])
        t0 = _tr_hist!(r, pv, breaks; plot=false, xname="pvif")
        ylim = [0.0, max(lw[2] == 0 ? 0.0 : maximum(den["y"]), maximum(t0["density"]))]
        tmp = _tr_hist!(r, pv, breaks; xname="pvif", col=col, border=border,
                        main=mainadd * "Coefficient" * (ms[i] > 1 ? "s" : "") * ": " * nms[i], xlab="Value of VIF",
                        freq=freq, ylim=ylim, xaxt="n", ddd...)
        usr = copy(r.usr)
        xat = _axticks(usr[1], usr[2])
        axis!(r; side=1.0, at=xat, labels=xat)
        _tr_coltail!(r, tmp, vifs[i]; col=col_out, border=border, freq=freq, ddd...)
        if vifs[i] > usr[2] && lw[1] > 0
            yt = _axticks(usr[3], usr[4]); ya = (yt[1] + yt[end]) / 2
            arrows!(r, usr[2] - 0.08 * (usr[2] - usr[1]), ya, usr[2] - 0.01 * (usr[2] - usr[1]), ya;
                    length=0.02 * (7.0 / nrow - 9.2 * 0.2))   # plot height (in) on R's 7 x 7 in device, mar = 9.2 lines
        end
        vifs[i] = min(vifs[i], usr[2])
        lw[1] > 0 && segments!(r, vifs[i], usr[3], vifs[i], usr[4]; lwd=lw[1], lty="dashed", ddd...)
        lw[2] > 0 && lines!(r, den; lwd=lw[2], col=col_density, ddd...)
    end
    fig = draw && own ? render_trace(_tr_render_calls(r.calls); file=file) : nothing
    (trace=r.calls, rec=r, fig=fig)
end

# ------------------------------------------------------------------------------------------------ points.regplot

"""
    points_regplot(x; rec=nothing, ddd...) -> (trace, rec)

Translation of R's `points.regplot()`: adds the points of a [`regplot`](@ref) result (in R's order, largest first, with
their symbols, sizes and colours) and the labels of the studies selected by `label`, to `rec` (e.g. `x.rec`) or a
new recorder. `x` may also be a `Dict` with R's element names (`xi`, `yi`, `pch`, `psize`, `col`, `bg`, `order`,
`label`, `slab`, `pred`, `offset`, `labsize`, `class` = "regplot").
"""
function points_regplot(x; rec=nothing, ddd...)
    _tr_chkclass(x; must="regplot")
    g(k) = x isa AbstractDict ? get(x, k, nothing) : (hasproperty(x, Symbol(k)) ? getproperty(x, Symbol(k)) : nothing)
    for a in (:x, :y, :pch, :cex, :col, :bg)
        haskey(ddd, a) && throw(ArgumentError("formal argument \"$a\" matched by multiple actual arguments"))
    end
    r = rec === nothing ? Recorder() : rec
    o = Int.(_tr_num(g("order")))
    xi = _tr_num(g("xi")); yi = _tr_num(g("yi")); ps = _tr_num(g("psize"))
    vecv(v) = v isa AbstractVector ? collect(v) : [v]
    points!(r; x=xi[o], y=yi[o], pch=vecv(g("pch"))[o], cex=ps[o], col=vecv(g("col"))[o], bg=vecv(g("bg"))[o], ddd...)
    lab = Bool.(vecv(g("label")))
    if any(lab)
        for a in (:x, :y, :labels, :cex)
            haskey(ddd, a) && throw(ArgumentError("formal argument \"$a\" matched by multiple actual arguments"))
        end
        off = _tr_num(g("offset")); labsize = g("labsize"); pred = g("pred")
        pr = pred === nothing ? Float64[] : _tr_num(pred)
        slab = vecv(g("slab"))
        for i in findall(lab)
            if length(pr) >= i && yi[i] > pr[i]
                text!(r; x=xi[i], y=yi[i] + off[1] + off[2] * ps[i]^off[3], labels=slab[i], cex=labsize, ddd...)
            else
                text!(r; x=xi[i], y=yi[i] - off[1] - off[2] * ps[i]^off[3], labels=slab[i], cex=labsize, ddd...)
            end
        end
    end
    (trace=r.calls, rec=r)
end

"""
    points(x; rec=nothing, ddd...) -> (trace, rec)

R's `points()` on the result of [`regplot`](@ref): the same as [`points_regplot`](@ref).
"""
points(x; kwargs...) = points_regplot(x; kwargs...)

# ------------------------------------------------------------------------------------------------ R stubs

"""
    plot_rma_mv(x; qqplot=false), plot_rma_glmm(x; qqplot=false), qqnorm_rma_mv(y), qqnorm_rma_glmm(y)

R's `plot.rma.mv()`, `plot.rma.glmm()`, `qqnorm.rma.mv()`, `qqnorm.rma.glmm()`: not available in metafor; they raise
R's error ("Method not available for objects of class ...").
"""
plot_rma_mv(x; qqplot=false, kw...) = _tr_chkclass(x; must="rma.mv", notav=["rma.mv"])
plot_rma_glmm(x; qqplot=false, kw...) = _tr_chkclass(x; must="rma.glmm", notav=["rma.glmm"])
qqnorm_rma_mv(y; kw...) = _tr_chkclass(y; must="rma.mv", notav=["rma.mv"], argname="y")
qqnorm_rma_glmm(y; kw...) = _tr_chkclass(y; must="rma.glmm", notav=["rma.glmm"], argname="y")
@doc (@doc plot_rma_mv) plot_rma_glmm
@doc (@doc plot_rma_mv) qqnorm_rma_mv
@doc (@doc plot_rma_mv) qqnorm_rma_glmm

# ------------------------------------------------------------------------------------------------ gosh

"""
    gosh(x; subsets=nothing, progbar=true, parallel="no", ncpus=1, cl=nothing, ddd...) -> NamedTuple

Translation of R's `gosh()` generic / `gosh.rma()`: fits the model to all subsets of the studies (R's `expand.grid` order,
subsets with fewer than `p` studies dropped, stable ordering by subset size) and returns `res` (columns `k`, `QE`,
`I2`, `H2`, `tau2`, `tau` and the estimates), `incl`, `fit`, `k`, `int_only`, `method`, `measure`. `rma.uni` fits use
[`gosh_data`](@ref) (R's closed forms for weighted intercept-only FE/EE/CE and DL models); `rma.mh` / `rma.peto` fits are
refitted per subset as in R. Raises R's errors for `rma.mv`, `rma.glmm`, `rma.ls` and other classes. With more than
10^6 possible subsets, or `subsets` smaller than their number, `subsets` (default 10^6) random subsets are drawn as in R,
from this package's copy of R's random number generator: `seed = s` gives the subsets R draws after `set.seed(s)`.
`parallel = "snow"` or `"multicore"` (or `ncpus > 1`, as in R) spreads the fits over Julia's threads (start Julia with
`--threads`) for the models with a closed-form fit (`RmaUni` with method FE, EE, CE or DL, intercept only, default
weights); other models are fitted one after the other. The result does not depend on it. `cl` is accepted and not used.
"""
function gosh(x; subsets=nothing, progbar::Bool=true, parallel="no", ncpus=1, cl=nothing, ddd...)
    _tr_chkclass(x; must="rma", notav=["rma.glmm", "rma.mv", "robust.rma", "rma.ls", "rma.gen", "rma.uni.selmodel"])
    for k in keys(ddd)
        k in (:seed, :time, :LB, :code1, :code2) || @warn "Extra argument ('$k') disregarded."
    end
    x.k == 1 && throw(ArgumentError("Stopped because k = 1."))
    parallel = _tr_match_arg(parallel, ["no", "snow", "multicore"])
    (parallel == "no" && ncpus > 1) && (parallel = "snow")          # R: gosh.rma()
    (parallel == "snow" && ncpus < 2) && (parallel = "no")
    (parallel != "no" && ncpus < 1) && throw(ArgumentError("Argument 'ncpus' must be >= 1."))
    Ntot = sum(binomial(big(x.k), big(j)) for j in x.p:x.k)
    if subsets === nothing
        exact = Ntot <= 10^6
    else
        s = round(subsets)
        s <= 1 && throw(ArgumentError("Argument 'subsets' must be >= 2."))
        exact = Ntot <= s
    end
    exact || (Ntot = subsets === nothing ? 10^6 : Int(round(subsets)))
    progbar && @info "Fitting $Ntot models (based on $(exact ? "all possible" : "random") subsets)."
    incl = exact ? nothing : _tr_gosh_random_incl(x.k, x.p, Int(Ntot), get(ddd, :seed, nothing))
    x isa RmaUni && return gosh_data(x; incl=incl, threads=parallel != "no")
    _tr_gosh_mh(x; incl=incl)
end

# R: gosh.rma() random subsets, drawn with this package's copy of R's generator (RRngCore), so that a given `seed`
# gives R's subsets:
#   if (!is.null(ddd$seed)) set.seed(ddd$seed)
#   j <- sample(x$p:x$k, N.tot, replace=TRUE, prob=dbinom(x$p:x$k, x$k, 0.5))
#   incl <- t(sapply(j, function(m) seq_len(x$k) %in% sample(x$k, m)))
function _tr_gosh_random_incl(k::Integer, p::Integer, N::Integer, seed)
    seed === nothing || RRngCore.set_seed(seed)
    sizes = collect(p:k)
    prob = [_tr_dbinom(j, k, 0.5) for j in sizes]
    js = sizes[RRngCore.sample_prob_replace(prob, N)]
    incl = falses(N, k)
    for i in 1:N
        incl[i, RRngCore.sample_noreplace(k, js[i])] .= true
    end
    incl
end

# R's dbinom(x, n, p) for whole numbers 0 <= x <= n (src/nmath/dbinom.c, stirlerr.c, bd0.c of R 4.6). The bits matter:
# sample(prob=) sorts the probabilities, and R's values for x and n - x are not always equal, so the order of ties
# (and with it the subsets that gosh() draws) follows R only with R's own values.
const _TR_SFERR = [0.1534264097200273452913848, 0.0810614667953272582196702, 0.0548141210519176538961390,
    0.0413406959554092940938221, 0.03316287351993628748511048, 0.02767792568499833914878929, 0.02374616365629749597132920,
    0.02079067210376509311152277, 0.01848845053267318523077934, 0.01664469118982119216319487, 0.01513497322191737887351255,
    0.01387612882307074799874573, 0.01281046524292022692424986, 0.01189670994589177009505572, 0.01110455975820691732662991,
    0.010411265261972096497478567, 0.009799416126158803298389475, 0.009255462182712732917728637, 0.008768700134139385462952823,
    0.008330563433362871256469318, 0.007934114564314020547248100, 0.007573675487951840794972024, 0.007244554301320383179543912,
    0.006942840107209529865664152, 0.006665247032707682442354394, 0.006408994188004207068439631, 0.006171712263039457647532867,
    0.005951370112758847735624416, 0.005746216513010115682023589, 0.005554733551962801371038690]
const _TR_S = (0.083333333333333333333, 0.00277777777777777777778, 0.00079365079365079365079365,
    0.000595238095238095238095238, 0.0008417508417508417508417508, 0.0019175269175269175269175262,
    0.0064102564102564102564102561)

# The platform's C maths library (the one R uses) for log, log1p, exp and pow, and fused multiply-adds where R's C
# compiler contracts a*b + c (arm64 builds); with these the values agree bit for bit with R on macOS arm64.
const _TR_LIBM = Sys.isapple() ? "/usr/lib/libSystem.B.dylib" : Sys.islinux() ? "libm.so.6" : ""
_tr_log(x::Float64) = isempty(_TR_LIBM) ? log(x) : ccall((:log, _TR_LIBM), Float64, (Float64,), x)
_tr_log1p(x::Float64) = isempty(_TR_LIBM) ? log1p(x) : ccall((:log1p, _TR_LIBM), Float64, (Float64,), x)
_tr_exp(x::Float64) = isempty(_TR_LIBM) ? exp(x) : ccall((:exp, _TR_LIBM), Float64, (Float64,), x)
_tr_pow(x::Float64, y::Float64) = isempty(_TR_LIBM) ? x^y : ccall((:pow, _TR_LIBM), Float64, (Float64, Float64), x, y)
_tr_muladd(a, b, c) = Sys.ARCH === :aarch64 ? fma(a, b, c) : a * b + c

# R: stirlerr(n) for n a whole number >= 1
function _tr_stirlerr(n::Float64)
    S0, S1, S2, S3, S4, S5, S6 = _TR_S
    if n <= 23.5
        n <= 15.0 && return _TR_SFERR[Int(2n)]
        nn = n * n                                    # 15 < n <= 23.5
        return (S0 - (S1 - (S2 - (S3 - (S4 - (S5 - S6 / nn) / nn) / nn) / nn) / nn) / nn) / n
    end
    nn = n * n
    n > 15.7e6 && return S0 / n
    n > 6180 && return (S0 - S1 / nn) / n
    n > 205 && return (S0 - (S1 - S2 / nn) / nn) / n
    n > 86 && return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n
    n > 27 && return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n
    (S0 - (S1 - (S2 - (S3 - (S4 - S5 / nn) / nn) / nn) / nn) / nn) / n
end

# R: bd0(x, np)
function _tr_bd0(x::Float64, np::Float64)
    if abs(x - np) < 0.1 * (x + np)
        d = x - np
        v = d / (x + np)
        s = ldexp(d, -1) * v
        abs(ldexp(s, 1)) < floatmin(Float64) && return ldexp(s, 1)
        ej = x * v
        v *= v
        for j in 1:999
            ej *= v
            s_ = s
            s += ej / ((j << 1) + 1)
            s == s_ && return ldexp(s, 1)
        end
    end
    lg = isfinite(x / np) ? _tr_log(x / np) : _tr_log(x) - _tr_log(np)
    x > np ? _tr_muladd(x, lg - 1.0, np) : _tr_muladd(x, lg, np) - x
end

# R: pow1p(x, y) = (1 + x)^y
function _tr_pow1p(x::Float64, y::Float64)
    if 0 <= y <= 4 && y == trunc(y)
        y == 0 && return 1.0
        y == 1 && return x + 1.0
        y == 2 && return x * (x + 2.0) + 1.0
        y == 3 && return x * (x * (x + 3.0) + 3.0) + 1.0
        return x * (x * (x * (x + 4.0) + 6.0) + 4.0) + 1.0
    end
    xp1 = x + 1.0
    (xp1 - 1.0 == x || abs(x) > 0.5) ? _tr_pow(xp1, y) : _tr_exp(y * _tr_log1p(x))
end

function _tr_dbinom(x::Integer, n::Integer, p::Float64)
    q = 1 - p
    xf = float(x); nf = float(n)
    (x < 0 || x > n) && return 0.0
    if x == 0
        n == 0 && return 1.0
        return p > q ? _tr_pow(q, nf) : _tr_pow1p(-p, nf)
    end
    x == n && return p > q ? _tr_pow1p(-q, nf) : _tr_pow(p, nf)
    lc = _tr_stirlerr(nf) - _tr_stirlerr(xf) - _tr_stirlerr(nf - xf) - _tr_bd0(xf, nf * p) - _tr_bd0(nf - xf, nf * q)
    lf = 1.837877066409345483560659472811 + _tr_log(xf) + _tr_log1p(-xf / nf)
    _tr_exp(_tr_muladd(-0.5, lf, lc))
end

# R: gosh.rma() for rma.mh / rma.peto: .profile.rma.mh / .profile.rma.peto refit each subset
function _tr_gosh_mh(x::Union{RmaMh,RmaPeto}; incl=nothing)
    k = x.k
    if incl === nothing
        rows = [[(r >> (j - 1)) & 1 == 1 for j in 1:k] for r in 0:(2^k - 1)]
        rows = [v for v in rows if count(v) >= x.p]
        incl = permutedims(reduce(hcat, rows))
    end
    n = size(incl, 1)
    od = x.outdat_f; nn = x.not_na
    cnt = haskey(od, :ai) ? (ai=od.ai[nn], bi=od.bi[nn], ci=od.ci[nn], di=od.di[nn]) :
          (x1i=od.x1i[nn], x2i=od.x2i[nn], t1i=od.t1i[nn], t2i=od.t2i[nn])
    het = fill(NaN, n, 5); beta = fill(NaN, n)
    for i in 1:n
        res = try
            with_logger(NullLogger()) do
                x isa RmaPeto ?
                    rma_peto(; cnt..., add=x.add, to=x.to, drop00=x.drop00, level=x.level, subset=incl[i, :]) :
                    rma_mh(; cnt..., measure=x.measure, add=x.add, to=x.to, drop00=x.drop00, correct=x.correct,
                           level=x.level, subset=incl[i, :])
            end
        catch
            nothing
        end
        (res === nothing || isnan(res.beta)) && continue
        beta[i] = res.beta
        het[i, :] = [res.k, res.QE, res.I2, res.H2, res.tau2]
    end
    all(isnan, het) && throw(ErrorException("All model fits failed."))
    het[:, 1] = float.(vec(sum(incl; dims=2)))
    ord = sortperm(het[:, 1]; alg=MergeSort)
    het = het[ord, :]; beta = beta[ord]; incl = incl[ord, :]
    res = (k=het[:, 1], QE=het[:, 2], I2=het[:, 3], H2=het[:, 4], tau2=het[:, 5], tau=sqrt.(het[:, 5]), estimate=beta)
    fit = [all(!isnan(res[c][i]) for c in keys(res)) for i in 1:n]
    (res=res, incl=incl, fit=fit, k=k, int_only=true, method=x.method, measure=x.measure)
end

# ------------------------------------------------------------------------------------------------ addpoly generic

"""
    addpoly(x; kw...)

R's `addpoly()` generic: dispatches to [`addpoly_default`](@ref) for a vector of estimates, [`addpoly_rma`](@ref) for
`RmaUni` / `RmaMh` / `RmaPeto` / `RmaMv` / `RmaGlmm` fits and [`addpoly_predict`](@ref) for a `PredictRma`.
"""
addpoly(x::AbstractVector; kw...) = addpoly_default(x; kw...)
addpoly(x::Real; kw...) = addpoly_default([float(x)]; kw...)
addpoly(x::Union{RmaUni,RmaMh,RmaPeto,RmaMv,RmaGlmm}; kw...) = addpoly_rma(x; kw...)
addpoly(x::PredictRma; kw...) = addpoly_predict(x; kw...)

# ------------------------------------------------------------------------------------------------ drawing

# A drawable copy of the calls: hist(plot=TRUE) -> plot() + rect() + title(), lines(<histogram>) -> rect(),
# lines(<density>) -> lines(x, y) (the plot renderer draws only those primitives).
function _tr_render_calls(calls)
    out = TraceCall[]
    for c in calls
        a = c.args
        if c.fn == "hist"
            get(a, "plot", true) === false && continue
            h = r_hist(a["x"]; breaks=_tr_breaks_value(a["x"], a["breaks"]))
            freq = Bool(get(a, "freq", false))
            y = freq ? float.(h.counts) : h.density
            u = c.usr
            push!(out, TraceCall("plot", Dict{String,Any}("x" => NaN, "y" => NaN, "xlab" => "", "ylab" => "",
                                                         "xaxt" => get(a, "xaxt", "s"), "bty" => "n"), u))
            push!(out, TraceCall("rect", Dict{String,Any}("xleft" => h.breaks[1:end-1], "ybottom" => 0.0,
                  "xright" => h.breaks[2:end], "ytop" => y, "col" => get(a, "col", nothing), "border" => get(a, "border", nothing)), nothing))
            push!(out, TraceCall("title", Dict{String,Any}("main" => get(a, "main", ""), "xlab" => get(a, "xlab", ""),
                                                          "ylab" => freq ? "Frequency" : "Density"), nothing))
        elseif c.fn == "density"
            continue
        elseif c.fn == "lines" && get(a, "x", nothing) isa AbstractDict && haskey(a["x"], "breaks")
            h = a["x"]
            y = Bool(get(a, "freq", false)) ? h["counts"] : h["density"]
            push!(out, TraceCall("rect", Dict{String,Any}("xleft" => h["breaks"][1:end-1], "ybottom" => 0.0,
                  "xright" => h["breaks"][2:end], "ytop" => y, "col" => get(a, "col", nothing), "border" => get(a, "border", nothing)), nothing))
        elseif c.fn == "lines" && get(a, "x", nothing) isa AbstractDict
            d = Dict{String,Any}(k => v for (k, v) in a if k != "x")
            d["x"] = a["x"]["x"]; d["y"] = a["x"]["y"]
            push!(out, TraceCall("lines", d, nothing))
        else
            push!(out, c)
        end
    end
    out
end

# ================================================================================================ user path
# R's names for the plots: `plot(fit)`, `forest(fit)`, `funnel(fit)` and friends draw straight away (R opens a graphics
# window; here `draw = true` renders with CairoMakie when it is loaded) and accept the object R's methods accept. The
# `plot_*` names above keep `draw = false`, because they are the recording interface the oracle tests use.
# `plot` is exported from this module, so `using Metafor` and `using Plots` (or Makie) together need `Metafor.plot`.

export plot

# plot() on the fits (more specific than the generic definitions in tr_rma_model_object_utilities.jl, which stay for
# callers that pass nothing; these differ only in drawing by default)
plot(x::RmaUni, args...; draw::Bool=true, kwargs...) = plot_rma(x, args...; draw=draw, kwargs...)
plot(x::RmaMh, args...; draw::Bool=true, kwargs...) = plot_rma(x, args...; draw=draw, kwargs...)
plot(x::RmaPeto, args...; draw::Bool=true, kwargs...) = plot_rma(x, args...; draw=draw, kwargs...)
# plot() on the results of cumul(), influence() and profile(). Those are `RResult`s (show_r.jl, included after this
# file), so the method is on AbstractDict and the class is read at call time.
_up_class(x) = x isa RResult ? first(typeof(x).parameters) : nothing
function plot(x::AbstractDict{String,Any}; draw::Bool=true, kwargs...)
    cl = _up_class(x)
    cl === :cumul && return plot_cumul(x; draw=draw, kwargs...)
    cl === :infl && return plot_infl(x; draw=draw, kwargs...)
    cl === :profile && return plot_profile(x; draw=draw, kwargs...)
    cl === :vif && return plot_vif(x; draw=draw, kwargs...)
    throw(ArgumentError("plot(): no plot method for this object (R has none either)."))
end
plot(x::PermutestRmaUni; draw::Bool=true, kwargs...) = plot_permutest(x; draw=draw, kwargs...)
function plot(x::NamedTuple; draw::Bool=true, kwargs...)
    (haskey(x, :incl) && haskey(x, :res) && haskey(x, :int_only)) ||
        throw(ArgumentError("plot(): no method for a NamedTuple that is not the result of gosh()."))
    plot_gosh(x; draw=draw, kwargs...)
end

# NaN for missing, so that the columns of an escalc() result and vectors with missing values can be passed on
_up_vec(v) = Float64[ismissing(e) || e === nothing ? NaN : float(e) for e in v]

# forest()
forest(x::Union{RmaMh,RmaPeto}; draw::Bool=true, kwargs...) = forest_trace(x; draw=draw, kwargs...)
function forest(x::AbstractDict{String,Any}; draw::Bool=true, kwargs...)
    _up_class(x) === :cumul || throw(ArgumentError("forest(): no forest method for this object."))
    forest_cumul_trace(x; draw=draw, kwargs...)
end
# R's forest.default(x, vi, ...) and funnel.default(yi, vi, ...): `vi` may be given by position or by name
_up_vi(vi, kwargs) = vi === nothing && haskey(kwargs, :vi) ? (kwargs[:vi], Base.structdiff(values(kwargs), NamedTuple{(:vi,)})) :
                     (vi, values(kwargs))
# R: attr(yi, "slab"), attr(yi, "measure") and attr(yi, "ni") of an escalc() column, for the arguments that are not given
function _up_yattr(yi, kwargs, map)
    yi isa EscalcMethods.ECol || return kwargs
    a = EscalcMethods.attributes(yi)
    val(nm) = nm == "measure" && a[nm] isa AbstractVector ? first(a[nm]) : a[nm]
    nt = (; (arg => val(nm) for (nm, arg) in map if haskey(a, nm) && !haskey(kwargs, arg) && (nm == "measure" || length(a[nm]) == length(yi)))...)
    return merge(nt, kwargs)
end
function forest(x::AbstractVector{<:Union{Missing,Real}}, vi=nothing; draw::Bool=true, kwargs...)
    vi, kwargs = _up_vi(vi, kwargs)
    kwargs = _up_yattr(x, kwargs, ("slab" => :slab, "measure" => :measure))
    vi === nothing && !any(k -> k in (:sei, :ci_lb, :ci_ub), keys(kwargs)) &&
        throw(ErrorException("Must specify the 'vi' or 'sei' argument (or 'ci.lb' and 'ci.ub')."))
    forest_default_trace(_up_vec(x); vi=vi === nothing ? nothing : _up_vec(vi), draw=draw, kwargs...)
end
forest(x::Escalc; draw::Bool=true, kwargs...) =
    forest_default_trace(_up_vec(x.yi); vi=_up_vec(x.vi), measure=x.measure, draw=draw, kwargs...)

# funnel()
funnel(x::Union{RmaMh,RmaPeto,RmaMv,RmaGlmm,RmaLs}; draw::Bool=true, kwargs...) = funnel_trace(x; draw=draw, kwargs...)
function funnel(x::RmaUniSelmodel; draw::Bool=true, kwargs...)
    # R: a model with moderators needs rstandard(), which has no method for selection models
    x.int_only || throw(ArgumentError("Method not available for objects of class \"rma.uni.selmodel\"."))
    return funnel_trace(x; draw=draw, kwargs...)
end
function funnel(x::AbstractVector{<:Union{Missing,Real}}, vi=nothing; draw::Bool=true, kwargs...)
    vi, kwargs = _up_vi(vi, kwargs)
    vi === nothing && !any(k -> k == :sei, keys(kwargs)) && throw(ErrorException("Must specify the 'vi' or 'sei' argument."))
    kwargs = _up_yattr(x, kwargs, ("slab" => :slab, "measure" => :yi_measure, "ni" => :ni))
    funnel_default_trace(_up_vec(x); vi=vi === nothing ? nothing : _up_vec(vi), draw=draw, kwargs...)
end
funnel(x::Escalc; draw::Bool=true, kwargs...) =
    funnel_default_trace(_up_vec(x.yi); vi=_up_vec(x.vi), yi_measure=x.measure, draw=draw, kwargs...)
# a conv_*() result is an "escalc" data frame in R
forest(x::HelperFrame; kwargs...) = forest(_hf_escalc(x); kwargs...)
funnel(x::HelperFrame; kwargs...) = funnel(_hf_escalc(x); kwargs...)
# R's funnel.rma() on a trim-and-fill result: the observed and the filled-in studies are drawn in two steps, the
# filled-in ones with `pch_fill` (21); `col` and `bg` take one colour for each group (funnel_trace with `fill`)
function funnel(x::AbstractDict{String,Any}; draw::Bool=true, pch_fill=21, kwargs...)
    _up_class(x) === :trimfill || throw(ArgumentError("funnel(): no funnel method for this object."))
    fit = x["fit"]; fill = collect(Bool, x["fill"])
    # with no study filled in, R's `fill` has one value per study that was used (length k), but funnel.rma() reads it
    # with `not.na` (length k.f), which loses one study for each missing study among the first k rows of the data (the
    # last studies of the fit; none when the missing studies are the last rows); here all studies are drawn
    length(fill) == length(fit.not_na) || (fill = falses(length(fit.not_na)))
    xl = get(kwargs, :xlab, nothing)
    xl === nothing && (xl = _setlab(x.fit === nothing ? fit.measure : x.fit.measure, nothing, get(kwargs, :atransf, nothing), 1))
    us = get(kwargs, :slab, nothing)       # R compares a `slab` given here, not the labels of the result, with x$k.all
    us === nothing || length(us) == x["k.all"] ||
        throw(ArgumentError("Length of the 'slab' argument ($(length(us))) does not correspond to the size of the original dataset ($(x["k.all"]))."))
    funnel_trace(fit; draw=draw, fill=fill, pch_fill=pch_fill, k_all=x["k.all"], slab=x["slab"], xlab=xl, (k => v for (k, v) in kwargs if k != :xlab)...)
end
