# SPDX-License-Identifier: GPL-2.0-only
#
# Plots, round 2: plot() of rma.uni / rma.mh / rma.peto fits, plot.infl.rma.uni, gosh + plot.gosh.rma, cumul
# + plot.cumul.rma, plot.profile.rma, recording R's graphics calls (plot_trace.jl). Translated from metafor R/plot.rma.uni.r,
# plot.rma.mh.r, plot.rma.peto.r, plot.infl.rma.uni.r, gosh.rma.r, plot.gosh.rma.r, cumul.rma.{uni,mh,peto}.r,
# plot.cumul.rma.r, plot.profile.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer,
# GPL (>= 2); this file is distributed with the package under GPL-2.0-only.

using Distributions: Chisq

# ================================================================================ plot.rma.uni / .mh / .peto

"""
    plot_rma(x; rec=nothing, qqplot=false, forest_kw=(;), funnel_kw=(;), radial_kw=(;), qqnorm_kw=(;)) -> NamedTuple

Translation of R's `plot.rma.uni()`, `plot.rma.mh()` and `plot.rma.peto()`: a 2 x 2 panel (`par(mfrow = c(2,2))`, so
`par("cex")` is 0.83) with a forest plot, a funnel plot (residual funnel plot for models with moderators), a radial plot
(fitted vs. standardized residuals for models with moderators) and the standardized residuals. Returns `trace`.
With `qqplot = true` the last panel is the normal QQ plot of [`qqnorm`](@ref) instead (R passes its extra arguments on
to `qqnorm`; here they go in `qqnorm_kw`, e.g. `qqnorm_kw = (seed = 1234,)` for the envelope R draws after
`set.seed(1234)`).

- `na_action`: R's `options(na.action)`: `"na.exclude"` and `"na.pass"` keep a place for studies with missing values in the
  forest plot and in the plot of the standardized residuals, `"na.fail"` stops.
- `qqnorm_kw`: keyword arguments passed on to [`qqnorm`](@ref) when `qqplot = true` (R passes its extra arguments on to `qqnorm`).
"""
function plot_rma(x::Union{RmaUni,RmaMh,RmaPeto}; rec=nothing, qqplot::Bool=false, forest_kw=(;), funnel_kw=(;),
                  radial_kw=(;), qqnorm_kw=(;), na_action="na.omit", draw::Bool=false, file=nothing)
    na = _naact(na_action)                     # R: na.act <- getOption("na.action")
    isuni = x isa RmaUni
    isuni && (x.method == "GENQ" || x.k == 0) && throw(ArgumentError("plot_rma: unsupported model"))
    r = rec === nothing ? Recorder() : rec
    pc = 0.83; mf = (2, 2)
    bgc = _grey(-0.35); colna = _grey(-0.2)
    int_only = isuni ? x.int_only : true
    forest_trace(x; rec=r, par_cex=pc, mfrow=mf, na_action=na_action, forest_kw...)
    title!(r, "Forest Plot")
    tf = isuni && getfield(x, :rx) isa TrimfillRma ? getfield(x, :rx) : nothing     # R: funnel() of a trimfill() result draws the filled-in studies apart
    tf === nothing ? funnel_trace(x; rec=r, funnel_kw...) : funnel(tf; rec=r, draw=false, funnel_kw...)
    title!(r, int_only ? "Funnel Plot" : "Residual Funnel Plot")
    if int_only
        radial(x; rec=r, par_cex=pc, draw=false, radial_kw...)
        title!(r, "Radial Plot")
    else
        res = invoke(rstandard, Tuple{Rma}, x; na_action="na.pass")
        z = collect(Float64, res.z)
        pred = collect(Float64, fitted(x; na_action="na.pass"))
        any(isnan, pred) && throw(ErrorException("need finite 'xlim' values"))      # R: range(pred) of a missing fitted value
        zz = filter(!isnan, z)
        plot!(r, NaN, NaN; xlim=[minimum(filter(!isnan, pred)), maximum(filter(!isnan, pred))],
              ylim=[min(minimum(zz), -2.0), max(maximum(zz), 2.0)], bty="l", xlab="Fitted Value", ylab="Standardized Residual")
        abline!(r; h=0.0, lty="dashed")
        abline!(r; h=[-_qnorm_upper(0.025), _qnorm_upper(0.025)], lty="dotted")
        points!(r, pred, z; pch=21.0, bg=bgc)
        title!(r, "Fitted vs. Standardized Residuals")
    end
    if qqplot
        qqnorm(x; rec=r, draw=false, qqnorm_kw...)
        fig = draw ? render_trace(r.calls; file=file) : nothing
        return (trace=r.calls, rec=r, fig=fig)
    end
    res = invoke(rstandard, Tuple{Rma}, x; na_action="na.pass")
    z = collect(Float64, res.z)
    ids = collect(x.ids)
    notna = .!isnan.(z)
    # R (na.action = "na.omit", the default): z <- z[not.na]; ids <- x$ids[not.na]; studies without a residual are left out
    # ("na.exclude" / "na.pass": all studies keep their place, those without a residual are a gap in the line)
    if na == :omit
        length(ids) == length(z) && (ids = ids[notna])
        z = z[notna]; notna = trues(length(z))
    end
    k = length(z)
    zz = filter(!isnan, z)
    kk = collect(1.0:k)
    plot!(r, NaN, NaN; xlim=[1.0, float(k)], ylim=[min(minimum(zz), -2.0), max(maximum(zz), 2.0)], xaxt="n", xlab="Study", ylab="", bty="l")
    lines!(r, kk[notna], z[notna]; col=colna)
    lines!(r, kk, z)
    points!(r; x=kk, y=z, pch=21.0, bg=bgc)
    axis!(r; side=1.0, at=kk, labels=float.(ids))
    abline!(r; h=0.0, lty="dashed")
    abline!(r; h=[-_qnorm_upper(0.025), _qnorm_upper(0.025)], lty="dotted")
    title!(r, "Standardized Residuals")
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (trace=r.calls, rec=r, fig=fig)
end

# ================================================================================ plot.infl.rma.uni

# R: abbreviate(x$inf$slab, ...) (r_abbreviate() is the translation of R's abbreviate())
_plot_abbreviate(s::AbstractVector{<:AbstractString}, minlength::Integer=4; kw...) =
    r_abbreviate(s; minlength=minlength, kw...)

"""
    plot_infl(x::RmaList; plotinf=true, plotdfbs=false, dfbsnew=false, logcov=true, slab_style=1, las=0, pch=21, bg,
              bg_infl="red", col_na, minlength=4, strict=false, rec) -> NamedTuple

Translation of R's `plot.infl.rma.uni()` for the result of `influence(::RmaUni)` (read-only use of this version's `influence`).
`slab_style = 3` labels the studies with R's `abbreviate()` of the study labels ([`r_abbreviate`](@ref)); `minlength`
and `strict` are passed on to it, as R does with these extra arguments.

- `minlength`: the minimum length of an abbreviated study label (R's `abbreviate(minlength = 4)`); used with `slab_style = 3`.
- `strict`: if `true`, abbreviated labels are never longer than `minlength`, as R's `abbreviate(strict = TRUE)`; used with `slab_style = 3`.
`na.action` is R's default `na.omit`. Panel layout (`par(mfrow)`) is not part of the trace, as in the oracle.
"""
function plot_infl(x; plotinf=true, plotdfbs=false, dfbsnew::Bool=false, logcov::Bool=true, slab_style::Integer=1, las=0,
                   pch=21, bg=nothing, bg_infl="red", col_na=nothing, minlength::Integer=4, strict::Bool=false, rec=nothing,
                   draw::Bool=false, file=nothing)
    # R: if (!inherits(x, "infl.rma.uni")) stop(mstyle$stop("Argument 'x' must be an object of class \"infl.rma.uni\"."))
    (x isa Metafor.InflRma || (x isa RmaList && getfield(x, :cls) == "infl.rma.uni")) ||
        throw(ErrorException("Argument 'x' must be an object of class \"infl.rma.uni\"."))
    r = rec === nothing ? Recorder() : rec
    bgv = bg === nothing ? _grey(-0.35) : bg
    p = x.p; k = x.k
    which_inf = Int[]; which_dfbs = Int[]
    if plotinf isa Bool
        plotinf && (which_inf = collect(1:8))
    else
        w = [v for v in plotinf if v >= 1 && v <= 8]
        which_inf = unique(round.(Int, w))
        isempty(which_inf) && throw(ErrorException("Incorrect specification of the 'plotinf' argument."))
        plotinf = true
    end
    if plotdfbs isa Bool
        plotdfbs && (which_dfbs = collect(1:p))
    else
        w = [v for v in plotdfbs if v >= 1 && v <= p]
        which_dfbs = unique(round.(Int, w))
        isempty(which_dfbs) && throw(ErrorException("Incorrect specification of the 'plotdfbs' argument."))
        plotdfbs = true
    end
    (!plotinf && !plotdfbs) && throw(ErrorException("At least one of the arguments 'plotinf' or 'plotdfbs' must be TRUE."))
    ids = slab_style == 1 ? float.(x.ids) : slab_style == 2 ? string.(_slabs(x.inf)) :
          slab_style == 3 ? _plot_abbreviate(string.(_slabs(x.inf)), minlength; strict=strict) : nothing   # R: switch(5, ...) is NULL; axis(labels = NULL)
    isinfl = Bool[ismissing(v) ? false : (v isa AbstractFloat && isnan(v)) ? false : Bool(v) for v in x.is_infl]   # R: NA index selects nothing

    function panel!(main, zi_all, ylimf, hlines!; logy=false, finite_ylim::Bool=false)
        notna = .!isnan.(zi_all)
        zi = zi_all[notna]
        len = k - count(.!notna)
        infl = isinfl[notna]
        lab = ids === nothing ? nothing : ids[notna]
        finite_ylim && isempty(zi) && throw(ErrorException("need finite 'ylim' values"))   # R: min(numeric(0)) is Inf, and plot() stops
        if any(!isnan, zi)
            ylim = ylimf(zi)
            kw = logy ? (; log="y") : (;)
            plot!(r, NaN, NaN; xlim=[1.0, float(len)], ylim=ylim, xaxt="n", main=main, xlab="", ylab="", las=las, kw...)
            axis!(r; side=1.0, at=collect(1.0:len), labels=lab, xlab="", las=las)
            hlines!()
            xs = collect(1.0:len)
            lines!(r, xs, zi)
            points!(r; x=xs, y=zi, bg=bgv, pch=pch)
            points!(r; x=xs[infl], y=zi[infl], bg=bg_infl, pch=pch)
        else
            plot!(r, NaN, NaN; xlim=[0.0, 1.0], ylim=[0.0, 1.0], xaxt="n", yaxt="n", main=main, xlab="", ylab="")
        end
    end
    zcrit = _qnorm_upper(0.025)
    for w in which_inf
        if w == 1
            panel!("rstudent", collect(Float64, x.inf.rstudent),
                   zi -> [min(minimum(zi), -2.0, zcrit * -1) * 1.05, max(maximum(zi), 2.0, zcrit) * 1.05],
                   () -> (abline!(r; h=0.0, lty="dashed"); abline!(r; h=[-zcrit, zcrit], lty="dotted")))
        elseif w == 2
            d = 3 * sqrt(p / (k - p))
            panel!("dffits", collect(Float64, x.inf.dffits), zi -> [min(minimum(zi), -d) * 1.05, max(maximum(zi), d) * 1.05],
                   () -> (abline!(r; h=0.0, lty="dashed"); abline!(r; h=d, lty="dotted"); abline!(r; h=-d, lty="dotted")))
        elseif w == 3
            panel!("cook.d", collect(Float64, x.inf.cook_d), zi -> [0.0, maximum(zi) * 1.05],
                   () -> abline!(r; h=quantile(Chisq(x.m), 0.5), lty="dotted"))
        elseif w == 4
            panel!("cov.r", collect(Float64, x.inf.cov_r), zi -> [minimum(zi), maximum(zi)],
                   () -> abline!(r; h=1.0, lty="dashed"); logy=logcov)
        elseif w == 5
            panel!("tau2.del", collect(Float64, x.inf.tau2_del), zi -> [minimum(zi), maximum(zi)],
                   () -> abline!(r; h=float(x.tau2), lty="dashed"))
        elseif w == 6
            panel!("QE.del", collect(Float64, x.inf.QE_del), zi -> [minimum(zi), maximum(zi)],
                   () -> (abline!(r; h=float(x.QE), lty="dashed"); abline!(r; h=float(k - p), lty="dotted")))
        elseif w == 7
            panel!("hat", collect(Float64, x.inf.hat), zi -> [0.0, max(maximum(zi), 3 * p / k) * 1.05],
                   () -> (abline!(r; h=p / k, lty="dashed"); abline!(r; h=3 * p / k, lty="dotted")))
        elseif w == 8
            panel!("weight", collect(Float64, x.inf.weight), zi -> [0.0, maximum(zi) * 1.05],
                   () -> abline!(r; h=100 / k, lty="dashed"))
        end
    end
    if plotdfbs
        nms = [n for n in propertynames(x.dfbs) if n != :slab && n != :digits]
        for w in which_dfbs
            nm = nms[w]
            panel!("dfbs:  " * string(nm), collect(Float64, getproperty(x.dfbs, nm)), zi -> [minimum(zi) * 1.05, maximum(zi) * 1.05],
                   () -> (abline!(r; h=0.0, lty="dashed"); abline!(r; h=1.0, lty="dotted"); abline!(r; h=-1.0, lty="dotted")); finite_ylim=true)
        end
    end
    mf = plotinf ? get(Dict(2 => (2, 1), 3 => (3, 1), 4 => (2, 2), 5 => (5, 1), 6 => (3, 2), 7 => (7, 1), 8 => (4, 2)), length(which_inf), (1, 1)) : nothing
    fig = draw ? render_trace(r.calls; file=file, mfrow=mf) : nothing
    (trace=r.calls, rec=r, fig=fig, mfrow=mf)
end

# ================================================================================ gosh / plot.gosh.rma

"""
    gosh_data(x::RmaUni; refit=false, incl=nothing, threads=false) -> NamedTuple

Translation of R's `gosh.rma()` for `RmaUni` fits with exact enumeration of all subsets (`expand.grid` order; subsets with fewer
than `p` studies dropped; stable ordering by subset size). For intercept-only fits with method FE/EE/CE or DL (weighted,
no user weights) R uses a closed form per subset (`model` 1 / 2 in `.profile.rma.uni`); that closed form is used here too.
`refit = true` (or any other model) refits each subset with this version's `rma_uni` instead. Returns `res` (columns `k`, `QE`,
`I2`, `H2`, `tau2`, `tau` and the estimates: `estimate`, or the coefficient names), `incl` (Bool matrix), `fit`, `k`,
`int_only`, `method`, `measure`. `incl` (a Bool matrix, one row per subset) fits the given subsets instead of all of them;
[`gosh`](@ref) uses it for random subsets. `threads = true` spreads the closed-form fits over Julia's threads (R:
`parallel`); the numbers do not depend on it.
"""
# R: .profile.rma.uni(subset = TRUE) for model 1 (FE / EE / CE) and model 2 (DL): the closed-form fit of one subset
function _plot_gosh_closed(y::Vector{Float64}, v::Vector{Float64}, model::Int)
    kk = length(y)
    wi = 1 ./ v; sw = sum(wi); est = sum(wi .* y) / sw
    Q = 0.0; I2 = 0.0; H2 = 1.0; tau2 = 0.0
    if kk > 1
        Q = sum(wi .* (y .- est) .^ 2)
        I2 = max(0.0, 100 * (Q - (kk - 1)) / Q)
        H2 = Q / (kk - 1)
        if model == 2
            tau2 = max(0.0, (Q - (kk - 1)) / (sw - sum(wi .^ 2) / sw))
            wi = 1 ./ (v .+ tau2)
            est = sum(wi .* y) / sum(wi)
        end
    end
    est, [kk, Q, I2, H2, tau2]
end

function _plot_gosh_closed_threaded!(beta::Matrix{Float64}, het::Matrix{Float64}, incl, yi::Vector{Float64}, vi::Vector{Float64}, model::Int)
    Threads.@threads for i in 1:size(incl, 1)
        val = incl[i, :]
        beta[i, 1], het[i, :] = _plot_gosh_closed(yi[val], vi[val], model)
    end
    nothing
end

function gosh_data(x::RmaUni; refit::Bool=false, incl=nothing, threads::Bool=false)
    x.k == 1 && throw(ErrorException("Stopped because k = 1."))
    k = x.k; p = x.p
    if incl === nothing
        Ntot = sum(binomial(big(k), big(j)) for j in p:k)
        Ntot <= 10^6 || throw(ArgumentError("gosh_data: more than 10^6 subsets; use gosh(x; subsets=...) for random subsets."))
        full = [[(r >> (j - 1)) & 1 == 1 for j in 1:k] for r in 0:(2^k - 1)]
        rows = [v for v in full if count(v) >= p]
        incl = permutedims(reduce(hcat, rows))                  # nrow x k (Bool)
    end
    model = 0
    if !refit && x.int_only && x.weighted && x.weights === nothing
        x.method in ("FE", "EE", "CE") && (model = 1)
        x.method == "DL" && (model = 2)
    end
    n = size(incl, 1)
    ncoef = x.int_only ? 1 : size(x.X, 2)
    beta = fill(NaN, n, ncoef); het = fill(NaN, n, 5)
    yi = x.yi; vi = x.vi
    threaded = threads && model >= 1 && Threads.nthreads() > 1
    # R: parallel = "snow" / "multicore". The closed-form fits are independent, so they are spread over Julia's
    # threads (start Julia with --threads); every subset gives the same numbers as in the loop below.
    threaded && _plot_gosh_closed_threaded!(beta, het, incl, yi, vi, model)
    for i in (threaded ? (1:0) : (1:n))
        val = incl[i, :]
        if model >= 1
            beta[i, 1], het[i, :] = _plot_gosh_closed(yi[val], vi[val], model)
        else
            res = try
                with_logger(NullLogger()) do
                    rma_uni(x.yi_f[x.not_na], x.vi_f[x.not_na]; weights=x.weights, mods=x.X, intercept=false, method=x.method,
                            weighted=x.weighted, test=x.test, level=x.level, control=x.user_control,
                            tau2=x.tau2_fix ? x.tau2 : nothing, subset=val, skipr2=true)
                end
            catch
                nothing
            end
            (res === nothing || any(res.coef_na)) && continue
            mv(z) = ismissing(z) ? NaN : float(z isa AbstractVector ? z[1] : z)
            beta[i, :] = res.beta
            het[i, :] = [res.k, mv(res.QE), mv(res.I2), mv(res.H2), mv(res.tau2)]
        end
    end
    all(isnan, het) && throw(ErrorException("All model fits failed."))
    het[:, 1] = float.(vec(sum(incl; dims=2)))
    ord = sortperm(het[:, 1]; alg=MergeSort)                    # stable, as R's order()
    het = het[ord, :]; beta = beta[ord, :]; incl = incl[ord, :]
    names = x.int_only ? ["estimate"] : copy(x.coefnames)
    cols = Pair{Symbol,Vector{Float64}}[:k => het[:, 1], :QE => het[:, 2], :I2 => het[:, 3], :H2 => het[:, 4], :tau2 => het[:, 5],
                                         :tau => sqrt.(het[:, 5])]
    for (j, nm) in enumerate(names)
        push!(cols, Symbol(nm) => beta[:, j])
    end
    res = (; cols...)
    fit = [all(!isnan(res[c][i]) for c in keys(res)) for i in 1:n]
    (res=res, incl=incl, fit=fit, k=k, int_only=x.int_only, method=x.method, measure=x.measure)
end

const _plot_hetlab = Dict("QE" => "Q", "I2" => "I^2", "H2" => "H^2", "tau2" => "tau^2", "tau" => "tau")

"""
    plot_gosh(g; het="I2", pch=16, cex, out, col, alpha, border, xlim, ylim, xhist=true, yhist=true, hh=0.3, breaks,
              adjust, lwd, labels, trim, rec) -> NamedTuple

Translation of R's `plot.gosh.rma()` (`g` from [`gosh`](@ref) or [`gosh_data`](@ref)). For intercept-only fits: the scatter
plot of the estimates against the heterogeneity statistic with marginal histograms and kernel density estimates. For
models with moderators: R's `pairs()` scatter plot matrix of the heterogeneity statistic and the coefficients, with a
histogram and kernel density estimate in each diagonal panel (the trace records the calls of the diagonal panels and
then one `pairs` record with the matrix, column by column, and `pch`, `cex`, `col`, `labels`). `hist()` break points
and `density()` (bw.nrd0, binned FFT estimate on 512 points) are replicated exactly (plot_r_helpers.jl). `trim` (a
proportion, or one per plotted variable, or a vector of 2-vectors with a lower and an upper proportion) drops the
subsets whose values fall in the tails, as R's `trim` argument does.
"""
function plot_gosh(g; het::AbstractString="I2", pch=16.0, cex=nothing, out=nothing, col=nothing, alpha=nothing, border=nothing,
                   xlim=nothing, ylim=nothing, xhist::Bool=true, yhist::Bool=true, hh=0.3, breaks="Sturges", adjust=1.0,
                   lwd=2.0, labels=nothing, trim=nothing, rec=nothing, draw::Bool=false, file=nothing)
    r = rec === nothing ? Recorder() : rec
    het in ("QE", "I2", "I^2", "H2", "H^2", "tau2", "tau^2", "tau") || throw(ArgumentError("'arg' should be one of “QE”, “I2”, “I^2”, “H2”, “H^2”, “tau2”, “tau^2”, “tau”"))
    het = replace(het, "^" => "")
    (het in ("tau2", "tau") && g.method in ("FE", "EE", "CE")) && throw(ErrorException("Cannot plot 'tau2' for equal/fixed-effects models."))
    cexv = cex === nothing ? 0.5 : float(cex)
    trim === nothing || (g = _plot_gosh_trim(g, het, trim))
    res = g.res; nres = length(res.k)
    hetv = collect(Float64, getproperty(res, Symbol(het)))
    estv = g.int_only ? collect(Float64, res.estimate) : Float64[]
    alphav = alpha === nothing ? [float(nres)^(-0.2)] : (alpha isa AbstractVector ? Float64.(alpha) : [float(alpha)])
    length(alphav) == 1 && (alphav = [alphav[1], 0.5, 0.9])
    length(alphav) == 2 && (alphav = [alphav[1], alphav[2], 0.9])
    missout = out === nothing
    local col_pnts, col_hist, col_line, col_pnts_i, col_hist_i, col_hist_o, col_line_i, col_line_o
    local isout
    if missout
        c = col === nothing ? "black" : String(col)
        col_pnts = _plot_colalpha(c, alphav[1]); col_hist = _plot_colalpha(c, alphav[2]); col_line = _plot_colalpha(c, alphav[3])
    else
        out isa Number || throw(ErrorException("Argument 'out' should only specify a single study."))
        o = round(Int, out)
        (o > g.k || o < 1) && throw(ErrorException("Non-existing study chosen as potential outlier."))
        cc = col === nothing ? ["red", "blue"] : col isa AbstractString ? [String(col)] : collect(String, col)
        length(cc) == 2 || throw(ErrorException("Argument 'col' should specify two colors when argument 'out' is used."))
        isout = g.incl[:, o]
        co = _plot_colalpha(cc[1], alphav[1]); ci = _plot_colalpha(cc[2], alphav[1])
        col_pnts = [isout[i] ? co : ci for i in 1:nres]
        col_hist_o = _plot_colalpha(cc[1], alphav[2]); col_hist_i = _plot_colalpha(cc[2], alphav[2])
        col_line_o = _plot_colalpha(cc[1], alphav[3]); col_line_i = _plot_colalpha(cc[2], alphav[3])
    end
    borderv = border === nothing ? _grey(-0.1) : border
    borderv = borderv isa AbstractVector ? collect(borderv) : [borderv, borderv]
    hhv = hh isa AbstractVector ? Float64.(hh) : [float(hh), float(hh)]
    g.int_only && (any(<(0), hhv) || any(>(1), hhv)) && throw(ErrorException("Invalid value(s) specified for 'hh' argument."))
    brk = breaks isa Tuple ? collect(Any, breaks) : Any[breaks, breaks]
    adj = adjust isa AbstractVector ? Float64.(adjust) : [float(adjust), float(adjust)]
    lwdv = lwd isa AbstractVector ? Float64.(lwd) : [float(lwd), float(lwd)]
    if !g.int_only
        coefs = collect(keys(res))[7:end]
        labv = labels !== nothing ? labels :
               "expression(" * join(vcat(het == "QE" ? "Q[E]" : _plot_hetlab[het], ["\"" * string(c) * "\"" for c in coefs]), ", ") * ")"
        return _plot_gosh_pairs(r, g, hetv, coefs, missout, missout ? nothing : isout, pch, cexv, col_pnts,
                                missout ? (col_hist, col_line) : (col_hist_i, col_hist_o, col_line_i, col_line_o),
                                borderv, hhv, brk, adj, lwdv, labv, draw, file)
    end
    labs = labels === nothing ? [_setlab(g.measure, nothing, nothing, 2), "expression(" * _plot_hetlab[het] * ")"] : collect(String, labels)
    if het == "QE"
        labs[2] = "expression(Q)"
    end
    # layout
    if xhist && yhist
        layout!(r; mat=vec([1.0 2.0; 3.0 4.0]), widths=[1 - hhv[2], hhv[2]], heights=[hhv[1], 1 - hhv[1]])
    elseif xhist && !yhist
        layout!(r; mat=[1.0, 2.0], heights=[hhv[1], 1 - hhv[1]])
    elseif !xhist && yhist
        layout!(r; mat=[1.0, 2.0], widths=[1 - hhv[2], hhv[2]])
    end
    hx = hist!(r, estv; breaks=brk[1])
    hy = hist!(r, hetv; breaks=brk[2])
    xlimv = xlim === nothing ? nothing : collect(Float64, xlim)
    ylimv = ylim === nothing ? nothing : collect(Float64, ylim)
    local hxo, hxi, hyo, hyi
    if missout
        xlimv === nothing && (xlimv = [minimum(hx.breaks), maximum(hx.breaks)])
        ylimv === nothing && (ylimv = [minimum(hy.breaks), maximum(hy.breaks)])
        if xhist
            d = density!(r, estv; adjust=adj[1], na_rm=true)
            brks = hx.breaks
            plot!(r, nothing; xlim=xlimv, ylim=[0.0, max(maximum(hx.density), maximum(d.y))], xlab="", ylab="", xaxt="n", yaxt="n", bty="n")
            rect!(r, brks[1:end-1], 0.0, brks[2:end], hx.density; col=col_hist, border=borderv[1])
            lwdv[1] > 0 && lines!(r, d.x, d.y; lwd=lwdv[1], col=col_line)
        end
    else
        hxo = hist!(r, estv[isout]; breaks=hx.breaks)
        hxi = hist!(r, estv[.!isout]; breaks=hx.breaks)
        hyo = hist!(r, hetv[isout]; breaks=hy.breaks)
        hyi = hist!(r, hetv[.!isout]; breaks=hy.breaks)
        xlimv === nothing && (xlimv = [min(minimum(hxo.breaks), minimum(hxi.breaks)), max(maximum(hxo.breaks), maximum(hxi.breaks))])
        ylimv === nothing && (ylimv = [min(minimum(hyo.breaks), minimum(hyi.breaks)), max(maximum(hyo.breaks), maximum(hyi.breaks))])
        if xhist
            do_ = density!(r, estv[isout]; adjust=adj[1], na_rm=true)
            di = density!(r, estv[.!isout]; adjust=adj[1], na_rm=true)
            plot!(r, nothing; xlim=xlimv, ylim=[0.0, max(maximum(hxo.density), maximum(hxi.density), maximum(do_.y), maximum(di.y))],
                  xlab="", ylab="", xaxt="n", yaxt="n", bty="n")
            rect!(r, hxi.breaks[1:end-1], 0.0, hxi.breaks[2:end], hxi.density; col=col_hist_i, border=borderv[1])
            rect!(r, hxo.breaks[1:end-1], 0.0, hxo.breaks[2:end], hxo.density; col=col_hist_o, border=borderv[1])
            if lwdv[1] > 0
                lines!(r, di.x, di.y; lwd=lwdv[1], col=col_line_i)
                lines!(r, do_.x, do_.y; lwd=lwdv[1], col=col_line_o)
            end
        end
    end
    plot!(r, estv, hetv; xlim=xlimv, ylim=ylimv, pch=pch, cex=cexv, col=col_pnts, bty="l", xlab=labs[1], ylab=labs[2])
    if missout
        if yhist
            d = density!(r, hetv; adjust=adj[2], na_rm=true)
            brks = hy.breaks
            plot!(r, nothing; xlim=[0.0, max(maximum(hy.density), maximum(d.y))], ylim=ylimv, xlab="", ylab="", xaxt="n", yaxt="n", bty="n")
            rect!(r, 0.0, brks[1:end-1], hy.density, brks[2:end]; col=col_hist, border=borderv[2])
            lwdv[2] > 0 && lines!(r, d.y, d.x; lwd=lwdv[2], col=col_line)
        end
    else
        if yhist
            do_ = density!(r, hetv[isout]; adjust=adj[2], na_rm=true)
            di = density!(r, hetv[.!isout]; adjust=adj[2], na_rm=true)
            plot!(r, nothing; xlim=[0.0, max(maximum(hyo.density), maximum(hyi.density), maximum(do_.y), maximum(di.y))], ylim=ylimv,
                  xlab="", ylab="", xaxt="n", yaxt="n", bty="n")
            rect!(r, 0.0, hyi.breaks[1:end-1], hyi.density, hyi.breaks[2:end]; col=col_hist_i, border=borderv[2])
            rect!(r, 0.0, hyo.breaks[1:end-1], hyo.density, hyo.breaks[2:end]; col=col_hist_o, border=borderv[2])
            if lwdv[2] > 0
                lines!(r, di.y, di.x; lwd=lwdv[2], col=col_line_i)
                lines!(r, do_.y, do_.x; lwd=lwdv[2], col=col_line_o)
            end
        end
    end
    (xhist || yhist) && layout!(r; mat=1.0)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (trace=r.calls, rec=r, fig=fig)
end

# R: the `trim` argument of plot.gosh.rma(): drop the subsets with a value below the trim[i][1] quantile or above the
# 1 - trim[i][end] quantile of plotted variable i (the heterogeneity statistic, then the estimates)
function _plot_gosh_trim(g, het::AbstractString, trim)
    res = g.res
    cols = vcat(Symbol(het), collect(keys(res))[7:end])
    tr = trim isa Number ? fill(trim, length(keys(res)) - 4) : collect(trim)
    n = length(res.k)
    del = falses(n)
    for (i, c) in enumerate(cols)
        v = collect(Float64, res[c])
        ok = filter(!isnan, v)
        lo = _plot_quantile7(ok, float(first(tr[i]))); hi = _plot_quantile7(ok, 1 - float(last(tr[i])))
        for j in 1:n
            (v[j] < lo || v[j] > hi) && (del[j] = true)       # as in R, a subset with a missing value is kept
        end
    end
    keep = .!del
    merge(g, (res=map(v -> v[keep], res), incl=g.incl[keep, :], fit=g.fit[keep]))
end

# R: the pairs() branch of plot.gosh.rma() (models with moderators): panel.hist() on the diagonal, points elsewhere
function _plot_gosh_pairs(r::Recorder, g, hetv, coefs, missout::Bool, isout, pch, cexv, col_pnts, cols, borderv, hhv, brk,
                          adj, lwdv, labv, draw::Bool, file)
    X = hcat(hetv, [collect(Float64, g.res[c]) for c in coefs]...)
    nc = size(X, 2)
    diag = Vector{Vector{TraceCall}}(undef, nc)                 # drawable copy of each diagonal panel
    for j in 1:nc
        x = X[:, j]
        i0 = length(r.calls)
        h = hist!(r, x; breaks=brk[1])
        if missout
            brks = h.breaks
            y = h.density
            rect!(r, brks[1:end-1], 0.0, brks[2:end], y ./ maximum(y); col=cols[1], border=borderv[1])
            d = density!(r, x; adjust=adj[1], na_rm=true)
            lwdv[1] > 0 && lines!(r, d.x, d.y ./ maximum(y); lwd=lwdv[1], col=cols[2])
        else
            ho = hist!(r, x[isout]; breaks=h.breaks)
            hi = hist!(r, x[.!isout]; breaks=h.breaks)
            m = max(maximum(ho.density), maximum(hi.density))
            rect!(r, hi.breaks[1:end-1], 0.0, hi.breaks[2:end], hi.density ./ m; col=cols[1], border=borderv[1])
            rect!(r, ho.breaks[1:end-1], 0.0, ho.breaks[2:end], ho.density ./ m; col=cols[2], border=borderv[1])
            do_ = density!(r, x[isout]; adjust=adj[1], na_rm=true)
            di = density!(r, x[.!isout]; adjust=adj[1], na_rm=true)
            if lwdv[1] > 0
                lines!(r, di.x, di.y ./ m; lwd=lwdv[1], col=cols[3])
                lines!(r, do_.x, do_.y ./ m; lwd=lwdv[1], col=cols[4])
            end
        end
        box!(r)
        diag[j] = r.calls[i0+1:end]
    end
    push!(r.calls, TraceCall("pairs", Dict{String,Any}("x" => vec(X), "ncol" => float(nc), "pch" => _plot_val(pch), "cex" => cexv,
                                                      "col" => col_pnts, "labels" => labv), nothing))
    fig = nothing
    if draw                                                      # the scatter plot matrix as nc x nc panels
        rr = Recorder()
        fin(v) = filter(isfinite, v)
        nms = vcat(labv isa AbstractString ? "" : string(labv[1]), string.(coefs))
        labv isa AbstractVector && (nms = string.(labv))
        for i in 1:nc, j in 1:nc
            xr = [minimum(fin(X[:, j])), maximum(fin(X[:, j]))]
            if i == j
                plot!(rr, NaN, NaN; xlim=xr, ylim=[0.0, 1.2 + hhv[1]], yaxs="i", xlab="", ylab="", main=nms[j], yaxt="n")
                append!(rr.calls, [c for c in diag[j] if c.fn in ("rect", "lines")])
            else
                plot!(rr, X[:, j], X[:, i]; xlim=xr, ylim=[minimum(fin(X[:, i])), maximum(fin(X[:, i]))], pch=pch, cex=cexv,
                      col=col_pnts, xlab="", ylab="")
            end
        end
        fig = render_trace(rr.calls; file=file, mfrow=(nc, nc))
    end
    (trace=r.calls, rec=r, fig=fig)
end

# ================================================================================ cumul / plot.cumul.rma

# R's cumul() refits inside try(..., silent=TRUE): a refit that stops leaves its row NA. Only the errors a fit stops with
# count as that; any other exception (a missing field, a missing method) is a fault of this code and must surface.
_refit_stopped(e) = e isa Union{ArgumentError,ErrorException,DomainError,LinearAlgebra.SingularException,
                                LinearAlgebra.PosDefException,LinearAlgebra.LAPACKException} && !_is_nofield_error(e)

# A missing field: FieldError from Julia 1.12 on; Julia 1.10 and 1.11 have no FieldError and throw
# ErrorException("type T has no field f") (getfield itself does so there). `_nofield_error` builds the one this Julia uses.
@static if isdefined(Core, :FieldError)
    _nofield_error(T::Type, f::Symbol) = Core.FieldError(T, f)
else
    _nofield_error(T::Type, f::Symbol) = ErrorException("type $(nameof(T)) has no field $f")
end
_is_nofield_error(e) = (isdefined(Core, :FieldError) && e isa Core.FieldError) ||
                       (e isa ErrorException && occursin(r"^type \S+ has no field ", e.msg))

"""
    cumul_plot_data(x; order=nothing, transf=nothing, targs=nothing, collapse=false, decreasing=false, digits=nothing) -> NamedTuple

Translation of R's `cumul.rma.uni()`, `cumul.rma.mh()` and `cumul.rma.peto()` (private helper of the plot functions: the
this version's `cumul` is not touched). Studies are added in the order given by `order` (default: data order) and the
model is refitted on the first `i` studies with this version's own `rma_uni` / `rma_mh` / `rma_peto`. Returns R's list
(`k`, `estimate`, `se`, `zval` (`tval` for t tests), `pval`, `ci_lb`, `ci_ub`, `Q`, `Qp`, `tau2` (not for FE/EE/CE and
not for MH / Peto), `I2`, `H2`, `slab`, `ids`, `order`, `digits`, `level`, `test`, `measure`) plus `slab_null`, `transf`.
`digits` defaults to R's default vector (4 for all 9 entries). Not translated: `rma.glmm`, `code1`/`code2` hooks.
"""
function cumul_plot_data(x::Union{RmaUni,RmaMh,RmaPeto}; order=nothing, transf=nothing, targs=nothing, collapse::Bool=false,
                  decreasing::Bool=false, digits=nothing)
    isuni = x isa RmaUni
    isuni && !x.int_only && throw(ErrorException("Method only applicable to models without moderators."))
    kall = x.k_all
    if order === nothing
        orvar = collect(1.0:kall); collapse = false
    else
        length(order) == kall || throw(ArgumentError("Length of the 'order' argument ($(length(order))) does not correspond to the size of the original dataset ($kall)."))
        orvar = collect(Float64, order)
    end
    length(x.ids) == length(orvar) || (orvar = orvar[x.ids])       # R: orvar <- .getsubset(orvar, x$subset)
    keep = .!isnan.(orvar)
    ord = sortperm(orvar; rev=decreasing, alg=MergeSort)
    ord = [i for i in ord if keep[i]]
    yi = x.yi_f[ord]; vi = x.vi_f[ord]
    not_na = x.not_na[ord]
    slab = _slabs(x)[ord]; ids = x.ids[ord]
    orv = orvar[ord]
    uorvar = collapse ? unique(orv) : orv
    ko = length(uorvar)
    kv = fill(NaN, ko); beta = fill(NaN, ko); se = fill(NaN, ko); zval = fill(NaN, ko); pval = fill(NaN, ko)
    cilb = fill(NaN, ko); ciub = fill(NaN, ko); QE = fill(NaN, ko); QEp = fill(NaN, ko); tau2 = fill(NaN, ko)
    I2 = fill(NaN, ko); H2 = fill(NaN, ko); show = fill(true, ko)
    mv(z) = ismissing(z) ? NaN : float(z isa AbstractVector ? z[1] : z)
    kf = length(yi)
    if !isuni
        # R: cumul.rma.mh() refits from x1i, x2i, t1i, t2i for IRR and IRD (person-time data)
        od = x.outdat_f
        cellkw = x isa RmaMh && x.measure in ("IRR", "IRD") ?
                 (; x1i=od.x1i[ord], x2i=od.x2i[ord], t1i=od.t1i[ord], t2i=od.t2i[ord]) :
                 (; ai=od.ai[ord], bi=od.bi[ord], ci=od.ci[ord], di=od.di[ord])
    end
    for i in 1:ko
        local incl::Vector{Bool}
        if collapse
            if all(.!not_na[orv .== uorvar[i]])
                show[i] = false; continue
            end
            incl = [o in uorvar[1:i] for o in orv]
        else
            if !not_na[i]
                show[i] = false; continue
            end
            incl = [j <= i for j in 1:kf]
        end
        res = try
            with_logger(NullLogger()) do
                if isuni
                    rma_uni(yi, vi; weights=x.weights_f === nothing ? nothing : x.weights_f[ord], intercept=true, method=x.method,
                            weighted=x.weighted, test=x.test, level=x.level, tau2=x.tau2_fix ? x.tau2 : nothing,
                            control=x.user_control, subset=incl)
                elseif x isa RmaMh
                    rma_mh(; cellkw..., measure=x.measure, add=x.add, to=x.to, drop00=x.drop00,
                           correct=x.correct, level=x.level, subset=incl)
                else
                    rma_peto(; cellkw..., add=x.add, to=x.to, drop00=x.drop00, level=x.level, subset=incl)
                end
            end
        catch e
            _refit_stopped(e) || rethrow()     # R: try(..., silent=TRUE) skips a refit that stops, nothing else
            nothing
        end
        res === nothing && continue
        kv[i] = res.k; beta[i] = mv(res.beta); se[i] = mv(res.se); zval[i] = mv(res.zval); pval[i] = mv(res.pval)
        cilb[i] = mv(res.ci_lb); ciub[i] = mv(res.ci_ub); QE[i] = mv(res.QE); QEp[i] = mv(res.QEp)
        isuni && (tau2[i] = mv(res.tau2))
        I2[i] = mv(res.I2); H2[i] = mv(res.H2)
    end
    transf_f = transf
    if transf === true && !isuni && x.measure in ("OR", "RR", "IRR", "PETO")
        transf_f = exp
    elseif transf === true && x isa RmaPeto
        transf_f = exp
    end
    istransf = false
    if transf_f isa Function
        beta = _plot_sapply(transf_f, beta, targs); se = fill(NaN, ko)
        cilb = _plot_sapply(transf_f, cilb, targs); ciub = _plot_sapply(transf_f, ciub, targs)
        istransf = true
    end
    cilb, ciub = _plot_psort(cilb, ciub)
    sh = show
    names = Symbol[:k, :estimate, :se, x.test in ("knha", "adhoc", "t") ? :tval : :zval, :pval, :ci_lb, :ci_ub, :Q, :Qp]
    vals = Any[kv[sh], beta[sh], se[sh], zval[sh], pval[sh], cilb[sh], ciub[sh], QE[sh], QEp[sh]]
    if isuni && !(x.method in ("FE", "EE", "CE"))
        push!(names, :tau2); push!(vals, tau2[sh])
    end
    push!(names, :I2, :H2); push!(vals, I2[sh], H2[sh])
    if collapse
        push!(names, :slab, :slab_null, :order); push!(vals, uorvar[sh], false, uorvar[sh])
    else
        push!(names, :slab, :ids, :slab_null, :order); push!(vals, slab[sh], ids[sh], x.slab_null, uorvar[sh])
    end
    push!(names, :digits, :transf, :level, :test)
    push!(vals, digits === nothing ? fill(4.0, 9) : (digits isa AbstractVector ? Float64.(digits) : fill(float(digits), 9)), istransf, x.level, x.test)
    if !istransf
        push!(names, :measure); push!(vals, x.measure)
    end
    NamedTuple{Tuple(names)}(Tuple(vals))
end

"""
    plot_cumul(x; yaxis, xlim, ylim, xlab, ylab, at, transf, atransf, targs, digits, cols, grid=true, pch=19, cex=1,
               lwd=2, na_action="na.omit", rec) -> NamedTuple

Translation of R's `plot.cumul.rma()` for the list returned by [`cumul_plot_data`](@ref). Returns R's data frame as `estim`, `yval`,
`col`, plus `trace`.
"""
function plot_cumul(x; yaxis=nothing, xlim=nothing, ylim=nothing, xlab=nothing, ylab=nothing, at=nothing, transf=nothing,
                    atransf=nothing, targs=nothing, digits=nothing, cols=nothing, grid=true, pch=19.0, cex=1.0, lwd=2.0,
                    rec=nothing, at_lab=nothing, na_action="na.omit", draw::Bool=false, file=nothing)
    na = _naact(na_action)                     # R: na.act <- getOption("na.action")
    r = rec === nothing ? Recorder() : rec
    hastau2 = hasproperty(x, :tau2)
    colsv = cols === nothing ? [_grey(-0.2), _grey(-0.8)] : collect(String, cols)
    if yaxis === nothing
        yaxis = hastau2 ? "tau2" : "I2"
    else
        yaxis in ("tau2", "tau", "I2", "H2") || throw(ArgumentError("'arg' should be one of “tau2”, “tau”, “I2”, “H2”"))
        hastau2 || throw(ErrorException("Cannot use yaxis=\"$yaxis\" for equal/fixed-effects models."))
    end
    transf_f = transf isa Function ? transf : nothing
    atransf_f = atransf isa Function ? atransf : nothing
    (transf_f !== nothing && atransf_f !== nothing) && throw(ErrorException("Use either 'transf' or 'atransf' to specify a transformation (not both)."))
    xlab_ = xlab === nothing ? _setlab(x.measure, transf_f, atransf_f, 2) : xlab
    ylab_ = ylab !== nothing ? ylab : yaxis == "tau2" ? "expression(paste(\"Amount of Heterogeneity \", (tau^2)))" :
            yaxis == "tau" ? "expression(paste(\"Amount of Heterogeneity \", (tau)))" :
            yaxis == "I2" ? "expression(paste(\"Percentage of Variability due to Heterogeneity \", (I^2)))" :
            "expression(paste(\"Ratio of Total Variability to Sampling Variability \", (H^2)))"
    digv = digits === nothing ? (yaxis in ("tau2", "tau") ? Any[2, 3] : Any[2, 1]) : (digits isa AbstractVector ? collect(Any, digits) : Any[digits, digits])
    gridcol = _grey(-0.2)
    if grid isa AbstractString
        gridcol = grid; grid = true
    end
    estim = collect(Float64, x.estimate)
    yval = yaxis == "tau2" ? collect(Float64, x.tau2) : yaxis == "tau" ? sqrt.(collect(Float64, x.tau2)) :
           yaxis == "I2" ? collect(Float64, x.I2) : collect(Float64, x.H2)
    ok = .!(isnan.(estim) .| isnan.(yval))
    na == :fail && !all(ok) && throw(ErrorException("Missing values in results."))
    na == :omit && (estim = estim[ok]; yval = yval[ok])
    k = length(estim)
    transf_f !== nothing && (estim = _plot_sapply(transf_f, estim, targs))
    xlimv = xlim === nothing ? [minimum(filter(!isnan, estim)), maximum(filter(!isnan, estim))] : sort(collect(Float64, xlim))
    ylimv = ylim === nothing ? [minimum(filter(!isnan, yval)), maximum(filter(!isnan, yval))] : sort(collect(Float64, ylim))
    if at !== nothing
        xlimv = [min(xlimv[1], minimum(at)), max(xlimv[2], maximum(at))]
    end
    plot!(r, NaN, NaN; xlim=xlimv, ylim=ylimv, xlab=xlab_, ylab=ylab_, xaxt="n", yaxt="n")
    usr = r.usr
    atv = at === nothing ? _axticks(usr[1], usr[2]) : Float64[a for a in at if a > usr[1] && a < usr[2]]
    at_labv = at_lab !== nothing ? String.(at_lab) :
              r_fmtx(atransf_f === nothing ? atv : _plot_sapply(atransf_f, atv, targs), _plot_dig(digv[1]); drop0=_plot_isint(digv[1]))
    axis!(r; side=1.0, at=atv, labels=at_labv)
    aty = _axticks(usr[3], usr[4])
    axis!(r; side=2.0, at=aty, labels=r_fmtx(aty, _plot_dig(digv[2]); drop0=_plot_isint(digv[2])))
    if grid === true
        abline!(r; v=atv, lty="dotted", col=gridcol)
        abline!(r; h=aty, lty="dotted", col=gridcol)
    end
    colspts = _plot_colorramppalette(colsv, k)
    for i in 1:k-1
        (isnan(estim[i]) || isnan(estim[i+1]) || isnan(yval[i]) || isnan(yval[i+1])) && continue
        es = _plot_approx_n(estim[i], estim[i+1], 50)
        ys = _plot_approx_n(yval[i], yval[i+1], 50)
        colslines = _plot_colorramppalette([colspts[i], colspts[i+1]], 50)
        segments!(r, es[1:49], ys[1:49], es[2:50], ys[2:50]; col=colslines, lwd=lwd)
    end
    points!(r; x=estim, y=yval, pch=pch, col=colspts, cex=cex)
    box!(r)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (estim=estim, yval=yval, col=colspts, trace=r.calls, rec=r, fig=fig)
end

# ================================================================================ plot.profile.rma

# a field of a profile object, which is a `Dict` with R's names (the results of profile()) or a `NamedTuple` / struct
_plot_pf_key(k::AbstractString) = Symbol(replace(k, "." => "_"))
_plot_pf_has(p, k::AbstractString) = p isa AbstractDict ? haskey(p, k) : hasproperty(p, _plot_pf_key(k))
_plot_pf_get(p, k::AbstractString, default=nothing) =
    !_plot_pf_has(p, k) ? default : p isa AbstractDict ? p[k] : getproperty(p, _plot_pf_key(k))
# profiled values handed over from R: a missing value (`missing`, `nothing`, or the text "NA" / "NaN" of a JSON export)
# is NaN, as for a point that could not be fitted
_plot_pf_nums(v) = Float64[(e === missing || e === nothing || (e isa AbstractString && e in ("NA", "NaN"))) ? NaN : float(e) for e in v]
# the name of the profiled component (R: the first element of the object)
function _plot_pf_comp(p)
    for k in ("tau2", "tau", "sigma2", "sigma", "rho", "gamma2", "gamma", "phi", "delta", "alpha")
        _plot_pf_has(p, k) && return k
    end
    throw(ArgumentError("plot_profile: the profile object has no profiled values (tau2, sigma2, rho, gamma2, phi, delta or alpha)."))
end
# the plotmath symbol of a component and what follows its index (R: sigma[1]^2, rho[2], ...)
const _plot_pf_sym = Dict("tau2" => ("tau", "^2"), "tau" => ("tau", ""), "sigma2" => ("sigma", "^2"), "sigma" => ("sigma", ""),
                          "rho" => ("rho", ""), "gamma2" => ("gamma", "^2"), "gamma" => ("gamma", ""), "phi" => ("phi", ""),
                          "delta" => ("delta", ""), "alpha" => ("alpha", ""))
# R: the xlab and title that profile.rma.uni / .mv / .ls / .uni.selmodel store in the object (deparsed plotmath).
# `pos` is the position of the component, or `nothing` when the model has only one component of that kind:
#   expression(paste(sigma^2, " Value"))   and   expression(paste("Profile Plot for ", sigma^2))
#   sigma[2]^2 ~ "Value"                   and   "Profile Plot for" ~ sigma[2]^2
function _plot_pf_labels(comp::AbstractString, pos)
    a, b = _plot_pf_sym[comp]
    pos === nothing && return ("expression(paste($a$b, \" Value\"))", "expression(paste(\"Profile Plot for \", $a$b))")
    ("$a[$pos]$b ~ \"Value\"", "\"Profile Plot for\" ~ $a[$pos]$b")
end
# The components that profile() of a fit goes through, in its order: (name, position, number of components of that
# kind in the model, estimate). R: profile.rma.mv (sigma2, tau2, rho, gamma2, phi), profile.rma.ls (alpha),
# profile.rma.uni.selmodel (tau2, then delta); `nothing` for fits with a single component (rma.uni: tau2).
function _plot_pf_fitcomps(x)
    out = Tuple{String,Int,Int,Float64}[]
    if x isa RmaMv
        on = Dict("sigma2" => x.withS, "tau2" => x.withG, "rho" => x.withG, "gamma2" => x.withH, "phi" => x.withH)
        for nm in ProfileLikelihood.COMPS
            on[nm] || continue
            fx = ProfileLikelihood._fix(x, nm); cur = ProfileLikelihood._cur(x, nm)
            for pos in findall(!, fx)
                push!(out, (nm, pos, length(fx), cur[pos]))
            end
        end
    elseif x isa RmaLs
        for pos in 1:x.q
            x.alpha_fix[pos] || push!(out, ("alpha", pos, Int(x.q), Float64(x.alpha[pos])))
        end
    elseif x isa RmaUniSelmodel
        (x.method in ("FE", "EE", "CE") || x.tau2_fix) || push!(out, ("tau2", 1, 1, Float64(x.tau2)))
        for pos in 1:x.deltas
            x.delta_fix[pos] || push!(out, ("delta", pos, Int(x.deltas), Float64(x.delta[pos])))
        end
    else
        return nothing
    end
    out
end
# xlab and title of the panels of a profile object that does not carry them (profile() stores them; a hand-made
# object may not). With the fit they are R's labels in every case. Without it the position of a
# component is its rank among the profiled components of its kind, which is R's label unless a component of that kind
# was fixed in the fit (the object does not say which positions were profiled); a kind profiled once gets no index.
function _plot_pf_autolabels(parts::AbstractVector, fit)
    comps = [_plot_pf_comp(q) for q in parts]
    fc = fit === nothing ? nothing : _plot_pf_fitcomps(fit)
    if fc !== nothing
        if length(parts) > 1 || length(fc) == 1
            (length(fc) == length(parts) && [c[1] for c in fc] == comps) ||
                throw(ArgumentError("plot_profile: 'fit' is not the model that was profiled."))
            return [_plot_pf_labels(c[1], c[3] == 1 ? nothing : c[2]) for c in fc]
        end
        # one component named in the call to profile(): found by its estimate
        vc = float(_plot_pf_get(parts[1], "vc"))
        hit = [c for c in fc if c[1] == comps[1] && c[4] == vc]
        isempty(hit) && throw(ArgumentError("plot_profile: 'fit' is not the model that was profiled."))
        (hit[1][3] == 1 || length(hit) == 1) && return [_plot_pf_labels(hit[1][1], hit[1][3] == 1 ? nothing : hit[1][2])]
        throw(ArgumentError("plot_profile: several '$(comps[1])' components have the same estimate; give 'xlab' and 'main'."))
    end
    [_plot_pf_labels(c, count(==(c), comps) == 1 ? nothing : count(==(c), comps[1:j])) for (j, c) in enumerate(comps)]
end

"""
    plot_profile(p; xlim, ylim, pch=19, xlab, ylab, main, refline=true, cline=false, fit=nothing, rec) -> NamedTuple

Translation of R's `plot.profile.rma()`: the profiled (restricted) log-likelihood against the values of the component,
with the estimate added to the curve and dotted reference lines at the estimate and the maximum (`refline`) and at the
cutoff of the likelihood ratio confidence interval (`cline`). `p` is the result of `profile()`, or a `NamedTuple` /
`Dict` with R's fields: the profiled values under the name of the component (`tau2`, `sigma2`, `rho`, `gamma2`, `phi`,
`delta`, `alpha`), `ll`, `vc`, `maxll`, `xlim`, `ylim`, `method`, and optionally `xlab`, `title`, `exp`. A value of
`ll` that R reports as `NA` (a point where the model could not be fitted) may be given as `NaN`, `missing`, `nothing`
or the text `"NA"`; the point is left out of the curve, as in R.

An object with several components (`comps > 1`, the components in `parts`) gives one panel per component, as in R
(`par(mfrow = n2mfrow(comps))`, returned as `mfrow`); `xlab`, `ylab` and `main` can then give one label per component,
and, as in R, `refline` applies to a single component only (the panels always show the reference lines).

R's default axis label and title name the component with its position when the model has several of its kind
(`sigma[2]^2 ~ "Value"`, `"Profile Plot for" ~ sigma[2]^2`). `profile()` stores these labels in its result (`xlab`,
`title`, and `exp` for the label of the vertical axis), as R does, so `plot(profile(res))` and
`plot_profile(profile(res))` show R's labels. For an object without them (a hand-made `NamedTuple` or `Dict`) the
labels are derived: give the fitted model as `fit` to get R's labels in every case; without `fit` the position is the
rank of the component among the profiled components of its kind.

- `fit`: the fitted model that `p` was profiled from; used to derive R's axis labels and titles when `p` does not carry them.
"""
function plot_profile(p; xlim=nothing, ylim=nothing, pch=19.0, xlab=nothing, ylab=nothing, main=nothing, refline::Bool=true,
                      cline=false, fit=nothing, rec=nothing, draw::Bool=false, file=nothing)
    # R: .chkclass(class(x), must = "profile.rma"); a profile object (Dict / NamedTuple / struct of profile()) carries a profiled component
    (p isa Union{AbstractDict,NamedTuple} || isstructtype(typeof(p))) && !(p isa Union{Number,AbstractString,Symbol}) &&
        (_plot_pf_has(p, "comps") || any(k -> _plot_pf_has(p, k), ("tau2", "tau", "sigma2", "sigma", "rho", "gamma2", "gamma", "phi", "delta", "alpha"))) ||
        throw(ArgumentError("Argument 'x' must be an object of class \"profile.rma\"."))
    r = rec === nothing ? Recorder() : rec
    comps = Int(_plot_pf_get(p, "comps", 1))
    isexp = _plot_pf_get(p, "exp", false) === true
    if comps > 1
        parts = _plot_pf_get(p, "parts")
        # R reads x$method of the whole object here, which objects with several components do not have, so the label
        # carries no "Restricted " (also for REML fits)
        method = _plot_pf_get(p, "method")
        expand1(v) = v isa AbstractVector ? (length(v) == 1 ? fill(v[1], comps) : v) : fill(v, comps)
        # a `fit` that is given is always checked against the object, also when the object carries its labels
        auto = (fit === nothing && all(q -> _plot_pf_has(q, "xlab") && _plot_pf_has(q, "title"), parts)) ? nothing : _plot_pf_autolabels(parts, fit)
        for j in 1:comps
            pj = parts[j]
            if auto !== nothing                            # R: x[[j]]$xlab and x[[j]]$title
                pj = Dict{String,Any}(string(k) => v for (k, v) in pairs(pj))
                haskey(pj, "xlab") || (pj["xlab"] = auto[j][1])
                haskey(pj, "title") || (pj["title"] = auto[j][2])
            end
            plot_profile(pj; xlim=xlim, ylim=ylim, pch=pch, xlab=xlab === nothing ? nothing : expand1(xlab)[j],
                         ylab=ylab === nothing ? string(method == "REML" ? "Restricted " : "", isexp ? "Likelihood" : "Log-Likelihood") : expand1(ylab)[j],
                         main=main === nothing ? nothing : expand1(main)[j], cline=cline, rec=r)
        end
        mf = _plot_n2mfrow(comps)
        fig = draw ? render_trace(r.calls; file=file, mfrow=mf) : nothing
        return (trace=r.calls, rec=r, fig=fig, mfrow=mf)
    end
    comp = _plot_pf_comp(p)
    xv = _plot_pf_nums(_plot_pf_get(p, comp)); yv = _plot_pf_nums(_plot_pf_get(p, "ll"))
    vc = float(_plot_pf_get(p, "vc")); maxll = float(_plot_pf_get(p, "maxll")); method = _plot_pf_get(p, "method")
    pxlim = _plot_pf_get(p, "xlim")
    xlimv = xlim !== nothing ? collect(Float64, xlim) : pxlim !== nothing ? collect(Float64, pxlim) : nothing
    ylimv = ylim === nothing ? collect(Float64, _plot_pf_get(p, "ylim")) : collect(Float64, ylim)
    pxlab = _plot_pf_get(p, "xlab"); ptitle = _plot_pf_get(p, "title")
    if fit !== nothing || (pxlab === nothing && xlab === nothing) || (ptitle === nothing && main === nothing)
        lab = try
            _plot_pf_autolabels([p], fit)[1]
        catch e
            # the stored labels settle the case of several components with the same estimate
            (pxlab !== nothing && ptitle !== nothing && e isa ArgumentError && occursin("same estimate", e.msg)) || rethrow()
            (pxlab, ptitle)
        end
        pxlab === nothing && (pxlab = lab[1]); ptitle === nothing && (ptitle = lab[2])
    end
    xlab_ = xlab !== nothing ? xlab : pxlab
    ylab_ = ylab !== nothing ? ylab : string(method == "REML" ? "Restricted " : "", isexp ? "Likelihood" : "Log-Likelihood")
    main_ = main !== nothing ? main : ptitle
    if minimum(xv) <= vc && maximum(xv) >= vc
        pos = findfirst(>=(vc), xv)
        xv = vcat(xv[1:pos-1], vc, xv[pos:end])
        yv = vcat(yv[1:pos-1], maxll, yv[pos:end])
    end
    plot!(r, xv, yv; type="n", xlab=xlab_, ylab=ylab_, main=main_, bty="l", xlim=xlimv, ylim=ylimv)
    if xlimv === nothing                                   # no xlim in the object (rma.mv profiles): R plots the range
        c = r.calls[end]
        r.usr = plot_usr([minimum(filter(isfinite, xv)), maximum(filter(isfinite, xv))], ylimv)
        r.calls[end] = TraceCall(c.fn, c.args, r.usr)
    end
    if refline
        abline!(r; v=vc, lty="dotted")
        abline!(r; h=maxll, lty="dotted")
    end
    cl = cline === true ? 0.05 : cline
    if cl isa Number && !(cl isa Bool)
        cl = _level(cl)
        hval = isexp ? exp(log(maxll) - quantile(Chisq(1), 1 - cl) / 2) : maxll - quantile(Chisq(1), 1 - cl) / 2
        abline!(r; h=hval, lty="dotted")
    end
    points!(r, xv, yv; type="o", pch=pch)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (trace=r.calls, rec=r, fig=fig)
end
