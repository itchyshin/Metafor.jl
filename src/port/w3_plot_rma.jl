# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W3 (plots), round 2: plot() of rma.uni / rma.mh / rma.peto fits, plot.infl.rma.uni, gosh + plot.gosh.rma, cumul
# + plot.cumul.rma, plot.profile.rma, recording R's graphics calls (w3_trace.jl). Ported from metafor R/plot.rma.uni.r,
# plot.rma.mh.r, plot.rma.peto.r, plot.infl.rma.uni.r, gosh.rma.r, plot.gosh.rma.r, cumul.rma.{uni,mh,peto}.r,
# plot.cumul.rma.r, plot.profile.rma.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer,
# GPL-2.0-or-later.

using Distributions: Chisq

# ================================================================================ plot.rma.uni / .mh / .peto

"""
    plot_rma(x; rec=nothing, qqplot=false, forest_kw=(;), funnel_kw=(;), radial_kw=(;)) -> NamedTuple

Port of R's `plot.rma.uni()`, `plot.rma.mh()` and `plot.rma.peto()`: a 2 x 2 panel (`par(mfrow = c(2,2))`, so
`par("cex")` is 0.83) with a forest plot, a funnel plot (residual funnel plot for models with moderators), a radial plot
(fitted vs. standardized residuals for models with moderators) and the standardized residuals. Returns `trace`.
`qqplot = true` is not ported (the envelope of `qqnorm.rma` is not matchable, see TRACE-SPEC.md).
"""
function plot_rma(x::Union{RmaUni,RmaMh,RmaPeto}; rec=nothing, qqplot::Bool=false, forest_kw=(;), funnel_kw=(;),
                  radial_kw=(;), draw::Bool=false, file=nothing)
    qqplot && throw(NotImplementedInPort("plot_rma: qqplot = TRUE is not ported (qqnorm.rma with envelope is not matchable)."))
    isuni = x isa RmaUni
    isuni && (x.method == "GENQ" || x.k == 0) && throw(ArgumentError("plot_rma: unsupported model"))
    r = rec === nothing ? Recorder() : rec
    pc = 0.83; mf = (2, 2)
    bgc = _grey(-0.35); colna = _grey(-0.2)
    int_only = isuni ? x.int_only : true
    forest_trace(x; rec=r, par_cex=pc, mfrow=mf, forest_kw...)
    title!(r, "Forest Plot")
    funnel_trace(x; rec=r, funnel_kw...)
    title!(r, int_only ? "Funnel Plot" : "Residual Funnel Plot")
    if int_only
        radial(x; rec=r, par_cex=pc, draw=false, radial_kw...)
        title!(r, "Radial Plot")
    else
        res = invoke(rstandard, Tuple{Rma}, x; na_action="na.pass")
        z = collect(Float64, res.z)
        pred = collect(Float64, fitted(x))
        zz = filter(!isnan, z)
        plot!(r, NaN, NaN; xlim=[minimum(filter(!isnan, pred)), maximum(filter(!isnan, pred))],
              ylim=[min(minimum(zz), -2.0), max(maximum(zz), 2.0)], bty="l", xlab="Fitted Value", ylab="Standardized Residual")
        abline!(r; h=0.0, lty="dashed")
        abline!(r; h=[-_qnorm_upper(0.025), _qnorm_upper(0.025)], lty="dotted")
        points!(r, pred, z; pch=21.0, bg=bgc)
        title!(r, "Fitted vs. Standardized Residuals")
    end
    res = invoke(rstandard, Tuple{Rma}, x; na_action="na.pass")
    z = collect(Float64, res.z)
    ids = isuni ? collect(x.ids) : collect(x.ids)
    notna = .!isnan.(z)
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

# R's abbreviate(x, minlength = 4) for names that need no abbreviating (all nchar <= minlength): returned unchanged
function _w3_abbreviate(s::AbstractVector{<:AbstractString}, minlength::Int=4)
    all(length(e) <= minlength for e in s) ||
        throw(NotImplementedInPort("plot_infl: slab_style = 3 with labels longer than $minlength characters (R's abbreviate() is not ported)."))
    String[e for e in s]
end

"""
    plot_infl(x::RmaList; plotinf=true, plotdfbs=false, dfbsnew=false, logcov=true, slab_style=1, las=0, pch=21, bg,
              bg_infl="red", col_na, rec) -> NamedTuple

Port of R's `plot.infl.rma.uni()` for the result of `influence(::RmaUni)` (read-only use of the port's `influence`).
`slab_style = 3` works when all labels have at most 4 characters (R's `abbreviate` is not ported beyond that).
`na.action` is R's default `na.omit`. Panel layout (`par(mfrow)`) is not part of the trace, as in the oracle.
"""
function plot_infl(x; plotinf=true, plotdfbs=false, dfbsnew::Bool=false, logcov::Bool=true, slab_style::Integer=1, las=0,
                   pch=21, bg=nothing, bg_infl="red", col_na=nothing, rec=nothing, draw::Bool=false, file=nothing)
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
    ids = slab_style == 1 ? float.(x.ids) : slab_style == 2 ? collect(String, x.inf.slab) :
          slab_style == 3 ? _w3_abbreviate(x.inf.slab) : throw(ArgumentError("slab_style must be 1, 2 or 3"))
    isinfl = collect(Bool, x.is_infl)

    function panel!(main, zi_all, ylimf, hlines!; logy=false)
        notna = .!isnan.(zi_all)
        zi = zi_all[notna]
        len = k - count(.!notna)
        infl = isinfl[notna]
        lab = ids[notna]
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
                   () -> (abline!(r; h=0.0, lty="dashed"); abline!(r; h=1.0, lty="dotted"); abline!(r; h=-1.0, lty="dotted")))
        end
    end
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (trace=r.calls, rec=r, fig=fig)
end

# ================================================================================ gosh / plot.gosh.rma

"""
    w3_gosh(x::RmaUni; refit=false) -> NamedTuple

Port of R's `gosh.rma()` for `RmaUni` fits with exact enumeration of all subsets (`expand.grid` order; subsets with fewer
than `p` studies dropped; stable ordering by subset size). For intercept-only fits with method FE/EE/CE or DL (weighted,
no user weights) R uses a closed form per subset (`model` 1 / 2 in `.profile.rma.uni`); that closed form is used here too.
`refit = true` (or any other model) refits each subset with the port's `rma_uni` instead. Returns `res` (columns `k`, `QE`,
`I2`, `H2`, `tau2`, `tau` and the estimates: `estimate`, or the coefficient names), `incl` (Bool matrix), `fit`, `k`,
`int_only`, `method`, `measure`. Not ported: random subsets (`subsets` or more than 10^6 subsets), `rma.mh`/`rma.peto`,
parallel computing.
"""
function w3_gosh(x::RmaUni; refit::Bool=false)
    x.k == 1 && throw(ErrorException("Stopped because k = 1."))
    k = x.k; p = x.p
    Ntot = sum(binomial(big(k), big(j)) for j in p:k)
    Ntot <= 10^6 || throw(NotImplementedInPort("w3_gosh: random subsets (more than 10^6 subsets) are not ported."))
    full = [[(r >> (j - 1)) & 1 == 1 for j in 1:k] for r in 0:(2^k - 1)]
    rows = [v for v in full if count(v) >= p]
    incl = permutedims(reduce(hcat, rows))                      # nrow x k (Bool)
    model = 0
    if !refit && x.int_only && x.weighted && x.weights === nothing
        x.method in ("FE", "EE", "CE") && (model = 1)
        x.method == "DL" && (model = 2)
    end
    n = size(incl, 1)
    ncoef = x.int_only ? 1 : size(x.X, 2)
    beta = fill(NaN, n, ncoef); het = fill(NaN, n, 5)
    yi = x.yi; vi = x.vi
    for i in 1:n
        val = incl[i, :]
        if model >= 1
            y = yi[val]; v = vi[val]; kk = length(y)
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
            beta[i, 1] = est; het[i, :] = [kk, Q, I2, H2, tau2]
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

const _w3_hetlab = Dict("QE" => "Q", "I2" => "I^2", "H2" => "H^2", "tau2" => "tau^2", "tau" => "tau")

"""
    plot_gosh(g; het="I2", pch=16, cex, out, col, alpha, border, xlim, ylim, xhist=true, yhist=true, hh=0.3, breaks,
              adjust, lwd, labels, rec) -> NamedTuple

Port of R's `plot.gosh.rma()` for intercept-only fits (`g` from [`w3_gosh`](@ref)): the scatter plot of the estimates
against the heterogeneity statistic with marginal histograms and kernel density estimates. `hist()` break points and
`density()` (bw.nrd0, binned FFT estimate on 512 points) are replicated exactly (w3_rutil.jl). The `pairs()` layout used
for models with moderators and the `trim` argument are not ported.
"""
function plot_gosh(g; het::AbstractString="I2", pch=16.0, cex=nothing, out=nothing, col=nothing, alpha=nothing, border=nothing,
                   xlim=nothing, ylim=nothing, xhist::Bool=true, yhist::Bool=true, hh=0.3, breaks="Sturges", adjust=1.0,
                   lwd=2.0, labels=nothing, rec=nothing, draw::Bool=false, file=nothing)
    r = rec === nothing ? Recorder() : rec
    het in ("QE", "I2", "I^2", "H2", "H^2", "tau2", "tau^2", "tau") || throw(ArgumentError("'arg' should be one of 'QE', 'I2', 'I^2', 'H2', 'H^2', 'tau2', 'tau^2', 'tau'"))
    het = replace(het, "^" => "")
    (het in ("tau2", "tau") && g.method in ("FE", "EE", "CE")) && throw(ErrorException("Cannot plot 'tau2' for equal/fixed-effects models."))
    g.int_only || throw(NotImplementedInPort("plot_gosh: the pairs() layout for models with moderators is not ported."))
    cexv = cex === nothing ? 0.5 : float(cex)
    res = g.res; nres = length(res.k)
    estv = collect(Float64, res.estimate); hetv = collect(Float64, getproperty(res, Symbol(het)))
    alphav = alpha === nothing ? [float(nres)^(-0.2)] : (alpha isa AbstractVector ? Float64.(alpha) : [float(alpha)])
    length(alphav) == 1 && (alphav = [alphav[1], 0.5, 0.9])
    length(alphav) == 2 && (alphav = [alphav[1], alphav[2], 0.9])
    missout = out === nothing
    local col_pnts, col_hist, col_line, col_pnts_i, col_hist_i, col_hist_o, col_line_i, col_line_o
    local isout
    if missout
        c = col === nothing ? "black" : String(col)
        col_pnts = _w3_colalpha(c, alphav[1]); col_hist = _w3_colalpha(c, alphav[2]); col_line = _w3_colalpha(c, alphav[3])
    else
        out isa Number || throw(ErrorException("Argument 'out' should only specify a single study."))
        o = round(Int, out)
        (o > g.k || o < 1) && throw(ErrorException("Non-existing study chosen as potential outlier."))
        cc = col === nothing ? ["red", "blue"] : collect(String, col)
        length(cc) == 2 || throw(ErrorException("Argument 'col' should specify two colors when argument 'out' is used."))
        isout = g.incl[:, o]
        co = _w3_colalpha(cc[1], alphav[1]); ci = _w3_colalpha(cc[2], alphav[1])
        col_pnts = [isout[i] ? co : ci for i in 1:nres]
        col_hist_o = _w3_colalpha(cc[1], alphav[2]); col_hist_i = _w3_colalpha(cc[2], alphav[2])
        col_line_o = _w3_colalpha(cc[1], alphav[3]); col_line_i = _w3_colalpha(cc[2], alphav[3])
    end
    borderv = border === nothing ? _grey(-0.1) : border
    borderv = borderv isa AbstractVector ? collect(borderv) : [borderv, borderv]
    hhv = hh isa AbstractVector ? Float64.(hh) : [float(hh), float(hh)]
    (any(<(0), hhv) || any(>(1), hhv)) && throw(ErrorException("Invalid value(s) specified for 'hh' argument."))
    brk = breaks isa Tuple ? collect(Any, breaks) : Any[breaks, breaks]
    adj = adjust isa AbstractVector ? Float64.(adjust) : [float(adjust), float(adjust)]
    lwdv = lwd isa AbstractVector ? Float64.(lwd) : [float(lwd), float(lwd)]
    labs = labels === nothing ? [_setlab(g.measure, nothing, nothing, 2), "expression(" * _w3_hetlab[het] * ")"] : collect(String, labels)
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

# ================================================================================ cumul / plot.cumul.rma

"""
    w3_cumul(x; order=nothing, transf=nothing, targs=nothing, collapse=false, decreasing=false, digits=nothing) -> NamedTuple

Port of R's `cumul.rma.uni()`, `cumul.rma.mh()` and `cumul.rma.peto()` (private helper of the W3 plots: the
port's `cumul` of other lanes is not touched). Studies are added in the order given by `order` (default: data order) and the
model is refitted on the first `i` studies with the port's own `rma_uni` / `rma_mh` / `rma_peto`. Returns R's list
(`k`, `estimate`, `se`, `zval` (`tval` for t tests), `pval`, `ci_lb`, `ci_ub`, `Q`, `Qp`, `tau2` (not for FE/EE/CE and
not for MH / Peto), `I2`, `H2`, `slab`, `ids`, `order`, `digits`, `level`, `test`, `measure`) plus `slab_null`, `transf`.
`digits` defaults to R's default vector (4 for all 9 entries). Not ported: `rma.glmm`, `code1`/`code2` hooks.
"""
function w3_cumul(x::Union{RmaUni,RmaMh,RmaPeto}; order=nothing, transf=nothing, targs=nothing, collapse::Bool=false,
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
    keep = .!isnan.(orvar)
    ord = sortperm(orvar; rev=decreasing, alg=MergeSort)
    ord = [i for i in ord if keep[i]]
    yi = x.yi_f[ord]; vi = x.vi_f[ord]
    not_na = x.not_na[ord]
    slab = x.slab[ord]; ids = x.ids[ord]
    orv = orvar[ord]
    uorvar = collapse ? unique(orv) : orv
    ko = length(uorvar)
    kv = fill(NaN, ko); beta = fill(NaN, ko); se = fill(NaN, ko); zval = fill(NaN, ko); pval = fill(NaN, ko)
    cilb = fill(NaN, ko); ciub = fill(NaN, ko); QE = fill(NaN, ko); QEp = fill(NaN, ko); tau2 = fill(NaN, ko)
    I2 = fill(NaN, ko); H2 = fill(NaN, ko); show = fill(true, ko)
    mv(z) = ismissing(z) ? NaN : float(z isa AbstractVector ? z[1] : z)
    kf = length(yi)
    if !isuni
        od = x.outdat_f
        aiv = od.ai[ord]; biv = od.bi[ord]; civ = od.ci[ord]; div = od.di[ord]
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
                    rma_mh(ai=aiv, bi=biv, ci=civ, di=div, measure=x.measure, add=x.add, to=x.to, drop00=x.drop00,
                           correct=x.correct, level=x.level, subset=incl)
                else
                    rma_peto(ai=aiv, bi=biv, ci=civ, di=div, add=x.add, to=x.to, drop00=x.drop00, level=x.level, subset=incl)
                end
            end
        catch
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
        beta = _w3_sapply(transf_f, beta, targs); se = fill(NaN, ko)
        cilb = _w3_sapply(transf_f, cilb, targs); ciub = _w3_sapply(transf_f, ciub, targs)
        istransf = true
    end
    cilb, ciub = _w3_psort(cilb, ciub)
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
               lwd=2, rec) -> NamedTuple

Port of R's `plot.cumul.rma()` for the list returned by [`w3_cumul`](@ref). Returns R's data frame as `estim`, `yval`,
`col`, plus `trace`.
"""
function plot_cumul(x; yaxis=nothing, xlim=nothing, ylim=nothing, xlab=nothing, ylab=nothing, at=nothing, transf=nothing,
                    atransf=nothing, targs=nothing, digits=nothing, cols=nothing, grid=true, pch=19.0, cex=1.0, lwd=2.0,
                    rec=nothing, at_lab=nothing, draw::Bool=false, file=nothing)
    r = rec === nothing ? Recorder() : rec
    hastau2 = hasproperty(x, :tau2)
    colsv = cols === nothing ? [_grey(-0.2), _grey(-0.8)] : collect(String, cols)
    if yaxis === nothing
        yaxis = hastau2 ? "tau2" : "I2"
    else
        yaxis in ("tau2", "tau", "I2", "H2") || throw(ArgumentError("'arg' should be one of 'tau2', 'tau', 'I2', 'H2'"))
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
    estim = estim[ok]; yval = yval[ok]
    k = length(estim)
    transf_f !== nothing && (estim = _w3_sapply(transf_f, estim, targs))
    xlimv = xlim === nothing ? [minimum(filter(!isnan, estim)), maximum(filter(!isnan, estim))] : sort(collect(Float64, xlim))
    ylimv = ylim === nothing ? [minimum(filter(!isnan, yval)), maximum(filter(!isnan, yval))] : sort(collect(Float64, ylim))
    if at !== nothing
        xlimv = [min(xlimv[1], minimum(at)), max(xlimv[2], maximum(at))]
    end
    plot!(r, NaN, NaN; xlim=xlimv, ylim=ylimv, xlab=xlab_, ylab=ylab_, xaxt="n", yaxt="n")
    usr = r.usr
    atv = at === nothing ? _axticks(usr[1], usr[2]) : Float64[a for a in at if a > usr[1] && a < usr[2]]
    at_labv = at_lab !== nothing ? String.(at_lab) :
              w3_fmtx(atransf_f === nothing ? atv : _w3_sapply(atransf_f, atv, targs), _w3_dig(digv[1]); drop0=_w3_isint(digv[1]))
    axis!(r; side=1.0, at=atv, labels=at_labv)
    aty = _axticks(usr[3], usr[4])
    axis!(r; side=2.0, at=aty, labels=w3_fmtx(aty, _w3_dig(digv[2]); drop0=_w3_isint(digv[2])))
    if grid === true
        abline!(r; v=atv, lty="dotted", col=gridcol)
        abline!(r; h=aty, lty="dotted", col=gridcol)
    end
    colspts = _w3_colorramppalette(colsv, k)
    for i in 1:k-1
        (isnan(estim[i]) || isnan(estim[i+1]) || isnan(yval[i]) || isnan(yval[i+1])) && continue
        es = _w3_approx_n(estim[i], estim[i+1], 50)
        ys = _w3_approx_n(yval[i], yval[i+1], 50)
        colslines = _w3_colorramppalette([colspts[i], colspts[i+1]], 50)
        segments!(r, es[1:49], ys[1:49], es[2:50], ys[2:50]; col=colslines, lwd=lwd)
    end
    points!(r; x=estim, y=yval, pch=pch, col=colspts, cex=cex)
    box!(r)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (estim=estim, yval=yval, col=colspts, trace=r.calls, rec=r, fig=fig)
end

# ================================================================================ plot.profile.rma

"""
    plot_profile(p; xlim, ylim, pch=19, xlab, ylab, main, refline=true, cline=false, rec) -> NamedTuple

Port of the PLOT half of R's `plot.profile.rma()` for a profile object with one component (`comps == 1`), given as a
`NamedTuple` / struct with fields `tau2` (the profiled values; the first vector of R's object), `ll`, `vc`, `maxll`, `xlim`,
`ylim`, `method`, and optionally `xlab`, `title`, `exp`. The profile likelihood itself (`profile.rma.uni`) is NOT ported
here: the object is built from the oracle's `profile.obj`, so only the drawing is verified. Objects with several
components (`comps > 1`) are not ported.
"""
function plot_profile(p; xlim=nothing, ylim=nothing, pch=19.0, xlab=nothing, ylab=nothing, main=nothing, refline::Bool=true,
                      cline=false, rec=nothing, draw::Bool=false, file=nothing)
    r = rec === nothing ? Recorder() : rec
    comps = hasproperty(p, :comps) ? p.comps : 1
    comps > 1 && throw(NotImplementedInPort("plot_profile: profile objects with several components are not ported."))
    xlimv = xlim === nothing ? collect(Float64, p.xlim) : collect(Float64, xlim)
    ylimv = ylim === nothing ? collect(Float64, p.ylim) : collect(Float64, ylim)
    isexp = hasproperty(p, :exp) && p.exp === true
    xlab_ = xlab !== nothing ? xlab : (hasproperty(p, :xlab) && p.xlab !== nothing ? p.xlab : "expression(paste(tau^2, \" Value\"))")
    ylab_ = ylab !== nothing ? ylab : string(p.method == "REML" ? "Restricted " : "", isexp ? "Likelihood" : "Log-Likelihood")
    main_ = main !== nothing ? main : (hasproperty(p, :title) && p.title !== nothing ? p.title : "expression(paste(\"Profile Plot for \", tau^2))")
    xv = collect(Float64, p.tau2); yv = collect(Float64, p.ll)
    if minimum(xv) <= p.vc && maximum(xv) >= p.vc
        pos = findfirst(>=(p.vc), xv)
        xv = vcat(xv[1:pos-1], p.vc, xv[pos:end])
        yv = vcat(yv[1:pos-1], p.maxll, yv[pos:end])
    end
    plot!(r, xv, yv; type="n", xlab=xlab_, ylab=ylab_, main=main_, bty="l", xlim=xlimv, ylim=ylimv)
    if refline
        abline!(r; v=float(p.vc), lty="dotted")
        abline!(r; h=float(p.maxll), lty="dotted")
    end
    cl = cline === true ? 0.05 : cline
    if cl isa Number && !(cl isa Bool)
        cl = _level(cl)
        hval = isexp ? exp(log(p.maxll) - quantile(Chisq(1), 1 - cl) / 2) : p.maxll - quantile(Chisq(1), 1 - cl) / 2
        abline!(r; h=hval, lty="dotted")
    end
    points!(r, xv, yv; type="o", pch=pch)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (trace=r.calls, rec=r, fig=fig)
end
