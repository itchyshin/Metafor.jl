# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W3 (plots), group A: baujat() (Baujat plot). Ported from metafor R/baujat.rma.r (5.3-4, pinned commit
# 0031b3e), Copyright (C) Wolfgang Viechtbauer. The model is refitted leaving out each study in turn, as R does.
# `RmaMh` / `RmaPeto` fits do not store the 2x2 tables or labels: pass them as `tables=(ai=, bi=, ci=, di=)` and `slab`
# (and `add`, `to`, `drop00`, `correct` if they were not the defaults when the model was fitted).

"""
    baujat(x; xlim, ylim, xlab, ylab, cex, symbol="ids", grid=true, tables, slab, add, to, drop00, correct,
           draw=true, file=nothing) -> NamedTuple

Port of R's `baujat.rma()` for `RmaUni`, `RmaMh` and `RmaPeto` fits. Returns R's data frame as columns `x`, `y`,
`ids`, `slab` plus `trace` and `fig`. Refits that fail give `NaN`, as R's `try()`. Not ported: the `code1`/`code2`
hooks and `progbar`.
"""
function baujat(x::Union{RmaUni,RmaMh,RmaPeto}; xlim=nothing, ylim=nothing, xlab=nothing, ylab=nothing, cex=nothing,
                symbol="ids", grid=true, tables=nothing, slab=nothing, add=nothing, to=nothing, drop00=nothing,
                correct::Bool=true, draw::Bool=true, file=nothing)
    x.k == 1 && throw(ErrorException("Stopped because k = 1."))
    r = Recorder()
    gridcol = _grey(-0.2)
    grid isa AbstractString && (gridcol = grid; grid = true)

    isuni = x isa RmaUni
    kf = isuni ? x.k_f : x.k
    if isuni
        not_na = x.not_na
        Xf = x.X_f; yif = x.yi_f; vif = x.vi_f
        beta = x.beta
        pred_full = Xf * beta
        tau2f = x.tau2_f
    else
        tables === nothing && throw(ArgumentError("Information needed to construct the plot is not available in the model object (pass the 2x2 tables via 'tables')."))
        not_na = fill(true, kf)
        Xf = ones(kf, 1); yif = x.yi; vif = x.vi
        beta = [x.beta]
        pred_full = Xf * beta
        tau2f = 0.0
    end

    delpred = fill(NaN, kf); vdelpred = fill(NaN, kf)
    for i in 1:kf
        not_na[i] || continue
        keep = [j != i for j in 1:kf]
        res = try
            with_logger(NullLogger()) do
                if isuni
                    rma_uni(yif, vif; weights=x.weights_f, mods=Xf, intercept=false, method=x.method, weighted=x.weighted,
                            test=x.test, level=x.level, tau2=x.tau2_fix ? x.tau2 : nothing, control=x.user_control,
                            subset=keep, skipr2=true)
                elseif x isa RmaMh
                    kw = Dict{Symbol,Any}(:measure => x.measure, :correct => correct, :level => x.level)
                    add === nothing || (kw[:add] = add); to === nothing || (kw[:to] = to); drop00 === nothing || (kw[:drop00] = drop00)
                    rma_mh(; ai=tables.ai[keep], bi=tables.bi[keep], ci=tables.ci[keep], di=tables.di[keep], kw...)
                else
                    kw = Dict{Symbol,Any}(:level => x.level)
                    add === nothing || (kw[:add] = add); to === nothing || (kw[:to] = to); drop00 === nothing || (kw[:drop00] = drop00)
                    rma_peto(; ai=tables.ai[keep], bi=tables.bi[keep], ci=tables.ci[keep], di=tables.di[keep], kw...)
                end
            end
        catch
            continue
        end
        if isuni
            any(res.coef_na) && continue
            bi_ = res.beta; vb = res.vb
        else
            bi_ = [res.beta]; vb = res.vb
        end
        Xi = reshape(Xf[i, :], 1, :)
        delpred[i] = (Xi*bi_)[1]
        vdelpred[i] = (Xi*vb*Xi')[1]
    end
    yhati = (delpred .- pred_full) .^ 2 ./ vdelpred

    # x-axis values (resid(x) with na.pass: length k.f)
    resid = yif .- Xf * beta
    resid = [abs(e) < 100 * eps(Float64) ? 0.0 : e for e in resid]
    xhati = resid .^ 2 ./ (tau2f .+ vif)

    cexv = cex === nothing ? 0.8 : float(cex)
    if xlab === nothing
        if x.method in ("FE", "EE", "CE")
            xlab = (isuni ? x.int_only : true) ? "Contribution to Overall Heterogeneity" : "Contribution to Residual Heterogeneity"
        else
            xlab = "Squared Pearson Residual"
        end
    end
    int_only = isuni ? x.int_only : true
    ylab === nothing && (ylab = int_only ? "Influence on Overall Result" : "Influence on Fitted Value")
    xrng(v) = (w = filter(!isnan, v); [minimum(w), maximum(w)])
    xlim === nothing && (xlim = xrng(xhati))
    ylim === nothing && (ylim = xrng(yhati))

    plot!(r, NaN; xlab=xlab, ylab=ylab, xlim=xlim, ylim=ylim)
    if grid === true
        grid!(r; col=gridcol)
        box!(r)
    end
    ids_all, slab_all = isuni ? (x.ids, x.slab) : _w3_ids_slab(x, slab)
    if symbol isa Number || symbol isa AbstractVector{<:Number}
        k_all = isuni ? x.k_all : kf
        sym = _w3_expand(symbol, k_all, "symbol")
        length(sym) == k_all || throw(ArgumentError("Length of the 'symbol' argument ($(length(sym))) does not correspond to the size of the original dataset ($k_all)."))
        isuni && (sym = sym[x.ids])
        points!(r; x=xhati, y=yhati, cex=cexv, pch=sym)
    end
    symbol == "ids" && text!(r, xhati, yhati, ids_all; cex=cexv)
    symbol == "slab" && text!(r, xhati, yhati, slab_all; cex=cexv)

    fig = draw ? render_trace(r.calls; file=file) : nothing
    return (x=xhati[not_na], y=yhati[not_na], ids=ids_all[not_na], slab=slab_all[not_na], trace=r.calls, fig=fig)
end
