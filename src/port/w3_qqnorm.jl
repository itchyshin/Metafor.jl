# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W3 (plots), group A: qqnorm() for rma.uni, rma.mh and rma.peto fits. Ported from metafor R/qqnorm.rma.uni.r,
# R/qqnorm.rma.mh.r and R/qqnorm.rma.peto.r (5.3-4, pinned commit 0031b3e), Copyright (C) Wolfgang Viechtbauer.
# NOT PORTED: the simulation-based pseudo confidence envelope (`envelope=true`, the R default, and `label="out"`),
# which draws `reps` random normal samples from R's random number generator and cannot be reproduced bit for bit.

# R: rstandard() / rstudent() for rma.mh and rma.peto objects (Pearson-type residuals; no studentized version exists)
function _w3_resid_mhpeto(x::Union{RmaMh,RmaPeto}, type::Symbol, slab)
    resid = x.yi .- x.beta
    resid = [abs(e) < 100 * eps(Float64) ? 0.0 : e for e in resid]
    se = sqrt.(x.vi)
    ids, slabv = _w3_ids_slab(x, slab)
    (resid=resid, se=se, z=resid ./ se, slab=slabv)
end

# the common body (R repeats it in the three methods)
function _w3_qqnorm_body(r::Recorder, z, slabs, k, pch, col, bg, grid, gridcol, lty, label, offset, pos)
    sav = qqnorm!(r, z; pch=pch, col=col, bg=bg, bty="l")
    ord = sortperm(z)
    slabs = slabs[ord]
    if grid === true
        grid!(r; col=gridcol)
        box!(r; bty="l")
    end
    abline!(r; a=0.0, b=1.0, lty=lty[1])
    points!(r, sav.x, sav.y; pch=pch, col=col, bg=bg)
    ((label isa AbstractString && label == "none") || label === false) && return sav
    ((label isa AbstractString && label == "all") || label === true) && (label = k)
    if label isa Number
        label = round(Int, label)
        (label < 1 || label > k) && throw(ArgumentError("Out of range value for 'label' argument."))
        pos_x = sav.x[ord]; pos_y = sav.y[ord]
        dev = abs.(pos_x .- pos_y)
        for i in 1:k
            if sum(dev .> dev[i]) < label
                if pos <= 4
                    text!(r, pos_x[i], pos_y[i], slabs[i]; pos=float(pos), offset=offset)
                elseif pos == 13
                    text!(r, pos_x[i], pos_y[i], slabs[i]; pos=(pos_x[i] - pos_y[i] >= 0 ? 1.0 : 3.0), offset=offset)
                elseif pos == 24
                    text!(r, pos_x[i], pos_y[i], slabs[i]; pos=(pos_x[i] - pos_y[i] <= 0 ? 2.0 : 4.0), offset=offset)
                end
            end
        end
    end
    sav
end

"""
    qqnorm(x::RmaUni; type=:rstandard, pch=21, col, bg, grid=false, envelope=true, level, bonferroni=false, reps=1000,
           smooth=true, bass=0, label=false, offset=0.3, pos=13, lty, draw=true, file=nothing) -> NamedTuple
    qqnorm(x::RmaMh; slab, type=:rstandard, pch=21, col, bg, grid=false, label=false, offset=0.3, pos=13, ...)
    qqnorm(x::RmaPeto; ...)

Port of R's `qqnorm.rma.uni()`, `qqnorm.rma.mh()` and `qqnorm.rma.peto()`. Returns R's value as `x`, `y` (theoretical
and sample quantiles) plus `trace` and `fig`. For `RmaMh`/`RmaPeto` fits `slab` gives the study labels.
`envelope=true` (R's default, also implied by `label="out"`) is NOT ported (it needs R's random number generator)
and raises [`NotImplementedInPort`](@ref); use `envelope=false`.
"""
function qqnorm(y::RmaUni; type::Symbol=:rstandard, pch=21, col=nothing, bg=nothing, grid=false, envelope=true,
                level=nothing, bonferroni::Bool=false, reps::Int=1000, smooth::Bool=true, bass=0, label=false,
                offset=0.3, pos::Int=13, lty=nothing, draw::Bool=true, file=nothing)
    type in (:rstandard, :rstudent) || throw(ArgumentError("'type' should be :rstandard or :rstudent"))
    y.k == 1 && throw(ErrorException("Stopped because k = 1."))
    (label isa AbstractVector && length(label) != 1) && throw(ArgumentError("Argument 'label' should be of length 1."))
    label isa AbstractString && label == "out" && envelope isa Bool && (envelope = true)
    (envelope === true || envelope isa AbstractString) &&
        throw(NotImplementedInPort("qqnorm(envelope=true) draws random simulations from R's RNG (reps = $reps) and is not ported; use envelope=false."))
    r = Recorder()
    col === nothing && (col = "black")
    bg === nothing && (bg = _grey(-0.35))
    gridcol = _grey(-0.2)
    grid isa AbstractString && (gridcol = grid; grid = true)
    lty === nothing ? (lty = ["solid", "dotted"]) : (lty isa AbstractVector ? (length(lty) == 1 && (lty = [lty[1], lty[1]])) : (lty = [lty, lty]))
    res = type == :rstandard ? invoke(rstandard, Tuple{Rma}, y) : invoke(rstudent, Tuple{Rma}, y)
    keep = .!isnan.(res.z)
    zi = res.z[keep]; slabs = res.slab[keep]
    sav = _w3_qqnorm_body(r, zi, slabs, y.k, pch, col, bg, grid, gridcol, lty, label, offset, pos)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (x=sav.x, y=sav.y, trace=r.calls, fig=fig)
end

function qqnorm(y::Union{RmaMh,RmaPeto}; slab=nothing, type::Symbol=:rstandard, pch=21, col=nothing, bg=nothing, grid=false,
                label=false, offset=0.3, pos::Int=13, draw::Bool=true, file=nothing)
    type in (:rstandard, :rstudent) || throw(ArgumentError("'type' should be :rstandard or :rstudent"))
    type == :rstudent && throw(NotImplementedInPort("type=:rstudent for rma.mh / rma.peto objects is not ported."))
    y.k == 1 && throw(ErrorException("Stopped because k = 1."))
    (label isa AbstractVector && length(label) != 1) && throw(ArgumentError("Argument 'label' should be of length 1."))
    r = Recorder()
    col === nothing && (col = "black")
    bg === nothing && (bg = _grey(-0.35))
    gridcol = _grey(-0.2)
    grid isa AbstractString && (gridcol = grid; grid = true)
    res = _w3_resid_mhpeto(y, type, slab)
    keep = .!isnan.(res.z)
    sav = _w3_qqnorm_body(r, res.z[keep], res.slab[keep], y.k, pch, col, bg, grid, gridcol, ["solid", "solid"], label, offset, pos)
    fig = draw ? render_trace(r.calls; file=file) : nothing
    (x=sav.x, y=sav.y, trace=r.calls, fig=fig)
end
