# SPDX-License-Identifier: GPL-2.0-only
# Comparison code of lane jl-w2-plot-data-thin (written 6 Dec 2026 before any run; rules: TOLERANCE.md). Based on ../jl-lastnames/trace-compare.jl and the
# compare section of ../jl-plots/run-jl-plots.jl. Never changed after the first comparison.
using Printf
const TOL_A = (rtol=1e-10, atol=1e-12); const TOL_B = (rtol=1e-6, atol=1e-8)
mutable struct Tally; rel::Float64; abs::Float64; expr_skipped::Int; expr_equal::Int; usr_missing::Int; nnum::Int; nstr::Int; end
Tally() = Tally(0.0, 0.0, 0, 0, 0, 0, 0)
isexpr(v) = v isa AbstractDict && haskey(v, ".expr")
isna(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v)) || (v isa AbstractString && (v == "NA" || v == "NaN"))
function flat(v)
    v === nothing && return Any[nothing]
    isexpr(v) && return Any[v]
    v isa AbstractDict && return Any[v]
    v isa AbstractMatrix && return Any[e for x in vec(v) for e in flat(x)]
    v isa Union{AbstractVector,Tuple} && return Any[e for x in v for e in flat(x)]
    Any[v]
end
rnum(z) = z isa AbstractString ? (z == "Inf" ? Inf : z == "-Inf" ? -Inf : NaN) : Float64(z)
rstr(s) = String(rstrip(string(s)))
# one R value (as written by jsonlite) against one port value; returns (ok, message)
function cmp_val(r, p, tol, T::Tally)
    a = flat(r); b = flat(p)
    if a == Any[nothing]
        return (all(isna, b) || isempty(b) || b == Any[nothing], "R NULL, port $(first(repr(p), 80))")
    end
    if length(a) == 1 && isexpr(a[1])                         # R plotmath label against the port's string(s)
        s = b == Any[nothing] ? "" : join(string.(b), "")
        rstr(a[1][".expr"]) == rstr(s) ? (T.expr_equal += 1) : (T.expr_skipped += 1)
        return (true, "")
    end
    length(a) == length(b) || return (false, "length R $(length(a)) vs port $(length(b))")
    for (i, (u, w)) in enumerate(zip(a, b))
        if isexpr(u)
            rstr(u[".expr"]) == rstr(w) ? (T.expr_equal += 1) : (T.expr_skipped += 1)
        elseif u == "<function>"
            continue
        elseif isna(u) || isna(w)
            (isna(u) && isna(w)) || return (false, "NA mismatch at $i: R=$(repr(u)) port=$(repr(w))")
        elseif (u isa Number || u in ("Inf", "-Inf")) && !(u isa Bool) && w isa Number && !(w isa Bool)
            uu = rnum(u); ww = Float64(w); T.nnum += 1
            if isinf(uu) || isinf(ww)
                uu == ww || return (false, "Inf mismatch at $i: R=$uu port=$ww")
                continue
            end
            uu == ww && continue
            d = abs(uu - ww)
            d <= tol.atol + tol.rtol * abs(uu) || return (false, "value at $i: R=$uu port=$ww (abs gap $(@sprintf("%.3g", d)), rel $(@sprintf("%.3g", uu == 0 ? d : d / abs(uu))))")
            T.abs = max(T.abs, d); uu != 0 && d > tol.atol && (T.rel = max(T.rel, d / abs(uu)))
        elseif u isa Bool || w isa Bool
            u == w || return (false, "logical at $i: R=$u port=$w")
        else
            T.nstr += 1
            rstr(u) == rstr(w) || return (false, "string at $i: R=$(repr(string(u))) port=$(repr(string(w)))")
        end
    end
    (true, "")
end
const KEYS = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side", "mat", "xlim", "ylim",
              "col", "border", "bg", "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text", "legend", "cex", "main", "xlab", "ylab", "breaks", "freq")
const OBJKEYS = ("breaks", "counts", "density", "mids", "x", "y", "bw")
getk(p, k) = p isa AbstractDict ? get(p, k, nothing) : (hasproperty(p, Symbol(k)) ? getproperty(p, Symbol(k)) : nothing)
function cmp_arg(ra, pa, tol, T)
    if ra isa AbstractDict && !isexpr(ra)                       # a histogram or density object passed to lines()
        (pa isa AbstractDict || pa isa NamedTuple) || return (false, "R passes an object ($(join(keys(ra), ","))), port $(typeof(pa))")
        for k in OBJKEYS
            haskey(ra, k) || continue
            pv = getk(pa, k); pv === nothing && return (false, "object element '$k' missing in port")
            ok, m = cmp_val(ra[k], pv, tol, T); ok || return (false, "object element '$k': $m")
        end
        return (true, "")
    end
    cmp_val(ra, pa, tol, T)
end
rtrace(rc) = Any[t for t in something(get(rc, "trace", nothing), Any[]) if !(t["fn"] == "qqnorm" && get(t["args"], "plot.it", true) == false)]
function compare_trace(rt, pt, tol, issues, T)
    rfn = [t["fn"] for t in rt]; pfn = [t.fn for t in pt]
    if rfn != pfn
        push!(issues, "sequence of calls differs ($(length(rfn)) vs $(length(pfn))): R=" * first(join(rfn, ","), 200) * " port=" * first(join(pfn, ","), 200)); return
    end
    for (i, (rc, pc)) in enumerate(zip(rt, pt))
        ra = rc["args"]; pa = pc.args
        for k in KEYS
            haskey(ra, k) || continue
            haskey(pa, k) || (push!(issues, "call $i ($(pc.fn)): '$k' missing in port"); continue)
            ok, m = cmp_arg(ra[k], pa[k], tol, T); ok || push!(issues, "call $i ($(pc.fn)) $k: $m")
        end
        if get(rc, "usr", nothing) !== nothing
            if pc.usr === nothing
                T.usr_missing += 1
            else
                ok, m = cmp_val(rc["usr"], pc.usr, tol, T); ok || push!(issues, "call $i ($(pc.fn)) usr: $m")
            end
        end
        if rc["fn"] == "hist" && haskey(rc, "ret")              # R's hist() result vs the port's r_hist() on the port's own recorded x and breaks
            h = try MP.r_hist(Float64.(pa["x"]); breaks=MP._tr_breaks_value(Float64.(pa["x"]), pa["breaks"])) catch e; e end
            if h isa Exception; push!(issues, "call $i (hist): port r_hist failed: " * first(sprint(showerror, h), 150)); continue; end
            for k in ("breaks", "counts", "density")
                ok, m = cmp_val(rc["ret"][k], getproperty(h, Symbol(k)), tol, T); ok || push!(issues, "call $i (hist) result $k: $m")
            end
        end
    end
end
const GRIDKEYS = ("tau2", "sigma2", "rho", "gamma2", "phi", "delta", "alpha")
pget(p, k) = p isa AbstractDict ? get(p, k, nothing) : (hasproperty(p, Symbol(k)) ? getproperty(p, Symbol(k)) : nothing)
function compare_profile(R, p, tol, issues, T, lab="")
    if haskey(R, "parts")
        parts = pget(p, "parts")
        (parts === nothing || length(parts) != length(R["parts"])) && (push!(issues, "$(lab)profile parts: R $(length(R["parts"])), port $(parts === nothing ? "none" : length(parts))"); return)
        for (j, (rp, pp)) in enumerate(zip(R["parts"], parts)); compare_profile(rp, pp, tol, issues, T, "part $j "); end
        return
    end
    gk = [k for k in GRIDKEYS if pget(p, k) !== nothing]
    length(gk) == 1 || (push!(issues, "$(lab)profile grid: port object has grid keys $(gk)"); return)
    for (rk, pk) in (("grid", gk[1]), ("ll", "ll"), ("xlim", "xlim"), ("ylim", "ylim"), ("vc", "vc"), ("maxll", "maxll"))
        haskey(R, rk) || continue
        pv = pget(p, pk)
        R[rk] !== nothing && pv === nothing && (push!(issues, "$(lab)profile $rk: missing in port"); continue)
        ok, m = cmp_val(R[rk], pv, tol, T); ok || push!(issues, "$(lab)profile $rk: $m")
    end
end
function compare_ret(ret, res, tol, issues, T)
    ret === nothing && return
    if ret isa AbstractDict && (haskey(ret, "grid") || haskey(ret, "parts"))
        hasproperty(res, :prof) || (push!(issues, "profile object not returned by the runner"); return)
        compare_profile(ret, res.prof, tol, issues, T); return
    end
    if ret isa AbstractDict
        for (k, v) in ret
            kk = Symbol(replace(k, "." => "_"))
            hasproperty(res, kk) || (push!(issues, "ret '$k' missing in port"); continue)
            ok, m = cmp_val(v, getproperty(res, kk), tol, T); ok || push!(issues, "ret $k: $m")
        end
    else                                                       # llplot: the likelihood matrix
        hasproperty(res, :lls) || (push!(issues, "ret (matrix): port result has no lls"); return)
        ok, m = cmp_val(ret, res.lls, tol, T); ok || push!(issues, "ret lls: $m")
    end
end
normws(s) = String(strip(replace(String(s), r"\s+" => " ")))
errtext(e) = e isa Union{ErrorException,ArgumentError,DomainError,DimensionMismatch} ? e.msg : hasproperty(e, :msg) && e.msg isa AbstractString ? e.msg : sprint(showerror, e)
