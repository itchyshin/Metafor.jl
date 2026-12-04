# SPDX-License-Identifier: GPL-2.0-only
#
# Slice S4: helpers shared by forest() and funnel(): R's pretty()/axTicks() algorithm, number
# formatting, axis labels (R: .setlab) and the Makie loader. Translated from R base graphics
# (src/appl/pretty.c, src/main/graphics.c; R Core Team, GPL-2+) and metafor
# R/misc.func.hidden.r (5.3-4), Copyright (C) Wolfgang Viechtbauer. See PROVENANCE-S4S7.md.

# ---------------------------------------------------------------- R_pretty / pretty.default / GEPretty

# R_pretty() of src/appl/pretty.c; returns (ns, nu, unit, ndiv) (return_bounds = FALSE)
function _r_pretty_core(lo, up, ndiv::Int; min_n::Int, shrink_sml, high_u, eps_correction::Int)
    rounding_eps = 1e-10
    h, h5, f_min = high_u
    dx = up - lo
    if dx == 0 && up == 0
        cell = 1.0; i_small = true
    else
        cell = max(abs(lo), abs(up))
        U = 1 + (h5 >= 1.5 * h + 0.5 ? 1 / (1 + h) : 1.5 / (1 + h5))
        U *= max(1, ndiv) * eps(Float64)
        i_small = dx < cell * U * 3
    end
    if i_small
        cell > 10 && (cell = 9 + cell / 10)
        cell *= shrink_sml
        min_n > 1 && (cell /= min_n)
    else
        cell = dx
        ndiv > 1 && (cell /= ndiv)
    end
    subsmall = f_min * floatmin(Float64)
    subsmall == 0 && (subsmall = floatmin(Float64))
    cell < subsmall && (cell = subsmall)
    base = 10.0^floor(log10(cell))
    unit = base
    if 2 * base - cell < h * (cell - unit)
        unit = 2 * base
        if 5 * base - cell < h5 * (cell - unit)
            unit = 5 * base
            10 * base - cell < h * (cell - unit) && (unit = 10 * base)
        end
    end
    ns = floor(lo / unit + rounding_eps)
    nu = ceil(up / unit - rounding_eps)
    if eps_correction != 0 && (eps_correction > 1 || !i_small)
        lo = lo != 0 ? lo * (1 - eps(Float64)) : -floatmin(Float64)
        up = up != 0 ? up * (1 + eps(Float64)) : floatmin(Float64)
    end
    while ns * unit > lo + rounding_eps * unit; ns -= 1; end
    while nu * unit < up - rounding_eps * unit; nu += 1; end
    k = trunc(Int, 0.5 + nu - ns)
    if k < min_n
        k = min_n - k
        if ns >= 0
            nu += k ÷ 2; ns -= k ÷ 2 + k % 2
        else
            ns -= k ÷ 2; nu += k ÷ 2 + k % 2
        end
        ndiv = min_n
    else
        ndiv = k
    end
    return ns, nu, unit, ndiv
end

# R: pretty(c(lo, hi), n = n)
function _r_pretty(lo, hi; n::Int=5, min_n::Int=n ÷ 3, shrink_sml=0.75, high_u_bias=1.5)
    h5 = 0.5 + 1.5 * high_u_bias
    ns, nu, unit, nd = _r_pretty_core(float(lo), float(hi), n; min_n=min_n, shrink_sml=shrink_sml,
                                      high_u=(high_u_bias, h5, 2 / 3), eps_correction=0)
    l = ns * unit; u = nu * unit
    by = (u - l) / nd
    s = [l + i * by for i in 0:nd]
    delta = (u - l) / nd
    for i in eachindex(s)
        abs(s[i]) < 1e-14 * delta && (s[i] = 0.0)
    end
    s
end

# R: GEPretty() then axTicks(): tick positions of an axis whose user-coordinate range is (lo, up)
function _axticks(lo, up; n::Int=5)
    rounding_eps = 1e-10
    ns, nu, unit, nd = _r_pretty_core(float(lo), float(up), n; min_n=1, shrink_sml=0.25,
                                      high_u=(0.8, 1.7, 1.125), eps_correction=2)
    if nu >= ns + 1
        mod = 0
        if ns * unit < lo - rounding_eps * unit; ns += 1; mod += 1; end
        if nu > ns + 1 && nu * unit > up + rounding_eps * unit; nu -= 1; mod += 1; end
        mod != 0 && (nd = trunc(Int, nu - ns))
    end
    a = ns * unit; b = nu * unit
    nd == 0 && return [a]
    at = [a + i * ((b - a) / nd) for i in 0:nd]
    small = abs(b / (100 * nd) - a / (100 * nd))      # R: axTicks(), r[abs(r) < abs(axp[2L]/N - axp[1L]/N)] <- 0
    for i in eachindex(at)
        abs(at[i]) < small && (at[i] = 0.0)
    end
    at
end

# ---------------------------------------------------------------- formatting

# metafor's fmtx(): formatC(x, format="f", digits=); NA -> "NA"; drop0ifint drops decimals of integers
function _fmtx(x, digits::Integer; drop0ifint::Bool=false)
    out = String[]
    for v in x
        if ismissing(v) || (v isa Number && isnan(v))
            push!(out, "NA")
        elseif drop0ifint && v == round(v)
            push!(out, string(Int(round(v))))
        else
            push!(out, _fixed(Float64(v), digits))
        end
    end
    out
end

# C's printf("%.<d>f") (round-half-even on the exact binary value, as in C)
function _fixed(v::Float64, d::Integer)
    s = Base.Ryu.writefixed(v, d)
    s
end

# R: formatC(x, width = w): right-justify
_pad(s::AbstractString, w::Integer) = lpad(s, w)

# R: round(100*(1-level), digits) printed via paste0()
_pct(level, digits) = (v = round(100 * (1 - level); digits=digits); v == round(v) ? string(Int(round(v))) : string(v))

# R: .setlab() for the measures that metafor labels specifically (others fall back to the generic label)
function _setlab(measure, transf, atransf, gentype::Int; short::Bool=false)
    lab = gentype == 1 ? "Observed Outcome" : gentype == 2 ? "Overall Estimate" : "Estimate"
    plain = transf === nothing && atransf === nothing
    isexp(f) = f === exp
    logratio = Dict("RR" => ("Log[RR]", "Log Risk Ratio", "Risk Ratio"),
                    "MPRR" => ("Log[RR]", "Log Risk Ratio", "Risk Ratio"),
                    "OR" => ("Log[OR]", "Log Odds Ratio", "Odds Ratio"),
                    "PETO" => ("Log[OR]", "Log Odds Ratio", "Odds Ratio"),
                    "IRR" => ("Log[IRR]", "Log Incidence Rate Ratio", "Rate Ratio"),
                    "ROM" => ("Log[RoM]", "Log Ratio of Means", "Ratio of Means"))
    longexp = Dict("Risk Ratio" => "Risk Ratio (log scale)", "Odds Ratio" => "Odds Ratio (log scale)",
                   "Rate Ratio" => "Incidence Rate Ratio (log scale)", "Ratio of Means" => "Ratio of Means (log scale)")
    longtr = Dict("RR" => "Risk Ratio", "MPRR" => "Risk Ratio", "OR" => "Odds Ratio", "PETO" => "Odds Ratio",
                  "IRR" => "Incidence Rate Ratio", "ROM" => "Ratio of Means")
    simple = Dict("RD" => ("Risk Difference", "Risk Difference"), "MD" => ("MD", "Mean Difference"),
                  "SMD" => ("SMD", "Standardized Mean Difference"), "SMDH" => ("SMD", "Standardized Mean Difference"),
                  "COR" => ("Correlation", "Correlation Coefficient"), "IRD" => ("IRD", "Incidence Rate Difference"),
                  "AS" => ("Arcsine RD", "Arcsine Transformed Risk Difference"))
    m = measure === nothing ? "GEN" : String(measure)
    if haskey(logratio, m)
        s, l, e = logratio[m]
        if plain
            lab = short ? s : l
        else
            lab = short ? lab : "Transformed " * l
            isexp(atransf) && (lab = short ? e : longexp[e])
            isexp(transf) && (lab = e)
        end
    elseif haskey(simple, m)
        s, l = simple[m]
        plain ? (lab = short ? s : l) : (lab = short ? lab : "Transformed " * l)
    elseif m in ("ZCOR", "ZTET", "ZBIS")
        # R's short label of the untransformed case is the expression 'Fisher's ' * z[r]; the generic short label is kept for it
        isztor(f) = f === transf_ztor || f === transf_ztor_int || f === tanh
        if plain
            short || (lab = "Fisher's z Transformed Correlation Coefficient")
        else
            short || (lab = "Transformed Fisher's z Transformed Correlation Coefficient")
            (isztor(atransf) || isztor(transf)) && (lab = short ? "Correlation" : "Correlation Coefficient")
        end
    end
    lab
end

# ---------------------------------------------------------------- colours (R: .coladj on the default white theme)

_grey(v) = (g = clamp(255 + round(Int, v * 255), 0, 255); string("#", uppercase(string(g, base=16, pad=2))^3))

# ---------------------------------------------------------------- Makie loader
# CairoMakie is an optional dependency: it is loaded on demand by name (so that this module does not
# depend on it when only the plot data are needed). Drawing code takes the loaded module as `M` and is
# run via `invokelatest` (the module is loaded after this file was compiled).

function _load_makie()
    for nm in ("CairoMakie", "Makie")
        id = Base.identify_package(nm)
        id === nothing && continue
        try
            return Base.require(id)
        catch
        end
    end
    nothing
end

# R's p-values etc. use a sorted pair helper (R: .psort)
_psort2(lo, hi) = (isnan(lo) || isnan(hi)) ? (lo, hi) : (lo > hi ? (hi, lo) : (lo, hi))
