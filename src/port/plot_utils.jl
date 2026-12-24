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

# R: .setlab() (misc.func.hidden.r): per measure the short and the long label, and for each back-transformation that R
# recognises (family, short label, long label for transf, long label for atransf). R's plotmath labels are plain text here.
const _SETLAB_TABLE = Dict{String,Tuple{String,String,Vector{NTuple{4,String}}}}()
for (ms, short, long, back) in (
        ("RR MPRR", "Log[RR]", "Log Risk Ratio",
         NTuple{4,String}[("exp", "Risk Ratio", "Risk Ratio", "Risk Ratio (log scale)")]),
        ("OR PETO D2OR D2ORN D2ORL MPOR MPORC MPPETO MPORM", "Log[OR]", "Log Odds Ratio",
         NTuple{4,String}[("exp", "Odds Ratio", "Odds Ratio", "Odds Ratio (log scale)")]),
        ("RD MPRD", "Risk Difference", "Risk Difference",
         NTuple{4,String}[]),
        ("AS", "Arcsine RD", "Arcsine Transformed Risk Difference",
         NTuple{4,String}[]),
        ("PHI", "Phi", "Phi Coefficient",
         NTuple{4,String}[]),
        ("ZPHI", "Fisher's z[phi]", "Fisher's z Transformed Phi Coefficient",
         NTuple{4,String}[("ztor", "Phi", "Phi Coefficient", "Phi Coefficient")]),
        ("YUQ", "Yule's Q", "Yule's Q",
         NTuple{4,String}[]),
        ("YUY", "Yule's Y", "Yule's Y",
         NTuple{4,String}[]),
        ("IRR", "Log[IRR]", "Log Incidence Rate Ratio",
         NTuple{4,String}[("exp", "Rate Ratio", "Incidence Rate Ratio", "Incidence Rate Ratio (log scale)")]),
        ("IRD", "IRD", "Incidence Rate Difference",
         NTuple{4,String}[]),
        ("IRSD", "IRSD", "Square Root Transformed Incidence Rate Difference",
         NTuple{4,String}[]),
        ("MD", "MD", "Mean Difference",
         NTuple{4,String}[]),
        ("POMPMD", "POMPMD", "POMP Mean Difference",
         NTuple{4,String}[]),
        ("SMD SMDH SMD1 SMD1H PBIT OR2D OR2DN OR2DL", "SMD", "Standardized Mean Difference",
         NTuple{4,String}[]),
        ("ROM ROMC", "Log[RoM]", "Log Ratio of Means",
         NTuple{4,String}[("exp", "Ratio of Means", "Ratio of Means", "Ratio of Means (log scale)")]),
        ("RPB", "Correlation", "Point-Biserial Correlation Coefficient",
         NTuple{4,String}[]),
        ("ZPB", "Fisher's z[phi]", "Fisher's z Transformed Point-Biserial Correlation Coefficient",
         NTuple{4,String}[("ztor", "Correlation", "Point-Biserial Correlation Coefficient", "Point-Biserial Correlation Coefficient")]),
        ("VR VRC", "Log[VR]", "Log Variability Ratio",
         NTuple{4,String}[("exp", "VR", "Variability Ratio", "Variability Ratio (log scale)")]),
        ("CVR CVRC", "Log[CVR]", "Log Coefficient of Variation Ratio",
         NTuple{4,String}[("exp", "CVR", "Coefficient of Variation Ratio", "Coefficient of Variation Ratio (log scale)")]),
        ("COR UCOR RTET RBIS", "Correlation", "Correlation Coefficient",
         NTuple{4,String}[]),
        ("ZCOR ZTET ZBIS", "Fisher's z[r]", "Fisher's z Transformed Correlation Coefficient",
         NTuple{4,String}[("ztor", "Correlation", "Correlation Coefficient", "Correlation Coefficient")]),
        ("PCOR", "Correlation", "Partial Correlation Coefficient",
         NTuple{4,String}[]),
        ("ZPCOR", "Fisher's z[r]", "Fisher's z Transformed Partial Correlation Coefficient",
         NTuple{4,String}[("ztor", "Correlation", "Partial Correlation Coefficient", "Partial Correlation Coefficient")]),
        ("SPCOR", "Correlation", "Semi-Partial Correlation Coefficient",
         NTuple{4,String}[]),
        ("ZSPCOR", "Fisher's z[r]", "Fisher's z Transformed Semi-Partial Correlation Coefficient",
         NTuple{4,String}[("ztor", "Correlation", "Semi-Partial Correlation Coefficient", "Semi-Partial Correlation Coefficient")]),
        ("R2 R2F", "R²", "Coefficient of Determination",
         NTuple{4,String}[]),
        ("ZR2 ZR2F", "z[R²]", "z Transformed Coefficient of Determination",
         NTuple{4,String}[("ztor2", "R²", "Coefficient of Determination", "Coefficient of Determination")]),
        ("PR", "Proportion", "Proportion",
         NTuple{4,String}[]),
        ("PLN", "Log[Pr]", "Log Proportion",
         NTuple{4,String}[("exp", "Proportion", "Proportion", "Proportion (log scale)")]),
        ("PLO", "Log[Odds]", "Log Odds",
         NTuple{4,String}[("ilogit", "Proportion", "Proportion", "Proportion (logit scale)"), ("exp", "Odds", "Odds", "Odds (log scale)")]),
        ("PRZ", "Phi^-1(p)", "Probit Transformed Proportion",
         NTuple{4,String}[("iprobit", "Proportion", "Proportion", "Proportion (probit scale)")]),
        ("PAS", "arcsin(sqrt(p))", "Arcsine Transformed Proportion",
         NTuple{4,String}[("iarcsin", "Proportion", "Proportion", "Proportion (arcsine scale)")]),
        ("PFT", "PFT", "Double Arcsine Transformed Proportion",
         NTuple{4,String}[("ipft", "Proportion", "Proportion", "Proportion")]),
        ("IR", "Rate", "Incidence Rate",
         NTuple{4,String}[]),
        ("IRLN", "Log[IR]", "Log Incidence Rate",
         NTuple{4,String}[("exp", "Rate", "Incidence Rate", "Incidence Rate (log scale)")]),
        ("IRS", "Sqrt[IR]", "Square Root Transformed Incidence Rate",
         NTuple{4,String}[("isqrt", "Rate", "Incidence Rate", "Incidence Rate (square root scale)")]),
        ("IRFT", "IRFT", "Freeman-Tukey Transformed Incidence Rate",
         NTuple{4,String}[]),
        ("MN", "Mean", "Mean",
         NTuple{4,String}[]),
        ("POMPMN", "POMP Mean", "POMP Mean",
         NTuple{4,String}[]),
        ("SMN", "Std. Mean", "Standardized Mean",
         NTuple{4,String}[]),
        ("MNLN", "Log[Mean]", "Log Mean",
         NTuple{4,String}[("exp", "Mean", "Mean", "Mean (log scale)")]),
        ("SDLN", "Log[SD]", "Log Standard Deviation",
         NTuple{4,String}[("exp", "SD", "Standard Deviation", "Standard Deviation (log scale)")]),
        ("CVLN", "Log[CV]", "Log Coefficient of Variation",
         NTuple{4,String}[("exp", "CV", "Coefficient of Variation", "Coefficient of Variation (log scale)")]),
        ("MC", "Mean Change", "Mean Change",
         NTuple{4,String}[]),
        ("POMPMC", "POMPMC", "POMP Mean Change",
         NTuple{4,String}[]),
        ("SMCC SMCR SMCRH SMCRP SMCRPH", "SMC", "Standardized Mean Change",
         NTuple{4,String}[]),
        ("ARAW", "Alpha", "Cronbach's alpha",
         NTuple{4,String}[]),
        ("AHW", "Alpha[HW]", "Transformed Cronbach's alpha",
         NTuple{4,String}[("iahw", "Alpha", "Cronbach's alpha", "Cronbach's alpha")]),
        ("ABT", "Alpha[B]", "Transformed Cronbach's alpha",
         NTuple{4,String}[("iabt", "Alpha", "Cronbach's alpha", "Cronbach's alpha")]),
        ("REH", "Log[REH]", "Log Relative Excess Heterozygosity",
         NTuple{4,String}[("exp", "REH", "Relative Excess Heterozygosity", "Relative Excess Heterozygosity (log scale)")]),
        ("CLES CLESN CLESCN", "CLES", "Common Language Effect Size",
         NTuple{4,String}[]),
        ("AUC AUCN AUCCN", "AUC", "Area under the Curve",
         NTuple{4,String}[]),
        ("HR", "Log[HR]", "Log Hazard Ratio",
         NTuple{4,String}[("exp", "HR", "Hazard Ratio", "Hazard Ratio (log scale)")]),
        ("HD", "HD", "Hazard Difference",
         NTuple{4,String}[]),
    )
    for m in split(ms); _SETLAB_TABLE[String(m)] = (short, long, back); end
end

_setlab_isback(f, fam) =
    fam == "exp" ? (f === exp || f === transf_exp_int) :
    fam == "ztor" ? (f === tanh || f === transf_ztor || f === transf_ztor_int) :
    fam == "ztor2" ? f === transf_ztor2 :
    fam == "ilogit" ? (f === transf_ilogit || f === transf_ilogit_int) :
    fam == "iprobit" ? (f === transf_iprobit || f === transf_iprobit_int) :
    fam == "iarcsin" ? (f === transf_iarcsin || f === transf_iarcsin_int) :
    fam == "ipft" ? f === transf_ipft_hm :
    fam == "isqrt" ? f === transf_isqrt :
    fam == "iahw" ? (f === transf_iahw || f === transf_iahw_int) :
    fam == "iabt" ? (f === transf_iabt || f === transf_iabt_int) : false

# a measure that R does not label gets the generic label
function _setlab(measure, transf, atransf, gentype::Int; short::Bool=false)
    lab = gentype == 1 ? "Observed Outcome" : gentype == 2 ? "Overall Estimate" : "Estimate"
    m = measure === nothing ? "GEN" : String(measure)
    haskey(_SETLAB_TABLE, m) || return lab
    sh, lg, back = _SETLAB_TABLE[m]
    transf === nothing && atransf === nothing && return short ? sh : lg
    short || (lab = startswith(lg, "Transformed ") ? lg : "Transformed " * lg)
    for (fam, bshort, blong, ascale) in back
        _setlab_isback(atransf, fam) && (lab = short ? bshort : ascale)
        _setlab_isback(transf, fam) && (lab = short ? bshort : blong)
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
