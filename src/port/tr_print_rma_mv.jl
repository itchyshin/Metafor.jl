# SPDX-License-Identifier: GPL-2.0-only
# print.rma.mv (and print.summary.rma for rma.mv fits, i.e. showfit = true), translated from metafor 5.3-4
# (print.rma.mv.r; helpers .get.footsym, .addfootsym, .print.vector from misc.func.hidden.r) and base R's
# abbreviate() (src/main/character.c stripchars(); ASCII names).
# Original R code Copyright (C) Wolfgang Viechtbauer; the original is GPL (>= 2); this file is distributed with the package under GPL-2.0-only.
#
# Entry points: `rtext_mv(x::RmaMv; digits, showfit, signif_stars, signif_legend, num, legend, Rfix, formulas)` -> String
# and `_print_mv(io, x; ...)`. Reuses the S5 printing machinery (_print_matrix, _print_vector, _print_named,
# _rfmtx, _rfmtp, _rfmtt, _rsignif, _format_btt, _rnum, _rformat_num, _rdigits).
# RmaMv does not (yet) store R's `Rfix` and `formulas`; they are read from fields of those names when present, else
# from the keywords (`Rfix`: one Bool per sigma2 term, needed only when `withR`; `formulas`: the random-effects
# formula strings of the G and H terms, needed only for the SP*/PHY*/GEN/GDIAG structures).

const _MV_FOOTSYM = ("¹", "1)", "²", "2)", "³", "3)")    # R: .get.footsym() default
const _MV_SP = ("SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH", "PHYBM", "PHYPL", "PHYPD", "GEN", "GDIAG")
const _MV_CS = ("CS", "AR", "CAR", "ID", "SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH", "PHYBM", "PHYPL", "PHYPD")

# ---------------------------------------------------------------- base R abbreviate(names, minlength = 4)

# R's C routine stripchars() on an ASCII string; the buffer is a Char vector padded with '\0' as in C
function _r_stripchars(s::AbstractString, minlen::Int)
    b = [collect(s); '\0'; '\0']
    slen() = findfirst(==('\0'), b) - 1
    rm!(i) = (deleteat!(b, i + 1); push!(b, '\0'))       # i is a 0-based C index
    at(i) = b[i + 1]
    issp(c) = c in (' ', '\t', '\n', '\r', '\f', '\v')
    first(i) = issp(at(i - 1))
    last(i) = !issp(at(i - 1)) && (at(i + 1) == '\0' || issp(at(i + 1)))
    vowel(i) = at(i) in ('a', 'e', 'i', 'o', 'u')
    lower(i) = 'a' <= at(i) <= 'z'
    upper = slen() - 1
    j = 0
    for i in 0:upper-1
        issp(at(i)) ? (j += 1) : break
    end
    b = [b[j+1:end]; fill('\0', j)]
    upper = slen() - 1
    nspace = 0
    done = slen() < minlen
    if !done
        jj = true
        for i in upper:-1:1
            if issp(at(i))
                jj ? (b[i + 1] = '\0') : (nspace += 1)
            else
                jj = false
            end
            if slen() - nspace <= minlen
                done = true; break
            end
        end
    end
    if !done
        tests = (i -> vowel(i) && last(i), i -> vowel(i) && !first(i), i -> lower(i) && last(i), i -> lower(i) && !first(i))
        for t in tests
            for i in upper:-1:1
                t(i) && rm!(i)
                if slen() - nspace <= minlen
                    done = true; break
                end
            end
            done && break
        end
    end
    if !done
        upper = slen() - 1
        for i in upper:-1:1
            (!first(i) && !issp(at(i))) && rm!(i)
            slen() - nspace <= minlen && break
        end
    end
    n = slen()
    if n > minlen
        for i in n-1:-1:1
            issp(at(i)) && rm!(i)
        end
    end
    String(b[1:slen()])
end

"""
    r_abbreviate(names; minlength=4) -> Vector{String}

Base R `abbreviate(names, minlength)` with its defaults (`use.classes = TRUE`, `method = "left.kept"`), ASCII names.
"""
function r_abbreviate(names; minlength::Int=4)
    old = [replace(replace(string(s), r"^ +" => ""), r" +$" => "") for s in names]
    uniq = unique(old)
    x = copy(uniq)
    dup2 = fill(true, length(uniq))
    ml = minlength
    while true
        for i in eachindex(uniq)
            dup2[i] && (x[i] = _r_stripchars(uniq[i], ml))
        end
        dupl = [x[i] in x[1:i-1] for i in eachindex(x)]
        any(dupl) || break
        ml += 1
        dset = Set(x[dupl])
        dup2 = [dupl[i] || (x[i] in dset) for i in eachindex(x)]
    end
    m = Dict(zip(uniq, x))
    [m[s] for s in old]
end

# ---------------------------------------------------------------- helpers

_mv_yn(v) = [b ? "yes" : "no" for b in v]
_mv_yn(v, n) = length(v) == 1 ? fill(v[1] ? "yes" : "no", n) : _mv_yn(v)
_mv_sqrt(v) = [(_isna(z) || z < 0) ? NaN : sqrt(z) for z in v]
_mv_fx(v, d) = String[_rfmtx(z, d) for z in v]
_mv_chr(v) = String[z isa Integer ? string(z) : z isa Real ? _rnum(float(z)) : string(z) for z in v]
_mv_mat(io, rn, cn, cols) = _print_matrix(io, String.(rn), String.(cn), [String.(c) for c in cols]; gap=2)
_mv_field(x, s, kw) = kw !== nothing ? kw : (hasproperty(x, s) ? getproperty(x, s) : nothing)

# R: trimws(paste0(strsplit(paste0(x$formulas[[i]], collapse=""), "|", fixed=TRUE)[[1]][1], collapse="")), a formula
# deparsing as "~" followed by its right-hand side; cut to 15 characters + "[...]"
function _mv_inner_term(f)
    f === nothing && throw(ArgumentError("print of this rma.mv structure needs the random-effects formulas (keyword `formulas`)."))
    rhs = strip(split(string(f), "|")[1])
    startswith(rhs, "~") && (rhs = rhs[2:end])
    rhs = strip(replace(rhs, r"\s+" => " "))
    rhs = strip(replace(rhs, r"\s*([+*/-])\s*" => s" \1 "))
    inner = strip("~" * rhs)
    length(inner) > 15 && (inner = first(inner, 15) * "[...]")
    String(inner)
end

function _mv_term(io, x, g::Bool, d, formulas)
    st = x.struct_[g ? 1 : 2]
    names = String.(g ? x.g_names : x.h_names)
    nlev = g ? x.g_nlevels : x.h_nlevels
    nlev_f = g ? x.g_nlevels_f : x.h_nlevels_f
    lev = String.(g ? x.g_levels_f : x.h_levels_f)
    levk = g ? x.g_levels_k : x.h_levels_k
    combk = g ? x.g_levels_comb_k : x.h_levels_comb_k
    v2 = g ? x.tau2 : x.gamma2
    cr = g ? x.rho : x.phi
    fixv = g ? _vcfix(x).tau2 : _vcfix(x).gamma2
    fixc = g ? _vcfix(x).rho : _vcfix(x).phi
    est, sq, crs = _mv_fx(v2, d.var), _mv_fx(_mv_sqrt(v2), d.var), _mv_fx(cr, d.var)
    vnm, cnm = g ? ("tau^2", "rho") : ("gamma^2", "phi")
    sp = st in _MV_SP
    inner = sp ? _mv_inner_term(formulas === nothing ? nothing : formulas[g ? 1 : 2]) : names[1]
    outer = names[end]
    mng = max(length(inner), length(outer))
    print(io, "outer factor: ", outer, repeat(" ", max(0, mng - length(outer))), " (nlvls = ", nlev[2], ")")
    println(io)
    print(io, sp ? "inner term:   " : "inner factor: ", inner, repeat(" ", max(0, mng - length(inner))), " (nlvls = ", nlev_f[1], ")")
    println(io); println(io)
    if st in _MV_CS
        rn = [g ? "tau^2    " : "gamma^2  ", cnm]
        cols = [[est[1], isempty(crs) ? "NA" : crs[1]], [sq[1], ""], [_mv_yn(fixv)[1], isempty(fixc) ? "no" : _mv_yn(fixc)[1]]]
        if st == "ID"
            rn = rn[1:1]; cols = [c[1:1] for c in cols]
        end
        _mv_mat(io, rn, ["estim", "sqrt", "fixed"], cols)
    end
    if st in ("HCS", "HAR", "DIAG")
        cols = [[est; isempty(crs) ? "NA" : crs[1]], [sq; ""], [_mv_chr(levk); ""], [_mv_yn(fixv); isempty(fixc) ? "no" : _mv_yn(fixc)[1]], [lev; ""]]
        rn = length(est) == 1 ? [g ? "tau^2   " : "gamma^2 ", cnm] : [[string(vnm, ".", i, "  ") for i in eachindex(est)]; cnm]
        if st == "DIAG"
            n = length(est); rn = rn[1:n]; cols = [c[1:n] for c in cols]
        end
        _mv_mat(io, rn, ["estim", "sqrt", "k.lvl", "fixed", "level"], cols)
    end
    if st in ("UN", "UNR")
        nk = length(levk)
        cols = st == "UN" ? [est, sq, _mv_chr(levk), _mv_yn(fixv), lev] :
                            [repeat(est, nk), repeat(sq, nk), _mv_chr(levk), _mv_yn(fixv, nk), lev]
        rn = nk == 1 ? [vnm] : [string(vnm, ".", i, "  ") for i in 1:nk]
        _mv_mat(io, rn, ["estim", "sqrt", "k.lvl", "fixed", "level"], cols)
        println(io)
        n = length(crs) == 1 ? 2 : nlev_f[1]
        G = fill("NA", n, n); Gi = fill("NA", n, n)
        low = [(i, j) for j in 1:n for i in 1:n if i > j]        # R: lower.tri() in column-major order
        ck = _mv_chr(combk)
        fc = _mv_yn(fixc, length(low))
        for (t, (i, j)) in enumerate(low)
            G[i, j] = crs[mod1(t, length(crs))]; G[j, i] = ""
            Gi[j, i] = ck[mod1(t, length(ck))]; Gi[i, j] = fc[mod1(t, length(fc))]
        end
        for i in 1:n
            G[i, i] = "1"; Gi[i, i] = "-"
        end
        ab = r_abbreviate(lev)
        cn = [[string(cnm, ".", a) for a in ab]; ""; ab]
        cols = [[[G[i, j] for i in 1:n] for j in 1:n]; [fill("", n)]; [[Gi[i, j] for i in 1:n] for j in 1:n]]
        _mv_mat(io, lev, cn, cols)
    end
    if st == "GEN"
        rn = names[1:end-1]
        M = g ? x.G : x.H
        s = sqrt.(diag(M))
        C = M ./ (s * s')
        for i in axes(C, 1); C[i, i] = 1.0; end                  # R: cov2cor() sets the diagonal to exactly 1
        n = size(C, 1)
        info = [_rfmtx(C[i, j], d.var) for i in 1:n, j in 1:n]
        low = [(i, j) for j in 1:n for i in 1:n if i > j]
        fc = _mv_yn(fixc, length(low))
        for (t, (i, j)) in enumerate(low); info[i, j] = fc[t]; end
        for i in 1:n; info[i, i] = "-"; end
        cn = [["estim", "sqrt", "fixed", g ? "rho:" : "phi:"]; r_abbreviate(rn)]
        cols = [[est, sq, _mv_yn(fixv), fill("", length(est))]; [[info[i, j] for i in 1:n] for j in 1:n]]
        _mv_mat(io, rn, cn, cols)
    end
    if st == "GDIAG"
        _mv_mat(io, names[1:end-1], ["estim", "sqrt", "fixed"], [est, sq, _mv_yn(fixv)])
    end
    println(io)
end

# ---------------------------------------------------------------- print.rma.mv

function _print_mv(io::IO, x::RmaMv; digits=nothing, showfit::Bool=false, signif_stars::Bool=true,
                   signif_legend::Bool=signif_stars, num::Bool=false, legend=nothing, Rfix=nothing, formulas=nothing)
    d = _rdigits(digits)
    rob = x.robust !== nothing
    footsym = collect(_MV_FOOTSYM)
    if legend === nothing
        legend = rob
    elseif legend isa Missing || (legend isa AbstractFloat && isnan(legend))     # R: legend = NA
        legend = false
        footsym = fill("", 6)
    else
        legend = Bool(legend)
    end
    println(io)
    print(io, "Multivariate Meta-Analysis Model (k = ", x.k, "; method: ", x.method, ")")
    if showfit
        println(io)
        fs = x.method == "REML" ? x.fit_stats.REML : x.fit_stats.ML
        println(io)
        _print_named(io, ["logLik", "Deviance", "AIC", "BIC", "AICc"], [_rfmtx(v, d.fit) for v in fs])
        println(io)
    else
        println(io); println(io)
    end
    print(io, "Variance Components:")
    if !x.withS && !x.withG && !x.withH
        print(io, " none")
        println(io); println(io)
    else
        println(io); println(io)
        if x.withS
            s2 = x.sigma2
            cn = ["estim", "sqrt", "nlvls", "fixed", "factor", "R"]
            cols = [_mv_fx(s2, d.var), _mv_fx(_mv_sqrt(s2), d.var), _mv_chr(x.s_nlevels), _mv_yn(_vcfix(x).sigma2), String.(x.s_names)]
            if x.withR
                rf = _mv_field(x, :Rfix, Rfix)
                # R's x$Rfix: which sigma2 terms have an R matrix, from the 'R' argument of the recorded call
                rf === nothing && x isa RmaMv && (rf = try _rd_Rlist(x)[2] catch; nothing end)
                rf === nothing && throw(ArgumentError("print of an rma.mv fit with 'R' needs which sigma2 terms have an R matrix (keyword `Rfix`)."))
                push!(cols, _mv_yn(rf, length(s2)))
            else
                cn = cn[1:5]
            end
            rn = length(s2) == 1 ? ["sigma^2  "] : [string("sigma^2.", i) for i in eachindex(s2)]
            _mv_mat(io, rn, cn, cols)
            println(io)
        end
        fo = _mv_field(x, :formulas, formulas)
        x.withG && _mv_term(io, x, true, d, fo)
        x.withH && _mv_term(io, x, false, d, fo)
    end
    if !_isna(x.QE)
        println(io, x.int_only ? "Test for Heterogeneity:" : "Test for Residual Heterogeneity:")
        print(io, _rfmtt(x.QE, x.int_only ? "Q" : "QE"; df=x.QEdf, pval=x.QEp, digits=d))
        println(io); println(io)
    end
    if rob
        r = x.robust
        println(io, "Number of estimates:   ", x.k)
        println(io, "Number of clusters:    ", r.n)
        print(io, "Estimates per cluster: ")
        tcl = collect(values(r.tcl))
        if all(==(tcl[1]), tcl)
            print(io, tcl[1])
        else
            md = round(_mv_median(tcl); digits=2)
            print(io, minimum(tcl), "-", maximum(tcl), " (mean: ", _rfmtx(sum(tcl) / length(tcl), 2), ", median: ", _rnum(md), ")")
        end
        println(io); println(io)
    end
    tt = x.test in ("knha", "adhoc", "t")
    if x.p > 1 && !_isna(x.QM)
        println(io, "Test of Moderators (coefficient", x.m == 1 ? " " : "s ", _format_btt(x.btt), "):", rob ? footsym[1] : "")
        print(io, tt ? _rfmtt(x.QM, "F"; df1=x.QMdf[1], df2=x.QMdf[2], pval=x.QMp, digits=d) :
                       _rfmtt(x.QM, "QM"; df=x.QMdf[1], pval=x.QMp, digits=d))
        println(io); println(io)
    end
    p = length(x.beta)
    cn = ["estimate", "se", tt ? "tval" : "zval"]
    cols = Vector{String}[_mv_fx(x.beta, d.est), _mv_fx(x.se, d.se), _mv_fx(x.zval, d.test)]
    footed = tt && rob && footsym[1] != ""
    if tt
        push!(cn, "df")
        ddf = round.(length(x.ddf) == 1 ? fill(x.ddf[1], p) : x.ddf; digits=2)
        if footed
            push!(cols, [_rnum(v) for v in ddf])                       # .addfootsym() paste0()s the numeric column
        elseif x.int_only
            push!(cols, [_isna(ddf[1]) ? "NA" : Printf.@sprintf("%g", ddf[1])])   # .print.vector(): formatC() of the cell
        else
            push!(cols, _rformat_num(ddf))                             # print.data.frame(): format() of the column
        end
    end
    push!(cn, "pval", "ci.lb", "ci.ub")
    push!(cols, [_rfmtp(v, d.pval) for v in x.pval], _mv_fx(x.ci_lb, d.ci), _mv_fx(x.ci_ub, d.ci))
    if footed                                                          # R: .addfootsym(res.table, 2:7, footsym[1])
        for j in 2:7
            cn[j] = cn[j] * footsym[1]
            cols[j] = [c * " " for c in cols[j]]
        end
    end
    if signif_stars
        push!(cn, ""); push!(cols, [_rsignif(v) for v in x.pval])
    end
    rn = String.(copy(_rowdisp(x.coefnames)))
    if num
        w = length(string(length(rn)))
        rn = [lpad(string(i), w) * ") " * rn[i] for i in eachindex(rn)]
    end
    println(io, "Model Results:")
    println(io)
    if x.int_only
        _print_vector(io, cn, [c[1] for c in cols])
    else
        _print_matrix(io, rn, cn, cols; gap=2)
    end
    if signif_legend || legend
        println(io)
        print(io, "---")
    end
    if signif_legend
        println(io)
        print(io, "Signif. codes:  ", _SIGNIF_LEGEND)
        println(io)
    end
    if rob && legend
        r = x.robust
        println(io)
        print(io, footsym[2], " results based on cluster-robust inference (var-cov estimator: ", r.vbest)
        what = x.int_only ? "t-test and confidence interval" : "t/F-tests and confidence intervals"
        wrapfit = hasproperty(r, :wrapfit) ? r.wrapfit : Dict()
        if r.robumethod == "default"
            print(io, ",\n   approx ", what, ", df: residual method)")
        elseif get(wrapfit, "coef_test", "") == "Satterthwaite" && get(wrapfit, "conf_test", "") == "Satterthwaite" && get(wrapfit, "wald_test", "") == "HTZ"
            print(io, ",\n   approx ", what, ", df: Satterthwaite approx)")
        else
            print(io, ")")
        end
        println(io)
    end
    println(io)
    nothing
end

# median of a vector of counts (R: median())
function _mv_median(v)
    s = sort(collect(v)); n = length(s)
    isodd(n) ? float(s[(n + 1) ÷ 2]) : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
end

"""
    rtext_mv(x::RmaMv; digits, showfit=false, signif_stars=true, signif_legend=signif_stars, num=false,
             legend=nothing, Rfix=nothing, formulas=nothing) -> String

The text R's `print(x)` gives for an `rma.mv` fit (`showfit = true`: `print(summary(x))`). `legend`: `nothing` (R's
default: shown for robust fits), `true`/`false`, or `missing`/`NaN` (R's `legend = NA`: no legend, no footnote symbols).
"""
function rtext_mv(x::RmaMv; digits=nothing, showfit::Bool=false, signif_stars::Bool=true, signif_legend=nothing,
                  num::Bool=false, legend=nothing, Rfix=nothing, formulas=nothing)
    io = IOBuffer()
    _print_mv(io, x; digits=digits, showfit=showfit, signif_stars=signif_stars,
              signif_legend=signif_legend === nothing ? signif_stars : signif_legend, num=num, legend=legend,
              Rfix=Rfix, formulas=formulas)
    String(take!(io))
end

rtext_mv(x; kw...) = throw(ArgumentError("Argument 'x' must be an object of class \"rma.mv\"."))
