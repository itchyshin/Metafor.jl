# SPDX-License-Identifier: GPL-2.0-only
#
# Translation of metafor 5.3-4 (pinned commit 0031b3e) R/contrmat.r, R/pairmat.r and R/vec2mat.r.
# Original R code Copyright (C) Wolfgang Viechtbauer; GPL-2.0-or-later. (`cmicalc` is already in escalc.jl / Metafor.jl.)
#
# Include inside module Metafor after port/reshape.jl and port/rma_uni.jl (uses Reshape's R-like containers and
# helpers, and the `Rma` abstract type). Indices (`grp1`/`grp2` positions, `btt`) are 1-based, as in R.
# In R, `pairmat()` called without a model inside `anova()` / `predict()` takes the model those functions store in
# the package environment; here that is `_PAIRMAT_ENV[]`, which such callers may set.

const _PAIRMAT_ENV = Ref{Any}(nothing)   # R: .metafor$pairmat

# ------------------------------------------------------------------------------------------------------------------
# contrmat
# ------------------------------------------------------------------------------------------------------------------

_tr_len(v) = v isa AbstractVector ? length(v) : 1
_tr_unbox(v) = v isa AbstractVector ? v[1] : v
_tr_labels(c) = c isa Reshape.RFactor ? Reshape.labels(c) :
                Union{Missing,String}[Reshape._isna(v) ? missing : Reshape._str(v) for v in c]

"levels(factor(x)): sorted unique values for a vector; the used levels, in level order, for a factor"
function _tr_factor_levels(c)
    if c isa Reshape.RFactor
        used = Set(skipmissing(c.codes))
        return String[c.levels[i] for i in eachindex(c.levels) if i in used]
    end
    String[Reshape._str(v) for v in Reshape._sort_unique(c)]
end
"names of table(x): all levels of a factor, else levels(factor(x))"
_tr_table_levels(c) = c isa Reshape.RFactor ? copy(c.levels) : _tr_factor_levels(c)

function _tr_varpos(x, what, varnames)
    x === nothing && Reshape._stop("Argument '$what' must be specified.")
    _tr_len(x) != 1 && Reshape._stop("Argument '$what' must of length 1.")
    x = _tr_unbox(x)
    (x isa AbstractString || (x isa Real && !(x isa Bool))) ||
        Reshape._stop("Argument '$what' must either be a character string or a number.")
    if x isa AbstractString
        p = Reshape._charmatch(x, varnames)
        (p === nothing || p == 0) && Reshape._stop("Could not find or uniquely identify variable specified via the '$what' argument.")
        return p
    end
    p = round(Int, x)   # R round(): half to even
    (p < 1 || p > length(varnames)) && Reshape._stop("Specified position of '$what' variable does not exist in the data frame.")
    p
end

"""
    contrmat(data; grp1, grp2, last=nothing, shorten=false, minlen=2, check=true, append=true)

Translation of R `contrmat()`: contrast-matrix columns (`+1` for `grp1`, `-1` for `grp2`) for (network) meta-analysis data.
`grp1`/`grp2` are a column name (partial matching, as `charmatch`) or a 1-based position. `last` names the group placed
last (default: the most frequent level of `grp2`; `missing`/`NaN` gives the last level). With `append=true` returns
an `RFrame` (`data` with the contrast columns added), else an `RArray` with dimnames.
"""
function contrmat(data=nothing; grp1=nothing, grp2=nothing, last=nothing, shorten=false, minlen=2, check=true,
                  append=true)
    data === nothing && Reshape._stop("Argument 'data' must be specified.")
    df = Reshape._as_frame(data)
    varnames = df.names

    g1 = df.columns[_tr_varpos(grp1, "grp1", varnames)]
    lab1 = _tr_labels(g1)
    any(ismissing, lab1) && Reshape._stop("Variable specified via 'grp1' argument should not contain missing values.")
    g2 = df.columns[_tr_varpos(grp2, "grp2", varnames)]
    lab2 = _tr_labels(g2)
    any(ismissing, lab2) && Reshape._stop("Variable specified via 'grp2' argument should not contain missing values.")

    lvls = if g1 isa Reshape.RFactor && g2 isa Reshape.RFactor && g1.levels == g2.levels
        copy(g1.levels)
    else
        # sort(union(levels(factor(grp1)), levels(factor(grp2)))) -- character sort
        sort(unique(vcat(_tr_factor_levels(g1), _tr_factor_levels(g2))); lt=Reshape._collate_lt)
    end

    if last === nothing
        # names(sort(table(grp2), decreasing = TRUE)[1]): most frequent level, ties -> first in level order
        tl = _tr_table_levels(g2)
        counts = [count(==(l), lab2) for l in tl]
        last = tl[argmax(counts)]
    end
    _tr_len(last) != 1 && Reshape._stop("Argument 'last' must be of length one.")
    last = _tr_unbox(last)
    Reshape._isna(last) && (last = lvls[end])
    lpos = Reshape._charmatch(Reshape._str(last), lvls)
    (lpos === nothing || lpos == 0) && Reshape._stop("Could not find or uniquely identify group specified via the 'last' argument.")
    lvls = vcat(lvls[1:lpos-1], lvls[lpos+1:end], [lvls[lpos]])
    # R: model.matrix() with contr.treatment stops for a factor with a single level
    length(lvls) < 2 && Reshape._stop("contrasts can be applied only to factors with 2 or more levels")

    # model.matrix(~ 0 + grp1) - model.matrix(~ 0 + grp2)
    n = Reshape.nrow(df)
    idx = Dict(l => j for (j, l) in enumerate(lvls))
    X = zeros(n, length(lvls))
    for i in 1:n
        X[i, idx[lab1[i]]] += 1.0
        X[i, idx[lab2[i]]] -= 1.0
    end

    shorten && (lvls = Reshape._shorten(lvls, minlen))
    cn = check ? Reshape._make_names(lvls; unique=true) : copy(lvls)

    if append   # cbind.data.frame: duplicated names are kept
        return Reshape.RFrame(vcat(df.names, cn), vcat(Any[deepcopy(c) for c in df.columns], Any[X[:, j] for j in axes(X, 2)]),
                              copy(df.rownames))
    end
    Reshape.RArray(X; dimnames=(string.(1:n), cn))
end

# ------------------------------------------------------------------------------------------------------------------
# pairmat
# ------------------------------------------------------------------------------------------------------------------

"R .set.btt() with the `fixed` argument (`grep(btt, Xnames, fixed=fixed)`: a regular expression unless fixed)"
function _tr_set_btt(btt, p, int_incl, Xnames; fixed=false)
    if btt === nothing
        return p > 1 ? (int_incl ? collect(2:p) : collect(1:p)) : [1]
    end
    if btt isa AbstractString
        pat = fixed ? String(btt) : _rregex(btt)
        r = findall(n -> occursin(pat, n), Xnames)
        isempty(r) && Reshape._stop("Cannot identify coefficient(s) corresponding to the specified 'btt' string.")
        return r
    end
    b = sort(unique(round.(Int, collect(btt isa AbstractVector ? btt : [btt]))))
    (any(<(0), b) && any(>(0), b)) && Reshape._stop("Cannot mix positive and negative 'btt' values.")
    sel = any(<(0), b) ? [i for i in 1:p if !(-i in b)] : [i for i in b if 1 <= i <= p]
    isempty(sel) && Reshape._stop("Non-existent coefficient(s) specified via 'btt'.")
    sel
end

_tr_coefnames(x) = hasproperty(x, :coefnames) ? String.(x.coefnames) :
                   hasproperty(x, :xnames) ? String.(x.xnames) :
                   Reshape._stop("Cannot determine the coefficient names of the model object.")

"""
    pairmat(x=nothing; btt=nothing, btt2=nothing, fixed=false)

Translation of R `pairmat()`: matrix of all pairwise contrasts (`-1`/`+1`) among the coefficients selected by `btt`
(1-based indices, negative to exclude, or a regular expression on the coefficient names; `fixed=true` matches it
literally), rows named `"<name_i>-<name_j>"`. `btt2` prepends rows selecting single coefficients. If `x` is an index
vector or missing, it is taken as `btt` and the model comes from `_PAIRMAT_ENV[]`. Returns an `RArray`.
"""
function pairmat(x=nothing; btt=nothing, btt2=nothing, fixed=false, kwargs...)
    if x === nothing
        x = _PAIRMAT_ENV[]
    elseif x isa Union{AbstractString,Real,AbstractVector}
        btt = x
        x = _PAIRMAT_ENV[]
    end
    x === nothing && Reshape._stop("Need to specify the 'x' argument.")
    x isa Rma || Reshape._stop("Argument 'x' must be an object of class \"rma\".")
    x.int_only && Reshape._stop("Cannot construct contrast matrices for intercept-only models.")
    btt === nothing && Reshape._stop("Need to specify the 'btt' argument.")
    if !isempty(kwargs)
        ks = collect(keys(kwargs))
        @warn "Extra argument$(length(ks) > 1 ? "s " : " ")($(join(["'$k'" for k in ks], ", "))) disregarded."
    end
    fixed = fixed === true

    px = x.p
    names = _tr_coefnames(x)
    bt = _tr_set_btt(btt, px, x.int_incl, names; fixed=fixed)
    p = length(bt)
    p == 1 && Reshape._stop("Need to specify multiple coefficients via argument 'btt' for pairwise comparisons.")

    nr = p * (p - 1) ÷ 2
    X = zeros(nr, px)
    connames = fill("", nr)
    row = 0
    for i in 1:p-1, j in i+1:p
        row += 1
        X[row, bt[i]] = -1.0
        X[row, bt[j]] = 1.0
        connames[row] = string(names[bt[i]], "-", names[bt[j]])
    end

    if btt2 !== nothing
        b2 = _tr_set_btt(btt2, px, x.int_incl, names; fixed=fixed)
        Xadd = zeros(length(b2), px)
        for (i, b) in enumerate(b2)
            Xadd[i, b] = 1.0
        end
        X = vcat(Xadd, X)
        connames = vcat(names[b2], connames)
    end
    Reshape.RArray(X; dimnames=(connames, nothing))
end

# ------------------------------------------------------------------------------------------------------------------
# vec2mat
# ------------------------------------------------------------------------------------------------------------------

"""
    vec2mat(x; diag=false, corr=!diag, dimnames=nothing)

Translation of R `vec2mat()`: symmetric matrix whose lower triangle (with the diagonal if `diag=true`), taken column by
column, is `x`; `corr=true` sets the diagonal to 1. Returns an `RArray` (row and column names from `dimnames`).
"""
function vec2mat(x; diag::Bool=false, corr::Bool=!diag, dimnames=nothing)
    xv = Float64[Reshape._isna(v) ? NaN : Float64(v) for v in (x isa AbstractVector ? x : [x])]
    p = length(xv)
    dims = sqrt(2p + 1 / 4) + (diag ? -1 / 2 : 1 / 2)
    abs(dims - round(dims)) >= sqrt(eps(Float64)) && Reshape._stop("Length of 'x' does not correspond to a square matrix.")
    d = round(Int, dims)
    R = fill(NaN, d, d)
    dn = (nothing, nothing)
    if dimnames !== nothing
        nm = String[s isa AbstractFloat && isfinite(s) && s == round(s) && abs(s) < 1e15 ? string(Int(s)) : string(s)   # as.character(2) is "2"
                    for s in (dimnames isa AbstractVector ? dimnames : [dimnames])]
        length(nm) != d && Reshape._stop("Length of 'dimnames' ($(length(nm))) does not correspond to the dimensions of the matrix ($d).")
        dn = (nm, nm)
    end
    k = diag ? 0 : 1
    pos = [(i, j) for j in 1:d for i in 1:d if i - j >= k]   # lower.tri(), column-major
    for (v, (i, j)) in zip(xv, pos)
        R[i, j] = v
        R[j, i] = v
    end
    if corr
        for i in 1:d
            R[i, i] = 1.0
        end
    end
    Reshape.RArray(R; dimnames=dn)
end
