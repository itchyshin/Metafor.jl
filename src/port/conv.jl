# SPDX-License-Identifier: GPL-2.0-only
# Translated from metafor R/conv.2x2.r, R/conv.delta.r, R/conv.wald.r, R/conv.fivenum.r and
# R/misc.func.hidden.conv.2x2.r (Wolfgang Viechtbauer), R 5.3-4, pinned commit 0031b3e.
# See PROVENANCE-helpers.md. Needs fmt.jl (HelperFrame, _hgetx helpers) and transf.jl.
#
# Conventions inside this file:
#  * Numeric inputs are converted to Vector{Float64} where R's NA is the NaN with payload 1954
#    (`NA_REAL`, the same bit pattern R uses) and R's NaN is an ordinary NaN. `_hisna` is R's
#    is.na() (NA or NaN); `_isnan_r` is R's is.nan() (NaN but not NA). Hardware propagates the
#    payload through arithmetic as in R.
#  * Data-frame numeric columns are stored as Vector{Union{Missing,Float64}} (missing = NA).
#  * Arguments that name a variable in `data` are passed as a `Symbol`; unspecified arguments are
#    `nothing`.

const NA_REAL = reinterpret(Float64, 0x7FF00000000007A2 | 0x0008000000000000)
_isnapay(x::Float64) = isnan(x) && (reinterpret(UInt64, x) & 0xFFFFFFFF) == 1954
_isnan_r(x::Float64) = isnan(x) && !_isnapay(x)
_isnaf(x::Float64) = isnan(x)
_f2m(x::Float64) = _isnapay(x) ? missing : x
_vf2m(v::AbstractVector{Float64}) = Union{Missing,Float64}[_f2m(x) for x in v]
_m2f(x) = ismissing(x) ? NA_REAL : float(x)

_warnr(msg) = (@warn msg; nothing)

# match.arg() for a character scalar (partial matching), with R's error message

function _replarg(replace)
    if replace isa Bool
        replace = replace ? "all" : "ifna"
    end
    _matcharg(replace, ["ifna", "all", "complete"])
end

# .chkdots(): warn about extra arguments
function _chkdots(kw, ok)
    extra = [string(k) for k in keys(kw) if !(k in ok)]
    isempty(extra) && return
    _warnr("Extra argument" * (length(extra) > 1 ? "s " : " ") * "(" * join(["'$e'" for e in extra], ", ") * ") disregarded.")
end

const _RRESERVED = Set(["if", "else", "repeat", "while", "function", "for", "next", "break", "TRUE", "FALSE",
                        "NULL", "Inf", "NaN", "NA", "NA_integer_", "NA_real_", "NA_character_", "in"])
function _makename(s::AbstractString)
    s = isempty(s) ? "X" : String(s)
    s = replace(s, r"[^A-Za-z0-9._]" => ".")
    if occursin(r"^([0-9_]|\.[0-9])", s) || !occursin(r"^[A-Za-z.]", s)
        s = "X" * s
    end
    s in _RRESERVED && (s *= ".")
    s
end
# make.names(x, unique = TRUE)
function _makenames(v)
    out = String[_makename(s) for s in v]
    seen = Dict{String,Int}()
    used = Set(out)
    res = String[]
    taken = Set{String}()
    for s in out
        if s in taken
            n = get(seen, s, 0)
            cand = ""
            while true
                n += 1
                cand = string(s, ".", n)
                (cand in taken || cand in used) || break
            end
            seen[s] = n
            push!(res, cand); push!(taken, cand)
        else
            push!(res, s); push!(taken, s)
        end
    end
    res
end
function _chkvarnames!(vn::AbstractVector{<:AbstractString}, n)
    length(vn) == n || _stopf("Argument 'var.names' must be of length $n.")
    nv = _makenames(vn)
    if any(nv .!= vn)
        _warnr("Argument 'var.names' does not contain syntactically valid variable names.\nVariable names adjusted to: var.names = c(" * join(["'$s'" for s in nv], ",") * ").")
    end
    nv
end

# ------------------------------------------------------------------------------------------------
# argument access

_isnum_el(x) = ismissing(x) || (x isa Real && !(x isa Bool))
function _tofloat(name, v)
    vv = v isa AbstractArray ? v : [v]
    all(_isnum_el, vv) || _stopf("The object/variable specified for the '$name' argument is not numeric.")
    Float64[_m2f(x) for x in vv]
end

"""
Returns `(value, colattrs)`; `value` is `nothing` when not specified. Numeric values become
`Vector{Float64}` (NA payload), others (include, dist, correct) are returned as vectors.
"""
function _getcv(name::AbstractString, val, data; numeric::Bool=true, default=nothing)
    attrs = Dict{String,Any}()
    v = val
    if val isa Symbol
        nm = String(val)
        (data isa HelperFrame && hasname(data, nm)) ||
            _stopf("Cannot find the object/variable ('$nm') specified for the '$name' argument.")
        i = colindex(data, nm)
        v = data.cols[i]; attrs = data.colattrs[i]
        v isa HFactor && (v = Union{Missing,String}[v[j] for j in 1:length(v)])
    elseif val isa EscalcMethods.ECol
        attrs = EscalcMethods.attributes(val)
    end
    v === nothing && (v = default)
    v === nothing && return (nothing, attrs)
    if numeric
        v = _tofloat(name, v)
    else
        v = v isa AbstractArray ? v : [v]
    end
    (v, attrs)
end

_hlen(x) = x === nothing ? 0 : length(x)
function _hequal_length(args...)
    ks = [_hlen(a) for a in args]
    all(==(0), ks) && return true
    ks = filter(>(0), ks)
    length(unique(ks)) == 1
end
_maxlength(args...) = maximum(_hlen(a) for a in args)
_hexpand1(x, k) = length(x) == 1 ? fill(x[1], k) : x

# .chksubset(x, k, stoponk0=FALSE)
function _hchksubset(x, k; stoponk0::Bool=false, argname="include")
    x === nothing && return nothing
    length(x) == 0 && _stopf("Argument '$argname' is of length 0.")
    any(v -> v isa AbstractString, x) && _stopf("Argument '$argname' is not a logical or numeric vector.")
    local out
    if all(v -> ismissing(v) || v isa Bool, x)
        length(x) != k && _stopf("Length of the '$argname' argument ($(length(x))) is not of length k = $k.")
        out = Bool[ismissing(v) ? false : v for v in x]
    else
        xs = Int[]
        for v in x
            (ismissing(v) || (v isa Real && isnan(v))) && continue
            iv = Int(round(Float64(v), RoundNearestTiesAway)); iv == 0 && continue
            push!(xs, iv)
        end
        (any(>(0), xs) && any(<(0), xs)) && _stopf("Cannot mix positive and negative values in '$argname' argument.")
        if all(>(0), xs)
            any(>(k), xs) && _stopf("Argument '$argname' includes values larger than k = $k.")
            out = Bool[i in xs for i in 1:k]
        else
            any(<(-k), xs) && _stopf("Argument '$argname' includes values larger than k = $k.")
            out = Bool[!(i in abs.(xs)) for i in 1:k]
        end
    end
    stoponk0 && !any(out) && _stopf("Stopped because k = 0 after subsetting.")
    out
end

function _workframe(data)
    if data === nothing
        return (nothing, false)
    end
    data isa HelperFrame || (data = _to_frame(data))
    (copy(data), true)
end

# variable names from escalc attributes (conv.delta, conv.wald, ...)
function _yivinames(x, var_names)
    if var_names === nothing
        if x !== nothing && "escalc" in x.cls
            yn = get(x.attrs, "yi.names", nothing)
            if yn !== nothing
                yin = String(first(yn))
            else
                hasname(x, "yi") || _stopf("Cannot determine the name of the 'yi' variable.")
                yin = "yi"
            end
            vn = get(x.attrs, "vi.names", nothing)
            if vn !== nothing
                vin = String(first(vn))
            else
                hasname(x, "vi") || _stopf("Cannot determine the name of the 'vi' variable.")
                vin = "vi"
            end
            return (yin, vin)
        end
        return ("yi", "vi")
    end
    vn = _chkvarnames!(collect(String.(var_names)), 2)
    (vn[1], vn[2])
end

# x[[name]] as Float64 (NA payload) or nothing
function _colf(x::HelperFrame, nm)
    i = colindex(x, nm)
    i === nothing ? nothing : _tofloat(nm, x.cols[i])
end
_repna(x, y) = Float64[isnan(a) ? b : a for (a, b) in zip(x, y)]
function _replmiss_f(x, y)
    length(y) == 0 && return x
    y = _hexpand1(y, _hlen(x))
    x === nothing && (x = fill(NA_REAL, length(y)))
    length(x) != length(y) && _stopf("Length of 'x' and 'y' are not the same.")
    _repna(x, y)
end

# data[[nm]] <- value for the replace modes; keeps column attributes except for "complete"
function _put!(x::HelperFrame, nm, newvals::AbstractVector{Float64}, mode, valsAll=newvals)
    i = colindex(x, nm)
    if mode == "ifna"
        old = i === nothing ? nothing : _tofloat(nm, x.cols[i])
        res = _replmiss_f(old, newvals)
        setcol!(x, nm, _vf2m(res); attrs=i === nothing ? nothing : x.colattrs[i])
    elseif mode == "all"
        old = i === nothing ? nothing : _tofloat(nm, x.cols[i])
        keep = findall(!isnan, newvals)
        if old === nothing
            n = isempty(keep) ? 0 : maximum(keep)
            hnrow(x) != n && _stopf("replacement has $n rows, data has $(hnrow(x))")
            old = fill(NA_REAL, n)
        end
        res = copy(old)
        for j in keep
            res[j] = newvals[j]
        end
        setcol!(x, nm, _vf2m(res); attrs=i === nothing ? nothing : x.colattrs[i])
    else
        setcol!(x, nm, _vf2m(newvals); attrs=Dict{String,Any}())
    end
end

# ------------------------------------------------------------------------------------------------
# escalc(measure=<measure>, data=x, yi=x[[yn]], vi=x[[vn]], var.names=c(yn,vn)) for yi/vi supplied

const _ESC_DIGITS = NamedVec(["est", "se", "test", "pval", "ci", "var", "sevar", "fit", "het"], fill(4.0, 9))

function _escalc_gen(x::HelperFrame, yn, vn, measure)
    yi = _tofloat("yi", x.cols[colindex(x, yn)])
    vi = _tofloat("vi", x.cols[colindex(x, vn)])
    isinf_ = [isinf(a) || isinf(b) for (a, b) in zip(yi, vi)]
    if any(isinf_)
        _warnr("Some 'yi' and/or 'vi' values equal to +-Inf. Recoded to NAs.")
        yi[isinf_] .= NA_REAL; vi[isinf_] .= NA_REAL
    end
    isnn = [_isnan_r(a) || _isnan_r(b) for (a, b) in zip(yi, vi)]
    if any(isnn)
        yi[isnn] .= NA_REAL; vi[isnn] .= NA_REAL
    end
    for i in eachindex(vi)
        vi[i] < 0 && (vi[i] = NA_REAL)
    end
    out = copy(x)
    iy = colindex(out, yn); iv = colindex(out, vn)
    out.cols[iy] = _vf2m(yi); out.cols[iv] = _vf2m(vi)
    out.colattrs[iy] = copy(out.colattrs[iy]); out.colattrs[iy]["measure"] = measure
    out.attrs = Dict{String,Any}("digits" => deepcopy(_ESC_DIGITS))
    old_yn = get(x.attrs, "yi.names", String[]); old_vn = get(x.attrs, "vi.names", String[])
    yns = unique(vcat([yn], collect(String.(old_yn)))); vns = unique(vcat([vn], collect(String.(old_vn))))
    out.attrs["yi.names"] = filter(in(out.names), yns)
    out.attrs["vi.names"] = filter(in(out.names), vns)
    out.cls = ["escalc", "data.frame"]
    out
end

function _subcols(x::HelperFrame, nms)
    idx = [colindex(x, n) for n in nms]
    out = HelperFrame(nms, [x.cols[i] for i in idx]; rownames=x.rownames, attrs=x.attrs, cls=x.cls)
    out.colattrs = [x.colattrs[i] for i in idx]
    out
end

function _newframe(k, names)
    HelperFrame(names, [Union{Missing,Float64}[missing for _ in 1:k] for _ in names])
end

# ------------------------------------------------------------------------------------------------
# conv.wald

"""
    conv_wald(; out, ci_lb, ci_ub, zval, pval, n, data, include, level=95, transf=false, check=true,
              var_names, append=true, replace="ifna", kwargs...)

R `conv.wald()`. `transf` is `false` or a Julia function applied elementwise.
"""
function conv_wald(; out=nothing, ci_lb=nothing, ci_ub=nothing, zval=nothing, pval=nothing, n=nothing,
                   data=nothing, include=nothing, level=95, transf=false, check::Bool=true,
                   var_names=nothing, append::Bool=true, replace="ifna", kwargs...)
    (out === nothing && ci_lb === nothing && ci_ub === nothing && zval === nothing && pval === nothing) &&
        _stopf("Must specify at least some of these arguments: 'out', 'ci.lb', 'ci.ub', 'zval', 'pval'.")
    replace = _replarg(replace)
    _chkdots(kwargs, [:cifac])
    cifac = get(kwargs, :cifac, 0.1)
    x, has_data = _workframe(data)
    yin, vin = _yivinames(x, var_names)

    outv, outattrs = _getcv("out", out, x); lb, _ = _getcv("ci.lb", ci_lb, x); ub, _ = _getcv("ci.ub", ci_ub, x)
    zv, _ = _getcv("zval", zval, x); pv, _ = _getcv("pval", pval, x); nn, _ = _getcv("n", n, x)
    lev, _ = _getcv("level", level, x; default=95)
    inc, _ = _getcv("include", include, x; numeric=false)
    _hequal_length(outv, lb, ub, zv, pv, nn) || _stopf("Supplied data vectors are not all of the same length.")
    k = _maxlength(outv, lb, ub, zv, pv, nn)
    na() = fill(NA_REAL, k)
    outv === nothing && (outv = na()); lb === nothing && (lb = na()); ub === nothing && (ub = na())
    zv === nothing && (zv = na()); pv === nothing && (pv = na()); nn === nothing && (nn = na())
    incl = _hchksubset(inc === nothing ? fill(true, k) : inc, k)
    for v in (outv, lb, ub, zv, pv, nn)
        v[.!incl] .= NA_REAL
    end
    (any(p -> p < 0, pv) || any(p -> p > 1, pv)) && _stopf("One or more p-values are < 0 or > 1.")
    lev = Float64.(_hexpand1(lev, k))
    length(lev) != k && _stopf("Length of the 'level' argument ($(length(lev))) does not correspond to the size of the dataset ($k).")
    (any(>(100), lev) || any(<(0), lev)) && _stopf("Argument 'level' must be between 0 and 100.")
    lv = [l == 0 ? 1.0 : l >= 1 ? (100 - l) / 100 : l > 0.5 ? 1 - l : l for l in lev]
    crit = [_hqnorm_upper(l / 2) for l in lv]
    if transf isa Function
        outv = Float64[_apply_transf(transf, v) for v in outv]
        lb = Float64[_apply_transf(transf, v) for v in lb]
        ub = Float64[_apply_transf(transf, v) for v in ub]
    end
    if !has_data
        x = _newframe(k, [yin, vin])
    end
    _put!(x, yin, outv, replace)
    # R: x[[yi.name]] <- out takes the attributes of 'out' (measure, slab, ni), which sapply(out, transf) drops
    replace == "complete" && !(transf isa Function) && (x.colattrs[colindex(x, yin)] = deepcopy(outattrs))
    # ni attribute
    ia = colattr(x, yin)
    if haskey(ia, "ni")
        ia = copy(ia); ia["ni"] = _vf2m(_replmiss_f(_tofloat("ni", ia["ni"]), nn))
        x.colattrs[colindex(x, yin)] = ia
    elseif any(!isnan, nn)
        ia = copy(ia); ia["ni"] = _vf2m(nn)
        x.colattrs[colindex(x, yin)] = ia
    end
    vi = Float64[isnan(lb[i]) ? ((ub[i] - outv[i]) / crit[i])^2 : ((ub[i] - lb[i]) / (2 * crit[i]))^2 for i in 1:k]
    if check
        yxx = _colf(x, yin); vxx = _colf(x, vin)
        diffs = Float64[abs((ub[i] + lb[i]) / 2 - yxx[i]) / (ub[i] - lb[i]) for i in 1:k]
        dl = Union{Missing,Bool}[diffs[i] > cifac for i in 1:k]
        dl = Union{Missing,Bool}[isnan(diffs[i]) ? missing : diffs[i] > cifac for i in 1:k]
        if vxx !== nothing
            for i in 1:k
                !isnan(vxx[i]) && (dl[i] = missing)
            end
        end
        idx = [i for i in 1:k if dl[i] === true]
        if !isempty(idx)
            s = length(idx) > 5 ? join(idx[1:5], ", ") * ", ..." : join(idx, ", ")
            _warnr("The observed outcome does not appear to be halfway between '(ci.lb, ci.ub)' in row(s): " * s)
        end
    end
    zv = _repna(zv, [_hqnorm_upper(p / 2) for p in pv])
    yxx = _colf(x, yin)
    vi = _replmiss_f(vi, Float64[(yxx[i] / zv[i])^2 for i in 1:k])
    _put!(x, vin, vi, replace)
    measure = get(colattr(x, yin), "measure", "GEN")
    x = _escalc_gen(x, yin, vin, measure)
    append || (x = _subcols(x, [yin, vin]))
    x
end

_hqnorm_upper(p::Float64) = isnan(p) ? p : (p <= 0 ? Inf : p >= 1 ? -Inf : -quantile(Normal(), p))

# sapply(x, transf) for a scalar; errors propagate
# (R's math functions return NaN with the warning "NaNs produced" outside their domain, e.g. log(-0.2); Julia's throw a
# DomainError, which is turned into R's result here)
function _apply_transf(f, v::Float64)
    _isnapay(v) && return v
    r = try
        f(v)
    catch e
        e isa DomainError || rethrow()
        @warn "NaNs produced"
        return NaN
    end
    r isa Real ? Float64(r) : (ismissing(r) ? NA_REAL : _stopf("transf returned a non-scalar"))
end

# ------------------------------------------------------------------------------------------------
# conv.delta (with numDeriv::grad, method "Richardson")

"R function with named formals (for anonymous R functions given to conv_delta)."
struct RFun{F} <: Function
    f::F
    formals::Vector{Symbol}      # formals other than the first
end
(r::RFun)(x; kw...) = r.f(x; kw...)

function _transfargs(f)
    f isa RFun && return f.formals
    nms = Symbol[]
    for m in methods(f)
        for s in Base.kwarg_decl(m)
            sstr = String(s)
            endswith(sstr, "...") && continue
            push!(nms, s)
        end
    end
    unique(nms)
end

# numDeriv::grad.default(func, x) for a scalar x, Richardson method
function _numgrad(func, x::Float64; d=1e-4, eps_=1e-4, r=4, v=2)
    zero_tol = sqrt(eps(Float64) / 7e-7)
    h = abs(d * x) + eps_ * (abs(x) < zero_tol)
    a = zeros(r)
    for k in 1:r
        a[k] = (func(x + h) - func(x - h)) / (2 * h)
        h = h / v
    end
    for m in 1:(r - 1)
        a = [(a[i + 1] * 4.0^m - a[i]) / (4.0^m - 1) for i in 1:(length(a) - 1)]
    end
    a[1]
end

# .chkviarg(): warn when the name given for 'vi' sounds like standard errors (R warns once per session)
function _chkviarg(nm)
    xl = lowercase(nm)
    ok = !(startswith(xl, "se") || startswith(xl, "std") || endswith(xl, "se") || endswith(xl, "std"))
    (occursin('^', xl) || occursin('*', xl) || occursin('(', xl)) && (ok = true)
    ok || _warnr("The 'vi' argument should be used to specify sampling variances,\nbut '$nm' sounds like this variable may contain standard\nerrors (maybe use 'sei=$nm' instead?).")
end

"""
    conv_delta(; yi, vi, ni, data, include, transf, var_names, append=true, replace="ifna", kwargs...)

R `conv.delta()`. `transf` is a Julia function `f(x; kw...)` or an `RFun`; arguments in `kwargs`
(and `ni`) are forwarded to `transf` when they are keyword arguments of it. `vi_expr` is the source text
of the `vi` argument (R inspects it to warn when it looks like standard errors, `.chkviarg`).
"""
function conv_delta(; yi=nothing, vi=nothing, ni=nothing, data=nothing, include=nothing, transf=nothing,
                    var_names=nothing, append::Bool=true, replace="ifna", vi_expr=nothing, kwargs...)
    (yi === nothing || vi === nothing) && _stopf("Must specify the 'yi' and 'vi' arguments.")
    transf === nothing && _stopf("Must specify the 'transf' argument.")
    replace = _replarg(replace)
    x, has_data = _workframe(data)
    yin, vin = _yivinames(x, var_names)
    yiv, yiattr = _getcv("yi", yi, x); viv, _ = _getcv("vi", vi, x); niv, _ = _getcv("ni", ni, x)
    inc, _ = _getcv("include", include, x; numeric=false)
    length(yiv) != length(viv) && _stopf("Length of 'yi' and 'vi' are not the same.")
    vi isa Symbol ? _chkviarg(String(vi)) : (vi_expr isa AbstractString && _chkviarg(vi_expr))
    _hequal_length(yiv, viv, niv) || _stopf("Supplied data vectors are not all of the same length.")
    k = length(yiv)
    niv === nothing && (niv = fill(NA_REAL, k))
    incl = _hchksubset(inc === nothing ? fill(true, k) : inc, k)
    yiv[.!incl] .= NA_REAL; viv[.!incl] .= NA_REAL; niv[.!incl] .= NA_REAL
    targs = _transfargs(transf)
    # dots: ni (if specified) and the other extra arguments, in the order given
    dots = Pair{Symbol,Any}[]
    ni !== nothing && push!(dots, :ni => ni)
    for (kk, vv) in kwargs
        push!(dots, kk => vv)
    end
    dots = [p for p in dots if p.first in targs]
    dl = Pair{Symbol,Vector{Float64}}[]
    for (nm, val) in dots
        v, _ = _getcv(String(nm), val, x)
        push!(dl, nm => _hexpand1(v, k))
    end
    for (nm, _) in dl
        any(a -> startswith(a, String(nm)) && length(String(nm)) > 0, ("func", "method", "side")) &&
            _stopf("One or more arguments in ... (partially) match an argument from numDeriv::grad().")
    end
    yit = fill(NA_REAL, k); vit = fill(NA_REAL, k)
    for i in 1:k
        kw = [nm => v[i] for (nm, v) in dl]          # BoundsError if too short, as in R
        yi_i = yiv[i]
        if _isnapay(yi_i)
            continue
        end
        f1 = z -> with_logger(NullLogger()) do
            transf(z; kw...)
        end
        scal(r) = r isa AbstractArray && length(r) == 1 ? r[1] : r
        try
            r = scal(f1(yi_i))
            yit[i] = r isa Real ? Float64(r) : NA_REAL
        catch
            yit[i] = NA_REAL
        end
        try
            g = _numgrad(z -> (r = scal(f1(z)); r isa Real ? Float64(r) : error("non-scalar")), yi_i)
            vit[i] = viv[i] * g^2
        catch
            vit[i] = NA_REAL
        end
    end
    if !has_data
        x = _newframe(k, [yin, vin])
    end
    _put!(x, yin, yit, replace)
    # ni handling
    old_ni = get(yiattr, "ni", nothing)
    niv = _replmiss_f(niv, old_ni === nothing ? NA_REAL * ones(0) : _tofloat("ni", old_ni))
    xa = colattr(x, yin)
    tni = get(xa, "ni", nothing)
    niv = _replmiss_f(niv, tni === nothing ? Float64[] : _tofloat("ni", tni))
    if any(!isnan, niv)
        xa = copy(xa); xa["ni"] = _vf2m(niv); x.colattrs[colindex(x, yin)] = xa
    end
    _put!(x, vin, vit, replace)
    x = _escalc_gen(x, yin, vin, "GEN")
    append || (x = _subcols(x, [yin, vin]))
    x
end

# ------------------------------------------------------------------------------------------------
# conv.2x2

function _rec2x2diag(sens, spec, ppv, ni; round_::Bool=true)
    den = sens * (1 - ppv) + ppv * (1 - spec)
    ai = ni * sens * ppv * (1 - spec) / den
    bi = ni * sens * (1 - ppv) * (1 - spec) / den
    ci = ni * (1 - sens) * ppv * (1 - spec) / den
    di = ni * sens * spec * (1 - ppv) / den
    out = [ai, bi, ci, di]
    round_ && (out = [isnan(v) ? v : round(v) for v in out])
    out
end

function _funconv2x2diag(par, obs, ni; round_::Bool=false)
    par[1] * (1 - par[3]) + par[3] * (1 - par[2]) <= eps(Float64) && return 10.0
    rec = _rec2x2diag(par[1], par[2], par[3], ni; round_=false)
    round_ && (rec = round.(rec))
    ni_rec = sum(rec)
    sens_rec = rec[1] / (rec[1] + rec[3]); spec_rec = rec[4] / (rec[2] + rec[4])
    ppv_rec = rec[1] / (rec[1] + rec[2]); npv_rec = rec[4] / (rec[3] + rec[4])
    (obs[1] - sens_rec)^2 + (obs[2] - spec_rec)^2 + (obs[3] - ppv_rec)^2 + (obs[4] - npv_rec)^2 + (ni - ni_rec)^2
end

function _largestremainder(x, n)
    xfloor = floor.(x)
    remainder = n - sum(xfloor)
    xint = copy(xfloor)
    if !isnan(remainder) && remainder > 0
        frac = x .- xfloor
        idx = sortperm(-frac; alg=MergeSort)         # order(): stable
        for j in 1:Int(remainder)
            xint[idx[j]] += 1
        end
    end
    xint
end

_rnd(x) = isnan(x) ? x : round(x)

"""
    conv_2x2(; ori, ri, x2i, ni, n1i, n2i, sens, spec, ppv, npv, correct=true, drop01=true, data,
             include, var_names=["ai","bi","ci","di"], append=true, replace="ifna", method="optim")

R `conv.2x2()`.
"""
function conv_2x2(; ori=nothing, ri=nothing, x2i=nothing, ni=nothing, n1i=nothing, n2i=nothing,
                  sens=nothing, spec=nothing, ppv=nothing, npv=nothing, correct=true, drop01::Bool=true,
                  data=nothing, include=nothing, var_names=["ai", "bi", "ci", "di"], append::Bool=true,
                  replace="ifna", kwargs...)
    replace = _replarg(replace)
    _chkdots(kwargs, [:method])
    method = haskey(kwargs, :method) ? _matcharg(kwargs[:method], ["simple", "optim", "search"]) : "optim"
    x, has_data = _workframe(data)
    var_names = _chkvarnames!(collect(String.(var_names)), 4)
    g(nm, v) = _getcv(nm, v, x)[1]
    oriv = g("ori", ori); riv = g("ri", ri); x2iv = g("x2i", x2i); sensv = g("sens", sens)
    specv = g("spec", spec); ppvv = g("ppv", ppv); npvv = g("npv", npv); niv = g("ni", ni)
    n1iv = g("n1i", n1i); n2iv = g("n2i", n2i)
    corr, _ = _getcv("correct", correct, x; numeric=false, default=true)
    inc, _ = _getcv("include", include, x; numeric=false)
    _hequal_length(oriv, riv, x2iv, sensv, specv, ppvv, npvv, niv, n1iv, n2iv) ||
        _stopf("Supplied data vectors are not all of the same length.")
    k = _maxlength(oriv, riv, x2iv, sensv, specv, ppvv, npvv, niv, n1iv, n2iv)
    na() = fill(NA_REAL, k)
    oriv === nothing && (oriv = na()); riv === nothing && (riv = na()); x2iv === nothing && (x2iv = na())
    sensv === nothing && (sensv = na()); specv === nothing && (specv = na()); ppvv === nothing && (ppvv = na())
    npvv === nothing && (npvv = na()); niv === nothing && (niv = na()); n1iv === nothing && (n1iv = na())
    n2iv === nothing && (n2iv = na())
    corr = _hexpand1(corr, k)
    length(corr) != k && _stopf("Length of the 'correct' argument ($(length(corr))) does not match the length of the data ($k).")
    corrb = Bool[ismissing(c) ? true : (c isa Bool ? c : c != 0) for c in corr]
    incl = _hchksubset(inc === nothing ? fill(true, k) : inc, k)
    for v in (oriv, riv, x2iv, sensv, specv, ppvv, npvv, niv, n1iv, n2iv)
        v[.!incl] .= NA_REAL
    end
    niv = _rnd.(niv); n1iv = _rnd.(n1iv); n2iv = _rnd.(n2iv)
    (any(<(0), niv) || any(<(0), n1iv) || any(<(0), n2iv)) && _stopf("One or more sample sizes or marginal counts are negative.")
    (any(i -> n1iv[i] > niv[i], 1:k) || any(i -> n2iv[i] > niv[i], 1:k)) && _stopf("One or more marginal counts are larger than the sample sizes.")
    any(r -> abs(r) > 1, riv) && _stopf("One or more phi coefficients are > 1 or < -1.")
    any(s -> s < 0 || s > 1, sensv) && _stopf("One or more sensitivity values are < 0 or > 1.")
    any(s -> s < 0 || s > 1, specv) && _stopf("One or more specificity values are < 0 or > 1.")
    any(s -> s < 0 || s > 1, ppvv) && _stopf("One or more positive predictive values are < 0 or > 1.")
    any(s -> s < 0 || s > 1, npvv) && _stopf("One or more negative predictive values are < 0 or > 1.")
    p1i = n1iv ./ niv; p2i = n2iv ./ niv
    p11i = na(); ai = na(); bi = na(); ci = na(); di = na()
    for i in 1:k
        isnan(niv[i]) && continue
        if count(!isnan, (sensv[i], specv[i], ppvv[i], npvv[i])) >= 3
            if drop01 && (sensv[i] == 0 || sensv[i] == 1 || specv[i] == 0 || specv[i] == 1 ||
                          ppvv[i] == 0 || ppvv[i] == 1 || npvv[i] == 0 || npvv[i] == 1)
                continue
            end
            if isnan(sensv[i])
                sensv[i] = (1 - specv[i]) * ppvv[i] * npvv[i] / ((1 - specv[i]) * ppvv[i] * npvv[i] + specv[i] * (1 - ppvv[i]) * (1 - npvv[i]))
            end
            if isnan(specv[i])
                specv[i] = (1 - sensv[i]) * ppvv[i] * npvv[i] / ((1 - sensv[i]) * ppvv[i] * npvv[i] + sensv[i] * (1 - ppvv[i]) * (1 - npvv[i]))
            end
            if isnan(ppvv[i])
                ppvv[i] = sensv[i] * specv[i] * (1 - npvv[i]) / (sensv[i] * specv[i] * (1 - npvv[i]) + (1 - sensv[i]) * (1 - specv[i]) * npvv[i])
            end
            if isnan(npvv[i])
                npvv[i] = sensv[i] * specv[i] * (1 - ppvv[i]) / (sensv[i] * specv[i] * (1 - ppvv[i]) + (1 - sensv[i]) * (1 - specv[i]) * ppvv[i])
            end
            sensv[i] * (1 - ppvv[i]) + ppvv[i] * (1 - specv[i]) == 0 && continue
            local tmp::Vector{Float64}
            if method == "simple"
                tmp = _rec2x2diag(sensv[i], specv[i], ppvv[i], niv[i]; round_=false)
            elseif method == "optim"
                obs = [sensv[i], specv[i], ppvv[i], npvv[i]]
                start = [sensv[i], specv[i], ppvv[i]]
                try
                    res = _sel_optim_bfgs(p -> _funconv2x2diag(p, obs, niv[i]), start)
                    tmp = _rec2x2diag(res.par[1], res.par[2], res.par[3], niv[i]; round_=false)
                catch
                    tmp = fill(NA_REAL, 4)
                end
            else
                obs = [sensv[i], specv[i], ppvv[i], npvv[i]]
                si = _plot_seq(max(0, sensv[i] - 0.005), min(1, sensv[i] + 0.005), 21)      # R: seq(..., length = 21)
                pi_ = _plot_seq(max(0, specv[i] - 0.005), min(1, specv[i] + 0.005), 21)
                vi_ = _plot_seq(max(0, ppvv[i] - 0.005), min(1, ppvv[i] + 0.005), 21)
                loss = fill(NaN, 21, 21, 21)
                for i1 in 1:21, i2 in 1:21, i3 in 1:21
                    loss[i1, i2, i3] = _funconv2x2diag([si[i1], pi_[i2], vi_[i3]], obs, niv[i])
                end
                mn = minimum(filter(!isnan, loss))
                hit = findfirst(==(mn), loss)            # column-major first hit, as which(arr.ind=TRUE)[1, ]
                tmp = _rec2x2diag(si[hit[1]], pi_[hit[2]], vi_[hit[3]], niv[i]; round_=false)
            end
            tmp = _largestremainder(tmp, niv[i])
            ai[i], bi[i], ci[i], di[i] = tmp
        else
            (isnan(n1iv[i]) || isnan(n2iv[i])) && continue
            if !isnan(oriv[i])
                if oriv[i] == 1
                    p11i[i] = n1iv[i] * n2iv[i] / niv[i]^2
                else
                    p1d = p1i[i]; p2d = 1 - p1i[i]; pd1 = p2i[i]
                    xx = oriv[i] * (p1d + pd1) + p2d - pd1
                    yy = _tsqrt(xx^2 - 4 * p1d * pd1 * oriv[i] * (oriv[i] - 1))
                    p11i[i] = (xx - yy) / (2 * (oriv[i] - 1))
                end
            end
            if isnan(riv[i]) && !isnan(x2iv[i])
                if corrb[i]
                    riv[i] = sign(x2iv[i]) * (sqrt(abs(x2iv[i]) / niv[i]) + niv[i] / (2 * sqrt(n1iv[i] * (niv[i] - n1iv[i]) * n2iv[i] * (niv[i] - n2iv[i]))))
                else
                    riv[i] = sign(x2iv[i]) * sqrt(abs(x2iv[i]) / niv[i])
                end
            end
            if isnan(p11i[i]) && !isnan(riv[i])
                p11i[i] = p1i[i] * p2i[i] + riv[i] * sqrt(p1i[i] * (1 - p1i[i]) * p2i[i] * (1 - p2i[i]))
            end
            ai[i] = _rnd(niv[i] * p11i[i])
            bi[i] = n1iv[i] - ai[i]
            ci[i] = n2iv[i] - ai[i]
            di[i] = niv[i] - ai[i] - bi[i] - ci[i]
        end
    end
    hasneg = Bool[ai[i] < 0 || bi[i] < 0 || ci[i] < 0 || di[i] < 0 for i in 1:k]
    if any(hasneg)
        _warnr("There are negative cell frequencies in table" * (count(hasneg) > 1 ? "s " : " ") * join(findall(hasneg), ",") * ".")
        for v in (ai, bi, ci, di)
            v[hasneg] .= NA_REAL
        end
    end
    vals = (ai, bi, ci, di)
    if has_data && append
        for (j, nm) in enumerate(var_names)
            v = vals[j]
            if hasname(x, nm)
                if j == 3 && replace == "complete"
                    vv = v[.!isnan.(v)]
                    length(vv) != hnrow(x) && _stopf("replacement has $(length(vv)) rows, data has $(hnrow(x))")
                    _put!(x, nm, vv, "complete")
                else
                    _put!(x, nm, v, replace)
                end
            else
                setcol!(x, nm, _vf2m(v))
            end
        end
        return x
    else
        return HelperFrame(var_names, [_vf2m(v) for v in vals])
    end
end

# ------------------------------------------------------------------------------------------------
# conv.fivenum

function _method_opts(m, opts)
    i = findfirst(o -> startswith(o, m), opts)
    i === nothing ? nothing : opts[i]
end

_qn(p) = isnan(p) ? p : quantile(Normal(), p)
_walter_f(n) = begin
    f(x) = (a = cdf(Normal(), x); 1 - (1 - a)^n - a^n)
    first(_qagi(f))
end

"""
    conv_fivenum(; min, q1, median, q3, max, n, data, include, method="default", dist="norm",
                 transf=true, test=true, var_names=["mean","sd"], append=true, replace="ifna", kwargs...)

R `conv.fivenum()`. The method "blue" is a translation of the R package metaBLUE 1.0.0 (conv_blue.jl). The methods "qe", "bc" and "mln"
are translations of the R package estmeansd 1.0.1 and are in the optional add-on package MetaforEstmeansd
(addons/MetaforEstmeansd, GPL-3.0-or-later); without it they stop with a message that says how to add it. "bc" and "mln" draw random numbers with this package's copy of R's generator:
`seed = s` gives R's `conv.fivenum(..., seed = s)` result; without it the result is not reproducible, as in R.
For "qe", the beta fit and the Weibull starting value use stand-ins (COMPATIBILITY.md). With `verbose = true` the
messages and warnings of estmeansd are not shown (R shows them).
"""
function conv_fivenum(; min=nothing, q1=nothing, median=nothing, q3=nothing, max=nothing, n=nothing,
                      data=nothing, include=nothing, method="default", dist="norm", transf::Bool=true,
                      test::Bool=true, var_names=["mean", "sd"], append::Bool=true, replace="ifna", kwargs...)
    (min === nothing && q1 === nothing && median === nothing && q3 === nothing && max === nothing) &&
        _stopf("Must specify at least some of these arguments: 'min', 'q1', 'median', 'q3', 'max'.")
    replace = _replarg(replace)
    _chkdots(kwargs, [:verbose, :seed])
    haskey(kwargs, :seed) && kwargs[:seed] !== nothing && RRngCore.set_seed(Int(kwargs[:seed]))   # R: set.seed(ddd$seed)
    testarg = test
    x, has_data = _workframe(data)
    var_names = _chkvarnames!(collect(String.(var_names)), 2)
    g(nm, v) = _getcv(nm, v, x)[1]
    mn = g("min", min); q1v = g("q1", q1); md = g("median", median); q3v = g("q3", q3); mx = g("max", max)
    nv = g("n", n)
    inc, _ = _getcv("include", include, x; numeric=false)
    dst, _ = _getcv("dist", dist, x; numeric=false, default="norm")
    _hequal_length(mn, q1v, md, q3v, mx, nv) || _stopf("Supplied data vectors are not all of the same length.")
    k = _maxlength(mn, q1v, md, q3v, mx, nv)
    na() = fill(NA_REAL, k)
    mn === nothing && (mn = na()); q1v === nothing && (q1v = na()); md === nothing && (md = na())
    q3v === nothing && (q3v = na()); mx === nothing && (mx = na()); nv === nothing && (nv = na())
    dst = _hexpand1(dst, k)
    length(dst) != k && _stopf("Length of the 'dist' argument ($(length(dst))) does not match the length of the data ($k).")
    dists_in = String[]
    for d in dst
        (ismissing(d) || !(d isa AbstractString)) && _stopf("Unknown 'dist' value specified (should either be 'norm' or 'lnorm').")
        # pmatch(): exact match first, then unique partial match
        r = d == "norm" ? "norm" : d == "lnorm" ? "lnorm" :
            (!isempty(d) && startswith("norm", d) && !startswith("lnorm", d)) ? "norm" :
            (!isempty(d) && startswith("lnorm", d) && !startswith("norm", d)) ? "lnorm" : nothing
        r === nothing && _stopf("Unknown 'dist' value specified (should either be 'norm' or 'lnorm').")
        push!(dists_in, r)
    end
    dst = dists_in
    incl = _hchksubset(inc === nothing ? fill(true, k) : inc, k)
    for i in 1:k
        nv[i] < 5 && (incl[i] = false)
    end
    for v in (mn, q1v, md, q3v, mx, nv)
        v[.!incl] .= NA_REAL
    end
    case1 = Bool[!isnan(mn[i]) && isnan(q1v[i]) && isnan(q3v[i]) && !isnan(mx[i]) for i in 1:k]
    case2 = Bool[isnan(mn[i]) && !isnan(q1v[i]) && !isnan(q3v[i]) && isnan(mx[i]) for i in 1:k]
    case3 = Bool[!isnan(mn[i]) && !isnan(q1v[i]) && !isnan(q3v[i]) && !isnan(mx[i]) for i in 1:k]
    # method
    method = method isa AbstractString ? [lowercase(method)] : lowercase.(String.(method))
    method = length(method) == 1 ? [method[1], method[1]] : method
    m1o = ["default", "luo/wan/shi", "qe", "bc", "mln", "blue", "hozo2005", "wan2014", "bland2015", "luo2016", "walter2007"]
    m2o = ["default", "luo/wan/shi", "qe", "bc", "mln", "blue", "hozo2005", "wan2014", "bland2015", "shi2020", "walter2007"]
    m1 = _method_opts(method[1], m1o); m1 === nothing && _stopf("Unknown 'method' specified.")
    m2 = _method_opts(method[2], m2o); m2 === nothing && _stopf("Unknown 'method' specified.")
    m1 == "default" && (m1 = "luo/wan/shi"); m2 == "default" && (m2 = "luo/wan/shi")
    if any(==("lnorm"), dst)
        if !(m1 == "luo/wan/shi" && m2 == "luo/wan/shi")
            m1 = m2 = "luo/wan/shi"
            _warnr("Switching to method='luo/wan/shi' (since dist='lnorm' for one or more studies).")
        end
    end
    em_fun = nothing
    if m1 in ("qe", "bc", "mln")
        m1 != m2 && _stopf("Must use the same 'method' for estimating means and SDs.")
        em_fun = _estmeansd_impl(m1)    # stops with a message when the add-on MetaforEstmeansd is not loaded
        test = false
    end
    m1 == "blue" && m1 != m2 && _stopf("Must use the same 'method' for estimating means and SDs.")
    # R: a second method of "qe"/"bc"/"mln"/"blue" with another first method reads `tmp`, which does not exist, when a
    # row reaches the SD step
    m2bad = m2 in ("qe", "bc", "mln", "blue") && m1 != m2
    means = na(); sds = na(); tval = na(); crit = na()
    sig = Vector{Union{Missing,Bool}}(missing, k)
    dists = Union{Missing,String}["norm" for _ in 1:k]
    # estmeansd / metaBLUE result of row i (R's `tmp`; an estmeansd error is R's try-error: NA mean and SD)
    function _ext(i, mnv, q1x, mdv, q3x, mxv)
        nan = NaN
        a = (mnv, q1x, mdv, q3x, mxv)
        if m1 == "blue"
            sc = !isnan(q1x) && !isnan(mnv) ? "S3" : isnan(q1x) ? "S1" : "S2"
            mu, sg = _mb_blue_s(filter(!isnan, collect(a)), nv[i], sc)
            return (mu, sg, missing, true)
        end
        r = try
            Base.invokelatest(em_fun, a..., nv[i])
        catch e
            e isa InterruptException && rethrow()
            nothing
        end
        r === nothing && return (nan, nan, missing, false)
        return (r.est_mean, r.est_sd, m1 == "qe" ? r.selected_dist : "norm", true)
    end
    for i in 1:k
        if m1 in ("bc", "mln") && any(v -> !isnan(v) && v <= 0, (mn[i], q1v[i], md[i], q3v[i], mx[i]))
            _stopf("Cannot use method with non-positive values (found in row $i).")
        end
        # R: with "qe" and a negative value the skewness test is applied (if test=TRUE); reset at the end of the row,
        # which a skipped row (next) does not reach
        if m1 == "qe" && any(v -> !isnan(v) && v < 0, (mn[i], q1v[i], md[i], q3v[i], mx[i])) && testarg
            test = true
        end
        iunsorted = false
        vals = filter(!isnan, [mn[i], q1v[i], md[i], q3v[i], mx[i]])
        for j in 1:(length(vals) - 1)
            vals[j] > vals[j + 1] && (iunsorted = true)
        end
        iunsorted && _stopf("Found 'min <= q1 <= median <= q3 <= max' not true in row $i.")
        if dst[i] == "lnorm"
            (mn[i] <= 0 || q1v[i] <= 0 || md[i] <= 0 || q3v[i] <= 0 || mx[i] <= 0) &&
                _stopf("Cannot assume a log-normal distribution with non-positive values (found in row $i).")
            mn[i] = log(mn[i]); q1v[i] = log(q1v[i]); md[i] = log(md[i]); q3v[i] = log(q3v[i]); mx[i] = log(mx[i])
            dists[i] = "lnorm"
        end
        ni_ = nv[i]
        local xi, eta, weight
        if case1[i]
            tval[i] = abs((mn[i] + mx[i] - 2 * md[i]) / (mx[i] - mn[i]))
            crit[i] = 1 / log(ni_ + 9) + 2.5 / (ni_ + 1); isnan(ni_) && (crit[i] = NA_REAL)   # libm does not keep the NA payload
            sig[i] = tval[i] >= crit[i]
            if test && sig[i] === true
                continue
            end
            if m1 in ("luo/wan/shi", "luo2016")
                w = 4 / (4 + ni_^0.75)
                means[i] = w * (mn[i] + mx[i]) / 2 + (1 - w) * md[i]
            end
            if m1 == "hozo2005"
                means[i] = isnan(ni_) ? NA_REAL : ni_ <= 25 ? (mn[i] + 2 * md[i] + mx[i]) / 4 : md[i]
            end
            m1 == "wan2014" && (means[i] = (mn[i] + 2 * md[i] + mx[i]) / 4)
            m1 == "walter2007" && (means[i] = md[i])
            if m1 in ("qe", "bc", "mln", "blue")
                em, es, ed, eok = _ext(i, mn[i], NaN, md[i], NaN, mx[i])
                means[i] = em; sds[i] = es
                m1 == "qe" && (dists[i] = ed)
            end
            m2bad && _stopf("object 'tmp' not found")
            if m2 in ("luo/wan/shi", "wan2014")
                xi = 2 * _qn((ni_ - 0.375) / (ni_ + 0.25))
                z1 = dst[i] == "norm" ? 1.0 : 1.01 + 0.25 / log(ni_)^2
                sds[i] = (mx[i] - mn[i]) / xi * (1 / sqrt(z1))
            end
            if m2 == "hozo2005"
                if isnan(ni_)
                    sds[i] = NA_REAL
                elseif ni_ <= 15
                    sds[i] = 1 / sqrt(12) * sqrt((mn[i] - 2 * md[i] + mx[i])^2 / 4 + (mx[i] - mn[i])^2)
                elseif ni_ <= 70
                    sds[i] = (mx[i] - mn[i]) / 4
                else
                    sds[i] = (mx[i] - mn[i]) / 6
                end
            end
            if m2 == "walter2007"
                f = try
                    _walter_f(ni_)
                catch
                    nothing
                end
                f === nothing && continue
                sds[i] = (mx[i] - mn[i]) / f
            end
            if dst[i] == "lnorm" && transf
                s41 = ((mx[i] - mn[i]) / xi)^4 / (1 + 2.23 / log(ni_)^2)
                phi1 = 1 + 0.565 * sds[i]^2 / ni_ + 0.37 * s41 / ni_
                btmean = exp(means[i] + sds[i]^2 / 2) * (1 / phi1)
                phi11 = 1 + 2.26 * sds[i]^2 / ni_ + 5.92 * s41 / ni_
                phi12 = 1 + 2.26 * sds[i]^2 / ni_ + 1.48 * s41 / ni_
                btsd = _tsqrt(exp(2 * means[i] + 2 * sds[i]^2) * (1 / phi11) - exp(2 * means[i] + sds[i]^2) * (1 / phi12))
                means[i] = btmean; sds[i] = btsd
            end
        end
        if case2[i]
            tval[i] = abs((q1v[i] + q3v[i] - 2 * md[i]) / (q3v[i] - q1v[i]))
            crit[i] = 2.65 / sqrt(ni_) - 6 / ni_^2; isnan(ni_) && (crit[i] = NA_REAL)   # libm does not keep the NA payload
            sig[i] = tval[i] >= crit[i]
            if test && sig[i] === true
                continue
            end
            if m1 in ("luo/wan/shi", "luo2016")
                w = 0.7 + 0.39 / ni_
                means[i] = w * (q1v[i] + q3v[i]) / 2 + (1 - w) * md[i]
            end
            m1 == "wan2014" && (means[i] = (q1v[i] + md[i] + q3v[i]) / 3)
            if m1 in ("qe", "bc", "mln", "blue")
                em, es, ed, eok = _ext(i, NaN, q1v[i], md[i], q3v[i], NaN)
                means[i] = em; sds[i] = es
                m1 == "qe" && (dists[i] = ed)
            end
            m2bad && _stopf("object 'tmp' not found")
            if m2 in ("luo/wan/shi", "wan2014")
                eta = 2 * _qn((0.75 * ni_ - 0.125) / (ni_ + 0.25))
                z2 = dst[i] == "norm" ? 1.0 : 1 + 1.58 / ni_
                sds[i] = (q3v[i] - q1v[i]) / eta * (1 / sqrt(z2))
            end
            if dst[i] == "lnorm" && transf
                s42 = ((q3v[i] - q1v[i]) / eta)^4 / (1 + 19.2 / ni_^1.2)
                phi2 = 1 + 0.57 * sds[i]^2 / ni_ + 0.75 * s42 / ni_
                btmean = exp(means[i] + sds[i]^2 / 2) * (1 / phi2)
                phi21 = 1 + 2.28 * sds[i]^2 / ni_ + 12 * s42 / ni_
                phi22 = 1 + 2.28 * sds[i]^2 / ni_ + 3 * s42 / ni_
                btsd = _tsqrt(exp(2 * means[i] + 2 * sds[i]^2) * (1 / phi21) - exp(2 * means[i] + sds[i]^2) * (1 / phi22))
                means[i] = btmean; sds[i] = btsd
            end
        end
        if case3[i]
            a = 2.65 * log(0.6 * ni_) / sqrt(ni_) * abs((mn[i] + mx[i] - 2 * md[i]) / (mx[i] - mn[i]))
            b = abs((q1v[i] + q3v[i] - 2 * md[i]) / (q3v[i] - q1v[i]))
            tval[i] = (isnan(a) || isnan(b)) ? (isnan(a) ? a : b) : Base.max(a, b)
            crit[i] = 3 / sqrt(ni_) - 40 / ni_^3; isnan(ni_) && (crit[i] = NA_REAL)   # libm does not keep the NA payload
            sig[i] = tval[i] >= crit[i]
            if test && sig[i] === true
                continue
            end
            if m1 in ("luo/wan/shi", "luo2016")
                w1 = 2.2 / (2.2 + ni_^0.75)
                w2 = 0.7 - 0.72 / ni_^0.55
                means[i] = w1 * (mn[i] + mx[i]) / 2 + w2 * (q1v[i] + q3v[i]) / 2 + (1 - w1 - w2) * md[i]
            end
            m1 in ("wan2014", "bland2015") && (means[i] = (mn[i] + 2 * q1v[i] + 2 * md[i] + 2 * q3v[i] + mx[i]) / 8)
            if m1 in ("qe", "bc", "mln", "blue")
                em, es, ed, eok = _ext(i, mn[i], q1v[i], md[i], q3v[i], mx[i])
                means[i] = em; sds[i] = es
                m1 == "qe" && (dists[i] = ed)
            end
            m2bad && _stopf("object 'tmp' not found")
            if m2 in ("luo/wan/shi", "shi2020", "wan2014")
                xi = 2 * _qn((ni_ - 0.375) / (ni_ + 0.25))
                eta = 2 * _qn((0.75 * ni_ - 0.125) / (ni_ + 0.25))
            end
            if m2 in ("luo/wan/shi", "shi2020")
                weight = 1 / (1 + 0.07 * ni_^0.6)
                z3 = dst[i] == "norm" ? 1.0 : 1 + 0.28 / log(ni_)^2
                sds[i] = (weight * (mx[i] - mn[i]) / xi + (1 - weight) * (q3v[i] - q1v[i]) / eta) * (1 / sqrt(z3))
            end
            m2 == "wan2014" && (sds[i] = 1 / 2 * ((mx[i] - mn[i]) / xi + (q3v[i] - q1v[i]) / eta))
            if m2 == "bland2015"
                sds[i] = _tsqrt((mn[i]^2 + 2 * q1v[i]^2 + 2 * md[i]^2 + 2 * q3v[i]^2 + mx[i]^2) / 16 +
                                (mn[i] * q1v[i] + q1v[i] * md[i] + md[i] * q3v[i] + q3v[i] * mx[i]) / 8 -
                                (mn[i] + 2 * q1v[i] + 2 * md[i] + 2 * q3v[i] + mx[i])^2 / 64)
            end
            if dst[i] == "lnorm" && transf
                s43 = (weight * (mx[i] - mn[i]) / xi + (1 - weight) * (q3v[i] - q1v[i]) / eta)^4 / (1 + 3.93 / ni_)
                phi3 = 1 + 0.405 * sds[i]^2 / ni_ + 0.315 * s43 / ni_
                btmean = exp(means[i] + sds[i]^2 / 2) * (1 / phi3)
                phi31 = 1 + 1.62 * sds[i]^2 / ni_ + 5.04 * s43 / ni_
                phi32 = 1 + 1.62 * sds[i]^2 / ni_ + 1.26 * s43 / ni_
                btsd = _tsqrt(exp(2 * means[i] + 2 * sds[i]^2) * (1 / phi31) - exp(2 * means[i] + sds[i]^2) * (1 / phi32))
                means[i] = btmean; sds[i] = btsd
            end
        end
        m1 == "qe" && (test = false)      # R: reset at the end of the row ([a])
    end
    # assemble
    local out::HelperFrame
    if has_data && append
        out = x
        for (j, (nm, vals)) in enumerate(zip(var_names, (means, sds)))
            if hasname(out, nm)
                ci_ = colindex(out, nm)
                old = _tofloat(nm, out.cols[ci_])
                at = copy(out.colattrs[ci_])
                if replace == "ifna"
                    at["est"] = Union{Missing,Bool}[isnan(old[l]) && !isnan(vals[l]) for l in 1:k]
                    out.cols[ci_] = _vf2m(_replmiss_f(old, vals)); out.colattrs[ci_] = at
                elseif replace == "all"
                    at["est"] = Union{Missing,Bool}[!isnan(vals[l]) for l in 1:k]
                    res = copy(old)
                    for l in 1:k
                        !isnan(vals[l]) && (res[l] = vals[l])
                    end
                    out.cols[ci_] = _vf2m(res); out.colattrs[ci_] = at
                else
                    out.cols[ci_] = _vf2m(vals); out.colattrs[ci_] = Dict{String,Any}()
                end
            else
                setcol!(out, nm, _vf2m(vals))
            end
        end
    else
        out = HelperFrame(var_names, [_vf2m(means), _vf2m(sds)])
    end
    dists = replace_str(dists)
    i1 = colindex(out, var_names[1])
    at = copy(out.colattrs[i1])
    at["tval"] = _vf2m(tval); at["crit"] = _vf2m(crit); at["sig"] = sig; at["dist"] = dists
    out.colattrs[i1] = at
    out
end
replace_str(d) = any(ismissing, d) ? Union{Missing,String}[(!ismissing(s) && s == "log-normal") ? "lnorm" : s for s in d] :
                                    String[s == "log-normal" ? "lnorm" : s for s in d]
