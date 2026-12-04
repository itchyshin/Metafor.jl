# SPDX-License-Identifier: GPL-2.0-only
#
# Two base R functions that metafor's plot methods call, translated so that the plots match R:
#   supsmu()      Friedman's super smoother (R: src/library/stats/R/supsmu.R and the Fortran routines supsmu / smooth in
#                 src/library/stats/src/ppr.f), used by qqnorm.rma.uni() to smooth the pseudo confidence envelope;
#   abbreviate()  (R: src/library/base/R/abbreviate.R and stripchars() in src/main/character.c), used by
#                 plot.infl.rma.uni(slab.style = 3).
# R is GPL-2 | GPL-3; this file carries the package label GPL-2.0-only.

# ------------------------------------------------------------------------------------------------ supsmu

# The Fortran source of R 4.6 initialises these double precision constants with single precision literals, so the
# values are the single precision ones (0.05f0 is 0.05000000074505806)
const _SUPSMU_SPANS = (Float64(0.05f0), Float64(0.2f0), 0.5)
const _SUPSMU_BIG = Float64(1.0f20)
const _SUPSMU_SML = Float64(1.0f-7)
const _SUPSMU_EPS = Float64(1.0f-3)
# the C library's pow(), which the Fortran routine calls (Julia's own ^ can differ from it in the last bit)
_supsmu_pow(a::Float64, b::Float64) = ccall(:pow, Cdouble, (Cdouble, Cdouble), a, b)

# R: subroutine smooth(n, x, y, w, span, iper, vsmlsq, smo, acvr): running-line smoother with updating formulas;
# the cross-validated absolute residuals go to `acvr` when iper > 0.
# The compiled Fortran of R (macOS arm64 build of R 4.6) joins each multiplication that feeds an addition into one
# fused operation; `fma` is written at exactly those places (read from the machine code of stats.so), so that the
# results agree with R to the last bit. This matters when a decision sits on a rounding error: with tied x values at
# an end of the data the leave-one-out weight 1 - w * h is zero in exact arithmetic and its computed sign decides
# which cross-validated residual is used.
function _supsmu_smooth!(smo::AbstractVector{Float64}, acvr::AbstractVector{Float64}, n::Int, x::Vector{Float64},
                         y::AbstractVector{Float64}, w::Vector{Float64}, span::Float64, iper::Int, vsmlsq::Float64)
    xm = 0.0; ym = 0.0; var = 0.0; cvar = 0.0; fbw = 0.0
    jper = abs(iper)
    ibw = trunc(Int, fma(0.5 * span, Float64(n), 0.5))
    ibw < 2 && (ibw = 2)
    it = 2 * ibw + 1
    it > n && (it = n)
    for i in 1:it
        j = i
        jper == 2 && (j = i - ibw - 1)
        xti = 0.0
        if j >= 1
            xti = x[j]
        else
            j = n + j
            xti = x[j] - 1.0
        end
        wt = w[j]
        fbo = fbw
        fbw += wt
        fbw > 0.0 && (xm = fma(fbo, xm, wt * xti) / fbw)
        fbw > 0.0 && (ym = fma(fbo, ym, wt * y[j]) / fbw)
        tmp = 0.0
        fbo > 0.0 && (tmp = fbw * wt * (xti - xm) / fbo)
        var = fma(tmp, xti - xm, var)
        cvar = fma(tmp, y[j] - ym, cvar)
    end
    for j in 1:n
        out = j - ibw - 1
        in = j + ibw
        update = !(jper != 2 && (out < 1 || in > n))
        if update
            xto = 0.0; xti = 0.0
            if out < 1
                out = n + out
                xto = x[out] - 1.0
                xti = x[in]
            elseif in > n
                in = in - n
                xti = x[in] + 1.0
                xto = x[out]
            else
                xto = x[out]
                xti = x[in]
            end
            wt = w[out]
            fbo = fbw
            fbw -= wt
            tmp = 0.0
            fbw > 0.0 && (tmp = fbo * wt * (xto - xm) / fbw)
            var = fma(-tmp, xto - xm, var)
            cvar = fma(-tmp, y[out] - ym, cvar)
            fbw > 0.0 && (xm = fma(fbo, xm, -(wt * xto)) / fbw)
            fbw > 0.0 && (ym = fma(fbo, ym, -(wt * y[out])) / fbw)
            wt = w[in]
            fbo = fbw
            fbw += wt
            fbw > 0.0 && (xm = fma(fbo, xm, wt * xti) / fbw)
            fbw > 0.0 && (ym = fma(fbo, ym, wt * y[in]) / fbw)
            tmp = 0.0
            fbo > 0.0 && (tmp = fbw * wt * (xti - xm) / fbo)
            var = fma(tmp, xti - xm, var)
            cvar = fma(tmp, y[in] - ym, cvar)
        end
        a = 0.0
        var > vsmlsq && (a = cvar / var)
        smo[j] = fma(a, x[j] - xm, ym)
        iper <= 0 && continue
        h = 0.0
        fbw > 0.0 && (h = 1.0 / fbw)
        var > vsmlsq && (h += (x[j] - xm) * (x[j] - xm) / var)
        acvr[j] = 0.0
        a = fma(-w[j], h, 1.0)
        if a > 0.0
            acvr[j] = abs(y[j] - smo[j]) / a
        elseif j > 1
            acvr[j] = acvr[j-1]
        end
    end
    # average the smooth over tied x values
    j = 1
    while j <= n
        j0 = j
        sy = smo[j] * w[j]
        fbw = w[j]
        while j < n && x[j+1] <= x[j]
            j += 1
            sy = fma(w[j], smo[j], sy)
            fbw += w[j]
        end
        if j > j0
            a = 0.0
            fbw > 0.0 && (a = sy / fbw)
            for i in j0:j
                smo[i] = a
            end
        end
        j += 1
    end
    nothing
end

# R: subroutine supsmu(n, x, y, w, iper, span, alpha, smo, sc, edf) for sorted x
function _supsmu_core(x::Vector{Float64}, y::Vector{Float64}, w::Vector{Float64}, iper::Int, span::Float64, alpha::Float64)
    n = length(x)
    smo = zeros(n)
    if !(x[n] > x[1])
        sy = 0.0; sw = 0.0
        for j in 1:n
            sy = fma(w[j], y[j], sy)
            sw += w[j]
        end
        a = sw > 0.0 ? sy / sw : 0.0
        fill!(smo, a)
        return smo
    end
    # fewer than 4 points: R's Fortran reads x(0) here (outside the array); the first point is used instead
    i = max(n ÷ 4, 1)
    j = max(3 * (n ÷ 4), 1)
    scale = x[j] - x[i]
    while !(scale > 0.0)
        j < n && (j += 1)
        i > 1 && (i -= 1)
        scale = x[j] - x[i]
    end
    vsmlsq = (_SUPSMU_EPS * scale)^2
    jper = iper
    (iper == 2 && (x[1] < 0.0 || x[n] > 1.0)) && (jper = 1)
    (jper < 1 || jper > 2) && (jper = 1)
    sc = zeros(n, 7)
    h = zeros(n)
    if span > 0.0
        _supsmu_smooth!(smo, view(sc, :, 1), n, x, y, w, span, jper, vsmlsq)
        return smo
    end
    spans = _SUPSMU_SPANS
    for i in 1:3
        _supsmu_smooth!(view(sc, :, 2i - 1), view(sc, :, 7), n, x, y, w, spans[i], jper, vsmlsq)
        _supsmu_smooth!(view(sc, :, 2i), h, n, x, sc[:, 7], w, spans[2], -jper, vsmlsq)
    end
    for j in 1:n
        resmin = _SUPSMU_BIG
        for i in 1:3
            if sc[j, 2i] < resmin
                resmin = sc[j, 2i]
                sc[j, 7] = spans[i]
            end
        end
        if alpha > 0.0 && alpha <= 10.0 && resmin < sc[j, 6] && resmin > 0.0
            sc[j, 7] = fma(spans[3] - sc[j, 7], _supsmu_pow(max(_SUPSMU_SML, resmin / sc[j, 6]), 10.0 - alpha), sc[j, 7])
        end
    end
    _supsmu_smooth!(view(sc, :, 2), h, n, x, sc[:, 7], w, spans[2], -jper, vsmlsq)
    for j in 1:n
        sc[j, 2] <= spans[1] && (sc[j, 2] = spans[1])
        sc[j, 2] >= spans[3] && (sc[j, 2] = spans[3])
        f = sc[j, 2] - spans[2]
        if f >= 0.0
            f = f / (spans[3] - spans[2])
            sc[j, 4] = fma(1.0 - f, sc[j, 3], f * sc[j, 5])
        else
            f = -f / (spans[2] - spans[1])
            sc[j, 4] = fma(1.0 - f, sc[j, 3], f * sc[j, 1])
        end
    end
    _supsmu_smooth!(smo, h, n, x, sc[:, 4], w, spans[1], -jper, vsmlsq)
    smo
end

"""
    r_supsmu(x, y; wt=ones(n), span="cv", periodic=false, bass=0) -> (x, y)

R's `supsmu()` (Friedman's super smoother): the observations are ordered by `x` (ties by `y`), smoothed with the running
lines smoother (span chosen by local cross-validation for `span = "cv"`, otherwise the fraction `span`), and the sorted
unique `x` values are returned with the smoothed values. `bass` (0 to 10) controls the smoothness for `span = "cv"`.
Observations with a missing or infinite value are dropped, as in R.

The arithmetic follows the compiled routine of R 4.6 on macOS (Apple silicon) operation by operation, including its
fused multiply-adds, and the results there are identical to R's. Builds of R made with another compiler can differ
from this in the last digits, and visibly when `x` has ties at an end of its range (the choice between two
cross-validated residuals then rests on a rounding error, in R as well).
"""
function r_supsmu(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; wt::AbstractVector{<:Real}=ones(length(y)),
                  span="cv", periodic::Bool=false, bass::Real=0)
    sp = span == "cv" ? 0.0 : Float64(span)
    n = length(y)
    n == 0 && throw(ArgumentError("'y' must be numeric vector"))
    length(x) == n || throw(ArgumentError("number of observations in 'x' and 'y' must match."))
    length(wt) == n || throw(ArgumentError("number of weights must match number of observations."))
    (sp < 0 || sp > 1) && throw(ArgumentError("'span' must be between 0 and 1."))
    iper = 1
    if periodic
        iper = 2
        (minimum(x) < 0 || maximum(x) > 1) && throw(ArgumentError("'x' must be between 0 and 1 for periodic smooth"))
    end
    xf = Float64.(x); yf = Float64.(y); wf = Float64.(wt)
    okay = findall(i -> isfinite(xf[i] + yf[i] + wf[i]), 1:n)
    isempty(okay) && throw(ArgumentError("no finite observations"))
    # R: order(x, y), in which -0 and 0 are equal (adding 0.0 turns -0.0 into 0.0; the sort is stable, as R's)
    ord = okay[sortperm(collect(zip(xf[okay] .+ 0.0, yf[okay] .+ 0.0)); alg=MergeSort)]
    length(ord) < n && @warn "$(n - length(ord)) observation(s) with NAs, NaNs and/or Infs deleted"
    xo = xf[ord]
    smo = _supsmu_core(xo, yf[ord], wf[ord], iper, sp, Float64(bass))
    keep = [i == 1 || !(xo[i] in view(xo, 1:i-1)) for i in eachindex(xo)]
    (x=xo[keep], y=smo[keep])
end

# ------------------------------------------------------------------------------------------------ abbreviate

# Character classes of R's C code. ASCII strings go through stripchars() (isspace, islower and the vowels a e i o u);
# strings with a non-ASCII character go through wstripchars(), which works on whole characters with iswspace, iswlower
# and the vowel table below (R: src/main/character.c).
_abbr_isspace(c::Char) = c == ' ' || ('\t' <= c <= '\r')
_abbr_islower(c::Char) = 'a' <= c <= 'z'
_abbr_vowel(c::Char) = c == 'a' || c == 'e' || c == 'i' || c == 'o' || c == 'u'

# R: static int vowels[] ("lower-case vowels in English plus accented versions")
const _ABBR_WVOWELS = Set{UInt32}([
    0x61, 0x65, 0x69, 0x6f, 0x75,
    0xe0, 0xe1, 0xe2, 0xe3, 0xe4, 0xe5,
    0xe8, 0xe9, 0xea, 0xeb, 0xec, 0xed, 0xee, 0xef,
    0xf2, 0xf3, 0xf4, 0xf5, 0xf6, 0xf8, 0xf9, 0xfa, 0xfb, 0xfc, 0xfd,
    0x101, 0x103, 0x105, 0x113, 0x115, 0x117, 0x119, 0x11b,
    0x129, 0x12b, 0x12d, 0x12f, 0x131, 0x14d, 0x14f, 0x151,
    0x169, 0x16b, 0x16d, 0x16f, 0x171, 0x173])
_abbr_wvowel(c::Char) = UInt32(c) in _ABBR_WVOWELS
# iswspace as R 4.6 answers on macOS (its own tables) and as glibc answers: the ASCII white space and the Unicode
# spaces that allow a line break (the no-break spaces U+00A0, U+2007, U+202F and U+0085 are not spaces)
function _abbr_iswspace(c::Char)
    u = UInt32(c)
    _abbr_isspace(c) || u == 0x1680 || (0x2000 <= u <= 0x2006) || (0x2008 <= u <= 0x200a) || u == 0x2028 ||
        u == 0x2029 || u == 0x205f || u == 0x3000
end
# iswlower as R 4.6 answers on macOS: the lower case letters (Unicode category Ll) and U+0295. Checked against R for
# every code point up to U+1FFFF; the only differences are 51 letters that Unicode added after R's tables were made.
_abbr_iswlower(c::Char) = isvalid(c) && (Base.Unicode.category_code(c) == Base.Unicode.UTF8PROC_CATEGORY_LL || c == 'ʕ')

# R: do_abbrev() with stripchars(inchar, minlen, usecl) / wstripchars(wc, minlen, usecl) of src/main/character.c.
# `s[i+1]` is C's s[i]; the end of the vector plays the role of the terminating zero.
function _abbr_strip(str::AbstractString, minlen::Int, usecl::Bool)
    s = collect(str)
    length(s) > minlen || return String(str)                   # do_abbrev: only longer strings are abbreviated
    isspc, isvow, islow = isascii(str) ? (_abbr_isspace, _abbr_vowel, _abbr_islower) :
                                         (_abbr_iswspace, _abbr_wvowel, _abbr_iswlower)
    firstchar(i) = isspc(s[i])                                 # C: isspace(s[i-1])
    lastchar(i) = !isspc(s[i]) && (i + 2 > length(s) || isspc(s[i+2]))
    nspace = 0
    done = false
    # record the spaces for removal later (they act as word boundaries); trailing spaces end the string
    trailing = true
    for i in (length(s)-1):-1:1
        if isspc(s[i+1])
            trailing ? resize!(s, i) : (nspace += 1)
        else
            trailing = false
        end
        length(s) - nspace <= minlen && (done = true; break)
    end
    if !done && usecl
        # lower case vowels at the end of a word, then those not at the start of a word, then the same for the
        # remaining lower case letters
        for (cls, atend) in ((isvow, true), (isvow, false), (islow, true), (islow, false))
            for i in (length(s)-1):-1:1
                cls(s[i+1]) && (atend ? lastchar(i) : !firstchar(i)) && deleteat!(s, i + 1)
                length(s) - nspace <= minlen && (done = true; break)
            end
            done && break
        end
    end
    if !done
        for i in (length(s)-1):-1:1
            (!firstchar(i) && !isspc(s[i+1])) && deleteat!(s, i + 1)
            length(s) - nspace <= minlen && break
        end
    end
    if length(s) > minlen                                      # remove the internal spaces
        for i in (length(s)-1):-1:1
            isspc(s[i+1]) && deleteat!(s, i + 1)
        end
    end
    String(s)
end

"""
    r_abbreviate(names; minlength=4, use_classes=true, dot=false, strict=false, method="left.kept") -> Vector{String}

R's `abbreviate()`: shortens each string to at least `minlength` characters, dropping lower case vowels from the end
first, then other lower case letters, then anything else, while keeping the first letter of each word. Unless
`strict = true`, `minlength` is raised for strings whose abbreviations coincide until all abbreviations of distinct
strings differ. `method = "both.sides"` and `dot = true` work as in R. Strings with a non-ASCII character are
handled character by character (not byte by byte), with accented vowels counted as vowels, as R does; R warns
"abbreviate used with non-ASCII chars" in that case and so does this function.
"""
function r_abbreviate(names_arg::AbstractVector; minlength::Integer=4, use_classes::Bool=true, dot::Bool=false,
                      strict::Bool=false, method::AbstractString="left.kept")
    method in ("left.kept", "both.sides") || throw(ArgumentError("'arg' should be one of “left.kept”, “both.sides”"))
    minlength <= 0 && return fill("", length(names_arg))
    old = String[replace(replace(string(s), r" +$" => ""), r"^ +" => "") for s in names_arg]
    nm = unique(old)
    x = copy(nm)
    ml = Int(minlength)
    if strict
        x = [_abbr_strip(s, ml, use_classes) for s in nm]
    else
        isdup(v) = [findfirst(==(v[i]), v) != i for i in eachindex(v)]
        chrev(s) = String(reverse(collect(s)))
        dup2 = trues(length(nm))
        these = nm
        while true
            x[dup2] = [_abbr_strip(s, ml, use_classes) for s in these]
            dup2 = isdup(x)
            any(dup2) || break
            if method == "both.sides"
                x[dup2] = [chrev(_abbr_strip(chrev(s), ml, use_classes)) for s in nm[dup2]]
                dup2 = isdup(x)
                any(dup2) || break
            end
            ml += 1
            dset = Set(x[dup2])
            dup2 = dup2 .| [v in dset for v in x]
            these = nm[dup2]
        end
    end
    (use_classes && any(s -> !isascii(s) && length(s) > minlength, nm)) && @warn "abbreviate used with non-ASCII chars"
    out = x[[findfirst(==(s), nm) for s in old]]
    if dot
        out = [out[i] != old[i] ? out[i] * "." : out[i] for i in eachindex(out)]
    end
    out
end
