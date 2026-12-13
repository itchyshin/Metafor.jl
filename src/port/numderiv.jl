# SPDX-License-Identifier: GPL-2.0-only
#
# numDeriv::genD and numDeriv::hessian (method "Richardson"), line for line.
# Translated from R package numDeriv 2016.8-1.1 (R/numDeriv.R: genD.default, hessian.default), Copyright (C) Paul Gilbert
# and Ravi Varadhan, GPL-2. Checked bitwise against R 4.6.0 / numDeriv 2016.8-1.1 (test/port/runtests_j30_numderiv.jl,
# oracle test/port/oracle_j30_nd/).
#
# metafor 5.3-4 calls numDeriv::hessian(func, x, method.args = <list>) in
#   rma.glmm   (model "CM.EL": h.FE, h.QE, h.ML of .dnchg; method.args = control$hessianCtrl, r = 16 unless given),
#   rma.uni    (location-scale models: .ll.rma.ls; con$hessianCtrl, r = 8 unless given, plus h and accuracy),
#   rma.mv     (cvvc / the Hessian of the variance components: .ll.rma.mv; con$hessianCtrl, r = 8 unless given),
#   selmodel   (.selmodel.ll; con$hessianCtrl, r = 6 unless given).
# In every call the list may also hold names numDeriv does not use (h, accuracy, stepsize); R keeps them in `args`
# and ignores them, as here. The objective `func` is evaluated in R's order: once for the length check in hessian(),
# once for f0 in genD(), then x +- h e_i for each i and each of the r step sizes, then x +- h e_i +- h e_j for i > j.
#
# Not translated: method = "complex" (complex-step; it needs a function of a complex argument) and method = "simple"
# (R: "method not implemented." from hessian()/genD()).

"""
    numderiv_args(defaults, method_args) -> Dict{String,Any}

R: `args <- defaults; args[names(method.args)] <- method.args`. Names are matched exactly (no partial matching),
unknown names are kept. `method_args` may be `nothing`, a `Dict`, a `NamedTuple` or a vector of pairs; keys may be
written with a dot (R) or an underscore (`zero_tol`, `show_details`).
"""
function numderiv_args(defaults, method_args)
    args = Dict{String,Any}(defaults)
    method_args === nothing && return args
    for (k, v) in (method_args isa AbstractVector ? method_args : pairs(method_args))
        name = replace(String(k), "_" => ".")
        args[name] = v
    end
    return args
end

"""
    numderiv_ctrl(hc, r_default) -> Dict{String,Any}

The method.args list metafor builds from `control\$hessianCtrl`: the user's list unchanged (names as given, written with
dots or underscores), plus `r = r_default` when R's `is.null(con\$hessianCtrl\$r)` holds (`\$r` matches "r" exactly or,
failing that, the one name that starts with "r"). metafor's own additions `h` / `accuracy` are left out: numDeriv
ignores them. r_default: 16 in rma.glmm, 8 in rma.uni (location-scale) and rma.mv, 6 in selmodel.
"""
function numderiv_ctrl(hc, r_default)
    args = Dict{String,Any}()
    if hc !== nothing
        for (k, v) in (hc isa AbstractVector ? hc : pairs(hc))
            args[replace(String(k), "_" => ".")] = v
        end
    end
    nm = collect(keys(args))
    rname = "r" in nm ? "r" : (c = filter(n -> startswith(n, "r"), nm); length(c) == 1 ? c[1] : nothing)
    (rname === nothing || args[rname] === nothing) && (args["r"] = r_default)
    return args
end

const _ND_EPS = eps(Float64)

# genD.default: defaults list(eps = 1e-4, d = 1e-4, zero.tol = sqrt(.Machine$double.eps/7e-7), r = 4, v = 2)
_numderiv_genD_defaults() = Pair{String,Any}["eps" => 1e-4, "d" => 1e-4, "zero.tol" => sqrt(_ND_EPS / 7e-7), "r" => 4, "v" => 2]
# hessian.default (Richardson): list(eps = 1e-4, d = 0.1, zero.tol = sqrt(.Machine$double.eps/7e-7), r = 4, v = 2,
# show.details = FALSE)
_numderiv_hessian_defaults() = Pair{String,Any}["eps" => 1e-4, "d" => 0.1, "zero.tol" => sqrt(_ND_EPS / 7e-7), "r" => 4, "v" => 2,
                                                "show.details" => false]

_nd_vec(y) = y isa AbstractArray ? Float64[Float64(z) for z in y] : Float64[Float64(y)]

# R: 1:r for a numeric r >= 1 (the loops run over floor(r) values); matrix(0, m, r) truncates r the same way
_nd_rint(r) = (r isa Integer ? Int(r) : floor(Int, Float64(r)))

"""
    numderiv_genD(func, x; method="Richardson", method_args=nothing) -> NamedTuple

Translation of `numDeriv::genD(func, x, method = "Richardson", method.args = list())`. `func` returns a number or a
vector. Returns `(D, p, f0, func, x, d, method, method_args)`; `D` has `length(f0)` rows and `n(n+3)/2` columns: the
first derivatives, then the lower triangle of the second derivatives row by row (`D[, n+1]` = d2f/dx1^2,
`D[, n+2]` = d2f/dx2dx1, `D[, n+3]` = d2f/dx2^2, ...).
"""
function numderiv_genD(func, x::AbstractVector; method::AbstractString="Richardson", method_args=nothing)
    method != "Richardson" && throw(ErrorException("method not implemented."))
    args = numderiv_args(_numderiv_genD_defaults(), method_args)
    d = Float64(args["d"])
    r = _nd_rint(args["r"])
    v = args["v"]
    v != 2 && throw(ErrorException("The current code assumes v is 2 (the default)."))
    # R: for (m in 1:(r - 1)) with r < 2 runs m = 1, 0 and indexes Daprox[, k + 1] past its r columns
    r < 2 && throw(ErrorException("subscript out of bounds"))
    v = Float64(v)
    epsv = Float64(args["eps"]); zero_tol = Float64(args["zero.tol"])
    x = Float64.(collect(x))
    f0 = _nd_vec(func(x))
    n = length(x)
    nf = length(f0)
    h0 = abs.(d .* x) .+ epsv .* (abs.(x) .< zero_tol)
    D = zeros(nf, div(n * (n + 3), 2))
    Daprox = zeros(nf, r)
    Hdiag = zeros(nf, n)
    Haprox = zeros(nf, r)
    ind(i) = Float64[i == j ? 1.0 : 0.0 for j in 1:n]          # R: (i == (1:n)), coerced to 0/1 in arithmetic
    for i in 1:n
        h = copy(h0)
        ei = ind(i)
        for k in 1:r
            f1 = _nd_vec(func(x .+ ei .* h))
            f2 = _nd_vec(func(x .- ei .* h))
            Daprox[:, k] = (f1 .- f2) ./ (2 * h[i])
            Haprox[:, k] = (f1 .- 2 .* f0 .+ f2) ./ h[i]^2
            h = h ./ v
        end
        for m in 1:(r - 1), k in 1:(r - m)
            Daprox[:, k] = (Daprox[:, k + 1] .* (4.0^m) .- Daprox[:, k]) ./ (4.0^m - 1)
            Haprox[:, k] = (Haprox[:, k + 1] .* (4.0^m) .- Haprox[:, k]) ./ (4.0^m - 1)
        end
        D[:, i] = Daprox[:, 1]
        Hdiag[:, i] = Haprox[:, 1]
    end
    u = n
    for i in 1:n
        for j in 1:i
            u += 1
            if i == j
                D[:, u] = Hdiag[:, i]
            else
                h = copy(h0)
                ei = ind(i); ej = ind(j)
                for k in 1:r
                    f1 = _nd_vec(func(x .+ ei .* h .+ ej .* h))
                    f2 = _nd_vec(func(x .- ei .* h .- ej .* h))
                    Daprox[:, k] = (f1 .- 2 .* f0 .+ f2 .- Hdiag[:, i] .* h[i]^2 .- Hdiag[:, j] .* h[j]^2) ./ (2 * h[i] * h[j])
                    h = h ./ v
                end
                for m in 1:(r - 1), k in 1:(r - m)
                    Daprox[:, k] = (Daprox[:, k + 1] .* (4.0^m) .- Daprox[:, k]) ./ (4.0^m - 1)
                end
                D[:, u] = Daprox[:, 1]
            end
        end
    end
    return (D=D, p=n, f0=f0, func=func, x=x, d=d, method=method, method_args=args)
end

"""
    numderiv_hessian(func, x; method="Richardson", method_args=nothing) -> Matrix{Float64}

Translation of `numDeriv::hessian(func, x, method = "Richardson", method.args = list())` (hessian.default): the
second-derivative part of `genD()` with `d = 0.1` unless `method_args` gives `d`. `func` must return one number.
"""
function numderiv_hessian(func, x::AbstractVector; method::AbstractString="Richardson", method_args=nothing)
    x = Float64.(collect(x))
    length(_nd_vec(func(x))) != 1 && throw(ErrorException("Richardson method for hessian assumes a scalar valued function."))
    method == "complex" && throw(NotImplementedInPort("numDeriv::hessian(method = \"complex\") is not available in the port."))
    method != "Richardson" && throw(ErrorException("method not implemented."))
    args = numderiv_args(_numderiv_hessian_defaults(), method_args)
    D = numderiv_genD(func, x; method=method, method_args=args).D
    size(D, 1) != 1 && throw(ErrorException("BUG! should not get here."))
    n = length(x)
    # R: H <- diag(NA, n); lower triangle from D; H <- H + t(H); diag(H) <- diag(H)/2
    H = zeros(n, n)
    u = n
    for i in 1:n, j in 1:i
        u += 1
        H[i, j] = D[1, u]
    end
    H = H .+ permutedims(H)
    for i in 1:n
        H[i, i] = H[i, i] / 2
    end
    return H
end
