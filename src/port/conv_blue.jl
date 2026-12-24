# SPDX-License-Identifier: GPL-2.0-only
#
# The method "blue" of conv.fivenum(): a Julia translation of functions of the R package metaBLUE 1.0.0 (Xin Yang,
# Alan Hutson, Dongliang Wang; licence GPL-2, version 2 only): BLUE_s, Luo.mean, Wan.std. See NOTICE.
#
# This file also holds the Luo and Wan formulas that the optional add-on MetaforEstmeansd (addons/MetaforEstmeansd)
# calls for the methods "qe", "bc" and "mln". Those three methods are not in this package (see conv.jl).

# ---------------------------------------------------------------- metaBLUE

function _mb_index(n, type)
    type == "S1" ? [1.0, floor(n / 2) + 1, n] :
    type == "S2" ? [floor(n / 4) + 1, floor(n / 2) + 1, floor(3 * n / 4) + 1] :
                   [1.0, floor(n / 4) + 1, floor(n / 2) + 1, floor(3 * n / 4) + 1, n]
end

# metaBLUE::Luo.mean(X, n, type)$muhat
function _mb_luo_mean(X, n, type)
    if type == "S1"
        return (4 / (4 + n^0.75)) * (X[1] + X[3]) / 2 + (n^0.75 / (4 + n^0.75)) * X[2]
    elseif type == "S2"
        return (0.7 + (0.39 / n)) * (X[1] + X[3]) / 2 + (0.3 - (0.39 / n)) * X[2]
    else
        return (2.2 / (2.2 + n^0.75)) * (X[1] + X[5]) / 2 + (0.7 - (0.72 / (n^0.55))) * (X[2] + X[4]) / 2 +
               (0.3 + (0.72 / n^0.55) - (2.2 / (2.2 + n^0.75))) * X[3]
    end
end

# metaBLUE::Wan.std(X, n, type)$sigmahat
function _mb_wan_std(X, n, type)
    qn = RRngCore.qnorm
    if type == "S1"
        return (X[3] - X[1]) / (2 * qn((n - 0.375) / (n + 0.25)))
    elseif type == "S2"
        return (X[3] - X[1]) / (2 * qn((0.75 * n - 0.125) / (n + 0.25)))
    else
        tao = 2 * qn((n - 0.375) / (n + 0.25)); eta = 2 * qn((0.75 * n - 0.125) / (n + 0.25))
        return 0.5 * (X[5] - X[1]) / tao + 0.5 * (X[4] - X[2]) / eta
    end
end

# metaBLUE::BLUE_s(X, n, type): (muhat, sigmahat)
function _mb_blue_s(X, n, type)
    isnan(n) && error("missing value where TRUE/FALSE needed")       # R: if (rr < ss) with NA indices
    idx = _mb_index(n, type)
    m = length(idx)
    ie(u) = (-1 / sqrt(2)) * RRngCore.qnorm(u / 2)
    d1(r) = exp(ie(2 * r / (n + 1))^2) * sqrt(2 * pi)
    d2(r) = -2 * sqrt(2) * exp(2 * ie(2 * r / (n + 1))^2) * pi * ie(2 * r / (n + 1))
    d3(r) = 2 * sqrt(2) * exp(3 * ie(2 * r / (1 + n))^2) * pi^(3 / 2) * (1 + 4 * ie(2 * r / (1 + n))^2)
    d4(r) = -4 * sqrt(2) * exp(4 * ie(2 * r / (1 + n))^2) * pi^2 * ie(2 * r / (1 + n)) * (7 + 12 * ie(2 * r / (1 + n))^2)
    pr(r) = r / (n + 1)
    exr(r) = RRngCore.qnorm(pr(r)) + d2(r) * pr(r) * (1 - pr(r)) / (2 * (n + 2)) +
             (pr(r) * (1 - pr(r)) / (n + 2)^2) * (((1 - pr(r)) - pr(r)) * d3(r) / 3 + pr(r) * (1 - pr(r)) * d4(r) / 8)
    varr(r) = pr(r) * (1 - pr(r)) * d1(r)^2 / (n + 2) +
              (pr(r) * (1 - pr(r)) / (n + 2)^2) * (2 * ((1 - pr(r)) - pr(r)) * d1(r) * d2(r) +
              pr(r) * (1 - pr(r)) * (d1(r) * d3(r) + d2(r)^2 / 2))
    covrs(r, s) = (pr(r) * (1 - pr(s)) * d1(r) * d1(s) / (n + 2) +
                   (pr(r) * (1 - pr(s)) / (n + 2)^2) * (((1 - pr(r)) - pr(r)) * d2(r) * d1(s) +
                   ((1 - pr(s)) - pr(s)) * d1(r) * d2(s) + pr(r) * (1 - pr(r)) * d3(r) * d1(s) / 2 +
                   pr(s) * (1 - pr(s)) * d3(s) * d1(r) / 2 + pr(r) * (1 - pr(s)) * d2(r) * d2(s) / 2))
    alpha = [exr(r) for r in idx]
    B = zeros(m, m)
    for ii in 1:m, jj in 1:m
        rr, ss = idx[ii], idx[jj]
        B[ii, jj] = rr < ss ? covrs(rr, ss) : rr > ss ? NaN : varr(rr)
    end
    for ii in 1:m, jj in 1:m
        idx[ii] > idx[jj] && (B[ii, jj] = B[jj, ii])
    end
    ones_ = ones(m)
    A = hcat(ones_, alpha)
    omega = inv(B)
    delta = det(A' * omega * A)
    gamma = omega * (ones_ * alpha' - alpha * ones_') * omega / delta
    c_mu = -(alpha' * gamma)
    c_sigma = ones_' * gamma
    return (dot(vec(c_mu), X), dot(vec(c_sigma), X))
end

# The methods "qe", "bc" and "mln" are in the optional add-on MetaforEstmeansd (GPL-3.0-or-later). The add-on calls
# _register_estmeansd! when it is loaded; conv_fivenum() looks the functions up here.
const _ESTMEANSD_IMPL = Ref{Any}(nothing)
_register_estmeansd!(impl) = (_ESTMEANSD_IMPL[] = impl; nothing)

const _ESTMEANSD_ADDON_DIR = normpath(joinpath(@__DIR__, "..", "..", "addons", "MetaforEstmeansd"))

function _estmeansd_impl(method::AbstractString)
    impl = _ESTMEANSD_IMPL[]
    impl === nothing && throw(ArgumentError(
        "conv_fivenum(method = \"$method\") needs the optional add-on package MetaforEstmeansd (the translation of the " *
        "R package estmeansd, licence GPL-3.0-or-later, which is not part of Metafor). Add it with " *
        "import Pkg; Pkg.develop(path = \"$(_ESTMEANSD_ADDON_DIR)\") and then load it with using MetaforEstmeansd."))
    getproperty(impl, Symbol(method))
end
