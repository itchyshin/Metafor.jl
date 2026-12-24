# SPDX-License-Identifier: GPL-2.0-only
# method = "EB" with a fixed tau2 and k = p: the port looped for ever, R returns the fit.
#
# u03900: k = 3, p = 3 (poly(x1, 2)). The EB step is (RSS * k / (k - p) - k) / sum(wi) with k - p = 0, so it is +-Inf
# (NaN, and then 0, for RSS = 0). A step of -Inf is halved for ever by `while (tau2 + adj < tau2.min) adj <- adj / 2`;
# a fixed tau2 discards the step, so the port no longer halves it. Which sign RSS has is rounding noise (about 1e-15),
# so the same data could hang R too in another arithmetic; R's own fit here has a positive RSS.
# R values: make_uni4.R -> oracle_uni4.json (R 4.6.0, metafor 5.3-4, macOS arm64).
include("uni4_common.jl")

@testset "EB, fixed tau2, k = p: no endless halving" begin
    uni4_check("u03900"; rtol=1e-9)
    uni4_check("u03768")        # k = 3, p = 5: the step has the other sign; this chunk of the campaign did not finish on Linux
end
