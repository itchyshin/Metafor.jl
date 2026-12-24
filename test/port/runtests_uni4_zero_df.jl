# SPDX-License-Identifier: GPL-2.0-only
# Fits with zero residual degrees of freedom (k = p): the chi-square with 0 degrees of freedom is a point mass at 0 in R.
#
# u00285: method "PMM" with a fixed tau2, k = 4 after one study with an NA is omitted, p = 4. qchisq(0.5, 0) is 0 and
# pchisq(0, 0, lower.tail = FALSE) is 1 in R; Distributions.Chisq(0) throws, so the port stopped with a DomainError.
# u00075: fixed tau2, k < p (see runtests_uni4_kltp.jl).
# R values: make_uni4.R -> oracle_uni4.json (R 4.6.0, metafor 5.3-4, macOS arm64).
include("uni4_common.jl")

@testset "zero residual degrees of freedom: chi-square point mass at 0, as R" begin
    uni4_check("u00285")
    uni4_check("u00075")
end
