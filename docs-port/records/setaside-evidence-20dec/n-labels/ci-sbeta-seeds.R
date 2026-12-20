# SPDX-License-Identifier: GPL-2.0-only
# 20 Dec 2026, lane jl-n-labels: per-seed R values for adf/CI_Sbeta (delta.2 ci.ub), rule R1 text asks for them.
# Fit: dat.bcg, escalc RR, rma ML, selmodel(type="beta", alternative="less"), confint. Jitter: relative 1e-12 U(-1,1) on yi and vi; seed 0 = no jitter.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript ci-sbeta-seeds.R > ci-sbeta-seeds.tsv
suppressMessages(library(metafor))
d0 <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
cat("seed\tdelta2_ci_ub\n")
for (s in 0:20) {
  d <- d0
  if (s > 0) { set.seed(s); d$yi <- d$yi * (1 + 1e-12 * runif(nrow(d), -1, 1)); d$vi <- d$vi * (1 + 1e-12 * runif(nrow(d), -1, 1)) }
  f <- rma(yi, vi, data = d, method = "ML")
  sm <- suppressWarnings(selmodel(f, type = "beta", alternative = "less", verbose = FALSE))
  ci <- suppressWarnings(as.data.frame(confint(sm)))
  cat(s, "\t", format(ci["delta.2", "ci.ub"], digits = 10), "\n", sep = "")
}
