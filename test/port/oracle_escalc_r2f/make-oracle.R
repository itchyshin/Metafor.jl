# SPDX-License-Identifier: GPL-2.0-only
# Oracle for test/port/runtests_escalc_r2f_r.jl: escalc(measure = "R2F") and "ZR2F", and R's noncentral F density
# df(x, df1, df2, ncp) that their sampling variance integrates. Inputs are integers (r2i = integer / 1000), so both
# sides hold the same doubles; results are written with %a.
# Run on macOS arm64 (R 4.6.0, metafor 5.3-4) from this folder: Rscript make-oracle.R > oracle.tsv
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
hx <- function(v) paste(sprintf("%a", as.numeric(v)), collapse = " ")
set.seed(20261222)
cat("# ", R.version.string, " ", R.version$platform, ", metafor ", as.character(packageVersion("metafor")), "\n", sep = "")
K <- 40
r2 <- c(sample(1:950, K - 4, TRUE), 1L, 999L, 500L, 37L); mi <- c(sample(1:8, K - 4, TRUE), 1L, 2L, 12L, 3L); ni <- mi + c(sample(5:300, K - 4, TRUE), 2L, 3L, 1000L, 40L)
cat("in\tr2\t", paste(r2, collapse = " "), "\n", sep = ""); cat("in\tmi\t", paste(mi, collapse = " "), "\n", sep = ""); cat("in\tni\t", paste(ni, collapse = " "), "\n", sep = "")
for (m in c("R2F", "ZR2F")) { e <- escalc(m, r2i = r2 / 1000, mi = mi, ni = ni)
  cat("escalc\t", m, ".yi\t", hx(e$yi), "\n", sep = ""); cat("escalc\t", m, ".vi\t", hx(e$vi), "\n", sep = "") }
# the density itself: rows 1..K, at 25 grid points each (indices into seq(1e-4, 0.9999, length = 10^5))
R2s <- seq(1e-04, 0.9999, length = 10^5)
idx <- c(1L, 2L, 10L, 100L, 1000L, 5000L, 10000L, 20000L, 30000L, 40000L, 50000L, 60000L, 70000L, 80000L, 90000L, 95000L, 99000L, 99900L, 99990L, 99999L, 100000L, 12345L, 54321L, 77777L, 33333L)
cat("in\tidx\t", paste(idx, collapse = " "), "\n", sep = "")
for (i in seq_len(K)) {
  Fval <- (ni[i] - mi[i] - 1) / mi[i] * (r2[i] / 1000) / (1 - r2[i] / 1000)
  ncps <- (mi[i] + ni[i] - mi[i]) * R2s[idx] / (1 - R2s[idx])
  cat("dnf\t", i, "\t", hx(sapply(ncps, function(ncp) df(Fval, df1 = mi[i], df2 = ni[i] - mi[i] - 1, ncp = ncp))), "\n", sep = "")
}
# dbeta(log = TRUE) and lbeta on both branches
ab <- list(c(0.5, 0.5), c(1, 3), c(2, 2), c(2.5, 7), c(3, 3), c(12, 15), c(0.5, 40), c(150.5, 2.5), c(3000.5, 148), c(25, 1.5), c(4, 11), c(1e-3, 5), c(60.5, 149.5), c(9.5, 9.5), c(10, 10))
xs <- c(1, 13, 250, 500, 801, 999) / 1000
cat("in\tab\t", paste(sprintf("%a", unlist(ab)), collapse = " "), "\n", sep = "")
for (j in seq_along(ab)) cat("dbeta\t", j, "\t", hx(c(dbeta(xs, ab[[j]][1], ab[[j]][2], log = TRUE), lbeta(ab[[j]][1], ab[[j]][2]))), "\n", sep = "")
