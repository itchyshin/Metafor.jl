# SPDX-License-Identifier: GPL-2.0-only
# Oracle for test/port/runtests_basefn_r.jl: R's quantile(type 7) and cor() on simulated vectors.
# Run from the repository root:  Rscript test/port/oracle_basefn/make_oracle.R
# Uses R 4.6.0 with metafor 5.3-4 on the library path (metafor itself is not called).
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
set.seed(20261128)
p <- c(0, 0.025, 0.1, 0.25, 0.333, 0.5, 0.7, 0.75, 0.9, 0.975, 1)
con <- file("test/port/oracle_basefn/quantile_cor.txt", "w")
writeLines(sprintf("# R %s; one case per line: n, x[1:n], y[1:n], quantile(x, p, names = FALSE) for p = %s, cor(x, y); C99 hex floats",
                   getRversion(), paste(p, collapse = ",")), con)
for (r in 1:120) {
  n <- sample(c(1:60, 100), 1)
  x <- rnorm(n) * 10^runif(1, -3, 3)
  if (r %% 10 == 0) x <- round(x, 1)          # ties
  y <- x + rnorm(n)
  q <- quantile(x, p, names = FALSE)
  rc <- if (n > 1 && sd(x) > 0) cor(x, y) else NaN
  writeLines(paste(sprintf("%a", c(n, x, y, q, rc)), collapse = " "), con)
}
close(con)
