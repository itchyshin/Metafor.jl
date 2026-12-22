# SPDX-License-Identifier: GPL-2.0-only
# Oracle for test/port/runtests_density_bw_r.jl: R's bw.nrd0() and the bandwidth of density(), with the pieces bw.nrd0()
# is made of, on 120 samples. Inputs are integers divided by a power of two, so both sides hold the same doubles; every
# result is written with %a. Run on macOS arm64 (R 4.6.0): Rscript make-oracle.R > oracle.tsv
set.seed(20261222)
hx <- function(x) sprintf("%a", x)
cat("# ", R.version.string, " ", R.version$platform, "\n", sep = "")
cat("id\tscale\tints\tbw.nrd0\tdensity.bw\tsd\tq25\tq75\tnpow\n")
sizes <- c(2, 3, 4, 5, 7, 8, 9, 12, 15, 16, 17, 20, 24, 25, 31, 32, 33, 45, 60, 64, 80, 100, 150, 257, 400, 1000, 13, 6, 11, 720)
for (j in 1:120) {
  n <- sizes[(j - 1) %% length(sizes) + 1]
  sc <- 2^c(6, 0, 10, 3, 20, 4, 2, -10, 5, 1, 7, 30)[(j - 1) %% 12 + 1]
  xi <- if (j %% 3 == 0) round(rexp(n, 0.01)) - 30L else if (j %% 7 == 0) sample(-3:3, n, TRUE) else round(rnorm(n, c(0, 500, -2000)[j %% 3 + 1], 10 * j))
  x <- xi / sc
  q <- quantile(x, c(0.25, 0.75), names = FALSE)
  cat(j, hx(sc), paste(as.integer(xi), collapse = " "), hx(bw.nrd0(x)), hx(density(x)$bw), hx(sd(x)), hx(q[1]), hx(q[2]), hx(length(x)^(-0.2)), sep = "\t")
  cat("\n")
}
