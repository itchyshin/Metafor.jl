# Oracle for test/port/runtests_rmath_qgamma.jl: R's own qchisq() / qgamma() on a fixed grid (live R, 17 significant digits).
# usage: Rscript make_qchisq.R <out.tsv> [seed] [nrandom]
# Columns: fun, p, a, b, lower, log, value   (qchisq: a = df, b unused; qgamma: a = shape, b = scale; ls_level: qchisq(1 - level, 1), p = level)
args <- commandArgs(TRUE)
out <- args[1]
seed <- if (length(args) >= 2) as.integer(args[2]) else 2L
nrand <- if (length(args) >= 3) as.integer(args[3]) else 60L
fmt <- function(x) ifelse(is.nan(x), "NaN", ifelse(is.infinite(x), ifelse(x > 0, "Inf", "-Inf"), sprintf("%.17g", x)))
set.seed(seed)
dfs <- c(1e-12, 1e-6, 0.001, 0.01, 0.1, 0.3, 0.5, 0.9, 1, 1.5, 2, 3, 4, 5, 7.5, 10, 20, 50, 100, 150, 500, 1000, 1e4, 1e6, round(runif(20) * 30, 3))
ps <- c(1e-300, 1e-100, 1e-30, 1e-15, 1e-10, 1e-6, 1e-3, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999, 0.9999,
        1 - 1e-6, 1 - 1e-10, 1 - 1e-14, 1 - 1e-15, 1 - .Machine$double.eps, 0, 1, runif(nrand), 1 - runif(20) * 1e-3)
lps <- c(-1e-20, -1e-10, -1e-5, -0.01, -0.5, -1, -3, -10, -30, -100, -500, -1000, -1e4, -runif(10) * 20)
rows <- list()
add <- function(fun, p, a, b, lower, lg, v) rows[[length(rows) + 1]] <<- data.frame(fun = fun, p = sprintf("%.17g", p), a = sprintf("%.17g", a),
      b = sprintf("%.17g", b), lower = as.integer(lower), log = as.integer(lg), value = fmt(v), stringsAsFactors = FALSE)
for (df in dfs) for (lower in c(TRUE, FALSE)) {
  for (p in ps) add("qchisq", p, df, 1, lower, FALSE, qchisq(p, df, lower.tail = lower))
  for (p in lps) add("qchisq", p, df, 1, lower, TRUE, qchisq(p, df, lower.tail = lower, log.p = TRUE))
}
for (sh in c(0.05, 0.5, 1, 2.5, 30, 400)) for (sc in c(0.5, 1, 3)) for (p in c(1e-8, 0.01, 0.3, 0.5, 0.95, 1 - 1e-9))
  add("qgamma", p, sh, sc, TRUE, FALSE, qgamma(p, shape = sh, scale = sc))
# the levels that rma.ls confint() meets (level is alpha after .level()): qchisq(1 - level, df = 1)
for (lev in c(0.2, 0.1, 0.05, 0.01, 0.001, 0.5, 0.3, 0.025, 0.15, 0.4, 0.9, 0.0001, 0.35, 0.07, 0.123456, 0.999, (100 - 95) / 100, (100 - 90) / 100, (100 - 99) / 100))
  add("ls_level", lev, 1, 1, TRUE, FALSE, qchisq(1 - lev, df = 1))
d <- do.call(rbind, rows)
write.table(d, out, sep = "\t", quote = FALSE, row.names = FALSE)
