# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_sel_rorder.jl: R 4.6.0 + metafor 5.3-4 on macOS arm64 (vecLib BLAS, R's libRlapack).
# Run in this directory:  Rscript make_sel_rorder.R
# Writes (all doubles as C99 hex, so the comparison can be bitwise):
#   data-<set>.tsv        yi, vi (and x for the moderator case) of each data set
#   nmath.tsv             pnorm (both tails), dnorm (plain and log) on fixed grids
#   integrate.tsv         integrate(f, -Inf, Inf) of integrands made of exactly rounded operations only (+ - * / sqrt abs)
#   trace-<case>.tsv      every evaluation of .selmodel.ll.cont during selmodel(): parameters and value, in call order
#   fits.tsv              the fitted object: start fit (ML beta, tau2), beta, tau2, delta, se, se.tau2, se.delta, ll, hessian
suppressMessages({library(metafor); library(metadat)})
hx <- function(x) paste(sprintf("%a", x), collapse = ",")

## ---------------------------------------------------------------- data
DS <- list()
b <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
DS$bcg  <- data.frame(yi = as.numeric(b$yi), vi = as.numeric(b$vi), x = as.numeric(b$ablat))
DS$hack <- data.frame(yi = as.numeric(dat.hackshaw1998$yi), vi = as.numeric(dat.hackshaw1998$vi), x = 0)
DS$ex14 <- data.frame(yi = c(0.12, 0.45, -0.20, 0.31, 0.58, 0.05, 0.40, -0.10, 0.22, 0.35, 0.60, 0.15, 0.28, 0.50),
                      vi = c(0.04, 0.06, 0.03, 0.08, 0.05, 0.07, 0.04, 0.09, 0.05, 0.06, 0.03, 0.08, 0.05, 0.04), x = 0)
DS$k3   <- data.frame(yi = c(0.3, 0.5, -0.1), vi = c(0.04, 0.09, 0.05), x = 0)
for (n in names(DS)) writeLines(paste(sprintf("%a", DS[[n]]$yi), sprintf("%a", DS[[n]]$vi), sprintf("%a", DS[[n]]$x), sep = "\t"),
                                sprintf("data-%s.tsv", n))

## ---------------------------------------------------------------- nmath
set.seed(20261219)
xs <- c(seq(-40, 40, by = 0.37), rnorm(300, 0, 2), rnorm(100, 0, 8), 0, 0.67448975, -0.67448975, sqrt(32), -sqrt(32), 1e-17, -1e-300)
out <- c(sprintf("pnorm_lower\t%s\t%s", sprintf("%a", xs), sprintf("%a", pnorm(xs))),
         sprintf("pnorm_upper\t%s\t%s", sprintf("%a", xs), sprintf("%a", pnorm(xs, lower.tail = FALSE))))
dx <- c(rnorm(300, 0, 3), runif(100, 5, 39), -runif(50, 5, 39)); dm <- rnorm(450, 0, 0.5); ds <- runif(450, 0.05, 3)
out <- c(out, sprintf("dnorm\t%s,%s,%s\t%s", sprintf("%a", dx), sprintf("%a", dm), sprintf("%a", ds), sprintf("%a", dnorm(dx, dm, ds))),
         sprintf("dnorm_log\t%s,%s,%s\t%s", sprintf("%a", dx), sprintf("%a", dm), sprintf("%a", ds), sprintf("%a", dnorm(dx, dm, ds, log = TRUE))))
pb <- runif(200, 0.01, 3); pe <- c(runif(150, -3, 3), rep(c(0.5, 1.5, 3, 4, 5), 10))
out <- c(out, sprintf("pow\t%s,%s\t%s", sprintf("%a", pb), sprintf("%a", pe), sprintf("%a", pb^pe)))
ex <- c(rnorm(300, 0, 5), runif(100, -700, 700))
out <- c(out, sprintf("exp\t%s\t%s", sprintf("%a", ex), sprintf("%a", exp(ex))), sprintf("log\t%s\t%s", sprintf("%a", abs(ex) + 1e-300), sprintf("%a", log(abs(ex) + 1e-300))),
         sprintf("plogis\t%s\t%s", sprintf("%a", ex[1:300]), sprintf("%a", plogis(ex[1:300]))))
writeLines(out, "nmath.tsv")

## ---------------------------------------------------------------- integrate (the same integrands are written in runtests_sel_rorder.jl)
FI <- list(
  cauchy   = function(x) 1 / (1 + x * x),
  quartic  = function(x) 1 / (1 + x * x * x * x),
  twopeak  = function(x) 1 / ((1 + (x - 3) * (x - 3)) * (1 + (x + 2) * (x + 2) / 4)),
  kink     = function(x) 1 / (1 + abs(x)) / (1 + abs(x)),
  narrow   = function(x) 1 / (1 + 1e4 * (x - 0.3) * (x - 0.3)),
  narrow2  = function(x) 1 / (1 + 1e6 * (x - 7.25) * (x - 7.25)) + 1 / (1 + 1e2 * (x + 0.5) * (x + 0.5)),
  sing     = function(x) 1 / sqrt(abs(x)) / (1 + x * x),
  sing2    = function(x) 1 / sqrt(abs(x - 1)) / (1 + x * x),
  slow     = function(x) 1 / (1 + abs(x) * sqrt(abs(x))),
  osc      = function(x) (x * x - 1) / ((1 + x * x) * (1 + x * x)) + 1 / (4 + x * x)
)
out <- character(0)
for (n in names(FI)) for (tol in c(.Machine$double.eps^0.25, 1e-8, 1e-12)) for (lim in c(100L, 7L)) {
  r <- tryCatch(integrate(FI[[n]], -Inf, Inf, rel.tol = tol, subdivisions = lim), error = function(e) NULL)
  out <- c(out, sprintf("%s\t%a\t%d\t%s", n, tol, lim, if (is.null(r)) "ERR" else paste(sprintf("%a", r$value), sprintf("%a", r$abs.error), r$subdivisions, sep = "\t")))
}
writeLines(out, "integrate.tsv")

## ---------------------------------------------------------------- selection-model fits with every objective evaluation
CASES <- list(
  bcg_logistic      = list("bcg",  "REML", NULL, list(type = "logistic")),            # se/Ssel1 of the lanes
  bcg_logistic_ml   = list("bcg",  "ML",   NULL, list(type = "logistic")),
  ex14_halfnorm     = list("ex14", "REML", NULL, list(type = "halfnorm")),            # S_ex14_hn
  hack_halfnorm     = list("hack", "REML", NULL, list(type = "halfnorm")),
  hack_hn_less      = list("hack", "REML", NULL, list(type = "halfnorm", alternative = "less")),
  hack_hn_two       = list("hack", "REML", NULL, list(type = "halfnorm", alternative = "two.sided")),
  hack_hn_prec      = list("hack", "REML", NULL, list(type = "halfnorm", prec = "sei")),
  hack_negexp       = list("hack", "REML", NULL, list(type = "negexp")),
  hack_power        = list("hack", "REML", NULL, list(type = "power")),
  hack_beta         = list("hack", "REML", NULL, list(type = "beta")),
  hack_logistic     = list("hack", "DL",   NULL, list(type = "logistic")),
  k3_halfnorm       = list("k3",   "REML", NULL, list(type = "halfnorm")),
  bcg_fe_negexp     = list("bcg",  "FE",   NULL, list(type = "negexp", alternative = "less")),   # S_fe of the profile lane
  bcg_mods_halfnorm = list("bcg",  "REML", ~ x,  list(type = "halfnorm"))
)
orig <- metafor:::.selmodel.ll.cont
TR <- NULL
wr <- function(par, ..., dofit = FALSE) {
  v <- tryCatch(orig(par, ..., dofit = dofit), error = function(e) e)
  if (!dofit) TR <<- c(TR, paste(c(sprintf("%a", par), if (inherits(v, "error")) "ERR" else sprintf("%a", v)), collapse = "\t"))
  if (inherits(v, "error")) stop(v)
  v
}
assignInNamespace(".selmodel.ll.cont", wr, "metafor")
fits <- character(0)
for (n in names(CASES)) {
  cs <- CASES[[n]]; d <- DS[[cs[[1]]]]
  m <- if (is.null(cs[[3]])) rma(yi, vi, data = d, method = cs[[2]]) else rma(yi, vi, mods = cs[[3]], data = d, method = cs[[2]])
  ml <- if (cs[[2]] %in% c("FE", "ML")) m else rma(yi, vi, mods = m$X, intercept = FALSE, data = d, method = "ML")
  TR <- NULL
  f <- suppressWarnings(do.call(selmodel, c(list(m), cs[[4]])))
  writeLines(TR, sprintf("trace-%s.tsv", n))
  fits <- c(fits, sprintf("%s\t%s\t%s", n, c("start_beta", "start_tau2", "beta", "tau2", "delta", "se", "se_tau2", "se_delta", "ll", "hessian"),
                          c(hx(ml$beta), hx(ml$tau2), hx(f$beta), hx(f$tau2), hx(f$delta), hx(f$se), hx(f$se.tau2), hx(f$se.delta), hx(f$ll), hx(c(f$hessian)))))
  cat(n, length(TR), "evaluations\n")
}
writeLines(fits, "fits.tsv")
writeLines(c(R.version.string, paste("metafor", packageVersion("metafor")), paste("numDeriv", packageVersion("numDeriv")),
             paste("BLAS", extSoftVersion()[["BLAS"]]), paste("LAPACK", La_library()), paste("platform", R.version$platform)), "session.txt")
