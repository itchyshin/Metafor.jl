# SPDX-License-Identifier: GPL-2.0-only
# Oracle for runtests_x_glmm_args.jl: argument handling of rma.peto, rma.glmm and location-scale rma() in live R
# (metafor 5.3-4). Simulated data, stored in the oracle. Run from this directory: Rscript make_x_glmm.R
suppressMessages({library(metafor); library(jsonlite)})
set.seed(991)
k <- 24; x <- round(rnorm(k), 3); z <- round(runif(k), 3); vi <- round(runif(k, .01, .2), 4)
yi <- round(.3 + .2 * x + rnorm(k, 0, sqrt(vi + exp(-2 + 1.5 * z))), 4)
d <- data.frame(yi = yi, vi = vi, x = x, z = z)
tb <- data.frame(ai = c(3, 0, 7, 12, 5, 9), bi = c(30, 25, 41, 33, 20, 51), ci = c(6, 2, 9, 15, 4, 16), di = c(28, 22, 37, 30, 25, 40))
num <- function(v) I(sprintf("%.17g", as.vector(v)))
run <- function(expr) tryCatch({r <- suppressWarnings(expr)
    list(class = class(r)[1], link = r$link, tau2 = num(r$tau2), alpha = if (is.null(r$alpha)) NULL else num(r$alpha), beta = num(r$beta))},
  error = function(e) list(error = conditionMessage(e)))
ls <- function(...) run(rma(yi, vi, data = d, ...))
out <- list(
  peto_add3    = run(rma.peto(ai = ai, bi = bi, ci = ci, di = di, data = tb, add = c(1, 2, 3))),
  peto_to3     = run(rma.peto(ai = ai, bi = bi, ci = ci, di = di, data = tb, to = c("all", "all", "all"))),
  peto_drop3   = run(rma.peto(ai = ai, bi = bi, ci = ci, di = di, data = tb, drop00 = c(TRUE, TRUE, TRUE))),
  mh_add3      = run(rma.mh(ai = ai, bi = bi, ci = ci, di = di, data = tb, add = c(1, 2, 3))),
  glmm_nomeas  = run(rma.glmm(ai = ai, bi = bi, ci = ci, di = di, data = tb)),
  link_bad     = ls(scale = ~ z, link = "bad"),
  link_bad_uni = ls(link = "bad"),
  link_abbrev  = ls(scale = ~ z, link = "ident"),
  link_l       = ls(scale = ~ z, link = "l"),
  link_uni     = ls(link = "ident"),
  opt_bogus    = ls(scale = ~ z, control = list(optimizer = "bogus")),
  opt_ambig    = ls(scale = ~ z, control = list(optimizer = "n")),
  opt_abbrev   = ls(scale = ~ z, control = list(optimizer = "nlmi")),
  opt_full     = ls(scale = ~ z, control = list(optimizer = "nlminb")),
  optm_bogus   = ls(scale = ~ z, control = list(optmethod = "bogus")),
  optm_bogus2  = ls(scale = ~ z, control = list(optimizer = "optim", optmethod = "bogus")))
write_json(list(d = as.list(d), tb = as.list(tb), cases = out), "oracle.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
