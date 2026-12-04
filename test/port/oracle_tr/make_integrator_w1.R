# SPDX-License-Identifier: GPL-2.0-only
# Oracle for test/port/runtests_integrator_w1.jl: what R prints (metafor 5.3-4, Viechtbauer) for the behaviours closed
# by the Julia integrator after Wave 1: fit digits (rma(..., digits =) and a second fit with equal coefficients),
# predict() digits and addx, profile() printing, AIC()/BIC()/fitstats() tables, update()/formula() on any fit,
# a regular-expression btt in rma(), and the metadat datasets (values and factor levels). Simulated data only, plus
# the metadat datasets bundled with the package.
# Text cases store paste(capture.output(<expr>), collapse = "\n").
# Run: Rscript make_integrator_w1.R  (writes integrator_w1.json beside it)

.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages({ library(metafor); library(jsonlite) })
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args0[grep("^--file=", args0)])))
cap <- function(expr) paste(capture.output(expr), collapse = "\n")
out <- list(); add <- function(id, v) out[[id]] <<- v

set.seed(20261129)
k <- 14
D <- data.frame(study = rep(1:7, each = 2), id = 1:k)
D$x <- round(rnorm(k), 3)
D$x2 <- round(runif(k), 3)
D$vi <- round(runif(k, 0.01, 0.08), 4)
D$yi <- round(0.3 + 0.25 * D$x + rep(rnorm(7, 0, 0.25), each = 2) + rnorm(k, 0, 0.1) + rnorm(k, 0, sqrt(D$vi)), 4)
add("data", as.list(D))

# fit digits; a second fit with the same coefficients keeps the default digits
r_d2 <- rma(yi, vi, data = D, digits = 2)
r_def <- rma(yi, vi, data = D)
add("fit_digits2", cap(r_d2))
add("fit_default", cap(r_def))
add("pred_inherit_d2", cap(predict(r_d2)))
add("pred_default", cap(predict(r_def)))

# predict() digits and addx
rm <- rma(yi, vi, mods = ~ x, data = D)
add("pred_mods_d3", cap(predict(rm, newmods = c(-1, 0, 1), digits = 3)))
add("pred_mods_addx", cap(predict(rm, newmods = c(-1, 0.5), addx = TRUE)))

# profile() printing
r_ml <- rma(yi, vi, data = D, method = "ML")
add("profile_uni", cap(print(profile(r_ml, steps = 5, plot = FALSE, progbar = FALSE))))
mv <- rma.mv(yi, vi, random = ~ 1 | study/id, data = D)
add("mv_digits2", cap(rma.mv(yi, vi, random = ~ 1 | study/id, data = D, digits = 2)))
add("profile_mv_s1", cap(print(profile(mv, sigma2 = 1, steps = 4, plot = FALSE, progbar = FALSE))))

# AIC / BIC / fitstats of two models (R takes the row / column names from the arguments)
r_fe <- rma(yi, vi, data = D, method = "FE")
add("aic2", cap(AIC(r_ml, r_fe)))
add("aicc2", cap(AIC(r_ml, r_fe, correct = TRUE)))
add("bic2", cap(BIC(r_ml, r_fe)))
add("fitstats2", cap(fitstats(r_ml, r_fe)))

# update() and formula() on fits made without any extra call bookkeeping
add("update_uni_mods", cap(update(r_ml, ~ . + x)))
add("update_uni_method", cap(update(r_ml, method = "DL")))
add("formula_rm", paste(deparse(formula(rm)), collapse = ""))
add("update_rm_x2", cap(update(rm, ~ . + x2)))
add("update_mv_ml", cap(update(mv, method = "ML")))

# btt as a regular expression in rma()
add("btt_regex", cap(rma(yi, vi, mods = ~ x + x2, data = D, btt = "^x$")))

# datasets: values and factor levels
bcg <- metadat::dat.bcg
add("bcg", list(names = names(bcg), tpos = bcg$tpos, author = bcg$author, alloc = as.character(bcg$alloc)))
du <- metadat::dat.dumouchel1994
fac <- names(du)[vapply(du, is.factor, TRUE)]
add("dumouchel_factors", lapply(setNames(fac, fac), function(n) list(levels = levels(du[[n]]), values = as.character(du[[n]]))))

# emmprep(): what it hands to emmeans::qdrg(), and its verbose messages
eb <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = metadat::dat.bcg)
re <- rma(yi, vi, mods = ~ ablat + alloc, data = eb, test = "knha")
txt <- cap(e1 <- emmprep(re, verbose = TRUE))
add("emm_uni", list(bhat = unname(e1@bhat), names = names(e1@bhat), V = unname(e1@V), tran = e1@misc$tran,
                    sigma = e1@misc$sigma, df = e1@dfargs$df, verbose = txt))
me <- rma.mv(yi, vi, mods = ~ ablat, random = ~ 1 | trial, data = eb)
txt <- cap(e2 <- emmprep(me, verbose = TRUE))
add("emm_mv", list(bhat = unname(e2@bhat), V = unname(e2@V), tran = e2@misc$tran, sigma = e2@misc$sigma,
                   df = if (is.finite(e2@dfargs$df)) e2@dfargs$df else "Inf", verbose = txt))

writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, null = "null", na = "null", pretty = FALSE),
           file.path(here, "integrator_w1.json"))
cat("wrote", file.path(here, "integrator_w1.json"), "\n")
