# SPDX-License-Identifier: GPL-2.0-only
# j32 (lane jl-emm-frames-14dec): what R records as the call of a selection model, and what formula() returns for it.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j32_emmframes.R   (from this folder)
suppressMessages({library(metafor); library(jsonlite)})
datc <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
res_ml  <- rma(yi, vi, mods = ~ ablat, data = datc, method = "ML")
res_int <- rma(yi, vi, data = datc, method = "ML")
res_re  <- rma(yi, vi, mods = ~ ablat, data = datc, method = "REML")
s1 <- suppressWarnings(selmodel(res_ml, type = "logistic"))
s2 <- suppressWarnings(selmodel(res_int, type = "halfnorm"))
s3 <- suppressWarnings(selmodel(res_re, type = "logistic"))
u1 <- suppressWarnings(update(s1, type = "halfnorm"))
cl <- function(x) list(fn = as.character(x$call[[1]]), argnames = names(as.list(x$call))[-1], text = paste(deparse(x$call), collapse = ""))
fo <- function(x, t = "mods") { f <- formula(x, type = t); if (is.null(f)) "NULL" else paste(deparse(f), collapse = "") }
out <- list(
  call_s1 = cl(s1), call_s2 = cl(s2), call_u1 = cl(u1), call_rma = cl(res_ml),
  formula = list(s1_mods = fo(s1), s1_yi = fo(s1, "yi"), s2_mods = fo(s2), s3_mods = fo(s3), res_ml = fo(res_ml)),
  beta_u1 = as.numeric(u1$beta), delta_u1 = as.numeric(u1$delta))
writeLines(toJSON(list(R = R.version.string, metafor = as.character(packageVersion("metafor")), cases = out), auto_unbox = TRUE, pretty = TRUE, digits = NA), "oracle-j32-emmframes.json")
