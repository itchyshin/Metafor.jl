# SPDX-License-Identifier: GPL-2.0-only
# J31 lane jl-regtestresult-deep-13dec (13 December 2026): what R's regtest() returns.
# * the element names of the "regtest" list (13 names; the class does not inherit from the model, so the model's elements are not
#   elements of the result);
# * for model = "lm", the "lm" object R keeps in $fit (lm.wfit: coefficients, residuals, fitted.values, effects, weights, rank, assign,
#   qr (qr, qraux, pivot, tol, rank), df.residual, model);
# * the test results and the printed text with ret.fit = TRUE (the summary of the weighted lm).
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j31_regtestresult.R
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
yi <- as.numeric(dat$yi); vi <- as.numeric(dat$vi); ablat <- as.numeric(dat$ablat)
yiNA <- yi; yiNA[c(2, 5)] <- NA
num <- function(x) if (is.null(x)) NULL else unname(as.numeric(x))
lmparts <- function(f) list(
  names = names(f), coefficients = num(f$coefficients), coef_names = names(f$coefficients), residuals = num(f$residuals),
  fitted_values = num(f$fitted.values), effects = num(f$effects), effects_names = names(f$effects), weights = num(f$weights),
  rank = f$rank, assign = f$assign, qr = num(f$qr$qr), qr_dim = dim(f$qr$qr), qraux = num(f$qr$qraux), pivot = f$qr$pivot,
  tol = f$qr$tol, qr_rank = f$qr$rank, df_residual = f$df.residual, model_names = names(f$model), model_yi = num(f$model$yi),
  model_X = num(f$model$X), model_w = num(f$model[["(weights)"]]))
one <- function(r) list(names = names(r), zval = num(r$zval), pval = num(r$pval), dfs = num(r$dfs), est = num(r$est),
  ci_lb = num(r$ci.lb), ci_ub = num(r$ci.ub), method = r$method,
  fit = if (inherits(r$fit, "lm")) lmparts(r$fit) else list(class = class(r$fit)),
  text = capture.output(print(r, ret.fit = TRUE)))
fit0 <- rma(yi, vi); fitm <- rma(yi, vi, mods = ~ ablat); fitna <- suppressWarnings(rma(yiNA, vi))
out <- list(yi = yi, vi = vi, ablat = ablat,
  lm_sei = one(regtest(fit0, model = "lm")),
  lm_vi = one(regtest(fit0, model = "lm", predictor = "vi")),
  lm_mods = one(regtest(fitm, model = "lm")),
  lm_na = one(suppressWarnings(regtest(fitna, model = "lm"))),
  lm_vec = one(regtest(yi, vi = vi, model = "lm")),
  rma_sei = one(regtest(fit0)),
  rma_vec = one(regtest(yi, vi = vi)))
writeLines(toJSON(out, auto_unbox = TRUE, digits = I(17), na = "string", null = "null"), "oracle-j31-regtestresult.json")
