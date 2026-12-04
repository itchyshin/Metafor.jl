# SPDX-License-Identifier: GPL-2.0-only
# R oracle for the translation group "Other rma.mv extractor/diagnostic methods":
#   ranef.rma.mv, weights.rma.mv, residuals.rma (rma.mv fits), anova.rma (rma.mv fits),
#   cooks.distance.rma.mv, dfbetas.rma.mv.
# metafor (c) Wolfgang Viechtbauer, GPL-2.0-or-later. Simulated data only (no dataset rows).
# Run:  Rscript make_Other_rma_mv_extractor_diagnostic_methods.R   (writes the golden JSON beside this file)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages({ library(metafor); library(jsonlite) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
out_file <- file.path(here, "Other_rma_mv_extractor_diagnostic_methods.json")

set.seed(20261128)

## ---- data set 1: three-level (study / esid) with a moderator and one missing yi -----------------------------
nper <- c(3, 2, 4, 3, 2, 3, 4, 2, 3, 4)
d1 <- data.frame(study = rep(sprintf("s%02d", seq_along(nper)), nper))
d1$esid <- ave(seq_len(nrow(d1)), d1$study, FUN = seq_along)
d1$xi <- round(runif(nrow(d1), 0, 2), 3)
u_s <- rnorm(length(nper), 0, 0.3)[as.integer(factor(d1$study))]
d1$vi <- round(runif(nrow(d1), 0.01, 0.08), 4)
d1$yi <- round(0.2 + 0.15 * d1$xi + u_s + rnorm(nrow(d1), 0, 0.15) + rnorm(nrow(d1), 0, sqrt(d1$vi)), 4)
d1$yi[5] <- NA
d1$wt <- round(runif(nrow(d1), 0.5, 2), 3)

## ---- data set 2: bivariate (outcome A/B within study), block-diagonal V, one study with only A -------------
ns <- 14
d2 <- data.frame(study = rep(sprintf("t%d", 1:ns), each = 2), outcome = rep(c("A", "B"), ns))
d2 <- d2[!(d2$study == "t9" & d2$outcome == "B"), ]
d2$region <- c("north", "south", "east")[as.integer(factor(d2$study)) %% 3 + 1]
d2$vi <- round(runif(nrow(d2), 0.01, 0.04), 4)
# true study effects: bivariate normal, sd 0.3 for both outcomes, correlation 0.6 (interior estimates wanted)
zA <- rnorm(ns); zB <- 0.6 * zA + sqrt(1 - 0.6^2) * rnorm(ns)
sid <- as.integer(sub("t", "", d2$study))
u2 <- ifelse(d2$outcome == "A", 0.3 * zA[sid], 0.3 * zB[sid])
d2$yi <- round(ifelse(d2$outcome == "A", 0.3, 0.1) + u2 + rnorm(nrow(d2), 0, sqrt(d2$vi)), 4)
rownames(d2) <- NULL
V2 <- vcalc(vi, cluster = study, obs = outcome, rho = 0.5, data = d2)

fit1 <- rma.mv(yi, vi, mods = ~ xi, random = ~ 1 | study/esid, data = d1)
fit0 <- rma.mv(yi, vi, random = ~ 1 | study/esid, data = d1)
fit1ml <- rma.mv(yi, vi, mods = ~ xi, random = ~ 1 | study/esid, data = d1, method = "ML")
fit0ml <- rma.mv(yi, vi, random = ~ 1 | study/esid, data = d1, method = "ML")
fit1t <- rma.mv(yi, vi, mods = ~ xi, random = ~ 1 | study/esid, data = d1, test = "t", dfs = "contain")
fitW <- rma.mv(yi, vi, mods = ~ xi, random = ~ 1 | study/esid, data = d1, W = wt)
fitG <- rma.mv(yi, V2, mods = ~ outcome - 1, random = ~ outcome | study, struct = "UN", data = d2)
fitGcs <- rma.mv(yi, V2, mods = ~ outcome - 1, random = ~ outcome | study, struct = "CS", data = d2, test = "t")
fitGH <- rma.mv(yi, V2, mods = ~ outcome - 1, random = list(~ outcome | study, ~ outcome | region),
                struct = c("CS", "ID"), data = d2)
fitSG <- rma.mv(yi, V2, mods = ~ outcome - 1, random = list(~ 1 | region, ~ outcome | study), struct = "CS", data = d2)

## ---- converters -----------------------------------------------------------------------------------------
num <- function(v) { v <- as.vector(v); if (is.null(v)) NULL else unname(v) }
df_json <- function(d) {
  o <- lapply(as.list(d), num)
  o$rownames <- rownames(d)
  o
}
mat_json <- function(m) list(dim = dim(m), data = as.vector(as.matrix(m)), rownames = rownames(m), colnames = colnames(m))
ranef_json <- function(r) {
  if (!is.null(r$pred) && !is.null(r$vcov)) {
    return(list(pred = lapply(r$pred, df_json), vcov = lapply(r$vcov, function(m) mat_json(as.matrix(m))),
                names = names(r$pred)))
  }
  list(pred = lapply(r, df_json), names = names(r))
}
named <- function(v) list(values = num(v), names = names(v))
with_na <- function(na, expr) { op <- options(na.action = na); on.exit(options(op)); force(expr) }
err <- function(expr) tryCatch({ expr; NA_character_ }, error = function(e) conditionMessage(e))
anova_json <- function(a) {
  o <- unclass(a)
  keep <- intersect(names(o), c("QM", "QMdf", "QMp", "btt", "k", "p", "m", "test", "Xb", "se", "zval", "pval", "ddf",
                                "LRT", "parms.f", "parms.r", "QE.f", "QE.r", "tau2.f", "tau2.r", "R2", "method", "type"))
  out <- lapply(o[keep], function(z) if (is.numeric(z)) num(z) else z)
  if (!is.null(o$hyp)) out$hyp <- o$hyp[[1]]
  if (!is.null(o$fit.stats.f)) { out$fit.stats.f <- named(o$fit.stats.f); out$fit.stats.r <- named(o$fit.stats.r) }
  out
}

res <- list()
res$meta <- list(metafor = as.character(packageVersion("metafor")), R = R.version.string,
                 note = "simulated data; tolerances 1e-8 relative on closed-form output; fits are iterative (REML/ML via nlminb)")
res$data <- list(d1 = as.list(d1), d2 = as.list(d2), V2 = mat_json(V2))

fitinfo <- function(f) list(beta = num(f$beta), sigma2 = num(f$sigma2), tau2 = num(f$tau2), rho = num(f$rho),
                            gamma2 = num(f$gamma2), phi = num(f$phi), vb = num(f$vb))
res$fits <- lapply(list(fit1 = fit1, fit0 = fit0, fit1ml = fit1ml, fit0ml = fit0ml, fit1t = fit1t, fitW = fitW,
                        fitG = fitG, fitGcs = fitGcs, fitGH = fitGH, fitSG = fitSG), fitinfo)

## ---- ranef ----------------------------------------------------------------------------------------------
res$ranef <- list(
  fit1 = ranef_json(ranef(fit1)),
  fit1_level90 = ranef_json(ranef(fit1, level = 90)),
  fit1_expand = ranef_json(ranef(fit1, expand = TRUE)),
  fit1_vcov = ranef_json(ranef(fit1, vcov = TRUE)),
  fit1_transf_exp = ranef_json(ranef(fit1, transf = exp)),
  fit1_naexclude = ranef_json(with_na("na.exclude", ranef(fit1))),
  fit1t = ranef_json(ranef(fit1t)),
  fitG = ranef_json(ranef(fitG)),
  fitG_vcov = ranef_json(ranef(fitG, vcov = TRUE)),
  fitGcs = ranef_json(ranef(fitGcs)),
  fitGH = ranef_json(ranef(fitGH)),
  fitSG = ranef_json(ranef(fitSG)),
  fitW_error = err(ranef(fitW))
)

## ---- weights --------------------------------------------------------------------------------------------
res$weights <- list(
  fit1_diagonal = named(weights(fit1)),
  fit1_matrix = mat_json(weights(fit1, type = "matrix")),
  fit1_naexclude = named(with_na("na.exclude", weights(fit1))),
  fit1_matrix_naexclude = mat_json(with_na("na.exclude", weights(fit1, type = "matrix"))),
  fit1_nafail_error = err(with_na("na.fail", weights(fit1))),
  fit0_rowsum = named(weights(fit0, type = "rowsum")),
  fit1_rowsum_error = err(weights(fit1, type = "rowsum")),
  fitW_diagonal = named(weights(fitW)),
  fitW_matrix = mat_json(weights(fitW, type = "matrix")),
  fitG_diagonal = named(weights(fitG)),
  fitG_matrix = mat_json(weights(fitG, type = "matrix"))
)

## ---- residuals ------------------------------------------------------------------------------------------
rt <- c("response", "pearson", "cholesky", "rstandard", "rstudent")
res$residuals <- list(
  fit1 = setNames(lapply(rt, function(t) named(residuals(fit1, type = t))), rt),
  fit1_naexclude = setNames(lapply(c("response", "pearson", "cholesky"),
                                   function(t) named(with_na("na.exclude", residuals(fit1, type = t)))),
                            c("response", "pearson", "cholesky")),
  fitG = setNames(lapply(rt, function(t) named(residuals(fitG, type = t))), rt),
  fit1_nafail_error = err(with_na("na.fail", residuals(fit1)))
)

## ---- anova ----------------------------------------------------------------------------------------------
res$anova <- list(
  fit1_default = anova_json(anova(fit1)),
  fit1_btt1 = anova_json(anova(fit1, btt = 1)),
  fit1_btt12_rhs = anova_json(anova(fit1, btt = 1:2, rhs = c(0.1, 0.2))),
  fit1_X = anova_json(anova(fit1, X = c(1, 1))),
  fit1_Xmat_rhs = anova_json(anova(fit1, X = rbind(c(1, 0), c(1, 1), c(1, 2)), rhs = 0.1)),
  fit1_Xmat_rankdef = anova_json(anova(fit1, X = rbind(c(1, 1), c(2, 2)))),
  fit1_btt_list = lapply(unclass(anova(fit1, btt = list(1, 2))), anova_json),
  fit1_btt_list_bonf = lapply(unclass(anova(fit1, btt = list(1, 2), adjust = TRUE)), anova_json),
  fit1t_default = anova_json(anova(fit1t)),
  fit1t_X = anova_json(anova(fit1t, X = rbind(c(1, 0.5), c(0, 1)))),
  fitG_X = anova_json(anova(fitG, X = c(1, -1))),
  fitGcs_X = anova_json(anova(fitGcs, X = rbind(c(1, -1), c(1, 0)))),
  lrt_ml = anova_json(suppressWarnings(anova(fit1ml, fit0ml))),
  lrt_ml_swapped = anova_json(suppressWarnings(anova(fit0ml, fit1ml))),
  lrt_reml_warn = anova_json(suppressWarnings(anova(fit1, fit0))),
  lrt_reml_warning = tryCatch({ anova(fit1, fit0); NA_character_ }, warning = function(w) conditionMessage(w)),
  lrt_refit = anova_json(anova(fit1, fit0, refit = TRUE)),
  wald_models = anova_json(anova(fit1, fit0, test = "Wald")),
  lrt_df = anova_json(anova(fitG, fitGcs, df = 1)),
  lrt_G = anova_json(anova(fitG, fitGcs)),
  same_parms_error = err(anova(fit1, fit1)),
  mismatch_error = err(anova(fit1, fit0ml)),
  diffdata_error = err(anova(fit1, fitG))
)

## ---- cooks.distance / dfbetas ---------------------------------------------------------------------------
dfb_json <- function(d) df_json(d)
res$cooks <- list(
  fit1 = named(cooks.distance(fit1)),
  fit1_cluster = named(cooks.distance(fit1, cluster = d1$study)),
  fit1_btt2 = named(cooks.distance(fit1, btt = 2)),
  fit1_noreest = named(cooks.distance(fit1, reestimate = FALSE)),
  fit1_naexclude = named(with_na("na.exclude", cooks.distance(fit1))),
  fitG = named(cooks.distance(fitG)),
  fitG_cluster = named(cooks.distance(fitG, cluster = d2$study))
)
res$dfbetas <- list(
  fit1 = dfb_json(dfbetas(fit1)),
  fit1_cluster = dfb_json(dfbetas(fit1, cluster = d1$study)),
  fit1_noreest = dfb_json(dfbetas(fit1, reestimate = FALSE)),
  fitG = dfb_json(dfbetas(fitG)),
  fitG_cluster = dfb_json(dfbetas(fitG, cluster = d2$study))
)

writeLines(toJSON(res, auto_unbox = TRUE, digits = NA, na = "null", null = "null", pretty = FALSE), out_file)
cat("wrote", out_file, "\n")
