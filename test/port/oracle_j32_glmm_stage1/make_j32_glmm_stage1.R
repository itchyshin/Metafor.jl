# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_j32_glmm_stage1.jl (lane jl-glmm-14dec): rma.glmm fits whose end point depends on stage 1 of glmer() (minqa::bobyqa):
#   - UM.FS on a table with a zero-heterogeneity estimate (R's theta is exactly 0, so tau2 is 0 and print() shows "0" for tau),
#   - UM.RS (two random effects) on dat.bcg, without and with cor = TRUE.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j32_glmm_stage1.R  (from this folder)
suppressPackageStartupMessages(library(metafor)); library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
out <- list()
tz <- data.frame(ai = c(0, 3, 0, 8, 5, 2), bi = c(20, 17, 25, 12, 15, 18), ci = c(0, 6, 2, 11, 9, 0), di = c(20, 14, 23, 9, 11, 20))
nums <- function(r) list(beta = as.numeric(r$beta), se = as.numeric(r$se), zval = as.numeric(r$zval), ci.lb = as.numeric(r$ci.lb), ci.ub = as.numeric(r$ci.ub),
                         vb = as.numeric(r$vb), tau2 = r$tau2, sigma2 = if (is.na(r$sigma2)) NULL else r$sigma2, rho = if (is.na(r$rho)) NULL else r$rho)
r <- rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = tz, model = "UM.FS")
out$tzero <- c(nums(r), list(print = capture.output(print(r)), summary = capture.output(print(summary(r)))))
r <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, model = "UM.RS")
out$umrs <- nums(r)
r <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, model = "UM.RS", cor = TRUE)
out$umrs_cor <- nums(r)
out$meta <- list(metafor = as.character(packageVersion("metafor")), R = R.version.string)
writeLines(toJSON(out, auto_unbox = FALSE, pretty = TRUE, digits = NA, na = "string"), "oracle-j32-glmm-stage1.json")
