# SPDX-License-Identifier: GPL-2.0-only
# Oracle for the Jl-B dispatch lane (test/port/runtests_dispatch_jlb.jl): what R gives for the class-dispatched generics
# confint(), profile(), rstudent(), predict() on rma.mv fits; confint(), predict(), fitted(), residuals(), anova() on
# selection models; predict(hetvar =), anova(btt = <regex>), the same-data warning of AIC(); the matreg generics;
# model.matrix(); permutest() on rma.ls (metafor 5.3-4, Viechtbauer). Simulated data only.
# Text cases store paste(capture.output(<expr>), collapse = "\n").
# Run: Rscript make_dispatch_jlb.R  (writes dispatch_jlb.json beside it)

.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages({ library(metafor); library(jsonlite) })
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args0[grep("^--file=", args0)])))
cap <- function(expr) paste(capture.output(expr), collapse = "\n")
out <- list(); add <- function(id, v) out[[id]] <<- v

# ---- data A: two-level data, 8 studies x 2 estimates
set.seed(20261128)
k <- 16
A <- data.frame(study = rep(1:8, each = 2), id = 1:k)
A$xi <- round(rnorm(k), 3)
u <- rep(rnorm(8, 0, 0.3), each = 2)
A$vi <- round(runif(k, 0.01, 0.06), 4)
A$yi <- round(0.2 + 0.1 * A$xi + u + rnorm(k, 0, 0.15) + rnorm(k, 0, sqrt(A$vi)), 4)

mv <- rma.mv(yi, vi, random = ~ 1 | study/id, data = A)
ci_all <- confint(mv)
add("mv_confint_all", list(s1 = unname(ci_all[[1]]$random[1, ]), s2 = unname(ci_all[[2]]$random[1, ]), text = cap(ci_all)))
ci1 <- confint(mv, sigma2 = 1)
add("mv_confint_s1", list(est = unname(ci1$random[, 1]), lb = unname(ci1$random[, 2]), ub = unname(ci1$random[, 3]),
                          text = cap(ci1)))
cif <- confint(mv, fixed = TRUE, sigma2 = 2)
add("mv_confint_fixed_s2", list(fixed = unname(cif$fixed[1, ]), random = unname(cif$random[1, ])))
pr <- profile(mv, sigma2 = 1, steps = 5, plot = FALSE, progbar = FALSE)
add("mv_profile_s1", list(sigma2 = pr$sigma2, ll = pr$ll))
rs <- rstudent(mv)
add("mv_rstudent", list(resid = unname(rs$resid), se = unname(rs$se), z = unname(rs$z)))
add("mv_predict", cap(predict(mv)))
add("mv_predict_exp", cap(predict(mv, transf = exp)))
mvx <- rma.mv(yi, vi, mods = ~ xi, random = ~ 1 | study/id, data = A)
add("mvx_predict_exp_d3", cap(predict(mvx, newmods = c(-1, 0, 1), transf = exp, digits = 3)))
add("mvx_predict_hetvar", cap(predict(mvx, newmods = c(-1, 0, 1), hetvar = 0.1)))

res <- rma(yi, vi, data = A)
add("uni_predict_hetvar", cap(predict(res, hetvar = 0.05)))
pru <- profile(res, steps = 5, plot = FALSE, progbar = FALSE)
add("uni_profile", list(tau2 = pru$tau2, ll = pru$ll))
resm <- rma(yi, vi, mods = ~ xi, data = A)
add("uni_anova_btt_regex", cap(anova(resm, btt = "^x")))
add("uni_model_matrix", unname(model.matrix(resm)))
r15 <- rma(yi, vi, data = A[1:15, ])
w <- NULL
withCallingHandlers(AIC(res, r15), warning = function(cnd) { w <<- conditionMessage(cnd); invokeRestart("muffleWarning") })
add("aic_same_data_warning", w)
ls <- rma(yi, vi, mods = ~ xi, scale = ~ xi, data = A)
pl <- permutest(ls, iter = 100, seed = 11, progbar = FALSE)
add("ls_permutest", list(pval = unname(pl$pval), pval_alpha = unname(pl$pval.alpha), QMp = pl$QMp, QSp = pl$QSp))

# ---- data B: selection models
set.seed(7)
k2 <- 30
B <- data.frame(vi = round(runif(k2, 0.01, 0.1), 4))
B$yi <- round(0.3 + rnorm(k2, 0, 0.2) + rnorm(k2, 0, sqrt(B$vi)), 4)
B$xi <- round(rnorm(k2), 3)
sel <- selmodel(rma(yi, vi, data = B), type = "stepfun", steps = 0.05)
cs <- confint(sel)
add("sel_confint", list(tau2 = unname(cs[[1]]$random[1, ]), delta = unname(cs[[2]]$random[1, ]), text = cap(cs)))
add("sel_predict", cap(predict(sel)))
add("sel_predict_exp", cap(predict(sel, transf = exp)))
add("sel_fitted", unname(fitted(sel)))
add("sel_residuals", unname(residuals(sel)))
sel2 <- selmodel(rma(yi, vi, mods = ~ xi, data = B), type = "stepfun", steps = 0.05)
add("sel2_anova", cap(anova(sel2)))
add("sel2_fitted", unname(fitted(sel2)))
add("sel2_predict", cap(predict(sel2, newmods = c(0, 1))))

# ---- matreg
Rm <- matrix(c(1, 0.4, 0.3, 0.4, 1, 0.2, 0.3, 0.2, 1), 3, 3)
mr <- matreg(1, 2:3, R = Rm, n = 100)
add("matreg", list(coef = unname(coef(mr)), vcov = unname(vcov(mr)), AIC = AIC(mr), BIC = BIC(mr), sigma = sigma(mr),
                   logLik = as.numeric(logLik(mr)), confint = cap(confint(mr)), predict = cap(predict(mr, newmods = c(1, 0))),
                   summary = cap(summary(mr))))

data <- list(A = A, B = B)
write_json(list(data = data, cases = out), file.path(here, "dispatch_jlb.json"), digits = NA, auto_unbox = TRUE,
           pretty = FALSE, na = "null")
cat("wrote", file.path(here, "dispatch_jlb.json"), "\n")
