# SPDX-License-Identifier: GPL-2.0-only
# R oracle for the translation group "Printing of permutest/gosh/profile/selmodel objects":
#   print.permutest.rma.uni (incl. the permutest.rma.ls branches), print.gosh.rma, print.profile.rma and the
#   rma.uni.selmodel branch of print.rma.uni (metafor 5.3-4, Copyright (C) Wolfgang Viechtbauer).
# Each case stores the fields that the print method reads ("fields", NA -> null) and the exact console text
# (capture.output(print(...)) joined by "\n").  The ports render from the fields, so the comparison tests
# printing only (fits / permutations are not recomputed).  Simulated data only.
# Run: Rscript make_Printing_of_permutest_gosh_profile_selmodel_objects.R   (writes the .json beside it)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages(library(metafor))
library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80, show.signif.stars = TRUE)

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
out_json <- file.path(here, "Printing_of_permutest_gosh_profile_selmodel_objects.json")

txt <- function(expr) paste(capture.output(expr), collapse = "\n")
nmd <- function(v) if (is.null(v)) NULL else list(names = if (is.null(rownames(v))) names(v) else rownames(v), values = c(v))
cases <- list()
add <- function(name, kind, fields, text, args = list()) {
  cases[[length(cases) + 1L]] <<- list(name = name, kind = kind, fields = fields, args = args, text = text)
}

## ---------------------------------------------------------------- simulated data
set.seed(20261128)
k <- 8
dat <- data.frame(yi = round(rnorm(k, 0.3, 0.4), 4), vi = round(runif(k, 0.02, 0.2), 4),
                  x1 = round(rnorm(k), 3), x2 = round(rnorm(k), 3))
k2 <- 30
dat2 <- data.frame(vi = round(runif(k2, 0.01, 0.15), 4))
dat2$yi <- round(rnorm(k2, 0.25 + 0.3 * sqrt(dat2$vi), sqrt(dat2$vi + 0.04)), 4)
dat2$x1 <- round(rnorm(k2), 3)
dat2$study <- rep(1:10, each = 3)
dat2$est <- 1:k2

## ---------------------------------------------------------------- permutest
pfields <- function(p) {
  f <- list(class = class(p), int.only = p$int.only, m = p$m, btt = p$btt, skip.beta = p$skip.beta, test = p$test,
            QM = p$QM, QMdf = p$QMdf, QMp = p$QMp, beta = nmd(p$beta), se = c(p$se), zval = c(p$zval),
            ddf = c(p$ddf), pval = c(p$pval), ci.lb = c(p$ci.lb), ci.ub = c(p$ci.ub), permci = p$permci,
            digits = as.list(p$digits))
  if (inherits(p, "permutest.rma.ls")) {
    f <- c(f, list(Z.int.only = p$Z.int.only, m.alpha = p$m.alpha, att = p$att, skip.alpha = p$skip.alpha,
                   QS = p$QS, QSdf = p$QSdf, QSp = p$QSp, alpha = nmd(p$alpha), se.alpha = c(p$se.alpha),
                   zval.alpha = c(p$zval.alpha), ddf.alpha = c(p$ddf.alpha), pval.alpha = c(p$pval.alpha),
                   ci.lb.alpha = c(p$ci.lb.alpha), ci.ub.alpha = c(p$ci.ub.alpha)))
  }
  f
}
addp <- function(name, p, ...) {
  a <- list(...)
  add(name, "permutest", pfields(p), txt(do.call(print, c(list(p), a))), args = a)
}

r0 <- rma(yi, vi, data = dat)
set.seed(1); p1 <- permutest(r0, progbar = FALSE)                               # exact (2^8 sign flips)
addp("perm_intonly_exact", p1)
addp("perm_intonly_nostars", p1, signif.stars = FALSE)
r1 <- rma(yi, vi, mods = ~ x1 + x2, data = dat)
set.seed(2); p2 <- permutest(r1, iter = 200, progbar = FALSE)
addp("perm_mods_z", p2)
addp("perm_mods_z_digits2", p2, digits = 2)
addp("perm_mods_z_num_legendNA", p2, num = TRUE, legend = NA)
addp("perm_mods_z_legendFALSE_nosignif", p2, legend = FALSE, signif.stars = FALSE)
set.seed(3); p2b <- permutest(r1, iter = 200, btt = 2, progbar = FALSE)
addp("perm_mods_btt2", p2b)
r2 <- rma(yi, vi, mods = ~ x1 + x2, data = dat, test = "knha")
set.seed(4); p3 <- suppressWarnings(permutest(r2, iter = 100, permci = TRUE, progbar = FALSE))
addp("perm_mods_knha_permci", p3)
addp("perm_mods_knha_permci_digits3_num", p3, digits = 3, num = TRUE)
r3 <- rma(yi, vi, data = dat, test = "t")
set.seed(5); p4 <- permutest(r3, iter = 100, progbar = FALSE)
addp("perm_intonly_t_random", p4)
set.seed(6); p4b <- suppressWarnings(permutest(r0, exact = TRUE, permci = TRUE, progbar = FALSE))
addp("perm_intonly_exact_permci", p4b)
# location-scale
r4 <- rma(yi, vi, mods = ~ x1, scale = ~ x2, data = dat)
set.seed(7); p5 <- suppressWarnings(permutest(r4, iter = 100, progbar = FALSE))
addp("perm_ls_z", p5)
addp("perm_ls_z_nostars", p5, signif.stars = FALSE)
r5 <- rma(yi, vi, scale = ~ x2, data = dat, test = "t")
set.seed(8); p6 <- suppressWarnings(permutest(r5, iter = 100, progbar = FALSE))
addp("perm_ls_intonly_t", p6)
r6 <- rma(yi, vi, mods = ~ x1 + x2, scale = ~ x1 + x2, data = dat, test = "t")
set.seed(9); p7 <- suppressWarnings(permutest(r6, iter = 60, progbar = FALSE))
addp("perm_ls_mods_t_num", p7, num = TRUE)

## ---------------------------------------------------------------- gosh
gfields <- function(g) list(fit = g$fit, method = g$method, digits = as.list(g$digits),
                            res_names = colnames(g$res), res = lapply(as.list(g$res), function(v) c(v)))
addg <- function(name, g, ...) {
  a <- list(...)
  add(name, "gosh", gfields(g), txt(do.call(print, c(list(g), a))), args = a)
}
d6 <- dat[1:6, ]
g1 <- gosh(rma(yi, vi, data = d6), progbar = FALSE)
addg("gosh_RE_intonly", g1)
addg("gosh_RE_intonly_digits2", g1, digits = 2)
g2 <- gosh(rma(yi, vi, data = d6, method = "FE"), progbar = FALSE)
addg("gosh_FE_intonly", g2)
g3 <- gosh(rma(yi, vi, mods = ~ x1, data = d6), progbar = FALSE)
addg("gosh_RE_mods", g3)
g4 <- gosh(rma(yi, vi, mods = ~ x1, data = d6, method = "EE"), progbar = FALSE)
addg("gosh_EE_mods", g4)
g5 <- gosh(rma(yi, vi, mods = ~ x1 + x2, data = dat, method = "DL"), progbar = FALSE)
addg("gosh_DL_mods2_digits3", g5, digits = 3)
g6 <- g1                                     # edge case: some failed fits (NA rows, fit = FALSE)
g6$fit[c(5, 20, 40)] <- FALSE
g6$res[c(5, 20, 40), ] <- NA
addg("gosh_RE_failedfits", g6)

## ---------------------------------------------------------------- profile
prof_part <- function(p) list(names = names(p)[1:2], v1 = c(p[[1]]), v2 = c(p[[2]]))
prfields <- function(pr) {
  if (pr$comps == 1) return(list(comps = 1, parts = list(prof_part(pr)), part_names = NULL))
  keep <- names(pr) != "comps"
  list(comps = pr$comps, part_names = names(pr)[keep], parts = unname(lapply(unclass(pr)[keep], prof_part)))
}
addpr <- function(name, pr) add(name, "profile", prfields(pr), txt(print(pr)))
pr1 <- profile(r0, steps = 6, progbar = FALSE, plot = FALSE)
addpr("prof_uni_RE", pr1)
pr1b <- profile(rma(yi, vi, mods = ~ x1, data = dat, method = "ML"), steps = 5, xlim = c(0, 2), progbar = FALSE, plot = FALSE)
addpr("prof_uni_ML_mods_xlim", pr1b)
m3 <- rma.mv(yi, vi, random = ~ 1 | study/est, data = dat2)
pr2 <- profile(m3, steps = 4, progbar = FALSE, plot = FALSE)
addpr("prof_mv_two_sigma2", pr2)
pr2b <- profile(m3, sigma2 = 2, steps = 4, progbar = FALSE, plot = FALSE)
addpr("prof_mv_sigma2_2", pr2b)
rls <- rma(yi, vi, scale = ~ x1, data = dat2)
pr3 <- suppressWarnings(profile(rls, steps = 4, progbar = FALSE, plot = FALSE))
addpr("prof_ls_two_alpha", pr3)
sel_hn <- selmodel(rma(yi, vi, data = dat2), type = "halfnorm")
pr4 <- suppressWarnings(profile(sel_hn, steps = 4, progbar = FALSE, plot = FALSE))
addpr("prof_sel_tau2_delta", pr4)

## ---------------------------------------------------------------- selmodel (print.rma.uni, model "rma.uni.selmodel")
sfields <- function(s) {
  list(model = s$model, method = s$method, int.only = s$int.only, k = s$k, k1 = s$k1, p = s$p, m = s$m,
       btt = s$btt, test = s$test, tau2 = s$tau2, se.tau2 = s$se.tau2, tau2.fix = s$tau2.fix,
       I2 = if (is.null(s$I2)) NA else s$I2, H2 = if (is.null(s$H2)) NA else s$H2, R2 = s$R2,
       QE = s$QE, QEp = s$QEp, LRT.tau2 = s$LRT.tau2, LRTp.tau2 = s$LRTp.tau2, QM = s$QM, QMdf = s$QMdf,
       QMp = s$QMp, beta = nmd(s$beta), se = c(s$se), zval = c(s$zval), ddf = c(s$ddf), pval = c(s$pval),
       ci.lb = c(s$ci.lb), ci.ub = c(s$ci.ub), fit.stats = list(ML = c(s$fit.stats$ML), REML = c(s$fit.stats$REML)),
       LRT = s$LRT, LRTdf = s$LRTdf, LRTp = s$LRTp, delta = c(s$delta), se.delta = c(s$se.delta),
       zval.delta = c(s$zval.delta), pval.delta = c(s$pval.delta), ci.lb.delta = c(s$ci.lb.delta),
       ci.ub.delta = c(s$ci.ub.delta), delta.fix = s$delta.fix, type = s$type,
       ptable = if (!is.element(s$type, c("stepfun", "stepcon"))) NULL else list(names = rownames(s$ptable), k = s$ptable$k),
       digits = as.list(s$digits))
}
adds <- function(name, s, ...) {
  a <- list(...)
  add(name, "selmodel", sfields(s), txt(do.call(print, c(list(s), a))), args = a)
}
b0 <- rma(yi, vi, data = dat2)
s1 <- suppressWarnings(selmodel(b0, type = "stepfun", steps = c(0.025, 0.5, 1)))
adds("sel_stepfun3", s1)
adds("sel_stepfun3_showfit_digits2", s1, showfit = TRUE, digits = 2)
s2 <- suppressWarnings(selmodel(b0, type = "beta"))
adds("sel_beta", s2)
adds("sel_beta_nostars", s2, signif.stars = FALSE)
s3 <- suppressWarnings(selmodel(b0, type = "halfnorm"))
adds("sel_halfnorm", s3)
s4 <- suppressWarnings(selmodel(rma(yi, vi, mods = ~ x1, data = dat2), type = "negexp"))
adds("sel_negexp_mods", s4)
adds("sel_negexp_mods_num", s4, num = TRUE)
s5 <- suppressWarnings(selmodel(rma(yi, vi, data = dat2, method = "FE"), type = "logistic"))
adds("sel_FE_logistic", s5)
s6 <- suppressWarnings(selmodel(b0, type = "stepfun", steps = c(0.05, 1), subset = dat2$x1 > -0.5))
adds("sel_stepfun_subset", s6)
s7 <- suppressWarnings(selmodel(b0, type = "stepfun", steps = c(0.025, 0.1, 0.5, 1), delta = c(1, NA, 0.5, NA)))
adds("sel_stepfun_deltafix", s7)
s8 <- suppressWarnings(selmodel(rma(yi, vi, mods = ~ x1, data = dat2, method = "ML"), type = "halfnorm",
                                alternative = "less"))
adds("sel_halfnorm_ML_mods_less_showfit", s8, showfit = TRUE)
s9 <- suppressWarnings(selmodel(rma(yi, vi, data = dat2, tau2 = 0.02), type = "halfnorm"))
adds("sel_halfnorm_tau2fixed", s9)

out <- list(meta = list(group = "Printing of permutest/gosh/profile/selmodel objects",
                        metafor = as.character(packageVersion("metafor")), R = R.version.string,
                        note = "fields: values the print method reads (NA -> null); text: capture.output(print(x, args...)) joined by newline"),
            cases = cases)
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, null = "null", na = "null", pretty = FALSE), out_json)
cat("wrote", out_json, "with", length(cases), "cases\n")
