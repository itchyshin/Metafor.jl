# SPDX-License-Identifier: GPL-2.0-only
# Oracle for show_r.jl (lane Jl-A): what R prints for the objects a user gets back from rma.mv, rma.mh, rma.peto,
# rma.ls, selmodel, trimfill, robust, regtest, ranktest, fsn, cumul, influence, fitstats, blup and anova (LRT)
# (metafor 5.3-4, Viechtbauer).  Simulated data only.  Each case stores the exact console text
# paste(capture.output(<expr>), collapse = "\n").
# Run: Rscript make_show_r.R  (writes show_r.json beside it)

.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages({ library(metafor); library(jsonlite) })
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args0[grep("^--file=", args0)])))
out_file <- file.path(here, "show_r.json")

set.seed(4321)
k <- 16
study <- rep(1:8, each = 2)
esid <- 1:k
x1 <- round(rnorm(k), 4)
vi <- round(runif(k, 0.01, 0.08), 6)
u <- rnorm(8, 0, 0.2)[study]
yi <- round(0.3 + 0.2 * x1 + u + rnorm(k, 0, sqrt(vi + 0.02)), 6)
ai <- c(12, 8, 20, 5, 15, 9, 30, 7)
n1 <- c(60, 45, 90, 40, 70, 50, 120, 35)
ci <- c(18, 14, 25, 9, 20, 16, 41, 12)
n2 <- c(58, 47, 88, 42, 69, 52, 118, 36)
bi <- n1 - ai; di <- n2 - ci
dat <- data.frame(yi, vi, x1, study, esid)
# an asymmetric funnel (small studies with larger effects) for trimfill with filled studies
k2 <- 14
vi2 <- round(runif(k2, 0.005, 0.12), 6)
yi2 <- round(0.1 + 1.8 * sqrt(vi2) + rnorm(k2, 0, 0.08), 6)
cl2 <- c(1, 1, 1, 2, 2, 3, 4, 4, 5, 6, 6, 6, 7, 7)
tab <- data.frame(ai, bi, ci, di)

cap <- function(expr) paste(capture.output(expr), collapse = "\n")
out <- list()
add <- function(id, txt) out[[id]] <<- txt

res <- rma(yi, vi, data = dat)
res_ml <- rma(yi, vi, data = dat, method = "ML")
res_ml1 <- rma(yi, vi, mods = ~ x1, data = dat, method = "ML")
mv <- rma.mv(yi, vi, random = ~ 1 | study/esid, data = dat)
mvm <- rma.mv(yi, vi, mods = ~ x1, random = ~ 1 | study/esid, data = dat)
mh <- rma.mh(ai, bi, ci, di, data = tab, measure = "RR")
mhor <- rma.mh(ai, bi, ci, di, data = tab)
pt <- rma.peto(ai, bi, ci, di, data = tab)
ls <- rma(yi, vi, mods = ~ x1, scale = ~ x1, data = dat)
sel <- selmodel(res, type = "stepfun", steps = c(0.05))
selb <- suppressWarnings(selmodel(res, type = "beta"))
tf <- trimfill(res)
rob <- robust(res, cluster = study)
robm <- robust(mv, cluster = study)

res2 <- rma(yi2, vi2)
add("tf2_print", cap(print(trimfill(res2))))
add("tf2_r0_print", cap(print(trimfill(res2, estimator = "R0"))))
add("tf2_verbose", cap(invisible(trimfill(res2, verbose = TRUE))))
add("rob_mods_print", cap(print(robust(rma(yi, vi, mods = ~ x1, data = dat), cluster = study))))
add("rob_uneq_print", cap(print(robust(res2, cluster = cl2))))
add("mv_print", cap(print(mv)))
add("mv_summary", cap(print(summary(mv))))
add("mvm_print", cap(print(mvm)))
add("mh_print", cap(print(mh)))
add("mh_summary", cap(print(summary(mh))))
add("mhor_print", cap(print(mhor)))
add("peto_print", cap(print(pt)))
add("ls_print", cap(print(ls)))
add("ls_summary", cap(print(summary(ls))))
add("sel_print", cap(print(sel)))
add("selb_print", cap(print(selb)))
add("tf_print", cap(print(tf)))
add("rob_print", cap(print(rob)))
add("robm_print", cap(print(robm)))
add("regtest_print", cap(print(regtest(res))))
add("ranktest_print", cap(print(ranktest(res))))
add("fsn_yv_print", cap(print(fsn(yi, vi, data = dat))))
add("fsn_res_print", cap(print(fsn(res))))
add("cumul_print", cap(print(cumul(res))))
add("influence_print", cap(print(influence(res))))
add("fitstats_print", cap(print(fitstats(res))))
add("blup_print", cap(print(blup(res))))
add("lrt_print", cap(print(anova(res_ml1, res_ml))))
add("res_digits2", cap(print(rma(yi, vi, data = dat, digits = 2))))
add("res_print_digits2", cap(print(res, digits = 2)))
add("tf_verbose", cap(invisible(trimfill(res, verbose = TRUE))))
add("tes_print", cap(print(tes(res))))
add("hc_print", cap(print(hc(res))))
add("hettest_print", cap(print(hettest(res, boot = FALSE))))
add("ranktest_yv_print", cap(print(ranktest(yi, vi))))
add("regtest_yv_print", cap(print(regtest(yi, vi))))

write_json(list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string),
                data = list(yi2 = yi2, vi2 = vi2, cl2 = cl2, yi = yi, vi = vi, x1 = x1, study = study, esid = esid, ai = ai, bi = bi, ci = ci, di = di),
                cases = out), out_file, auto_unbox = TRUE, digits = NA, pretty = TRUE)
cat("wrote", out_file, "\n")
