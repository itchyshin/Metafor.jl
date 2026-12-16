# Stage 3b evidence (16 Dec 2026): R's own values for dat.bcg, OR, CM.EL (no moderators), ML and FE, under R's default Hessian
# (numDeriv r = 16) and R's other settings (hessianCtrl r = 4, hesspack pracma). R 4.6.0, metafor 5.3-4 (Rlib-5.3-4). Read-only.
suppressMessages({library(metafor); library(jsonlite)})
dat <- dat.bcg
fitc <- function(method, control) rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat, model = "CM.EL",
                                          method = method, control = control)
take <- function(f) list(beta = unname(c(f$beta)), se = f$se, zval = f$zval, pval = f$pval, ci.lb = f$ci.lb, ci.ub = f$ci.ub,
                         vb = unname(c(f$vb)), tau2 = f$tau2, se.tau2 = f$se.tau2, ci.lb.tau2 = f$ci.lb.tau2, ci.ub.tau2 = f$ci.ub.tau2,
                         QE.Wld = f$QE.Wld, QEp.Wld = f$QEp.Wld, QE.LRT = f$QE.LRT, QEp.LRT = f$QEp.LRT, QM = f$QM, QMp = f$QMp,
                         logLik = as.numeric(logLik(f)), fitstats = unname(c(fitstats(f))),
                         print = paste(capture.output(print(f)), collapse = "\n"))
out <- list(R = R.version.string, metafor = as.character(packageVersion("metafor")))
for (m in c("ML", "FE")) for (s in c("default", "r4", "pracma")) {
  ctl <- switch(s, default = list(), r4 = list(hessianCtrl = list(r = 4)), pracma = list(hesspack = "pracma"))
  out[[paste(m, s, sep = "_")]] <- suppressWarnings(take(fitc(m, ctl)))
}
writeLines(toJSON(out, digits = I(17), auto_unbox = TRUE, na = "string"), "cmel-r-settings.json")
cat("done\n")
