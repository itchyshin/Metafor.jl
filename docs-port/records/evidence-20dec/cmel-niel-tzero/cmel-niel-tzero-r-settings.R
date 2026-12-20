# 20 Dec 2026 (lane jl-n-glmm): R's own values for the CM.EL fits GL_niel_cmel (dat.nielweise2007) and GL_tzero_cmel (six tables
# with zero cells) of lane jl-w2-summary-sel-matreg-objects, under R's default Hessian (numDeriv r = 16) and R's other settings
# (hessianCtrl r = 4, 6, 8; hesspack pracma; hesspack calculus). R 4.6.0, metafor 5.3-4 (Rlib-5.3-4). Read-only.
suppressMessages({library(metafor); library(jsonlite)})
num <- as.numeric
DS <- list()
DS$niel <- data.frame(ai = num(dat.nielweise2007$ai), bi = num(dat.nielweise2007$n1i - dat.nielweise2007$ai),
                      ci = num(dat.nielweise2007$ci), di = num(dat.nielweise2007$n2i - dat.nielweise2007$ci))
DS$tzero <- data.frame(ai = c(0, 3, 0, 8, 5, 2), bi = c(20, 17, 25, 12, 15, 18), ci = c(0, 6, 2, 11, 9, 0), di = c(20, 14, 23, 9, 11, 20))
take <- function(f) list(beta = unname(c(f$beta)), se = f$se, zval = f$zval, pval = f$pval, ci.lb = f$ci.lb, ci.ub = f$ci.ub,
                         vb = unname(c(f$vb)), tau2 = f$tau2, se.tau2 = f$se.tau2, ci.lb.tau2 = f$ci.lb.tau2, ci.ub.tau2 = f$ci.ub.tau2,
                         QE.Wld = f$QE.Wld, QEp.Wld = f$QEp.Wld, QE.LRT = f$QE.LRT, QEp.LRT = f$QEp.LRT, QM = f$QM, QMp = f$QMp,
                         I2 = f$I2, H2 = f$H2, logLik = as.numeric(logLik(f)))
S <- list(default = list(), r4 = list(hessianCtrl = list(r = 4)), r6 = list(hessianCtrl = list(r = 6)), r8 = list(hessianCtrl = list(r = 8)),
          pracma = list(hesspack = "pracma"), calculus = list(hesspack = "calculus"))
out <- list(R = R.version.string, metafor = as.character(packageVersion("metafor")))
for (d in names(DS)) for (s in names(S)) {
  r <- tryCatch(suppressWarnings(take(rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = DS[[d]], model = "CM.EL", control = S[[s]]))),
                error = function(e) list(error = conditionMessage(e)))
  out[[paste(d, s, sep = "_")]] <- r
}
writeLines(toJSON(out, digits = I(17), auto_unbox = TRUE, na = "string", null = "null"), "cmel-niel-tzero-r-settings.json")
cat("done\n")
