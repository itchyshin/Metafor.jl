# J3: is the niel se gap the end point or the integration tolerance? R's front door with a tight integrate() tolerance
# (intCtrl rel.tol 1e-10 / 1e-12, subdivisions 200 / 1000) under Hessian settings r = 6, r = 8, pracma, and R's default r = 16.
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
num <- as.numeric
d <- data.frame(ai = num(dat.nielweise2007$ai), bi = num(dat.nielweise2007$n1i - dat.nielweise2007$ai),
                ci = num(dat.nielweise2007$ci), di = num(dat.nielweise2007$n2i - dat.nielweise2007$ci))
INT <- list(tol1e10 = list(intCtrl = list(rel.tol = 1e-10, subdivisions = 200L)), tol1e12 = list(intCtrl = list(rel.tol = 1e-12, subdivisions = 1000L)))
HES <- list(r16 = list(), r6 = list(hessianCtrl = list(r = 6)), r8 = list(hessianCtrl = list(r = 8)), pracma = list(hesspack = "pracma"))
take <- function(f) list(beta = unname(c(f$beta)), se = f$se, zval = f$zval, pval = f$pval, ci.lb = f$ci.lb, ci.ub = f$ci.ub,
                         vb = unname(c(f$vb)), tau2 = f$tau2, se.tau2 = f$se.tau2, ci.lb.tau2 = f$ci.lb.tau2, ci.ub.tau2 = f$ci.ub.tau2,
                         QE.Wld = f$QE.Wld, QEp.Wld = f$QEp.Wld, QM = f$QM, QMp = f$QMp, logLik = as.numeric(logLik(f)))
out <- list(R = R.version.string, metafor = as.character(packageVersion("metafor")))
for (i in names(INT)) for (h in names(HES)) {
  t0 <- Sys.time(); w <- character(0)
  r <- tryCatch(withCallingHandlers(take(rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = d, model = "CM.EL", control = c(INT[[i]], HES[[h]]))),
                                    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }),
                error = function(e) list(error = conditionMessage(e)))
  r$warnings <- w; out[[paste("niel", i, h, sep = "|")]] <- r
  cat(sprintf("niel %-8s %-6s %6.1fs beta %.14g tau2 %.14g se %.12g se.tau2 %.10g %s\n", i, h, as.numeric(Sys.time() - t0, units = "secs"),
              if (is.null(r$beta)) NA else r$beta, if (is.null(r$tau2)) NA else r$tau2, if (is.null(r$se)) NA else r$se,
              if (is.null(r$se.tau2)) NA else r$se.tau2, if (!is.null(r$error)) r$error else ""))
}
writeLines(toJSON(out, digits = I(17), auto_unbox = TRUE, na = "string", null = "null"), "r-niel-intctrl.json")
