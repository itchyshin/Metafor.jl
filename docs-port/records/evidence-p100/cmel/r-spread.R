# J3: R4-type spread for the CM.EL fits. R's own front door, rma.glmm(measure = "OR", model = "CM.EL"), from R's own start, under three
# optimiser settings (the R4 trio as written for CM.EL: R default nlminb; bobyqa tight; Nelder-Mead tight) crossed with three Hessian
# settings (R default numDeriv r = 16; hessianCtrl r = 6; r = 8). No restart from any end point. R 4.6.0, metafor 5.3-4, macOS arm64.
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
num <- as.numeric
DS <- list(niel = data.frame(ai = num(dat.nielweise2007$ai), bi = num(dat.nielweise2007$n1i - dat.nielweise2007$ai),
                             ci = num(dat.nielweise2007$ci), di = num(dat.nielweise2007$n2i - dat.nielweise2007$ci)),
           tzero = data.frame(ai = c(0, 3, 0, 8, 5, 2), bi = c(20, 17, 25, 12, 15, 18), ci = c(0, 6, 2, 11, 9, 0), di = c(20, 14, 23, 9, 11, 20)))
OPT <- list(default = list(),
            bobyqa_tight = list(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-10, maxfun = 1e6)),
            NM_tight = list(optimizer = "optim", optmethod = "Nelder-Mead", optCtrl = list(reltol = 1e-15, abstol = 0, maxit = 1e6)))
HES <- list(r16 = list(), r6 = list(hessianCtrl = list(r = 6)), r8 = list(hessianCtrl = list(r = 8)))
take <- function(f) list(beta = unname(c(f$beta)), se = f$se, zval = f$zval, pval = f$pval, ci.lb = f$ci.lb, ci.ub = f$ci.ub,
                         vb = unname(c(f$vb)), tau2 = f$tau2, se.tau2 = f$se.tau2, ci.lb.tau2 = f$ci.lb.tau2, ci.ub.tau2 = f$ci.ub.tau2,
                         QE.Wld = f$QE.Wld, QEp.Wld = f$QEp.Wld, QE.LRT = f$QE.LRT, QEp.LRT = f$QEp.LRT, QM = f$QM, QMp = f$QMp,
                         logLik = as.numeric(logLik(f)))
out <- list(R = R.version.string, metafor = as.character(packageVersion("metafor")))
for (d in names(DS)) for (o in names(OPT)) for (h in names(HES)) {
  t0 <- Sys.time(); w <- character(0)
  r <- tryCatch(withCallingHandlers(take(rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = DS[[d]], model = "CM.EL",
                                                  control = c(OPT[[o]], HES[[h]]))),
                                    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }),
                error = function(e) list(error = conditionMessage(e)))
  r$warnings <- w; out[[paste(d, o, h, sep = "|")]] <- r
  cat(sprintf("%-6s %-13s %-4s %6.1fs beta %.12g tau2 %.12g se %.12g QE.Wld %.10g %s\n", d, o, h, as.numeric(Sys.time() - t0, units = "secs"),
              if (is.null(r$beta)) NA else r$beta, if (is.null(r$tau2)) NA else r$tau2, if (is.null(r$se)) NA else r$se,
              if (is.null(r$QE.Wld)) NA else r$QE.Wld, if (!is.null(r$error)) r$error else paste(w, collapse = "|")))
}
writeLines(toJSON(out, digits = I(17), auto_unbox = TRUE, na = "string", null = "null"), "r-spread.json")
