# L5, rule R4 check for the case glmm_int (rma.glmm UM.FS, bcg, measure OR): R's own lme4 end points under R's optimiser settings.
# Same settings as jl-glmm-14dec/r4full/make-glmm-ops-fits.R (R-default, R-bobyqa-tight, R-NM-tight; R-nloptwrap is listed but never counted).
# Output: one line per setting: coef, vcov[1], sigma = sqrt(tau2), and the lme4 warnings of the fit. R 4.6.0, metafor 5.3-4.
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages(library(metafor))
d <- dat.bcg
SETS <- list("R-default" = list(), "R-bobyqa-tight" = list(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-10, maxfun = 1e6)),
  "R-NM-tight" = list(optimizer = "Nelder_Mead", optCtrl = list(FtolAbs = 1e-13, FtolRel = 1e-15, XtolRel = 1e-11, maxfun = 1e6)),
  "R-nloptwrap" = list(optimizer = "nloptwrap"))
cat("setting\tcoef\tvcov\tsigma\twarnings\n")
for (s in names(SETS)) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch({ a <- list(ai = d$tpos, bi = d$tneg, ci = d$cpos, di = d$cneg, measure = "OR", model = "UM.FS")
                if (length(SETS[[s]]) > 0) a$control <- list(glmerCtrl = SETS[[s]])
                do.call(rma.glmm, a) }, error = function(e) e),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  if (inherits(f, "error")) { cat(s, "ERROR", conditionMessage(f), sep = "\t"); cat("\n"); next }
  cat(s, sprintf("%.17g", f$beta[1]), sprintf("%.17g", f$vb[1, 1]), sprintf("%.17g", sqrt(f$tau2)), paste(unique(w), collapse = " | "), sep = "\t"); cat("\n")
}
