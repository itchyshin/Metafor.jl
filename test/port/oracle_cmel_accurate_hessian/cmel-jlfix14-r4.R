# R's own CM.EL ML fits of the seven jlfix14 data sets: default Hessian (r = 16) against hessianCtrl r = 4 and hesspack pracma.
suppressMessages({library(metafor); library(jsonlite)})
O <- fromJSON(file.path("/private/tmp/claude-503/s/432053107523/scratchpad/jl-glmm-a1/repo/test/port/oracle_jlfix14", "oracle-jlfix14.json"))
out <- list()
for (n in c("hahn", "egger", "egger_yr", "lao", "nw", "gib", "col")) {
  dn <- if (n == "egger_yr") "egger" else n; D <- O$data4[[dn]]
  for (s in c("default", "r4", "pracma")) {
    ctl <- switch(s, default = list(), r4 = list(hessianCtrl = list(r = 4)), pracma = list(hesspack = "pracma"))
    w <- NULL
    f <- withCallingHandlers(tryCatch(if (n == "egger_yr") rma.glmm(measure = "OR", ai = D$ai, n1i = D$n1i, ci = D$ci, n2i = D$n2i, mods = ~ D$year, model = "CM.EL", control = ctl) else
           rma.glmm(measure = "OR", ai = D$ai, n1i = D$n1i, ci = D$ci, n2i = D$n2i, model = "CM.EL", control = ctl), error = function(e) e),
         warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    out[[n]][[s]] <- if (inherits(f, "error")) list(error = conditionMessage(f)) else list(beta = unname(c(f$beta)), se = f$se, tau2 = f$tau2, se.tau2 = f$se.tau2, warnings = w)
    r <- out[[n]][[s]]; cat(sprintf("%-9s %-8s se %s tau2 %s %s\n", n, s, if (is.null(r$se)) "NA" else paste(signif(r$se, 8), collapse = ","), if (is.null(r$tau2)) "NA" else signif(r$tau2, 8), paste(r$warnings, r$error, collapse = " | ")))
  }
}
writeLines(toJSON(out, digits = I(17), auto_unbox = TRUE, na = "string"), "cmel-jlfix14-r4.json")
