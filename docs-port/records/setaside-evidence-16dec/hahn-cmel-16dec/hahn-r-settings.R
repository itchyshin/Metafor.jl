# The 'hahn' data of test/port/oracle_jlfix14 (CM.EL, OR, ML): R's se under every Hessian setting it offers. Read-only.
suppressMessages({library(metafor); library(jsonlite)})
O <- fromJSON("/private/tmp/claude-503/s/432053107523/scratchpad/jl-glmm-a1/repo/test/port/oracle_jlfix14/oracle-jlfix14.json")
D <- O$data4$hahn
S <- list(default = list(), r4 = list(hessianCtrl = list(r = 4)), r6 = list(hessianCtrl = list(r = 6)), r8 = list(hessianCtrl = list(r = 8)),
          r10 = list(hessianCtrl = list(r = 10)), r12 = list(hessianCtrl = list(r = 12)), pracma = list(hesspack = "pracma"),
          calculus = list(hesspack = "calculus"), dnoncen = list(dnchgcalc = "dnoncenhypergeom"))
out <- list()
for (s in names(S)) {
  w <- NULL
  f <- withCallingHandlers(tryCatch(rma.glmm(measure = "OR", ai = D$ai, n1i = D$n1i, ci = D$ci, n2i = D$n2i, model = "CM.EL", control = S[[s]]),
       error = function(e) e), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  out[[s]] <- if (inherits(f, "error")) list(error = conditionMessage(f)) else list(beta = f$beta[1], se = f$se, tau2 = f$tau2, se.tau2 = f$se.tau2, warnings = w)
  r <- out[[s]]; cat(sprintf("%-9s %s\n", s, if (!is.null(r$error)) r$error else sprintf("beta %.8g se %.8g tau2 %.8g se.tau2 %s | %s", r$beta, r$se, r$tau2, format(r$se.tau2), paste(w, collapse = " | "))))
}
writeLines(toJSON(out, digits = I(17), auto_unbox = TRUE, na = "string"), "hahn-r-settings.json")
