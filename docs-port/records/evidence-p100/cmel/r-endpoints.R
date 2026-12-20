# J3: R's own end points and Hessians for the CM.EL fits (tzero and niel), default settings and hessianCtrl r = 6, 8.
# Prints the point at which each Hessian is taken (FE fit, saturated QE fit, ML fit) with %a, and the Hessian itself.
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
num <- as.numeric
DS <- list(tzero = data.frame(ai = c(0, 3, 0, 8, 5, 2), bi = c(20, 17, 25, 12, 15, 18), ci = c(0, 6, 2, 11, 9, 0), di = c(20, 14, 23, 9, 11, 20)),
           niel = data.frame(ai = num(dat.nielweise2007$ai), bi = num(dat.nielweise2007$n1i - dat.nielweise2007$ai),
                             ci = num(dat.nielweise2007$ci), di = num(dat.nielweise2007$n2i - dat.nielweise2007$ci)))
S <- list(default = list(), r6 = list(hessianCtrl = list(r = 6)), r8 = list(hessianCtrl = list(r = 8)))
out <- list()
for (d in names(DS)) for (s in names(S)) {
  H <- list()
  trace(numDeriv::hessian, exit = quote({ H[[length(H) + 1]] <<- list(x = x, h = returnValue()) }), print = FALSE, where = asNamespace("metafor"))
  f <- suppressWarnings(rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = DS[[d]], model = "CM.EL", control = S[[s]]))
  untrace(numDeriv::hessian, where = asNamespace("metafor"))
  out[[paste(d, s)]] <- list(k = f$k, QE.df = f$QE.df, QE.Wld = f$QE.Wld, beta = c(f$beta), se = f$se, tau2 = f$tau2, H = H)
  cat(d, s, "k", f$k, "QE.df", f$QE.df, "QE.Wld", sprintf("%.17g", f$QE.Wld), "beta", sprintf("%.17g", f$beta), "se", sprintf("%.17g", f$se), "tau2", sprintf("%.17g", f$tau2), "nHess", length(H), "\n")
  for (j in seq_along(H)) cat("  hess", j, "dim", length(H[[j]]$x), "x =", sprintf("%a", H[[j]]$x), "\n")
}
saveRDS(out, "r-endpoints.rds")
cat("dnchgcalc default:", deparse(formals(metafor::rma.glmm)$control), "\n")
