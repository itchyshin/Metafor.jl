# lane JD, 16 Dec 2026: R's own selmodel Hessian under its settings: numDeriv r = 4,6(default),8,10,12,16 and hesspack = "calculus" (pracma is not installed in Rlib-5.3-4)
.libPaths(c(Sys.getenv("R_LIBS"), .libPaths()))
suppressMessages({library(metafor); library(metadat); library(jsonlite)})
b <- dat.bcg
eo <- escalc("OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = b); er <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = b)
bc <- data.frame(yi = as.numeric(eo$yi), vi = as.numeric(eo$vi), ablat = b$ablat)
rr <- data.frame(yi = as.numeric(er$yi), vi = as.numeric(er$vi))
hk <- data.frame(yi = as.numeric(dat.hackshaw1998$yi), vi = as.numeric(dat.hackshaw1998$vi))
sm <- data.frame(yi = c(0.31, 0.12, 0.55, 0.42, 0.08, 0.66, 0.27, 0.49), vi = c(0.05, 0.08, 0.04, 0.06, 0.09, 0.03, 0.07, 0.05), x = 1:8)
ex <- data.frame(yi = c(0.12, 0.45, -0.20, 0.31, 0.58, 0.05, 0.40, -0.10, 0.22, 0.35, 0.60, 0.15, 0.28, 0.50), vi = c(0.04, 0.06, 0.03, 0.08, 0.05, 0.07, 0.04, 0.09, 0.05, 0.06, 0.03, 0.08, 0.05, 0.04))
k3 <- data.frame(yi = c(0.3, 0.5, -0.1), vi = c(0.04, 0.09, 0.05))
CASES <- list(
  S_beta_small = list(d = sm, f = function(d) rma(yi, vi, data = d, method = "REML"), a = list(type = "beta")),
  S_step_fe = list(d = bc, f = function(d) rma(yi, vi, data = d, method = "FE"), a = list(type = "stepfun", steps = 0.05)),
  S_step3 = list(d = bc, f = function(d) rma(yi, vi, data = d, method = "REML"), a = list(type = "stepfun", steps = c(0.025, 0.5, 1))),
  S_step_mods = list(d = bc, f = function(d) rma(yi, vi, mods = ~ ablat, data = d, method = "REML"), a = list(type = "stepfun", steps = 0.05)),
  S_negexp = list(d = hk, f = function(d) rma(yi, vi, data = d, method = "REML"), a = list(type = "negexp")),
  S_hn_less = list(d = hk, f = function(d) rma(yi, vi, data = d, method = "REML"), a = list(type = "halfnorm", alternative = "less")),
  S_step4 = list(d = hk, f = function(d) rma(yi, vi, data = d, method = "REML"), a = list(type = "stepfun", steps = c(0.025, 0.10, 0.50, 1))),
  S_ex14_hn = list(d = ex, f = function(d) rma(yi, vi, data = d, method = "REML"), a = list(type = "halfnorm")),
  S_k3_hn = list(d = k3, f = function(d) rma(yi, vi, data = d, method = "REML"), a = list(type = "halfnorm")),
  prec = list(d = rr, f = function(d) rma(yi, vi, data = d, method = "ML"), a = list(type = "negexp", prec = "sei")))
SET <- list(r4 = list(hessianCtrl = list(r = 4)), r6 = list(), r8 = list(hessianCtrl = list(r = 8)), r10 = list(hessianCtrl = list(r = 10)),
            r12 = list(hessianCtrl = list(r = 12)), r16 = list(hessianCtrl = list(r = 16)), calculus = list(hesspack = "calculus"))
out <- list()
for (cn in names(CASES)) { cs <- CASES[[cn]]; base <- cs$f(cs$d)
  for (sn in names(SET)) {
    r <- tryCatch({ s <- suppressWarnings(do.call(selmodel, c(list(base), cs$a, list(control = SET[[sn]])))); list(beta = as.numeric(s$beta), se = as.numeric(s$se), delta = as.numeric(s$delta), se.delta = as.numeric(s$se.delta), tau2 = s$tau2, se.tau2 = s$se.tau2, vb = as.numeric(s$vb)) }, error = function(e) list(error = conditionMessage(e)))
    out[[paste0(cn, "|", sn)]] <- r } }
write(toJSON(out, auto_unbox = TRUE, digits = NA, na = "string"), "hess-R.json")
cat("done", length(out), "\n")
