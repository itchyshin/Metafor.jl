# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_glmm_nparmax.jl (lane jl-port-glmm, 19 Dec 2026): glmer() of lme4 2.0-1 computes the finite-difference
# derivatives at the end point (calc.derivs) only when the model frame has fewer than check.conv.nobsmax = 10000 rows AND the second
# stage has fewer than check.conv.nparmax = 20 parameters (theta and beta). Without them vcov() is taken from RX and no gradient or
# Hessian check is made. rma.glmm fits with many studies (UM.FS: p + k + 1 parameters; the saturated model of UM.RS: p + k + 1) cross that line.
# Recorded per case: the estimates of the fit, and per glmer() call the number of second-stage parameters, whether deriv12() was called,
# every first-stage deviance, and the number and the last three of the second-stage deviances. All numbers are hexadecimal doubles (macOS arm64, R 4.6.0, metafor 5.3-4, lme4 2.0-1).
# Nothing here changes R's arithmetic: the wrappers call the same function with the same arguments and return the same value.
# Run (from this folder, with the R library that holds metafor 5.3-4):  Rscript make_oracle.R
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
hex <- function(x) sprintf("%a", as.numeric(x))
bcg <- dat.bcg
r22 <- data.frame(ai = c(13, 70, 84, 9, 20, 1, 42, 45, 7, 13, 8, 50, 19, 3, 20, 7, 26, 23, 30, 61, 47, 33),      # k = 22 (a random table)
                  bi = c(286, 228, 234, 202, 86, 55, 128, 309, 21, 133, 307, 244, 67, 155, 117, 109, 193, 131, 284, 324, 225, 214),
                  ci = c(28, 23, 100, 7, 93, 3, 77, 44, 72, 96, 16, 29, 63, 4, 114, 46, 88, 127, 32, 33, 23, 92),
                  di = c(259, 76, 90, 66, 238, 50, 271, 177, 286, 233, 194, 88, 174, 152, 257, 95, 221, 266, 116, 171, 162, 253))
r17 <- r22[1:17, ]                                                                                         # k = 17
call_of <- list(
  r17_umfs      = quote(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=r17, measure="OR", model="UM.FS")),                      # 19 parameters: derivatives
  r18_umfs      = quote(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=r22[1:18, ], measure="OR", model="UM.FS")),              # 20: none
  r22_umfs      = quote(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=r22, measure="OR", model="UM.FS")),                      # 24: none
  r22_umrs      = quote(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=r22, measure="OR", model="UM.RS")),                      # saturated model 24: none; ML model 4: derivatives
  r22_umrs_cor  = quote(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=r22, measure="OR", model="UM.RS", cor=TRUE)),
  r22_umfs_cd   = quote(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=r22, measure="OR", model="UM.FS", control=list(glmerCtrl=list(calc.derivs=TRUE)))),
  r17_umfs_cd0  = quote(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=r17, measure="OR", model="UM.FS", control=list(glmerCtrl=list(calc.derivs=FALSE)))),
  r22_umfs_npm  = quote(rma.glmm(ai=ai, bi=bi, ci=ci, di=di, data=r22, measure="OR", model="UM.FS", control=list(glmerCtrl=list(check.conv.nparmax=100)))),
  bcg_umfs_npm5 = quote(rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, measure="OR", model="UM.FS", control=list(glmerCtrl=list(check.conv.nparmax=5)))),
  bcg_umfs_nobs = quote(rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, measure="OR", model="UM.FS", control=list(glmerCtrl=list(check.conv.nobsmax=26))))
)
LOG <- new.env(); LOG$glmer <- list()
ob <- minqa::bobyqa
assignInNamespace("bobyqa", function(par, fn, lower=-Inf, upper=Inf, control=list(), ...) {
  f <- numeric(0)
  fn2 <- function(x, ...) { v <- fn(x, ...); f[length(f) + 1L] <<- v; v }
  r <- ob(par, fn2, lower=lower, upper=upper, control=control, ...)
  LOG$glmer[[length(LOG$glmer) + 1L]] <- list(stage1_f=hex(f), deriv12=FALSE)
  r }, ns="minqa")
onm <- lme4::Nelder_Mead
assignInNamespace("Nelder_Mead", function(fn, par, lower=rep.int(-Inf, n), upper=rep.int(Inf, n), control=list()) {
  n <- length(par); f <- numeric(0)
  fn2 <- function(x) { v <- fn(x); f[length(f) + 1L] <<- v; v }
  r <- onm(fn2, par, lower, upper, control)
  i <- length(LOG$glmer); LOG$glmer[[i]]$stage2_n <- length(f); LOG$glmer[[i]]$stage2_f_tail <- hex(tail(f, 3)); LOG$glmer[[i]]$npar <- n
  r }, ns="lme4")
od <- lme4:::deriv12
assignInNamespace("deriv12", function(fun, x, delta=1e-04, fx=NULL, lower=rep(NA_real_, length(x)), upper=rep(NA_real_, length(x)), ...) {
  i <- length(LOG$glmer); LOG$glmer[[i]]$deriv12 <- TRUE
  od(fun, x, delta=delta, fx=fx, lower=lower, upper=upper, ...) }, ns="lme4")
dl <- function(d, nm) lapply(setNames(nm, c("ai", "bi", "ci", "di")), function(v) d[[v]])
out <- list(source="R 4.6.0, metafor 5.3-4, lme4 2.0-1, minqa 1.2.8, macOS arm64 (vecLib); made by make_oracle.R; values as hexadecimal doubles",
            data=list(bcg=dl(bcg, c("tpos", "tneg", "cpos", "cneg")), r22=dl(r22, c("ai", "bi", "ci", "di"))), cases=list())
for (case in names(call_of)) {
  LOG$glmer <- list(); w <- character(0)
  fit <- withCallingHandlers(eval(call_of[[case]]), warning=function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  out$cases[[case]] <- list(call=paste(deparse(call_of[[case]]), collapse=" "), k=fit$k, beta=hex(fit$beta), se=hex(fit$se), vb=hex(fit$vb), tau2=hex(fit$tau2),
    sigma2=hex(fit$sigma2), rho=hex(fit$rho), ll=hex(fit$fit.stats["ll", "ML"]), QE_Wld=hex(fit$QE.Wld), QE_LRT=hex(fit$QE.LRT), warnings=w, glmer=LOG$glmer)
  cat(sprintf("%-14s k %2d beta %.10f se %.10f tau2 %.8f QE.Wld %.6f | npar %s | deriv12 %s | stage2 %s | warnings %d\n", case, fit$k, fit$beta[1], fit$se[1], fit$tau2, fit$QE.Wld,
      paste(sapply(LOG$glmer, function(g) g$npar), collapse=","), paste(sapply(LOG$glmer, function(g) g$deriv12), collapse=","),
      paste(sapply(LOG$glmer, function(g) g$stage2_n), collapse=","), length(w)))
  if (length(w)) cat(paste0("     warning: ", gsub("\n", " ", w)), sep="\n")
}
out$meta <- list(R=R.version.string, metafor=as.character(packageVersion("metafor")), lme4=as.character(packageVersion("lme4")), minqa=as.character(packageVersion("minqa")))
writeLines(toJSON(out, auto_unbox=FALSE, pretty=FALSE, na="string"), "oracle_glmm_nparmax.json")
