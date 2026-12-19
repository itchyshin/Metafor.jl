# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_glmm_umrs_cor.jl (lane jl-port-glmm, 19 Dec 2026): rma.glmm(model = "UM.RS", cor = TRUE), i.e. the glmer() fit
# with the correlated random-effects term (group | study), on macOS arm64 (R 4.6.0, metafor 5.3-4, lme4 2.0-1, minqa 1.2.8).
# Recorded for every glmer() call inside rma.glmm: the deviance of every first-stage evaluation (minqa::bobyqa) and of every second-stage
# evaluation (lme4's Nelder_Mead), in R's order; and the estimates of the fit. All numbers are written as hexadecimal doubles.
# Nothing here changes R's arithmetic: the wrappers call the same function with the same arguments and return the same value.
# Run (from this folder, with the R library that holds metafor 5.3-4):  Rscript make_oracle.R
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
hex <- function(x) sprintf("%a", as.numeric(x))
bcg <- dat.bcg; bcg$ablatc <- bcg$ablat - 33
RG <- data.frame(x1i=c(10,8,15,3,12,7,9,20), t1i=c(100,120,150,90,110,130,95,200),
                 x2i=c(5,9,6,7,4,10,8,12), t2i=c(105,115,140,100,120,125,100,190))
call_of <- list(
  bcg_cor     = quote(rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, measure="OR", model="UM.RS", cor=TRUE)),
  bcg_cor_mod = quote(rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, mods=~ablatc, data=bcg, measure="OR", model="UM.RS", cor=TRUE)),
  bcg6_cor    = quote(rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg[1:6,], measure="OR", model="UM.RS", cor=TRUE)),
  bcg_cor_c1  = quote(rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, measure="OR", model="UM.RS", cor=TRUE, coding=1)),
  bcg_cor_c0  = quote(rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, measure="OR", model="UM.RS", cor=TRUE, coding=0)),
  irr_cor     = quote(rma.glmm(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=RG, measure="IRR", model="UM.RS", cor=TRUE))
)
LOG <- new.env(); LOG$glmer <- list()
fnrho <- function(fn) { r <- environment(fn); while (!exists("pp", envir=r, inherits=FALSE)) r <- parent.env(r); r }
ob <- minqa::bobyqa
assignInNamespace("bobyqa", function(par, fn, lower=-Inf, upper=Inf, control=list(), ...) {
  f <- numeric(0)
  fn2 <- function(x, ...) { v <- fn(x, ...); f[length(f) + 1L] <<- v; v }
  r <- ob(par, fn2, lower=lower, upper=upper, control=control, ...)
  rho <- fnrho(fn)
  LOG$glmer[[length(LOG$glmer) + 1L]] <- list(stage1_f=hex(f), stage1_par=hex(r$par), perm=as.integer(rho$pp$P()), nth=length(par))
  r }, ns="minqa")
onm <- lme4::Nelder_Mead
assignInNamespace("Nelder_Mead", function(fn, par, lower=rep.int(-Inf, n), upper=rep.int(Inf, n), control=list()) {
  n <- length(par); f <- numeric(0)
  fn2 <- function(x) { v <- fn(x); f[length(f) + 1L] <<- v; v }
  r <- onm(fn2, par, lower, upper, control)
  i <- length(LOG$glmer); LOG$glmer[[i]]$stage2_f <- hex(f); LOG$glmer[[i]]$stage2_par <- hex(r$par)
  r }, ns="lme4")
out <- list(source="R 4.6.0, metafor 5.3-4, lme4 2.0-1, minqa 1.2.8, macOS arm64 (vecLib); made by make_oracle.R; values as hexadecimal doubles",
            data=list(bcg=list(ai=bcg$tpos, bi=bcg$tneg, ci=bcg$cpos, di=bcg$cneg, ablatc=bcg$ablatc), RG=as.list(RG)), cases=list())
for (case in names(call_of)) {
  LOG$glmer <- list(); w <- character(0)
  fit <- withCallingHandlers(eval(call_of[[case]]), warning=function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  out$cases[[case]] <- list(call=paste(deparse(call_of[[case]]), collapse=" "), beta=hex(fit$beta), se=hex(fit$se), vb=hex(fit$vb), tau2=hex(fit$tau2),
    sigma2=hex(fit$sigma2), rho=hex(fit$rho), ll=hex(fit$fit.stats["ll", "ML"]), QE_Wld=hex(fit$QE.Wld), QE_LRT=hex(fit$QE.LRT), warnings=w, glmer=LOG$glmer)
  cat(sprintf("%-12s beta %.10f se %.10f tau2 %.8f sigma2 %.8f rho %.6f | glmer %d | stage1 %s | stage2 %s | perm identity %s | warnings %d\n", case, fit$beta[1], fit$se[1],
      fit$tau2, fit$sigma2, fit$rho, length(LOG$glmer), paste(sapply(LOG$glmer, function(g) length(g$stage1_f)), collapse=","),
      paste(sapply(LOG$glmer, function(g) length(g$stage2_f)), collapse=","),
      paste(sapply(LOG$glmer, function(g) identical(g$perm, seq_along(g$perm) - 1L)), collapse=","), length(w)))
}
out$meta <- list(R=R.version.string, metafor=as.character(packageVersion("metafor")), lme4=as.character(packageVersion("lme4")), minqa=as.character(packageVersion("minqa")))
writeLines(toJSON(out, auto_unbox=FALSE, pretty=FALSE, na="string"), "oracle_glmm_umrs_cor.json")
