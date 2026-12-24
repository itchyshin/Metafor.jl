# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for JLFIX12 item 1: location-scale models with link="identity" (constrOptim, including
# R's "Error when trying to invert the Hessian." when tau^2 reaches 0), optbeta=TRUE and randhet=TRUE.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix12_ls.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
recw <- function(expr, f) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
fit <- function(r) {
   o <- list(beta=num(r$beta), se=num(r$se), tau2=num(r$tau2), QM=num(r$QM), parms=num(r$parms),
             llML=num(r$fit.stats$ML[1]), llREML=num(r$fit.stats$REML[1]), AIC=num(r$fit.stats$ML[3]), text=txt(r))
   if (!is.null(r$alpha)) o <- c(o, list(alpha=num(r$alpha), se_alpha=num(r$se.alpha), QS=num(r$QS), va=num(r$va)))
   if (isTRUE(r$randhet)) o <- c(o, list(omega2=num(r$omega2), se_omega2=num(r$se.omega2), ci_omega2=num(c(r$ci.lb.omega2, r$ci.ub.omega2))))
   o
}
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
db <- dat.bangertdrowns2004
out <- list(version=as.character(packageVersion("metafor")),
            data=list(bcg=list(yi=num(dat$yi), vi=num(dat$vi), ablat=num(dat$ablat), year=num(dat$year)),
                      db=list(yi=num(db$yi), vi=num(db$vi), meta=num(db$meta), wic=num(db$wic), grade=num(db$grade))))
B <- function(e) recw(e, fit)
out$cases <- list(
  id1  = B(rma(yi, vi, scale = ~ ablat, data=dat, link="identity")),
  id2  = B(rma(yi, vi, mods=~ablat, scale = ~ 1, data=dat, link="identity")),
  id3  = B(rma(yi, vi, scale = ~ year, data=dat, link="identity", method="ML")),
  id4  = B(rma(yi, vi, scale = ~ meta, data=db, link="identity")),
  id5  = B(rma(yi, vi, mods=~wic, scale = ~ wic, data=db, link="identity", method="ML")),
  id6  = B(rma(yi, vi, scale = ~ grade, data=db, link="identity")),
  id7  = B(rma(yi, vi, scale = ~ ablat, data=dat, link="identity", control=list(optimizer="optim"))),
  id8  = B(rma(yi, vi, scale = ~ ablat, data=dat, link="identity", control=list(alpha.min=0, alpha.max=1))),
  id9  = B(rma(yi, vi, scale = ~ ablat, data=dat, link="identity", randhet=TRUE)),
  id10 = B(rma(yi, vi, scale = ~ ablat, data=dat, link="identity", test="t")),
  id11 = B(rma(yi, vi, scale = ~ ablat, data=dat, link="identity", alpha=c(NA, 0))),
  id12 = B(rma(yi, vi, scale = ~ ablat, data=dat, link="identity", control=list(alpha.init=c(-1, 0)))),
  id13 = B(rma(yi, vi, scale = ~ ablat, data=dat, link="identity", control=list(optimizer="constrOptim", reltol=1e-12))),
  ob1  = B(rma(yi, vi, scale = ~ ablat, data=dat, optbeta=TRUE)),
  ob2  = B(rma(yi, vi, mods=~ablat, scale = ~ ablat, data=dat, optbeta=TRUE)),
  ob3  = B(rma(yi, vi, mods=~ablat, scale = ~ year, data=dat, optbeta=TRUE, method="ML")),
  ob4  = B(rma(yi, vi, scale = ~ meta, data=db, optbeta=TRUE)),
  ob5  = B(rma(yi, vi, mods=~wic, scale = ~ grade, data=db, optbeta=TRUE)),
  ob6  = B(rma(yi, vi, mods=~ablat, scale = ~ ablat, data=dat, optbeta=TRUE, link="identity")),
  ob7  = B(rma(yi, vi, scale = ~ ablat, data=dat, optbeta=TRUE, weights=1/vi)),
  ob8  = B(rma(yi, vi, optbeta=TRUE, data=dat)),
  ob9  = B(rma(yi, vi, scale=~ablat, optbeta=TRUE, beta=-0.7, data=dat)),
  ob10 = B(rma(yi, vi, mods=~ablat, scale=~1, optbeta=TRUE, test="knha", data=dat)),
  ob11 = B(rma(yi, vi, scale=~ablat, optbeta=TRUE, weighted=FALSE, data=dat)),
  ob12 = B(rma(yi, vi, scale=~ablat, optbeta=TRUE, data=dat, control=list(beta.init=c(-0.5, 0)))),
  rh1  = B(rma(yi, vi, scale = ~ 1, data=dat, randhet=TRUE)),
  rh2  = B(rma(yi, vi, scale = ~ ablat, data=dat, randhet=TRUE)),
  rh3  = B(rma(yi, vi, mods=~ablat, scale = ~ 1, data=dat, randhet=TRUE)),
  rh4  = B(rma(yi, vi, scale = ~ meta, data=db, randhet=TRUE)),
  rh5  = B(rma(yi, vi, mods=~wic, scale = ~ 1, data=db, randhet=TRUE)),
  rh6  = B(rma(yi, vi, randhet=TRUE, data=dat)),
  rh7  = B(rma(yi, vi, scale = ~ meta, data=db, randhet=TRUE, omega2=0.5)),
  rh8  = B(rma(yi, vi, scale = ~ meta, data=db, randhet=TRUE, test="t")))
# predict() of an identity-link fit: tau^2 on the identity scale
r1 <- rma(yi, vi, scale = ~ ablat, data=dat, link="identity")
r4 <- rma(yi, vi, scale = ~ meta, data=db, link="identity")
pr <- function(p) list(pred=num(p$pred), se=num(p$se), ci.lb=num(p$ci.lb), ci.ub=num(p$ci.ub), text=txt(p))
out$predict <- list(
  p1 = recw(predict(r1, newscale=c(10, 30, 50)), pr),
  p2 = recw(predict(r4, newscale=c(0, 1)), pr))
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix12-ls.json")
