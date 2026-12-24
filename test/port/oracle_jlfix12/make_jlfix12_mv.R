# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for JLFIX12 item 2: rma.mv() with optbeta=TRUE (and fixed 'beta' values), vccon,
# control=list(nearpd=TRUE) and restart=TRUE.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix12_mv.R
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
fit <- function(r) list(beta=num(r$beta), se=num(r$se), sigma2=num(r$sigma2), tau2=num(r$tau2), rho=num(r$rho),
                        gamma2=num(r$gamma2), phi=num(r$phi), QM=num(r$QM), parms=num(r$parms),
                        llML=num(r$fit.stats$ML[1]), llREML=num(r$fit.stats$REML[1]), AIC=num(r$fit.stats[3, ]), text=txt(r))
dk <- dat.konstantopoulos2011
db <- dat.berkey1998; V <- vcalc(vi=1, cluster=author, rvars=c(v1i, v2i), data=db)
V2 <- V; V2[1,2] <- V2[2,1] <- 1.5*sqrt(V[1,1]*V[2,2])
out <- list(version=as.character(packageVersion("metafor")),
            data=list(dk=list(yi=num(dk$yi), vi=num(dk$vi), district=num(dk$district), school=num(dk$school), year=num(dk$year)),
                      db=list(yi=num(db$yi), outcome=as.character(db$outcome), trial=num(db$trial), author=as.character(db$author),
                              V=num(V), V2=num(V2))))
B <- function(e) recw(e, fit)
out$cases <- list(
  mo1 = B(rma.mv(yi, vi, random=~1|district/school, data=dk, optbeta=TRUE)),
  mo2 = B(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, optbeta=TRUE)),
  mo3 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, optbeta=TRUE)),
  mo4 = B(rma.mv(yi, vi, random=~1|district/school, data=dk, optbeta=TRUE, method="ML")),
  mo5 = B(rma.mv(yi, vi, random=~1|district/school, data=dk, optbeta=TRUE, W=1/dk$vi)),
  mo6 = B(rma.mv(yi, vi, random=~1|district/school, data=dk, optbeta=TRUE, sigma2=c(NA, 0.03))),
  mo7 = B(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, optbeta=TRUE, beta=c(NA, 0))),
  mo8 = B(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, beta=c(NA, 0))),
  mo9 = B(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, beta=c(NA, 0, 1))),
  mo10 = B(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, lambda1=0.5)),
  vc1 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, vccon=list(tau2=c(1,1)))),
  vc2 = B(rma.mv(yi, vi, random=~1|district/school, data=dk, vccon=list(sigma2=c(1,1)))),
  vc3 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="HCS", data=db, vccon=list(tau2=c(1,1)))),
  vc4 = B(rma.mv(yi, vi, random=~1|district/school, data=dk, vccon=list(sigma2=c(1,1,1)))),
  vc5 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, tau2=c(0.1,NA), vccon=list(tau2=c(1,1)))),
  vc6 = B(rma.mv(yi, V, mods=~outcome-1, random=list(~outcome|trial, ~outcome|author), struct=c("UN","UN"), data=db, vccon=list(tau2=c(1,1), gamma2=c(1,1)))),
  vc7 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, tau2=c(0.1,NA,NA), vccon=list(tau2=c(1,1)))),
  np1 = B(rma.mv(yi, vi, random=~1|district/school, data=dk, control=list(nearpd=TRUE))),
  np2 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, control=list(nearpd=TRUE))),
  np3 = B(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, control=list(nearpd=TRUE), method="ML")),
  np4 = B(rma.mv(yi, V2, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db)),
  np5 = B(rma.mv(yi, V2, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, control=list(nearpd=TRUE))),
  np6 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="HCS", data=db, control=list(nearpd=TRUE))))
# restart: a fixed sequence (each restart uses the estimates of the fit just before it)
out$restart <- list(
  rs0 = B(rma.mv(yi, vi, random=~1|district/school, data=dk)),
  rs1 = B(rma.mv(yi, vi, random=~1|district/school, data=dk, restart=TRUE)),
  rs2 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, restart=TRUE)),
  rs3 = B(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, restart=TRUE)),
  rs4 = B(rma.mv(yi, vi, random=~1|school, data=dk, restart=TRUE)),
  rs5 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db)),
  rs6 = B(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, restart=TRUE)))
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix12-mv.json")
