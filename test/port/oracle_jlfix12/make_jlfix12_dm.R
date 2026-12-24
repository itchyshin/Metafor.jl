# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4 with the package calculus installed) for JLFIX12 item 4: deltamethod() with R's own
# derivatives (calculus::derivative / calculus::hessian), coef(), vcov() and print() of the result.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix12_dm.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite)); stopifnot(requireNamespace("calculus", quietly=TRUE))
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
recw <- function(expr, f) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
dm <- function(r) list(coef=num(coef(r)), coefnames=names(coef(r)), vcov=num(vcov(r)), se=num(r$tab$se), zval=num(r$tab$zval),
                       pval=num(r$tab$pval), ci_lb=num(r$tab$ci.lb), ci_ub=num(r$tab$ci.ub), text=txt(r),
                       text_d2=capture.output(print(r, digits=2)))
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
res1 <- rma(yi, vi, mods = ~ ablat, data=dat)
res2 <- rma(yi, vi, mods = ~ ablat + year, data=dat, digits=3)
V2 <- matrix(c(0.04, 0.012, 0.012, 0.09), 2, 2)
V3 <- matrix(c(0.05, 0.01, 0.00, 0.01, 0.08, 0.02, 0.00, 0.02, 0.06), 3, 3)
B <- function(e) recw(e, dm)
out <- list(version=as.character(packageVersion("metafor")), calculus=as.character(packageVersion("calculus")),
            data=list(yi=num(dat$yi), vi=num(dat$vi), ablat=num(dat$ablat), year=num(dat$year)))
out$cases <- list(
  d1  = B(deltamethod(c(0.8, 1.6), V2, fun=function(x) x[1]/x[2])),
  d2  = B(deltamethod(c(0.8, 1.6), V2, fun=function(a, b) a/b, order=2)),
  d3  = B(deltamethod(c(0.8, 1.6), V2, fun=function(a, b) a/b, order=3)),
  d4  = B(deltamethod(c(0.2, -0.1, 0.4), V3, fun=function(x) c(sum=x[1]+x[2]+x[3], prod=exp(x[1]*x[2]), ratio=x[3]/(1+x[1]^2)))),
  d5  = B(deltamethod(c(0.2, -0.1, 0.4), V3, fun=function(x) c(sum=x[1]+x[2]+x[3], prod=exp(x[1]*x[2]), ratio=x[3]/(1+x[1]^2)), order=2)),
  d6  = B(deltamethod(c(0.2, -0.1, 0.4), V3, fun=function(x) c(e=exp(x[1]+x[3]), l=log(2+x[2])), order=3)),
  d7  = B(deltamethod(res1, fun=function(b0, b1) exp(b0 + 30*b1))),
  d8  = B(deltamethod(res1, fun=function(x) c(lat10=exp(x[1]+10*x[2]), lat50=exp(x[1]+50*x[2])), order=2, level=90)),
  d9  = B(deltamethod(res2, fun=function(x) c(x[2]/x[3], x[2]*x[3]))),
  d10 = B(deltamethod(c(1.2), 0.25, fun=function(x) exp(x), order=3, H0=1)),
  d11 = B(deltamethod(c(0.5, 2), c(0.01, 0.04), fun=function(x) x[1]^2 + sqrt(x[2]), H0=1, digits=3)),
  d12 = B(deltamethod(c(0, 0), V2, fun=function(x) c(a=sin(x[1]), b=cos(x[2])*x[1]), order=2)),
  d13 = B(deltamethod(c(1e-12, 3), V2, fun=function(x) x[1]*exp(x[2]))),
  d14 = B(deltamethod(res1, fun=function(x) transf.ztor(x[2]), order=3)))
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix12-dm.json")
