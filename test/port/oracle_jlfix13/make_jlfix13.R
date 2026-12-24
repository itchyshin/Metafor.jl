# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4, R 4.6.0) for JLFIX13:
#   1. rma.glmm(model="CM.EL") fixed-effect and ML fits: R's default standard errors (numDeriv Hessian with r = 16),
#      R's with hessianCtrl r = 4, and the exact observed information (noncentral hypergeometric variances enumerated)
#   2. rma.mv(beta = ...): fit statistics with fixed coefficients (R counts only estimated coefficients in p)
#   3. rma.glmm(measure="RD") with a moderator: warnings (see make_jlfix13_refblas.R for R with its reference BLAS)
#   4. collation of 'l' / 'L' followed by U+00B7 (R's ICU 78.1)
#   5. confint(<rma.ls fit with optbeta=TRUE>) stops; llplot(measure="OR") with ai/n1i/ci/n2i
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix13.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite)); stopifnot(requireNamespace("BiasedUrn", quietly=TRUE))
invisible(Sys.setlocale("LC_COLLATE", "en_AU.UTF-8"))
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
recw <- function(expr, f) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
cols <- function(d, v) setNames(lapply(v, function(z) if (is.character(d[[z]])) d[[z]] else num(d[[z]])), v)
out <- list(version=as.character(packageVersion("metafor")), icu=unname(extSoftVersion()["ICU"]))

# ---- 1. CM.EL
four <- c("ai", "n1i", "ci", "n2i")
bcg <- with(dat.bcg, data.frame(ai=tpos, n1i=tpos+tneg, ci=cpos, n2i=cpos+cneg, ablat=ablat))
D1 <- list(li=dat.li2007[four], bcg=bcg, nw=dat.nielweise2007[four], yusuf=dat.yusuf1985[dat.yusuf1985$table == "6", four],
           hine=dat.hine1989[four], egger=dat.egger2001[four], anand=dat.anand1999[four])
out$data1 <- lapply(D1, function(d) cols(d, names(d)))
# exact observed information of the conditional likelihood at beta: sum_i Var_i(x_i) x_i x_i' (enumeration over the support)
exinfo <- function(ai, bi, ci, di, X, b) {
   mu <- drop(X %*% b); I <- matrix(0, ncol(X), ncol(X))
   for (i in seq_along(ai)) {
      m1 <- ai[i]+bi[i]; m2 <- ci[i]+di[i]; n <- ai[i]+ci[i]
      x <- max(0, n-m2):min(n, m1); lw <- lchoose(m1, x) + lchoose(m2, n-x) + x*mu[i]; w <- exp(lw - max(lw)); w <- w/sum(w)
      I <- I + (sum(w*x^2) - sum(w*x)^2) * tcrossprod(X[i,])
   }
   I
}
ce <- function(dn, mods=NULL, method="FE") {
   d <- D1[[dn]]
   f <- function(ctrl=list()) {
      if (is.null(mods)) rma.glmm(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=d, model="CM.EL", method=method, control=ctrl)
      else rma.glmm(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=d, mods=mods, model="CM.EL", method=method, control=ctrl)
   }
   recw(f(), function(r) {
      r4 <- suppressWarnings(f(list(hessianCtrl=list(r=4))))
      o <- list(beta=num(r$beta), se=num(r$se), tau2=num(r$tau2), se_r4=num(r4$se), QE=num(r$QE.Wld), QE_r4=num(r4$QE.Wld),
                llML=num(r$fit.stats["ll", "ML"]), parms=num(r$parms))
      if (method == "FE") {
         ok <- !(is.na(d$ai) | is.na(d$ci))
         X <- if (is.null(mods)) matrix(1, sum(ok), 1) else model.matrix(mods, data=d)[ok, , drop=FALSE]
         ai <- d$ai[ok]; ci <- d$ci[ok]; bi <- d$n1i[ok] - ai; di <- d$n2i[ok] - ci
         keep <- !((ai == 0 & ci == 0) | (bi == 0 & di == 0))
         o$se_exact <- num(sqrt(diag(solve(exinfo(ai[keep], bi[keep], ci[keep], di[keep], X[keep, , drop=FALSE], coef(r))))))
      }
      o
   })
}
out$cmel <- list(li=ce("li"), bcg=ce("bcg"), bcgm=ce("bcg", ~ablat), nw=ce("nw"), yusuf=ce("yusuf"), hine=ce("hine"),
                 egger=ce("egger"), anand=ce("anand"), liML=ce("li", method="ML"), bcgML=ce("bcg", method="ML"))
out$cmel_err <- list(
  rr=recw(rma.glmm(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=bcg, model="CM.EL"), function(r) list()),
  rd=recw(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=bcg, model="CM.EL"), function(r) list()))

# ---- 2. rma.mv with fixed coefficients
as <- dat.assink2016; dk <- dat.konstantopoulos2011
db <- dat.berkey1998; V <- vcalc(vi=1, cluster=author, rvars=c(v1i, v2i), data=db)
eb <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
out$data2 <- list(as=cols(as, c("yi", "vi", "study", "esid", "deltype", "year")), dk=cols(dk, c("yi", "vi", "district", "school", "year")),
                  db=c(cols(db, c("yi", "outcome", "trial")), list(V=num(V))), eb=cols(eb, c("yi", "vi", "trial", "ablat", "year")))
mv <- function(r) list(beta=num(r$beta), se=num(r$se), p=num(r$p), parms=num(r$parms), fitML=num(r$fit.stats$ML),
                       fitREML=num(r$fit.stats$REML), text=txt(r))
out$mv <- list(
  b1=recw(rma.mv(yi, vi, mods=~deltype, random=~1|study/esid, data=as, beta=c(NA, 0, NA)), mv),
  b2=recw(rma.mv(yi, vi, mods=~deltype, random=~1|study/esid, data=as, beta=c(NA, 0, NA), method="ML"), mv),
  b3=recw(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, beta=c(NA, 0.01), method="ML"), mv),
  b4=recw(rma.mv(yi, V, mods=~outcome-1, random=~outcome|trial, struct="UN", data=db, beta=c(NA, 0.3)), mv),
  b5=recw(rma.mv(yi, vi, mods=~deltype + year, random=~1|study/esid, data=as, beta=c(NA, 0, NA, 0), optbeta=TRUE), mv),
  b6=recw(rma.mv(yi, vi, mods=~ablat + year, random=~1|trial, data=eb, beta=c(NA, NA, 0), method="ML"), mv),
  b7=recw(rma.mv(yi, vi, mods=~ablat + year, random=~1|trial, data=eb, beta=c(NA, -0.03, 0)), mv))

# ---- 3. rma.glmm RD with a moderator (R with its default BLAS; see make_jlfix13_refblas.R)
ww <- function(r) list()
out$rd <- list(
  rd1=recw(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, mods=~year, data=dat.egger2001), ww),
  rd2=recw(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, mods=~age, data=dat.laopaiboon2015), ww),
  rd3=recw(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=dat.li2007, method="FE"), ww))
out$blas <- unname(extSoftVersion()["BLAS"])
out$data3 <- list(egger=cols(dat.egger2001, c(four, "year")), lao=cols(dat.laopaiboon2015, c(four, "age")),
                  li=cols(dat.li2007, four))

# ---- 4. collation
md <- "·"
S1 <- c("l", paste0("l", md), "l l", "la", paste0("l", md, "a"), "lj", "ll", paste0("l", md, "l"), "lm", "Ll", "lz", "m")
S2 <- c("L", paste0("L", md), "La", paste0("L", md, "a"), "l", paste0("l", md), "Ŀ", "Lb", paste0("L", md, "L"), "LM", "lb")
S3 <- c("col·lecció", "collecció", "colecció", "col l", "col·l", "col.l", "coll", "colm", "col·la",
        "colk", "Col·la")
eqp <- list(c(paste0("l", md), "ŀ"), c(paste0("L", md), "Ŀ"), c(paste0("l", md, "l"), "ŀl"), c("l·", "ŀ"),
            c(paste0("l", md), paste0("L", md)), c(paste0("x", md), "x"), c(paste0("ĺ", md), "ĺ"),
            c(paste0("l", md, md), paste0("ŀ", md)), c(paste0("l", md, "a"), "la"), c(paste0("l", md), "l l"))
cmp <- function(a, b) if (a == b) 0L else if (a < b) -1L else if (b < a) 1L else 0L
out$coll <- list(S1=S1, S2=S2, S3=S3, sort1=sort(S1), sort2=sort(S2), sort3=sort(S3),
                 eq=lapply(eqp, function(p) list(a=p[1], b=p[2], cmp=cmp(p[1], p[2]))))

# ---- 5. confint(<optbeta>) and llplot with n1i/n2i
dat <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
out$data5 <- list(yi=num(dat$yi), vi=num(dat$vi), ablat=num(dat$ablat))
rls <- suppressWarnings(rma(yi, vi, mods=~ablat, scale=~ablat, data=dat, optbeta=TRUE))
rls2 <- suppressWarnings(rma(yi, vi, scale=~ablat, data=dat, optbeta=TRUE))
ci_ <- function(r) list(text=txt(r))
out$confint <- list(
  c1=recw(confint(rls), ci_),
  c2=recw(confint(rls2, fixed=TRUE), ci_),
  c3=recw(confint(rls, alpha=2), ci_),
  c4=recw(confint(rls, parm=1), ci_),
  c5=recw(confint(rls, xlim=c(1, 2, 3)), ci_))
pdf(NULL)
ll <- function(r) list(lls=num(r))
li <- dat.li2007; bc <- bcg; eg <- dat.egger2001
out$llplot <- list(
  l1=recw(llplot(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=bc), ll),
  l2=recw(llplot(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=li, xlim=c(-3, 3), level=90), ll),
  l3=recw(llplot(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, subset=c(2, 4, 6, 8, 10), scale=FALSE, xvals=300), ll),
  l4=recw(llplot(measure="OR", ai=c(2, 5, NA, 9), n1i=c(20, 50, 30, 40), ci=c(3, 1, 4, 8), di=c(22, 49, 26, 32)), ll),
  l5=recw(llplot(measure="OR", ai=c(2, 5, 7), bi=c(18, 45, 23), n1i=c(20, 50, 31), ci=c(3, 1, 4), n2i=c(25, 50, 30)), ll),
  l6=recw(llplot(measure="OR", ai=c(2, 5, 7), n1i=c(20, 50, 31), ci=c(3, 1, 4)), ll),
  l7=recw(llplot(measure="OR", ai=c(2, 5, 7), bi=c(18, NA, 23), n1i=c(20, 50, 30), ci=c(3, 1, 4), n2i=c(25, 50, 30)), ll))
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix13.json")
