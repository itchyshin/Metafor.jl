# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4, lme4, BiasedUrn installed) for JLFIX12 item 3: rma.glmm() with the experimental
# measures RR, RD (UM.FS / UM.RS, FE), PR and PLN; CM.EL with the default dnchgcalc="dFNCHypergeo" (BiasedUrn);
# llplot(measure="OR") (BiasedUrn::dFNCHypergeo).
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix12_glmm.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite)); stopifnot(requireNamespace("BiasedUrn", quietly=TRUE))
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
recw <- function(expr, f) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
fit <- function(r) list(beta=num(r$beta), se=num(r$se), tau2=num(r$tau2), se_tau2=num(r$se.tau2), QM=num(r$QM),
                        QE_Wld=num(r$QE.Wld), QE_LRT=num(r$QE.LRT), llML=num(r$fit.stats$ML[1]), parms=num(r$parms), text=txt(r))
bcg <- dat.bcg; bcg$n1i <- bcg$tpos + bcg$tneg; bcg$n2i <- bcg$cpos + bcg$cneg
nw <- dat.nielweise2007; db <- dat.debruin2009; pz <- dat.pritz1997; li <- dat.li2007
out <- list(version=as.character(packageVersion("metafor")), lme4=as.character(packageVersion("lme4")),
            BiasedUrn=as.character(packageVersion("BiasedUrn")),
            data=list(bcg=list(tpos=num(bcg$tpos), tneg=num(bcg$tneg), cpos=num(bcg$cpos), cneg=num(bcg$cneg), ablat=num(bcg$ablat)),
                      nw=list(ai=num(nw$ai), n1i=num(nw$n1i), ci=num(nw$ci), n2i=num(nw$n2i)),
                      db=list(xi=num(db$xi), ni=num(db$ni)), pz=list(xi=num(pz$xi), ni=num(pz$ni)),
                      li=list(ai=num(li$ai), n1i=num(li$n1i), ci=num(li$ci), n2i=num(li$n2i))))
B <- function(e) recw(e, fit)
out$cases <- list(
  rr1 = B(rma.glmm(measure="RR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg)),
  rr2 = B(rma.glmm(measure="RR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, model="UM.RS")),
  rr3 = B(rma.glmm(measure="RR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, method="FE")),
  rr4 = B(rma.glmm(measure="RR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, mods=~ablat, data=bcg)),
  rr5 = B(rma.glmm(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=nw)),
  rr6 = B(rma.glmm(measure="RR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, model="CM.EL")),
  rd1 = B(rma.glmm(measure="RD", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg)),
  rd2 = B(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=nw)),
  rd3 = B(rma.glmm(measure="RD", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, method="FE")),
  rd4 = B(rma.glmm(measure="RD", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, model="UM.RS")),
  rd5 = B(rma.glmm(measure="RD", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, mods=~ablat, data=bcg)),
  rd6 = B(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=li, method="FE")),
  pr1 = B(rma.glmm(measure="PR", xi=xi, ni=ni, data=pz)),
  pr3 = B(rma.glmm(measure="PR", xi=xi, ni=ni, data=db)),
  pr4 = B(rma.glmm(measure="PR", xi=xi, ni=ni, data=db, method="FE")),
  pr6 = B(rma.glmm(measure="PR", xi=tpos, ni=n1i, data=bcg)),
  pr7 = B(rma.glmm(measure="PR", xi=xi, ni=ni, data=pz, method="FE")),
  pr8 = B(rma.glmm(measure="PR", xi=xi, ni=ni, data=db, model="UM.RS")),
  pl2 = B(rma.glmm(measure="PLN", xi=ci, ni=n2i, data=nw, method="FE")),
  pl3 = B(rma.glmm(measure="PLN", xi=xi, ni=ni, data=db)),
  pl4 = B(rma.glmm(measure="PLN", xi=tpos, ni=n1i, data=bcg)),
  pl5 = B(rma.glmm(measure="PLN", xi=xi, ni=ni, data=pz, method="FE")),
  pl6 = B(rma.glmm(measure="PLN", xi=xi, ni=ni, mods=~I(ni/100), data=pz)),
  pl7 = B(rma.glmm(measure="PLN", xi=tpos, ni=n1i, mods=~ablat, data=bcg)),
  # CM.EL with the default density routine (BiasedUrn::dFNCHypergeo)
  ce1 = B(rma.glmm(measure="OR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, model="CM.EL", method="FE")),
  ce2 = B(rma.glmm(measure="OR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, model="CM.EL")),
  ce3 = B(rma.glmm(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=nw, model="CM.EL")),
  ce4 = B(rma.glmm(measure="OR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, mods=~ablat, data=bcg, model="CM.EL")),
  ce5 = B(rma.glmm(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=li, model="CM.EL", method="FE")),
  ce6 = B(rma.glmm(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=li, model="CM.EL")))
pdf(NULL)
ll <- function(r) list(lls=num(r))
out$llplot <- list(
  l1 = recw(llplot(measure="OR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg), ll),
  l2 = recw(llplot(measure="OR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, scale=FALSE, xvals=200), ll),
  l3 = recw(llplot(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=nw), ll),
  l4 = recw(llplot(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=li, xlim=c(-3, 3), level=90), ll),
  l5 = recw(llplot(measure="OR", ai=tpos, n1i=n1i, ci=cpos, n2i=n2i, data=bcg, subset=c(1, 3, 5, 7), scale=FALSE), ll),
  l6 = recw(llplot(measure="OR", ai=c(0, 5, 40), n1i=c(20, 50, 400), ci=c(3, 0, 60), n2i=c(25, 45, 410), xlim=c(-5, 5)), ll))
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix12-glmm.json")
