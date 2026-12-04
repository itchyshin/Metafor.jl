# Oracle for rma.glmm(measure="OR", model="CM.EL") with control=list(dnchgcalc="dnoncenhypergeom") (R metafor 5.3-4,
# lme4). With this setting R evaluates the noncentral hypergeometric density with its own routine (no BiasedUrn),
# so the cases can be run in any R library. Data: dat.bcg, dat.nielweise2007 (no rows are stored).
# Run from this folder:  ORACLE_LIB=$R_LIBS_5_3_4 Rscript make_glmm_cmel_dnch.R
# The file oracle-glmm-cmel-dnch.json is from R 4.6.0 on arm64 macOS with Apple's Accelerate BLAS (the BLAS that R
# installation is set to). oracle-glmm-cmel-dnch-refblas.json is the same script in the same R, started with R's own
# reference BLAS (a private copy of libRblas.0.dylib named libRblas.dylib, found first through DYLD_LIBRARY_PATH; the
# binary bin/exec/R is started directly with R_HOME set). The two runs agree in the estimates to 3e-9 but differ by up
# to 1.2 percent in standard errors and 12 percent in the p-value of the Wald heterogeneity test, and one fit converges
# in one run and stops in the other: the Hessian (numDeriv, r = 16) differences rounding noise of the objective.
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
bcg <- dat.bcg
nw07 <- dat.nielweise2007; nw07$bi <- nw07$n1i - nw07$ai; nw07$di <- nw07$n2i - nw07$ci
ctl <- list(dnchgcalc="dnoncenhypergeom")
num <- function(x) if (is.null(x)) NULL else unname(as.numeric(x))
cases <- list()
run <- function(id, args) {
  w <- character()
  cl <- as.call(c(list(quote(rma.glmm), measure="OR", model="CM.EL", control=ctl), args))
  r <- withCallingHandlers(tryCatch(eval(cl, globalenv()), error=function(e) e),
                           warning=function(w_) { w <<- c(w, conditionMessage(w_)); invokeRestart("muffleWarning") })
  if (inherits(r, "error")) { cases[[id]] <<- list(error=conditionMessage(r), warnings=w); cat(id, "ERROR", conditionMessage(r), "\n"); return(invisible()) }
  cases[[id]] <<- list(beta=num(r$beta), se=num(r$se), zval=num(r$zval), pval=num(r$pval), ci.lb=num(r$ci.lb), ci.ub=num(r$ci.ub),
                       vb=num(r$vb), tau2=num(r$tau2), se.tau2=num(r$se.tau2), ci.lb.tau2=num(r$ci.lb.tau2), ci.ub.tau2=num(r$ci.ub.tau2),
                       QE.Wld=num(r$QE.Wld), QEp.Wld=num(r$QEp.Wld), QE.LRT=num(r$QE.LRT), QEp.LRT=num(r$QEp.LRT), QM=num(r$QM), QMp=num(r$QMp),
                       fit.stats=num(r$fit.stats$ML), I2=num(r$I2), H2=num(r$H2), warnings=w)
  cat(id, "tau2", r$tau2, "se.tau2", r$se.tau2, "\n")
}
bc <- function(id, ...) run(id, c(list(ai=quote(tpos), bi=quote(tneg), ci=quote(cpos), di=quote(cneg), data=quote(bcg)), list(...)))
nw <- function(id, ...) run(id, c(list(ai=quote(ai), bi=quote(bi), ci=quote(ci), di=quote(di), data=quote(nw07)), list(...)))
bc("bcg.ML", method="ML"); bc("bcg.FE", method="FE")
nw("nw07.ML", method="ML"); nw("nw07.FE", method="FE")
bc("bcg.mods-ablat.ML", method="ML", mods=~ablat); bc("bcg.mods-ablat.FE", method="FE", mods=~ablat)
bc("bcg.mods-alloc.ML", method="ML", mods=~factor(alloc)); bc("bcg.mods-noint.ML", method="ML", mods=~ablat - 1)
bc("bcg.btt-2.ML", method="ML", mods=~ablat + year, btt=2)
bc("bcg.k2.ML", method="ML", subset=1:2)
nw("nw07.mods-year.ML", method="ML", mods=~year)
write_json(list(meta=list(R=R.version.string, metafor="5.3.4", lme4=as.character(packageVersion("lme4"))), cases=cases),
           "oracle-glmm-cmel-dnch.json", auto_unbox=TRUE, digits=NA, na="string", null="null", pretty=TRUE)
