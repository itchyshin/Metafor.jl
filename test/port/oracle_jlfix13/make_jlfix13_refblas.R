# SPDX-License-Identifier: GPL-2.0-only
# JLFIX13 item 3 with R's reference BLAS: the warnings of rma.glmm(measure="RD") with a moderator depend on the rounding
# of fitted probabilities that are 0 in exact arithmetic (glm.fit's validity check); R with Apple's vecLib BLAS and R
# with its reference BLAS differ on dat.laopaiboon2015. Run from this folder with the reference BLAS, e.g. on macOS
# (REFDIR any folder outside the repository):
#   ln -sf $R_HOME/lib/libRblas.0.dylib $REFDIR/libRblas.dylib
#   DYLD_LIBRARY_PATH=$REFDIR R_HOME=$R_HOME ORACLE_LIB=/path/to/Rlib-5.3-4 $R_HOME/bin/exec/R --vanilla -f make_jlfix13_refblas.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
stopifnot(grepl("libRblas.0", extSoftVersion()["BLAS"]))
recw <- function(expr) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else list(ok=TRUE, warnings=w)
}
out <- list(version=as.character(packageVersion("metafor")), blas=unname(extSoftVersion()["BLAS"]), rd=list(
  rd1=recw(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, mods=~year, data=dat.egger2001)),
  rd2=recw(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, mods=~age, data=dat.laopaiboon2015)),
  rd3=recw(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=dat.li2007, method="FE"))))
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix13-refblas.json")
