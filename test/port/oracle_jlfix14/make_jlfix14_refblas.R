# SPDX-License-Identifier: GPL-2.0-only
# JLFIX14 item 5 with R's reference BLAS: rma.glmm(measure="RD") with a continuous moderator (the same calls as in
# make_jlfix14.R), plus scale() of the moderators. Run from this folder with the reference BLAS, e.g. on macOS
# (REFDIR any folder outside the repository):
#   ln -sf $R_HOME/lib/libRblas.0.dylib $REFDIR/libRblas.dylib
#   DYLD_LIBRARY_PATH=$REFDIR R_HOME=$R_HOME ORACLE_LIB=/path/to/Rlib-5.3-4 $R_HOME/bin/exec/R --vanilla -f make_jlfix14_refblas.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
stopifnot(grepl("libRblas.0", extSoftVersion()["BLAS"]))
num <- function(v) lapply(as.numeric(unlist(v)), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
hex <- function(v) sprintf("%a", as.numeric(v))
recw <- function(expr, f = function(r) list()) {
   w <- character(0)
   r <- tryCatch(withCallingHandlers(expr, warning=function(wc) { w <<- c(w, conditionMessage(wc)); invokeRestart("muffleWarning") }),
                 error=function(e) e)
   if (inherits(r, "error")) list(ok=FALSE, msg=conditionMessage(r), warnings=w) else c(list(ok=TRUE, warnings=w), f(r))
}
four <- c("ai", "n1i", "ci", "n2i")
bcg4 <- with(dat.bcg, data.frame(ai=tpos, n1i=tpos+tneg, ci=cpos, n2i=cpos+cneg, ablat=ablat))
lau <- dat.lau1992[c(four, "year")]; lau$yr <- lau$year - 1980
D5 <- list(lau=lau[c(four, "year")], lauyr=lau[c(four, "yr")], nw=dat.nielweise2007[c(four, "year")], li=dat.li2007[c(four, "year")],
           anand=dat.anand1999[c(four, "year")], lee=dat.lee2004[c(four, "year")], bcg=bcg4)
mv5 <- c(lau="year", lauyr="yr", nw="year", li="year", anand="year", lee="year", bcg="ablat")
out <- list(version=as.character(packageVersion("metafor")), blas=unname(extSoftVersion()["BLAS"]), arch=R.version$arch)
out$scale <- lapply(names(D5), function(n) list(scaled=hex(scale(D5[[n]][[mv5[n]]]))))
names(out$scale) <- names(D5)
out$rd <- lapply(names(D5), function(n) { d <- D5[[n]]
   recw(eval(bquote(rma.glmm(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, mods=~.(as.name(mv5[n])), data=d))),
        function(r) list(beta=num(r$beta), se=num(r$se), tau2=num(r$tau2))) })
names(out$rd) <- names(D5)
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix14-refblas.json")
