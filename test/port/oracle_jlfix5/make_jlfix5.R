# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for three points of a code review:
#   1. a logical 'subset' with NA (NA counts as FALSE), in rma.uni(), rma.mv() and rma.glmm()
#   2. the checks of a numeric 'subset' in .chksubset(): values above k, zeros, non-integers, NAs, mixed signs,
#      repeated and unordered values, length 0, k = 0 after subsetting
#   3. non-finite outcomes (yi = Inf, -Inf) with each estimator of rma.uni(): which error R gives, or which fit
# For every case the JSON holds either the error message or k, the rows used, beta, se, tau2 (sigma2 for rma.mv).
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix5.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
num <- function(v) lapply(as.numeric(v), function(z) if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
run <- function(expr) {
   tryCatch({
      f <- suppressWarnings(expr)
      vc <- if (inherits(f, "rma.mv")) f$sigma2 else f$tau2
      list(ok=TRUE, k=f$k, rows=which(f$subset), beta=num(f$beta), se=num(f$se), vc=num(vc))
   }, error=function(e) list(ok=FALSE, msg=conditionMessage(e)))
}
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)       # k = 13
dat$lna <- c(TRUE, FALSE, NA, TRUE, TRUE, NA, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE)
T13 <- rep(TRUE, 13)
SUB <- list(
   log_na      = dat$lna,
   log_alltrue = T13,
   log_allna   = rep(NA, 13),
   log_allfalse= rep(FALSE, 13),
   log_short   = c(TRUE, FALSE, TRUE),
   log_len0    = logical(0),
   num_above_k = 1:100,
   num_zero    = c(1, 0, 3, 5, 7),
   num_allzero = c(0, 0),
   num_frac    = c(1.5, 2, 6.4, 9),
   num_half    = c(2.5, 4, 0.4, 11.5),
   num_mixed   = c(1, -2),
   num_dup     = c(7, 3, 1, 1, 12, 3),
   num_na      = c(NA, 2, 5, 9),
   num_neg     = -c(1, 13),
   num_negzero = c(-1, 0, -3),
   num_neg_big = c(-1, -20),
   num_negfrac = c(-1.6, -4),
   num_len0    = integer(0),
   chr         = c("a", "b"))
out <- list(uni=list(), esc=list(), mv=list(), glmm=list(), inf=list())
for (n in names(SUB)) {
   s <- SUB[[n]]
   out$uni[[n]] <- run(rma(yi, vi, data=dat, subset=s, method="REML"))
   out$esc[[n]] <- run(rma(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, subset=s, method="DL"))
}
for (n in c("log_na", "log_short", "num_above_k", "num_zero", "num_frac", "num_mixed", "num_dup", "num_na", "num_neg_big", "num_allzero", "num_len0")) {
   s <- SUB[[n]]
   out$mv[[n]]   <- run(rma.mv(yi, vi, random = ~ 1 | trial, data=dat, subset=s))
   out$glmm[[n]] <- run(rma.glmm(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg, subset=s, model="UM.FS", method="EE"))
}
out$uni[["col_log_na"]] <- run(rma(yi, vi, data=dat, subset=lna, method="REML"))
YS <- list(pinf=c(1, Inf, 2), ninf=c(1, -Inf, 2), nan=c(1, NaN, 2), fin=c(1, 3, 2))
for (m in c("DL", "HE", "HS", "HSk", "SJ", "ML", "REML", "EB", "PM", "PMM", "DLIT", "SJIT", "EE", "FE"))
   for (yn in names(YS)) {
      r <- tryCatch({
         f <- suppressWarnings(rma(YS[[yn]], c(.1, .1, .1), method=m))
         list(ok=TRUE, k=f$k, beta=num(f$beta), se=num(f$se), vc=num(f$tau2))
      }, error=function(e) list(ok=FALSE, msg=conditionMessage(e)))
      out$inf[[paste(m, yn, sep="_")]] <- r
   }
out$data <- list(yi=as.numeric(dat$yi), vi=as.numeric(dat$vi), trial=dat$trial, tpos=dat$tpos, tneg=dat$tneg, cpos=dat$cpos, cneg=dat$cneg)
out$version <- as.character(packageVersion("metafor"))
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", pretty=TRUE), "oracle-jlfix5.json")
