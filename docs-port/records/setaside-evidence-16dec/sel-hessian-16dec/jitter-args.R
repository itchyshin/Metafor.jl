# lane JD, 16 Dec 2026: argsweep case selmodel.rma.uni::prec = selmodel(uML, type="negexp", prec="sei") on bcg RR yi, vi; uML = rma.uni(yi, vi, method="ML")
.libPaths(c(Sys.getenv("R_LIBS"), .libPaths()))
suppressMessages({library(metafor); library(metadat); library(jsonlite)})
.A <- commandArgs(TRUE); SEED <- as.integer(.A[1]); REL <- as.numeric(.A[2]); OUTF <- .A[3]
jit <- function(x) x * (1 + REL * runif(length(x), -1, 1))
bcg <- dat.bcg
es0 <- escalc("RR", ai=bcg$tpos, bi=bcg$tneg, ci=bcg$cpos, di=bcg$cneg)
yi <- as.numeric(es0$yi); vi <- as.numeric(es0$vi)
if (SEED > 0) { set.seed(SEED); yi <- jit(yi); vi <- jit(vi) }
uML <- rma.uni(yi, vi, method="ML")
selN <- selmodel(uML, type="negexp", prec="sei")
u <- unclass(selN); out <- list()
for (nm in names(u)) { v <- u[[nm]]; if (is.numeric(v) || is.logical(v)) out[[gsub(".", "_", nm, fixed=TRUE)]] <- lapply(as.numeric(v), function(z) if (is.na(z)) "NA" else z) }
write(toJSON(out, auto_unbox=TRUE, digits=NA), OUTF)
