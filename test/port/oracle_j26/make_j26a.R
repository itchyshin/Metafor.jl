# Oracle for test/port/runtests_j26_regtest_slab.jl (R 4.6 / metafor 5.3-4): the study labels of the auxiliary fit of regtest().
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
b <- dat.bcg; e <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=b, slab=paste(author, year))
e0 <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=b)
eNA <- e; eNA$yi[c(2,5)] <- NA
info <- function(r) list(slab=as.character(r$fit$slab), slab_null=r$fit$slab.null, zval=r$zval, pval=r$pval)
out <- list(
  yi=as.numeric(e$yi), vi=as.numeric(e$vi), slab=paste(b$author, b$year), ablat=b$ablat,
  named      = info(regtest(rma(yi, vi, data=e), ret.fit=TRUE)),
  default    = info(regtest(rma(yi, vi, data=e0), ret.fit=TRUE)),
  na         = info(regtest(rma(yi, vi, data=eNA), ret.fit=TRUE)),
  predvi     = info(regtest(rma(yi, vi, data=e), predictor="vi", ret.fit=TRUE)),
  mods       = info(regtest(rma(yi, vi, mods=~ablat, data=e), ret.fit=TRUE)),
  vector     = info(regtest(e0$yi, vi=e0$vi, ret.fit=TRUE)),
  vector_att = info(regtest(e$yi, vi=e$vi, ret.fit=TRUE)))
write(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "oracle-j26a.json")
