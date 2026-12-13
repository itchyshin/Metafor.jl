# Oracle for runtests_j26_robust_coef.jl (R 4.6 / metafor 5.3-4): coef(summary(robust(<rma.uni or rma.mv fit>))).
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
e <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
tab <- function(r) { f <- coef(summary(r)); list(names=names(f), rownames=rownames(f), cols=lapply(f, as.numeric)) }
cases <- list(
  uni_mods  = tab(robust(rma(yi, vi, mods=~ablat+year, data=e), cluster=e$trial)),
  uni_int   = tab(robust(rma(yi, vi, data=e), cluster=e$trial)),
  uni_noadj = tab(robust(rma(yi, vi, mods=~ablat, data=e), cluster=e$trial, adjust=FALSE)),
  mv_mods   = tab(robust(rma.mv(yi, vi, mods=~ablat+year, random=~1|trial, data=e), cluster=e$trial)),
  mv_ablat  = tab(robust(rma.mv(yi, vi, mods=~ablat, random=~1|trial, data=e), cluster=e$trial)),
  mv_int    = tab(robust(rma.mv(yi, vi, random=~1|trial, data=e), cluster=e$trial)))
out <- list(yi=as.numeric(e$yi), vi=as.numeric(e$vi), trial=e$trial, ablat=e$ablat, year=e$year, cases=cases)
write(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", na="null"), "oracle-j26c.json")
