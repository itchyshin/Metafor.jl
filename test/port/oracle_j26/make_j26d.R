# Oracle for the centred-year case of runtests_j26_robust_coef.jl (R 4.6 / metafor 5.3-4), added 14 Dec 2026 by owner
# decision (dec-robust-coef-14dec): the mv_mods case of oracle-j26c.json (~ ablat + year, uncentred year) is R noise
# limited; the same model with year centred at its mean is well conditioned and is compared beside it.
# coef(summary(robust(rma.mv(yi, vi, mods = ~ ablat + yearc, random = ~ 1 | trial), cluster = trial))).
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
e <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
e$yearc <- e$year - mean(e$year)
tab <- function(r) { f <- coef(summary(r)); list(names=names(f), rownames=rownames(f), cols=lapply(f, as.numeric)) }
cases <- list(
  mv_mods_centred = tab(robust(rma.mv(yi, vi, mods=~ablat+yearc, random=~1|trial, data=e), cluster=e$trial)))
out <- list(yearc=as.numeric(e$yearc), cases=cases)
write(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", na="null"), "oracle-j26d.json")
