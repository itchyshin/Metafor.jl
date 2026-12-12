# Oracle for regplot(digits = <double>): y-axis labels keep trailing zeros (R metafor 5.3-4). Run here:
#   ORACLE_LIB=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j28_regplot.R
source("trace-lib.R"); E <- mk_env()
b <- dat.bcg
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=b); dat$slab <- paste0("T", dat$trial)
resMD <- rma(yi, vi, mods=~ablat, data=dat, method="DL", slab=slab, measure="RR")
cases <- list()
add <- function(name, f, ...) {
  cat("case", name, "\n")
  r <- run_traced(E, f, ...)
  r$ret <- conv(if (is.data.frame(r$ret)) as.list(r$ret) else r$ret)
  cases[[name]] <<- r
}
add("j28.reg.digits3", "regplot.rma", resMD, mod="ablat", digits=3)
add("j28.reg.digits1.at", "regplot.rma", resMD, mod="ablat", at=c(-1.5,-1,-0.5,0,0.5), digits=1)
add("j28.reg.digits3.atransf", "regplot.rma", resMD, mod="ablat", digits=3, atransf=exp, at=log(c(0.25,0.5,1,2)))
add("j28.reg.default", "regplot.rma", resMD, mod="ablat")
write_json(list(meta=list(R=R.version.string, metafor="5.3.4"), data=list(yi=dat$yi, vi=dat$vi, ablat=dat$ablat, slab=dat$slab), cases=cases),
           "oracle-j28-regplot.json", auto_unbox=TRUE, digits=NA, na="string", pretty=FALSE, null="null")
