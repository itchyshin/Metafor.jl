# Oracle for forest() and regplot() of rma.mv and selection-model fits (R metafor 5.3-4).
# Every graphics primitive the R plot functions call is recorded (trace-lib.R, copied from the W3 plot oracle).
# Run from this folder:  ORACLE_LIB=$R_LIBS_5_3_4 Rscript make_mvsel_plots.R
source("trace-lib.R"); E <- mk_env()
CT <- list(rel.tol=1e-10)
dk <- dat.konstantopoulos2011
mv1 <- rma.mv(yi, vi, random=~1|district/school, data=dk, control=CT)
mv2 <- rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, control=CT)
db <- dat.berkey1998
V <- bldiag(lapply(split(db[c("v1i","v2i")], db$trial), as.matrix))
mvG <- rma.mv(yi, V, random=~outcome|trial, struct="UN", data=db, control=CT)
dh <- dat.hackshaw1998
r1 <- rma(yi, vi, data=dh, method="ML")
sel1 <- selmodel(r1, type="beta")
r2 <- rma(yi, vi, mods=~year, data=dh, method="ML")
sel2 <- selmodel(r2, type="stepfun", steps=0.025)
cases <- list()
# Long coordinate vectors (forest diamonds have 4 x 10000 points) are kept as 101 evenly spaced elements plus
# their total length, so the JSON stays small; the Julia test thins its vectors the same way before comparing.
thin <- function(v) {
  if (!is.numeric(v) || length(v) <= 400) return(v)
  n <- length(v); i <- unique(round(seq(1, n, length.out=101)))
  list(thinned=TRUE, n=n, i=i, v=v[i])
}
add <- function(name, f, ...) {
  cat("case", name, "\n")
  r <- tryCatch(run_traced(E, f, ...), error=function(e) list(error=conditionMessage(e)))
  if (!is.null(r$error)) { cat("  ERROR:", r$error, "\n"); cases[[name]] <<- r; return(invisible()) }
  r$ret <- conv(if (is.data.frame(r$ret)) as.list(r$ret) else r$ret)
  r$trace <- lapply(r$trace, function(tc) { tc$args <- lapply(tc$args, thin); tc })
  cases[[name]] <<- r
}
F <- "forest.rma"; RP <- "regplot.rma"
# 'cex' is set when k is large: R then shrinks the text by strheight("O") of the device, a device-font quantity.
add("forest.mv", F, mv1, cex=0.6)
add("forest.mv.pred", F, mv1, addpred=TRUE, header=TRUE, cex=0.6)
add("forest.mv.weights", F, mv1, showweights=TRUE, atransf=exp, cex=0.6)
add("forest.mv.mods", F, mv2, cex=0.6)
add("forest.mv.mods.pred", F, mv2, addpred=TRUE, cex=0.6)
add("forest.mvG.lev1", F, mvG)
add("forest.mvG.addpredT", F, mvG, addpred=TRUE)
add("forest.mvG.lev2", F, mvG, addpred=2)
add("regplot.mv", RP, mv2)
add("regplot.mv.pi", RP, mv2, pi=TRUE, label="piout", xlim=c(1975, 2005))
add("forest.sel", F, sel1, cex=0.9)
add("forest.sel.pred", F, sel1, addpred=TRUE, atransf=exp, cex=0.9)
add("forest.sel.weightsT", F, sel1, showweights=TRUE)
add("forest.sel.mods", F, sel2, cex=0.9)
add("regplot.sel", RP, sel2)
add("regplot.sel.pi", RP, sel2, pi=TRUE, psize="seinv")
est <- list(
  mv1=list(sigma2=num(mv1$sigma2)), mv2=list(sigma2=num(mv2$sigma2)),
  mvG=list(tau2=num(mvG$tau2), rho=num(mvG$rho)),
  sel1=list(beta=num(sel1$beta), tau2=num(sel1$tau2), delta=num(sel1$delta)),
  sel2=list(beta=num(sel2$beta), tau2=num(sel2$tau2), delta=num(sel2$delta)))
write_json(list(meta=list(R=R.version.string, metafor="5.3.4"), est=est, cases=cases), "oracle-mvsel-plots.json",
           auto_unbox=TRUE, digits=NA, na="string", pretty=FALSE, null="null")
cat("done", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "errors\n")
