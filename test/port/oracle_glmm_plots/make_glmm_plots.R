# Oracle for forest(), regplot() and labbe() of rma.glmm fits (R metafor 5.3-4). Every graphics primitive the R plot
# functions call is recorded (trace-lib.R). Data: dat.bcg (OR), dat.nielweise2008 (IRR); no data rows are stored.
# Run from this folder:  ORACLE_LIB=$R_LIBS_5_3_4 Rscript make_glmm_plots.R
source("trace-lib.R"); E <- mk_env()
suppressMessages(library(lme4))
bcg <- dat.bcg
g1 <- rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, measure="OR", model="UM.FS")
g2 <- rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, mods=~ablat, measure="OR", model="UM.FS")
g3 <- rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bcg, measure="OR", model="CM.AL")
bz <- bcg; bz$tpos[3] <- 0; bz$cpos[3] <- 0          # one double-zero study (dropped from the fit by drop00)
g4 <- rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bz, measure="OR", model="UM.FS")
nw <- dat.nielweise2008
g5 <- rma.glmm(x1i=x1i, x2i=x2i, t1i=t1i, t2i=t2i, data=nw, measure="IRR", model="UM.FS")
cases <- list()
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
F <- "forest.rma"; RP <- "regplot.rma"; LB <- "labbe.rma"
add("forest.g1", F, g1)
add("forest.g1.pred", F, g1, addpred=TRUE, header=TRUE, atransf=exp)
add("forest.g1.weightsT", F, g1, showweights=TRUE)
add("forest.g2", F, g2)
add("forest.g2.pred", F, g2, addpred=TRUE, atransf=exp)
add("forest.g3", F, g3, atransf=exp)
add("forest.g4", F, g4)
add("forest.g5", F, g5, atransf=exp)
add("regplot.g2", RP, g2)
add("regplot.g2.pi", RP, g2, pi=TRUE, label="piout", xlim=c(0, 60))
add("regplot.g2.ci", RP, g2, psize="seinv", ci=TRUE)
add("regplot.g4", RP, rma.glmm(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bz, mods=~ablat, measure="OR", model="UM.FS"))
add("labbe.g1", LB, g1)
add("labbe.g1.all", LB, g1, ci=TRUE, pi=TRUE, grid=TRUE, legend=TRUE)
add("labbe.g1.flip", LB, g1, flip=TRUE, transf=exp)
add("labbe.g3", LB, g3, lim=c(-9, -1))
add("labbe.g4", LB, g4)
add("labbe.g5", LB, g5, ci=TRUE, legend=TRUE)
add("labbe.g5.flip", LB, g5, flip=TRUE, transf=exp, psize=1)
add("labbe.g2", LB, g2)
add("baujat.g1", "baujat.rma", g1)
add("radial.g5", "radial.rma", g5)
est <- function(g) list(beta=num(g$beta), tau2=num(g$tau2), k=g$k, k.f=g$k.f, k.all=g$k.all)
write_json(list(meta=list(R=R.version.string, metafor="5.3.4"), est=list(g1=est(g1), g2=est(g2), g3=est(g3), g4=est(g4), g5=est(g5)),
                cases=cases), "oracle-glmm-plots.json",
           auto_unbox=TRUE, digits=NA, na="string", pretty=FALSE, null="null")
cat("done", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "errors\n")
