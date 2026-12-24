# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for the plot family: forest() / addpoly() with a predictive distribution, the 'tabfig'
# and 'fonts' arguments, weights and orderings, funnel() of trim-and-fill fits and with sample sizes read from the fit,
# labbe() for person-time measures and rma.mh / rma.peto fits, and llplot("GEN"). (gosh(), plot() of gosh / influence /
# profile results, plot(qqplot = TRUE) and qqnorm() are in make_jlgap3_plot2.R, which uses the harness that records
# qqnorm() and pairs().)
# Every graphics primitive that R's plot functions call is recorded (../oracle_forest_jlfix1/trace-lib.R).
# Data sets other than those of the earlier plot oracles where the package has them: dat.egger2001, dat.hart1999,
# dat.raudenbush1985, dat.mcdaniel1994, dat.bangertdrowns2004, dat.konstantopoulos2011 (no data rows are stored).
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlgap3_plot.R
source("../oracle_forest_jlfix1/trace-lib.R"); E <- mk_env()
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
  r$ret <- conv(if (is.data.frame(r$ret)) as.list(r$ret) else if (is.list(r$ret)) unclass(r$ret) else r$ret)
  r$trace <- lapply(r$trace, function(tc) { tc$args <- lapply(tc$args, thin); tc })
  for (i in seq_along(r$trace)) if (r$trace[[i]]$fn == "rect" && length(r$trace[[i]]$args$col) > 1000) r$trace[[i]]$args$col <- NULL
  cases[[name]] <<- r
}
est <- function(g) list(beta=num(g$beta), tau2=num(g$tau2), k=g$k)
ests <- list()

# ------------------------------------------------------------------ fits
rb <- dat.raudenbush1985; rb$slab <- paste(rb$author, rb$year)
rD  <- rma(yi, vi, data=rb, method="DL", slab=slab)
rK  <- rma(yi, vi, data=rb, method="DL", test="knha", slab=slab)
rM  <- rma(yi, vi, mods=~weeks, data=rb, method="DL", slab=slab)
eg <- dat.egger2001
eO  <- rma(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, method="DL", slab=study)
eMH <- rma.mh(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, slab=study)
eRR <- rma.mh(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, slab=study)
ePT <- rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, slab=study)
mc <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.mcdaniel1994[1:30,])
mZ  <- rma(yi, vi, data=mc, method="DL")
ests <- list(rD=est(rD), rM=est(rM), eO=est(eO), mZ=est(mZ))
F <- "forest.rma"
fo <- function(res, ...) do.call(E$forest.rma, c(list(res, addfit=FALSE, ylim=c(-4, res$k+3)), list(...)))

# ------------------------------------------------------------------ forest.rma: predictive distribution
add("F.dist", F, rD, predstyle="dist")
add("F.dist.exp", F, eO, predstyle="dist", transf=exp)
add("F.dist.exp.predlim", F, eO, predstyle="dist", transf=exp, predlim=c(0.1, 4))
add("F.dist.atransf.predlim", F, eO, predstyle="dist", atransf=exp, predlim=c(-2, 1.5))
add("F.dist.ztor", F, mZ, predstyle="dist", transf=transf.ztor, predlim=c(-0.3, 0.8))
add("F.shade.tanh", F, mZ, predstyle="shade", transf=tanh)
add("F.dist.tail", F, rD, predstyle="dist", predtail="<0")
add("F.dist.knha", F, rK, predstyle="dist", predlim=c(-0.6, 0.8))
xs <- seq(-1, 1, length.out=301); ys <- dnorm(xs, 0.1, 0.2) + 0.5*dnorm(xs, -0.3, 0.1)
add("F.preddist.list", F, rD, predstyle="dist", preddist=list(xs, ys))
add("F.preddist.list.pi", F, rD, predstyle="shade", preddist=list(xs, ys, pi.lb=-0.5, pi.ub=0.6, level=90))
draws <- qnorm(ppoints(400), 0.08, 0.19)
add("F.preddist.draws", F, rD, predstyle="dist", preddist=draws)
add("F.preddist.draws.exp", F, eO, predstyle="dist", preddist=qnorm(ppoints(300), -0.2, 0.5), transf=exp)
# ------------------------------------------------------------------ forest.rma: weights, orderings, shade, tabfig, fonts
add("F.weights", F, rD, showweights=TRUE)
add("F.weights.diag", F, rM, showweights="diagonal", order="prec")
add("F.weights.mh", F, eMH, showweights=TRUE, order="obs")
add("F.weights.rowsum.err", F, rD, showweights="rowsum")
add("F.weights.num.err", F, rD, showweights=2)
add("F.order.absresid", F, rM, order="abs.resid", shade=c(1, 4, 9))
add("F.order.vi", F, rD, order="vi", shade="zebra2")
add("F.order.rev", F, eO, order="rev", shade="all")
add("F.tabfig1", F, rD, tabfig=1)
add("F.tabfig2", F, rM, tabfig=2, showweights=TRUE)
add("F.tabfig3", F, eO, tabfig=3, atransf=exp, addpred=TRUE)
add("F.fonts", F, rD, fonts=c("sans", "mono"))
add("F.fonts.named", F, rD, fonts=c(serif=2, mono=1, sans=3), ilab=cbind(rb$weeks), ilab.xpos=-1.2)
add("F.plogis.err", F, rD, predstyle="dist", transf=function(x) x^3)
# ------------------------------------------------------------------ forest.default and forest.cumul.rma with tabfig
add("FD.tabfig1", "forest.default", rb$yi, rb$vi, tabfig=1)
add("FD.tabfig3.w", "forest.default", rb$yi, rb$vi, tabfig=3, showweights=TRUE, slab=rb$slab)
add("FC.tabfig2", function() E$forest.cumul.rma(cumul(rD), tabfig=2))
# ------------------------------------------------------------------ addpoly with a predictive distribution
pse <- function(lo, hi, se) { attr(lo, "se") <- se; list(lo, hi) }   # predict() stores the SE of the PI as an attribute of pi.lb
add("A.def.dist", function() { fo(rD); b <- pse(-0.3, 0.5, 0.2); E$addpoly.default(0.1, sei=0.05, pi.lb=b[[1]], pi.ub=b[[2]], rows=-1, predstyle="dist", mlab="Custom") })
add("A.def.nose.err", function() { fo(rD); E$addpoly.default(0.1, sei=0.05, pi.lb=-0.3, pi.ub=0.5, rows=-1, predstyle="dist") })
add("A.def.shade.exp", function() { fo(eO, transf=exp); p <- predict(eO); E$addpoly.default(p$pred, sei=p$se, pi.lb=p$pi.lb, pi.ub=p$pi.ub, rows=-1, predstyle="shade") })
add("A.def.preddist", function() { fo(rD); E$addpoly.default(0.05, ci.lb=-0.1, ci.ub=0.2, rows=-1, predstyle="dist", preddist=list(xs, ys)) })
add("A.def.preddist.draws", function() { fo(rD); E$addpoly.default(0.05, ci.lb=-0.1, ci.ub=0.2, rows=-1, predstyle="shade", preddist=draws) })
add("A.rma.dist", function() { fo(rD); E$addpoly.rma(rD, row=-1, predstyle="dist") })
add("A.rma.shade.tanh", function() { fo(mZ, transf=tanh); E$addpoly.rma(mZ, row=-1, predstyle="shade") })
add("A.rma.dist.ztor.predlim", function() { fo(mZ, transf=transf.ztor); E$addpoly.rma(mZ, row=-1, predstyle="dist", predlim=c(-0.2, 0.7)) })
add("A.pred.dist", function() { fo(rD); E$addpoly.predict.rma(predict(rD), rows=-1, predstyle="dist") })
add("A.pred.shade.exp", function() { fo(eO, atransf=exp); E$addpoly.predict.rma(predict(eO), rows=-1, predstyle="shade") })
add("A.pred.dist.knha", function() { fo(rD); E$addpoly.predict.rma(predict(rK, level=90), rows=-1, predstyle="dist") })
add("A.fd.dist", function() { E$forest.default(rb$yi, rb$vi, ylim=c(-4, 22)); E$addpoly.rma(rD, row=-1, predstyle="dist") })
add("A.fd.shade", function() { E$forest.default(rb$yi, rb$vi, ylim=c(-4, 22)); b <- pse(-0.3, 0.5, 0.2); E$addpoly.default(0.1, sei=0.05, pi.lb=b[[1]], pi.ub=b[[2]], rows=-1, predstyle="shade") })
add("A.tabfig", function() { fo(rD, tabfig=1); E$addpoly.rma(rD, row=-1, addpred=TRUE) })
# ------------------------------------------------------------------ funnel
FN <- "funnel.rma"
tf <- trimfill(eO); tfR <- trimfill(rD, estimator="R0"); tfL <- trimfill(rD, side="left")
ests$tf <- c(est(tf), list(k0=tf$k0)); ests$tfR <- c(est(tfR), list(k0=tfR$k0)); ests$tfL <- c(est(tfL), list(k0=tfL$k0))
add("FU.tf", FN, tf)
add("FU.tf.legend", FN, tf, legend=TRUE)
add("FU.tf.opts", FN, tf, pch=17, pch.fill=2, col=c("blue", "red"), bg=c("blue", "white"), legend="topleft", level=c(90, 95), shade=c("white", "gray70"))
add("FU.tfL", FN, tfL, yaxis="vinv", legend=TRUE)
add("FU.tfR", FN, tfR, yaxis="seinv")
add("FU.legend", FN, rD, legend=TRUE, label="out")
add("FU.legend.mods", FN, rM, legend=list(x="topright", cex=0.8), level=c(90, 95, 99), shade=c("white", "gray55", "gray75"))
add("FU.ni.or", FN, eO, yaxis="ni")
add("FU.sqrtninv.mh", FN, eMH, yaxis="sqrtninv", legend=TRUE)
add("FU.lni.zcor", FN, mZ, yaxis="lni", atransf=transf.ztor)
# ------------------------------------------------------------------ labbe
ht <- dat.hart1999
hIRR <- rma(measure="IRR", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=ht, method="DL")
hIRD <- rma(measure="IRD", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=ht, method="DL")
hIRSD <- rma(measure="IRSD", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=ht, method="DL")
hMH <- rma.mh(measure="IRR", x1i=x1i, t1i=t1i, x2i=x2i, t2i=t2i, data=ht)
ests$hIRR <- est(hIRR); ests$hIRD <- est(hIRD); ests$hIRSD <- est(hIRSD)
LB <- "labbe.rma"
add("L.irr", LB, hIRR, ci=TRUE, pi=TRUE, legend=TRUE)
add("L.ird", LB, hIRD, pi=TRUE, grid=TRUE)
add("L.irsd", LB, hIRSD, ci=TRUE, flip=TRUE)
add("L.irr.exp", LB, hIRR, transf=exp, psize=1.2, lty=c("solid", "dotted"))
add("L.mh.irr", LB, hMH, ci=TRUE)
add("L.mh.irr.pi", LB, hMH, pi=TRUE)
add("L.mh.or.ci", LB, eMH, ci=TRUE, legend=TRUE)
add("L.mh.rr.pi", LB, eRR, pi=TRUE)
add("L.peto", LB, ePT)
add("L.peto.pi", LB, ePT, pi=TRUE)
add("L.or.all", LB, eO, ci=TRUE, pi=TRUE, grid=TRUE, legend=TRUE, add=0.5, to="all")
# labbe() of a conditional model with exact likelihood (R's own density routine, no BiasedUrn)
nw7 <- dat.nielweise2007
gC <- rma.glmm(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=nw7, model="CM.EL", control=list(dnchgcalc="dnoncenhypergeom"))
ests$gC <- est(gC)
add("L.glmm.cmel", LB, gC)
add("L.glmm.cmel.opts", LB, gC, legend=TRUE, grid=TRUE, flip=TRUE, transf=exp)
# (ci = TRUE / pi = TRUE are left out for this fit: the regions use the standard error, which R's CM.EL fit does not
# reproduce itself beyond about 1 percent, see POSSIBLE-R-ISSUES.md)
# funnel() with one symbol and colour per study, own background and lines, labels and a legend
add("FU.vec", FN, rD, pch=rep(c(15, 17, 19), length.out=19), col=rep(c("red", "blue"), length.out=19), bg="white", back="white", hlines="gray80", label=3, legend=TRUE)
add("FU.vec.mods", FN, rM, pch=rep(c(21, 22), length.out=19), bg=rep(c("red", "blue", "green"), length.out=19), yaxis="vi", legend=TRUE)
# ------------------------------------------------------------------ llplot("GEN")
add("LL.gen", "llplot", measure="GEN", yi=rb$yi, vi=rb$vi)
add("LL.gen.opts", "llplot", measure="GEN", yi=rb$yi, vi=rb$vi, xvals=200, scale=FALSE, xlim=c(-1, 1), refline=0.1, lwd=2, col="blue")
# llplot() with the columns taken from 'data' and one line type / colour / width per study
rb$lt <- rep(c("solid", "dashed"), length.out=19); rb$cl <- rep(c("black", "red", "blue"), length.out=19)
add("LL.gen.data", function() E$llplot(measure="GEN", yi=yi, vi=vi, data=rb, lty=lt, col=cl, xvals=150))
add("LL.gen.sei", function() E$llplot(measure="GEN", yi=yi, sei=sqrt(vi), data=rb, lwd=seq(1, 3, length.out=19), xvals=120))
# R 5.3-4 stops here with "object 'id0' not found" (llplot.r subsets id0 / id00, which exist only for measure "OR");
# kept as a record, the Julia function draws the subset (POSSIBLE-R-ISSUES.md)
add("LL.gen.subset.Rerror", function() E$llplot(measure="GEN", yi=yi, vi=vi, data=rb, subset=1:10))
write_json(list(meta=list(R=R.version.string, metafor="5.3.4"), est=ests, cases=cases),
           "oracle-jlgap3-plot.json", auto_unbox=TRUE, digits=NA, na="string", pretty=FALSE, null="null")
cat("done", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "errors\n")
