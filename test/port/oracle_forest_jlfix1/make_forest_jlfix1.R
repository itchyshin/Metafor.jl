# Oracle for the forest()/addpoly() corrections: addpoly.predict.rma with t-based predict objects, preddist with a lone
# pi.lb / pi.ub, addpoly.default without an SE for the PI, last-bit shade colours and automatic cex (k = 35, 37),
# predtype, vector pch/psize/colout/colci/shade, numeric addpred, character and decreasing order (R metafor 5.3-4).
# Run from this folder:  ORACLE_LIB=$R_LIBS_5_3_4 Rscript make_forest_jlfix1.R
source("trace-lib.R"); E <- mk_env()
b <- dat.bcg; b$slab <- paste0("T", b$trial)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=b)
resD <- rma(yi, vi, data=dat, method="DL", slab=slab)
resK <- rma(yi, vi, data=dat, method="DL", test="knha", slab=slab)
resM <- rma(yi, vi, mods=~ablat, data=dat, method="DL", slab=slab)
h37 <- dat.hackshaw1998; h35 <- dat.hackshaw1998[1:35,]
res37 <- rma(yi, vi, data=h37, method="DL"); res35 <- rma(yi, vi, data=h35, method="DL")
xs <- seq(-2, 1, length.out=401); ys <- exp(-0.5*((xs+0.7)/0.35)^2) * (1+0.5*xs)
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
  # the colours of a shaded distribution are kept in full (the last-bit colours are the point of the case)
  cases[[name]] <<- r
}
keepcol <- function(name) {
  tr <- cases[[name]]$trace
  for (i in seq_along(tr)) if (tr[[i]]$fn == "rect" && length(tr[[i]]$args$col) > 1000) cases[[name]]$trace[[i]]$args$col <<- NULL
}
fo <- function(res, ...) do.call(E$forest.rma, c(list(res, addfit=FALSE, ylim=c(-3, res$k+5), rows=3:(res$k+2)), list(...)))
F <- "forest.rma"
shadecols <- list()
for (nm in c("res37", "res35")) {
  add(paste0("C.plain.", nm), F, get(nm))
  add(paste0("C.shade.", nm), F, get(nm), predstyle="shade")
  r <- run_traced(E, F, get(nm), predstyle="shade")
  rc <- Filter(function(t) t$fn == "rect" && length(t$args$col) > 1000, r$trace)
  shadecols[[nm]] <- unlist(rc[[1]]$args$col)
}
add("C.shade.res37.exp", F, res37, predstyle="shade", atransf=exp)
# addpoly.predict.rma with t-based predict objects (Knapp-Hartung, predtype t, level 90)
add("A.pred.knha.dist", function() { fo(resD); E$addpoly.predict.rma(predict(resK), rows=1, predstyle="dist") })
add("A.pred.knha.shade", function() { fo(resD); E$addpoly.predict.rma(predict(resK), rows=1, predstyle="shade") })
add("A.pred.t.dist", function() { fo(resD); E$addpoly.predict.rma(predict(resD, predtype="t"), rows=1, predstyle="dist") })
add("A.pred.l90.shade", function() { fo(resD); E$addpoly.predict.rma(predict(resD, level=90), rows=1, predstyle="shade") })
add("A.pred.l90.line", function() { fo(resD); E$addpoly.predict.rma(predict(resD, level=90), rows=1, predstyle="polygon") })
add("A.pred.knha.exp", function() { fo(resD, transf=exp); E$addpoly.predict.rma(predict(resK), rows=1, predstyle="dist") })
add("A.rma.t.dist", function() { fo(resD); E$addpoly.rma(resD, row=1, predstyle="dist", predtype="t") })
# addpoly.default: no SE of the PI
add("A.err.nose", function() { fo(resD); E$addpoly.default(0.2, sei=0.08, pi.lb=-0.1, pi.ub=0.5, rows=1, predstyle="shade") })
add("A.err.nose.dist", function() { fo(resD); E$addpoly.default(0.2, ci.lb=0, ci.ub=0.4, pi.lb=-0.1, pi.ub=0.5, rows=1, predstyle="dist") })
# preddist with a lone bound: forest.rma ignores it, addpoly.default keeps it
add("F.preddist.lone.lb", F, resD, predstyle="dist", preddist=list(xs, ys, pi.lb=-0.2))
add("F.preddist.lone.ub", F, resD, predstyle="shade", preddist=list(xs, ys, pi.ub=0.1))
add("A.preddist.lone.lb", function() { fo(resD); E$addpoly.default(-0.7, ci.lb=-1, ci.ub=-0.4, rows=1, predstyle="dist", preddist=list(xs, ys, pi.lb=-1.5)) })
add("A.preddist.lone.ub", function() { fo(resD); E$addpoly.default(-0.7, ci.lb=-1, ci.ub=-0.4, rows=1, predstyle="dist", preddist=list(xs, ys, pi.ub=0.1)) })
# predtype
add("F.predtype.t", F, resD, predstyle="polygon", predtype="t")
add("F.predtype.riley", F, resD, predstyle="line2", predtype="riley")
add("F.pitype.simple", F, resD, addpred=TRUE, pi.type="simple")
add("F.predtype.mods", F, resM, addpred=TRUE, predtype="t")
add("F.predtype.shade.t", F, resD, predstyle="shade", predtype="t")
# vectors of pch, psize, colout, colci, shade
n <- 13
add("F.vec.pch", F, resD, pch=rep(c(15,16,17,18), length.out=n))
add("F.vec.psize", F, resD, psize=seq(0.5, 1.5, length.out=n))
add("F.vec.colout", F, resD, colout=rep(c("red","blue","darkgreen"), length.out=n))
add("F.vec.colci", F, resD, colci=rep(c("red","blue","darkgreen"), length.out=n), colout="black")
add("F.vec.shade.lgl", F, resD, shade=rep(c(TRUE, FALSE, FALSE), length.out=n))
add("F.vec.shade.num", F, resD, shade=c(2, 5, 7))
add("F.vec.all.order", F, resD, order="obs", pch=rep(c(15,16,17,18), length.out=n), psize=seq(0.5, 1.5, length.out=n), colout=rep(c("red","blue","darkgreen"), length.out=n), shade=rep(c(TRUE, FALSE), length.out=n))
add("F.err.vec.pch", F, resD, pch=c(15, 16))
# order
add("F.order.rstandard", F, resD, order="rstandard")
add("F.order.abs.rstandard", F, resD, order="abs.rstandard")
add("F.order.abs.rs", F, resD, order="abs.rs")
add("F.order.resid.mods", F, resM, order="resid")
add("F.order.rstandard.mods", F, resM, order="rstandard")
add("F.order.fit.mods", F, resM, order="fit")
add("F.order.vec.dec", F, resD, order=dat$ablat, decreasing=TRUE)
add("F.order.vec.inc", F, resD, order=dat$ablat)
add("F.err.order.xyz", F, resD, order="xyz")
add("F.err.order.r", F, resD, order="r")
add("F.err.predstyle", F, resD, predstyle="xyz")
# numeric addpred
add("F.addpred.num", F, resD, addpred=2)
add("F.addpred.num.mods", F, resM, addpred=2)
add("F.addpred.zero", F, resD, addpred=0, predstyle="polygon")
# R's tanh in the molloy2014 oracle row that was dropped from the earlier oracle
dz <- escalc("ZCOR", ri=ri, ni=ni, data=dat.molloy2014)
f17 <- function(x) sprintf("%.17g", x)  # full precision as strings (the JSON writer keeps 15 digits)
tanh7 <- list(yi_all=f17(dz$yi), tanh_all=f17(tanh(dz$yi)))
write_json(list(meta=list(R=R.version.string, metafor="5.3.4"), cases=cases, shadecols=shadecols, tanh7=tanh7),
           "oracle-forest-jlfix1.json", auto_unbox=TRUE, digits=NA, na="string", pretty=FALSE, null="null")
cat("done", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "errors\n")
