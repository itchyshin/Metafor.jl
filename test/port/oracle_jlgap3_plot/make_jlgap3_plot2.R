# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4), second part: gosh() with random subsets, plot.gosh.rma() (pairs layout for a model
# with a moderator), plot.infl.rma.uni(slab.style = 3), plot.profile.rma() with two components, plot.rma.uni() /
# plot.rma.mh() / plot.rma.peto() with qqplot = TRUE, and qqnorm() with the simulated envelope and for rma.mh / rma.peto.
# The harness (it records qqnorm() and pairs() too) is read from ../oracle_overnight/make_plot_rma_gosh_qq.R.
# Data: dat.raudenbush1985, dat.egger2001, dat.konstantopoulos2011 (no data rows are stored).
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlgap3_plot2.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
src <- readLines("../oracle_overnight/make_plot_rma_gosh_qq.R")
i1 <- grep("^num <- function", src)[1]; i2 <- grep("^# -+ data \\(simulated\\)", src)[1] - 1
eval(parse(text=src[i1:i2]))                     # num, conv, FORM, mk_env, E, cases, add

rb <- dat.raudenbush1985; rb$slab <- paste(rb$author, rb$year)
rD  <- rma(yi, vi, data=rb, method="DL", slab=slab)
rM  <- rma(yi, vi, mods=~weeks, data=rb, method="DL", slab=slab)
eg <- dat.egger2001
eO  <- rma(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, method="DL", slab=study)
eMH <- rma.mh(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, slab=study)
ePT <- rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, slab=study)

gdesc <- function(g) list(res=conv(as.list(g$res)), incl=conv(unname(as.matrix(g$incl)) * 1), nrow=nrow(g$incl), fit=conv(g$fit))
G <- list()
G[["rand.rD"]]  <- gdesc(gosh(rD, subsets=250, progbar=FALSE, seed=2718))
G[["rand.rM"]]  <- gdesc(gosh(rM, subsets=150, progbar=FALSE, seed=31))
G[["rand.eMH"]] <- gdesc(gosh(eMH, subsets=120, progbar=FALSE, seed=5))
G[["rand.ePT"]] <- gdesc(gosh(ePT, subsets=100, progbar=FALSE, seed=6))
G[["rand.par"]] <- gdesc(gosh(rD, subsets=60, progbar=FALSE, seed=9, parallel="multicore", ncpus=2))

r9 <- rma(yi, vi, mods=~weeks, data=rb[1:9,], method="DL"); g9 <- gosh(r9, progbar=FALSE)
r9i <- rma(yi, vi, data=rb[1:9,], method="DL"); g9i <- gosh(r9i, progbar=FALSE)
add("PG.pairs", "plot.gosh.rma", g9)
add("PG.pairs.out", "plot.gosh.rma", g9, het="tau2", out=3, breaks=20)
add("PG.int", "plot.gosh.rma", g9i, out=7, het="H2")
inf <- influence(rD)
add("PI.slab3", "plot.infl.rma.uni", inf, slab.style=3)
add("PI.slab3.min7", "plot.infl.rma.uni", inf, slab.style=3, minlength=7, plotinf=c(1, 4), plotdfbs=TRUE)
kd <- dat.konstantopoulos2011[1:40,]
mv <- rma.mv(yi, vi, random=~1|district/school, data=kd, sigma2=c(NA, NA))
pf <- profile(mv, progbar=FALSE, steps=4, plot=FALSE)
pfout <- function(p) c(list(comps=p$comps), if (p$comps > 1) list(parts=lapply(seq_len(p$comps), function(j) pfout(p[[j]]))) else
  conv(unclass(p)[sapply(unclass(p), function(z) is.numeric(z) || is.character(z) || is.logical(z) || is.expression(z) || is.call(z))]))
PF <- pfout(pf); PF$method <- pf$method
add("PP.multi", "plot.profile.rma", pf)
add("PP.multi.opts", "plot.profile.rma", pf, cline=TRUE, pch=17, ylab="logLik", refline=FALSE)
add("PR.qq", "plot.rma.uni", rD, qqplot=TRUE, seed=101)
add("PR.qq.mods", "plot.rma.uni", rM, qqplot=TRUE, seed=102)
add("PR.qq.mh", "plot.rma.mh", eMH, qqplot=TRUE)
add("PR.qq.peto", "plot.rma.peto", ePT, qqplot=TRUE)
add("Q.env", "qqnorm.rma.uni", rD, seed=77)
add("Q.env.mods", "qqnorm.rma.uni", rM, seed=78, type="rstudent", label="out", bonferroni=TRUE)
add("Q.env.raw", "qqnorm.rma.uni", eO, seed=79, smooth=FALSE, reps=150, level=90)
add("Q.mh.rstudent", "qqnorm.rma.mh", eMH, type="rstudent", label=3)
add("Q.peto.rstudent", "qqnorm.rma.peto", ePT, type="rstudent")
for (nm in c("PR.qq", "PR.qq.mods", "PR.qq.mh", "PR.qq.peto")) {   # the first three panels are covered elsewhere
  tr <- cases[[nm]]$trace; fns <- sapply(tr, function(t) t$fn)
  cases[[nm]]$fns <- fns
  cases[[nm]]$trace <- tr[max(which(fns == "qqnorm")):length(tr)]
}
writeLines(toJSON(list(meta=list(metafor="5.3.4", R=R.version.string), gosh=G, profile=PF, cases=cases),
                  digits=NA, auto_unbox=TRUE, null="null"), "oracle-jlgap3-plot2.json")
cat("wrote", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "errors\n")
