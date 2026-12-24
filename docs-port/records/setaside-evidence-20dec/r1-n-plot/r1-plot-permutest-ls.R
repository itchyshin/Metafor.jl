# lane jl-n-perm (20 Dec 2026): rule R1 test for two rows of the argument sweep, plot.permutest.rma.uni::alpha and ::QS (R calls plot(pmL6, alpha=2) and plot(pmL6, QS=TRUE);
# pmL6 <- permutest(uLS6, exact=TRUE) after set.seed(1234); uLS6 <- rma.uni(yi[1:6], vi[1:6], scale=~ ablat, data=d6) on the first six rows of dat.bcg, measure RR, as in make-jl-argsweep.R of the sweep).
# Both plots draw density() and hist() of zval.alpha.perm[, 2] (360 values); these are the numbers that fail in the sweep.
# Seed 0 = the unchanged inputs. Seeds 1 to 20: yi and vi (all 13, as in the sweep's data) multiplied by 1 + 1e-12 * u, u uniform on (-1, 1), set.seed(seed).
# Seed "d15" = yi and vi rounded to 15 significant digits, the inputs the port was given in the sweep. Output: the permutation values with 17 significant digits.
suppressMessages({library(metafor); library(jsonlite)})
bcg <- dat.bcg
es0 <- escalc("RR", ai=bcg$tpos, bi=bcg$tneg, ci=bcg$cpos, di=bcg$cneg)
yi0 <- as.numeric(es0$yi); vi0 <- as.numeric(es0$vi); ablat <- as.numeric(bcg$ablat)
run <- function(seed) {
  yi <- yi0; vi <- vi0
  if (identical(seed, "d15")) { yi <- as.numeric(formatC(yi0, digits=15, format="g")); vi <- as.numeric(formatC(vi0, digits=15, format="g")) }
  else if (seed > 0) { set.seed(seed); yi <- yi0 * (1 + 1e-12 * runif(13, -1, 1)); vi <- vi0 * (1 + 1e-12 * runif(13, -1, 1)) }
  dat <- data.frame(yi=yi, vi=vi, ablat=ablat); d6 <- dat[1:6, ]
  uLS6 <- rma.uni(yi[1:6], vi[1:6], scale=~ ablat, data=d6)
  set.seed(1234)
  p <- permutest(uLS6, exact=TRUE, progbar=FALSE)
  list(seed=seed, alpha2=sprintf("%.17g", p$alpha.perm[, 2]), alpha1=sprintf("%.17g", p$alpha.perm[, 1]), QS=sprintf("%.17g", p$QS.perm), zval2=sprintf("%.17g", p$zval.alpha.perm[, 2]))
}
out <- lapply(0:20, run)
write(toJSON(list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor")), platform=R.version$platform, date=format(Sys.time(), "%Y-%m-%d")), runs=out, d15=run("d15")), auto_unbox=TRUE, null="null"), "r1-plot-permutest-ls-R.json")
cat("done\n")
