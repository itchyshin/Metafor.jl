# SPDX-License-Identifier: GPL-2.0-only
# Lane jl-p100-a (J2): rule R1 test for the row "delta (in the base call)" of the argument sweep of confint.rma.uni.selmodel.
# R call as in make-jl-argsweep.R: sel <- selmodel(rma.uni(yi, vi, method="ML"), type="beta") on dat.bcg (measure RR); confint(sel, delta=1).
# Seed 0 = unchanged inputs; seeds 1 to 20: yi and vi multiplied by 1 + 1e-12 u, u uniform on (-1, 1), set.seed(seed).
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript r1-confint-delta.R
suppressMessages({library(metafor); library(jsonlite)})
es0 <- escalc("RR", ai=dat.bcg$tpos, bi=dat.bcg$tneg, ci=dat.bcg$cpos, di=dat.bcg$cneg)
yi0 <- as.numeric(es0$yi); vi0 <- as.numeric(es0$vi)
run <- function(seed) {
  yi <- yi0; vi <- vi0
  if (seed > 0) { set.seed(seed); yi <- yi0 * (1 + 1e-12 * runif(13, -1, 1)); vi <- vi0 * (1 + 1e-12 * runif(13, -1, 1)) }
  uML <- rma.uni(yi, vi, method="ML")
  sel <- suppressWarnings(selmodel(uML, type="beta"))
  ci <- suppressWarnings(confint(sel, delta=1))
  list(seed=seed, dim=dim(ci$random), random=as.numeric(ci$random))
}
out <- lapply(0:20, run)
writeLines(toJSON(list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor")), platform=R.version$platform), runs=out), auto_unbox=TRUE, digits=NA, na="string"), "r1-confint-delta-R.json")
cat("done\n")
