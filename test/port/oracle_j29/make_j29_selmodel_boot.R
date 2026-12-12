# j29: plot(sel, ci="boot") draws its simulated deltas with R's RNG (set.seed -> rnorm -> .mvrnorm). Oracle for the port's
# plot_selmodel(): graphics trace of metafor 5.3-4 under set.seed(1234) (default, reps=20, a non-default level and seed argument).
# Run (from this folder): R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j29_selmodel_boot.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages({library(metafor); library(jsonlite)})
source("trace-lib.R")
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
uML <- rma.uni(yi, vi, data=dat, method="ML")
selH <- selmodel(uML, type="halfnorm")
selB <- selmodel(uML, type="beta")
E <- mk_env()
run <- function(sel, gseed, ...) {
  if (!is.null(gseed)) set.seed(gseed)
  r <- run_traced(E, "plot.rma.uni.selmodel", sel, ...)
  r$trace
}
out <- list(yi=as.numeric(dat$yi), vi=as.numeric(dat$vi))
out$halfnorm_reps20 <- run(selH, 1234, ci="boot", reps=20)           # global seed set before the call
out$halfnorm_seedarg <- run(selH, NULL, ci="boot", reps=50, seed=42)   # seed argument
out$beta_reps30 <- run(selB, 99, ci="boot", reps=30)                  # beta: delta of length 2
out$halfnorm_seq <- { set.seed(7); a <- run(selH, NULL, ci="boot", reps=10); b <- run(selH, NULL, ci="boot", reps=10); list(a, b) }  # the stream continues across calls
writeLines(toJSON(out, digits=NA, auto_unbox=TRUE, null="null"), "oracle-j29-selmodel-boot.json")
