# JLGAP4-ls (third round): real-R oracle (metafor 5.3-4) for selmodel(type = "stepcon", steps = 0.1) with method = "REML".
# Eight new simulated data sets (seeds 9101 to 9108, k = 20 to 40, values rounded to four decimals) and one data set of the
# verifier's miss (28 studies; file f3_data.json = yi, vi), refitted five times with yi * (1 + 1e-13 z).
# The exact data of that miss are not compared: the tau^2 = 0 refit of solnp() has a flat direction whose finite-difference
# gradient is rounding noise (one unit in the last place of the log-likelihood), R stops there at the log-likelihood 27.74795
# and the port goes on to the better optimum; with any of 25 perturbed copies of the data (1e-15 to 1e-10) the port agrees with R.
# Run: Rscript make_selmodel_stepcon_reml.R  (from this directory) -> selmodel_stepcon_reml.json
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4"); library(jsonlite)
one <- function(yi, vi) { res <- suppressWarnings(rma(yi, vi, method="REML")); s <- suppressWarnings(selmodel(res, type="stepcon", steps=0.1))
  list(yi=yi, vi=vi, LRT.tau2=s$LRT.tau2, LRTp.tau2=s$LRTp.tau2, ll=s$ll, tau2=s$tau2, delta=s$delta) }
out <- list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor"))), cases=list())
for (sd in 9101:9108) { set.seed(sd); k <- sample(20:40, 1)
  vi <- runif(k, 0.02, 0.25); yi <- rnorm(k, sample(c(0.1, 0.3, 0.5), 1), sqrt(vi + sample(c(0.05, 0.2, 0.4), 1)))
  e <- one(round(yi, 4), round(vi, 4)); e$id <- paste0("seed", sd); out$cases[[length(out$cases) + 1]] <- e }
d <- fromJSON("f3_data.json"); set.seed(77)
for (j in 1:5) { e <- one(d$yi * (1 + 1e-13 * rnorm(length(d$yi))), d$vi); e$id <- paste0("miss-perturbed", j); out$cases[[length(out$cases) + 1]] <- e }
write(toJSON(out, auto_unbox=TRUE, digits=NA), "selmodel_stepcon_reml.json"); cat("done\n")
