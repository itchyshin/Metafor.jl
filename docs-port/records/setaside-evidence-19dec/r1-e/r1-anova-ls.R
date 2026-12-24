# merge E (19 Dec 2026): rule R1 test for two rows of the argument sweep, anova.rma::att and anova.rma::Z (R calls anova(uLS, att=2) and anova(uLS, Z=c(0, 1)),
# uLS <- rma.uni(yi, vi, scale=~ ablat, data=dat) on dat.bcg, measure RR, as in make-jl-argsweep.R of the sweep).
# Seed 0 = the unchanged inputs (reproduces the stored R result). Seeds 1 to 20: every non-integer input of the R call (yi and vi; ablat holds integers) is
# multiplied by 1 + 1e-12 * u, u uniform on (-1, 1), set.seed(seed). Output: every numeric element of both results, per seed, with 17 significant digits.
suppressMessages({library(metafor); library(jsonlite)})
bcg <- dat.bcg
es0 <- escalc("RR", ai=bcg$tpos, bi=bcg$tneg, ci=bcg$cpos, di=bcg$cneg)
yi0 <- as.numeric(es0$yi); vi0 <- as.numeric(es0$vi); ablat <- as.numeric(bcg$ablat)
nums <- function(a) { a <- unclass(a); a <- a[sapply(a, function(v) is.numeric(v) && length(v) > 0)]; lapply(a, function(v) as.numeric(v)) }
run <- function(seed) {
  yi <- yi0; vi <- vi0
  if (seed > 0) { set.seed(seed); yi <- yi0 * (1 + 1e-12 * runif(13, -1, 1)); vi <- vi0 * (1 + 1e-12 * runif(13, -1, 1)) }
  dat <- data.frame(yi=yi, vi=vi, ablat=ablat)
  uLS <- rma.uni(yi, vi, scale=~ ablat, data=dat)
  list(seed=seed, alpha=as.numeric(uLS$alpha), se.alpha=as.numeric(uLS$se.alpha), att=nums(anova(uLS, att=2)), Z=nums(anova(uLS, Z=c(0, 1))))
}
out <- lapply(0:20, run)
write(toJSON(list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor")), platform=R.version$platform, date=format(Sys.time(), "%Y-%m-%d")), runs=out), auto_unbox=TRUE, digits=NA, null="null"), "r1-anova-ls-R.json")
cat("done\n")
