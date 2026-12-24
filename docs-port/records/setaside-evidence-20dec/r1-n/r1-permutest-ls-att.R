# lane jl-n-perm (20 Dec 2026): rule R1 test for one row of the argument sweep, permutest.rma.ls::att (R call permutest(uLS3, iter=10, att=2) after set.seed(1234),
# uLS3 <- rma.uni(yi, vi, scale=~ ablat + yrc, data=dat) on dat.bcg, measure RR, yrc = year - 1966, as in make-jl-argsweep.R of the sweep).
# Seed 0 = the unchanged inputs (reproduces the stored R result). Seeds 1 to 20: every non-integer input of the R call (yi and vi; ablat and yrc hold integers) is
# multiplied by 1 + 1e-12 * u, u uniform on (-1, 1), set.seed(seed). The permutation seed is fixed (set.seed(1234) just before permutest, as in the sweep).
# Seed "d15" = yi and vi rounded to 15 significant digits, the inputs the port was given in the sweep (its data file holds 15 digits).
# Output: every numeric element of the result, per seed, with 17 significant digits.
suppressMessages({library(metafor); library(jsonlite)})
bcg <- dat.bcg
es0 <- escalc("RR", ai=bcg$tpos, bi=bcg$tneg, ci=bcg$cpos, di=bcg$cneg)
yi0 <- as.numeric(es0$yi); vi0 <- as.numeric(es0$vi); ablat <- as.numeric(bcg$ablat); yrc <- as.numeric(bcg$year) - 1966
nums <- function(a) { a <- unclass(a); a <- a[sapply(a, function(v) (is.numeric(v) || is.data.frame(v)) && length(v) > 0)]; lapply(a, function(v) as.numeric(as.matrix(v))) }
run <- function(seed) {
  yi <- yi0; vi <- vi0
  if (identical(seed, "d15")) { yi <- as.numeric(formatC(yi0, digits=15, format="g")); vi <- as.numeric(formatC(vi0, digits=15, format="g")) }
  else if (seed > 0) { set.seed(seed); yi <- yi0 * (1 + 1e-12 * runif(13, -1, 1)); vi <- vi0 * (1 + 1e-12 * runif(13, -1, 1)) }
  dat <- data.frame(yi=yi, vi=vi, ablat=ablat, yrc=yrc)
  uLS3 <- rma.uni(yi, vi, scale=~ ablat + yrc, data=dat)
  set.seed(1234)
  list(seed=seed, alpha=as.numeric(uLS3$alpha), se.alpha=as.numeric(uLS3$se.alpha), att=nums(permutest(uLS3, iter=10, att=2, progbar=FALSE)))
}
out <- lapply(0:20, run)
write(toJSON(list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor")), platform=R.version$platform, date=format(Sys.time(), "%Y-%m-%d")), runs=out, d15=run("d15")), auto_unbox=TRUE, digits=NA, null="null"), "r1-permutest-ls-att-R.json")
cat("done\n")
