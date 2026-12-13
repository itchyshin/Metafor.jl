# R-noise protocol (owner, 12/13 Dec 2026) for the two failing print_fresh cases V_kon/print-ranef and V_kon_mods/print-ranef:
# relative 1e-12 U(-1,1) jitter on every non-integer input of the R call (yi, vi of dat.konstantopoulos2011; district, school, year are whole numbers),
# set.seed(seed), yi then vi (the jitter block of jl-setaside-R1-13dec/A-fits/A1-fits-jitter.R), seeds 1..20; seed 0 = no jitter, must reproduce the stored oracle lines.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 OPENBLAS_NUM_THREADS=1 Rscript jit-kon.R out.json
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80, digits = 7)
k <- dat.konstantopoulos2011
jit <- function(x) x * (1 + 1e-12 * runif(length(x), -1, 1))
out <- list()
for (seed in 0:20) {
  yi <- as.numeric(k$yi); vi <- as.numeric(k$vi)
  if (seed > 0) { set.seed(seed); yi <- jit(yi); vi <- jit(vi) }
  d <- data.frame(district = k$district, school = k$school, year = k$year, yi = yi, vi = vi)
  f1 <- rma.mv(yi, vi, random = ~ 1 | district/school, method = "REML", data = d)
  f2 <- rma.mv(yi, vi, random = ~ 1 | district/school, method = "REML", mods = ~ year, data = d)
  g <- function(f) { r <- ranef(f); list(lines = capture.output(print(r)), sigma2 = f$sigma2, num = lapply(r, function(z) as.matrix(z))) }
  out[[as.character(seed)]] <- list(V_kon = g(f1), V_kon_mods = g(f2))
}
write(toJSON(out, digits = NA, auto_unbox = TRUE, na = "string"), commandArgs(TRUE)[1])
