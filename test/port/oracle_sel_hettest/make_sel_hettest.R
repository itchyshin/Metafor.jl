# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_sel_hettest.jl: R 4.6.0 + metafor 5.3-4 on macOS arm64.
# Run in this directory:  Rscript make_sel_hettest.R
# The test of tau^2 = 0 inside selmodel() for models with a moderator: R refits with the unscaled moderator but with
# starting values on the rescaled scale; where that start has a non-finite likelihood, optim() stops and LRT.tau2 is NA.
# Data: ../oracle_sel_rorder/data-bcg.tsv (yi, vi, x as C99 hex). Output: lrt.tsv (type, LRT.tau2, LRTp.tau2, ll; hex or NA).
suppressMessages(library(metafor))
r <- read.table("../oracle_sel_rorder/data-bcg.tsv", sep = "\t", colClasses = "character")
d <- data.frame(yi = as.numeric(r[[1]]), vi = as.numeric(r[[2]]), x = as.numeric(r[[3]]))
hx <- function(v) ifelse(is.na(v), "NA", sprintf("%a", v))
m <- rma(yi, vi, mods = ~ x, data = d)
out <- character()
for (ty in c("beta", "halfnorm", "negexp", "logistic", "power", "negexppow")) {
   s <- suppressWarnings(selmodel(m, type = ty))
   out <- c(out, paste(ty, hx(s$LRT.tau2), hx(s$LRTp.tau2), hx(s$ll), sep = "\t"))
}
writeLines(out, "lrt.tsv")
writeLines(capture.output(sessionInfo()), "session.txt")
