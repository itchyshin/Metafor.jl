# Rule R7 evidence (qqnorm.labelout: label = "out" without a seed). Live R 5.3-4.
# The case: qqnorm.rma.uni(uD, envelope = FALSE, label = "out") on the bcg RR fit (DL), as in make-jl-plots.R; label = "out" switches the envelope on.
# 100 unseeded runs (each run draws from R's own stream, which R seeded from the clock; set.seed(NULL) before each run), the y values of the envelope polygon (26 values);
# and 3 seeded runs (seed = s) for the check that the port equals R when both are seeded.
suppressMessages({library(metafor); library(metadat)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
source("trace-lib.R")   # the plot recorder of the plot comparison (records every graphics call with its arguments); E <- mk_env()
b <- dat.bcg; e <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = b); bd <- data.frame(yi = as.numeric(e$yi), vi = as.numeric(e$vi), slab = paste0("T", b$trial))
uD <- rma(yi, vi, data = bd, method = "DL", slab = slab, measure = "RR")
getpoly <- function(...) { r <- run_traced(E, "qqnorm.rma.uni", uD, ...); p <- Filter(function(z) z$fn == "polygon", r$trace)[[1]]; as.numeric(unlist(p$args$y)) }
rows <- list()
for (i in 1:100) { set.seed(NULL); y <- getpoly(envelope = FALSE, label = "out"); rows[[length(rows) + 1]] <- data.frame(mode = "unseeded", run = i, idx = seq_along(y), y = sprintf("%.17g", y)) }
for (s in c(1234, 7, 99)) { y <- getpoly(envelope = FALSE, label = "out", seed = s); rows[[length(rows) + 1]] <- data.frame(mode = paste0("seed", s), run = 1, idx = seq_along(y), y = sprintf("%.17g", y)) }
write.table(do.call(rbind, rows), "R-labelout.tsv", sep = "\t", quote = FALSE, row.names = FALSE); cat("done\n")
