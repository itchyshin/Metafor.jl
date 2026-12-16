# R 4.6.0, metafor 5.3-4, emmeans 2.0.3: what emmprep() hands to emmeans::qdrg() for rma.mh and rma.peto fits (bcg, 13 trials).
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages({library(metafor); library(emmeans)})
cap <- NULL; orig <- emmeans::qdrg
utils::assignInNamespace("qdrg", function(...) { cap <<- list(...); orig(...) }, ns = "emmeans")
for (m in c("rma.mh", "rma.peto")) {
  x <- if (m == "rma.mh") rma.mh(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "RR") else rma.peto(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
  g <- suppressWarnings(emmprep(x))
  cat("==", m, "\n")
  cat("rownames(x$beta): "); print(rownames(x$beta))
  cat("names(coef handed to qdrg): "); print(names(cap$coef))
  cat("coef: ", format(unname(cap$coef), digits = 15), " nrow(data): ", nrow(cap$data), "\n")
  cat("grid bhat: "); print(g@bhat); cat("grid summary (rows):\n"); print(summary(emmeans(g, ~1, type = "response")))
}
