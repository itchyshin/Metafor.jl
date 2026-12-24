# SPDX-License-Identifier: GPL-2.0-only
# R values for runtests_formula_in22.jl (metafor 5.3-4)
suppressMessages(library(metafor))
e <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
e$g <- rep(c("u", "v", "w"), length.out = nrow(e))
h <- function(v) paste(sprintf("%a", v), collapse = " ")
for (s in c("~ alloc %in% g", "~ ablat %in% g", "~ ablat + alloc %in% g")) {
  f <- suppressWarnings(rma(yi, vi, mods = as.formula(s), data = e, method = "DL"))
  cat(s, paste(rownames(f$beta), collapse = " "), h(f$beta), h(f$se), h(f$tau2), sep = "|"); cat("\n")
}
