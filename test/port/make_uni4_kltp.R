# R 4.6.0, metafor 5.3-4: fixed tau2 with fewer studies than coefficients (k = 2, p = 3).
# Rscript make_uni4_kltp.R   (prints the values pasted into runtests_uni4_kltp.jl)
library(metafor); options(na.action = "na.omit")
yi <- c(-0x1.4p-4, 0x1.04p+0); vi <- c(0x1.4ep-3, 0x1.18p-4)
x1 <- c(1, 0); x2 <- c(0x1.eb6p+9, 0x1.cedp+9)
w <- character()
fit <- withCallingHandlers(rma(yi, vi, mods = cbind(x1, x2), method = "HS", test = "z", tau2 = 0.5),
  warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
cat("warnings:", w, sep = "\n  "); cat("\n")
for (n in c("beta", "se", "tau2", "se.tau2", "QM", "k", "p")) cat(n, ":", sprintf("%a", as.numeric(fit[[n]])), "\n")
