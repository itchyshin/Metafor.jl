# R 4.6.0, metafor 5.3-4: the names of predict() for FE, EE and CE fits (no pi.lb, pi.ub, cr.lb, cr.ub), and for REML (all of them).
library(metafor)
yi <- c(0.1, 0.4, -0.2, 0.3); vi <- c(0.04, 0.05, 0.03, 0.06)
for (m in c("FE", "EE", "CE", "REML")) print(c(m, is.null(predict(rma(yi, vi, method = m))$pi.lb)))
