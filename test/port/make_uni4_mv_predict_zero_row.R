# R 4.6.0, metafor 5.3-4: predict() of an rma.mv fit (test = "t") when a row of the model matrix is all zero (case 1271 of the
# multivariate campaign: ~ grp - 1 with the only study of level g2 omitted for an NA). Prints the values pasted in
# runtests_uni4_mv_predict_zero_row.jl as hexadecimal doubles.
suppressMessages(library(metafor)); options(na.action = "na.omit")
d <- data.frame(yi = c(-1.46875, NA, -1.65625, -0.890625), vi = c(0.02734375, 0.12890625, 0.15234375, 0.08203125),
                study = c("s01", "s01", "s02", "s03"), grp = c("g1", "g2", "g4", "g1"))
fit <- rma.mv(yi, vi, mods = ~ grp - 1, random = ~ 1 | study, data = d, method = "REML", test = "t", dfs = "residual")
p <- predict(fit)
for (n in c("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")) cat(n, ":", sprintf("%a", p[[n]]), "\n")
