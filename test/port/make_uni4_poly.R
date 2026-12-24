# R 4.6.0, metafor 5.3-4: the poly(x1, 2) columns of the model matrix as hexadecimal doubles (pasted in runtests_uni4_poly.jl).
library(metafor)
yi <- c(0x1.08p+0, -0x1.7cp+0, -0x1p-1); vi <- c(0x1.27p-2, 0x1.2cp-3, 0x1.5cp-3); x1 <- c(0x1.f61p+9, 0x1.e42p+9, 0x1.031p+10)
r <- rma(yi, vi, mods = ~ poly(x1, 2), method = "FE")
print(sprintf("%a", as.vector(model.matrix(r)[, 2:3])))
