# R 4.6.0, metafor 5.3-4. Values of runtests_vif_zero_var22.jl.
suppressMessages(library(metafor)); options(na.action = "na.omit")
yi <- rep(.5, 5); vi <- rep(.125, 5); x1 <- c(0, 1, 0, 0, 1); x2 <- rep(0, 5)
for (nm in c("named", "unnamed")) {
  mods <- if (nm == "named") cbind(x1 = x1, x2 = x2) else unname(cbind(x1, x2))
  r <- suppressWarnings(rma(yi, vi, mods = mods, method = "HS", test = "knha"))
  v <- vif(r)
  cat(nm, "vifs", sprintf("%a", v$vifs), "names", sprintf("'%s'", names(v$vifs)), "coefname", sprintf("'%s'", v$vif[[1]]$coefname), "\n")
}
# cov2cor of a matrix with a zero variance: the diagonal is 1
print(cov2cor(matrix(0, 1, 1)))
print(cov2cor(matrix(c(4, 1.5, 1.5, 0), 2)))
print(sprintf("%a", cov2cor(matrix(c(4, .3, .3, 9), 2))[1, 2]))
