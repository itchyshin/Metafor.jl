# R 4.6.0 / metafor 5.3-4: permutation values that plot.permutest.rma.uni passes to density() for a location-scale fit,
# once with the doubles R fitted (17 significant digits) and once with the same inputs rounded to 15 significant digits.
suppressMessages(library(metafor))
es0 <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
for (dg in c(17, 15)) {
  # 17: the doubles themselves (no text round trip: as.numeric() of a 17-digit string can be one ulp off, and one ulp moves these values by 3.5e-7)
  yi <- as.numeric(es0$yi[1:6]); vi <- as.numeric(es0$vi[1:6])
  if (dg == 15) { yi <- as.numeric(sprintf("%.15g", yi)); vi <- as.numeric(sprintf("%.15g", vi)) }
  d6 <- data.frame(yi=yi, vi=vi, ablat=dat.bcg$ablat[1:6])
  u <- rma.uni(yi, vi, scale=~ ablat, data=d6)
  pm <- permutest(u, exact=TRUE, progbar=FALSE)
  write(sprintf("%.17g", pm$zval.perm[,1]), sprintf("zval-perm-1-in%d.txt", dg))
  write(sprintf("%.17g", pm$zval.alpha.perm[,2]), sprintf("zval-alpha-perm-2-in%d.txt", dg))
  write(sprintf("%.17g", pm$QS.perm), sprintf("QS-perm-in%d.txt", dg))
}
