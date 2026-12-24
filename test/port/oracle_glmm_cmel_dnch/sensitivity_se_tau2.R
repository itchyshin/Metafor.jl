# How far R's se.tau2 of a CM.EL fit moves when the point at which numDeriv's Hessian is taken moves by a relative
# 1e-10 to 1e-6 (R 4.6.0, metafor 5.3-4, arm64 macOS; dat.nielweise2007, control = list(dnchgcalc = "dnoncenhypergeom")).
# Output of the run of 2026-11-30:
#   R se.tau2 from the fit: 0.6412376112; recomputed at the reported estimates: 0.6401333830
#   relative shift of the point 1e-10: se.tau2 from 0.636690 to 0.643482 (spread 1.06 percent)
#   relative shift of the point 1e-09: se.tau2 from 0.638136 to 0.642247 (spread 0.64 percent)
#   relative shift of the point 1e-08: se.tau2 from 0.636639 to 0.642116 (spread 0.86 percent)
#   relative shift of the point 1e-07: se.tau2 from 0.636978 to 0.642377 (spread 0.84 percent)
#   relative shift of the point 1e-06: se.tau2 from 0.636886 to 0.643332 (spread 1.01 percent)
# The stored R value with BiasedUrn is 0.63779, with R's own density routine 0.64124; both lie inside this band.
# Run: ORACLE_LIB=$R_LIBS_5_3_4 Rscript sensitivity_se_tau2.R   (about 4 minutes)
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths())); suppressMessages(library(metafor))
nw07 <- dat.nielweise2007; nw07$bi <- nw07$n1i - nw07$ai; nw07$di <- nw07$n2i - nw07$ci
r <- rma.glmm(measure="OR", model="CM.EL", method="ML", ai=ai, bi=bi, ci=ci, di=di, data=nw07, control=list(dnchgcalc="dnoncenhypergeom"))
par <- c(r$beta[1], log(r$tau2))
f <- function(p) metafor:::.dnchg(p, ai=nw07$ai, bi=nw07$bi, ci=nw07$ci, di=nw07$di, X.fit=cbind(rep(1, nrow(nw07))), random=TRUE,
                                  verbose=FALSE, digits=c(est=4, fit=4, var=4), dnchgcalc="dnoncenhypergeom", dnchgprec=1e-10,
                                  intCtrl=list(lower=-Inf, upper=Inf, subdivisions=100L, rel.tol=.Machine$double.eps^0.25))
set <- function(p) { h <- numDeriv::hessian(f, p, method.args=list(r=16)); sqrt(chol2inv(chol(h))[2,2]) * exp(p[2]) }
cat(sprintf("R se.tau2 from the fit: %.10f; recomputed at the reported estimates: %.10f\n", r$se.tau2, set(par)))
set.seed(1)
for (e in c(1e-10, 1e-9, 1e-8, 1e-7, 1e-6)) { v <- sapply(1:8, function(i) set(par * (1 + e * runif(2, -1, 1)))); cat(sprintf("relative shift of the point %.0e: se.tau2 from %.6f to %.6f (spread %.2f percent)\n", e, min(v), max(v), 100 * (max(v) - min(v)) / mean(v))) }
