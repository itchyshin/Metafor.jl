# J3: does the port compute what it says? R's own .dnchg (random = TRUE) and numDeriv::hessian, evaluated at a FIXED point, under
# (i) R's recipe (integrate rel.tol = eps^(1/4), subdivisions 100; r = 6, 8) and (ii) the port's documented recipe (rel.tol 1e-9,
# subdivisions 200; r = 4). Points: R's default end point (r-endpoints.R) and the port's end point (port-cmel.tsv, 5fedd0e0).
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
nd <- dat.nielweise2007; ai <- nd$ai; bi <- nd$n1i - nd$ai; ci <- nd$ci; di <- nd$n2i - nd$ci
keep <- !(ai == 0 & ci == 0); ai <- ai[keep]; bi <- bi[keep]; ci <- ci[keep]; di <- di[keep]   # drop00 = TRUE
X <- matrix(1, length(ai), 1)
pts <- list(R_default_end = c(-0x1.5a6894ca57e55p+0, -0x1.76d9293a78072p-2),
            port_end = c(-0x1.5a6894ca45448p+0, log(0x1.630d17c36746fp-1)))
rec <- list(R_recipe_r6 = list(int = list(lower = -Inf, upper = Inf, rel.tol = .Machine$double.eps^0.25, subdivisions = 100L), r = 6),
            R_recipe_r8 = list(int = list(lower = -Inf, upper = Inf, rel.tol = .Machine$double.eps^0.25, subdivisions = 100L), r = 8),
            port_recipe_r4 = list(int = list(lower = -Inf, upper = Inf, rel.tol = 1e-9, subdivisions = 200L), r = 4),
            tight_r6 = list(int = list(lower = -Inf, upper = Inf, rel.tol = 1e-12, subdivisions = 1000L), r = 6))
f <- function(par, int) metafor:::.dnchg(par, ai = ai, bi = bi, ci = ci, di = di, X.fit = X, random = TRUE, verbose = FALSE,
                                         digits = c(est = 4, fit = 4, var = 4), dnchgcalc = "dFNCHypergeo", dnchgprec = 1e-10, intCtrl = int)
for (p in names(pts)) for (r in names(rec)) {
  H <- numDeriv::hessian(f, x = pts[[p]], method.args = list(r = rec[[r]]$r), int = rec[[r]]$int)
  V <- chol2inv(chol(H)); se <- sqrt(V[1, 1]); tau2 <- exp(pts[[p]][2]); se.tau2 <- sqrt(V[2, 2]) * tau2
  ub <- exp(pts[[p]][2] + qnorm(0.975) * sqrt(V[2, 2]))
  cat(sprintf("%-14s %-15s se %.12g  vb %.12g  se.tau2 %.10g  ci.ub.tau2 %.10g\n", p, r, se, V[1, 1], se.tau2, ub))
}
# Every Hessian-derived element of the record at R's default end point, R's own code, tight integrate() (rel.tol 1e-12, 1000), r = 6 and r = 8,
# written for the comparison with the port (kind B). beta and tau2 are R's default end point; the formulas are rma.glmm's.
P <- pts$R_default_end; crit <- qnorm(0.975); res <- list()
for (r in c(6, 8)) {
  H <- numDeriv::hessian(f, x = P, method.args = list(r = r), int = rec$tight_r6$int); V <- chol2inv(chol(H))
  b <- P[1]; se <- sqrt(V[1, 1]); z <- b / se
  res[[paste0("tight_r", r)]] <- c(beta = b, se = se, zval = z, pval = 2 * pnorm(abs(z), lower.tail = FALSE), ci.lb = b - crit * se, ci.ub = b + crit * se,
    vb = V[1, 1], tau2 = exp(P[2]), se.tau2 = sqrt(V[2, 2]) * exp(P[2]), ci.lb.tau2 = exp(P[2] - crit * sqrt(V[2, 2])), ci.ub.tau2 = exp(P[2] + crit * sqrt(V[2, 2])),
    QM = z^2, QMp = pchisq(z^2, df = 1, lower.tail = FALSE))
}
write.csv(data.frame(element = names(res[[1]]), tight_r6 = sprintf("%.17g", res[[1]]), tight_r8 = sprintf("%.17g", res[[2]])), "r-niel-tight-at-R-endpoint.csv", row.names = FALSE)
