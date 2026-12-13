# (cmel2: repaired copy of ../cmel/cmel-wld.R, which stopped at its first numDeriv call because the extra arguments of hessian() were not kept; the repair keeps them in `dots`)
# R2 evidence (lane jl-glmm-14dec): is R's rma.glmm(model = "CM.EL") QE.Wld (default hessianCtrl, r = 16, BiasedUrn precision 1e-10) a numerically wrong number?
# Method: capture the three numDeriv::hessian() calls rma.glmm() makes (FE, saturated, ML) with their point x, function and result; recompute the saturated-model Wald statistic
#   (a) from R's own Hessian (must reproduce fit$QE.Wld),
#   (b) from numDeriv::hessian of the same function with r = 4, 6, 8, 10, 12,
#   (c) from the exact Hessian X' diag(Var_i) X at the same x, with Var_i the variance of ai under Fisher's noncentral hypergeometric law, summed exactly (log-sum-exp).
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages({library(metafor); library(jsonlite)})
dat <- dat.bcg
cap <- list(); orig <- numDeriv::hessian
wrap <- function(func, x, method = "Richardson", method.args = list(), ...) {
  H <- orig(func, x, method = method, method.args = method.args, ...)
  cap[[length(cap) + 1]] <<- list(x = x, H = H, margs = method.args, func = func, dots = list(...)); H }
assignInNamespace("hessian", wrap, "numDeriv")
fit <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat, model = "CM.EL")
assignInNamespace("hessian", orig, "numDeriv")
cat("calls captured:", length(cap), " dims:", sapply(cap, function(z) length(z$x)), "\n")
cat(sprintf("fit$QE.Wld %.10f  fit$se %.10g\n", fit$QE.Wld, fit$se))
k <- nrow(dat); p <- 1
# study-wise exact variance of ai
varai <- function(i, mu) { ai <- dat$tpos[i]; m1 <- ai + dat$tneg[i]; m2 <- dat$cpos[i] + dat$cneg[i]; n <- ai + dat$cpos[i]
  xs <- max(0, n - m2):min(n, m1); lw <- lchoose(m1, xs) + lchoose(m2, n - xs) + xs * mu; w <- exp(lw - max(lw)); w <- w / sum(w); sum(w * xs^2) - sum(w * xs)^2 }
wld <- function(H, b) { # port's / metafor's block formula; H over [intercept, study columns..., dummy]
  is0 <- apply(H, 2, function(h) all(h == 0)); b2 <- b[!is0]; H2 <- H[!is0, !is0, drop = FALSE]
  A <- H2[1:p, 1:p, drop = FALSE]; B <- H2[1:p, -(1:p), drop = FALSE]; C <- H2[-(1:p), 1:p, drop = FALSE]; D <- H2[-(1:p), -(1:p), drop = FALSE]
  Iv <- D - C %*% solve(A) %*% B; bb <- b2[-(1:p)]; as.numeric(t(bb) %*% Iv %*% bb) }
z <- cap[[2]]; x <- z$x; np <- length(x)
cat("saturated call: length x", np, " margs r =", z$margs$r, "\n")
res <- list(fit_QE.Wld = fit$QE.Wld, n_calls = length(cap), x_sat = x)
res$wld_R_hessian <- wld(z$H, x)
for (r in c(4, 6, 8, 10, 12, 16)) { H <- do.call(numDeriv::hessian, c(list(z$func, x, method.args = list(r = r)), z$dots)); res[[paste0("wld_r", r)]] <- wld(H, x) }
# exact Hessian: columns of the design are [intercept, study dummies (collinear one dropped)], x[-np] are the coefficients; build the design the way rma.glmm does
X <- cbind(1, diag(k)); keep <- seq_len(np - 1)  # collinear column handling: take the first np-1 columns of [1, dummies]
Xq <- X[, keep, drop = FALSE]
mu <- as.numeric(Xq %*% x[keep]); v <- sapply(seq_len(k), function(i) varai(i, mu[i]))
Hx <- matrix(0, np, np); Hx[keep, keep] <- t(Xq) %*% (Xq * v)
res$wld_exact <- wld(Hx, x)
res$max_rel_H_diff_R_vs_exact <- max(abs(z$H - Hx)) / max(abs(Hx))
cat(sprintf("QE.Wld: R fit %.6f | R Hessian recomputed %.6f | r=4 %.6f r=8 %.6f r=12 %.6f r=16 %.6f | exact %.6f\n", fit$QE.Wld, res$wld_R_hessian, res$wld_r4, res$wld_r8, res$wld_r12, res$wld_r16, res$wld_exact))
cat("max rel diff of Hessian entries R vs exact:", res$max_rel_H_diff_R_vs_exact, "\n")
writeLines(toJSON(res, auto_unbox = TRUE, digits = I(17), na = "string"), "cmel-wld.json")
