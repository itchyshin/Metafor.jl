# CM.EL decision-sheet evidence (16 Dec 2026). Read-only; no port code.
# R 4.6.0, metafor 5.3-4 (Rlib-5.3-4), vecLib BLAS.
# Part A: R's own front-door settings (control = ...) for dat.bcg, OR, CM.EL, method ML and FE.
# Part B: 20 seeds: the point at which R evaluates each numDeriv Hessian is moved by (1 + 1e-12 u), u ~ U(-1,1)
#         (agreed jitter size, applied to the optimum because the inputs are whole counts; NOT the agreed R1 protocol).
# Part C: exact (closed-form) FE and saturated Hessians at R's own points (Fisher noncentral hypergeometric variances).
suppressMessages({library(metafor); library(jsonlite)})
dat <- dat.bcg
fitg <- function(method = "ML", control = list()) {
  w <- NULL
  f <- withCallingHandlers(tryCatch(rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat,
         model = "CM.EL", method = method, control = control), error = function(e) e),
       warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  if (inherits(f, "error")) return(list(error = conditionMessage(f)))
  list(beta = f$beta[1], se = f$se, tau2 = f$tau2, se.tau2 = f$se.tau2, QE.Wld = f$QE.Wld, QE.LRT = f$QE.LRT,
       QM = f$QM, ll = as.numeric(logLik(f)), warn = if (is.null(w)) "" else paste(unique(w), collapse = " | "))
}
settings <- list(
  default = list(),
  r4 = list(hessianCtrl = list(r = 4)), r6 = list(hessianCtrl = list(r = 6)), r8 = list(hessianCtrl = list(r = 8)),
  r10 = list(hessianCtrl = list(r = 10)), r12 = list(hessianCtrl = list(r = 12)),
  pracma = list(hesspack = "pracma"), calculus = list(hesspack = "calculus"),
  optim_BFGS = list(optimizer = "optim"), bobyqa = list(optimizer = "bobyqa"),
  nlminb_tight = list(optCtrl = list(rel.tol = 1e-14, eval.max = 10000, iter.max = 10000)),
  dnoncenhypergeom = list(dnchgcalc = "dnoncenhypergeom"), dnchgprec12 = list(dnchgprec = 1e-12))
A <- list()
for (m in c("ML", "FE")) for (s in names(settings)) {
  t0 <- proc.time()[3]; A[[m]][[s]] <- fitg(m, settings[[s]])
  r <- A[[m]][[s]]
  cat(sprintf("%-2s %-17s se %.10g  se.tau2 %s  QE.Wld %s  QM %.8g  beta %.12g  (%.1fs) %s\n", m, s,
      if (is.null(r$se)) NA else r$se, if (is.null(r$se.tau2)) "-" else format(r$se.tau2, digits = 10),
      if (is.null(r$QE.Wld)) "-" else format(r$QE.Wld, digits = 10), if (is.null(r$QM)) NA else r$QM,
      if (is.null(r$beta)) NA else r$beta, proc.time()[3] - t0, if (!is.null(r$error)) r$error else r$warn))
}
# Part B: jitter the Hessian evaluation point
orig <- numDeriv::hessian; seed_u <- NULL
wrap <- function(func, x, method = "Richardson", method.args = list(), ...) {
  if (!is.null(seed_u)) x <- x * (1 + 1e-12 * runif(length(x), -1, 1))
  orig(func, x, method = method, method.args = method.args, ...) }
assignInNamespace("hessian", wrap, "numDeriv")
B <- list()
for (m in c("ML", "FE")) for (s in 0:20) {
  seed_u <- if (s == 0) NULL else TRUE; set.seed(s)
  B[[m]][[s + 1]] <- fitg(m)
}
assignInNamespace("hessian", orig, "numDeriv")
for (m in c("ML", "FE")) for (q in c("se", "se.tau2", "QE.Wld", "QM")) {
  v <- sapply(B[[m]], function(z) if (is.null(z[[q]])) NA else z[[q]])
  cat(sprintf("B %-2s %-8s seed0 %.10g  20 seeds: min %.10g max %.10g  spread %.3g (rel %.3g)\n", m, q, v[1], min(v[-1]), max(v[-1]),
              max(v[-1]) - min(v[-1]), (max(v[-1]) - min(v[-1])) / abs(v[1])))
}
# Part C: exact Hessians at R's own default points
varai <- function(i, mu) { ai <- dat$tpos[i]; m1 <- ai + dat$tneg[i]; m2 <- dat$cpos[i] + dat$cneg[i]; n <- ai + dat$cpos[i]
  xs <- max(0, n - m2):min(n, m1); lw <- lchoose(m1, xs) + lchoose(m2, n - xs) + xs * mu; w <- exp(lw - max(lw)); w <- w / sum(w); sum(w * xs^2) - sum(w * xs)^2 }
fe <- A$FE$default; k <- nrow(dat)
vFE <- sapply(1:k, function(i) varai(i, fe$beta))
C <- list(FE_se_exact_at_R_beta = 1 / sqrt(sum(vFE)))
cat(sprintf("C FE se exact at R's beta %.10g (R default %.10g)\n", C$FE_se_exact_at_R_beta, fe$se))
writeLines(toJSON(list(A = A, B = B, C = C), auto_unbox = TRUE, digits = I(17), na = "string"), "cmel-stab.json")
