# Oracle of runtests_ls_rorder.jl: R's rma.ls fit, step by step, written with 17 significant digits (round trip exact).
# Usage: R_LIBS_SITE= R_LIBS=<library with metafor 5.3-4> Rscript make_ls_rorder.R ls_rorder_models.json ls_rorder_oracle.tsv
# For each model (38 models: the 23 rma.ls fits of the fits/objects/predconf lanes, 7 more on dat.bcg with measure RR, 8 small-k fits):
#   the data (yi, vi, X, scaled Z), the start chain (HE fit, rstandard, alpha.init), the objective at 11 test points, every evaluation of
#   nlminb exactly as rma.uni() calls it, the optimum, numDeriv's Hessian at the optimum, and the fit-level numbers (beta, alpha, vb, va, tau2, QS, QM).
args <- commandArgs(TRUE)
libs <- Sys.getenv("METAFOR_R_LIBS", "/Users/z3437171/metafor-work/Rlib-5.3-4"); if (dir.exists(libs)) .libPaths(c(libs, .libPaths()))
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
M <- fromJSON(args[1], simplifyVector = FALSE)
tonum <- function(v) vapply(v, function(z) if (is.null(z)) NA_real_ else as.numeric(z), 0)
mkdf <- function(d) as.data.frame(lapply(d, function(v) if (all(vapply(v, function(z) is.null(z) || is.numeric(z), NA))) tonum(v) else vapply(v, function(z) if (is.null(z)) NA_character_ else as.character(z), "")), stringsAsFactors = FALSE)
rows <- list()
put <- function(model, item, v) { v <- as.vector(v); rows[[length(rows) + 1]] <<- data.frame(model = model, item = item, idx = seq_along(v), value = sprintf("%.17g", v), stringsAsFactors = FALSE) }
for (m in M) {
  d <- mkdf(m$data); a <- m$args; id <- m$id
  ar <- list(yi = d$yi, vi = d$vi, data = d, method = a$method, scale = as.formula(a$scale), test = if (!is.null(a$test)) a$test else "z", level = if (!is.null(a$level)) a$level else 95)
  if (!is.null(a$mods)) ar$mods <- as.formula(a$mods)
  f <- tryCatch(suppressWarnings(do.call(rma, ar)), error = function(e) NULL)
  if (is.null(f) || f$model != "rma.ls") { put(id, "ERR", 1); cat(id, "R error\n"); next }
  put(id, "fit.beta", f$beta); put(id, "fit.alpha", f$alpha); put(id, "fit.vb", f$vb); put(id, "fit.va", f$va); put(id, "fit.tau2", f$tau2)
  put(id, "fit.QS", f$QS); put(id, "fit.QM", f$QM)
  if (f$k < 3) next
  yi <- f$yi; vi <- f$vi; X <- f$X; Z <- f$Z; k <- f$k; q <- ncol(Z); p <- ncol(X)
  Zs <- Z; is.d <- apply(Z, 2, metafor:::.is.dummy); mZ <- NULL
  if (!all(is.d) && q > 1 && f$Z.int.incl) {   # as rma.uni: scale non-dummy columns, build mZ
    meanZ <- colMeans(Z[, 2:q, drop = FALSE]); sdZ <- apply(Z[, 2:q, drop = FALSE], 2, sd)
    mZ <- rbind(c(intrcpt = 1, -1 * ifelse(is.d[-1], 0, meanZ/sdZ)), cbind(0, diag(ifelse(is.d[-1], 1, 1/sdZ), nrow = length(is.d) - 1, ncol = length(is.d) - 1)))
    Zs[, !is.d] <- apply(Z[, !is.d, drop = FALSE], 2, scale)
  }
  reml <- f$method == "REML"
  put(id, "yi", yi); put(id, "vi", vi); put(id, "X", X); put(id, "Z", Zs); put(id, "dims", c(k, p, q, reml))
  fit0 <- suppressWarnings(rma.uni(yi, vi, mods = X, intercept = FALSE, method = "HE", skipr2 = TRUE)); tmp <- rstandard(fit0)
  put(id, "he.tau2", fit0$tau2); put(id, "resid", tmp$resid); put(id, "se", tmp$se)
  tmp2 <- suppressWarnings(rma.uni(log(tmp$resid^2), 4/tmp$resid^2 * tmp$se^2, mods = Zs, intercept = FALSE, method = "FE")); a0 <- coef(tmp2)
  put(id, "alpha.init", a0)
  llf <- function(par) metafor:::.ll.rma.ls(par, yi = yi, vi = vi, X = X, Z = Zs, reml = reml, alpha.arg = rep(NA_real_, q), beta.arg = rep(NA_real_, p), omega2.arg = NA_real_,
         verbose = FALSE, digits = 4, REMLf = TRUE, link = "log", mZ = NULL, alpha.min = rep(-Inf, q), alpha.max = rep(Inf, q), alpha.transf = FALSE, omega2.transf = FALSE,
         tau2.min = 0, tau2.max = Inf, optbeta = FALSE, randhet = FALSE, mfmaxit = 1e5)
  set.seed(1); pts <- rbind(a0, a0 + 0.5, a0 - 0.7, a0 + matrix(rnorm(6 * q, 0, 1.5), 6, q), a0 * 1.1, a0 * 0 + 0.3)
  put(id, "pts", pts); put(id, "pts.ll", apply(pts, 1, llf))
  LOG <- list(); n <- 0
  obj <- function(par) { v <- metafor:::.ll.rma.ls(par, yi = yi, vi = vi, X = X, Z = Zs, reml = reml, alpha.arg = rep(NA_real_, q), beta.arg = rep(NA_real_, p), omega2.arg = NA_real_,
         verbose = FALSE, digits = 4, REMLf = TRUE, link = "log", mZ = mZ, alpha.min = rep(-Inf, q), alpha.max = rep(Inf, q), alpha.transf = TRUE, omega2.transf = TRUE,
         tau2.min = 0, tau2.max = Inf, optbeta = FALSE, randhet = FALSE, mfmaxit = 1e5); n <<- n + 1; LOG[[n]] <<- c(par, v); v }
  res <- nlminb(start = a0, objective = obj, control = list())
  tr <- do.call(rbind, LOG); put(id, "trace", t(tr)); put(id, "trace.dim", c(nrow(tr), ncol(tr)))
  put(id, "opt.par", res$par); put(id, "opt.obj", res$objective); put(id, "opt.conv", res$convergence)
  H <- numDeriv::hessian(func = metafor:::.ll.rma.ls, x = res$par, method.args = list(r = 8), yi = yi, vi = vi, X = X, Z = Zs, reml = reml, alpha.arg = rep(NA_real_, q), beta.arg = rep(NA_real_, p),
         omega2.arg = NA_real_, verbose = FALSE, digits = 4, REMLf = TRUE, link = "log", mZ = mZ, alpha.min = rep(-Inf, q), alpha.max = rep(Inf, q), alpha.transf = FALSE, omega2.transf = FALSE,
         tau2.min = 0, tau2.max = Inf, optbeta = FALSE, randhet = FALSE, mfmaxit = 1e5)
  put(id, "H", H)
  cat(id, "traced; evaluations", n, "\n")
}
write.table(do.call(rbind, rows), args[2], sep = "\t", quote = FALSE, row.names = FALSE)
