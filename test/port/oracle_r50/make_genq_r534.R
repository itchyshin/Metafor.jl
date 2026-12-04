# SPDX-License-Identifier: GPL-2.0-only
# Reference values for test/port/runtests_genq.jl (simulated data only; values were pasted into that file).
# metafor 5.3-4 from the private library Rlib-5.3-4; CompQuadForm 1.4.4 from CQF_LIB (a library holding only it).
# Run: CQF_LIB=<dir with CompQuadForm> OUT=<dir> Rscript make_genq_r534.R  -> fb_probe.json, genq_ref.json
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", Sys.getenv("CQF_LIB"), .libPaths()))
set.seed(20261128)
out <- list()
for (i in 1:300) {
  r <- sample(1:15, 1)
  lam <- rexp(r) * 10^runif(1, -2, 1)
  h <- if (i %% 3 == 0) sample(1:3, r, TRUE) else rep(1L, r)
  delta <- if (i %% 4 == 0) runif(r, 0, 2) else rep(0, r)
  q <- sum(lam * (h + delta)) * exp(rnorm(1, 0, 0.8))
  mode <- if (i %% 5 == 0) -1 else if (i %% 7 == 0) 0.5 else 1
  f <- CompQuadForm::farebrother(q, lam, h = h, delta = delta, mode = mode)
  out[[i]] <- list(q = q, lambda = as.list(lam), h = as.list(h), delta = as.list(delta), mode = mode,
                   Qq = sprintf("%.17g", f$Qq), dnsty = sprintf("%.17g", f$dnsty), ifault = f$ifault)
}
# edge cases: equal lambdas, q <= 0, nonpositive lambda
for (cs in list(list(q=3, lam=c(2,2,2)), list(q=0, lam=c(1,2)), list(q=1, lam=c(1,-1)), list(q=500, lam=c(1,2,3)),
                list(q=1e-4, lam=c(5, 0.01, 3)))) {
  f <- CompQuadForm::farebrother(cs$q, cs$lam)
  out[[length(out)+1]] <- list(q=cs$q, lambda=as.list(cs$lam), h=as.list(rep(1L,length(cs$lam))), delta=as.list(rep(0,length(cs$lam))), mode=1,
                               Qq=sprintf("%.17g", f$Qq), dnsty=sprintf("%.17g", f$dnsty), ifault=f$ifault)
}
writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = NA), file.path(Sys.getenv("OUT"), "fb_probe.json"))

suppressMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4", dirname(dirname(system.file(package="metafor"))) == "/Users/z3437171/metafor-work")
set.seed(4021)
sims <- lapply(c(12, 20, 8), function(k) { vi <- runif(k, 0.01, 0.3); x <- rnorm(k)
  list(yi = 0.3 + 0.2 * x + rnorm(k, 0, sqrt(vi + 0.1)), vi = vi, x = x, w = runif(k, 0.5, 2)) })
out <- list()
for (s in seq_along(sims)) for (meth in c("GENQ", "GENQM")) for (wt in c("inv", "rand")) for (mods in c(FALSE, TRUE)) {
  d <- sims[[s]]; w <- if (wt == "inv") 1 / d$vi else d$w
  fit <- if (mods) rma(d$yi, d$vi, mods = ~ d$x, weights = w, method = meth) else rma(d$yi, d$vi, weights = w, method = meth)
  for (lev in c(95, 80)) {
    ci <- confint(fit, level = lev)
    out[[length(out) + 1]] <- list(sim = s, method = meth, wt = wt, mods = mods, level = lev, tau2 = fit$tau2,
      tau2_ci = unname(ci$random["tau^2", ]), I2_ci = unname(ci$random["I^2(%)", ]), H2_ci = unname(ci$random["H^2", ]))
  }
}
dat <- lapply(sims, function(d) lapply(d, as.list))
writeLines(jsonlite::toJSON(list(data = dat, cases = out), auto_unbox = TRUE, digits = NA), file.path(Sys.getenv("OUT"), "genq_ref.json"))
