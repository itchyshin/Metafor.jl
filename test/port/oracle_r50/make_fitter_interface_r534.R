# SPDX-License-Identifier: GPL-2.0-only
# R oracle for test/port/runtests_r50_fitter_interface.jl (lane Jl-C: fitter interface).
# metafor 5.3-4; simulated data only (set.seed below). Writes fitter_interface_r534.json next to this file.
# Run: Rscript test/port/oracle_r50/make_fitter_interface_r534.R   (from the repository root)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
set.seed(20261128)
k <- 12
d <- data.frame(author = paste0("Study", LETTERS[1:k]), x = round(runif(k, 10, 50)), grp = rep(1:4, each = 3),
                esid = rep(1:3, 4))
n1 <- sample(80:300, k, TRUE); n2 <- sample(80:300, k, TRUE)
p1 <- plogis(-1.2 + 0.03 * d$x + rnorm(k, 0, 0.4)); p2 <- plogis(-1.2 + rnorm(k, 0, 0.4))
d$ai <- rbinom(k, n1, p1); d$bi <- n1 - d$ai; d$ci <- rbinom(k, n2, p2); d$di <- n2 - d$ci
dat <- escalc("RR", ai = ai, bi = bi, ci = ci, di = di, data = d, slab = author)

out <- list()
txt <- function(x) paste(capture.output(print(x)), collapse = "\n")
msg <- function(expr) tryCatch({expr; NA_character_}, error = function(e) conditionMessage(e))
wmsg <- function(expr) { w <- character(0); v <- withCallingHandlers(expr, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }); list(value = v, warnings = w) }

out$print_cols    <- txt(rma(yi, vi, mods = ~ x, data = dat))
out$print_formula <- txt(rma(yi ~ x, vi, data = dat))
out$print_escalc  <- txt(rma(dat))
out$print_raw     <- txt(rma(measure = "RR", ai = ai, bi = bi, ci = ci, di = di, data = d))
out$rstandard_slab <- as.character(rstandard(rma(yi, vi, data = dat))$slab)
out$print_fallback <- txt(rma(yi, vi, data = dat, method = c("SJIT", "DL"), control = list(maxiter = 1)))
out$err_fallback_last <- msg(rma(yi, vi, data = dat, method = c("SJIT", "SJIT"), control = list(maxiter = 1)))
out$err_pmatch    <- msg(rma(yi, vi, data = dat, method = "PM", control = list(tau2.ma = 1e-6)))
out$print_pmatch_init <- txt(rma(yi, vi, data = dat, method = "PM", control = list(tau2.mi = 0.01)))

w <- wmsg(rma(yi, vi, mods = ~ x, scale = ~ x, data = dat, control = list(alpha.min = c(-5, -0.03), alpha.max = c(5, 0.03))))
ls1 <- w$value
out$ls_bounds <- list(beta = unname(coef(ls1)$beta), alpha = unname(coef(ls1)$alpha), ll = as.numeric(logLik(ls1)),
                      warnings = unique(w$warnings))
ls2 <- rma(yi, vi, mods = ~ x, scale = ~ x, data = dat, control = list(alpha.min = c(-10, -1), alpha.max = c(10, 1)))
out$ls_wide <- list(beta = unname(coef(ls2)$beta), alpha = unname(coef(ls2)$alpha), ll = as.numeric(logLik(ls2)))
ls0 <- rma(yi, vi, mods = ~ x, scale = ~ x, data = dat)
out$ls_default <- list(beta = unname(coef(ls0)$beta), alpha = unname(coef(ls0)$alpha), ll = as.numeric(logLik(ls0)))
out$err_ls_onebound <- msg(rma(yi, vi, mods = ~ x, scale = ~ x, data = dat, control = list(alpha.min = c(-5, -0.02))))

mv <- rma.mv(yi, vi, random = ~ 1 | grp, data = dat, subset = x > 20, slab = author, tdist = TRUE)
out$mv_subset <- list(beta = unname(c(coef(mv))), se = unname(mv$se), sigma2 = mv$sigma2, k = mv$k, ll = as.numeric(logLik(mv)),
                      test = mv$test, slab = as.character(mv$slab), ids = mv$ids)
mv2 <- rma.mv(yi ~ x, vi, random = ~ 1 | grp, data = dat)
out$mv_formula <- list(beta = unname(c(coef(mv2))), se = unname(mv2$se), sigma2 = mv2$sigma2)

out$print_vcalc <- txt(vcalc(vi, cluster = grp, obs = esid, data = dat, rho = 0.5))
V <- vcalc(vi, cluster = grp, obs = esid, data = dat, rho = 0.5)
w <- wmsg(rma(dat$yi, V))
out$vi_matrix_warnings <- w$warnings
out$print_vi_matrix <- txt(w$value)

dat2 <- dat; dat2$yi[3] <- NA
op <- options(na.action = "na.fail")
out$err_nafail_uni <- msg(rma(yi, vi, data = dat2))
out$err_nafail_mv  <- msg(rma.mv(yi, vi, random = ~ 1 | grp, data = dat2))
options(op)

g <- rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = d, model = "UM.FS", method = "EE")
out$glmm_ee <- list(beta = unname(c(coef(g))), se = unname(g$se))

vout <- function(expr) paste(capture.output(r <- expr, type = "output"), collapse = "\n")
out$verbose_reml <- vout(rma(yi, vi, mods = ~ x, data = dat, verbose = TRUE))
out$verbose_dlit <- vout(rma(yi, vi, data = dat, method = "DLIT", verbose = TRUE))
out$verbose_sjit <- vout(rma(yi, vi, data = dat, method = "SJIT", verbose = TRUE))
out$verbose_ctrl <- vout(rma(yi, vi, data = dat, method = "ML", control = list(verbose = TRUE)))

out$data <- d
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, null = "null", na = "null"),
           file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "fitter_interface_r534.json"))
