# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_j29_glmm_bobyqa.jl (lane jl-bobyqa-r2-13dec, 13 Dec 2026).
# 1. minqa::bobyqa (minqa 1.2.8) on objectives that R and Julia compute with the same IEEE operations: the full sequence
#    of evaluated points (including minqa's checkObj and final fval evaluations), the result and the error code.
# 2. rma.glmm UM.FS on dat.bcg (case G_FS of lane jl-resid-influence-allclasses): stage-1 bobyqa trace of lme4::glmer,
#    the estimates, fitted() and residuals().
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j29_glmm_bobyqa.R
suppressMessages({library(minqa); library(metafor); library(lme4); library(jsonlite)})
stopifnot(as.character(packageVersion("minqa")) == "1.2.8", as.character(packageVersion("metafor")) == "5.3.4")
OBJ <- list(
  quad1 = function(x) (x[1] - 2) * (x[1] - 2) + 1,
  quart1 = function(x) { y <- x[1] - 0.3; y * y * y * y + 0.5 * x[1] },
  rosen2 = function(x) { a <- 1 - x[1]; b <- x[2] - x[1] * x[1]; a * a + 100 * b * b },
  quad3 = function(x) { a <- x[1] - 1; b <- x[2] + 2; c <- x[3] - 0.5; a * a + 3 * b * b + 0.5 * c * c + a * b - 0.3 * b * c },
  ros5 = function(x) { s <- 0; for (i in 1:4) { a <- 1 - x[i]; b <- x[i + 1] - x[i] * x[i]; s <- s + a * a + 10 * b * b }; s },
  quad6 = function(x) { s <- 0; for (i in 1:6) { a <- x[i] - i / 4; s <- s + i * a * a }; for (i in 1:5) s <- s + 0.3 * (x[i] - 1) * (x[i + 1] + 0.5); s },
  cub4 = function(x) { s <- 0; for (i in 1:4) { a <- x[i] - 0.7; s <- s + a * a * a * a + 0.2 * a * a * a + a * x[1] * 0.1 }; s }
)
CASES <- list(
  list(id = "quad1_free", obj = "quad1", par = 1, lower = -Inf, upper = Inf),
  list(id = "quad1_lb", obj = "quad1", par = 1, lower = 0, upper = Inf),
  list(id = "quad1_ub_active", obj = "quad1", par = 1, lower = 0, upper = 1.5),
  list(id = "quart1_lb_active", obj = "quart1", par = 1, lower = 0.5, upper = Inf),
  list(id = "rosen2_free", obj = "rosen2", par = c(-1.2, 1), lower = -Inf, upper = Inf),
  list(id = "rosen2_box", obj = "rosen2", par = c(-1.2, 1), lower = c(-2, -0.5), upper = c(0.5, 2)),
  list(id = "rosen2_npt6", obj = "rosen2", par = c(-1.2, 1), lower = -Inf, upper = Inf, control = list(npt = 6)),
  list(id = "quad3_npt7", obj = "quad3", par = c(0.1, 0.2, 0.3), lower = c(0, -1, -5), upper = c(5, 5, 5), control = list(npt = 7)),
  list(id = "quad3_npt10", obj = "quad3", par = c(0.1, 0.2, 0.3), lower = -Inf, upper = Inf, control = list(npt = 10, rhobeg = 0.5)),
  list(id = "ros5_box", obj = "ros5", par = c(-1, 0.5, 0.7, 0, 0.75), lower = rep(-1.5, 5), upper = rep(0.8, 5)),
  list(id = "ros5_npt11", obj = "ros5", par = c(-1, 0.5, 1.5, 0, 2), lower = -Inf, upper = Inf, control = list(npt = 11)),
  list(id = "rosen2_maxfun", obj = "rosen2", par = c(-1.2, 1), lower = -Inf, upper = Inf, control = list(maxfun = 30)),
  list(id = "quad1_at_lb", obj = "quad1", par = 0, lower = 0, upper = Inf, control = list(rhobeg = 0.2)),
  list(id = "quad3_shift", obj = "quad3", par = c(0.1, 0.2, 0.3), lower = -Inf, upper = Inf, control = list(rhobeg = 0.01)),
  list(id = "quad6_box", obj = "quad6", par = rep(0.5, 6), lower = rep(0.2, 6), upper = rep(1.2, 6)),
  list(id = "quad6_npt13", obj = "quad6", par = c(0.5, 0.5, 0.7, 0.5, 0.5, 0.5), lower = c(0, 0, 0.6, 0, 0, 0), upper = rep(1.0, 6), control = list(npt = 13)),
  list(id = "quad6_npt28", obj = "quad6", par = rep(0.5, 6), lower = rep(-1, 6), upper = rep(3, 6), control = list(npt = 28)),
  list(id = "ros5_lbact", obj = "ros5", par = c(0.5, 0.7, 0.5, 0.6, 0.5), lower = c(-2, 0.6, -2, 0.55, -2), upper = rep(2, 5), control = list(npt = 8)),
  list(id = "cub4_box", obj = "cub4", par = c(0.1, 0.5, 0.4, 0.2), lower = rep(-0.5, 4), upper = rep(0.6, 4), control = list(npt = 9)),
  list(id = "cub4_far", obj = "cub4", par = c(30, -20, 15, 40), lower = -Inf, upper = Inf, control = list(npt = 9, rhobeg = 0.5))
)
out <- list(bobyqa = list())
for (cs in CASES) {
  f <- OBJ[[cs$obj]]; ev <- list()
  g <- function(x) { v <- f(x); ev[[length(ev) + 1]] <<- c(x, v); v }
  r <- suppressWarnings(bobyqa(cs$par, g, lower = cs$lower, upper = cs$upper, control = if (is.null(cs$control)) list() else cs$control))
  out$bobyqa[[cs$id]] <- list(obj = cs$obj, par0 = cs$par, lower = cs$lower, upper = cs$upper,
                              control = if (is.null(cs$control)) setNames(list(), character(0)) else cs$control,
                              evals = do.call(rbind, ev), par = r$par, fval = r$fval, feval = r$feval, ierr = r$ierr, msg = r$msg)
}
# 2. G_FS
LOG <- new.env(); LOG$bq <- list()
trace(minqa::bobyqa, tracer = quote({ fn0 <- fn; fn <- function(x) { v <- fn0(x); LOG$bq[[length(LOG$bq) + 1]] <- c(x, v); v } }),
      print = FALSE, where = asNamespace("minqa"))
res <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, model = "UM.FS")
untrace(minqa::bobyqa, where = asNamespace("minqa"))
out$G_FS <- list(ai = dat.bcg$tpos, bi = dat.bcg$tneg, ci = dat.bcg$cpos, di = dat.bcg$cneg,
                 stage1 = do.call(rbind, LOG$bq), beta = unname(coef(res)), tau2 = res$tau2,
                 fitted = unname(fitted(res)), residuals = unname(residuals(res)))
writeLines(toJSON(out, digits = I(17), auto_unbox = TRUE, null = "null", na = "string"), "oracle-j29-glmm-bobyqa.json")
cat("wrote oracle-j29-glmm-bobyqa.json\n")
