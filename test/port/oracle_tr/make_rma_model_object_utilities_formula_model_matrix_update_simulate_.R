# Oracle for formula.rma, model.matrix.rma, update.rma, simulate.rma (metafor 5.3-4, Viechtbauer; GPL-2.0-or-later).
# Simulated data only. Writes rma_model_object_utilities_formula_model_matrix_update_simulate_.json beside this file.
# NOTE: model.matrix.rma() with na.action='na.fail' and no missing values never assigns 'out', so R looks 'out'
# up outside the function (global env); this script keeps no global 'out' so R's error is recorded.
# Run: Rscript make_rma_model_object_utilities_formula_model_matrix_update_simulate_.R
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages({ library(metafor); library(jsonlite) })
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

set.seed(20261128)
k <- 12
dat <- data.frame(id = 1:k, cl = rep(1:4, each = 3),
                  yi = round(rnorm(k, 0.3, 0.4), 6), vi = round(runif(k, 0.02, 0.2), 6),
                  x1 = round(rnorm(k), 6), x2 = round(runif(k, 0, 2), 6),
                  g = rep(c("a", "b", "c"), 4), stringsAsFactors = FALSE)
dat$x2[5] <- NA                               # one missing moderator value
dat$slab <- paste0("S", dat$id)
# 2x2 tables for rma.mh / rma.peto
dat$ai <- c(5, 8, 3, 12, 6, 9, 4, 7, 10, 2, 6, 5); dat$n1i <- c(40, 50, 30, 60, 45, 55, 35, 40, 70, 25, 50, 40)
dat$ci <- c(9, 11, 6, 15, 7, 14, 8, 6, 16, 5, 9, 7); dat$n2i <- c(41, 48, 33, 62, 44, 50, 37, 42, 68, 27, 52, 41)

fdep <- function(f) if (is.null(f)) NULL else paste(deparse(f, width.cutoff = 500L), collapse = "")
mat <- function(M) if (is.null(M)) NULL else list(nrow = nrow(M), ncol = ncol(M), values = unname(lapply(seq_len(nrow(M)), function(i) I(unname(M[i, ])))),
                                                  colnames = colnames(M), rownames = rownames(M))
err <- function(expr) tryCatch({ expr; NA_character_ }, error = function(e) conditionMessage(e))
fit_summ <- function(m) list(class = class(m), beta = unname(c(m$beta)), coefnames = rownames(m$beta),
                             se = unname(m$se), tau2 = if (is.null(m$tau2)) NULL else unname(m$tau2),
                             sigma2 = if (is.null(m$sigma2)) NULL else unname(m$sigma2),
                             alpha = if (is.null(m$alpha)) NULL else unname(c(m$alpha)),
                             delta = if (is.null(m$delta)) NULL else unname(m$delta),
                             method = m$method, k = m$k, test = m$test, level = m$level,
                             formula_mods = fdep(m$formula.mods), formula_yi = fdep(m$formula.yi))
call_summ <- function(cl) { l <- as.list(cl); list(fn = paste(deparse(l[[1]]), collapse = ""), argnames = names(l)[-1],
                            args = lapply(l[-1], function(a) paste(deparse(a, width.cutoff = 500L), collapse = ""))) }

## ---- fits ----
m_null <- rma(yi, vi, data = dat)
m_mod  <- rma(yi, vi, mods = ~ x1 + x2, data = dat, slab = slab)
m_fac  <- rma(yi, vi, mods = ~ x1 * g, data = dat)
m_yi   <- rma(yi ~ x1, vi, data = dat)
m_matx <- rma(yi, vi, mods = cbind(dat$x1), data = dat)
m_ls   <- rma(yi, vi, mods = ~ x1, scale = ~ x2, data = dat)
m_mv   <- rma.mv(yi, vi, mods = ~ x1 + x2, random = ~ 1 | cl/id, data = dat, slab = slab)
m_mvyi <- rma.mv(yi ~ x1, vi, random = ~ 1 | cl, data = dat)
m_mh   <- rma.mh(ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)
m_peto <- rma.peto(ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = dat)
m_sel  <- selmodel(m_null, type = "logistic")

res <- list(meta = list(metafor = "5.3-4", R = R.version.string, rng = RNGkind(), seed = 20261128),
            data = as.list(dat[, c("id", "cl", "yi", "vi", "x1", "x2", "g", "slab", "ai", "n1i", "ci", "n2i")]))

## ---- formula.rma ----
res$formula <- list(
  null_mods = fdep(formula(m_null)), mod_mods = fdep(formula(m_mod)), fac_mods = fdep(formula(m_fac)),
  yi_mods = fdep(formula(m_yi)), yi_yi = fdep(formula(m_yi, type = "yi")), mod_yi = fdep(formula(m_mod, type = "yi")),
  matx_mods = fdep(formula(m_matx)), ls_mods = fdep(formula(m_ls)), ls_scale = fdep(formula(m_ls, type = "scale")),
  mv_mods = fdep(formula(m_mv)), mvyi_yi = fdep(formula(m_mvyi, type = "yi")), mh_mods = fdep(formula(m_mh)),
  sel_mods = fdep(formula(m_sel)),
  err_scale_uni = err(formula(m_mod, type = "scale")),
  err_type = err(formula(m_mod, type = "foo")))

## ---- model.matrix.rma ----
mm <- function(m, act, asdf = FALSE) { op <- options(na.action = act); on.exit(options(op))
  r <- tryCatch(model.matrix(m, asdf = asdf), error = function(e) list(error = conditionMessage(e)))
  if (is.list(r) && !is.null(r$error)) return(r)
  if (inherits(m, "rma.ls")) return(list(location = mat(as.matrix(r$location)), scale = mat(as.matrix(r$scale)),
                                         isdf = is.data.frame(r$location)))
  list(m = mat(as.matrix(r)), isdf = is.data.frame(r)) }
res$model_matrix <- list(
  mod_omit = mm(m_mod, "na.omit"), mod_exclude = mm(m_mod, "na.exclude"), mod_pass = mm(m_mod, "na.pass"),
  mod_fail = mm(m_mod, "na.fail"), mod_df = mm(m_mod, "na.omit", TRUE), null_fail = mm(m_null, "na.fail"),
  fac_omit = mm(m_fac, "na.omit"), ls_omit = mm(m_ls, "na.omit"), ls_exclude = mm(m_ls, "na.exclude"),
  ls_fail = mm(m_ls, "na.fail"), mv_omit = mm(m_mv, "na.omit"), mv_exclude = mm(m_mv, "na.exclude"),
  mh_omit = mm(m_mh, "na.omit"), peto_omit = mm(m_peto, "na.omit"), sel_omit = mm(m_sel, "na.omit"),
  err_naact = mm(m_mod, "na.foo"))

## ---- update.rma ----
u <- list()
u$uni_add      <- fit_summ(update(m_mod, ~ . + g))
u$uni_drop     <- fit_summ(update(m_mod, ~ . - x2))
u$uni_null_add <- fit_summ(update(m_null, ~ x1))
u$uni_null_dot <- fit_summ(update(m_null, ~ . + x1 + x2))
u$uni_inter    <- fit_summ(update(m_mod, ~ . + x1:x2))
u$uni_noint    <- fit_summ(update(m_mod, ~ . - 1))
u$uni_fac_drop <- fit_summ(update(m_fac, ~ . - x1:g))
u$uni_method   <- fit_summ(update(m_mod, method = "DL"))
u$uni_extra    <- fit_summ(update(m_mod, test = "knha", level = 90))
u$uni_both     <- fit_summ(update(m_null, ~ x1, method = "ML"))
u$yi_add       <- fit_summ(update(m_yi, ~ . + x2))
u$yi_replace   <- fit_summ(update(m_yi, . ~ x2))
u$ls_add       <- fit_summ(update(m_ls, ~ . + g))
u$ls_method    <- fit_summ(update(m_ls, method = "ML"))
u$mv_add       <- fit_summ(update(m_mv, ~ . - x2))
u$mv_method    <- fit_summ(update(m_mv, method = "ML"))
u$mvyi_add     <- fit_summ(update(m_mvyi, ~ . + x2))
u$mh_measure   <- fit_summ(update(m_mh, measure = "RR"))
u$mh_formula   <- fit_summ(update(m_mh, ~ x1))           # formula. silently ignored for rma.mh
u$peto_level   <- fit_summ(update(m_peto, level = 90))
u$sel_type     <- fit_summ(update(m_sel, type = "power"))
u$err_matx     <- err(update(m_matx, ~ . + x2))
u$err_robust   <- err(update(robust(m_mod, cluster = cl)))
u$call_uni     <- call_summ(update(m_mod, ~ . + g, method = "DL", evaluate = FALSE))
u$call_null    <- call_summ(update(m_null, ~ x1, evaluate = FALSE))
u$call_yi      <- call_summ(update(m_yi, ~ . + x2, evaluate = FALSE))
u$call_mh      <- call_summ(update(m_mh, ~ x1, correct = FALSE, evaluate = FALSE))
res$update <- u

## ---- simulate.rma ----
# R's rnorm (Inversion) on set.seed(seed) feeds .mvrnorm; the golden also records the inputs (pred, Sigma).
sim <- function(m, act = "na.omit", ...) { op <- options(na.action = act); on.exit(options(op))
  r <- tryCatch(simulate(m, ...), error = function(e) list(error = conditionMessage(e)))
  if (!is.data.frame(r)) return(r)
  list(values = unname(lapply(seq_len(nrow(r)), function(i) unname(unlist(r[i, ])))), rownames = rownames(r),
       colnames = colnames(r), seed = as.numeric(attr(r, "seed"))) }
s <- list()
s$uni_1       <- sim(m_mod, nsim = 1, seed = 1234)
s$uni_3       <- sim(m_mod, nsim = 3, seed = 42)
s$uni_exclude <- sim(m_mod, "na.exclude", nsim = 2, seed = 42)
s$uni_round   <- sim(m_mod, nsim = 2.4, seed = 42)
s$uni_withvb  <- sim(m_mod, nsim = 2, seed = 7, withvb = TRUE)
s$uni_olim    <- sim(m_mod, nsim = 4, seed = 99, olim = c(0.5, -0.2))
s$null_2      <- sim(m_null, nsim = 2, seed = 5)
s$ls_2        <- sim(m_ls, nsim = 2, seed = 11)
s$mv_2        <- sim(m_mv, nsim = 2, seed = 3)
s$mv_withvb   <- sim(m_mv, nsim = 2, seed = 3, withvb = TRUE)
s$mv_exclude  <- sim(m_mv, "na.exclude", nsim = 1, seed = 3)
s$err_mh      <- sim(m_mh, nsim = 1, seed = 1)
s$err_peto    <- sim(m_peto, nsim = 1, seed = 1)
s$err_sel     <- sim(m_sel, nsim = 1, seed = 1)
s$err_nsim    <- sim(m_mod, nsim = 0, seed = 1)
s$err_olim    <- sim(m_mod, nsim = 1, seed = 1, olim = 1)
s$err_naact   <- sim(m_mod, "na.foo", nsim = 1, seed = 1)
# state restored after seed=: the global stream continues where it was
set.seed(2024); a1 <- runif(1); invisible(simulate(m_mod, seed = 9)); a2 <- runif(1)
set.seed(2024); b1 <- runif(1); b2 <- runif(1)
s$restore <- list(same = isTRUE(all.equal(c(a1, a2), c(b1, b2))))
# unseeded call uses the global stream: set.seed(77) then simulate() equals simulate(seed = 77)
set.seed(77); g1 <- simulate(m_mod, nsim = 2)
s$global_eq_seed <- isTRUE(all.equal(unname(as.matrix(g1)), unname(as.matrix(simulate(m_mod, nsim = 2, seed = 77)))))
# deterministic pieces
s$inputs <- list(uni_pred = unname(c(m_mod$X %*% m_mod$beta)), uni_M = mat(m_mod$M),
                 uni_XvbX = mat(m_mod$X %*% m_mod$vb %*% t(m_mod$X)), mv_M = mat(m_mv$M))
res$simulate <- s

write_json(res, file.path(here, "rma_model_object_utilities_formula_model_matrix_update_simulate_.json"),
           digits = NA, auto_unbox = TRUE, null = "null", na = "null", pretty = TRUE)
cat("written\n")
