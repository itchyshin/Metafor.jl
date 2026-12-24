# Oracle for the matreg methods group: print.matreg, summary.matreg, print.summary.matreg,
# confint.matreg, print.confint.matreg, predict.matreg (metafor 5.3-4, Viechtbauer, GPL-2.0-or-later).
# Simulated inputs only. Run: Rscript make_matreg_methods.R  (writes matreg_methods.json beside this file)
lib534 <- "/Users/z3437171/metafor-work/Rlib-5.3-4"
if (dir.exists(lib534)) .libPaths(c(lib534, .libPaths()))
suppressPackageStartupMessages(library(metafor))
library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))

set.seed(20261128)
nobs <- 60
Sig <- matrix(c(1, .5, .3, .2,  .5, 1, .2, .1,  .3, .2, 1, .25,  .2, .1, .25, 1), 4)
dat <- matrix(rnorm(nobs * 4), nobs) %*% chol(Sig)
dat <- sweep(dat %*% diag(c(2, 1.5, 0.8, 3)), 2, c(10, 5, -2, 1), "+")
colnames(dat) <- c("y", "x1", "x2", "x3")
Rc <- round(cor(dat), 6)
Sc <- round(cov(dat), 6)
mn <- round(colMeans(dat), 6)
A6 <- matrix(round(rnorm(36), 4), 6)
V6 <- crossprod(A6) / 400 + diag(6) / 200        # var-cov of the 6 lower-tri correlations (p = 4)
V6 <- round(V6, 8)
Sc3 <- Sc[1:3, 1:3]; mn3 <- mn[1:3]
B6 <- matrix(round(rnorm(36), 4), 6)
V6c <- round(crossprod(B6) / 100 + diag(6) / 50, 8)  # var-cov of the 6 lower-tri+diag covariances (p = 3)

cap <- function(expr) {
   warn <- character(0)
   txt <- withCallingHandlers(capture.output(expr), warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") })
   list(text = paste(txt, collapse = "\n"), warnings = warn)
}
err <- function(expr) tryCatch({ force(expr); NA_character_ }, error = function(e) conditionMessage(e))
num <- function(v) { v <- as.numeric(v); v }
mat <- function(m) if (is.null(m)) NULL else lapply(seq_len(nrow(m)), function(i) num(m[i, ]))

ci_out <- function(ci, ...) list(estimate = num(ci$tab[, 1]), ci_lb = num(ci$tab[, 2]), ci_ub = num(ci$tab[, 3]),
                                 rownames = rownames(ci$tab), print = cap(print(ci, ...))$text)
pr_out <- function(pr) {
   o <- list()
   if (!inherits(pr, "list.rma")) { o$vcov <- mat(pr$vcov); o$vcov_names <- rownames(pr$vcov); pr <- pr$pred }
   o$pred <- num(pr$pred); o$se <- num(pr$se); o$ci_lb <- num(pr$ci.lb); o$ci_ub <- num(pr$ci.ub)
   o$slab <- as.character(pr$slab); o$transf <- pr$transf; o$ddf <- if (is.null(pr$ddf)) NULL else num(pr$ddf)
   if (!is.null(pr$X)) { o$X <- mat(pr$X); o$X_colnames <- colnames(pr$X) }
   o$print <- tryCatch(cap(print(pr))$text, error = function(e) paste0("ERROR: ", conditionMessage(e)))
   o
}
fitcase <- function(fit) list(
   print = cap(print(fit))$text, print_d2 = cap(print(fit, digits = 2))$text,
   print_nostars = cap(print(fit, signif.stars = FALSE))$text,
   summary = cap(print(summary(fit)))$text, summary_d3 = cap(print(summary(fit, digits = 3)))$text,
   confint = ci_out(confint(fit)), confint_90 = ci_out(confint(fit, level = 90)),
   confint_d2 = ci_out(confint(fit, digits = 2)))

out <- list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string, seed = 20261128,
   note = "Simulated data only. Matrices as row lists. level stored in fits is the tail probability (alpha)."),
   inputs = list(R = mat(Rc), S = mat(Sc), means = num(mn), names = colnames(dat), n = nobs, V6 = mat(V6),
                 S3 = mat(Sc3), means3 = num(mn3), V6c = mat(V6c)))
cases <- list()

## 1. correlation matrix, n given (t tests)
f1 <- matreg(1, 2:4, R = Rc, n = nobs)
c1 <- fitcase(f1)
nm3 <- rbind(c(0.5, -1, 1), c(0, 0, 0), c(1, 2, -0.5))
c1$pred_mat <- pr_out(predict(f1, newmods = nm3))
c1$pred_vec <- pr_out(predict(f1, newmods = c(0.5, -1, 1)))
c1$pred_adj <- pr_out(predict(f1, newmods = nm3, adjust = TRUE, level = 90))
c1$pred_vcov <- pr_out(predict(f1, newmods = nm3, vcov = TRUE))
c1$pred_transf <- pr_out(predict(f1, newmods = nm3, transf = exp))
c1$pred_d2 <- pr_out(predict(f1, newmods = nm3, digits = 2))
nm3n <- nm3[, c(3, 1, 2)]; colnames(nm3n) <- c("x3", "x1", "x2"); rownames(nm3n) <- c("a", "b", "c")
c1$pred_named <- pr_out(predict(f1, newmods = nm3n, addx = TRUE))
c1$err_nonewmods <- err(predict(f1))
c1$err_dims <- err(predict(f1, newmods = rbind(c(1, 2))))
cases$cor_n <- list(fit = list(y = 1, x = 2:4, n = nobs, cov = FALSE), out = c1)

## 2. covariance matrix with means (intercept)
f2 <- matreg(1, 2:3, R = Sc, cov = TRUE, means = mn, n = nobs)
c2 <- fitcase(f2)
nm2 <- rbind(c(5, -2), c(6, -1.5))
c2$pred_mat <- pr_out(predict(f2, newmods = nm2))
c2$pred_noint <- pr_out(predict(f2, newmods = nm2, intercept = FALSE, addx = TRUE))
w <- character(0)
p3 <- withCallingHandlers(predict(f2, newmods = cbind(1, nm2), intercept = FALSE), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
c2$pred_pcols <- pr_out(p3); c2$pred_pcols$warnings <- w
cases$cov_means <- list(fit = list(y = 1, x = 2:3, n = nobs, cov = TRUE, means = TRUE), out = c2)

## 3. covariance matrix without means (intercept is NA)
f3 <- matreg(1, 2:3, R = Sc, cov = TRUE, n = nobs)
c3 <- fitcase(f3)
c3$pred_mat <- pr_out(predict(f3, newmods = nm2))   # all NA (na.omit drops them; print errors)
c3$pred_noint <- pr_out(predict(f3, newmods = nm2, intercept = FALSE))
cases$cov_nomeans <- list(fit = list(y = 1, x = 2:3, n = nobs, cov = TRUE, means = FALSE), out = c3)

## 4. single predictor (singlemod branch of predict)
f4 <- matreg(1, 3, R = Rc, n = nobs)
c4 <- fitcase(f4)
c4$pred_vec <- pr_out(predict(f4, newmods = c(a = -1, b = 0, c = 1.5)))
c4$pred_one <- pr_out(predict(f4, newmods = 2))
cases$single <- list(fit = list(y = 1, x = 3, n = nobs, cov = FALSE), out = c4)

## 5. correlation matrix with V (z tests)
f5 <- matreg(1, 2:4, R = Rc, V = V6)
c5 <- fitcase(f5)
c5$pred_mat <- pr_out(predict(f5, newmods = nm3))
c5$pred_vcov <- pr_out(predict(f5, newmods = nm3, vcov = TRUE))
c5$pred_adj <- pr_out(predict(f5, newmods = nm3, adjust = TRUE))
cases$cor_V <- list(fit = list(y = 1, x = 2:4, V = "V6", cov = FALSE), out = c5)

## 6. covariance matrix with V and means (z tests, intercept)
f6 <- matreg(1, 2:3, R = Sc3, V = V6c, cov = TRUE, means = mn3)
c6 <- fitcase(f6)
c6$pred_mat <- pr_out(predict(f6, newmods = nm2))
cases$cov_V <- list(fit = list(y = 1, x = 2:3, V = "V6c", cov = TRUE, means = TRUE, R = "S3", means_in = "means3"), out = c6)

## 7. level and digits set at fit time
f7 <- matreg(1, 2:4, R = Rc, n = nobs, level = 90, digits = 3)
c7 <- fitcase(f7)
c7$pred_mat <- pr_out(predict(f7, newmods = nm3))
cases$level90_d3 <- list(fit = list(y = 1, x = 2:4, n = nobs, cov = FALSE, level = 90, digits = 3), out = c7)

out$cases <- cases
write_json(out, file.path(here, "matreg_methods.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE, null = "null", na = "null")
cat("wrote", file.path(here, "matreg_methods.json"), "\n")
