# Generator of fixture.json (simulated data) and oracle.json (R metafor 5.3-4 results) for
# runtests_paper_equalto_regression.jl. Cases follow the multilevel, bivariate and location-scale models of
# Williams C, et al. (2026) "Meta-analysis with the glmmTMB R package", Research Synthesis Methods,
# doi 10.1017/rsm.2026.10128. No row of any real data set is stored: all data are simulated here, with the
# same structure as dat.assink2016 (17 studies, 100 effects), dat.colditz1994 (13 trials, two groups, long
# format) and a moderator data set with sample sizes.
# Run: OPENBLAS_NUM_THREADS=1 Rscript make_paper_equalto_oracle.R   (metafor 5.3-4 from ~/metafor-work/Rlib-5.3-4)
suppressMessages(library(metafor, lib.loc = "~/metafor-work/Rlib-5.3-4"))
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
library(jsonlite)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
set.seed(20260130)

## ---- case A: multilevel (study / effect size), 17 studies, 100 effects
sizes <- c(14, 3, 9, 4, 12, 5, 7, 2, 10, 6, 8, 3, 5, 4, 3, 2, 3); stopifnot(sum(sizes) == 100, length(sizes) == 17)
study <- rep(1:17, sizes); id <- seq_along(study)
u <- rnorm(17, 0, sqrt(0.08))[study]; e <- rnorm(100, 0, sqrt(0.15))
vi <- round(runif(100, 0.02, 0.25), 4)
yi <- round(0.35 + u + e + rnorm(100, 0, sqrt(vi)), 4)
x <- round(rnorm(100), 3)
A <- data.frame(study = study, id = id, yi = yi, vi = vi, x = x)
V <- vcalc(vi, cluster = study, obs = id, data = A, rho = 0.6)
fitA <- function(method, remlf = TRUE, mods = NULL) {
  ctl <- if (remlf) list() else list(REMLf = FALSE)
  if (is.null(mods)) rma.mv(yi, V = V, random = list(~ 1 | study, ~ 1 | id), data = A, method = method, control = ctl)
  else rma.mv(yi, V = V, mods = mods, random = list(~ 1 | study, ~ 1 | id), data = A, method = method, control = ctl)
}
sumA <- function(f) list(beta = as.vector(f$beta), se = f$se, zval = f$zval, pval = f$pval, ci.lb = f$ci.lb,
  ci.ub = f$ci.ub, sigma2 = f$sigma2, QE = f$QE, QEdf = f$k - f$p, k = f$k,
  fit.stats = list(ML = as.vector(f$fit.stats$ML), REML = as.vector(f$fit.stats$REML)))
oA <- list(
  V_sum = sum(V), V_trace = sum(diag(V)), V_block = unname(V[1:5, 1:5]), V_offdiag_12 = V[1, 2],
  REML = sumA(fitA("REML")), REML_remlf_false = sumA(fitA("REML", FALSE)), ML = sumA(fitA("ML")),
  ML_remlf_false = sumA(fitA("ML", FALSE)), REML_mod = sumA(fitA("REML", mods = ~ x)),
  REML_mod_remlf_false = sumA(fitA("REML", FALSE, mods = ~ x)))
oA$logdet_XtX_half_intercept <- as.numeric(determinant(crossprod(matrix(1, 100, 1)))$modulus) / 2

## ---- case B: bivariate (two groups per trial, long format), struct UN
ntr <- 13; trial <- rep(1:ntr, each = 2); group <- rep(c("g1", "g2"), ntr)
Sg <- matrix(c(0.30, 0.18, 0.18, 0.25), 2)
re <- t(MASS::mvrnorm(ntr, c(0, 0), Sg))
vB <- round(runif(2 * ntr, 0.03, 0.4), 4)
muB <- c(g1 = -0.7, g2 = -0.5)
yB <- round(muB[group] + as.vector(re) + rnorm(2 * ntr, 0, sqrt(vB)), 4)
B <- data.frame(trial = trial, group = group, yi = yB, vi = vB)
VB <- diag(B$vi)
fitB <- function(method, remlf = TRUE) rma.mv(yi, VB, mods = ~ group - 1, random = ~ group | trial, struct = "UN",
  data = B, method = method, control = if (remlf) list() else list(REMLf = FALSE))
sumB <- function(f) list(beta = as.vector(f$beta), se = f$se, zval = f$zval, pval = f$pval, tau2 = f$tau2,
  rho = f$rho, G = unname(f$G), QE = f$QE, QM = f$QM, k = f$k,
  fit.stats = list(ML = as.vector(f$fit.stats$ML), REML = as.vector(f$fit.stats$REML)))
oB <- list(REML = sumB(fitB("REML")), REML_remlf_false = sumB(fitB("REML", FALSE)), ML = sumB(fitB("ML")))

## ---- case C: location-scale model rma(yi, vi, mods = ~ ni, scale = ~ ni); no random effects in the scale part
kC <- 48
ni <- round(runif(kC, 20, 400)); viC <- round(runif(kC, 0.01, 0.12), 4)
yC <- round(0.3 - 0.0005 * ni + rnorm(kC, 0, sqrt(viC + exp(2 * (-1 + 0.001 * ni)))), 4)
C <- data.frame(yi = yC, vi = viC, ni = ni, g = rep(1:12, 4))
fC <- rma(yi, vi, mods = ~ ni, scale = ~ ni, data = C, method = "REML")
oC <- list(beta = as.vector(fC$beta), se = fC$se, pval = fC$pval, alpha = as.vector(fC$alpha), se.alpha = fC$se.alpha,
  pval.alpha = fC$pval.alpha, QE = fC$QE, QS = fC$QS, QSp = fC$QSp, k = fC$k,
  fit.stats = list(REML = as.vector(fC$fit.stats$REML), ML = as.vector(fC$fit.stats$ML)),
  has_random_formal = "random" %in% names(formals(rma)),
  has_random_formal_rma.uni = "random" %in% names(formals(rma.uni)),
  tau2_is_null = is.null(fC$tau2), alpha_length = length(fC$alpha))
## R treats a `| g` term in `scale` as a logical OR inside model.matrix, so it never creates a variance component
fC2 <- suppressWarnings(rma(yi, vi, data = C, scale = ~ 1 | g, method = "REML"))
oC$bar_term <- list(alpha = as.vector(fC2$alpha), q = fC2$q, has_sigma2 = !is.null(fC2$sigma2), s.nlevels = is.null(fC2$s.nlevels))

write(toJSON(list(A = A, B = B, C = C), digits = NA, dataframe = "columns", auto_unbox = TRUE, na = "string"),
      file.path(here, "fixture.json"))
write(toJSON(list(metafor = as.character(packageVersion("metafor")), A = oA, B = oB, C = oC), digits = NA,
              auto_unbox = TRUE, na = "string", matrix = "rowmajor"), file.path(here, "oracle.json"))
cat("written\n")
