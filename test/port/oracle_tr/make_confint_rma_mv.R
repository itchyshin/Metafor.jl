# Oracle for confint.rma.mv (metafor 5.3-4, GPL-2.0-or-later, W. Viechtbauer).
# Simulated data only. Run:
#   Rscript make_confint_rma_mv.R   (writes confint_rma_mv.json beside this script)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressPackageStartupMessages({ library(metafor); library(jsonlite) })
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))

set.seed(20261128)

## data set 1: three-level (studies within districts)
n1 <- 40
d1 <- data.frame(district = rep(1:10, each = 4), study = 1:n1)
u1 <- rnorm(10, 0, sqrt(0.08))[d1$district]
u2 <- rnorm(n1, 0, sqrt(0.04))
d1$vi <- runif(n1, 0.01, 0.06)
d1$xi <- round(rnorm(n1), 3)
d1$yi <- round(0.3 + 0.1 * d1$xi + u1 + u2 + rnorm(n1, 0, sqrt(d1$vi)), 4)
d1$vi <- round(d1$vi, 5)

## data set 2: outcomes within studies (CS / AR / HCS structures) + second term for gamma2/phi
n2 <- 48
d2 <- data.frame(study = rep(1:12, each = 4), outcome = rep(1:4, times = 12), time = rep(1:4, times = 12))
d2$grp <- rep(rep(c("a", "b"), each = 2), times = 12)
d2$id <- 1:n2
u <- rnorm(12, 0, 0.25)[d2$study]
d2$vi <- round(runif(n2, 0.02, 0.08), 5)
d2$yi <- round(0.2 + u + rnorm(n2, 0, 0.2) + rnorm(n2, 0, sqrt(d2$vi)), 4)

## data set 3: tiny heterogeneity (sigma2 at boundary)
n3 <- 20
d3 <- data.frame(cl = rep(1:5, each = 4), id = 1:n3)
d3$vi <- round(runif(n3, 0.05, 0.1), 5)
d3$yi <- round(0.1 + rnorm(n3, 0, sqrt(d3$vi) * 0.5), 4)

cinfo <- function(ci) {
  if (inherits(ci, "list.confint.rma")) {
    parts <- ci[names(ci) != "digits"]
    return(list(kind = "list", parts = unname(lapply(parts, cinfo))))
  }
  out <- list(kind = "single")
  if (!is.null(ci$fixed)) out$fixed <- list(rows = rownames(ci$fixed), values = unname(ci$fixed))
  if (!is.null(ci$random)) {
    out$random <- list(rows = rownames(ci$random), values = unname(ci$random))
    out$lb_sign <- ci$lb.sign; out$ub_sign <- ci$ub.sign; out$ci_null <- ci$ci.null
  }
  out
}

catch <- function(expr) {
  w <- character(0)
  r <- withCallingHandlers(tryCatch(expr, error = function(e) structure(list(msg = conditionMessage(e)), class = "err")),
    warning = function(m) { w <<- c(w, conditionMessage(m)); invokeRestart("muffleWarning") })
  if (inherits(r, "err")) list(error = r$msg, warnings = w) else c(cinfo(r), list(warnings = w))
}

fits <- list(
  ml3_reml = list(data = "d1", args = list(yi = "yi", V = "vi", random = "~ 1 | district/study", method = "REML")),
  ml3_ml_mod = list(data = "d1", args = list(yi = "yi", V = "vi", mods = "~ xi", random = "~ 1 | district/study", method = "ML", test = "t")),
  cs = list(data = "d2", args = list(yi = "yi", V = "vi", random = "~ outcome | study", struct = "CS")),
  hcs = list(data = "d2", args = list(yi = "yi", V = "vi", random = "~ factor(outcome) | study", struct = "HCS")),
  ar = list(data = "d2", args = list(yi = "yi", V = "vi", random = "~ time | study", struct = "AR")),
  gh = list(data = "d2", args = list(yi = "yi", V = "vi", random = c("~ outcome | study", "~ grp | study"), struct = c("CS", "CS"))),
  s_fix = list(data = "d1", args = list(yi = "yi", V = "vi", random = "~ 1 | district/study", sigma2 = c(0.05, NA))),
  boundary = list(data = "d3", args = list(yi = "yi", V = "vi", random = "~ 1 | cl/id"))
)

fitit <- function(f) {
  dat <- get(f$data)
  a <- f$args
  call <- list(yi = as.name(a$yi), V = as.name(a$V), data = dat)
  if (!is.null(a$mods)) call$mods <- as.formula(a$mods)
  call$random <- if (length(a$random) == 1) as.formula(a$random) else lapply(a$random, as.formula)
  for (nm in c("struct", "method", "test", "sigma2")) if (!is.null(a[[nm]])) call[[nm]] <- a[[nm]]
  do.call(rma.mv, call)
}

cases <- list(
  list(fit = "ml3_reml", call = list()),
  list(fit = "ml3_reml", call = list(sigma2 = 1)),
  list(fit = "ml3_reml", call = list(sigma2 = 2, level = 90)),
  list(fit = "ml3_reml", call = list(fixed = TRUE)),
  list(fit = "ml3_reml", call = list(fixed = TRUE, sigma2 = 1, level = 99)),
  list(fit = "ml3_reml", call = list(sigma2 = 1, control = list(vc.max = 0.06))),
  list(fit = "ml3_reml", call = list(sigma2 = 1, xlim = c(0.02, 0.5))),
  list(fit = "ml3_reml", call = list(sigma2 = 2, xlim = c(0.04, 0.12))),
  list(fit = "ml3_ml_mod", call = list()),
  list(fit = "ml3_ml_mod", call = list(fixed = TRUE)),
  list(fit = "ml3_ml_mod", call = list(fixed = TRUE, transf = "exp")),
  list(fit = "cs", call = list()),
  list(fit = "cs", call = list(rho = 1)),
  list(fit = "hcs", call = list(tau2 = 3)),
  list(fit = "hcs", call = list(rho = 1)),
  list(fit = "ar", call = list(rho = 1)),
  list(fit = "ar", call = list(tau2 = 1)),
  list(fit = "gh", call = list()),
  list(fit = "s_fix", call = list()),
  list(fit = "boundary", call = list()),
  ## errors
  list(fit = "s_fix", call = list(sigma2 = 1)),
  list(fit = "ml3_reml", call = list(sigma2 = 3)),
  list(fit = "ml3_reml", call = list(sigma2 = 1, tau2 = 1)),
  list(fit = "ml3_reml", call = list(tau2 = 1)),
  list(fit = "ml3_reml", call = list(sigma2 = TRUE)),
  list(fit = "ml3_reml", call = list(sigma2 = c(1, 2))),
  list(fit = "ml3_reml", call = list(sigma2 = 1, xlim = 1)),
  list(fit = "ml3_reml", call = list(sigma2 = 1, control = list(vc.min = 0.5)))
)

fitted <- lapply(fits, fitit)
out_fits <- lapply(names(fits), function(nm) {
  m <- fitted[[nm]]
  c(fits[[nm]], list(sigma2 = m$sigma2, tau2 = m$tau2, rho = m$rho, gamma2 = m$gamma2, phi = m$phi,
                     beta = c(m$beta), ll = c(logLik(m))))
})
names(out_fits) <- names(fits)

out_cases <- lapply(cases, function(cs) {
  a <- cs$call
  if (!is.null(a$transf)) a$transf <- get(a$transf)
  r <- catch(do.call(confint, c(list(fitted[[cs$fit]]), a)))
  list(fit = cs$fit, call = cs$call, result = r)
})

dat_out <- list(d1 = d1, d2 = d2, d3 = d3)
res <- list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string,
                        note = "uniroot-based (iterative) profile CIs; tol = .Machine$double.eps^0.25"),
            data = dat_out, fits = out_fits, cases = out_cases)
writeLines(toJSON(res, digits = NA, auto_unbox = TRUE, null = "null", na = "null", pretty = TRUE),
           file.path(here, "confint_rma_mv.json"))
cat("wrote", file.path(here, "confint_rma_mv.json"), "\n")
