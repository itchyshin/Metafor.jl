# Oracle for runtests_glmm_blocked_llt.jl: rma.glmm(model = "UM.FS") in R on tables with 30 to 140 studies, so that the
# glmer() call has 31 to 141 fixed-effect columns and Eigen's llt() takes its blocked branch (from 32 columns).
# metafor 5.3-4, lme4 2.0-1, R 4.6 on macOS arm64 (R's own libRblas/libRlapack). Doubles are written in hexadecimal.
# Run from this folder: Rscript make_oracle.R
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
hex <- function(x) sprintf("%a", as.numeric(x)); out <- list()
one <- function(k, mods = FALSE) {
  n1 <- sample(20:400, k, TRUE); n2 <- sample(20:400, k, TRUE); mu <- rnorm(k, -1.5, 0.8); th <- rnorm(k, -0.5, 0.5)
  ai <- rbinom(k, n1, plogis(mu + th / 2)); ci <- rbinom(k, n2, plogis(mu - th / 2)); w <- character(0)
  a <- list(measure = "OR", ai = ai, bi = n1 - ai, ci = ci, di = n2 - ci, model = "UM.FS")
  xm <- if (mods) round(rnorm(k), 2) else NULL
  if (mods) a$mods <- xm
  r <- withCallingHandlers(do.call(rma.glmm, a), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  list(k = k, columns = k + 1 + mods, ai = ai, bi = n1 - ai, ci = ci, di = n2 - ci, mods = xm, beta = hex(r$beta), se = hex(r$se), tau2 = hex(r$tau2),
       ll = hex(r$fit.stats["ll", "ML"]), QE_Wld = hex(r$QE.Wld), QE_LRT = hex(r$QE.LRT), warnings = w)
}
set.seed(31122026); for (k in c(30, 31, 32, 36, 45, 60, 100, 126)) out[[length(out) + 1]] <- one(k)
set.seed(31122027); for (k in c(105, 112, 119, 123, 125, 127, 128, 140)) out[[length(out) + 1]] <- one(k)
set.seed(31122028); for (k in c(30, 31, 40)) out[[length(out) + 1]] <- one(k, mods = TRUE)
writeLines(toJSON(list(meta = list(metafor = as.character(packageVersion("metafor")), lme4 = as.character(packageVersion("lme4")),
                                   R = R.version.string, platform = R.version$platform), cases = out), auto_unbox = FALSE, na = "string", null = "null"),
           "oracle_glmm_blocked_llt.json")
for (c0 in out) cat(c0$k, c0$columns, sprintf("%.10f %.10f %.8f", as.numeric(c0$beta[1]), as.numeric(c0$se[1]), as.numeric(c0$tau2)), length(c0$warnings), "\n")
