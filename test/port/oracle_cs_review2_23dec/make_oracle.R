# R results for runtests_cs_review2_23dec.jl (metafor 5.3-4, clubSandwich 0.6.1). Run from this directory:
#   R_LIBS_SITE= R_LIBS=<library with metafor 5.3-4> R_LIBS_USER=... Rscript make_oracle.R
# Writes oracle.json: for each case the error text, the warnings, ci.lb and ci.ub (predict) and the printed lines.
suppressMessages({library(metafor); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4", as.character(packageVersion("clubSandwich")) == "0.6.1")
yi <- c(.1, .5, -.2, .4, .3, .6, .0, .25); vi <- c(.05, .1, .04, .08, .05, .03, .09, .06)
x1 <- c(1, 2, 3, 1, 5, 2, 4, 3); cl <- c(1, 1, 2, 2, 3, 3, 4, 4); cl2 <- c(1, 1, 1, 1, 2, 2, 2, 2); es <- 1:8
fits <- list(uni = rma(yi, vi, mods = ~ x1, tau2 = .05), uni3 = rma(yi, vi, mods = ~ x1, tau2 = .05, digits = 3),
             mv = rma.mv(yi, vi, mods = ~ x1, random = ~ 1 | cl/es, sigma2 = c(.05, .02)),
             mv3 = rma.mv(yi, vi, mods = ~ x1, random = ~ 1 | cl/es, sigma2 = c(.05, .02), digits = 3))
out <- list()
add <- function(id, expr) {
  w <- character(); e <- NULL
  v <- withCallingHandlers(tryCatch(expr, error = function(z) { e <<- conditionMessage(z); NULL }),
                           warning = function(z) { w <<- c(w, conditionMessage(z)); invokeRestart("muffleWarning") })
  o <- list(error = e, warnings = I(w))
  if (!is.null(v)) { if (inherits(v, "predict.rma") || !is.null(v$pred)) { o$ci.lb <- I(v$ci.lb); o$ci.ub <- I(v$ci.ub) }
    o$print <- I(capture.output(print(v))) }
  out[[id]] <<- o
}
rb <- function(f, ...) suppressWarnings(robust(fits[[f]], cluster = cl, clubSandwich = TRUE, ...))
for (f in c("uni", "mv")) {
  for (l in c(0, 100, 0.4, 99.9)) add(paste0(f, "_level_", l), predict(rb(f), newmods = c(1, 2), level = l))
  add(paste0(f, "_level_0_z"), predict(rb(f, coef_test = "z"), newmods = 1, level = 0))
  add(paste0(f, "_CR1p_saddle"), robust(fits[[f]], cluster = cl2, clubSandwich = TRUE, vcov = "CR1p", coef_test = "saddlepoint"))
}
for (f in names(fits)) for (d in c("none", "2", "6")) {
  r <- if (d == "none") rb(f) else rb(f, digits = as.numeric(d))
  add(paste(f, "digits", d, "print", sep = "_"), r)
  add(paste(f, "digits", d, "btt", sep = "_"), anova(r, btt = 2))
  add(paste(f, "digits", d, "X", sep = "_"), anova(r, X = c(1, 2)))
  add(paste(f, "digits", d, "predict", sep = "_"), predict(r, newmods = c(1, 2)))
  add(paste(f, "digits", d, "predict5", sep = "_"), predict(r, newmods = c(1, 2), digits = 5))
}
for (f in c("uni", "mv")) add(paste0(f, "_saddle_print"), rb(f, coef_test = "saddlepoint"))
writeLines(toJSON(out, auto_unbox = TRUE, null = "null", digits = I(17), na = "string"), "oracle.json")
cat(length(out), "cases\n")
