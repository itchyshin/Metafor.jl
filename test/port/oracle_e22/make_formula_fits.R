# SPDX-License-Identifier: GPL-2.0-only
# Oracle for the fitters that take a formula: metafor 5.3-4 fits whose formula has a logical in an interaction, factor()
# with levels / labels / exclude / ordered, a factor() of a number with a missing value, a factor with one level, and an
# empty model matrix. Simulated data only. Numbers are written as hexadecimal doubles.
# Run: Rscript make_formula_fits.R   (writes formula_fits.json next to this file)
library(metafor); library(jsonlite)
hex <- function(v) ifelse(is.na(v), "NA", sprintf("%a", v))
k <- 12
dat <- data.frame(
   yi = c(.2, .5, .1, .7, .4, .9, .3, .2, .6, .8, .35, .55), vi = c(.05, .08, .03, .1, .06, .04, .07, .09, .05, .03, .06, .045),
   xc = c(1, 3, 2, 4, 2, 5, 1, 3, 4, 2, 5, 3), time = c(1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3),
   tn = c(1, 2, 3, 1, NA, 3, 1, 2, 3, 1, 2, 3), b = c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE),
   g = c("u", "v", "w", "u", "v", "w", "w", "v", "u", "u", "v", "w"), f1 = rep("q", k), study = rep(1:6, each = 2),
   ai = c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5), bi = c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493),
   ci = c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3), di = c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338),
   stringsAsFactors = FALSE)
forms <- c("~ factor(time, levels = c(3, 2, 1))", "~ factor(time, levels = c(1, 2))", "~ factor(time, ordered = TRUE)",
           "~ factor(time, labels = c(\"a\", \"b\", \"c\"))", "~ factor(time, exclude = 2)", "~ factor(g, levels = c(\"w\", \"u\", \"v\"))",
           "~ b:xc", "~ b*xc", "~ 0 + b", "~ b", "~ 0 + b:xc", "~ b:g", "~ xc + b:xc", "~ factor(tn)", "~ tn", "~ factor(tn):xc",
           "~ xc + f1", "~ factor(f1)", "~ xc + f1 - f1", "~ 0", "~ xc - xc - 1")
fitters <- list(
   uni_FE   = function(f) rma(yi, vi, mods = f, data = dat, method = "FE"),
   uni_REML = function(f) rma(yi, vi, mods = f, data = dat),
   mv_FE    = function(f) rma.mv(yi, vi, mods = f, data = dat, method = "FE"),
   mv_RE    = function(f) rma.mv(yi, vi, mods = f, random = ~ 1 | study, data = dat),
   glmm     = function(f) rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, mods = f, data = dat, model = "UM.FS", method = "EE"))
rec <- function(expr, extra = function(x) list()) {
   w <- character(0)
   tryCatch(withCallingHandlers({
      x <- expr
      c(list(ok = TRUE, k = x$k, p = x$p, names = I(rownames(x$beta)), X = I(hex(c(x$X))), beta = I(hex(c(x$beta))), se = I(hex(x$se))),
        extra(x), list(warnings = I(w)))
   }, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }),
   error = function(e) list(ok = FALSE, error = conditionMessage(e)))
}
cases <- list()
add <- function(id, kind, formula, res, more = list()) cases[[length(cases) + 1]] <<- c(list(id = id, kind = kind, formula = formula), more, res)
for (fn in names(fitters)) for (f in forms) add(paste(fn, f), fn, f, rec(fitters[[fn]](as.formula(f))))
# location-scale models: the formula of the scale part
for (f in c("~ b:xc", "~ b", "~ 0 + b", "~ factor(time, levels = c(3, 2, 1))", "~ factor(time, levels = c(1, 2))", "~ factor(tn)", "~ f1", "~ xc + f1"))
   add(paste("scale", f), "scale", f, rec(rma(yi, vi, mods = ~ xc, scale = as.formula(f), data = dat),
       function(x) list(q = x$q, alphanames = I(rownames(x$alpha)), Z = I(hex(c(x$Z))), alpha = I(hex(c(x$alpha))))))
# predict() with newmods on a fit whose logical is coded as a factor in an interaction (two columns)
nm <- rbind(c(0, 2), c(3, 0), c(1, 1))
add("predict ~ b:xc", "predict", "~ b:xc", rec(rma(yi, vi, mods = ~ b:xc, data = dat), function(x) {
   p <- predict(x, newmods = nm); list(newmods = I(hex(c(nm))), pred = I(hex(p$pred)), pred_se = I(hex(p$se))) }))
# update() to a formula of this kind
for (f in c("~ . + b:xc", "~ factor(time, levels = c(3, 2, 1))", "~ . - xc + b:g", "~ 0", "~ . + f1"))
   add(paste("update", f), "update", f, rec(update(rma(yi, vi, mods = ~ xc, data = dat), as.formula(f))))
# emmprep(): the reference grid and its model matrix
if (requireNamespace("emmeans", quietly = TRUE)) {
   for (f in c("~ b + xc", "~ b*g", "~ b:xc", "~ factor(time, levels = c(3, 2, 1)) + xc", "~ factor(time, labels = c(\"a\", \"b\", \"c\"))", "~ b:g + xc"))
      add(paste("emmprep", f), "emmprep", f, rec(rma(yi, vi, mods = as.formula(f), data = dat), function(x) {
         e <- tryCatch(emmprep(x), error = function(e) conditionMessage(e))
         if (is.character(e)) list(emm_ok = FALSE, emm_error = e) else
            list(emm_ok = TRUE, emm_nrow = nrow(e@linfct), emm_ncol = ncol(e@linfct), linfct = I(hex(c(e@linfct))), gridnames = I(setdiff(names(e@grid), ".wgt."))) }))
}
# vif() with sim: the variables of the formula are permuted one at a time
for (f in c("~ b + xc", "~ factor(time, levels = c(3, 2, 1)) + xc", "~ b:xc + g", "~ factor(g, levels = c(\"w\", \"u\", \"v\")) + b"))
   add(paste("vifsim", f), "vifsim", f, rec(rma(yi, vi, mods = as.formula(f), data = dat), function(x) list(prop = I(hex(vif(x, sim = 10, seed = 3)$prop)))))
cols <- lapply(names(dat), function(nm) { v <- dat[[nm]]
   list(name = nm, type = if (is.logical(v)) "lgl" else if (is.character(v)) "chr" else if (is.integer(v)) "int" else "num",
        values = I(if (is.double(v)) hex(v) else v)) })
out <- list(meta = list(R = R.version.string, metafor = as.character(packageVersion("metafor")), k = k, n_cases = length(cases)), data = cols, cases = cases)
writeLines(toJSON(out, auto_unbox = TRUE, na = "null", digits = NA), "formula_fits.json")
cat("cases", length(cases), "R errors", sum(!sapply(cases, function(c) c$ok)), "\n")
