# R oracle of test/port/runtests_anova_more_models.jl: anova() with more than two models given by position (R binds them to btt, X, att, Z, rhs, adjust,
# digits, refit). Live R 4.6.0, metafor 5.3-4. The 30 cases of groups A to J are those of docs-port/records/port-records-19dec/anova-more-models; group X adds
# values that are not models (numbers, strings, logicals), arguments given by name, and more than ten arguments.
# Run: Rscript make_oracle.R [output file]   (with the R library that holds metafor 5.3-4)
suppressMessages({library(metafor); library(metadat); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 200, digits = 7)
tok <- function(x) lapply(as.numeric(x), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) "NA" else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
cases <- list(); add <- function(...) cases[[length(cases) + 1]] <<- list(...)
run <- function(expr) { w <- character(0)
  r <- tryCatch(list(v = withCallingHandlers(expr, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })), error = function(e) list(e = conditionMessage(e)))
  r$w <- w; r }
bb <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
fit <- function(mods, method, scale = NULL, mv = FALSE) {
  if (mv) return(if (is.null(mods)) rma.mv(yi, vi, random = ~ 1 | trial, data = bb, method = method) else rma.mv(yi, vi, mods = mods, random = ~ 1 | trial, data = bb, method = method))
  if (!is.null(scale)) return(if (is.null(mods)) rma(yi, vi, scale = scale, data = bb, method = method) else rma(yi, vi, mods = mods, scale = scale, data = bb, method = method))
  if (is.null(mods)) rma(yi, vi, data = bb, method = method) else rma(yi, vi, mods = mods, data = bb, method = method) }
M <- list()
for (me in c("ML", "REML", "FE", "DL")) { M[[paste0(me, "0")]] <- fit(NULL, me); M[[paste0(me, "1")]] <- fit(~ ablat, me); M[[paste0(me, "2")]] <- fit(~ ablat + year, me) }
M$V0 <- fit(NULL, "ML", mv = TRUE); M$V1 <- fit(~ ablat, "ML", mv = TRUE); M$V2 <- fit(~ ablat + year, "ML", mv = TRUE)
M$LR0 <- fit(NULL, "REML", scale = ~ 1); M$LR1 <- fit(~ ablat, "REML", scale = ~ 1)
M$L0 <- fit(NULL, "ML", scale = ~ 1); M$L1 <- fit(NULL, "ML", scale = ~ ablat); M$L2 <- fit(NULL, "ML", scale = ~ ablat + year)
out <- function(a) { o <- list(type = a$type, test = a$test, method = a$method)
  if (identical(a$type, "LRT")) { for (k in c("fit.stats.f", "fit.stats.r", "parms.f", "parms.r", "LRT", "pval", "QE.f", "QE.r", "tau2.f", "tau2.r", "R2")) o[[k]] <- tok(a[[k]]) }
  else { for (k in c("QM", "QMdf", "QMp", "btt", "m")) o[[k]] <- tok(a[[k]]) }
  o }
# id, the models by position (names of M), further arguments
spec <- list(
  list("A/ML/m0-m1-m2", c("ML0", "ML1", "ML2")), list("A/ML/m0-m2-m1", c("ML0", "ML2", "ML1")), list("A/ML/m1-m0-m2", c("ML1", "ML0", "ML2")),
  list("A/ML/m1-m2-m0", c("ML1", "ML2", "ML0")), list("A/ML/m2-m0-m1", c("ML2", "ML0", "ML1")), list("A/ML/m2-m1-m0", c("ML2", "ML1", "ML0")),
  list("B/REML/m0-m1-m2", c("REML0", "REML1", "REML2")), list("B/REML-refit/m2-m1-m0", c("REML2", "REML1", "REML0"), list(refit = TRUE)),
  list("B/FE/m0-m1-m2", c("FE0", "FE1", "FE2")), list("B/DL/m0-m1-m2", c("DL0", "DL1", "DL2")),
  list("B/mixed/ML-ML-REML", c("ML0", "ML1", "REML2")), list("B/Wald/m0-m1-m2", c("ML0", "ML1", "ML2"), list(test = "Wald")),
  list("C/ML/four", c("ML0", "ML1", "ML2", "ML2")), list("C/REML-refit/four", c("REML0", "REML1", "REML2", "REML2"), list(refit = TRUE)),
  list("D/ML/five", c("ML0", "ML1", "ML2", "ML2", "ML2")), list("D/ML/six", c("ML0", "ML1", "ML2", "ML2", "ML2", "ML2")),
  list("D/ML/eight", c("ML0", "ML1", "ML2", "ML2", "ML2", "ML2", "ML2", "ML2")),
  list("E/mv/v0-v1-v2", c("V0", "V1", "V2")), list("E/mv/v2-v1-v0", c("V2", "V1", "V0")),
  list("E/ls/three", c("L0", "L1", "L2")), list("E/ls/five", c("L0", "L1", "L2", "L2", "L2")), list("E/ls/six", c("L0", "L1", "L2", "L2", "L2", "L2")),
  list("E/ls/seven", c("L0", "L1", "L2", "L2", "L2", "L2", "L2")), list("E/ls/eight", c("L0", "L1", "L2", "L2", "L2", "L2", "L2", "L2")),
  list("F/uni-uni-mv", c("ML0", "ML1", "V2")),
  list("G/named-btt", c("ML0", "ML1"), list(btt = "ML2")),
  list("H/ML/nine", c("ML0", "ML1", "ML2", "ML2", "ML2", "ML2", "ML2", "ML2", "ML2")),
  list("I/same-two", c("ML1", "ML1", "ML2")),
  list("X/ten-uni", rep(c("ML0", "ML1", "ML2"), c(1, 1, 8))), list("X/nine-ls", rep(c("L0", "L1"), c(1, 8))),
  list("X/ls-TRUE-3-model", c("L0", "L1", "L1", "L1", "L1", "L1", "L1", "#TRUE", "#num:3", "L1")),
  list("X/ls-holm-3-TRUE", c("L0", "L1", "L1", "L1", "L1", "L1", "L1", "#chr:holm", "#num:3", "#TRUE")),
  list("X/ls-eleven", c("L0", "L1", "L1", "L1", "L1", "L1", "L1", "#chr:holm", "#num:3", "#FALSE", "L1")),
  list("X/ls-twelve", c("L0", "L1", "L1", "L1", "L1", "L1", "L1", "#chr:holm", "#num:3", "#FALSE", "L1", "L1")),
  list("X/ls-digits2", c("L0", "L1", "L1", "L1", "L1", "L1", "L1", "#chr:holm", "#num:2")),
  list("X/REML-refit-model", c("REML0", "REML1", "REML2", "REML2", "#num:1", "#num:1", "#num:0", "#TRUE", "#num:4", "REML2")),
  list("X/REML-refit-one", c("REML0", "REML1", "REML2", "REML2", "#num:1", "#num:1", "#num:0", "#TRUE", "#num:4", "#num:1")),
  list("X/ls-REML-refit-model", c("LR0", "LR1", "LR1", "LR1", "LR1", "LR1", "LR1", "#TRUE", "#num:4", "LR1")),
  list("X/dup-btt", c("ML0", "ML1", "ML2"), list(btt = "ML2")), list("X/btt-named-then-five", c("ML0", "ML1", "ML2", "ML2"), list(btt = "ML2")),
  list("X/kw-att-uni", c("ML0", "ML1"), list(att = "#num:1")), list("X/kw-Z-uni", c("ML0", "ML1"), list(Z = "#num:1")),
  list("X/kw-adjust-bad", c("ML0", "ML1"), list(adjust = "#chr:foo")), list("X/kw-adjust-num", c("ML0", "ML1"), list(adjust = "#num:1")),
  list("X/kw-adjust-holm", c("ML0", "ML1"), list(adjust = "#chr:holm")), list("X/kw-adjust-TRUE", c("ML0", "ML1"), list(adjust = "#TRUE")),
  list("X/kw-digits-model", c("ML0", "ML1"), list(digits = "ML2")),
  list("X/pos3-number", c("ML0", "ML1", "#num:2")), list("X/pos3-string", c("ML0", "ML1", "#chr:ablat")),
  list("X/mv-five", c("V0", "V1", "ML0", "ML0", "ML0")), list("X/mv-kw-att", c("V0", "V1"), list(att = "#num:1")),
  list("X/second-not-rma", c("ML0", "#num:2", "ML1")), list("X/uni-mv-uni", c("ML0", "V0", "ML1")))
for (s in spec) {
  extra <- if (length(s) > 2) s[[3]] else list(); if (!is.null(extra$btt)) extra$btt <- M[[extra$btt]]
  pos <- lapply(s[[2]], function(n) if (substr(n, 1, 1) != "#") M[[n]] else if (n == "#TRUE") TRUE else if (n == "#FALSE") FALSE else if (startsWith(n, "#num:")) as.numeric(sub("#num:", "", n)) else sub("#chr:", "", n))
  for (k in setdiff(names(extra), c("btt", "refit", "test"))) if (is.character(extra[[k]]) && startsWith(extra[[k]], "#")) extra[[k]] <- if (startsWith(extra[[k]], "#num:")) as.numeric(sub("#num:", "", extra[[k]])) else if (extra[[k]] == "#TRUE") TRUE else sub("#chr:", "", extra[[k]])
  if (!is.null(extra$digits) && is.character(extra$digits)) extra$digits <- M[[extra$digits]]
  r <- run(do.call(anova, c(pos, extra)))
  add(id = s[[1]], group = substr(s[[1]], 1, 1), models = as.list(s[[2]]), extra = if (length(s) > 2) s[[3]] else NULL, error = r$e, warnings = as.list(r$w), res = if (is.null(r$e)) out(r$v), digits = if (is.null(r$e)) tok(r$v$digits))
}
for (p in list(list("J/print/ML/m0-m1-m2", c("ML0", "ML1", "ML2"), list()), list("J/print/REML-refit/m2-m1-m0", c("REML2", "REML1", "REML0"), list(refit = TRUE)))) {
  r <- run(capture.output(print(do.call(anova, c(unname(M[p[[2]]]), p[[3]])))))
  add(id = p[[1]], group = "J", models = as.list(p[[2]]), extra = if (length(p[[3]])) p[[3]] else NULL, error = r$e, warnings = as.list(r$w), lines = as.list(sub("\\s+$", "", r$v)))
}
dat <- list(yi = as.numeric(bb$yi), vi = as.numeric(bb$vi), ablat = as.numeric(bb$ablat), year = as.numeric(bb$year), trial = as.numeric(bb$trial))
writeLines(toJSON(list(meta = list(R = R.version.string, metafor = as.character(packageVersion("metafor")), platform = R.version$platform, date = as.character(Sys.Date())), data = dat, cases = cases),
                  na = "null", digits = NA, auto_unbox = TRUE, null = "null", pretty = TRUE), { a <- commandArgs(trailingOnly = TRUE); if (length(a)) a[1] else "oracle.json" })
cat("done", length(cases), "cases;", sum(sapply(cases, function(z) !is.null(z$error))), "R errors;", sum(sapply(cases, function(z) length(z$warnings) > 0)), "with warnings\n")
for (z in cases) if (!is.null(z$error)) cat(z$id, "::", z$error, "\n")
for (z in cases) if (length(z$warnings)) cat(z$id, "W::", unlist(z$warnings), "\n")
