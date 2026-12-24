# Oracle for L4 fault 4 (16 Dec 2026): predict() of an rma.mv fit with struct "UN" (tau2.level element). metafor 5.3-4.
# dat.berkey1998, vcalc(v1i, cluster = author, type = outcome, rho = 0.5), random = ~ outcome | trial, struct = "UN".
# Run: R_LIBS_SITE= R_LIBS=<lib with metafor 5.3-4> Rscript make_predict_mv_un.R   (writes predict_mv_un.json beside this file)
suppressPackageStartupMessages(library(metafor)); library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
options(digits = 7, width = 80)
d <- dat.berkey1998
V <- vcalc(v1i, cluster = author, type = outcome, rho = 0.5, data = d)
x <- rma.mv(yi, V, mods = ~ 0 + outcome, random = ~ outcome | trial, struct = "UN", data = d)
cases <- list(
  default     = predict(x),
  newmods     = predict(x, newmods = diag(2)),
  newmods_lev = predict(x, newmods = diag(2), tau2.levels = c("PD", "AL")),
  newmods_one = predict(x, newmods = c(0, 1), tau2.levels = "AL"),
  addx        = predict(x, newmods = diag(2), tau2.levels = c("PD", "AL"), addx = TRUE),
  level90     = predict(x, newmods = diag(2), tau2.levels = c("PD", "AL"), level = 90),
  vcov        = predict(x, newmods = diag(2), tau2.levels = c("PD", "AL"), vcov = TRUE))
num <- function(v) as.numeric(v)
cap <- function(p) paste(capture.output(print(p)), collapse = "\n")
one <- function(p) {
  vc <- NULL
  if (!inherits(p, "list.rma")) { vc <- p$vcov; p <- p$pred }
  o <- list(names = names(p), class = class(p), pred = num(p$pred), se = num(p$se), ci_lb = num(p$ci.lb), ci_ub = num(p$ci.ub),
            pi_lb = num(p$pi.lb), pi_ub = num(p$pi.ub), tau2_level = as.character(p$tau2.level), slab = as.character(p$slab),
            print = tryCatch(cap(p), error = function(e) paste0("ERROR: ", conditionMessage(e))),
            df_names = names(as.data.frame(p)))
  if (!is.null(p$X)) { o$X <- lapply(seq_len(nrow(p$X)), function(i) num(p$X[i, ])); o$X_colnames <- colnames(p$X) }
  if (!is.null(vc)) o$vcov <- lapply(seq_len(nrow(vc)), function(i) num(vc[i, ]))
  o }
out <- list(meta = list(metafor = as.character(packageVersion("metafor")), R = R.version.string),
            yi = d$yi, v1i = d$v1i, author = d$author, outcome = d$outcome, trial = d$trial, out = lapply(cases, one))
write(toJSON(out, digits = NA, auto_unbox = TRUE, null = "null", na = "string", pretty = TRUE), file.path(here, "predict_mv_un.json"))
