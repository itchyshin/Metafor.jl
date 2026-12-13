# SPDX-License-Identifier: GPL-2.0-only
# j31 (lane jl-emm-deep-13dec): the argument list that metafor's emmprep() hands to emmeans::qdrg(), which R keeps in the
# emmGrid as g@model.info$call. Captured by wrapping emmeans::qdrg (the wrapper stores list(...) and calls the original).
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j31_emmdeep.R   (from this folder)
suppressMessages({library(metafor); library(emmeans); library(jsonlite)})
CAP <- NULL
orig_qdrg <- emmeans::qdrg
utils::assignInNamespace("qdrg", function(...) { CAP <<- list(...); orig_qdrg(...) }, ns = "emmeans")
f17 <- function(x) formatC(x, digits = 17, format = "g")
bcg <- dat.bcg
bcg$ablat[c(3, 9)] <- NA                                   # missing values in a moderator: not.na drops rows
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = bcg)
datc <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
FITS <- list(
  inter  = function() rma(yi, vi, mods = ~ ablat * alloc, data = datc),
  intonly = function() rma(yi, vi, data = datc),
  nadrop = function() suppressWarnings(rma(yi, vi, mods = ~ ablat + alloc, data = dat)),
  subset = function() rma(yi, vi, mods = ~ ablat, data = datc, subset = year > 1950),
  ls     = function() rma(yi, vi, mods = ~ ablat, scale = ~ alloc, data = datc),
  mv     = function() rma.mv(yi, vi, mods = ~ alloc, random = ~ 1 | trial, data = datc),
  sel    = function() selmodel(rma(yi, vi, data = dat.hackshaw1998, method = "ML"), type = "logistic"))
CASES <- list(
  list(id = "inter", fit = "inter", args = list()),
  list(id = "intonly", fit = "intonly", args = list()),
  list(id = "nadrop", fit = "nadrop", args = list()),
  list(id = "subset", fit = "subset", args = list()),
  list(id = "ls", fit = "ls", args = list()),
  list(id = "mv", fit = "mv", args = list()),
  list(id = "inter-kw", fit = "inter", args = list(df = 5, sigma = 0.3, tran = "log")),
  list(id = "subset-data", fit = "subset", args = list(data = "datc")),
  list(id = "sel", fit = "sel", args = list()))
out <- list()
for (cs in CASES) {
  x <- FITS[[cs$fit]]()
  a <- cs$args; if (!is.null(a$data)) a$data <- get(a$data)
  CAP <<- NULL
  g <- do.call(emmprep, c(list(x), a))
  out[[cs$id]] <- list(fit = cs$fit, args = lapply(cs$args, function(v) if (is.character(v)) v else f17(v)),
    formula = paste(deparse(CAP$formula, width.cutoff = 500), collapse = ""),
    terms = paste(deparse(formula(g@model.info$terms), width.cutoff = 500), collapse = ""),
    data_nrow = nrow(CAP$data), data_names = names(CAP$data),
    coef_names = names(CAP$coef), coef = f17(unname(CAP$coef)), vcov = f17(as.vector(CAP$vcov)),
    df = f17(CAP$df), sigma = f17(CAP$sigma), argnames = names(CAP),
    call_names = names(as.list(g@model.info$call))[-1])
  if (cs$id == "sel") {                                    # the grid of a selection model and its marginal mean
    s <- as.data.frame(summary(emmeans(g, ~1)))
    out[[cs$id]]$emm <- list(names = names(s), emmean = f17(s$emmean), SE = f17(s$SE), lcl = f17(s$asymp.LCL), ucl = f17(s$asymp.UCL))
  }
}
# a selection model with moderators: formula(x) is NULL for rma.uni.selmodel, so emmprep() stops
xs <- selmodel(rma(yi, vi, mods = ~ ablat, data = datc, method = "ML"), type = "logistic")
# a selection model with moderators: R's formula() returns x$formula.mods, which the selection model keeps from the input model
out$errors <- list(sel_mods = tryCatch({ emmprep(xs); "no error" }, error = function(e) conditionMessage(e)))
gs <- emmprep(xs); ss <- as.data.frame(summary(emmeans(gs, ~ablat)))
out$sel_mods <- list(formula = paste(deparse(formula(xs), width.cutoff = 500), collapse = ""), levels_ablat = f17(gs@levels$ablat),
                     emmean = f17(ss$emmean), SE = f17(ss$SE))
writeLines(toJSON(list(R = R.version.string, metafor = as.character(packageVersion("metafor")), emmeans = as.character(packageVersion("emmeans")),
                       cases = out), auto_unbox = TRUE, pretty = TRUE, digits = NA), "oracle-j31-emmdeep.json")
