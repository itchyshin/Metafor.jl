# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_j33_cmel_endpoint.jl (lane jl-glmm-14dec): the maximum-likelihood end point (beta, tau2, log-likelihood) of rma.glmm(model = "CM.EL")
# with R's DEFAULT density routine (BiasedUrn), which is the call the records compare. R's end point is that of nlminb() on R's own noisy objective (integrate() tolerance 1.2e-4).
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j33_cmel_endpoint.R  (from this folder)
suppressPackageStartupMessages(library(metafor)); library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
nw <- dat.nielweise2007; nwd <- data.frame(ai = nw$ai, bi = nw$n1i - nw$ai, ci = nw$ci, di = nw$n2i - nw$ci, year = nw$year)
cases <- list(
  list(id = "bcg.ML",           data = "bcg", mods = NULL),
  list(id = "nw07.ML",          data = "nw",  mods = NULL),
  list(id = "bcg.mods-ablat",   data = "bcg", mods = "~ ablat"),
  list(id = "nw07.mods-year",   data = "nw",  mods = "~ year"),
  list(id = "bcg.mods-ablat+year", data = "bcg", mods = "~ ablat + year"))
out <- list(cases = list())
for (cs in cases) {
  w <- character(0)
  if (cs$data == "bcg") a <- list(ai = dat.bcg$tpos, bi = dat.bcg$tneg, ci = dat.bcg$cpos, di = dat.bcg$cneg, data = dat.bcg) else a <- list(ai = nwd$ai, bi = nwd$bi, ci = nwd$ci, di = nwd$di, data = nwd)
  if (!is.null(cs$mods)) a$mods <- as.formula(cs$mods)
  if (cs$data == "bcg") { a$ai <- quote(tpos); a$bi <- quote(tneg); a$ci <- quote(cpos); a$di <- quote(cneg) } else { a$ai <- quote(ai); a$bi <- quote(bi); a$ci <- quote(ci); a$di <- quote(di) }
  r <- withCallingHandlers(tryCatch(do.call(rma.glmm, c(list(measure = "OR", model = "CM.EL", method = "ML"), a)), error = function(e) e),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  if (inherits(r, "error")) { out$cases[[cs$id]] <- list(error = conditionMessage(r)); next }
  out$cases[[cs$id]] <- list(beta = as.numeric(r$beta), tau2 = r$tau2, ll = as.numeric(r$fit.stats["ll", "ML"]), se_tau2 = r$se.tau2, warnings = as.list(w))
}
out$meta <- list(metafor = as.character(packageVersion("metafor")), R = R.version.string)
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "string"), "oracle-j33-cmel-endpoint.json")
