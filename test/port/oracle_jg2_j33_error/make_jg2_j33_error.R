# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_jg2_j33_error.jl (lane jl-jg2-16dec, 17 Dec 2026): the call rma.glmm(model = "CM.EL", method = "ML", mods = ~ ablat) on dat.bcg stops in R 5.3-4 with
# "Cannot fit ML model. Optimizer (nlminb) did not achieve convergence (convergence = 1)." (nlminb on the noisy objective). The text is read live, three times per setting
# (default density routine, and control = list(dnchgcalc = "dnoncenhypergeom")), to show that the stop is not an accident of one run.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_jg2_j33_error.R  (from this folder)
suppressPackageStartupMessages(library(metafor)); library(jsonlite)
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
run <- function(ctrl) {
  out <- character(0)
  for (i in 1:3) {
    r <- tryCatch(rma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "OR", model = "CM.EL", method = "ML", mods = ~ ablat, control = ctrl),
                  error = function(e) e)
    out <- c(out, if (inherits(r, "error")) conditionMessage(r) else paste("FIT tau2", format(r$tau2, digits = 15)))
  }
  out
}
res <- list(default = run(list()), dnoncenhypergeom = run(list(dnchgcalc = "dnoncenhypergeom")))
res$meta <- list(metafor = as.character(packageVersion("metafor")), R = R.version.string)
writeLines(toJSON(res, auto_unbox = TRUE, pretty = TRUE), "oracle-jg2-j33-error.json")
